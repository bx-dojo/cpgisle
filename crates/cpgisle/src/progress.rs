//! `--progress` spinner on stderr, and a log writer that keeps log lines from
//! tearing the spinner.

use std::io::{self, Write};
use std::sync::OnceLock;
use std::time::Duration;

use indicatif::{ProgressBar, ProgressDrawTarget, ProgressStyle};
use tracing_subscriber::fmt::MakeWriter;

static BAR: OnceLock<ProgressBar> = OnceLock::new();

/// Start the spinner (hidden automatically when stderr is not a terminal).
pub fn start() -> &'static ProgressBar {
    BAR.get_or_init(|| {
        let bar = ProgressBar::with_draw_target(None, ProgressDrawTarget::stderr());
        bar.set_style(
            ProgressStyle::with_template("{spinner} [{elapsed_precise}] {msg}")
                .unwrap_or_else(|_| ProgressStyle::default_spinner()),
        );
        bar.enable_steady_tick(Duration::from_millis(120));
        bar
    })
}

/// `MakeWriter` for `tracing-subscriber`: each log event is buffered and
/// written to stderr in one piece, with the spinner suspended if it runs.
#[derive(Debug, Clone, Copy, Default)]
pub struct StderrLog;

impl<'a> MakeWriter<'a> for StderrLog {
    type Writer = EventWriter;

    fn make_writer(&'a self) -> Self::Writer {
        EventWriter(Vec::with_capacity(128))
    }
}

/// Buffer for one log event; flushed on drop.
#[derive(Debug)]
pub struct EventWriter(Vec<u8>);

impl Write for EventWriter {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        self.0.extend_from_slice(buf);
        Ok(buf.len())
    }

    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

impl Drop for EventWriter {
    fn drop(&mut self) {
        let write = || {
            let _ = io::stderr().lock().write_all(&self.0);
        };
        match BAR.get() {
            Some(bar) if !bar.is_finished() => bar.suspend(write),
            _ => write(),
        }
    }
}
