//! JavaScript bindings (wasm32 only). The page's Web Worker defines
//! `cpgisleReadAt` (synchronous reads of a browser `File` with
//! `FileReaderSync`) and `cpgisleProgress`, registers the user's files in a
//! [`WebFiles`] and calls [`run`].

// wasm-bindgen passes arguments by value.
#![allow(clippy::needless_pass_by_value)]

use std::io::{self, Read, Seek, SeekFrom};

use cpgisle_io::input::{ByteSource, ReadSeek};
use serde_json::json;
use wasm_bindgen::prelude::*;

use crate::files::FileSet;
use crate::run::{Level, OutputFile};

#[wasm_bindgen]
extern "C" {
    /// Fill `buf` from byte `offset` of file `handle`; returns the number of
    /// bytes read.
    #[wasm_bindgen(js_name = cpgisleReadAt, catch)]
    fn read_at(handle: u32, offset: f64, buf: &mut [u8]) -> Result<u32, JsValue>;

    /// A status line while a run is in progress.
    #[wasm_bindgen(js_name = cpgisleProgress)]
    fn progress(msg: &str);

    #[wasm_bindgen(js_namespace = console, js_name = error)]
    fn console_error(msg: &str);
}

/// Bytes read from the page per call.
const READ_AHEAD: usize = 4 << 20;

#[wasm_bindgen(start)]
fn start() {
    std::panic::set_hook(Box::new(|info| console_error(&format!("cpgisle: {info}"))));
}

/// A file of the page.
#[derive(Debug, Clone)]
struct JsSource {
    name: String,
    handle: u32,
    size: u64,
}

impl ByteSource for JsSource {
    fn name(&self) -> &str {
        &self.name
    }

    fn size(&self) -> io::Result<u64> {
        Ok(self.size)
    }

    fn open(&self) -> io::Result<Box<dyn ReadSeek>> {
        Ok(Box::new(JsStream {
            handle: self.handle,
            size: self.size,
            pos: 0,
            buf: Vec::new(),
            buf_start: 0,
        }))
    }
}

/// A stream over a page file, reading ahead [`READ_AHEAD`] bytes at a time.
struct JsStream {
    handle: u32,
    size: u64,
    pos: u64,
    buf: Vec<u8>,
    /// File offset of `buf[0]`.
    buf_start: u64,
}

impl JsStream {
    #[allow(clippy::cast_precision_loss)] // offsets < 2^53
    fn refill(&mut self) -> io::Result<()> {
        let want = usize::try_from(self.size - self.pos)
            .unwrap_or(usize::MAX)
            .min(READ_AHEAD);
        self.buf.resize(want, 0);
        let n = read_at(self.handle, self.pos as f64, &mut self.buf)
            .map_err(|e| io::Error::other(e.as_string().unwrap_or_else(|| format!("{e:?}"))))?;
        self.buf.truncate(n as usize);
        self.buf_start = self.pos;
        Ok(())
    }
}

impl Read for JsStream {
    fn read(&mut self, out: &mut [u8]) -> io::Result<usize> {
        if self.pos >= self.size || out.is_empty() {
            return Ok(0);
        }
        let in_buf =
            self.pos >= self.buf_start && self.pos < self.buf_start + self.buf.len() as u64;
        if !in_buf {
            self.refill()?;
            if self.buf.is_empty() {
                return Ok(0);
            }
        }
        let from = usize::try_from(self.pos - self.buf_start).unwrap_or(usize::MAX);
        let n = out.len().min(self.buf.len() - from);
        out[..n].copy_from_slice(&self.buf[from..from + n]);
        self.pos += n as u64;
        Ok(n)
    }
}

impl Seek for JsStream {
    fn seek(&mut self, to: SeekFrom) -> io::Result<u64> {
        let pos = match to {
            SeekFrom::Start(p) => Some(p),
            SeekFrom::End(d) => self.size.checked_add_signed(d),
            SeekFrom::Current(d) => self.pos.checked_add_signed(d),
        };
        self.pos = pos.ok_or_else(|| io::Error::other("seek before the start of the file"))?;
        Ok(self.pos)
    }
}

/// The files the user added to the page, by name.
#[wasm_bindgen]
#[derive(Debug, Default)]
pub struct WebFiles {
    files: Vec<JsSource>,
}

#[wasm_bindgen]
impl WebFiles {
    /// No files.
    #[wasm_bindgen(constructor)]
    pub fn new() -> Self {
        Self::default()
    }

    /// Register file `handle` of `size` bytes under `name`.
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)] // sizes < 2^53
    pub fn add(&mut self, name: String, handle: u32, size: f64) {
        self.files.retain(|f| f.name != name);
        self.files.push(JsSource {
            name,
            handle,
            size: size as u64,
        });
    }
}

impl FileSet for WebFiles {
    fn get(&self, name: &str) -> Option<Box<dyn ByteSource>> {
        self.files
            .iter()
            .find(|f| f.name == name)
            .map(|f| Box::new(f.clone()) as Box<dyn ByteSource>)
    }
}

/// The result of [`run`].
#[wasm_bindgen]
#[derive(Debug)]
pub struct WebRun {
    error: Option<String>,
    usage: bool,
    messages: String,
    view: String,
    text: Option<String>,
    outputs: Vec<OutputFile>,
}

#[wasm_bindgen]
impl WebRun {
    /// The error, if the run failed (as the CLI prints it).
    pub fn error(&self) -> Option<String> {
        self.error.clone()
    }

    /// True if the error is a command-line error.
    pub fn usage(&self) -> bool {
        self.usage
    }

    /// Messages as a JSON array of `[level, text]`.
    pub fn messages(&self) -> String {
        self.messages.clone()
    }

    /// Table and plot data (JSON).
    pub fn view(&self) -> String {
        self.view.clone()
    }

    /// Help or version text, instead of a run.
    pub fn text(&self) -> Option<String> {
        self.text.clone()
    }

    /// Number of output files.
    pub fn output_count(&self) -> usize {
        self.outputs.len()
    }

    /// Name of output `i`.
    pub fn output_name(&self, i: usize) -> String {
        self.outputs
            .get(i)
            .map(|o| o.name.clone())
            .unwrap_or_default()
    }

    /// Content of output `i`.
    pub fn output_data(&self, i: usize) -> Vec<u8> {
        self.outputs
            .get(i)
            .map(|o| o.data.clone())
            .unwrap_or_default()
    }
}

fn messages_json(m: &[(Level, String)]) -> String {
    let rows: Vec<_> = m
        .iter()
        .map(|(l, t)| {
            let level = match l {
                Level::Warn => "warn",
                Level::Info => "info",
            };
            json!([level, t])
        })
        .collect();
    serde_json::Value::Array(rows).to_string()
}

/// Run a `cpgisle` command line (without the program name).
#[wasm_bindgen]
pub fn run(args: Vec<String>, files: &WebFiles) -> WebRun {
    match crate::run::run(&args, files, &mut |s| progress(s)) {
        Ok(out) => WebRun {
            error: None,
            usage: false,
            messages: messages_json(&out.messages),
            view: out.view.to_string(),
            text: out.text,
            outputs: out.outputs,
        },
        Err(f) => WebRun {
            error: Some(f.error),
            usage: f.usage,
            messages: messages_json(&f.messages),
            view: "null".to_owned(),
            text: None,
            outputs: Vec::new(),
        },
    }
}

/// The command line as JSON ([`crate::schema::schema`]).
#[wasm_bindgen]
pub fn schema() -> String {
    crate::schema::schema().to_string()
}
