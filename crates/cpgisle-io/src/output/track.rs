//! bedGraph writer for detector score tracks (`detect hmm --track`,
//! DESIGN §10.6): values with 4 decimals, touching intervals with the same
//! printed value merged, positions without a value left out; optional
//! `track type=bedGraph` line. Contigs are rendered on the workers; the
//! collector writes the bytes in input order.

use std::io::Write;

use cpgisle_core::detect::ScoreTrack;

/// Append the bedGraph lines of one contig's track to `out`.
pub fn render_track(chrom: &str, track: &ScoreTrack, out: &mut Vec<u8>) {
    let mut lines = Lines {
        chrom,
        out,
        open: None,
        text: Vec::new(),
        open_text: Vec::new(),
    };
    match track {
        ScoreTrack::Dense {
            start,
            step,
            values,
        } => {
            let step = u64::from(*step);
            let mut s = *start;
            for &v in values {
                lines.push(s, s + step, v);
                s += step;
            }
        }
        ScoreTrack::Runs(runs) => {
            for r in runs {
                lines.push(r.start, r.end, r.value);
            }
        }
    }
    lines.flush();
}

/// Run-length merging of printed values.
struct Lines<'a> {
    chrom: &'a str,
    out: &'a mut Vec<u8>,
    /// The interval being extended.
    open: Option<(u64, u64)>,
    /// Scratch for the printed value.
    text: Vec<u8>,
    /// Printed value of the open interval.
    open_text: Vec<u8>,
}

impl Lines<'_> {
    fn push(&mut self, start: u64, end: u64, value: f32) {
        if value.is_nan() || start >= end {
            self.flush();
            return;
        }
        self.text.clear();
        let _ = write!(self.text, "{value:.4}");
        match &mut self.open {
            Some((_, e)) if *e == start && self.text == self.open_text => *e = end,
            _ => {
                self.flush();
                self.open = Some((start, end));
                std::mem::swap(&mut self.text, &mut self.open_text);
            }
        }
    }

    fn flush(&mut self) {
        if let Some((s, e)) = self.open.take() {
            let _ = write!(self.out, "{}\t{s}\t{e}\t", self.chrom);
            self.out.extend_from_slice(&self.open_text);
            self.out.push(b'\n');
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use cpgisle_core::detect::TrackRun;

    fn render(t: &ScoreTrack) -> String {
        let mut out = Vec::new();
        render_track("chr1", t, &mut out);
        String::from_utf8(out).unwrap()
    }

    #[test]
    fn runs_are_merged_by_printed_value() {
        let run = |start, end, value| TrackRun { start, end, value };
        let t = ScoreTrack::Runs(vec![
            run(0, 10, 0.0),
            run(10, 12, 0.000_01),
            run(12, 13, 0.5),
            run(20, 25, 0.5),
            run(25, 26, 1.0),
        ]);
        insta::assert_snapshot!(render(&t), @r"
        chr1	0	12	0.0000
        chr1	12	13	0.5000
        chr1	20	25	0.5000
        chr1	25	26	1.0000
        ");
    }

    #[test]
    fn dense_tracks_skip_missing_values() {
        let t = ScoreTrack::Dense {
            start: 100,
            step: 10,
            values: vec![0.25, 0.25, f32::NAN, 0.125, 0.75],
        };
        insta::assert_snapshot!(render(&t), @r"
        chr1	100	120	0.2500
        chr1	130	140	0.1250
        chr1	140	150	0.7500
        ");
    }
}
