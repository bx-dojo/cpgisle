//! HMM parameter files (`detect hmm --params`, `hmm-fit -o`; ALGORITHMS §4.1).
//!
//! ```toml
//! # free comments
//! [transitions]
//! island_length = 1000        # mean island length (bp)
//! background_length = 100000  # mean background length (bp)
//!
//! [island]                    # rows: previous base; columns: next base A C G T
//! A = [0.180, 0.274, 0.426, 0.120]
//! C = [0.171, 0.368, 0.274, 0.188]
//! G = [0.161, 0.339, 0.375, 0.125]
//! T = [0.079, 0.355, 0.384, 0.182]
//!
//! [background]
//! A = [...]  # and C, G, T
//! ```
//!
//! Every key is required and no other key is allowed. Probabilities must be
//! positive; a row must sum to 1 within 0.01 (published tables are rounded)
//! and is rescaled to sum to exactly 1. Mean lengths must be > 1.

use std::fmt::Write as _;
use std::path::Path;

use cpgisle_core::detect::hmm::{BASES, HmmModel, ROW_SUM_TOLERANCE, Table, normalize_rows};
use toml::{Table as TomlTable, Value};

use crate::error::IoError;

/// Read a parameter file.
///
/// # Errors
/// If the file cannot be read or is not a valid parameter file.
pub fn read_params(path: &Path) -> Result<HmmModel, IoError> {
    let text = std::fs::read_to_string(path).map_err(|source| IoError::Open {
        path: path.display().to_string(),
        source,
    })?;
    parse_params(&text, &path.display().to_string())
}

/// Parse parameter-file text; `input` names it in errors.
///
/// # Errors
/// If the text is not valid TOML or not a valid parameter file.
pub fn parse_params(text: &str, input: &str) -> Result<HmmModel, IoError> {
    let err = |msg: String| IoError::Parse {
        input: input.to_owned(),
        msg,
    };
    let doc: TomlTable = text
        .parse()
        .map_err(|e: toml::de::Error| err(e.to_string().trim_end().to_owned()))?;
    only_keys(&doc, &["transitions", "island", "background"], "the file").map_err(err)?;
    let section = |name: &str| -> Result<&TomlTable, IoError> {
        match doc.get(name) {
            Some(Value::Table(t)) => Ok(t),
            Some(_) => Err(err(format!("`{name}` must be a table ([{name}])"))),
            None => Err(err(format!("missing table [{name}]"))),
        }
    };
    let tr = section("transitions")?;
    only_keys(tr, &["island_length", "background_length"], "[transitions]").map_err(err)?;
    let length = |key: &str| -> Result<f64, IoError> {
        let v = tr
            .get(key)
            .ok_or_else(|| err(format!("[transitions]: missing `{key}`")))?;
        let x =
            number(v).ok_or_else(|| err(format!("[transitions] `{key}`: expected a number")))?;
        if x.is_finite() && x > 1.0 {
            Ok(x)
        } else {
            Err(err(format!("[transitions] `{key}`: must be > 1, got {x}")))
        }
    };
    let model = HmmModel {
        island: table(section("island")?, "island").map_err(err)?,
        background: table(section("background")?, "background").map_err(err)?,
        island_length: length("island_length")?,
        background_length: length("background_length")?,
    };
    model.validate().map_err(|e| err(e.to_string()))?;
    Ok(model)
}

/// Error if `t` has a key not in `allowed`.
fn only_keys(t: &TomlTable, allowed: &[&str], what: &str) -> Result<(), String> {
    match t.keys().find(|k| !allowed.contains(&k.as_str())) {
        Some(k) => Err(format!(
            "{what}: unknown key `{k}` (expected {})",
            allowed.join(", ")
        )),
        None => Ok(()),
    }
}

/// An integer or float as `f64`.
#[allow(clippy::cast_precision_loss)] // parameter values are small
fn number(v: &Value) -> Option<f64> {
    match v {
        Value::Float(x) => Some(*x),
        Value::Integer(i) => Some(*i as f64),
        _ => None,
    }
}

/// A 4×4 table from rows `A`, `C`, `G`, `T`, rescaled to sum to 1.
fn table(t: &TomlTable, name: &str) -> Result<Table, String> {
    only_keys(t, &["A", "C", "G", "T"], &format!("[{name}]"))?;
    let mut out = [[0.0; 4]; 4];
    for (r, &base) in BASES.iter().enumerate() {
        let key = (base as char).to_string();
        let row = match t.get(&key) {
            Some(Value::Array(a)) => a,
            Some(_) => return Err(format!("[{name}] `{key}`: expected an array of 4 numbers")),
            None => return Err(format!("[{name}]: missing row `{key}`")),
        };
        if row.len() != 4 {
            return Err(format!(
                "[{name}] `{key}`: expected 4 numbers (A, C, G, T), got {}",
                row.len()
            ));
        }
        for (c, v) in row.iter().enumerate() {
            let x = number(v).ok_or_else(|| format!("[{name}] `{key}`: expected numbers"))?;
            if !(x.is_finite() && x > 0.0) {
                return Err(format!(
                    "[{name}] `{key}`: probabilities must be positive, got {x}"
                ));
            }
            out[r][c] = x;
        }
        let sum: f64 = out[r].iter().sum();
        if (sum - 1.0).abs() > ROW_SUM_TOLERANCE {
            return Err(format!(
                "[{name}] `{key}`: probabilities sum to {sum}, not 1"
            ));
        }
    }
    Ok(normalize_rows(out))
}

/// A parameter file for `model`, with `comments` as leading `#` lines.
/// Values are written in their shortest round-trip form, so reading the
/// file back gives `model` exactly.
pub fn format_params(model: &HmmModel, comments: &[String]) -> String {
    let mut s = String::new();
    for c in comments {
        s.push_str("# ");
        s.push_str(c);
        s.push('\n');
    }
    if !comments.is_empty() {
        s.push('\n');
    }
    s.push_str("[transitions]\n");
    s.push_str("# Mean lengths (bp): a state is left with probability 1 / length per base.\n");
    let _ = writeln!(s, "island_length = {}", float(model.island_length));
    let _ = writeln!(s, "background_length = {}", float(model.background_length));
    for (name, t) in [("island", &model.island), ("background", &model.background)] {
        let _ = write!(s, "\n[{name}]\n");
        if name == "island" {
            s.push_str("# Rows: previous base; columns: next base A, C, G, T.\n");
        }
        for (r, &base) in BASES.iter().enumerate() {
            let row: Vec<String> = t[r].iter().map(|&x| float(x)).collect();
            let _ = writeln!(s, "{} = [{}]", base as char, row.join(", "));
        }
    }
    s
}

/// Shortest round-trip form, always with a decimal point or exponent (a
/// TOML float).
fn float(x: f64) -> String {
    let s = format!("{x:?}");
    if s.contains(['.', 'e', 'E']) || !x.is_finite() {
        s
    } else {
        format!("{s}.0")
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const DURBIN: &str = "\
[transitions]
island_length = 1000
background_length = 100000

[island]
A = [0.180, 0.274, 0.426, 0.120]
C = [0.171, 0.368, 0.274, 0.188]
G = [0.161, 0.339, 0.375, 0.125]
T = [0.079, 0.355, 0.384, 0.182]

[background]
A = [0.300, 0.205, 0.285, 0.210]
C = [0.322, 0.298, 0.078, 0.302]
G = [0.248, 0.246, 0.298, 0.208]
T = [0.177, 0.239, 0.292, 0.292]
";

    #[test]
    fn reads_the_embedded_model() {
        assert_eq!(parse_params(DURBIN, "p").unwrap(), HmmModel::durbin());
    }

    #[test]
    fn round_trips_exactly() {
        let mut m = HmmModel::durbin();
        m.island_length = 1_234.567_890_123;
        let text = format_params(&m, &["fitted from x".into()]);
        assert!(text.starts_with("# fitted from x\n\n[transitions]\n"));
        assert_eq!(parse_params(&text, "p").unwrap(), m);
    }

    #[test]
    fn reports_problems() {
        let bad = |from: &str, to: &str| {
            parse_params(&DURBIN.replace(from, to), "p.toml")
                .unwrap_err()
                .to_string()
        };
        assert!(bad("island_length = 1000", "island_length = 1").contains("must be > 1"));
        assert!(bad("island_length = 1000", "").contains("missing `island_length`"));
        assert!(bad("[background]", "[backgruond]").contains("unknown key `backgruond`"));
        assert!(bad("0.426, 0.120]", "0.426]").contains("expected 4 numbers"));
        assert!(bad("0.426, 0.120]", "0.426, 0.2]").contains("sum to"));
        assert!(bad("0.426, 0.120]", "0.426, -0.120]").contains("positive"));
        assert!(bad("T = [0.079", "U = [0.079").contains("unknown key `U`"));
        assert!(bad("[transitions]", "[transitions").starts_with("p.toml: "));
    }
}
