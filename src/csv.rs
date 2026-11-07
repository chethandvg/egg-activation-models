// SPDX-License-Identifier: PolyForm-Noncommercial-1.0.0
// SPDX-FileCopyrightText: 2026 Chethan Dandebala Venkatarama

//! Reading a measured fluorescence trace from CSV text.

use crate::{Result, positive, require};

/// The fields of one CSV line: separated by commas, and a field that starts
/// with `"` is quoted (`""` inside it is one `"`), as Python's `csv.reader`
/// reads them by default.
fn fields(line: &str) -> Vec<String> {
    let mut out = vec![String::new()];
    let mut quoted = false;
    let mut chars = line.chars().peekable();
    while let Some(c) = chars.next() {
        let field = out.last_mut().expect("there is always a current field");
        match c {
            '"' if quoted && chars.peek() == Some(&'"') => {
                field.push('"');
                chars.next();
            }
            '"' if quoted => quoted = false,
            '"' if field.is_empty() => quoted = true,
            ',' if !quoted => out.push(String::new()),
            _ => field.push(c),
        }
    }
    out
}

/// A measured trace (for example a Fura-2 ratio or a Fluo-4 ΔF/F exported from
/// imaging software) from CSV `text`: `(t, v)` with `t` in seconds (column
/// `time_col` times `time_unit_s`) and `v` (column `value_col`) normalised to
/// [0, 1) by `(v − min)/(max − min + 10⁻¹²)`.
///
/// Rows whose time or value is not a finite number (a header, a blank line,
/// `nan`) are skipped, whole. Numbers may have spaces around them. At least one
/// row must remain, and `time_unit_s` must be finite and greater than 0.
///
/// The toolkit read a file path; this reads the text, so that it also works in
/// the browser. Unlike the toolkit, a row is skipped only as a whole (the
/// toolkit kept the time of a row whose value did not parse, so that `t` and
/// `v` could end up of different lengths), and non-finite numbers are skipped
/// rather than turning every normalised value into NaN.
pub fn load_trace_csv(
    text: &str,
    time_col: usize,
    value_col: usize,
    time_unit_s: f64,
) -> Result<(Vec<f64>, Vec<f64>)> {
    positive("time_unit_s", time_unit_s)?;
    let (mut t, mut v) = (Vec::new(), Vec::new());
    for line in text.split(['\r', '\n']) {
        let row = fields(line);
        let number = |i: usize| {
            row.get(i)
                .and_then(|f| f.trim().parse::<f64>().ok())
                .filter(|x| x.is_finite())
        };
        if let (Some(time), Some(value)) = (number(time_col), number(value_col)) {
            let seconds = time * time_unit_s;
            if seconds.is_finite() {
                t.push(seconds);
                v.push(value);
            }
        }
    }
    require(
        !v.is_empty(),
        "text",
        0.0,
        "CSV with at least one row of a finite time and value (rows read)",
    )?;
    let (lo, hi) = v
        .iter()
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), &x| {
            (lo.min(x), hi.max(x))
        });
    let scale = (hi - lo) + 1e-12;
    v.iter_mut().for_each(|x| *x = (*x - lo) / scale);
    Ok((t, v))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fields_follow_python_csv_quoting() {
        assert_eq!(
            fields(r#"1,"2,5","a""b",,x"#),
            ["1", "2,5", "a\"b", "", "x"]
        );
        assert_eq!(fields(""), [""]);
    }

    #[test]
    fn rows_are_skipped_whole() {
        let (t, v) = load_trace_csv("t,f\n0,1\n1,oops\n2,3\nnan,4\n", 0, 1, 1.0).unwrap();
        assert_eq!(t, [0.0, 2.0]);
        assert_eq!(v.len(), 2);
        assert_eq!(
            load_trace_csv("t,f\n", 0, 1, 1.0).unwrap_err().name(),
            "text"
        );
    }
}
