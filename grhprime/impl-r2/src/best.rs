//! The release carries the calibration table, so decisions do not depend on the cwd.
use crate::{Method, SHORT_MAX_BITS};
use std::sync::OnceLock;

const CSV: &str = include_str!("../bench/results-2b2/single/dispatch.csv");
const WIDTHS: [usize; 9] = [512, 768, 1024, 1536, 2048, 3072, 4096, 8192, 16384];

fn table() -> Result<&'static [[Method; 3]; 9], &'static str> {
    static TABLE: OnceLock<Result<[[Method; 3]; 9], &'static str>> = OnceLock::new();
    TABLE
        .get_or_init(|| {
            let mut measured = [[false; 3]; 9];
            let mut choices = [[Method::Sqft3; 3]; 9];
            let mut rows = CSV.lines();
            if rows.next() != Some("bits,class,method") {
                return Err("invalid dispatch table header");
            }
            for row in rows {
                let mut fields = row.split(',');
                let bits = fields.next().and_then(|v| v.parse::<usize>().ok());
                let i = WIDTHS
                    .iter()
                    .position(|&w| Some(w) == bits)
                    .ok_or("invalid dispatch width")?;
                let j = match fields.next() {
                    Some("phi8") => 0,
                    Some("phi4") => 1,
                    Some("s7") => 2,
                    _ => return Err("invalid dispatch class"),
                };
                choices[i][j] = match fields.next() {
                    Some("ours-short") => Method::Ours,
                    Some("sqft3") => Method::Sqft3,
                    _ => return Err("invalid dispatch method"),
                };
                if measured[i][j] || fields.next().is_some() {
                    return Err("invalid dispatch row");
                }
                measured[i][j] = true;
            }
            if !measured.iter().flatten().all(|&cell| cell) {
                return Err("best dispatch has not been calibrated");
            }
            Ok(choices)
        })
        .as_ref()
        .map_err(|&e| e)
}

pub(super) fn select(bits: usize, residue: u64) -> Result<(Method, &'static str), &'static str> {
    // Short-base bounds end at the stated proof limit. SQFT3 covers larger inputs.
    if bits > SHORT_MAX_BITS {
        return Ok((Method::Sqft3, "sqft3"));
    }
    // For intermediate widths, use the nearest measured size, breaking ties downward.
    let i = (0..WIDTHS.len())
        .min_by_key(|&i| bits.abs_diff(WIDTHS[i]))
        .unwrap();
    let (j, branch) = match residue {
        1 => (0, "Phi8"),
        5 => (1, "Phi4"),
        _ => (2, "S7"),
    };
    let method = table()?[i][j];
    Ok((
        method,
        if method == Method::Sqft3 {
            "sqft3"
        } else {
            branch
        },
    ))
}
