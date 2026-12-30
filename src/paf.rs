//! Reading PAF: plain, gzip, BGZF or zstd (sniffed), from a file or stdin.

use anyhow::{Context, Result, bail};
use mmat::paf::Record;
use std::io::{BufRead, BufReader};
use std::path::Path;

/// Calls `each` with every record of `path` (`-` for stdin) and its line.
/// Empty lines and `#` lines are passed over, as are unmapped queries
/// (target `*`).
///
/// # Errors
///
/// If the file cannot be read, a line is not PAF, an alignment's ends are not
/// within its sequences, or `each` returns an error. The message names the
/// file and the line.
pub fn read(path: &Path, threads: usize, mut each: impl FnMut(Record, &str) -> Result<()>) -> Result<()> {
    let what = if path.as_os_str() == "-" { "stdin".to_string() } else { path.display().to_string() };
    let (src, _) = mmft::io::input::open(path, threads).with_context(|| format!("cannot open {what}"))?;
    let mut src = BufReader::with_capacity(1 << 20, src);
    let (mut line, mut n) = (String::new(), 0u64);
    loop {
        line.clear();
        if src.read_line(&mut line).with_context(|| format!("cannot read {what} after line {n}"))? == 0 {
            return Ok(());
        }
        n += 1;
        let l = line.trim_end_matches(['\n', '\r']);
        if l.is_empty() || l.starts_with('#') {
            continue;
        }
        let at = || format!("{what}, line {n}");
        // an unmapped query has '*' for its target, and may have '*' for its strand and numbers
        if l.split('\t').nth(5) == Some("*") {
            continue;
        }
        let r: Record = l.parse().with_context(at)?;
        if r.query_start > r.query_end || r.query_end > r.query_len || r.target_start > r.target_end || r.target_end > r.target_len {
            bail!("{}: the alignment's ends are not within its sequences", at());
        }
        each(r, l).with_context(at)?;
    }
}
