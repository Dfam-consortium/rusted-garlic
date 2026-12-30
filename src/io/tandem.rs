//! Readers for tandem-repeat annotation files.
//!
//! Accepted formats, told apart by the first data line:
//!   - UCSC TRF BED (column 4 is `trf`)
//!   - ULTRA TSV (`ultra --tsv`, header starts `SeqID`)
//!   - ULTRA JSON (`ultra --json`, also written by `ultrafast`)
//!   - ULTRA BED (`ultra --bed`: sequence, start, end, consensus)
//!   - ULTRA BPAF (`ultra --bpaf`; needs the genome, see `io::bpaf`)
//!
//! All coordinates are 0-based half-open.

use std::io::BufRead;
use std::path::Path;

use serde::Deserialize;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TandemFormat {
    TrfBed,
    UltraTsv,
    UltraJson,
    UltraBed,
    UltraBpaf,
}

/// What the imitation profile needs to know about a call.
#[derive(Debug, Clone, Copy)]
pub struct Counts {
    /// Copy number of the unit.
    pub copies: f64,
    /// Percent divergence from the unit.
    pub div: f64,
    /// Percent of insertions plus deletions.
    pub indel: f64,
}

/// One line (or JSON entry) with usable coordinates.
#[derive(Debug)]
pub struct TandemRow<'a> {
    pub seq: &'a str,
    pub start: u32,
    pub end: u32,
    /// Unit length; 0 when the file does not say.
    pub period: u32,
    /// Repeat unit, when the file holds one made of A/C/G/T only.
    pub unit: Option<&'a str>,
    /// `None` when the file holds no divergence information.
    pub counts: Option<Counts>,
}

/// An ULTRA unit usable for imitation: A/C/G/T only (not `.`, not unresolved).
fn resolved(unit: &str) -> Option<&str> {
    (!unit.is_empty() && unit.bytes().all(|b| matches!(b.to_ascii_uppercase(), b'A' | b'C' | b'G' | b'T')))
        .then_some(unit)
}

/// ULTRA's counts as rates over the called bases.
fn ultra_counts(len: u32, period: u32, substitutions: f64, insertions: f64, deletions: f64) -> Counts {
    let len = len as f64;
    Counts {
        copies: len / period.max(1) as f64,
        div: 100.0 * substitutions / len,
        indel: 100.0 * (insertions + deletions) / len,
    }
}

pub fn detect_format(path: &Path) -> TandemFormat {
    use std::io::Read;
    let mut magic = Vec::new();
    let _ = super::open_reader(path).take(super::bpaf::MAGIC.len() as u64).read_to_end(&mut magic);
    if magic == super::bpaf::MAGIC {
        return TandemFormat::UltraBpaf;
    }
    for line in super::open_reader(path).lines() {
        let line = line.expect("Read error in tandem annotation file");
        let t = line.trim();
        if t.is_empty() || t.starts_with('#') {
            continue;
        }
        if t.starts_with('{') {
            return TandemFormat::UltraJson;
        }
        let f: Vec<&str> = t.split_ascii_whitespace().collect();
        if f[0] == "SeqID" {
            return TandemFormat::UltraTsv;
        }
        let is_unit = |u: &str| u == "." || u.bytes().all(|b| b"ACGTNacgtn*".contains(&b));
        if f.len() == 4 && f[1].parse::<u32>().is_ok() && f[2].parse::<u32>().is_ok() && is_unit(f[3]) {
            return TandemFormat::UltraBed;
        }
        return TandemFormat::TrfBed;
    }
    TandemFormat::TrfBed
}

#[derive(Deserialize)]
struct JsonFile {
    #[serde(rename = "Repeats")]
    repeats: Vec<JsonRepeat>,
}

#[derive(Deserialize)]
#[serde(rename_all = "PascalCase")]
struct JsonRepeat {
    sequence_name: String,
    start: u32,
    length: u32,
    period: u32,
    #[serde(default)]
    consensus: String,
    substitutions: Option<f64>,
    insertions: Option<f64>,
    deletions: Option<f64>,
}

/// Call `row` for every record of `path` that has usable coordinates, in file
/// order (by sequence and position for BPAF), and return the detected format.
/// `genome` is the FASTA the calls were made on; only BPAF needs it.
pub fn for_each_tandem(path: &Path, genome: Option<&Path>, mut row: impl FnMut(TandemRow)) -> TandemFormat {
    let format = detect_format(path);
    if format == TandemFormat::UltraBpaf {
        let genome = genome.expect("BPAF input needs the genome");
        super::bpaf::for_each_record(path, genome, row).unwrap_or_else(|e| {
            log::error!("{}", e);
            std::process::exit(1);
        });
        return format;
    }
    let reader = super::open_reader(path);
    let die = |msg: String| -> ! {
        log::error!("{:?}: {}", path, msg);
        std::process::exit(1);
    };

    if format == TandemFormat::UltraJson {
        // The first JSON value only: ULTRA prints a summary after it on stdout.
        let mut de = serde_json::Deserializer::from_reader(reader);
        let file = JsonFile::deserialize(&mut de)
            .unwrap_or_else(|e| die(format!("not readable as ULTRA JSON: {}", e)));
        for r in &file.repeats {
            let end = r.start.saturating_add(r.length);
            if end <= r.start {
                continue;
            }
            let counts = match (r.substitutions, r.insertions, r.deletions) {
                (Some(s), Some(i), Some(d)) => Some(ultra_counts(r.length, r.period, s, i, d)),
                _ => None,
            };
            row(TandemRow {
                seq: r.sequence_name.split_ascii_whitespace().next().unwrap_or(""),
                start: r.start,
                end,
                period: r.period,
                unit: resolved(&r.consensus),
                counts,
            });
        }
        return format;
    }

    // ULTRA TSV columns by header name.
    let mut consensus_col = None;
    let mut counts_cols = None;
    for line in reader.lines() {
        let line = line.expect("Read error in tandem annotation file");
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let f: Vec<&str> = line.split_ascii_whitespace().collect();
        if format == TandemFormat::UltraTsv && f[0] == "SeqID" {
            // With `--pval` the header reads `Score,PValue` as one column, as do the rows.
            let col = |name: &str| f.iter().position(|&c| c == name);
            consensus_col = col("Consensus");
            counts_cols = col("#substitutions").zip(col("#insertions")).zip(col("#deletions"));
            continue;
        }
        if f.len() < 3 {
            continue;
        }
        let (start, end) = match (f[1].parse::<u32>(), f[2].parse::<u32>()) {
            (Ok(s), Ok(e)) if e > s => (s, e),
            _ => continue,
        };
        let mut r = TandemRow { seq: f[0], start, end, period: 0, unit: None, counts: None };
        match format {
            // chrom start end trf period copies conssize %match %indel ... consensus
            TandemFormat::TrfBed if f.len() >= 9 && f[3] == "trf" => {
                r.period = f[4].parse().unwrap_or(0);
                r.unit = Some(f[f.len() - 1]);
                if let (Ok(copies), Ok(pct_match), Ok(indel)) =
                    (f[5].parse::<f64>(), f[7].parse::<f64>(), f[8].parse::<f64>())
                {
                    r.counts = Some(Counts { copies, div: 100.0 - pct_match, indel });
                }
            }
            TandemFormat::TrfBed => {
                if f.len() >= 9 {
                    log::warn!("TRF file line not in expected format: {}", line);
                }
            }
            TandemFormat::UltraTsv => {
                r.period = f.get(3).and_then(|v| v.parse().ok()).unwrap_or(0);
                r.unit = consensus_col.and_then(|c| f.get(c)).and_then(|u| resolved(u));
                if let Some(((s, i), d)) = counts_cols {
                    let num = |c: usize| f.get(c).and_then(|v| v.parse::<f64>().ok());
                    if let (Some(s), Some(i), Some(d)) = (num(s), num(i), num(d)) {
                        r.counts = Some(ultra_counts(end - start, r.period, s, i, d));
                    }
                }
            }
            TandemFormat::UltraBed => {
                if let Some(&u) = f.get(3) {
                    r.unit = resolved(u);
                    r.period = if u == "." { 0 } else { u.len() as u32 };
                }
            }
            TandemFormat::UltraJson | TandemFormat::UltraBpaf => unreachable!(),
        }
        row(r);
    }
    format
}

#[cfg(test)]
mod tests {
    use super::*;

    type Row = (String, u32, u32, u32, Option<String>, Option<(f64, f64, f64)>);

    fn read(test: &str, content: &str) -> (TandemFormat, Vec<Row>) {
        let path = std::env::temp_dir().join(format!("garlic_tandem_{}_{}", test, std::process::id()));
        std::fs::write(&path, content).unwrap();
        let mut rows = Vec::new();
        let fmt = for_each_tandem(&path, None, |r| {
            rows.push((r.seq.to_string(), r.start, r.end, r.period, r.unit.map(str::to_string),
                       r.counts.map(|c| (c.copies, c.div, c.indel))))
        });
        let _ = std::fs::remove_file(&path);
        (fmt, rows)
    }

    fn call(unit: &str, period: u32, counts: Option<(f64, f64, f64)>) -> Row {
        ("chr1".into(), 100, 200, period, Some(unit.into()), counts)
    }

    #[test]
    fn ultra_formats_agree() {
        let counts = Some((25.0, 10.0, 3.0));
        let tsv = read("tsv", "SeqID\tStart\tEnd\tPeriod\tScore\tConsensus\t#copies\t#substitutions\t#insertions\t#deletions\t#Subrepeats\tSubrepeatStarts\tSubrepeatConsensi\n\
            chr1\t100\t200\t4\t50.0\tAGAT\t25\t10\t2\t1\t1\t0\tAGAT\n");
        assert_eq!(tsv, (TandemFormat::UltraTsv, vec![call("AGAT", 4, counts)]));
        let json = read("json", "{\"Version\": \"0.5.0\", \"Parameters\": {\"x\": 1},\n\"Repeats\": [\n\
            {\"SequenceName\": \"chr1 desc\", \"Start\": 100, \"Length\": 100, \"Period\": 4, \"Score\": 50.0,\n\
            \"Copies\": 25, \"Substitutions\": 10, \"Insertions\": 2, \"Deletions\": 1, \"Consensus\": \"AGAT\"}]\n}\nAnnotation Coverage: 1\n");
        assert_eq!(json, (TandemFormat::UltraJson, vec![call("AGAT", 4, counts)]));
        let bed = read("bed", "chr1\t100\t200\tAGAT\n");
        assert_eq!(bed, (TandemFormat::UltraBed, vec![call("AGAT", 4, None)]));
    }

    #[test]
    fn tsv_without_counts_and_unresolved_units() {
        let (_, rows) = read("nocounts", "SeqID\tStart\tEnd\tPeriod\tScore\tConsensus\n\
            chr1\t100\t200\t4\t9\tAGNT\nchr1\t300\t400\t200\t9\t.\n");
        assert_eq!(rows.len(), 2);
        assert!(rows.iter().all(|r| r.4.is_none() && r.5.is_none()));
        assert_eq!(rows[1].3, 200);
    }

    #[test]
    fn trf_bed() {
        let (fmt, rows) = read("trf", "chr1 100 200 trf 4 25.0 4 90 3 50 25 25 25 25 2.0 AGAT\n");
        assert_eq!(fmt, TandemFormat::TrfBed);
        assert_eq!(rows, vec![call("AGAT", 4, Some((25.0, 10.0, 3.0)))]);
    }
}
