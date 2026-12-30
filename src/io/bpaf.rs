//! Tandem records from ULTRA BPAF output (`ultra --bpaf`).
//!
//! BPAF holds each repeat, or each sub-repeat of a split repeat, aligned to
//! its own unit, so divergence is counted against the unit that stretch of
//! sequence actually repeats.  The other ULTRA formats give one consensus and
//! one set of counts for the whole call, which overstates the divergence of
//! calls that hold several units.
//!
//! The alignment does not store the sequence's bases; they come from the genome.

use std::collections::HashMap;
use std::path::Path;

use bpaf_format::v1::Reader;
use bpaf_format::{Record, SequenceSource, Strand, TagValue};

use super::fasta::{self, FastaSink};
use super::tandem::{Counts, TandemRow};

pub const MAGIC: &[u8] = b"BPAF\x01";

/// One (sub-)repeat with its alignment tallied.
struct Part {
    start: u32,
    end: u32,
    /// Unit, `N` at positions ULTRA left unresolved.
    unit: Vec<u8>,
    call: Option<String>,
    substitutions: u32,
    insertions: u32,
    deletions: u32,
    columns: u32,
    /// Genome bases (A, C, G, T) aligned to each unresolved unit position.
    tally: HashMap<usize, [u32; 4]>,
    /// Length of the longest sub-repeat joined into this one.
    longest: u32,
}

fn base_index(b: u8) -> Option<usize> {
    b"ACGT".iter().position(|&x| x == b.to_ascii_uppercase())
}

fn complement(b: u8) -> u8 {
    bpaf_format::complement(b)
}

/// The sequence being scanned, as the query source of the alignments.
struct Chrom<'a>(&'a [u8]);

impl SequenceSource for Chrom<'_> {
    fn get(&self, id: &str, start: u64, end: u64, _strand: Strand) -> bpaf_format::Result<String> {
        let (s, e) = (start as usize, end as usize);
        if s == 0 || e < s || e > self.0.len() {
            return Err(bpaf_format::Error::SpanMismatch(format!(
                "{id}:{start}-{end} is outside the sequence; was the BPAF file made from this genome?"
            )));
        }
        Ok(String::from_utf8_lossy(&self.0[s - 1..e]).into_owned())
    }

    fn sequence_len(&self, _id: &str) -> bpaf_format::Result<Option<u64>> {
        Ok(Some(self.0.len() as u64))
    }
}

/// Count the columns of one aligned record.
fn tally(rec: &Record, query: &str, unit_row: &str, unit_len: usize) -> Part {
    let mut q: Vec<u8> = query.bytes().map(|b| b.to_ascii_uppercase()).collect();
    let mut t: Vec<u8> = unit_row.bytes().map(|b| b.to_ascii_uppercase()).collect();
    // Count on the unit's forward strand.
    if rec.orient_c {
        for row in [&mut q, &mut t] {
            row.reverse();
            for b in row.iter_mut().filter(|b| **b != b'-') {
                *b = complement(*b);
            }
        }
    }
    let mut part = Part {
        start: rec.query_start as u32 - 1,
        end: rec.query_end as u32,
        unit: vec![b'N'; unit_len],
        call: rec.tags.iter().find(|(n, _)| n == "call").map(|(_, v)| match v {
            TagValue::Text(s) => s.clone(),
            other => other.to_string(),
        }),
        substitutions: 0,
        insertions: 0,
        deletions: 0,
        columns: 0,
        tally: HashMap::new(),
        longest: (rec.query_end - rec.query_start + 1) as u32,
    };
    let mut pos = rec.target_start as usize - 1;
    for (&a, &b) in q.iter().zip(&t) {
        if b == b'-' {
            part.insertions += 1;
            continue;
        }
        let col = pos % unit_len;
        pos += 1;
        part.unit[col] = b;
        if a == b'-' {
            part.deletions += 1;
            continue;
        }
        part.columns += 1;
        if b == b'N' {
            if let Some(i) = base_index(a) {
                part.tally.entry(col).or_default()[i] += 1;
            }
        } else if a != b {
            part.substitutions += 1;
        }
    }
    part
}

fn is_rotation(a: &[u8], b: &[u8]) -> bool {
    a.len() == b.len() && !a.is_empty() && (0..a.len()).any(|k| a[k..] == b[..a.len() - k] && a[..k] == b[a.len() - k..])
}

/// Fill the unresolved positions of a unit: from a rotation of a resolved unit
/// of the same length in the same call, else with the commonest base aligned to
/// each.  Mismatches at the filled positions are added.  False if a position
/// has nothing to go by.
fn resolve(part: &mut Part, siblings: &[Vec<u8>]) -> bool {
    let open: Vec<usize> = (0..part.unit.len()).filter(|&i| part.unit[i] == b'N').collect();
    if open.is_empty() {
        return true;
    }
    let cost = |unit: &[u8], tally: &HashMap<usize, [u32; 4]>| -> u32 {
        open.iter()
            .filter_map(|i| tally.get(i).zip(base_index(unit[*i])))
            .map(|(t, b)| t.iter().sum::<u32>() - t[b])
            .sum()
    };
    let p = part.unit.len();
    let from_sibling = siblings
        .iter()
        .filter(|s| s.len() == p)
        .flat_map(|s| (0..p).map(move |k| [&s[k..], &s[..k]].concat()))
        .filter(|r| (0..p).all(|i| part.unit[i] == b'N' || part.unit[i] == r[i]))
        .min_by_key(|r| cost(r, &part.tally));
    let filled = match from_sibling {
        Some(unit) => unit,
        None => {
            let mut unit = part.unit.clone();
            for &i in &open {
                let Some(t) = part.tally.get(&i) else { return false };
                let best = (0..4).rev().max_by_key(|&b| t[b]).unwrap_or(0);
                unit[i] = b"ACGT"[best];
            }
            unit
        }
    };
    part.substitutions += cost(&filled, &part.tally);
    part.unit = filled;
    true
}

/// Resolve units, join neighbouring sub-repeats of one call whose units are
/// rotations of one another, and drop records no longer than one unit.
fn finish_sequence(mut parts: Vec<Part>) -> Vec<Part> {
    let mut siblings: HashMap<String, Vec<Vec<u8>>> = HashMap::new();
    for p in &parts {
        if let Some(call) = &p.call {
            if !p.unit.contains(&b'N') {
                siblings.entry(call.clone()).or_default().push(p.unit.clone());
            }
        }
    }
    parts.sort_by_key(|p| (p.start, p.end));
    let mut out: Vec<Part> = Vec::with_capacity(parts.len());
    for mut p in parts {
        let known = p.call.as_ref().and_then(|c| siblings.get(c)).map_or(&[][..], |v| v);
        if !resolve(&mut p, known) {
            continue;
        }
        match out.last_mut() {
            Some(last)
                if p.call.is_some()
                    && last.call == p.call
                    && last.end == p.start
                    && is_rotation(&last.unit, &p.unit) =>
            {
                if p.end - p.start > last.longest {
                    last.longest = p.end - p.start;
                    last.unit = p.unit;
                }
                last.end = p.end;
                last.substitutions += p.substitutions;
                last.insertions += p.insertions;
                last.deletions += p.deletions;
                last.columns += p.columns;
            }
            _ => out.push(p),
        }
    }
    out.retain(|p| (p.end - p.start) as usize > p.unit.len());
    out
}

struct Sink<'a> {
    reader: &'a Reader,
    targets: bpaf_format::v1::Sequences<'a>,
    by_seq: HashMap<String, Vec<Record>>,
    name: String,
    bases: Vec<u8>,
    done: Vec<(String, Vec<Part>)>,
}

impl Sink<'_> {
    fn part(&self, rec: &Record) -> bpaf_format::Result<Part> {
        let unit_len = self
            .reader
            .target_info(&rec.target_id)
            .and_then(|i| i.length)
            .map(|l| l as usize)
            .filter(|&l| l > 0)
            .ok_or_else(|| bpaf_format::Error::InvalidRecord(format!("no unit for {}", rec.target_id)))?;
        let (q, t) = rec.reconstruct(&Chrom(&self.bases), &self.targets)?;
        Ok(tally(rec, &q, &t, unit_len))
    }
}

impl FastaSink for Sink<'_> {
    fn start_seq(&mut self, name: &str) {
        self.name = name.to_string();
        self.bases.clear();
    }

    #[inline]
    fn base(&mut self, class: u8) {
        self.bases.push(b"ACGTN"[class as usize]);
    }

    fn end_seq(&mut self) {
        // A duplicated sequence name means its first record.
        let Some(records) = self.by_seq.remove(&self.name) else { return };
        let parts = records
            .iter()
            .map(|r| self.part(r))
            .collect::<bpaf_format::Result<Vec<_>>>()
            .unwrap_or_else(|e| {
                log::error!("BPAF alignment on {:?}: {}", self.name, e);
                std::process::exit(1);
            });
        self.done.push((self.name.clone(), finish_sequence(parts)));
    }
}

/// Call `row` for every tandem record of the BPAF file `path`, whose sequences
/// are those of `genome`.
pub fn for_each_record(path: &Path, genome: &Path, mut row: impl FnMut(TandemRow)) -> Result<(), String> {
    let err = |e: bpaf_format::Error| format!("{:?}: {}", path, e);
    let reader = Reader::from_path(path).map_err(err)?;
    let mut by_seq: HashMap<String, Vec<Record>> = HashMap::new();
    for rec in reader.records() {
        let rec = rec.map_err(err)?;
        by_seq.entry(rec.query_id.clone()).or_default().push(rec);
    }
    let targets = reader.target_sequences().map_err(err)?;
    let mut sink = Sink { reader: &reader, targets, by_seq, name: String::new(), bases: Vec::new(), done: Vec::new() };
    fasta::scan(genome, &mut sink);
    if !sink.by_seq.is_empty() {
        log::warn!("{} sequences of {:?} are not in the genome; their repeats are ignored",
            sink.by_seq.len(), path);
    }
    for (seq, parts) in &sink.done {
        for p in parts {
            let unit = std::str::from_utf8(&p.unit).expect("unit is ASCII");
            let cols = p.columns.max(1) as f64;
            row(TandemRow {
                seq,
                start: p.start,
                end: p.end,
                period: p.unit.len() as u32,
                unit: Some(unit),
                counts: Some(Counts {
                    copies: (p.end - p.start) as f64 / p.unit.len() as f64,
                    div: 100.0 * p.substitutions as f64 / cols,
                    indel: 100.0 * (p.insertions + p.deletions) as f64 / cols,
                }),
            });
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn part(start: u32, end: u32, unit: &str, call: &str, substitutions: u32) -> Part {
        Part {
            start,
            end,
            unit: unit.as_bytes().to_vec(),
            call: Some(call.to_string()),
            substitutions,
            insertions: 0,
            deletions: 0,
            columns: end - start,
            tally: HashMap::new(),
            longest: end - start,
        }
    }

    #[test]
    fn rotations() {
        assert!(is_rotation(b"AGAT", b"ATAG"));
        assert!(!is_rotation(b"AGAT", b"AGAA"));
        assert!(!is_rotation(b"AG", b"AGAG"));
    }

    #[test]
    fn unresolved_positions_come_from_a_sibling_then_the_genome() {
        let mut a = part(0, 20, "ANAT", "1", 0);
        a.tally.insert(1, [0, 1, 3, 0]);
        assert!(resolve(&mut a, &[b"ATAG".to_vec()]));
        assert_eq!((a.unit.as_slice(), a.substitutions), (&b"AGAT"[..], 1));
        let mut b = part(0, 20, "ANAT", "1", 0);
        b.tally.insert(1, [0, 5, 3, 0]);
        assert!(resolve(&mut b, &[]));
        assert_eq!((b.unit.as_slice(), b.substitutions), (&b"ACAT"[..], 3));
        assert!(!resolve(&mut part(0, 20, "ANAT", "1", 0), &[]));
    }

    #[test]
    fn neighbouring_rotations_of_one_call_join() {
        let got = finish_sequence(vec![
            part(10, 30, "AGAT", "1", 1),
            part(30, 70, "GATA", "1", 2),
            part(70, 90, "CCG", "1", 0),
            part(90, 93, "CCG", "2", 0),
        ]);
        let got: Vec<(u32, u32, &[u8], u32)> =
            got.iter().map(|p| (p.start, p.end, p.unit.as_slice(), p.substitutions)).collect();
        assert_eq!(got, vec![(10, 70, &b"GATA"[..], 3), (70, 90, &b"CCG"[..], 0)]);
    }
}
