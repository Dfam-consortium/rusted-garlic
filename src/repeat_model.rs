/// Repeat profile model — built from RepeatMasker .align and TRF BED files.
///
/// Mirrors the Perl `profileRMAlign` / `profileTRF` / `parseRepeats` logic in
/// `createModel.pl`.  The profile is stored per GC bin (indexed 0..num_bins-1)
/// and serialised alongside the sequence model in the JSON model file.
use std::collections::{BTreeMap, HashMap};
use std::io::BufRead;
use std::path::Path;

use serde::{Deserialize, Serialize};

use crate::io::tandem::{for_each_tandem, Counts, TandemFormat};
use crate::io::IntervalMap;

// ---------------------------------------------------------------------------
// Data types
// ---------------------------------------------------------------------------

/// One interspersed (TE) repeat record — the fields needed to simulate an
/// evolved copy.
///
/// Serialized as a compact JSON array `[name, family, dir, div, ins, del, length, nfrg]`
/// rather than a named-field object, to avoid repeating field names across the
/// ~2 M records typically present in a genome model.
#[derive(Debug, Clone)]
pub struct TeRepeat {
    pub name: String,   // repeat name   e.g. "AluYa5"
    pub family: String, // class/family  e.g. "SINE/Alu"
    pub dir: char,      // strand        '+' or '-'
    pub div: f64,       // max % divergence across fragments
    pub ins: f64,       // max % insertion rate
    pub del: f64,       // max % deletion rate
    pub length: u32,    // consensus length spanned (end - start of repeat coords)
    pub nfrg: u32,      // number of fragments (1 = unfragmented)
}

impl Serialize for TeRepeat {
    fn serialize<S: serde::Serializer>(&self, s: S) -> Result<S::Ok, S::Error> {
        use serde::ser::SerializeSeq;
        let mut seq = s.serialize_seq(Some(8))?;
        seq.serialize_element(&self.name)?;
        seq.serialize_element(&self.family)?;
        seq.serialize_element(&self.dir.to_string())?;
        seq.serialize_element(&self.div)?;
        seq.serialize_element(&self.ins)?;
        seq.serialize_element(&self.del)?;
        seq.serialize_element(&self.length)?;
        seq.serialize_element(&self.nfrg)?;
        seq.end()
    }
}

impl<'de> Deserialize<'de> for TeRepeat {
    fn deserialize<D: serde::Deserializer<'de>>(d: D) -> Result<Self, D::Error> {
        struct V;
        impl<'de> serde::de::Visitor<'de> for V {
            type Value = TeRepeat;
            fn expecting(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
                f.write_str("[name, family, dir, div, ins, del, length, nfrg]")
            }
            fn visit_seq<A: serde::de::SeqAccess<'de>>(self, mut s: A) -> Result<TeRepeat, A::Error> {
                use serde::de::Error;
                let name:   String = s.next_element()?.ok_or_else(|| A::Error::invalid_length(0, &self))?;
                let family: String = s.next_element()?.ok_or_else(|| A::Error::invalid_length(1, &self))?;
                let dirs:   String = s.next_element()?.ok_or_else(|| A::Error::invalid_length(2, &self))?;
                let dir = dirs.chars().next().ok_or_else(|| A::Error::custom("empty dir"))?;
                let div:    f64    = s.next_element()?.ok_or_else(|| A::Error::invalid_length(3, &self))?;
                let ins:    f64    = s.next_element()?.ok_or_else(|| A::Error::invalid_length(4, &self))?;
                let del:    f64    = s.next_element()?.ok_or_else(|| A::Error::invalid_length(5, &self))?;
                let length: u32    = s.next_element()?.ok_or_else(|| A::Error::invalid_length(6, &self))?;
                let nfrg:   u32    = s.next_element()?.ok_or_else(|| A::Error::invalid_length(7, &self))?;
                Ok(TeRepeat { name, family, dir, div, ins, del, length, nfrg })
            }
        }
        d.deserialize_seq(V)
    }
}

/// One simple/tandem repeat record.
///
/// Serialized as a compact JSON array `[consensus, dir, copy_num, div, indel]`.
#[derive(Debug, Clone)]
pub struct SimpleRepeat {
    pub consensus: String, // repeat unit e.g. "AGAT"
    pub dir: char,         // canonical strand after revcomp check
    pub copy_num: f64,     // TRF copy number (BED column 6; Perl $period / $exp)
    pub div: f64,          // divergence (100 - percent_match from TRF)
    pub indel: f64,        // indel rate from TRF
}

impl Serialize for SimpleRepeat {
    fn serialize<S: serde::Serializer>(&self, s: S) -> Result<S::Ok, S::Error> {
        use serde::ser::SerializeSeq;
        let mut seq = s.serialize_seq(Some(5))?;
        seq.serialize_element(&self.consensus)?;
        seq.serialize_element(&self.dir.to_string())?;
        seq.serialize_element(&self.copy_num)?;
        seq.serialize_element(&self.div)?;
        seq.serialize_element(&self.indel)?;
        seq.end()
    }
}

impl<'de> Deserialize<'de> for SimpleRepeat {
    fn deserialize<D: serde::Deserializer<'de>>(d: D) -> Result<Self, D::Error> {
        struct V;
        impl<'de> serde::de::Visitor<'de> for V {
            type Value = SimpleRepeat;
            fn expecting(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
                f.write_str("[consensus, dir, copy_num, div, indel]")
            }
            fn visit_seq<A: serde::de::SeqAccess<'de>>(self, mut s: A) -> Result<SimpleRepeat, A::Error> {
                use serde::de::Error;
                let consensus: String = s.next_element()?.ok_or_else(|| A::Error::invalid_length(0, &self))?;
                let dirs:      String = s.next_element()?.ok_or_else(|| A::Error::invalid_length(1, &self))?;
                let dir = dirs.chars().next().ok_or_else(|| A::Error::custom("empty dir"))?;
                let copy_num:  f64    = s.next_element()?.ok_or_else(|| A::Error::invalid_length(2, &self))?;
                let div:       f64    = s.next_element()?.ok_or_else(|| A::Error::invalid_length(3, &self))?;
                let indel:     f64    = s.next_element()?.ok_or_else(|| A::Error::invalid_length(4, &self))?;
                Ok(SimpleRepeat { consensus, dir, copy_num, div, indel })
            }
        }
        d.deserialize_seq(V)
    }
}

/// The full repeat profile for one genome, indexed by GC bin.
#[derive(Debug, Serialize, Deserialize)]
pub struct RepeatModel {
    /// `te_profile[gc_bin]` = all TE records assigned to that bin
    pub te_profile: Vec<Vec<TeRepeat>>,
    /// `simple_profile[gc_bin]` = all simple repeat records assigned to that bin
    pub simple_profile: Vec<Vec<SimpleRepeat>>,
    /// `insert_table[gc_bin][outer_type#family][inner_type#family]` = frequency
    /// (BTreeMap: deterministic serialization and sampling order)
    pub insert_table: Vec<BTreeMap<String, BTreeMap<String, f64>>>,
}

impl RepeatModel {
    pub fn new(num_bins: usize) -> Self {
        RepeatModel {
            te_profile: vec![Vec::new(); num_bins],
            simple_profile: vec![Vec::new(); num_bins],
            insert_table: vec![BTreeMap::new(); num_bins],
        }
    }

    pub fn te_count(&self) -> usize {
        self.te_profile.iter().map(|v| v.len()).sum()
    }

    pub fn simple_count(&self) -> usize {
        self.simple_profile.iter().map(|v| v.len()).sum()
    }
}

// ---------------------------------------------------------------------------
// GC bin lookup helper
// ---------------------------------------------------------------------------

/// TE GC-bin position as GARLIC 1.4 `profileRMAlign` (`--perl_compat`):
/// `ini + int((end - ini) / 2)` with Perl's 1-based `ini`, used as a 0-based
/// position.  Takes 0-based half-open coordinates.
fn perl_mid(ini: u32, end: u32) -> u32 {
    let ini1 = ini + 1;
    ini1 + end.saturating_sub(ini1) / 2
}

/// Returns the smoothed GC bin index for a given (seq_id, 0-based position).
/// Returns None when the chromosome is unknown, the window is out of range, or
/// the window has no bin (the "no A/C/G/T" sentinel `num_bins`, e.g. a repeat
/// lying entirely in hard-masked sequence).
pub fn get_gc_bin(
    chrom_gc_bins: &HashMap<String, Vec<u32>>,
    seq_id: &str,
    pos: u32,
    win_size: u32,
    num_bins: usize,
) -> Option<u32> {
    let bins = chrom_gc_bins.get(seq_id)?;
    let win = (pos / win_size) as usize;
    bins.get(win).copied().filter(|&b| (b as usize) < num_bins)
}

/// Windows looked at on each side for one that is not mostly tandem repeat.
const GC_REACH: usize = 50;

/// Bases of `[start, end)` covered by the sorted, merged interval list.
pub(crate) fn covered(intervals: &[(u32, u32)], start: u32, end: u32) -> u32 {
    let mut i = intervals.partition_point(|&(_, e)| e <= start);
    let mut cov = 0;
    while i < intervals.len() && intervals[i].0 < end {
        cov += intervals[i].1.min(end) - intervals[i].0.max(start);
        i += 1;
    }
    cov
}

/// GC class of the surroundings of `[ini, end)`: the nearest window on each
/// side, starting with the call's own first and last window, that is less than
/// half tandem repeat; the two are averaged.  A long array otherwise files
/// itself under the GC of its own unit.
pub(crate) fn flank_gc_bin(
    bins: &[u32],
    tandem: &[(u32, u32)],
    ini: u32,
    end: u32,
    win: u32,
    num_bins: usize,
) -> Option<u32> {
    let usable = |w: usize| {
        let b = *bins.get(w)?;
        let ws = w as u32 * win;
        ((b as usize) < num_bins && 2 * covered(tandem, ws, ws.saturating_add(win)) < win).then_some(b)
    };
    let (lo, hi) = ((ini / win) as usize, ((end - 1) / win) as usize);
    let left = (0..=GC_REACH).filter_map(|d| lo.checked_sub(d)).find_map(usable);
    let right = (0..=GC_REACH).find_map(|d| usable(hi + d));
    match (left, right) {
        (Some(a), Some(b)) => Some((a + b + 1) / 2),
        (Some(a), None) | (None, Some(a)) => Some(a),
        (None, None) => bins.get(lo).copied().filter(|&b| (b as usize) < num_bins),
    }
}

// ---------------------------------------------------------------------------
// Interval filter helpers
// ---------------------------------------------------------------------------

/// Returns true if [start, end) overlaps any interval in the sorted list.
/// Requires the list to be sorted and non-overlapping (output of sort_and_merge).
fn overlaps_any(intervals: &[(u32, u32)], start: u32, end: u32) -> bool {
    if intervals.is_empty() || end <= start {
        return false;
    }
    // First interval whose end is > start (the first candidate that could overlap).
    let pos = intervals.partition_point(|&(_, e)| e <= start);
    pos < intervals.len() && intervals[pos].0 < end
}

/// Returns true if [start, end) is fully contained within any interval in the sorted list.
/// Requires the list to be sorted and non-overlapping (output of sort_and_merge).
fn contained_in_any(intervals: &[(u32, u32)], start: u32, end: u32) -> bool {
    if intervals.is_empty() || end <= start {
        return false;
    }
    // Last interval whose start is <= start.
    let pos = intervals.partition_point(|&(s, _)| s <= start);
    if pos == 0 {
        return false;
    }
    intervals[pos - 1].1 >= end
}

// ---------------------------------------------------------------------------
// Repeat TSV profiler
// ---------------------------------------------------------------------------

/// Round to two decimals exactly as the `%.2f` text of a GARLIC repeat record
/// would, so profiled rates match what the Perl data files hold.
fn round2(x: f64) -> f64 {
    format!("{:.2}", x).parse().unwrap_or(x)
}

/// Parse a rusted-garlic repeat annotation TSV and populate `model` with
/// TE repeat records and the nested-insert table.
///
/// Expected columns (tab-separated, 0-based half-open coordinates):
///   chrom  start  end  name  family  strand  div  ins  del  cons_start  cons_end  rep_id
///
/// Rows sharing a `rep_id` on the same sequence are fragments of one repeat
/// instance; ids are not compared across sequences, so they may restart on
/// each one.  When `rep_id` is `.` each row is treated as an independent
/// unfragmented element (no fragment assembly, no nesting detection).
///
/// Rows with fewer than 12 fields, unparsable coordinates or `end <= start`
/// are not profiled.
///
/// `gene_filter`: when provided, TE instances that overlap any interval in this
/// map are excluded from the TE profile (intron filter).
///
/// Returns an `IntervalMap` of the genomic intervals of all rows with usable
/// coordinates (sorted, merged per chromosome): the TE mask for k-mer counting,
/// also used by `profile_trf` to exclude tandem repeats that fall entirely
/// within a TE.
pub fn profile_repeats(
    path: impl AsRef<Path>,
    chrom_gc_bins: &HashMap<String, Vec<u32>>,
    win_size: u32,
    num_bins: usize,
    model: &mut RepeatModel,
    gene_filter: Option<&IntervalMap>,
    perl_compat: bool,
) -> IntervalMap {
    let reader = crate::io::open_reader(path.as_ref());
    // Position that picks a TE's GC bin: the midpoint of its span, or Perl's.
    let te_pos = |ini: u32, end: u32| {
        if perl_compat { perl_mid(ini, end) } else { ini + end.saturating_sub(ini) / 2 }
    };
    let in_gene = |seq_id: &str, ini: u32, end: u32| {
        gene_filter
            .and_then(|gf| gf.get(seq_id))
            .map_or(false, |ivs| overlaps_any(ivs, ini, end))
    };

    /// A repeat type (`name#family`), stored once and referred to by index.
    struct RepType {
        name: String,
        family: String,
    }
    /// One repeat instance, accumulated over its fragments.
    struct Instance {
        rep_type: u32,
        dir: char,
        div: f64,      // max over fragments
        ins: f64,      // max over fragments
        del: f64,      // max over fragments
        rini: u32,     // lowest consensus start
        rend: u32,     // highest consensus end
        nfrg: u32,
        ini: u32,      // genomic start of the first fragment (0-based)
        end: u32,      // latest genomic end (0-based half-open)
        last_end: u32, // end of the last fragment read (Perl's 'end')
        last_row: usize,
    }
    impl Instance {
        fn te_repeat(&self, types: &[RepType]) -> TeRepeat {
            let t = &types[self.rep_type as usize];
            TeRepeat {
                name: t.name.clone(),
                family: t.family.clone(),
                dir: self.dir,
                div: self.div,
                ins: self.ins,
                del: self.del,
                length: self.rend.saturating_sub(self.rini),
                nfrg: self.nfrg,
            }
        }
    }
    const NO_TYPE: u32 = u32::MAX;

    let mut types: Vec<RepType> = Vec::new();
    let mut type_ids: HashMap<String, u32> = HashMap::new();
    let mut type_key = String::new();
    // Per sequence: its name and its instances by rep_id.
    let mut seqs: Vec<(String, HashMap<String, Instance>)> = Vec::new();
    let mut seq_ids: HashMap<String, usize> = HashMap::new();
    // All TE genomic intervals, for profile_trf.
    let mut te_intervals: IntervalMap = IntervalMap::new();
    // Repeat type of every data row (NO_TYPE for a skipped row).  Rows lying
    // between two fragments of one instance are nested inside it.
    let mut row_types: Vec<u32> = Vec::new();
    // insert_counts[gc_bin][(outer type, inner type)] = count
    let mut insert_counts: Vec<HashMap<(u32, u32), u32>> = vec![HashMap::new(); num_bins];
    let mut skipped_lines: usize = 0;

    for raw in reader.lines() {
        let line = raw.expect("Read error in repeat TSV");
        let trimmed = line.trim();
        if trimmed.is_empty() || trimmed.starts_with('#') {
            continue;
        }

        let cur_row = row_types.len();
        row_types.push(NO_TYPE);

        let mut cols = trimmed.split('\t');
        let mut f = [""; 12];
        let mut n_fields = 0;
        for slot in f.iter_mut() {
            match cols.next() {
                Some(v) => {
                    *slot = v;
                    n_fields += 1;
                }
                None => break,
            }
        }
        let coords = (f[1].parse::<u32>(), f[2].parse::<u32>());
        let (ini, end) = match coords {
            (Ok(ini), Ok(end)) if n_fields >= 3 && end > ini => (ini, end),
            _ => {
                skipped_lines += 1;
                continue;
            }
        };
        // Every row with usable coordinates is masked, profiled or not.
        match te_intervals.get_mut(f[0]) {
            Some(ivs) => ivs.push((ini, end)),
            None => {
                te_intervals.insert(f[0].to_string(), vec![(ini, end)]);
            }
        }
        if n_fields < 12 {
            skipped_lines += 1;
            continue;
        }
        let seq_id    = f[0];
        let name      = f[3];
        let family    = f[4];
        let dir       = f[5].chars().next().unwrap_or('+');
        let div       = round2(f[6].parse().unwrap_or(0.0));
        let ins       = round2(f[7].parse().unwrap_or(0.0));
        let del       = round2(f[8].parse().unwrap_or(0.0));
        let rini: u32 = f[9].parse().unwrap_or(0);
        let rend: u32 = f[10].parse().unwrap_or(0);
        let rep_id    = f[11];

        type_key.clear();
        type_key.push_str(name);
        type_key.push('#');
        type_key.push_str(family);
        let rep_type = match type_ids.get(type_key.as_str()) {
            Some(&t) => t,
            None => {
                let t = types.len() as u32;
                types.push(RepType { name: name.to_string(), family: family.to_string() });
                type_ids.insert(type_key.clone(), t);
                t
            }
        };
        row_types[cur_row] = rep_type;

        let fragment = Instance {
            rep_type, dir, div, ins, del, rini, rend, nfrg: 1,
            ini, end, last_end: end, last_row: cur_row,
        };

        // When rep_id is "." treat as independent — no fragment assembly or nesting.
        if rep_id == "." {
            if in_gene(seq_id, ini, end) {
                continue;
            }
            if let Some(gc) = get_gc_bin(chrom_gc_bins, seq_id, te_pos(ini, end), win_size, num_bins) {
                model.te_profile[gc as usize].push(fragment.te_repeat(&types));
            }
            continue;
        }

        let seq_idx = match seq_ids.get(seq_id) {
            Some(&i) => i,
            None => {
                seq_ids.insert(seq_id.to_string(), seqs.len());
                seqs.push((seq_id.to_string(), HashMap::new()));
                seqs.len() - 1
            }
        };
        let instances = &mut seqs[seq_idx].1;
        match instances.get_mut(rep_id) {
            None => {
                instances.insert(rep_id.to_string(), fragment);
            }
            Some(inst) => {
                // Nested insert detection: elements appearing between two
                // fragments of the same instance are nested inside it.
                // Perl uses the current fragment's end; default uses the span so far.
                let pos = te_pos(inst.ini, if perl_compat { end } else { end.max(inst.end) });
                if let Some(gc_bin) = get_gc_bin(chrom_gc_bins, seq_id, pos, win_size, num_bins) {
                    let counts = &mut insert_counts[gc_bin as usize];
                    for &inner in &row_types[inst.last_row + 1..cur_row] {
                        if inner != NO_TYPE {
                            *counts.entry((inst.rep_type, inner)).or_default() += 1;
                        }
                    }
                }
                inst.div = inst.div.max(div);
                inst.ins = inst.ins.max(ins);
                inst.del = inst.del.max(del);
                inst.rini = inst.rini.min(rini);
                inst.rend = inst.rend.max(rend);
                inst.nfrg += 1;
                inst.end = inst.end.max(end);
                inst.last_end = end;
                inst.last_row = cur_row;
            }
        }
    }

    // Sort and merge TE intervals so the returned map is ready for binary-search queries.
    crate::io::sort_and_merge(&mut te_intervals);

    // Assign each accumulated repeat instance to a GC bin, applying gene filter.
    // Genomic order (rep_id breaks ties), not HashMap order, so te_profile is
    // the same on every run.
    let mut ordered: Vec<(&str, &str, &Instance)> = seqs
        .iter()
        .flat_map(|(seq_id, instances)| {
            instances.iter().map(move |(rep_id, inst)| (seq_id.as_str(), rep_id.as_str(), inst))
        })
        .collect();
    ordered.sort_unstable_by(|a, b| {
        (a.0, a.2.ini, a.2.end, a.1).cmp(&(b.0, b.2.ini, b.2.end, b.1))
    });
    for (seq_id, _, inst) in ordered {
        if in_gene(seq_id, inst.ini, inst.end) {
            continue;
        }
        let pos = te_pos(inst.ini, if perl_compat { inst.last_end } else { inst.end });
        if let Some(gc) = get_gc_bin(chrom_gc_bins, seq_id, pos, win_size, num_bins) {
            model.te_profile[gc as usize].push(inst.te_repeat(&types));
        }
    }

    // Convert insert counts to frequencies.
    let type_fam = |t: u32| {
        let t = &types[t as usize];
        format!("{}#{}", t.name, t.family)
    };
    for (gc_bin, counts) in insert_counts.into_iter().enumerate() {
        let mut totals: HashMap<u32, u32> = HashMap::new();
        for (&(outer, _), &n) in &counts {
            *totals.entry(outer).or_default() += n;
        }
        let table = &mut model.insert_table[gc_bin];
        for ((outer, inner), n) in counts {
            table
                .entry(type_fam(outer))
                .or_default()
                .insert(type_fam(inner), n as f64 / totals[&outer] as f64);
        }
    }

    if skipped_lines > 0 {
        if model.te_count() == 0 {
            log::error!(
                "0 TE records loaded from {:?} — all {} non-comment lines were skipped \
                 (fewer than 12 tab-separated fields, or bad coordinates). \
                 Did you pass a raw RepeatMasker .align file? \
                 Convert it first with: python3 utils/rm_align_to_tsv.py <file> > <file>.tsv",
                path.as_ref(),
                skipped_lines
            );
            std::process::exit(1);
        }
        log::warn!(
            "{} line(s) of {:?} skipped (fewer than 12 tab-separated fields, or bad coordinates)",
            skipped_lines,
            path.as_ref()
        );
    }

    te_intervals
}

// ---------------------------------------------------------------------------
// TRF profiler
// ---------------------------------------------------------------------------

/// Parse a tandem annotation file (UCSC TRF BED or ULTRA TSV/JSON/BED, see
/// `io::tandem`) and populate `model` with simple/tandem repeat records.
///
/// Expected columns (whitespace-delimited):
///   chrom(0) start(1) end(2) "trf"(3) period(4) copies(5) ?(6)
///   percent_match(7) percent_indel(8) ... consensus(last)
///
/// `te_intervals`: when provided, tandem repeats that are *fully contained
/// within* a TE interval are excluded (they are already accounted for by the
/// TE profile and would distort the simple repeat model).
///
/// `gene_filter`: when provided, tandem repeats that *overlap* any gene interval
/// are excluded (intron filter — mirrors Perl's `checkGene` logic).
///
/// Mirrors Perl's `profileTRF`.
///
/// Returns an `IntervalMap` of the intervals of all rows with usable
/// coordinates in their first three columns (sorted, merged per chromosome),
/// profiled or not: the tandem-repeat mask for k-mer counting.
pub fn profile_trf(
    path: impl AsRef<Path>,
    chrom_gc_bins: &HashMap<String, Vec<u32>>,
    win_size: u32,
    model: &mut RepeatModel,
    te_intervals: Option<&IntervalMap>,
    gene_filter: Option<&IntervalMap>,
    genome: Option<&Path>,
    perl_compat: bool,
) -> IntervalMap {
    let num_bins = model.simple_profile.len();
    let mut intervals: IntervalMap = IntervalMap::new();

    // Previous kept repeat, for the overlap rule below.  Reset at every change
    // of sequence (Perl read one file per sequence).
    let mut last_seq = String::new();
    let mut last_ini: i64 = -1;
    let mut last_end: i64 = -1;
    let mut last_consensus = String::new();
    let mut last_gc: Option<usize> = None;
    let (mut no_unit, mut no_counts) = (0usize, 0usize);

    // All records first: the GC class of one depends on the intervals of all.
    struct Call {
        seq: String,
        start: u32,
        end: u32,
        unit: Option<String>,
        counts: Option<Counts>,
    }
    let mut calls: Vec<Call> = Vec::new();
    let format = for_each_tandem(path.as_ref(), genome, |row| {
        calls.push(Call {
            seq: row.seq.to_string(),
            start: row.start,
            end: row.end,
            unit: row.unit.map(str::to_string),
            counts: row.counts,
        })
    });
    for c in &calls {
        match intervals.get_mut(&c.seq) {
            Some(ivs) => ivs.push((c.start, c.end)),
            None => {
                intervals.insert(c.seq.clone(), vec![(c.start, c.end)]);
            }
        }
    }
    crate::io::sort_and_merge(&mut intervals);

    for call in &calls {
        let (seq_id, ini, end) = (call.seq.as_str(), call.start, call.end);
        // Only records with a unit and divergence figures can be imitated.
        let Some(consensus) = call.unit.as_deref() else {
            no_unit += 1;
            continue;
        };
        let Some(counts) = call.counts else {
            no_counts += 1;
            continue;
        };
        let Counts { copies: copy_num, div, indel } = counts;

        if seq_id != last_seq {
            last_seq.clear();
            last_seq.push_str(seq_id);
            last_ini = -1;
            last_end = -1;
            last_consensus.clear();
            last_gc = None;
        }

        // Skip tandem repeats that are fully contained within a TE interval.
        if let Some(te_ivs) = te_intervals {
            if let Some(te_chrom) = te_ivs.get(seq_id) {
                if contained_in_any(te_chrom, ini, end) {
                    continue;
                }
            }
        }

        // Skip tandem repeats that overlap a gene region (intron filter).
        if let Some(gf) = gene_filter {
            if let Some(gene_ivs) = gf.get(seq_id) {
                if overlaps_any(gene_ivs, ini, end) {
                    continue;
                }
            }
        }

        // GARLIC 1.4 takes the window the repeat starts in.
        let gc = if perl_compat {
            get_gc_bin(chrom_gc_bins, seq_id, ini, win_size, num_bins)
        } else {
            chrom_gc_bins.get(seq_id).and_then(|bins| {
                flank_gc_bin(bins, &intervals[seq_id], ini, end, win_size, num_bins)
            })
        };
        let gc = match gc {
            Some(g) => g as usize,
            None => continue,
        };

        // Canonical direction: prefer the lexicographically smaller of
        // consensus and its reverse complement.
        let (canon_con, dir) = canonical_consensus(consensus);

        // ULTRA reports a locus once, so its calls are all kept.  TRF reports
        // one locus at several periods:
        // Handle overlapping repeats: if this repeat overlaps the last one,
        // keep whichever has the longer consensus; on a tie the newer record
        // replaces the previous one (Perl's profileTRF).
        let ini_i = ini as i64;
        let end_i = end as i64;
        // By default only records overlapping by at least half of the shorter
        // one are redundant calls of one locus; GARLIC 1.4 also drops one that
        // merely touches or clips its neighbour.
        let redundant = if perl_compat {
            ini_i >= last_ini && ini_i <= last_end
        } else {
            let overlap = end_i.min(last_end) - ini_i;
            let shorter = (end_i - ini_i).min(last_end - last_ini);
            ini_i >= last_ini && ini_i < last_end && 2 * overlap >= shorter
        };
        if format == TandemFormat::TrfBed && redundant {
            if canon_con.len() < last_consensus.len() {
                continue; // discard this one
            }
            // Replace the previous entry
            if let Some(prev_gc) = last_gc {
                model.simple_profile[prev_gc].pop();
            }
        }

        model.simple_profile[gc].push(SimpleRepeat {
            consensus: canon_con.clone(),
            dir,
            copy_num,
            div,
            indel,
        });

        last_ini = ini_i;
        last_end = end_i;
        last_consensus = canon_con;
        last_gc = Some(gc);
    }

    if format != TandemFormat::TrfBed && no_unit > 0 {
        log::info!("  {} calls without a resolved A/C/G/T unit are not imitated", no_unit);
    }
    if no_counts > 0 && format != TandemFormat::TrfBed {
        log::warn!(
            "{} calls of {:?} have no substitution/indel counts and cannot be imitated \
             (run ultra with -c and TSV or JSON output)",
            no_counts, path.as_ref()
        );
    }

    intervals
}

/// Returns (canonical_consensus, strand) where canonical is the
/// lexicographically smaller of the consensus and its reverse complement.
fn canonical_consensus(seq: &str) -> (String, char) {
    let rc = reverse_complement(seq);
    if rc.as_str() < seq {
        (rc, '-')
    } else {
        (seq.to_string(), '+')
    }
}

fn reverse_complement(seq: &str) -> String {
    seq.chars()
        .rev()
        .map(|c| match c {
            'A' | 'a' => 'T',
            'T' | 't' => 'A',
            'C' | 'c' => 'G',
            'G' | 'g' => 'C',
            other => other,
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Two 10 kb sequences, every window in the single GC bin 0.
    fn one_bin() -> HashMap<String, Vec<u32>> {
        let mut bins = HashMap::new();
        bins.insert("chr1".to_string(), vec![0u32; 10]);
        bins.insert("chr2".to_string(), vec![0u32; 10]);
        bins
    }

    fn tmp_file(test: &str, content: &str) -> std::path::PathBuf {
        let path = std::env::temp_dir()
            .join(format!("garlic_repeat_{}_{}.tsv", test, std::process::id()));
        std::fs::write(&path, content).unwrap();
        path
    }

    fn profile(test: &str, tsv: &str) -> RepeatModel {
        let path = tmp_file(test, tsv);
        let mut model = RepeatModel::new(1);
        profile_repeats(&path, &one_bin(), 1000, 1, &mut model, None, false);
        let _ = std::fs::remove_file(&path);
        model
    }

    /// Repeat names may contain any character but a tab: `:` and `;` used to
    /// shift every field of the record.
    #[test]
    fn test_te_name_with_colon_and_semicolon() {
        let m = profile("colon",
            "chr1\t100\t400\tChr1:5..9;LTR\tLTR/Gypsy\t-\t12.5\t1\t2\t10\t310\t7\n");
        assert_eq!(m.te_count(), 1);
        let te = &m.te_profile[0][0];
        assert_eq!(te.name, "Chr1:5..9;LTR");
        assert_eq!(te.family, "LTR/Gypsy");
        assert_eq!(te.dir, '-');
        assert_eq!((te.div, te.ins, te.del), (12.5, 1.0, 2.0));
        assert_eq!((te.length, te.nfrg), (300, 1));
    }

    /// Fragments sharing a rep_id are joined, and a repeat lying between them
    /// is counted as nested in it.
    #[test]
    fn test_te_fragments_and_nesting() {
        let m = profile("nesting", "\
chr1\t100\t200\tA\tX\t+\t5\t1\t0\t0\t100\t1
chr1\t200\t300\tB\tY\t+\t2\t0\t0\t0\t100\t2
chr1\t300\t400\tA\tX\t+\t9\t0\t3\t150\t250\t1
");
        assert_eq!(m.te_count(), 2);
        let a = &m.te_profile[0][0];
        assert_eq!((a.name.as_str(), a.nfrg, a.length), ("A", 2, 250));
        assert_eq!((a.div, a.ins, a.del), (9.0, 1.0, 3.0), "maximum over fragments");
        assert_eq!(m.insert_table[0]["A#X"]["B#Y"], 1.0);
    }

    /// rep_ids restarting on each sequence are separate instances; they used
    /// to be joined across sequences, with everything in between "nested".
    #[test]
    fn test_rep_id_is_per_sequence() {
        let m = profile("perseq", "\
chr1\t100\t200\tA\tX\t+\t5\t0\t0\t0\t100\t1
chr1\t300\t400\tB\tY\t+\t2\t0\t0\t0\t100\t2
chr2\t100\t200\tA\tX\t+\t5\t0\t0\t0\t100\t1
");
        assert_eq!(m.te_count(), 3);
        assert!(m.te_profile[0].iter().all(|te| te.nfrg == 1));
        assert!(m.insert_table[0].is_empty());
    }

    /// A row whose coordinates do not parse (e.g. an uncommented header) is
    /// skipped rather than read as position 0.
    #[test]
    fn test_te_bad_coordinates_skipped() {
        let m = profile("badcoord", "\
chrom\tstart\tend\tname\tfamily\tstrand\tdiv\tins\tdel\tcons_start\tcons_end\trep_id
chr1\t400\t100\tA\tX\t+\t5\t0\t0\t0\t100\t.
chr1\t100\t200\tA\tX\t+\t5\t0\t0\t0\t100\t.
");
        assert_eq!(m.te_count(), 1);
    }

    /// The tandem-repeat overlap rule compares positions within one sequence
    /// only: a repeat on chr2 is not "overlapping" the last one on chr1.
    #[test]
    fn test_trf_overlap_resets_per_sequence() {
        let path = tmp_file("trf", "\
chr1 5000 5100 trf 5 20.0 5 90 2 100 AACGT
chr2 5050 5150 trf 2 50.0 2 90 2 100 AC
");
        let mut model = RepeatModel::new(1);
        profile_trf(&path, &one_bin(), 1000, &mut model, None, None, None, false);
        let _ = std::fs::remove_file(&path);
        assert_eq!(model.simple_count(), 2);
    }

    /// A window with no A/C/G/T carries the sentinel bin `num_bins`; it must
    /// not be returned as a usable profile index.
    /// A window filled by the array itself is skipped for the nearest one on
    /// each side.
    #[test]
    fn test_flank_gc_bin() {
        let bins = [2, 9, 9, 4];
        assert_eq!(flank_gc_bin(&bins, &[(100, 300)], 100, 300, 100, 25), Some(3));
        assert_eq!(flank_gc_bin(&bins, &[(120, 130)], 120, 130, 100, 25), Some(9));
    }

    /// Records that only touch are both kept, except under `perl_compat`.
    #[test]
    fn test_trf_touching_records() {
        let path = tmp_file("touch", "\
chr1 5000 5100 trf 5 20.0 5 90 2 100 AACGT
chr1 5100 5200 trf 2 50.0 2 90 2 100 AC
");
        for (perl_compat, kept) in [(false, 2), (true, 1)] {
            let mut model = RepeatModel::new(1);
            profile_trf(&path, &one_bin(), 1000, &mut model, None, None, None, perl_compat);
            assert_eq!(model.simple_count(), kept);
        }
        let _ = std::fs::remove_file(&path);
    }

    #[test]
    fn test_get_gc_bin_skips_sentinel() {
        let num_bins = 25;
        let mut bins = HashMap::new();
        bins.insert("chr1".to_string(), vec![3u32, num_bins as u32, 24]);
        assert_eq!(get_gc_bin(&bins, "chr1", 500, 1000, num_bins), Some(3));
        assert_eq!(get_gc_bin(&bins, "chr1", 1500, 1000, num_bins), None);
        assert_eq!(get_gc_bin(&bins, "chr1", 2500, 1000, num_bins), Some(24));
        assert_eq!(get_gc_bin(&bins, "chr1", 3500, 1000, num_bins), None);
        assert_eq!(get_gc_bin(&bins, "chrX", 500, 1000, num_bins), None);
    }
}
