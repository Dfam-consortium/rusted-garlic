//! Scrambled real tandem repeats: an alternative to imitating them.
//!
//! `build --tandem_pieces FILE` joins tandem-repeat calls into stretches, cuts
//! each out of the genome with up to `flank` bases on each side, shuffles the
//! piece so that no real sequence of `max_real` bases or more is left (pure
//! repeats excepted), and writes the pieces to FILE.  `emit --tandem_pieces
//! FILE` draws pieces at random and writes them over the background in windows
//! of their GC class.
//!
//! The method and its settings come from the thresholding project (handoff of
//! 2026-12-30); see README, "Scrambled tandem repeats".

use std::collections::{BTreeMap, HashMap, HashSet};
use std::io::{BufRead, Write};
use std::path::{Path, PathBuf};

use rand::prelude::*;
use rand::rngs::StdRng;

use crate::evolve::{windows_by_bin, InsertRecord, Occupied};
use crate::io::fasta::{self, FastaSink};
use crate::io::tandem::for_each_tandem;
use crate::io::IntervalMap;
use crate::repeat_model::{covered, flank_gc_bin};

/// Settings of `build --tandem_pieces`.
#[derive(Debug, Clone)]
pub struct PieceConfig {
    /// Pieces file to write.
    pub out: PathBuf,
    /// Calls up to this many bases apart are joined into one stretch.
    pub join_gap: u32,
    /// Real bases taken on each side of a stretch.
    pub flank: usize,
    /// No run of this many real bases may survive (pure repeats excepted).
    pub max_real: usize,
    /// Keep a random subset of this many pieces (`None`: all).
    pub max_pieces: Option<usize>,
    /// Intervals (any tandem annotation format, or BED) whose blocks are
    /// shuffled once and left alone.
    pub mask: Option<PathBuf>,
    /// Seed of the shuffles.
    pub seed: u64,
}

impl PieceConfig {
    pub fn new(out: PathBuf) -> Self {
        PieceConfig { out, join_gap: 20, flank: 60, max_real: 25, max_pieces: None, mask: None, seed: 1 }
    }
}

const MIN_STRETCH: u32 = 10;
/// Stretches longer than this are shuffled in blocks of about `BLOCK`.
const MAX_WHOLE: usize = 60;
const BLOCK: f64 = 45.0;
const FLANK_K: usize = 3;
const MIN_K: usize = 3;
const MAX_K: usize = 7;
/// Longest unit of a "pure repeat", which may survive unchanged.
const PURE_UNIT: usize = 7;
/// Fraction of bases equal to the base one period back that makes a block a
/// clean repeat.
const CLEAN: f64 = 0.9;
const PLACE_TRIES: usize = 50;
const FILE_MAGIC: &str = "#rusted-garlic tandem pieces v1";

// ---------------------------------------------------------------------------
// The shuffle
// ---------------------------------------------------------------------------

/// A random sequence with exactly the same count of every `k`-letter word as
/// `s`, and the same first and last `k - 1` letters.  Every such sequence is
/// equally likely: a random Eulerian path over the (k-1)-letter words, with
/// each word's last exit drawn by Wilson's algorithm.
pub fn kshuffle(s: &[u8], k: usize, rng: &mut impl Rng) -> Vec<u8> {
    let n = s.len();
    if k < 2 || n <= k + 1 || s.iter().all(|&b| b == s[0]) {
        return s.to_vec();
    }
    let m = k - 1;
    // Nodes are the distinct (k-1)-letter words, numbered in order of appearance.
    let mut ids: HashMap<&[u8], usize> = HashMap::new();
    let mut word = Vec::with_capacity(n - m + 1);
    for i in 0..=n - m {
        let next = ids.len();
        word.push(*ids.entry(&s[i..i + m]).or_insert(next));
    }
    let nodes = ids.len();
    // succ[v] = the positions of the steps leaving v: (letter, next word).
    let mut succ: Vec<Vec<(u8, usize)>> = vec![Vec::new(); nodes];
    for i in 0..n - m {
        succ[word[i]].push((s[i + m], word[i + 1]));
    }
    let end = word[n - m];
    let mut in_tree = vec![false; nodes];
    in_tree[end] = true;
    let mut last = vec![0usize; nodes];
    for v in 0..nodes {
        let mut u = v;
        while !in_tree[u] {
            last[u] = rng.gen_range(0..succ[u].len());
            u = succ[u][last[u]].1;
        }
        u = v;
        while !in_tree[u] {
            in_tree[u] = true;
            u = succ[u][last[u]].1;
        }
    }
    for (v, steps) in succ.iter_mut().enumerate() {
        if v == end {
            steps.shuffle(rng);
        } else {
            let tail = steps.swap_remove(last[v]);
            steps.shuffle(rng);
            steps.push(tail);
        }
    }
    let mut out = s[..m].to_vec();
    let mut used = vec![0usize; nodes];
    let mut u = word[0];
    for _ in 0..n - m {
        let (c, next) = succ[u][used[u]];
        used[u] += 1;
        out.push(c);
        u = next;
    }
    out
}

// ---------------------------------------------------------------------------
// Scrambling one piece
// ---------------------------------------------------------------------------

/// Whether `w` is an exact repeat of a unit of 1 to `PURE_UNIT` bases.
fn pure_repeat(w: &[u8]) -> bool {
    (1..=PURE_UNIT).any(|q| (q..w.len()).all(|i| w[i] == w[i - q]))
}

/// Check A: whether a window of `l` bases of `orig` that is not a pure repeat
/// occurs anywhere in `new`.
fn shares_window(orig: &[u8], new: &[u8], l: usize) -> bool {
    if orig.len() < l || new.len() < l {
        return false;
    }
    let have: HashSet<&[u8]> = new.windows(l).collect();
    orig.windows(l).any(|w| have.contains(w) && !pure_repeat(w))
}

/// Shuffle with words of `k` letters, then shorter ones until check A passes
/// (the 2-letter result is kept whatever it holds).
fn shuffle_checked(block: &[u8], k: usize, l: usize, rng: &mut impl Rng) -> Vec<u8> {
    let mut out = Vec::new();
    for kk in (2..=k).rev() {
        out = kshuffle(block, kk, rng);
        if !shares_window(block, &out, l) {
            break;
        }
    }
    out
}

/// Runs of `l` or more positions, outside exempt blocks, still holding the real
/// base, with some window of `l` bases that is not a pure repeat.
fn real_runs(o: &[u8], w: &[u8], exempt: &[bool], l: usize) -> Vec<(usize, usize)> {
    let mut out = Vec::new();
    let mut run = 0;
    for i in 0..=o.len() {
        if i < o.len() && !exempt[i] && o[i] == w[i] {
            run += 1;
            continue;
        }
        if run >= l && o[i - run..i].windows(l).any(|x| !pure_repeat(x)) {
            out.push((i - run, i));
        }
        run = 0;
    }
    out
}

/// Scramble a piece: `flank_left` bases, a stretch of `len` bases whose repeat
/// unit has `period` bases, and the right flank.  `masked` marks positions
/// under the user's mask.
pub fn scramble_piece(
    o: &[u8],
    flank_left: usize,
    len: usize,
    period: usize,
    masked: &[bool],
    max_real: usize,
    rng: &mut impl Rng,
) -> Vec<u8> {
    let l = max_real;
    let k0 = (period + 1).clamp(MIN_K, MAX_K);
    let blocks = if len > MAX_WHOLE { (len as f64 / BLOCK).round() as usize } else { 1 };
    let mut exempt = vec![false; o.len()];
    // (start, end, word length) of every part check B may shuffle again.
    let mut parts: Vec<(usize, usize, usize)> = vec![(0, flank_left, FLANK_K)];
    let mut w = shuffle_checked(&o[..flank_left], FLANK_K, l, rng);
    for i in 0..blocks {
        let (u, v) = (flank_left + len * i / blocks, flank_left + len * (i + 1) / blocks);
        let b = &o[u..v];
        let under_mask = 2 * masked.get(u..v).map_or(0, |m| m.iter().filter(|&&x| x).count()) > v - u;
        let clean = period > 0
            && b.len() > period
            && (period..b.len()).filter(|&j| b[j] == b[j - period]).count() as f64
                >= CLEAN * (b.len() - period) as f64;
        if under_mask || clean {
            w.extend(kshuffle(b, k0, rng));
            exempt[u..v].fill(true);
        } else {
            w.extend(shuffle_checked(b, k0, l, rng));
            // Neighbouring parts of one word length are one part in check B,
            // so that a window can cross their join (the shuffle keeps the
            // ends of a block in place, so neither side alone can fix it).
            match parts.last_mut() {
                Some(last) if last.1 == u && last.2 == k0 => last.1 = v,
                _ => parts.push((u, v, k0)),
            }
        }
    }
    let right = flank_left + len;
    w.extend(shuffle_checked(&o[right..], FLANK_K, l, rng));
    parts.push((right, o.len(), FLANK_K));

    // Check B: windows around real runs that straddle block joins.
    for _ in 0..4 {
        let runs = real_runs(o, &w, &exempt, l);
        if runs.is_empty() {
            break;
        }
        for (a, z) in runs {
            let mut touching: Vec<(usize, usize, usize)> =
                parts.iter().copied().filter(|&(u, v, _)| u < z && a < v).collect();
            touching.sort_by_key(|&(u, v, _)| std::cmp::Reverse(z.min(v) - a.max(u)));
            for (u, v, k) in touching {
                let (lo, hi) = (u.max(a.saturating_sub(12)), v.min(z + 12));
                if hi < lo + 8 {
                    continue;
                }
                let cur = w[lo..hi].to_vec();
                for kk in (2..=k).rev() {
                    let cand = kshuffle(&cur, kk, rng);
                    w[lo..hi].copy_from_slice(&cand);
                    if !real_runs(o, &w, &exempt, l).iter().any(|&(x, y)| x < hi && lo < y)
                        && !shares_window(&o[lo..hi], &cand, l)
                    {
                        break;
                    }
                }
                if !real_runs(o, &w, &exempt, l).iter().any(|&(x, y)| x < z && a < y) {
                    break;
                }
            }
        }
    }
    w
}

// ---------------------------------------------------------------------------
// Stretches and their GC class
// ---------------------------------------------------------------------------

#[derive(Debug, Clone)]
struct Stretch {
    start: u32,
    end: u32,
    /// The longest call of the stretch: span, unit length and unit.
    lead: (u32, u32),
    period: u32,
    unit: String,
}

#[derive(Debug, Clone)]
struct Call {
    start: u32,
    end: u32,
    period: u32,
    unit: String,
}

fn join_calls(mut calls: Vec<Call>, gap: u32) -> Vec<Stretch> {
    calls.sort_by_key(|c| (c.start, c.end));
    let mut out: Vec<Stretch> = Vec::new();
    for c in calls {
        match out.last_mut() {
            Some(s) if c.start <= s.end.saturating_add(gap) => {
                s.end = s.end.max(c.end);
                if c.end - c.start > s.lead.1 - s.lead.0 {
                    s.lead = (c.start, c.end);
                    s.period = c.period;
                    s.unit = c.unit;
                }
            }
            _ => out.push(Stretch {
                start: c.start,
                end: c.end,
                lead: (c.start, c.end),
                period: c.period,
                unit: c.unit,
            }),
        }
    }
    out
}

// ---------------------------------------------------------------------------
// Building the pieces file
// ---------------------------------------------------------------------------

/// What `build` knows that the pieces depend on.
pub struct BuildContext<'a> {
    /// Window GC classes by sequence name.
    pub gc_bins: &'a HashMap<String, Vec<u32>>,
    pub num_bins: usize,
    pub win_size: u32,
    /// Displayed GC ranges of the model, to tie the file to it.
    pub gc_ranges: String,
    /// Bases of the genome that are not N.
    pub real_bases: u64,
    pub gene_filter: Option<&'a IntervalMap>,
    pub te_intervals: Option<&'a IntervalMap>,
}

/// One piece waiting to be written.
struct Piece {
    bin: u32,
    flank_left: u32,
    len: u32,
    period: u32,
    seq: u32,
    start: u32,
    unit: String,
    bases: Vec<u8>,
}

/// Reads the genome one sequence at a time and cuts out and scrambles the pieces.
struct PieceSink<'a> {
    cfg: &'a PieceConfig,
    ctx: &'a BuildContext<'a>,
    stretches: HashMap<String, Vec<Stretch>>,
    /// Merged intervals of all calls, for the GC class.
    tandem: IntervalMap,
    mask: IntervalMap,
    /// Indices to keep under `max_pieces`, over all stretches in file order.
    keep: Option<HashSet<u64>>,
    next_index: u64,
    name: String,
    bases: Vec<u8>,
    seq_names: Vec<String>,
    pieces: Vec<Piece>,
    skipped_ambiguous: u64,
}

impl FastaSink for PieceSink<'_> {
    fn start_seq(&mut self, name: &str) {
        self.name = name.to_string();
        self.bases.clear();
    }

    #[inline]
    fn base(&mut self, class: u8) {
        self.bases.push(b"ACGTN"[class as usize]);
    }

    fn end_seq(&mut self) {
        // As for the other annotations, a duplicated name means its first record.
        let Some(stretches) = self.stretches.remove(&self.name) else { return };
        let Some(bins) = self.ctx.gc_bins.get(&self.name) else { return };
        let seq = &self.bases;
        let seq_id = self.seq_names.len() as u32;
        self.seq_names.push(self.name.clone());
        let tandem = self.tandem.get(&self.name).map_or(&[][..], |v| v);
        let mask = self.mask.get(&self.name).map_or(&[][..], |v| v);
        for s in stretches {
            let index = self.next_index;
            self.next_index += 1;
            if self.keep.as_ref().map_or(false, |k| !k.contains(&index)) {
                continue;
            }
            let (start, end) = (s.start as usize, (s.end as usize).min(seq.len()));
            if end <= start {
                continue;
            }
            let mut a = start;
            while a > 0 && start - a < self.cfg.flank && seq[a - 1] != b'N' {
                a -= 1;
            }
            let mut z = end;
            while z < seq.len() && z - end < self.cfg.flank && seq[z] != b'N' {
                z += 1;
            }
            if seq[a..z].contains(&b'N') {
                self.skipped_ambiguous += 1;
                continue;
            }
            let lead_end = s.lead.1.min(end as u32);
            let Some(bin) = flank_gc_bin(bins, tandem, s.lead.0.min(lead_end - 1), lead_end,
                                         self.ctx.win_size, self.ctx.num_bins) else { continue };
            let mut masked = vec![false; z - a];
            let first = mask.partition_point(|&(_, e)| e as usize <= a);
            for &(ms, me) in mask[first..].iter().take_while(|&&(ms, _)| (ms as usize) < z) {
                masked[(ms as usize).max(a) - a..(me as usize).min(z) - a].fill(true);
            }
            // One generator per stretch, so a piece does not depend on the others.
            let mut rng = StdRng::seed_from_u64(
                self.cfg.seed ^ index.wrapping_add(1).wrapping_mul(0x9E37_79B9_7F4A_7C15));
            let bases = scramble_piece(&seq[a..z], start - a, end - start, s.period as usize,
                                       &masked, self.cfg.max_real, &mut rng);
            self.pieces.push(Piece {
                bin,
                flank_left: (start - a) as u32,
                len: (end - start) as u32,
                period: s.period,
                seq: seq_id,
                start: s.start,
                unit: s.unit,
                bases,
            });
        }
    }
}

/// Cut, scramble and write the pieces of `genome` given the calls of `tandem_annot`.
pub fn build_pieces(genome: &Path, tandem_annot: &Path, cfg: &PieceConfig, ctx: &BuildContext) {
    let mut calls: HashMap<String, Vec<Call>> = HashMap::new();
    let mut tandem = IntervalMap::new();
    let overlaps = |map: Option<&IntervalMap>, seq: &str, s: u32, e: u32| {
        map.and_then(|m| m.get(seq)).map_or(false, |iv| covered(iv, s, e) > 0)
    };
    let within = |map: Option<&IntervalMap>, seq: &str, s: u32, e: u32| {
        map.and_then(|m| m.get(seq)).map_or(false, |iv| covered(iv, s, e) == e - s)
    };
    for_each_tandem(tandem_annot, Some(genome), |r| {
        tandem.entry(r.seq.to_string()).or_default().push((r.start, r.end));
        // The same filters as the repeat profile.
        if overlaps(ctx.gene_filter, r.seq, r.start, r.end) || within(ctx.te_intervals, r.seq, r.start, r.end) {
            return;
        }
        calls.entry(r.seq.to_string()).or_default().push(Call {
            start: r.start,
            end: r.end,
            period: r.period,
            unit: r.unit.unwrap_or(".").to_string(),
        });
    });
    crate::io::sort_and_merge(&mut tandem);

    // The amount of repeat: every stretch, filtered or not, over the real bases.
    let stretch_bases: u64 = tandem
        .iter()
        .filter(|(seq, _)| ctx.gc_bins.contains_key(*seq))
        .flat_map(|(_, iv)| {
            join_calls(iv.iter().map(|&(start, end)| Call { start, end, period: 0, unit: String::new() }).collect(),
                       cfg.join_gap)
        })
        .map(|s| (s.end - s.start) as u64)
        .sum();
    let fraction = stretch_bases as f64 / ctx.real_bases.max(1) as f64;

    let stretches: HashMap<String, Vec<Stretch>> = calls
        .into_iter()
        .map(|(seq, c)| {
            let mut s = join_calls(c, cfg.join_gap);
            s.retain(|s| s.end - s.start >= MIN_STRETCH);
            (seq, s)
        })
        .collect();
    let total: u64 = stretches
        .iter()
        .filter(|(seq, _)| ctx.gc_bins.contains_key(*seq))
        .map(|(_, s)| s.len() as u64)
        .sum();
    let keep = cfg.max_pieces.filter(|&m| (m as u64) < total).map(|m| {
        let mut rng = StdRng::seed_from_u64(cfg.seed);
        rand::seq::index::sample(&mut rng, total as usize, m).into_iter().map(|i| i as u64).collect()
    });

    let mut mask = IntervalMap::new();
    if let Some(path) = &cfg.mask {
        for_each_tandem(path, Some(genome), |r| mask.entry(r.seq.to_string()).or_default().push((r.start, r.end)));
        crate::io::sort_and_merge(&mut mask);
    }

    let mut sink = PieceSink {
        cfg,
        ctx,
        stretches,
        tandem,
        mask,
        keep,
        next_index: 0,
        name: String::new(),
        bases: Vec::new(),
        seq_names: Vec::new(),
        pieces: Vec::new(),
        skipped_ambiguous: 0,
    };
    fasta::scan(genome, &mut sink);
    write_pieces(cfg, ctx, fraction, &sink.seq_names, &sink.pieces)
        .unwrap_or_else(|e| panic!("Unable to write {:?}: {}", cfg.out, e));
    log::info!(
        "  {} scrambled pieces written to {:?} ({} with ambiguous bases skipped); \
         tandem stretches are {:.4}% of the non-N genome",
        sink.pieces.len(), cfg.out, sink.skipped_ambiguous, 100.0 * fraction
    );
    if sink.pieces.is_empty() {
        log::warn!("no pieces: check that the sequence names of {:?} match the FASTA", tandem_annot);
    }
}

fn write_pieces(
    cfg: &PieceConfig,
    ctx: &BuildContext,
    fraction: f64,
    seq_names: &[String],
    pieces: &[Piece],
) -> std::io::Result<()> {
    let file = std::io::BufWriter::new(std::fs::File::create(&cfg.out)?);
    let gz = cfg.out.extension().map_or(false, |e| e == "gz");
    let mut out: Box<dyn Write> = if gz {
        Box::new(flate2::write::GzEncoder::new(file, flate2::Compression::default()))
    } else {
        Box::new(file)
    };
    writeln!(out, "{FILE_MAGIC}")?;
    writeln!(out, "#win_size={}", ctx.win_size)?;
    writeln!(out, "#gc_ranges={}", ctx.gc_ranges)?;
    writeln!(out, "#stretch_fraction={fraction}")?;
    writeln!(out, "#gc_bin\tflank_left\tstretch_len\tperiod\tsource_seq\tsource_start\tunit\tpiece")?;
    for p in pieces {
        write!(out, "{}\t{}\t{}\t{}\t{}\t{}\t{}\t",
            p.bin, p.flank_left, p.len, p.period, seq_names[p.seq as usize], p.start, p.unit)?;
        out.write_all(&p.bases)?;
        out.write_all(b"\n")?;
    }
    out.flush()
}

// ---------------------------------------------------------------------------
// Emitting
// ---------------------------------------------------------------------------

struct StoredPiece {
    bin: u32,
    flank_left: u32,
    len: u32,
    seq: u32,
    start: u32,
    unit: String,
    bases: Vec<u8>,
}

/// The pieces of a file, drawn without replacement.
pub struct PieceDeck {
    pieces: Vec<StoredPiece>,
    seq_names: Vec<String>,
    /// Draw order; `order[..drawn]` have been used.
    order: Vec<u32>,
    drawn: usize,
    pub win_size: usize,
    pub gc_ranges: String,
    /// Stretch bases per non-N base of the source genome.
    pub stretch_fraction: f64,
}

impl PieceDeck {
    pub fn load(path: &Path) -> Result<PieceDeck, String> {
        let mut deck = PieceDeck {
            pieces: Vec::new(),
            seq_names: Vec::new(),
            order: Vec::new(),
            drawn: 0,
            win_size: 0,
            gc_ranges: String::new(),
            stretch_fraction: 0.0,
        };
        let mut ids: BTreeMap<String, u32> = BTreeMap::new();
        for (n, line) in crate::io::open_reader(path).lines().enumerate() {
            let line = line.map_err(|e| format!("cannot read {:?}: {}", path, e))?;
            let bad = || format!("{:?}: bad line {}", path, n + 1);
            if n == 0 && line != FILE_MAGIC {
                return Err(format!("{:?} is not a tandem pieces file (build --tandem_pieces)", path));
            }
            if let Some(header) = line.strip_prefix('#') {
                match header.split_once('=') {
                    Some(("win_size", v)) => deck.win_size = v.parse().map_err(|_| bad())?,
                    Some(("gc_ranges", v)) => deck.gc_ranges = v.to_string(),
                    Some(("stretch_fraction", v)) => deck.stretch_fraction = v.parse().map_err(|_| bad())?,
                    _ => {}
                }
                continue;
            }
            let f: Vec<&str> = line.split('\t').collect();
            if f.len() != 8 {
                return Err(bad());
            }
            let num = |i: usize| f[i].parse::<u32>().map_err(|_| bad());
            let next = ids.len() as u32;
            let seq = *ids.entry(f[4].to_string()).or_insert_with(|| {
                deck.seq_names.push(f[4].to_string());
                next
            });
            let p = StoredPiece {
                bin: num(0)?,
                flank_left: num(1)?,
                len: num(2)?,
                seq,
                start: num(5)?,
                unit: f[6].to_string(),
                bases: f[7].as_bytes().to_vec(),
            };
            if (p.flank_left as usize + p.len as usize) > p.bases.len() {
                return Err(bad());
            }
            deck.pieces.push(p);
        }
        deck.order = (0..deck.pieces.len() as u32).collect();
        Ok(deck)
    }

    pub fn len(&self) -> usize {
        self.pieces.len()
    }

    pub fn is_empty(&self) -> bool {
        self.pieces.is_empty()
    }

    /// Next piece in random order; starts over when all have been used.
    fn draw(&mut self, rng: &mut impl Rng) -> usize {
        if self.drawn == self.order.len() {
            log::warn!("all {} pieces have been used once; using them again", self.order.len());
            self.drawn = 0;
        }
        let j = rng.gen_range(self.drawn..self.order.len());
        self.order.swap(self.drawn, j);
        self.drawn += 1;
        self.order[self.drawn - 1] as usize
    }

    /// Write pieces over `seq` until their stretches (flanks not counted) make
    /// up `target` percent of it.  A stretch starts at a random position of a
    /// window generated with its GC class (the nearest class present, if
    /// none).  Pieces never overlap each other or the `occupied` records.
    pub fn insert(
        &mut self,
        seq: &mut [u8],
        gc_bins: &[u32],
        occupied: &[InsertRecord],
        target: f64,
        soft_mask: bool,
        rng: &mut impl Rng,
    ) -> Vec<InsertRecord> {
        /// Give up after this many pieces in a row found no place.
        const MAX_FAILED: usize = 1000;
        let mut records = Vec::new();
        let win = self.win_size;
        if self.pieces.is_empty() || seq.is_empty() {
            return records;
        }
        let num_bins = self.pieces.iter().map(|p| p.bin as usize + 1).max().unwrap_or(0);
        let Some((windows, nearest)) = windows_by_bin(gc_bins, num_bins, win, seq.len()) else {
            return records;
        };
        let mut taken = Occupied::new(occupied);

        let mut stretch_bases = 0usize;
        let mut failed = 0usize;
        while 100.0 * (stretch_bases as f64) / (seq.len() as f64) < target && failed < MAX_FAILED {
            let i = self.draw(rng);
            let p = &self.pieces[i];
            let (flank, len, total) = (p.flank_left as usize, p.len as usize, p.bases.len());
            let wins = &windows[nearest[p.bin as usize]];
            let place = (0..PLACE_TRIES).find_map(|_| {
                let pos = wins[rng.gen_range(0..wins.len())] * win + rng.gen_range(0..win);
                let start = pos.checked_sub(flank)?;
                let end = start + total;
                (end <= seq.len() && taken.is_free(start, end)).then_some(start)
            });
            let Some(start) = place else {
                failed += 1;
                continue;
            };
            failed = 0;
            let end = start + total;
            taken.add(start, end);
            seq[start..end].copy_from_slice(&p.bases);
            // Only the repeat itself is soft-masked, not its flanks.
            if soft_mask {
                seq[start + flank..start + flank + len].make_ascii_lowercase();
            }
            records.push(InsertRecord {
                start,
                end,
                name: p.unit.clone(),
                family: "Simple_repeat".to_string(),
                strand: '+',
                extra: format!("\t{}\t{}\t{}\t{}\t{}",
                    flank, total - flank - len,
                    self.seq_names[p.seq as usize], p.start, p.start as usize + len),
            });
            stretch_bases += len;
        }
        if failed >= MAX_FAILED {
            log::warn!("gave up placing tandem pieces at {:.2}% of {:.2}%",
                100.0 * stretch_bases as f64 / seq.len() as f64, target);
        }
        records
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn words(s: &[u8], k: usize) -> BTreeMap<&[u8], usize> {
        let mut m = BTreeMap::new();
        for w in s.windows(k) {
            *m.entry(w).or_default() += 1;
        }
        m
    }

    fn random_seq(n: usize, rng: &mut StdRng) -> Vec<u8> {
        (0..n).map(|_| b"ACGT"[rng.gen_range(0..4)]).collect()
    }

    #[test]
    fn kshuffle_keeps_words_and_ends() {
        let mut rng = StdRng::seed_from_u64(1);
        for trial in 0..5000 {
            let n = rng.gen_range(8..120);
            let k = rng.gen_range(2..=7);
            let s = if trial % 2 == 0 {
                random_seq(n, &mut rng)
            } else {
                let len = rng.gen_range(1..8);
                let unit = random_seq(len, &mut rng);
                unit.iter().copied().cycle().take(n).collect()
            };
            let t = kshuffle(&s, k, &mut rng);
            assert_eq!(t.len(), s.len());
            assert_eq!(words(&t, k), words(&s, k), "k={k} s={}", String::from_utf8_lossy(&s));
            let m = (k - 1).min(n);
            assert_eq!((&t[..m], &t[n - m..]), (&s[..m], &s[n - m..]));
        }
    }

    /// The three arrangements of ACACAGA with the same 2-letter words come up
    /// about equally often.
    #[test]
    fn kshuffle_is_uniform() {
        let mut rng = StdRng::seed_from_u64(2);
        let mut seen: BTreeMap<Vec<u8>, usize> = BTreeMap::new();
        for _ in 0..6000 {
            *seen.entry(kshuffle(b"ACACAGA", 2, &mut rng)).or_default() += 1;
        }
        assert_eq!(seen.len(), 3, "{seen:?}");
        assert!(seen.values().all(|&c| (1850..2150).contains(&c)), "{seen:?}");
    }

    #[test]
    fn pure_repeats() {
        assert!(pure_repeat(b"ACACACACACACACACACACACACA"));
        assert!(!pure_repeat(b"ACACACACACACACACACACACACG"));
        let unit8: Vec<u8> = b"ACGGTTCA".iter().copied().cycle().take(25).collect();
        assert!(!pure_repeat(&unit8));
    }

    /// Non-repetitive pieces come out without 25 real bases in a row.
    #[test]
    fn scramble_leaves_no_long_real_run() {
        let mut rng = StdRng::seed_from_u64(3);
        let mut left = 0;
        for _ in 0..200 {
            let len = rng.gen_range(10..300);
            let o = random_seq(len + 120, &mut rng);
            let w = scramble_piece(&o, 60, len, 6, &[], 25, &mut rng);
            assert_eq!(w.len(), o.len());
            assert_ne!(w, o);
            left += usize::from(!real_runs(&o, &w, &vec![false; o.len()], 25).is_empty());
        }
        assert!(left <= 1, "{left} pieces kept a real run");
    }

    #[test]
    fn calls_join_within_gap_and_take_the_longest_period() {
        let c = |start, end, period| Call { start, end, period, unit: String::new() };
        let s = join_calls(vec![c(200, 290, 3), c(100, 130, 2), c(150, 180, 5), c(311, 330, 4)], 20);
        let got: Vec<(u32, u32, u32)> = s.iter().map(|s| (s.start, s.end, s.period)).collect();
        assert_eq!(got, vec![(100, 290, 3), (311, 330, 4)]);
    }
}
