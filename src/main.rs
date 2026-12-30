pub mod complexity;
pub mod consensus;
pub mod evolve;
pub mod io;
pub mod masking;
pub mod repeat_model;
pub mod scrambled;
pub mod seq_model;

use clap::{Args, Parser, Subcommand, ValueEnum};
use log::{error, info, warn};
use masking::MaskSet;
use rand::{rngs::StdRng, SeedableRng};
use seq_model::{EmitConfig, ModelConfig, SeqModel};
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::PathBuf;

// ---------------------------------------------------------------------------
// Top-level CLI
// ---------------------------------------------------------------------------

#[derive(ValueEnum, Debug, Clone, Default)]
enum LogLevel {
    Error,
    Warn,
    #[default]
    Info,
    Debug,
    Trace,
    Off,
}

impl LogLevel {
    fn as_str(&self) -> &'static str {
        match self {
            LogLevel::Error => "error",
            LogLevel::Warn  => "warn",
            LogLevel::Info  => "info",
            LogLevel::Debug => "debug",
            LogLevel::Trace => "trace",
            LogLevel::Off   => "off",
        }
    }
}

#[derive(Parser, Debug)]
#[command(
    name = "rusted_garlic",
    version,
    author,
    about = "Rusted_garlic is a Rust port of the GARLIC artificial sequence generator\n\
             developed by Juan Caballero and G. Glusman (https://doi.org/10.1093/nar/gku356)."
)]
struct Cli {
    /// Log verbosity level (overridden by RUST_LOG if set)
    #[arg(long = "log-level", global = true, default_value = "info", value_name = "LEVEL")]
    log_level: LogLevel,

    #[command(subcommand)]
    command: Commands,
}

#[derive(Subcommand, Debug)]
enum Commands {
    /// Build a sequence model from a genome FASTA
    Build(BuildArgs),
    /// Emit artificial sequence(s) from a saved model
    Emit(EmitArgs),
    /// Compute sequence complexity and composition measures
    Complexity(ComplexityArgs),
}

// ---------------------------------------------------------------------------
// Build subcommand
// ---------------------------------------------------------------------------

#[derive(Args, Debug)]
#[command(after_help = "\
Examples:
  # Build a basic model:
  rusted_garlic build --in_seq hg38.fa --model hg38.model

  # Build a masked model (TE + tandem repeats + genes):
  rusted_garlic build --in_seq hg38.fa --model hg38.model \\
      --te_annot hg38.te_annot.tsv --tandem_annot hg38.tandem_annot.tsv --gene_annot hg38.gene_annot.tsv

  # Build with non-default parameters:
  rusted_garlic build --in_seq hg38.fa --model hg38.model \\
      --kmer_size 5 --win_size 500 --num_gc_bins 20
")]
struct BuildArgs {
    /// Input genome sequence in FASTA format
    #[arg(short, long = "in_seq", value_name = "FASTA_FILE")]
    in_seq: PathBuf,

    /// Model file to save
    #[arg(short, long, value_name = "MODEL_FILE")]
    model: PathBuf,

    /// Interspersed repeat (TE) annotation TSV for masking + TE profiling
    ///   Format: chrom, start, end, name, family, strand, div, ins, del, cons_start, cons_end, rep_id
    ///   (0-based half-open; convert from RepeatMasker .align with utils/rm_align_to_tsv.py)
    #[arg(long = "te_annot", value_name = "TSV_FILE")]
    te_annot: Option<PathBuf>,

    /// Tandem/simple repeat annotations for masking and profiling: UCSC TRF BED,
    /// or ULTRA BPAF (recommended), TSV, JSON or BED (detected; .gz accepted except BPAF).  A file of only
    /// chrom, start, end masks without profiling
    #[arg(long = "tandem_annot", value_name = "TSV_FILE")]
    tandem_annot: Option<PathBuf>,

    /// Also write the genome's tandem repeats, scrambled, to this file (".gz"
    /// compresses), for `emit --tandem_pieces`.  Needs --tandem_annot
    #[arg(long = "tandem_pieces", value_name = "PIECES_FILE", requires = "tandem_annot")]
    tandem_pieces: Option<PathBuf>,

    /// Intervals (ULTRA output or BED) the user's benchmark masks out: tandem
    /// blocks mostly inside them are shuffled once and left alone
    #[arg(long = "scramble_mask", value_name = "FILE", requires = "tandem_pieces")]
    scramble_mask: Option<PathBuf>,

    /// Join tandem calls up to this many bases apart into one piece
    #[arg(long = "join_gap", value_name = "BP", default_value = "20", requires = "tandem_pieces")]
    join_gap: u32,

    /// Real bases kept (and scrambled) on each side of a tandem repeat
    #[arg(long = "piece_flank", value_name = "BP", default_value = "60", requires = "tandem_pieces")]
    piece_flank: usize,

    /// Scramble until no run of this many real bases is left (pure repeats excepted)
    #[arg(long = "max_real", value_name = "BP", default_value = "25", requires = "tandem_pieces")]
    max_real: usize,

    /// Keep only a random subset of this many pieces [default: all]
    #[arg(long = "max_pieces", value_name = "INT", requires = "tandem_pieces")]
    max_pieces: Option<usize>,

    /// Random seed of the scrambling
    #[arg(long = "scramble_seed", value_name = "INT", default_value = "1", requires = "tandem_pieces")]
    scramble_seed: u64,

    /// Gene annotation TSV for masking and profiling filter
    ///   Format: chrom, txStart, txEnd [, name, strand, exonStarts, exonEnds]
    ///   exonStarts/exonEnds are comma-separated 0-based half-open coordinates;
    ///   use "." when exon coordinates are not available.
    #[arg(long = "gene_annot", value_name = "TSV_FILE")]
    gene_annot: Option<PathBuf>,

    /// Mask only exons instead of whole gene bodies (requires exon columns in --gene_annot)
    #[arg(long = "mask_exon")]
    mask_exon: bool,

    /// Exclude tandem repeats fully contained in a TE from the simple-repeat profile
    /// (avoids double-counting; default keeps them, like GARLIC 1.4)
    #[arg(long = "filter_te_tandems")]
    filter_te_tandems: bool,

    /// Reproduce GARLIC 1.4 GC binning and TE bin positions exactly, for
    /// comparison with the Perl version (see README, "Differences from the
    /// original Perl GARLIC")
    #[arg(long = "perl_compat", alias = "perl-compat")]
    perl_compat: bool,

    /// Also print the k-mer and GC-transition tables to stdout, in the layout
    /// of the GARLIC 1.4 `.kmer`/`.GCt` data files
    #[arg(long = "print_tables")]
    print_tables: bool,

    /// Window size in bp for GC isochore binning
    #[arg(short = 'w', long = "win_size", value_name = "INT", default_value = "1000")]
    win_size: usize,

    /// K-mer size for base frequency modelling (1-10)
    #[arg(short = 'k', long = "kmer_size", value_name = "INT", default_value = "4")]
    kmer_size: usize,

    /// Maximum number of GC isochore bins
    #[arg(short = 'n', long = "num_gc_bins", value_name = "INT", default_value = "25")]
    num_gc_bins: usize,
}

// ---------------------------------------------------------------------------
// Emit subcommand
// ---------------------------------------------------------------------------

#[derive(ValueEnum, Debug, Clone, PartialEq)]
enum InsertMode {
    /// Insert features drawn from the feature FASTA until --te_frac coverage is reached
    Coverage,
    /// Insert every feature in the FASTA exactly once
    Full,
    /// Insert features with exactly --spacing bp of background between each one;
    /// --seq_size and --allow_nesting are not permitted in this mode
    #[value(name = "evenly-spaced")]
    EvenlySpaced,
}

#[derive(Args, Debug)]
#[command(after_help = "\
Examples:
  # Emit a 10 Mb sequence:
  rusted_garlic emit --model hg38.model --out_seq artificial.fa --seq_size 10m

  # Emit 20 independent 5 Mb sequences:
  rusted_garlic emit --model hg38.model --out_seq artificial.fa \\
      --seq_size 5m --num_seqs 20

  # Emit with internal TE bombardment (legacy):
  rusted_garlic emit --model hg38.model --out_seq artificial.fa \\
      --te_cons RepeatMaskerLib.fa --te_frac 30 --sim_frac 1

  # Insert external features, coverage-driven:
  rusted_garlic emit --model hg38.model --out_seq artificial.fa --seq_size 10m \\
      --insert_features tes.fa --insert_mode coverage --te_frac 35 --allow_nesting

  # Insert external features, full set:
  rusted_garlic emit --model hg38.model --out_seq artificial.fa --seq_size 10m \\
      --insert_features tes.fa --insert_mode full

  # Insert external features, evenly spaced (seq_size determined by feature set):
  rusted_garlic emit --model hg38.model --out_seq artificial.fa \\
      --insert_features tes.fa --insert_mode evenly-spaced --spacing 5000
")]
struct EmitArgs {
    /// Model file to load
    #[arg(short, long, value_name = "MODEL_FILE")]
    model: PathBuf,

    /// Output artificial sequence FASTA
    #[arg(short, long = "out_seq", value_name = "FASTA_FILE")]
    out_seq: PathBuf,

    /// Size of each sequence to generate (e.g. 1000, 500k, 2m, 1g)
    ///   [default: same size as the modeled sequence; not valid with evenly-spaced]
    #[arg(short, long = "seq_size", value_name = "SIZE")]
    seq_size: Option<String>,

    /// Number of artificial sequences to generate
    #[arg(short = 'N', long = "num_seqs", value_name = "INT", default_value = "1")]
    num_seqs: usize,

    // ---- Legacy internal bombardment ----------------------------------------

    /// TE consensus sequences in FASTA format (enables internal repeat bombardment)
    #[arg(long = "te_cons", value_name = "FASTA_FILE")]
    te_cons: Option<PathBuf>,

    /// Target simple-repeat fraction 0-100 [default: random 0-2 per sequence;
    /// with --tandem_pieces, the source genome's share]
    #[arg(long = "sim_frac", value_name = "PERCENT")]
    sim_frac: Option<f64>,

    /// Insert the scrambled real tandem repeats of this file (from `build
    /// --tandem_pieces` with the same model) instead of imitated ones
    #[arg(long = "tandem_pieces", value_name = "PIECES_FILE", conflicts_with = "perl_compat")]
    tandem_pieces: Option<PathBuf>,

    // ---- External feature insertion -----------------------------------------

    /// Feature sequences in FASTA format to insert into the background sequence
    #[arg(long = "insert_features", value_name = "FASTA_FILE")]
    insert_features: Option<PathBuf>,

    /// Insertion mode for --insert_features [default: coverage]
    ///   coverage:      draw features until --te_frac coverage is reached
    ///   full:          insert every feature in the FASTA exactly once
    ///   evenly-spaced: place features with --spacing bp of background between each
    #[arg(long = "insert_mode", value_name = "MODE", default_value = "coverage")]
    insert_mode: InsertMode,

    /// Target feature coverage 0-100; used by coverage mode and legacy --te_cons
    ///   [default: random 10-60 per sequence]
    #[arg(long = "te_frac", value_name = "PERCENT")]
    te_frac: Option<f64>,

    /// Background bp to place between each feature (evenly-spaced mode only)
    #[arg(long, value_name = "BP")]
    spacing: Option<usize>,

    /// Allow features to be inserted inside previously inserted regions
    ///   (coverage and full modes only)
    #[arg(long = "allow_nesting")]
    allow_nesting: bool,

    // ---- Output options ------------------------------------------------------

    /// Keep inserted repeats uppercase (default: lowercase / soft-masked)
    #[arg(long = "no_soft_mask")]
    no_soft_mask: bool,

    /// Reproduce known GARLIC 1.4 bugs for side-by-side comparison with the Perl
    /// version: inserted bases in evolved repeats are placed one base past the
    /// context they were sampled for, and TE fragments longer than their consensus
    /// are cut to a random 3' piece instead of the full consensus
    #[arg(long = "perl_compat", alias = "perl-compat")]
    perl_compat: bool,

    /// Write a BED file of inserted repeat locations alongside the sequence
    #[arg(long = "out_bed", value_name = "BED_FILE")]
    out_bed: Option<PathBuf>,

    /// Transition rate at CpG sites relative to other sites when evolving
    /// repeats (1 = no CpG effect; ignored with --perl_compat).  The default
    /// reproduces the CpG density of real human chr22 TEs
    #[arg(long = "cpg_rate", value_name = "FLOAT", default_value = "7.0")]
    cpg_rate: f64,

    /// Random seed; the same seed, model, inputs and version give identical output
    ///   [default: random; the seed used is logged]
    #[arg(long, value_name = "INT")]
    seed: Option<u64>,
}

// ---------------------------------------------------------------------------
// Complexity subcommand
// ---------------------------------------------------------------------------

#[derive(Args, Debug)]
#[command(after_help = "\
Examples:
  # Whole-sequence measures for every record in a FASTA:
  rusted-garlic complexity genome.fa

  # Non-overlapping 1 kb windows:
  rusted-garlic complexity genome.fa --win 1000

  # Sliding windows (500 bp step over 1 kb windows), skip if >10% N:
  rusted-garlic complexity genome.fa --win 1000 --step 500 --nmax 0.1

  # Multiple files, k-mers 2-4, write to file:
  rusted-garlic complexity a.fa b.fa --win 1000 --min_kmer 2 --max_kmer 4 --out stats.tsv
")]
struct ComplexityArgs {
    /// Input FASTA file(s) — plain or gzip-compressed
    #[arg(value_name = "FASTA", required = true)]
    inputs: Vec<PathBuf>,

    /// Window size in bp [default: full sequence per record]
    #[arg(short = 'w', long, value_name = "INT")]
    win: Option<usize>,

    /// Step size in bp [default: window size → non-overlapping]
    ///   Use a value smaller than --win for sliding (overlapping) windows.
    #[arg(short = 's', long, value_name = "INT")]
    step: Option<usize>,

    /// Skip windows where the non-ACGT fraction exceeds this value
    #[arg(long, value_name = "FLOAT", default_value = "0.3")]
    nmax: f64,

    /// Minimum k-mer word size for cm/ct/cl measures
    #[arg(long = "min_kmer", alias = "min-kmer", value_name = "INT", default_value = "1")]
    min_kmer: usize,

    /// Maximum k-mer word size for cm/ct/cl measures
    #[arg(long = "max_kmer", alias = "max-kmer", value_name = "INT", default_value = "6")]
    max_kmer: usize,

    /// Output TSV file [default: stdout]
    #[arg(short, long = "out", value_name = "FILE")]
    out: Option<PathBuf>,
}

// ---------------------------------------------------------------------------
// Helpers
// ---------------------------------------------------------------------------

/// Parse a size string with optional suffix k/m/g (case-insensitive) into bytes.
fn parse_size(s: &str) -> Result<usize, String> {
    let s = s.trim();
    let (digits, suffix) = match s.chars().last() {
        Some(c) if c.is_alphabetic() => s.split_at(s.len() - c.len_utf8()),
        _ => (s, ""),
    };
    let base: usize = digits
        .parse()
        .map_err(|_| format!("invalid size value '{}'", digits))?;
    match suffix.to_lowercase().as_str() {
        "" => Ok(base),
        "k" => Ok(base * 1_000),
        "m" => Ok(base * 1_000_000),
        "g" => Ok(base * 1_000_000_000),
        other => Err(format!("unknown size suffix '{}' (use k, m, or g)", other)),
    }
}

fn die(msg: &str) -> ! {
    error!("{}", msg);
    std::process::exit(1);
}

// ---------------------------------------------------------------------------
// Subcommand handlers
// ---------------------------------------------------------------------------

fn run_build(args: BuildArgs) {
    if args.kmer_size < 1 || args.kmer_size > seq_model::MAX_KMER_SIZE {
        die(&format!("--kmer_size must be between 1 and {}", seq_model::MAX_KMER_SIZE));
    }
    if args.win_size < args.kmer_size {
        die("--win_size must be at least --kmer_size");
    }
    if args.num_gc_bins < 1 {
        die("--num_gc_bins must be at least 1");
    }

    // Load gene annotation separately so we can split masking from profiling filter.
    let (gene_body_ivs, exon_ivs) = if let Some(path) = &args.gene_annot {
        info!("Loading gene annotations from {:?}...", path);
        let (bodies, exons) = io::bed::parse_gene_annot(path);
        info!("  {} gene body intervals loaded", bodies.values().map(|v| v.len()).sum::<usize>());
        if args.mask_exon {
            if exons.is_empty() {
                warn!("--mask_exon specified but no exon coordinates found in {:?}; \
                       falling back to gene-body masking", path);
            } else {
                info!("  {} exon intervals loaded", exons.values().map(|v| v.len()).sum::<usize>());
            }
        }
        (bodies, exons)
    } else {
        (io::IntervalMap::new(), io::IntervalMap::new())
    };

    // Pick which gene intervals go into the mask and serve as the profiling filter.
    let gene_mask_ivs = if args.mask_exon && !exon_ivs.is_empty() {
        exon_ivs
    } else {
        gene_body_ivs
    };

    // Genes are masked here; TE and tandem repeat intervals are added to the
    // mask by the model build, which reads each of those files once.
    let gene_mask = if gene_mask_ivs.is_empty() {
        None
    } else {
        let mut mask = MaskSet::new();
        mask.add(gene_mask_ivs.clone());
        Some(mask)
    };
    let gene_filter = if gene_mask_ivs.is_empty() { None } else { Some(&gene_mask_ivs) };

    let pieces = args.tandem_pieces.clone().map(|out| {
        if args.max_real < 8 {
            die("--max_real must be at least 8");
        }
        scrambled::PieceConfig {
            join_gap: args.join_gap,
            flank: args.piece_flank,
            max_real: args.max_real,
            max_pieces: args.max_pieces,
            mask: args.scramble_mask.clone(),
            seed: args.scramble_seed,
            ..scrambled::PieceConfig::new(out)
        }
    });

    let config = ModelConfig {
        mask: gene_mask.as_ref(),
        te_annot_file: args.te_annot.as_deref(),
        tandem_annot_file: args.tandem_annot.as_deref(),
        gene_filter,
        win_size: args.win_size,
        kmer_size: args.kmer_size,
        num_gc_bins: args.num_gc_bins,
        filter_te_tandems: args.filter_te_tandems,
        perl_compat: args.perl_compat,
        print_tables: args.print_tables,
        tandem_pieces: pieces.as_ref(),
    };

    info!("Building model from {:?}...", args.in_seq);
    let m = SeqModel::model(&args.in_seq, Some(&config));

    info!("Saving model to {:?}...", args.model);
    m.to_file(&args.model);

}

fn run_emit(args: EmitArgs) {
    if !(args.cpg_rate >= 1.0) {
        die("--cpg_rate must be >= 1 (1 = no CpG effect)");
    }
    // --- Validate mode/flag combinations ------------------------------------
    if args.insert_features.is_some() {
        match args.insert_mode {
            InsertMode::EvenlySpaced => {
                if args.seq_size.is_some() {
                    die("--seq_size is not permitted with --insert_mode evenly-spaced \
                         (output length is determined by the feature set and --spacing)");
                }
                if args.allow_nesting {
                    die("--allow_nesting is not permitted with --insert_mode evenly-spaced");
                }
                if args.spacing.is_none() {
                    die("--spacing is required with --insert_mode evenly-spaced");
                }
            }
            InsertMode::Coverage | InsertMode::Full => {
                if args.spacing.is_some() {
                    die("--spacing is only valid with --insert_mode evenly-spaced");
                }
                if args.insert_mode == InsertMode::Coverage && args.te_frac.is_none() {
                    // te_frac has a random default — only warn, don't die
                    warn!(
                        "--te_frac not set; coverage mode will use a random target (10–60%)"
                    );
                }
            }
        }
    } else {
        // No insert_features — flags that only make sense with it are errors
        if args.spacing.is_some() {
            die("--spacing requires --insert_features");
        }
        if args.allow_nesting {
            die("--allow_nesting requires --insert_features");
        }
    }

    // --- Load model ---------------------------------------------------------
    info!("Loading model from {:?}...", args.model);
    let model = SeqModel::from_file(&args.model).unwrap_or_else(|e| {
        die(&format!("could not load model: {}", e));
    });

    // --- Parse seq_size -----------------------------------------------------
    let seq_size: Option<usize> = match &args.seq_size {
        Some(s) => Some(parse_size(s).unwrap_or_else(|e| die(&e))),
        None => None,
    };

    // --- Random number generator --------------------------------------------
    // One seeded RNG drives everything (consensus IUPAC resolution included) so
    // --seed reproduces a run exactly.
    let seed = args.seed.unwrap_or_else(rand::random);
    info!("Random seed: {}", seed);
    let mut rng = StdRng::seed_from_u64(seed);

    // --- Load legacy TE consensus if provided --------------------------------
    let consensus_map = args.te_cons.as_deref().map(|path| {
        info!("Loading TE consensus sequences from {:?}...", path);
        let map = consensus::load_fasta(path, &mut rng);
        info!("  {} consensus sequences loaded", map.len());
        map
    });

    let deck = args.tandem_pieces.as_deref().map(|path| {
        info!("Loading scrambled tandem repeats from {:?}...", path);
        let deck = scrambled::PieceDeck::load(path).unwrap_or_else(|e| die(&e));
        if deck.gc_ranges != model.gc_ranges_key() || deck.win_size != model.win_size {
            die("--tandem_pieces was not built with this model (GC classes differ)");
        }
        info!("  {} pieces loaded", deck.len());
        std::cell::RefCell::new(deck)
    });

    let emit_cfg = EmitConfig {
        consensus: consensus_map.as_ref(),
        te_frac: args.te_frac,
        sim_frac: args.sim_frac,
        soft_mask: !args.no_soft_mask,
        perl_compat: args.perl_compat,
        cpg_rate: args.cpg_rate,
        tandem_pieces: deck.as_ref(),
    };

    // --- Open output files --------------------------------------------------
    let fasta_file =
        File::create(&args.out_seq).expect("Unable to create output FASTA file");
    let mut fasta_writer = BufWriter::new(fasta_file);

    let mut bed_writer: Option<BufWriter<File>> = args.out_bed.as_deref().map(|p| {
        BufWriter::new(File::create(p).expect("Unable to create output BED file"))
    });

    // --- Emit sequences -----------------------------------------------------
    let num_seqs = args.num_seqs.max(1);
    for seq_idx in 0..num_seqs {
        let seq_name = if num_seqs == 1 {
            "artificial_sequence".to_string()
        } else {
            format!("artificial_sequence_{}", seq_idx + 1)
        };

        if num_seqs > 1 {
            info!("Generating sequence {}/{}...", seq_idx + 1, num_seqs);
        } else {
            info!("Generating sequence...");
        }

        let (seq, records) = model.emit(seq_size, Some(&emit_cfg), &mut rng);
        info!("Writing {} bp ({})...", seq.len(), seq_name);

        writeln!(fasta_writer, ">{}", seq_name).expect("Write error");
        for chunk in seq.as_bytes().chunks(60) {
            fasta_writer.write_all(chunk).expect("Write error");
            writeln!(fasta_writer).expect("Write error");
        }

        if let Some(ref mut bw) = bed_writer {
            for rec in &records {
                writeln!(
                    bw,
                    "{}\t{}\t{}\t{}\t{}\t{}{}",
                    seq_name, rec.start, rec.end, rec.name, rec.family, rec.strand, rec.extra
                )
                .expect("Write error");
            }
        }
    }
    info!("Done. Wrote {} sequence(s) to {:?}", num_seqs, args.out_seq);
}

// ---------------------------------------------------------------------------
// main
// ---------------------------------------------------------------------------

fn main() {
    let cli = Cli::parse();

    env_logger::Builder::from_env(
        env_logger::Env::default().default_filter_or(cli.log_level.as_str()),
    )
    .format(|buf, record| {
        use std::io::Write;
        match record.level() {
            log::Level::Info => writeln!(buf, "{}", record.args()),
            _ => writeln!(buf, "{}: {}", record.level().as_str().to_lowercase(), record.args()),
        }
    })
    .init();

    match cli.command {
        Commands::Build(args) => run_build(args),
        Commands::Emit(args) => run_emit(args),
        Commands::Complexity(args) => run_complexity(args),
    }
}

// ---------------------------------------------------------------------------
// Complexity handler
// ---------------------------------------------------------------------------

fn run_complexity(args: ComplexityArgs) {
    // Validate k-mer range.
    if args.min_kmer < 1 || args.max_kmer > 6 || args.min_kmer > args.max_kmer {
        die("--min_kmer and --max_kmer must satisfy 1 ≤ min_kmer ≤ max_kmer ≤ 6");
    }
    if args.nmax < 0.0 || args.nmax > 1.0 {
        die("--nmax must be between 0.0 and 1.0");
    }

    let mut writer: Box<dyn std::io::Write> = match &args.out {
        Some(path) => Box::new(BufWriter::new(
            File::create(path).unwrap_or_else(|e| {
                die(&format!("cannot create output file {:?}: {}", path, e))
            }),
        )),
        None => Box::new(BufWriter::new(std::io::stdout())),
    };

    // Write header.
    writeln!(writer, "{}", complexity::tsv_header(args.min_kmer, args.max_kmer))
        .expect("Write error");

    for input_path in &args.inputs {
        let file_label = input_path
            .file_name()
            .and_then(|n| n.to_str())
            .unwrap_or("?");

        info!("Processing {:?}...", input_path);
        let fasta = io::fasta::FastaIter::new(input_path);

        for (seq_name, seq) in fasta {
            let seq_len = seq.len();
            if seq_len == 0 {
                continue;
            }

            // Determine window and step sizes.
            let win = args.win.unwrap_or(seq_len).min(seq_len);
            let step = args.step.unwrap_or(win).max(1);

            let mut start = 0usize;
            while start + win <= seq_len {
                let window = &seq[start..start + win];

                // Count non-ACGT fraction quickly before building full counts.
                let n_frac = window.iter()
                    .filter(|&&b| !matches!(b, b'A' | b'C' | b'G' | b'T'))
                    .count() as f64 / win as f64;

                if n_frac <= args.nmax {
                    let row = complexity::tsv_row(
                        window,
                        file_label,
                        &seq_name,
                        start,
                        args.min_kmer,
                        args.max_kmer,
                    );
                    writeln!(writer, "{}", row).expect("Write error");
                }

                start += step;
            }

            // If whole-sequence mode (win == seq_len) we're done after one window.
            // If windowed but the last window doesn't align, we've already stopped.
        }
        info!("  done.");
    }
}
