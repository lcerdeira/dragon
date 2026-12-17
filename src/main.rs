use anyhow::{Context as _, Result};
use clap::{Parser, Subcommand, ValueEnum};
use std::path::PathBuf;

#[derive(Parser)]
#[command(
    name = "dragon",
    about = "Dragon: resource-efficient sequence alignment against millions of prokaryotic genomes",
    version
)]
struct Cli {
    #[command(subcommand)]
    command: Commands,
}

/// CLI spelling of [`dragon::index::metadata::InputMode`].
#[derive(Copy, Clone, Debug, PartialEq, Eq, ValueEnum)]
enum CliInputMode {
    Assembly,
    Amplicon,
    Clinical,
}

impl From<CliInputMode> for dragon::index::metadata::InputMode {
    fn from(m: CliInputMode) -> Self {
        match m {
            CliInputMode::Assembly => dragon::index::metadata::InputMode::Assembly,
            CliInputMode::Amplicon => dragon::index::metadata::InputMode::Amplicon,
            CliInputMode::Clinical => dragon::index::metadata::InputMode::Clinical,
        }
    }
}

#[derive(Subcommand)]
enum Commands {
    /// Build a Dragon index from a directory of genome FASTA files
    Index {
        /// Directory containing genome FASTA files (.fa, .fasta, .fna)
        #[arg(short, long)]
        input: PathBuf,

        /// Output directory for the Dragon index
        #[arg(short, long)]
        output: PathBuf,

        /// K-mer size for the de Bruijn graph (default: 31)
        #[arg(short, long, default_value = "31")]
        kmer_size: usize,

        /// Number of threads for parallel processing
        #[arg(short = 'j', long, default_value = "4")]
        threads: usize,

        /// Use external-memory construction to reduce peak RAM (e.g., 8 GB instead of 64 GB)
        #[arg(long)]
        low_memory: bool,

        /// Maximum RAM in GB for low-memory mode (default: 8)
        #[arg(long, default_value = "8.0")]
        max_ram: f64,

        /// Automatically split into batches if genome count exceeds RAM capacity.
        /// Each batch is built separately and merged as an overlay for unified querying.
        #[arg(long)]
        auto: bool,

        /// What the input sequence is. This is a correctness setting, not a
        /// tuning knob: it decides whether `dragon type` may read a catalogued
        /// gene's ABSENCE as a deletion (and therefore as resistance).
        ///
        ///   assembly — whole-genome assemblies. A gene that fails to align is
        ///              genuinely deleted, so deletion rules apply.
        ///   amplicon — targeted panel. A gene not in the panel is silent but
        ///              not deleted; absence-based rules are withheld.
        ///   clinical — reads from a clinical/metagenomic specimen, where the
        ///              organism may be a small fraction of the sample and a
        ///              gene may simply be uncovered; absence is withheld too.
        ///
        /// Also sets the default --min-abundance (1 / 3 / 2 respectively).
        #[arg(long, value_enum, default_value = "assembly")]
        input_mode: CliInputMode,

        /// Minimum k-mer multiplicity (GGCAT -s), overriding the default implied
        /// by --input-mode. Higher values drop sequencing-error k-mers; too high
        /// also drops a genuinely low-coverage target, which is the real risk on
        /// low-biomass clinical specimens.
        #[arg(long)]
        min_abundance: Option<usize>,

        /// Fast build: skip path-index compression (leave it as raw v2 instead of
        /// re-encoding to the compressed v4/v5 format). The v2→v4 re-encode is the
        /// dominant finalisation cost on large shards — skipping it speeds the build
        /// up substantially. Trade-off: the index is larger on disk and the path
        /// index is loaded into RAM at query time rather than mmap'd lazily, so this
        /// suits transient or export-only builds, or query hosts with ample RAM.
        /// Run `dragon compact` (or rebuild without this flag) to compress later.
        #[arg(long)]
        fast_build: bool,
    },

    /// Search query sequences against a Dragon index
    Search {
        /// Path to the Dragon index directory
        #[arg(short, long)]
        index: PathBuf,

        /// Additional index shards to search in parallel (multi-index / distributed search).
        /// Each shard is searched independently and results are merged by score.
        /// Useful for large collections split across multiple indices.
        /// Usage: --shard /path/to/idx1 --shard /path/to/idx2 ...
        #[arg(long, value_name = "DIR")]
        shard: Vec<PathBuf>,

        /// Query FASTA/FASTQ file
        #[arg(short, long)]
        query: PathBuf,

        /// Output file (PAF format by default, use --format for others)
        #[arg(short, long, default_value = "-")]
        output: String,

        /// Output format: paf, blast6 (BLAST outfmt 6), blast7 (outfmt 7, with header), summary, or gfa
        #[arg(short, long, default_value = "paf")]
        format: String,

        /// Number of threads
        #[arg(short = 'j', long, default_value = "4")]
        threads: usize,

        /// Maximum RAM usage in GB
        #[arg(long, default_value = "4.0")]
        max_ram: f64,

        /// Minimum seed length
        #[arg(long, default_value = "15")]
        min_seed_len: usize,

        /// Maximum seed frequency (skip seeds more frequent than this)
        #[arg(long, default_value = "10000")]
        max_seed_freq: usize,

        /// Minimum chain score to report
        #[arg(long, default_value = "50")]
        min_chain_score: f64,

        /// Maximum number of target genomes to report per query.
        /// Set to 0 for no cap (report all hits above identity/coverage threshold).
        #[arg(long, default_value = "10")]
        max_target_seqs: usize,

        /// Minimum alignment identity to report (0.0-1.0)
        #[arg(long, default_value = "0.7")]
        min_identity: f64,

        /// Minimum query coverage to report (0.0-1.0)
        #[arg(long, default_value = "0.3")]
        min_query_coverage: f64,

        /// Minimum score ratio: only keep hits with score >= ratio * best_score (0.0-1.0)
        #[arg(long, default_value = "0.1")]
        min_score_ratio: f64,

        /// Search preset. Options:
        ///   default        — balanced defaults (max-target-seqs 10, identity ≥ 0.7)
        ///   amr            — AMR gene surveillance: max-target-seqs 1000, identity ≥ 0.9,
        ///                    coverage ≥ 0.8, batch KmerCache + parallel shards
        ///   fast           — containment-only pre-filter, lower identity threshold (0.5)
        ///   cross-species  — k=7 anchors (5×) for 15-30% divergence (70-85% ANI homologs),
        ///                    identity ≥ 0.5; detects matches solid k=31 seeding misses
        #[arg(long, default_value = "default")]
        preset: String,

        /// Align-once mode: align each distinct reference window exactly once and
        /// project the alignment onto every genome sharing it. WFA work scales with
        /// sequence diversity, not genome count. Forces WFA (skips the graph-DP
        /// aligner); projected records are identical to the default per-genome path.
        #[arg(long)]
        align_once: bool,

        /// Disable batch-query mode (process queries one at a time; required for --dump-seeds)
        #[arg(long)]
        no_batch: bool,

        /// Disable parallel shard loading (load shards one at a time; lower peak RAM)
        #[arg(long)]
        no_parallel_shards: bool,

        /// Hardware profile: laptop (≤8 GB, conservative) or workstation (full resources)
        #[arg(long, default_value = "workstation")]
        profile: String,

        /// GFA context radius: number of unitig steps around each hit (for --format gfa)
        #[arg(long, default_value = "5")]
        gfa_radius: usize,

        /// Disable ML seed scoring (use raw match_len as anchor weight)
        #[arg(long)]
        no_ml: bool,

        /// Path to custom ML seed scorer weights (JSON array of 7 floats)
        #[arg(long)]
        ml_weights: Option<String>,

        /// Dump all seeds with features to a TSV file (for ML training)
        #[arg(long)]
        dump_seeds: Option<String>,

        /// Ground truth genome name for labeling training data (used with --dump-seeds)
        #[arg(long)]
        ground_truth: Option<String>,
    },

    /// Resistance & lineage typing: align a catalogue's reference alleles
    /// against the indexed genomes and report per-genome resistance
    /// (QRDR/RRDR/promoter/structural), lineage/genotype, and corpus-wide
    /// allele frequencies. Uses align-once: each determinant is called once and
    /// reported across every genome carrying the allele.
    Type {
        /// Path to the Dragon index directory
        #[arg(short, long)]
        index: PathBuf,

        /// Additional index shards to search in parallel.
        #[arg(long, value_name = "DIR")]
        shard: Vec<PathBuf>,

        /// Typing catalogue (TOML). See `catalogues/`.
        #[arg(short, long)]
        catalogue: PathBuf,

        /// Output prefix. Writes `<prefix>.typing.tsv` (per genome) and
        /// `<prefix>.alleles.tsv` (corpus allele frequencies). Use "-" for the
        /// per-genome report on stdout only.
        #[arg(short, long, default_value = "-")]
        output: String,

        /// Number of threads
        #[arg(short = 'j', long, default_value = "4")]
        threads: usize,

        /// Maximum RAM usage in GB
        #[arg(long, default_value = "4.0")]
        max_ram: f64,

        /// Max genomes reported per marker (surveillance scale). 0 = no cap.
        #[arg(long, default_value = "100000")]
        max_target_seqs: usize,

        /// Minimum alignment identity to type a marker hit (0.0-1.0)
        #[arg(long, default_value = "0.85")]
        min_identity: f64,

        /// Minimum query coverage to type a marker hit (0.0-1.0)
        #[arg(long, default_value = "0.6")]
        min_query_coverage: f64,

        /// Minimum chain score. Defaults to 0 because typing catalogues contain
        /// very short markers (lineage-barcode windows) that never reach the
        /// gene-tuned threshold used by `search`.
        #[arg(long, default_value = "0")]
        min_chain_score: f64,
    },

    /// Display information about a Dragon index
    Info {
        /// Path to the Dragon index directory
        #[arg(short, long)]
        index: PathBuf,
    },

    /// Dump genome names (from the path index) as a JSON array. Used to retrofit
    /// `genome_names` into an existing Zarr store's zarr.json without a full
    /// re-export — loads only paths.bin (no fm-index / suffix array).
    DumpNames {
        /// Path to the Dragon index directory
        #[arg(short, long)]
        index: PathBuf,
        /// Output JSON file ("-" for stdout)
        #[arg(short, long, default_value = "-")]
        output: String,
    },

    /// Build a signal-level index from genome FASTA files for nanopore signal search
    SignalIndex {
        /// Directory containing genome FASTA files (.fa, .fasta, .fna)
        #[arg(short, long)]
        input: PathBuf,

        /// Output directory for the signal index
        #[arg(short, long)]
        output: PathBuf,

        /// Number of discrete signal levels (alphabet size, default: 16)
        #[arg(long, default_value = "16")]
        num_levels: u8,

        /// Number of threads for parallel processing
        #[arg(short = 'j', long, default_value = "4")]
        threads: usize,

        /// Path to learned signal discretization boundaries (JSON array of floats)
        #[arg(long)]
        signal_boundaries: Option<String>,

        /// Path to a custom pore model (JSON with kmer_size, levels, name)
        #[arg(long)]
        pore_model: Option<String>,
    },

    /// Download genomes or a pre-built Dragon index
    ///
    /// Databases:
    ///   gtdb-r220, allthebacteria-v2, refseq-bacteria  — download pre-built index
    ///   allthebacteria            — download genomes from EBI AllTheBacteria
    ///   refseq                    — download genomes from NCBI RefSeq (bacteria)
    ///   refseq-representative     — download only representative RefSeq genomes
    ///   http://...                — custom URL to a pre-built index tarball
    Download {
        /// Database name or URL (see --help for full list)
        #[arg(short, long)]
        database: String,

        /// Output directory for downloaded genomes or index
        #[arg(short, long)]
        output: PathBuf,

        /// Use external-memory construction if building locally (reduces RAM to ~8 GB)
        #[arg(long)]
        low_memory: bool,

        /// K-mer size for index build (used with allthebacteria/refseq genome downloads)
        #[arg(short, long, default_value = "31")]
        kmer_size: usize,

        /// Number of threads (used with allthebacteria/refseq genome downloads)
        #[arg(short = 'j', long, default_value = "4")]
        threads: usize,

        /// Maximum RAM in GB for low-memory mode (default: 8)
        #[arg(long, default_value = "8.0")]
        max_ram: f64,

        /// Parallel download connections (used with refseq genome downloads)
        #[arg(long, default_value = "8")]
        parallel_downloads: usize,
    },

    /// Search nanopore signal reads against a signal-level index
    SignalSearch {
        /// Path to the signal index directory
        #[arg(short, long)]
        index: PathBuf,

        /// Signal file (TSV, CSV, or SLOW5 format)
        #[arg(short, long)]
        query: PathBuf,

        /// Output file (TSV format, use "-" for stdout)
        #[arg(short, long, default_value = "-")]
        output: String,

        /// Signal k-mer size for search (default: 10)
        #[arg(long, default_value = "10")]
        signal_kmer_size: usize,

        /// Minimum number of k-mer hits to report a genome (default: 3)
        #[arg(long, default_value = "3")]
        min_hits: usize,

        /// Maximum seed frequency (skip signal k-mers more frequent than this)
        #[arg(long, default_value = "10000")]
        max_seed_freq: usize,

        /// Maximum number of results per query read
        #[arg(long, default_value = "50")]
        max_results: usize,

        /// Number of threads
        #[arg(short = 'j', long, default_value = "4")]
        threads: usize,

        /// Disable event detection (treat raw samples 1:1). Only correct for
        /// 1-sample-per-base inputs; real reads need event detection (default on).
        #[arg(long)]
        no_events: bool,

        /// Event-detector half-window in samples (default: 4)
        #[arg(long, default_value = "4")]
        event_window: usize,

        /// Event-detector t-statistic threshold (default: 2.0)
        #[arg(long, default_value = "2.0")]
        event_threshold: f32,

        /// Minimum samples between event boundaries (default: 3)
        #[arg(long, default_value = "3")]
        min_event_len: usize,
    },

    /// Add new genomes to an existing index without full rebuild
    ///
    /// Builds a lightweight overlay index from new genomes. Queries automatically
    /// search both the base index and all overlays. When overlays exceed 10% of
    /// the base, a warning suggests running `dragon compact` for optimal performance.
    Update {
        /// Path to the existing Dragon index
        #[arg(short, long)]
        index: PathBuf,

        /// Directory containing new genome FASTA files to add
        #[arg(short = 'g', long)]
        genomes: PathBuf,

        /// K-mer size (must match the existing index)
        #[arg(short, long, default_value = "31")]
        kmer_size: usize,

        /// Number of threads
        #[arg(short = 'j', long, default_value = "4")]
        threads: usize,

        /// Hardware profile: laptop or workstation
        #[arg(long, default_value = "workstation")]
        profile: String,
    },

    /// Compact overlays by rebuilding the full index
    ///
    /// Merges the base index and all overlay indices into a single optimized index.
    /// Run this when `dragon update` warns that overlays have grown large.
    Compact {
        /// Path to the Dragon index to compact
        #[arg(short, long)]
        index: PathBuf,

        /// Directory containing ALL genome FASTA files (base + overlay genomes)
        #[arg(short = 'g', long)]
        genomes: PathBuf,

        /// K-mer size
        #[arg(short, long, default_value = "31")]
        kmer_size: usize,

        /// Number of threads
        #[arg(short = 'j', long, default_value = "4")]
        threads: usize,

        /// Hardware profile: laptop or workstation
        #[arg(long, default_value = "workstation")]
        profile: String,
    },

    /// Generate a surveillance report from alignment results
    ///
    /// Reads PAF output from `dragon search` and produces a prevalence summary
    /// with species-level statistics, ANI distributions, and diversity metrics.
    /// Designed for AMR gene surveillance and epidemiological queries.
    Summarize {
        /// Input PAF file from `dragon search` (use "-" for stdin)
        #[arg(short, long)]
        input: String,

        /// Output file (use "-" for stdout)
        #[arg(short, long, default_value = "-")]
        output: String,

        /// Output format: tsv or json
        #[arg(long, default_value = "tsv")]
        format: String,

        /// Path to Dragon index (for genome count; optional, uses PAF data otherwise)
        #[arg(long)]
        index: Option<PathBuf>,

        /// Total genomes in database (overrides --index metadata)
        #[arg(long)]
        total_genomes: Option<usize>,
    },

    /// Export an existing Dragon index as a Zarr v3 store (cloud-native format)
    ///
    /// The Zarr store is chunked + Zstd-compressed and can be opened by any
    /// Zarr-aware tool (zarr-python, xarray). Use `dragon search-zarr` to
    /// query the Zarr store directly; existing `fm_index.bin` is not modified.
    ExportZarr {
        /// Path to an existing Dragon index directory
        #[arg(short, long)]
        index: PathBuf,

        /// Output path for the Zarr store (directory)
        #[arg(short, long)]
        output: PathBuf,
    },

    /// Pattern-search a Zarr-backed Dragon index (chunked/compressed reads)
    ///
    /// Reads only the chunks touched by the query, demonstrating cloud-native
    /// random access. Reports matching text positions and their unitig IDs.
    /// For full alignment use `dragon search` against the binary index.
    SearchZarr {
        /// Path to a Zarr store produced by `dragon export-zarr`
        #[arg(short, long)]
        zarr: PathBuf,

        /// Query FASTA file (one pattern per record)
        #[arg(short, long)]
        query: PathBuf,

        /// Output TSV path (use "-" for stdout)
        #[arg(short, long, default_value = "-")]
        output: String,

        /// Output: containment (default, k-mer pre-filter) or blast6/blast7
        /// (full WFA alignment — requires /paths in the store; local store only for now)
        #[arg(short, long, default_value = "containment")]
        format: String,

        /// Align-once mode (with -f blast6/blast7): align each distinct reference
        /// window once and project it onto every genome sharing it. Output is
        /// identical to the per-genome path; only the WFA count drops.
        #[arg(long)]
        align_once: bool,
    },

    /// Migrate a legacy bincode `paths.bin` to the mmap-friendly v2 format.
    ///
    /// Indices built before commit a70a087 store paths.bin as a bincode-
    /// serialised `Vec<GenomePath>` that must be slurped into RAM in full
    /// at search time — for shards >50 GB this OOMs even on 700 GB nodes.
    /// This subcommand stream-converts the file in place (memory-bounded
    /// by the largest single genome's path) and renames the original to
    /// `paths.bin.legacy` for rollback. After migration, search loads the
    /// shard's path index in O(1) via mmap.
    MigratePaths {
        /// Path to a Dragon index directory containing a paths.bin file.
        #[arg(short, long)]
        index: PathBuf,
    },
}

/// Size rayon's global pool from `--threads`/`-j`.
///
/// Without this, `-j` is accepted, stored in `SearchConfig::threads` and never
/// read: the query path's `par_iter` runs on rayon's default pool, which is one
/// thread per logical core the process can see. Two consequences, both real.
///
/// For users, `-j` silently did nothing for `search` and `type`; only
/// `index` honoured it, by passing it to the graph builder directly.
///
/// For measurement, it invalidated a thread-scaling sweep: running `-j 1`
/// through `-j 32` inside a single 32-core allocation ran the SAME
/// configuration thirty-two-fold and measured its noise. The apparent "1.1x
/// plateau" was that artefact. Numbers from before this fix mean nothing unless
/// each point had its own core allocation.
///
/// Called once per invocation, before any parallel work. A failure here is not
/// fatal -- it only means the default pool stands -- but it is reported, since
/// silently ignoring the flag is the bug being fixed.
fn install_thread_pool(threads: usize) {
    if threads == 0 {
        return; // 0 means "let rayon decide", which is its default anyway
    }
    match rayon::ThreadPoolBuilder::new().num_threads(threads).build_global() {
        Ok(()) => log::debug!("rayon global pool: {} threads", threads),
        Err(e) => log::warn!(
            "could not set the thread pool to {} threads ({e}); \
             rayon's default of one per core is in effect",
            threads
        ),
    }
}

fn main() -> Result<()> {
    env_logger::Builder::from_env(env_logger::Env::default().default_filter_or("info")).init();

    let cli = Cli::parse();

    match cli.command {
        Commands::Index {
            input,
            output,
            kmer_size,
            threads,
            low_memory,
            max_ram,
            auto,
            input_mode,
            min_abundance,
            fast_build,
        } => {
            let mode: dragon::index::metadata::InputMode = input_mode.into();
            // An explicit --min-abundance wins; otherwise take the default the
            // input kind implies.
            let min_abundance = min_abundance.unwrap_or_else(|| mode.default_min_abundance());
            log::info!("Dragon index construction");
            log::info!("Input: {:?}", input);
            log::info!("Output: {:?}", output);
            log::info!(
                "Input mode: {} (min-abundance {}){}",
                mode.as_str(),
                min_abundance,
                if mode.absence_is_evidence() {
                    ""
                } else {
                    " — marker absence will be reported as NOT ASSESSED, not as deletion"
                }
            );

            // `--fast-build` skips the path-index v2→v4/v5 compression during
            // finalisation (the dominant cost on large shards). The build pipeline
            // already honours the DRAGON_PATHS_V2 env var in compress_path_index;
            // the flag simply surfaces that as a documented CLI option, including
            // for the per-batch builds spawned by --auto.
            if fast_build {
                log::info!(
                    "Fast build: leaving path index uncompressed (v2); larger on disk, \
                     higher query RAM. Run 'dragon compact' to compress later."
                );
                std::env::set_var("DRAGON_PATHS_V2", "1");
            }

            let max_ram_bytes = if low_memory || auto {
                log::info!(
                    "RAM budget: {:.1} GB",
                    max_ram
                );
                Some((max_ram * 1_073_741_824.0) as usize)
            } else {
                None
            };

            if auto {
                log::info!("Auto-batching enabled: will split large collections if needed");
                dragon::index::auto_batch::build_index_auto(&input, &output, kmer_size, threads, max_ram_bytes)?;
            } else {
                dragon::index::build_index_full(
                    &input, &output, kmer_size, threads, max_ram_bytes, min_abundance, mode,
                )?;
            }
        }

        Commands::Search {
            index,
            shard,
            query,
            output,
            format,
            threads,
            max_ram,
            min_seed_len,
            max_seed_freq,
            min_chain_score,
            max_target_seqs,
            min_identity,
            min_query_coverage,
            min_score_ratio,
            preset,
            align_once,
            no_batch,
            no_parallel_shards,
            profile,
            gfa_radius,
            no_ml,
            ml_weights,
            dump_seeds,
            ground_truth,
        } => {
            log::info!("Dragon search");

            // Apply hardware profile overrides
            let (effective_ram, effective_threads) = match profile.as_str() {
                "laptop" => {
                    log::info!("Using laptop profile (≤8 GB RAM, conservative threading)");
                    (max_ram.min(8.0), threads.min(4))
                }
                _ => (max_ram, threads),
            };

            // Apply preset overrides on top of explicit CLI flags.
            // Preset values are defaults; explicit flags take precedence.
            let (
                eff_max_target_seqs,
                eff_min_identity,
                eff_min_query_coverage,
                eff_batch,
                eff_parallel_shards,
                eff_cross_species,
            ) = match preset.as_str() {
                "cross-species" => {
                    log::info!(
                        "Preset cross-species: k=7-8 anchors (5×), identity ≥ 0.5, \
                         coverage ≥ 0.3 — detects homologs at 70-85% ANI"
                    );
                    (
                        max_target_seqs,
                        if (min_identity - 0.7).abs() < 1e-9 { 0.5 } else { min_identity },
                        min_query_coverage,
                        !no_batch,
                        !no_parallel_shards,
                        true,  // cross_species = true
                    )
                }
                "amr" => {
                    // AMR surveillance: high recall (many hits per gene) but bounded.
                    // usize::MAX caused direct_align to run WFA against all 30K+
                    // genomes for mecA etc., taking hours.  1000 per gene gives full
                    // database coverage for most AMR genes while keeping runtime sane.
                    log::info!(
                        "Preset amr: max-target-seqs 1000, identity ≥ 0.9, \
                         coverage ≥ 0.8, batch+parallel shards enabled"
                    );
                    (
                        if max_target_seqs == 10 { 1_000 } else { max_target_seqs },
                        if (min_identity - 0.7).abs() < 1e-9 { 0.9 } else { min_identity },
                        if (min_query_coverage - 0.3).abs() < 1e-9 { 0.8 } else { min_query_coverage },
                        !no_batch,
                        !no_parallel_shards,
                        false,  // cross_species
                    )
                }
                "fast" => {
                    log::info!("Preset fast: identity ≥ 0.5, batch+parallel enabled");
                    (
                        max_target_seqs,
                        if (min_identity - 0.7).abs() < 1e-9 { 0.5 } else { min_identity },
                        min_query_coverage,
                        !no_batch,
                        !no_parallel_shards,
                        false,  // cross_species
                    )
                }
                _ => (max_target_seqs, min_identity, min_query_coverage, !no_batch, !no_parallel_shards, false),
            };

            install_thread_pool(effective_threads);
            let config = dragon::query::SearchConfig {
                index_dir: index.clone().into(),
                min_seed_len,
                max_seed_freq,
                min_chain_score,
                // 0 means "no cap" — map to usize::MAX so truncate() is a no-op
                max_target_seqs: if eff_max_target_seqs == 0 { usize::MAX } else { eff_max_target_seqs },
                threads: effective_threads,
                max_ram_gb: effective_ram,
                min_identity: eff_min_identity,
                min_query_coverage: eff_min_query_coverage,
                min_score_ratio,
                no_ml,
                ml_weights_path: ml_weights,
                dump_seeds_path: dump_seeds,
                ground_truth_genome: ground_truth,
                batch_queries: eff_batch,
                parallel_shards: eff_parallel_shards,
                cross_species: eff_cross_species,
                align_once,
                typing: None,
                candidate_target: None,
            };

            let results = if shard.is_empty() {
                dragon::query::search_with_overlays(&query, &config)?
            } else {
                // Multi-index (sharded) search: combine --index + --shard args
                let mut all_indices = vec![index.clone()];
                all_indices.extend(shard.clone());
                log::info!("Multi-index search across {} shards", all_indices.len());
                dragon::query::search_multi_index(&query, &all_indices, &config)?
            };

            // Write output
            let mut writer: Box<dyn std::io::Write> = if output == "-" {
                Box::new(std::io::stdout())
            } else {
                Box::new(std::fs::File::create(&output)?)
            };

            // Load path and color indices for summary/gfa modes (lazy)
            let _need_indices = matches!(format.as_str(), "summary" | "gfa");

            // Effective database size for BLAST E-values: total searched bases
            // (sum of total_unitig_bases across the primary index and all shards).
            let blast_db_size: u64 = if matches!(format.as_str(), "blast6" | "blast" | "blast7") {
                let mut total = dragon::index::metadata::load_metadata(&index)
                    .map(|m| m.total_unitig_bases)
                    .unwrap_or(0);
                for s in &shard {
                    total += dragon::index::metadata::load_metadata(s)
                        .map(|m| m.total_unitig_bases)
                        .unwrap_or(0);
                }
                total
            } else {
                0
            };

            for (result_idx, result) in results.iter().enumerate() {
                let mut records = result.alignments.clone();
                for record in &mut records {
                    record.query_name = result.query_name.clone();
                }

                match format.as_str() {
                    "paf" => dragon::io::paf::write_paf(&mut writer, &records)?,
                    "blast6" => dragon::io::blast::write_blast_tabular(&mut writer, &records, blast_db_size, false)?,
                    "blast" | "blast7" => dragon::io::blast::write_blast_tabular(&mut writer, &records, blast_db_size, result_idx == 0)?,
                    "summary" => {
                        // Load metadata to get total genome count
                        let metadata = dragon::index::metadata::load_metadata(&index)?;
                        let summaries = dragon::io::summary::summarise_hits(
                            &records,
                            metadata.num_genomes,
                        );
                        dragon::io::summary::write_summary(
                            &mut writer,
                            &result.query_name,
                            &summaries,
                        )?;
                    }
                    "gfa" => {
                        let path_index = dragon::index::paths::load_path_index(&index)?;
                        let color_index = dragon::index::color::load_color_index(&index)?;
                        let fm_index = dragon::index::fm::load_fm_index(&index)?;
                        let unitig_lengths: Vec<u64> = fm_index.cumulative_lengths.lengths().to_vec();
                        let unitigs = dragon::index::unitig::UnitigSet::from_fm_text(&fm_index.text, &unitig_lengths);
                        let subgraphs = dragon::io::graph_context::extract_hit_subgraphs(
                            &records,
                            &path_index,
                            &color_index,
                            &unitigs,
                            gfa_radius,
                        );
                        dragon::io::graph_context::write_gfa(&mut writer, &subgraphs)?;
                    }
                    _ => anyhow::bail!("Unknown output format: {}. Use paf, blast6, blast7, summary, or gfa", format),
                }
            }

            log::info!(
                "Search complete: {} queries, {} total alignments",
                results.len(),
                results.iter().map(|r| r.alignments.len()).sum::<usize>()
            );
        }

        Commands::Type {
            index,
            shard,
            catalogue,
            output,
            threads,
            max_ram,
            max_target_seqs,
            min_identity,
            min_query_coverage,
            min_chain_score,
        } => {
            log::info!("Dragon type: resistance & lineage typing");

            let ctx = dragon::typing::TypingContext::from_path(&catalogue)
                .context("loading typing catalogue")?;

            // Only markers with a real DNA reference can be used as queries;
            // skip (and warn about) any left as a placeholder.
            let is_dna = |s: &str| {
                !s.is_empty() && s.bytes().all(|b| matches!(b, b'A'|b'C'|b'G'|b'T'|b'a'|b'c'|b'g'|b't'|b'N'|b'n'))
            };
            let mut fasta = String::new();
            let mut usable = 0usize;
            for m in &ctx.catalogue.markers {
                if is_dna(&m.ref_cds) {
                    fasta.push('>');
                    fasta.push_str(&m.name);
                    fasta.push('\n');
                    fasta.push_str(&m.ref_cds);
                    fasta.push('\n');
                    usable += 1;
                } else {
                    log::warn!(
                        "marker '{}' has a placeholder/invalid ref_cds — skipping. \
                         Populate it with the real reference CDS to type this gene.",
                        m.name
                    );
                }
            }
            if usable == 0 {
                anyhow::bail!(
                    "no usable markers in catalogue '{}': every ref_cds is a placeholder. \
                     Populate reference sequences (e.g. from CT18 / H37Rv) first.",
                    catalogue.display()
                );
            }
            log::info!("typing with {}/{} markers", usable, ctx.catalogue.markers.len());

            // Write the marker reference alleles as the query set.
            let query_path = std::env::temp_dir()
                .join(format!("dragon_type_query_{}.fa", std::process::id()));
            std::fs::write(&query_path, fasta).context("writing marker query FASTA")?;

            install_thread_pool(threads);
            let config = dragon::query::SearchConfig {
                index_dir: index.clone().into(),
                min_seed_len: 15,
                max_seed_freq: 10_000,
                // Typing catalogues mix long CDS markers with very short ones
                // (lineage-barcode windows are ~120 bp). A chain-score floor
                // tuned for genes silently discards every short marker — it
                // dropped all 1,081 TB barcode windows, so no lineage was ever
                // called. Identity and coverage are the meaningful filters here.
                min_chain_score,
                max_target_seqs: if max_target_seqs == 0 { usize::MAX } else { max_target_seqs },
                threads,
                max_ram_gb: max_ram,
                min_identity,
                min_query_coverage,
                min_score_ratio: 0.0,
                no_ml: false,
                ml_weights_path: None,
                dump_seeds_path: None,
                ground_truth_genome: None,
                // Set per length class below — batch mode is unsafe for short
                // markers (see the partitioning code).
                batch_queries: true,
                parallel_shards: true,
                cross_species: false,
                align_once: true, // typing rides the align-once path
                typing: Some(ctx.clone()),
                // Surveillance typing must see EVERY carrier. The default cap
                // fills the candidate set with wild-type carriers of a core
                // gene and then stops, so genomes carrying a variant unitig at
                // the locus are never aligned — on 12,845 Typhi genomes that
                // lost the parC marker for 801/818 (98%) of the parC S80I
                // carriers, i.e. it discarded precisely the resistant genomes.
                candidate_target: Some(u64::MAX),
            };

            // Search one LENGTH CLASS at a time.
            //
            // Batch mode builds a single KmerCache for one `primary_k` chosen
            // across the whole query set. A typing catalogue spans three orders
            // of magnitude — ~120 bp lineage-barcode windows, ~200 bp promoter
            // windows, multi-kb CDS — and the classes need different k. Batching
            // them together silently returns ZERO hits for whichever class is
            // outvoted: with genes only, all 1,081 barcode windows vanished (no
            // lineage ever called); once barcodes dominated the catalogue it
            // flipped and the genes lost their hits instead (rifampicin
            // sensitivity fell from 94.9% to 49.6%). Both failures are silent.
            //
            // Partitioning keeps batch-mode speed while making each batch
            // length-homogeneous.
            let class_of = |len: usize| -> usize {
                if len < 300 { 0 } else if len < 1500 { 1 } else { 2 }
            };
            let mut by_class: std::collections::BTreeMap<usize, Vec<&dragon::typing::catalogue::Marker>> =
                std::collections::BTreeMap::new();
            for m in &ctx.catalogue.markers {
                if is_dna(&m.ref_cds) {
                    by_class.entry(class_of(m.ref_cds.len())).or_default().push(m);
                }
            }

            let mut records = Vec::new();
            for (class, markers) in &by_class {
                let mut fasta = String::new();
                for m in markers {
                    fasta.push('>');
                    fasta.push_str(&m.name);
                    fasta.push('\n');
                    fasta.push_str(&m.ref_cds);
                    fasta.push('\n');
                }
                let qp = std::env::temp_dir().join(format!(
                    "dragon_type_q{}_{}.fa", class, std::process::id()));
                std::fs::write(&qp, fasta).context("writing marker query FASTA")?;
                log::info!(
                    "typing length-class {} ({} markers, {}..{} bp)",
                    class, markers.len(),
                    markers.iter().map(|m| m.ref_cds.len()).min().unwrap_or(0),
                    markers.iter().map(|m| m.ref_cds.len()).max().unwrap_or(0),
                );

                let results = if shard.is_empty() {
                    dragon::query::search_with_overlays(&qp, &config)?
                } else {
                    let mut all = vec![index.clone()];
                    all.extend(shard.clone());
                    dragon::query::search_multi_index(&qp, &all, &config)?
                };
                let _ = std::fs::remove_file(&qp);

                for result in &results {
                    for aln in &result.alignments {
                        let mut r = aln.clone();
                        r.query_name = result.query_name.clone();
                        records.push(r);
                    }
                }
            }
            let _ = std::fs::remove_file(&query_path);
            // The input mode is a property of how the index was BUILT, so it is
            // read back from the index rather than re-asked here — the user
            // cannot forget it at typing time, and an amplicon index can never
            // silently yield deletion calls. Shards are assumed homogeneous; a
            // mismatch is reported rather than silently resolved.
            let input_mode = dragon::index::metadata::load_metadata(&index)
                .map(|m| m.input_mode)
                .unwrap_or_default();
            for sh in &shard {
                if let Ok(m) = dragon::index::metadata::load_metadata(sh) {
                    if m.input_mode != input_mode {
                        log::warn!(
                            "shard {:?} was built as '{}' but the primary index is '{}'; \
                             using the primary index's mode — absence-based calls may be \
                             unreliable across this mix",
                            sh,
                            m.input_mode.as_str(),
                            input_mode.as_str()
                        );
                    }
                }
            }
            if !input_mode.absence_is_evidence() {
                log::info!(
                    "input mode '{}': marker absence is NOT evidence of deletion — \
                     affected markers reported as not_assessed",
                    input_mode.as_str()
                );
            }
            let report = dragon::typing::report::build_report_with_mode(
                &records,
                &ctx.catalogue,
                input_mode,
            );

            if output == "-" {
                let mut w = std::io::stdout();
                dragon::typing::report::write_tsv(&mut w, &report)?;
            } else {
                let per_genome = format!("{}.typing.tsv", output);
                let alleles = format!("{}.alleles.tsv", output);
                let mut w1 = std::fs::File::create(&per_genome)?;
                dragon::typing::report::write_tsv(&mut w1, &report)?;
                let mut w2 = std::fs::File::create(&alleles)?;
                dragon::typing::report::write_allele_freq_tsv(&mut w2, &report)?;
                log::info!("wrote {} and {}", per_genome, alleles);
            }
            log::info!(
                "typed {} genomes; {} distinct alleles across the corpus",
                report.genomes.len(),
                report.allele_counts.len()
            );
        }

        Commands::DumpNames { index, output } => {
            let pidx = dragon::index::paths::load_path_index(&index)
                .context("load path index (paths.bin)")?;
            let n = pidx.num_genomes();
            let mut names: Vec<String> = Vec::with_capacity(n);
            for gid in 0..n as u32 {
                names.push(pidx.genome_meta(gid).map(|(name, _)| name).unwrap_or_default());
            }
            let json = serde_json::to_string(&names)?;
            if output == "-" {
                println!("{json}");
            } else {
                std::fs::write(&output, &json)?;
            }
            log::info!("dumped {} genome names to {}", names.len(), output);
        }

        Commands::Info { index } => {
            let metadata = dragon::index::metadata::load_metadata(&index)?;
            println!("Dragon Index Information");
            println!("========================");
            println!("Version:         {}", metadata.version);
            println!("K-mer size:      {}", metadata.kmer_size);
            println!("Genomes:         {}", metadata.num_genomes);
            println!("Unitigs:         {}", metadata.num_unitigs);
            println!("Total bases:     {}", metadata.total_unitig_bases);

            // Show disk usage
            let index_path = std::path::Path::new(&index);
            if index_path.exists() {
                let mut total_size = 0u64;
                for entry in std::fs::read_dir(index_path)? {
                    let entry = entry?;
                    total_size += entry.metadata()?.len();
                }
                println!(
                    "Index size:      {:.2} GB",
                    total_size as f64 / 1_073_741_824.0
                );
            }
        }

        Commands::Download {
            database,
            output,
            low_memory,
            kmer_size,
            threads,
            max_ram,
            parallel_downloads,
        } => {
            log::info!("Dragon download");

            std::fs::create_dir_all(&output)?;

            // Detect download tools
            let has_curl = std::process::Command::new("curl")
                .arg("--version")
                .stdout(std::process::Stdio::null())
                .stderr(std::process::Stdio::null())
                .status()
                .map(|s| s.success())
                .unwrap_or(false);

            let has_wget = std::process::Command::new("wget")
                .arg("--version")
                .stdout(std::process::Stdio::null())
                .stderr(std::process::Stdio::null())
                .status()
                .map(|s| s.success())
                .unwrap_or(false);

            if !has_curl && !has_wget {
                anyhow::bail!(
                    "Neither curl nor wget found in PATH. Please install one and retry."
                );
            }

            // Helper: download a single URL to a file
            let download_file = |url: &str, dest: &std::path::Path| -> Result<()> {
                log::info!("Downloading {} -> {:?}", url, dest);
                let status = if has_curl {
                    std::process::Command::new("curl")
                        .args(["-L", "--retry", "3", "--retry-delay", "5", "-o"])
                        .arg(dest)
                        .arg(url)
                        .arg("--progress-bar")
                        .status()?
                } else {
                    std::process::Command::new("wget")
                        .args(["--tries=3", "--waitretry=5", "-O"])
                        .arg(dest)
                        .arg(url)
                        .arg("--show-progress")
                        .status()?
                };
                if !status.success() {
                    anyhow::bail!("Download failed: {}", url);
                }
                Ok(())
            };

            match database.as_str() {
                // ===========================================================
                // Pre-built index downloads (tarball → extract)
                // ===========================================================
                "gtdb-r220" | "allthebacteria-v2" | "refseq-bacteria" => {
                    let url = match database.as_str() {
                        "gtdb-r220" => {
                            log::info!("Downloading GTDB r220 representative genomes index (~15 GB)");
                            "https://zenodo.org/records/dragon-indices/files/dragon-gtdb-r220.tar.gz"
                        }
                        "allthebacteria-v2" => {
                            log::info!("Downloading AllTheBacteria v2 index (~100 GB)");
                            "https://zenodo.org/records/dragon-indices/files/dragon-allthebacteria-v2.tar.gz"
                        }
                        "refseq-bacteria" => {
                            log::info!("Downloading RefSeq bacteria index (~50 GB)");
                            "https://zenodo.org/records/dragon-indices/files/dragon-refseq-bacteria.tar.gz"
                        }
                        _ => unreachable!(),
                    };

                    let tarball = output.join("dragon-index.tar.gz");
                    download_file(url, &tarball)?;

                    log::info!("Extracting {:?} -> {:?}", tarball, output);
                    let extract_status = std::process::Command::new("tar")
                        .arg("xzf")
                        .arg(&tarball)
                        .arg("-C")
                        .arg(&output)
                        .status()?;
                    if !extract_status.success() {
                        anyhow::bail!("Extraction failed");
                    }
                    std::fs::remove_file(&tarball)?;

                    log::info!(
                        "Download complete. Search with:\n  dragon search --index {:?} --query <reads.fasta>",
                        output
                    );
                }

                // ===========================================================
                // AllTheBacteria: download genomes → build index → package
                // ===========================================================
                "allthebacteria" => {
                    let atb_release = "0.2";
                    let atb_base = format!(
                        "https://ftp.ebi.ac.uk/pub/databases/AllTheBacteria/Releases/{}/assembly",
                        atb_release
                    );
                    log::info!(
                        "AllTheBacteria release {}: downloading genomes from EBI",
                        atb_release
                    );
                    log::info!("Source: {}", atb_base);

                    let genome_dir = output.join("genomes");
                    let index_dir = output.join("index");
                    let downloads_dir = output.join("downloads");
                    std::fs::create_dir_all(&genome_dir)?;
                    std::fs::create_dir_all(&index_dir)?;
                    std::fs::create_dir_all(&downloads_dir)?;

                    // Step 1: Fetch the file listing
                    let listing_file = downloads_dir.join("listing.html");
                    download_file(&atb_base, &listing_file)?;

                    let listing = std::fs::read_to_string(&listing_file)?;

                    // Parse tar archive URLs from directory listing
                    let archive_urls: Vec<String> = listing
                        .lines()
                        .filter_map(|line| {
                            // Match href="something.tar.{xz,gz,zst}"
                            let href_start = line.find("href=\"")?;
                            let rest = &line[href_start + 6..];
                            let href_end = rest.find('"')?;
                            let href = &rest[..href_end];
                            if href.ends_with(".tar.xz")
                                || href.ends_with(".tar.gz")
                                || href.ends_with(".tar.zst")
                            {
                                let url = if href.starts_with("http") {
                                    href.to_string()
                                } else {
                                    format!("{}/{}", atb_base, href)
                                };
                                Some(url)
                            } else {
                                None
                            }
                        })
                        .collect();

                    if archive_urls.is_empty() {
                        anyhow::bail!(
                            "No assembly archives found at {}. \
                             Check AllTheBacteria release and try:\n  \
                             bash aws/build_allthebacteria_index.sh",
                            atb_base
                        );
                    }

                    log::info!("Found {} assembly archive(s)", archive_urls.len());

                    // Step 2: Download + extract each archive
                    for (i, url) in archive_urls.iter().enumerate() {
                        let filename = url.rsplit('/').next().unwrap_or("archive.tar.xz");
                        let local_path = downloads_dir.join(filename);

                        log::info!(
                            "[{}/{}] Downloading {}",
                            i + 1,
                            archive_urls.len(),
                            filename
                        );
                        download_file(url, &local_path)?;

                        log::info!("Extracting {} -> {:?}", filename, genome_dir);
                        let tar_flag = if filename.ends_with(".tar.gz") {
                            "xzf"
                        } else if filename.ends_with(".tar.xz") {
                            "xJf"
                        } else {
                            // .tar.zst — extract via zstd pipe
                            let status = std::process::Command::new("sh")
                                .arg("-c")
                                .arg(format!(
                                    "zstd -d {:?} --stdout | tar -xf - -C {:?}",
                                    local_path, genome_dir
                                ))
                                .status()?;
                            if !status.success() {
                                log::warn!("Failed to extract {}", filename);
                            }
                            // Remove archive to save disk
                            let _ = std::fs::remove_file(&local_path);
                            continue;
                        };

                        let status = std::process::Command::new("tar")
                            .arg(tar_flag)
                            .arg(&local_path)
                            .arg("-C")
                            .arg(&genome_dir)
                            .status()?;
                        if !status.success() {
                            log::warn!("Failed to extract {}", filename);
                        }

                        // Remove archive to save disk
                        let _ = std::fs::remove_file(&local_path);
                    }

                    // Decompress any .gz FASTAs
                    log::info!("Decompressing gzipped FASTA files...");
                    let _ = std::process::Command::new("sh")
                        .arg("-c")
                        .arg(format!(
                            "find {:?} -name '*.fna.gz' -exec gunzip -f {{}} \\; 2>/dev/null; \
                             find {:?} -name '*.fa.gz' -exec gunzip -f {{}} \\; 2>/dev/null; \
                             find {:?} -name '*.fasta.gz' -exec gunzip -f {{}} \\; 2>/dev/null",
                            genome_dir, genome_dir, genome_dir
                        ))
                        .status();

                    // Flatten nested directories
                    let _ = std::process::Command::new("sh")
                        .arg("-c")
                        .arg(format!(
                            "find {:?} -mindepth 2 \\( -name '*.fna' -o -name '*.fa' -o -name '*.fasta' \\) \
                             -exec mv -n {{}} {:?}/ \\; 2>/dev/null; \
                             find {:?} -mindepth 1 -type d -empty -delete 2>/dev/null",
                            genome_dir, genome_dir, genome_dir
                        ))
                        .status();

                    let genome_count = dragon::io::fasta::list_fasta_files(&genome_dir)
                        .map(|v: Vec<std::path::PathBuf>| v.len())
                        .unwrap_or(0);
                    log::info!("AllTheBacteria: {} genome files ready", genome_count);

                    if genome_count == 0 {
                        anyhow::bail!("No FASTA files found after extraction");
                    }

                    // Step 3: Build index
                    log::info!("Building Dragon index (k={}, threads={})...", kmer_size, threads);
                    let max_ram_bytes = if low_memory {
                        log::info!("Low-memory mode: {:.1} GB RAM budget", max_ram);
                        Some((max_ram * 1_073_741_824.0) as usize)
                    } else {
                        None
                    };
                    dragon::index::build_index_with_options(
                        &genome_dir, &index_dir, kmer_size, threads, max_ram_bytes,
                    )?;

                    // Step 4: Package tarball
                    let tarball = output.join(format!(
                        "dragon_allthebacteria_v{}_k{}.tar.gz",
                        atb_release, kmer_size
                    ));
                    log::info!("Packaging index -> {:?}", tarball);
                    let status = std::process::Command::new("tar")
                        .arg("-czf")
                        .arg(&tarball)
                        .arg("-C")
                        .arg(&output)
                        .arg("index")
                        .status()?;
                    if !status.success() {
                        log::warn!("Tarball creation failed — index is still usable at {:?}", index_dir);
                    } else {
                        log::info!(
                            "Tarball created: {:?} ({:.2} GB)",
                            tarball,
                            std::fs::metadata(&tarball)?.len() as f64 / 1_073_741_824.0
                        );
                    }

                    log::info!(
                        "Done! {} genomes indexed.\n  \
                         Search: dragon search --index {:?} --query <reads.fasta>\n  \
                         Distribute: upload {:?} to Zenodo/S3",
                        genome_count, index_dir, tarball
                    );
                }

                // ===========================================================
                // RefSeq: download genomes → build index → package
                // ===========================================================
                db @ ("refseq" | "refseq-representative") => {
                    let representative_only = db == "refseq-representative";
                    let assembly_summary_url =
                        "https://ftp.ncbi.nlm.nih.gov/genomes/refseq/bacteria/assembly_summary.txt";

                    log::info!(
                        "RefSeq bacteria{}: downloading genomes from NCBI",
                        if representative_only { " (representative only)" } else { "" }
                    );

                    let genome_dir = output.join("genomes");
                    let index_dir = output.join("index");
                    let downloads_dir = output.join("downloads");
                    std::fs::create_dir_all(&genome_dir)?;
                    std::fs::create_dir_all(&index_dir)?;
                    std::fs::create_dir_all(&downloads_dir)?;

                    // Step 1: Download assembly summary
                    let summary_file = downloads_dir.join("assembly_summary.txt");
                    log::info!("Downloading assembly summary...");
                    download_file(assembly_summary_url, &summary_file)?;

                    // Step 2: Parse FTP URLs from assembly summary
                    let summary_text = std::fs::read_to_string(&summary_file)?;
                    let mut ftp_urls: Vec<String> = Vec::new();

                    for line in summary_text.lines() {
                        if line.starts_with('#') {
                            continue;
                        }
                        let cols: Vec<&str> = line.split('\t').collect();
                        if cols.len() < 20 {
                            continue;
                        }

                        let refseq_category = cols[4];
                        let assembly_level = cols[11];
                        let ftp_path = cols[19];

                        if ftp_path == "na" {
                            continue;
                        }

                        let include = if representative_only {
                            refseq_category == "representative genome"
                                || refseq_category == "reference genome"
                        } else {
                            assembly_level == "Complete Genome"
                                || assembly_level == "Chromosome"
                        };

                        if include {
                            // Build URL: ftp_path/basename_genomic.fna.gz
                            let basename = ftp_path.rsplit('/').next().unwrap_or("");
                            let url = format!(
                                "{}/{}_genomic.fna.gz",
                                ftp_path.replace("ftp://", "https://"),
                                basename
                            );
                            ftp_urls.push(url);
                        }
                    }

                    log::info!("Found {} genomes to download", ftp_urls.len());

                    if ftp_urls.is_empty() {
                        anyhow::bail!("No genomes found in assembly summary");
                    }

                    // Step 3: Download genomes in parallel using xargs
                    //
                    // Write URL list to file, then use xargs + curl for parallel downloads.
                    let url_list_file = downloads_dir.join("urls.txt");
                    std::fs::write(
                        &url_list_file,
                        ftp_urls
                            .iter()
                            .map(|u| u.as_str())
                            .collect::<Vec<_>>()
                            .join("\n"),
                    )?;

                    log::info!(
                        "Downloading {} genomes ({} parallel connections)...",
                        ftp_urls.len(),
                        parallel_downloads
                    );
                    log::info!("This may take several hours.");

                    // Download each genome: curl → gunzip → genome_dir/basename.fna
                    // We use a shell loop with background jobs for parallelism.
                    let download_script = format!(
                        r#"
download_one() {{
    URL="$1"
    BASENAME=$(basename "$URL" .gz)
    DEST="{genome_dir}/$BASENAME"
    [ -f "$DEST" ] && return 0
    curl -sL --retry 3 --retry-delay 2 "$URL" 2>/dev/null | gunzip -c > "$DEST" 2>/dev/null
    [ ! -s "$DEST" ] && rm -f "$DEST"
}}
export -f download_one 2>/dev/null

TOTAL=$(wc -l < "{url_file}")
DONE=0
while IFS= read -r URL; do
    while [ "$(jobs -r 2>/dev/null | wc -l)" -ge {parallel} ]; do
        sleep 0.2
    done
    download_one "$URL" &
    DONE=$((DONE + 1))
    if [ $((DONE % 5000)) -eq 0 ]; then
        echo "  Progress: $DONE / $TOTAL genomes..."
    fi
done < "{url_file}"
wait
echo "  Download complete."
"#,
                        genome_dir = genome_dir.display(),
                        url_file = url_list_file.display(),
                        parallel = parallel_downloads,
                    );

                    let status = std::process::Command::new("bash")
                        .arg("-c")
                        .arg(&download_script)
                        .status()?;

                    if !status.success() {
                        log::warn!("Some genome downloads may have failed — continuing with what we have");
                    }

                    let genome_count = dragon::io::fasta::list_fasta_files(&genome_dir)
                        .map(|v: Vec<std::path::PathBuf>| v.len())
                        .unwrap_or(0);
                    log::info!("RefSeq: {} genome files ready", genome_count);

                    if genome_count == 0 {
                        anyhow::bail!("No FASTA files found after download");
                    }

                    // Step 4: Build index
                    log::info!("Building Dragon index (k={}, threads={})...", kmer_size, threads);
                    let max_ram_bytes = if low_memory {
                        log::info!("Low-memory mode: {:.1} GB RAM budget", max_ram);
                        Some((max_ram * 1_073_741_824.0) as usize)
                    } else {
                        None
                    };
                    dragon::index::build_index_with_options(
                        &genome_dir, &index_dir, kmer_size, threads, max_ram_bytes,
                    )?;

                    // Step 5: Package tarball
                    let mode = if representative_only {
                        "representative"
                    } else {
                        "complete"
                    };
                    let tarball = output.join(format!(
                        "dragon_refseq_{}_k{}.tar.gz",
                        mode, kmer_size
                    ));
                    log::info!("Packaging index -> {:?}", tarball);
                    let status = std::process::Command::new("tar")
                        .arg("-czf")
                        .arg(&tarball)
                        .arg("-C")
                        .arg(&output)
                        .arg("index")
                        .status()?;
                    if !status.success() {
                        log::warn!("Tarball creation failed — index is still usable at {:?}", index_dir);
                    } else {
                        log::info!(
                            "Tarball created: {:?} ({:.2} GB)",
                            tarball,
                            std::fs::metadata(&tarball)?.len() as f64 / 1_073_741_824.0
                        );
                    }

                    log::info!(
                        "Done! {} genomes indexed.\n  \
                         Search: dragon search --index {:?} --query <reads.fasta>\n  \
                         Distribute: upload {:?} to Zenodo/S3",
                        genome_count, index_dir, tarball
                    );
                }

                // ===========================================================
                // Custom URL: download pre-built index tarball
                // ===========================================================
                custom if custom.starts_with("http") => {
                    log::info!("Downloading custom index from: {}", custom);

                    let tarball = output.join("dragon-index.tar.gz");
                    download_file(custom, &tarball)?;

                    log::info!("Extracting {:?} -> {:?}", tarball, output);
                    let extract_status = std::process::Command::new("tar")
                        .arg("xzf")
                        .arg(&tarball)
                        .arg("-C")
                        .arg(&output)
                        .status()?;
                    if !extract_status.success() {
                        anyhow::bail!("Extraction failed");
                    }
                    std::fs::remove_file(&tarball)?;

                    log::info!(
                        "Download complete. Search with:\n  dragon search --index {:?} --query <reads.fasta>",
                        output
                    );
                }

                _ => {
                    anyhow::bail!(
                        "Unknown database: {}.\n\n\
                         Pre-built indices (download only):\n  \
                           gtdb-r220            GTDB r220 representative genomes (~15 GB)\n  \
                           allthebacteria-v2    AllTheBacteria v2 index (~100 GB)\n  \
                           refseq-bacteria      RefSeq bacteria index (~50 GB)\n\n\
                         Download genomes + build index:\n  \
                           allthebacteria       Download from EBI + build index\n  \
                           refseq               Download complete genomes from NCBI + build\n  \
                           refseq-representative Download representative genomes only + build\n\n\
                         Custom:\n  \
                           http://...           Any URL to a .tar.gz index tarball",
                        database
                    );
                }
            }
        }

        Commands::SignalIndex {
            input,
            output,
            num_levels,
            threads,
            signal_boundaries,
            pore_model,
        } => {
            log::info!("Dragon signal index construction");
            log::info!("Input: {:?}", input);
            log::info!("Output: {:?}", output);
            log::info!("Discrete levels: {}", num_levels);

            // Load alphabet: use learned boundaries if provided, else equal-width
            let alphabet = if let Some(ref bounds_path) = signal_boundaries {
                let data = std::fs::read_to_string(bounds_path)?;
                let boundaries: Vec<f32> = serde_json::from_str(&data)?;
                log::info!("Loaded {} learned signal boundaries from {}", boundaries.len(), bounds_path);
                dragon::signal::SignalAlphabet::from_boundaries(boundaries)
            } else {
                dragon::signal::SignalAlphabet::new(num_levels)
            };

            // Load pore model: use custom if provided, else default
            let model = if let Some(ref model_path) = pore_model {
                let path = std::path::Path::new(model_path);
                dragon::signal::model::PoreModel::load_from_file(path)
                    .unwrap_or_else(|| {
                        log::warn!("Failed to load custom pore model, using default");
                        dragon::signal::model::load_default_model()
                    })
            } else {
                dragon::signal::model::load_default_model()
            };

            let config = dragon::signal::SignalIndexConfig {
                alphabet,
                pore_model: model,
                threads,
            };

            dragon::signal::index::build_signal_index(&input, &output, &config)?;

            log::info!("Signal index construction complete");
        }

        Commands::SignalSearch {
            index,
            query,
            output,
            signal_kmer_size,
            min_hits,
            max_seed_freq,
            max_results,
            threads,
            no_events,
            event_window,
            event_threshold,
            min_event_len,
        } => {
            log::info!("Dragon signal search");
            log::info!("Index: {:?}", index);
            log::info!("Query: {:?}", query);
            log::info!("Event detection: {}", if no_events { "OFF (raw 1:1)" } else { "ON" });

            let config = dragon::signal::SignalSearchConfig {
                index_dir: index.into(),
                signal_kmer_size,
                min_hits,
                max_seed_freq,
                max_results,
                threads,
                use_events: !no_events,
                event_window,
                event_threshold,
                min_event_len,
            };

            let results = dragon::signal::search::search_signal_file(&query, &config)?;

            // Write output
            let mut writer: Box<dyn std::io::Write> = if output == "-" {
                Box::new(std::io::stdout())
            } else {
                Box::new(std::fs::File::create(&output)?)
            };

            dragon::signal::search::write_signal_results(&results, &mut writer)?;

            log::info!(
                "Signal search complete: {} reads, {} total hits",
                results.len(),
                results.iter().map(|r| r.hits.len()).sum::<usize>()
            );
        }

        Commands::Update {
            index,
            genomes,
            kmer_size,
            threads,
            profile,
        } => {
            log::info!("Dragon incremental update");

            let hw = dragon::profile::HardwareProfile::from_name(&profile);
            hw.log_settings();

            let effective_threads = threads.min(hw.max_threads);
            let ram_budget = hw.ram_budget();

            let entry = dragon::index::update::add_genomes(
                &index,
                &genomes,
                kmer_size,
                effective_threads,
                ram_budget,
            )?;

            log::info!(
                "Update complete: overlay '{}' with {} genomes (offset: {})",
                entry.name,
                entry.num_genomes,
                entry.genome_offset
            );
        }

        Commands::Compact {
            index,
            genomes,
            kmer_size,
            threads,
            profile,
        } => {
            log::info!("Dragon index compaction");

            let hw = dragon::profile::HardwareProfile::from_name(&profile);
            hw.log_settings();

            let effective_threads = threads.min(hw.max_threads);
            let ram_budget = hw.ram_budget();

            dragon::index::update::compact(
                &index,
                &genomes,
                kmer_size,
                effective_threads,
                ram_budget,
            )?;
        }

        Commands::Summarize {
            input,
            output,
            format,
            index,
            total_genomes,
        } => {
            log::info!("Dragon summarize");

            // Determine total genomes in database
            let db_genomes = if let Some(n) = total_genomes {
                n
            } else if let Some(ref idx_dir) = index {
                let metadata = dragon::index::metadata::load_metadata(idx_dir)?;
                metadata.num_genomes
            } else {
                log::warn!("No --index or --total-genomes provided; prevalence will be reported as 0");
                0
            };

            // Read PAF input
            let records = if input == "-" {
                let stdin = std::io::stdin();
                dragon::io::summary::parse_paf(std::io::BufReader::new(stdin.lock()))
            } else {
                let file = std::fs::File::open(&input)?;
                dragon::io::summary::parse_paf(std::io::BufReader::new(file))
            };

            log::info!("Parsed {} PAF records", records.len());

            // Group records by query
            let mut query_groups: std::collections::HashMap<String, (usize, Vec<dragon::io::paf::PafRecord>)> =
                std::collections::HashMap::new();
            for record in records {
                let entry = query_groups
                    .entry(record.query_name.clone())
                    .or_insert_with(|| (record.query_len, Vec::new()));
                entry.1.push(record);
            }

            let query_data: Vec<(String, usize, Vec<dragon::io::paf::PafRecord>)> = query_groups
                .into_iter()
                .map(|(name, (len, recs))| (name, len, recs))
                .collect();

            let report = dragon::io::summary::build_surveillance_report(&query_data, db_genomes);

            // Write output
            let mut writer: Box<dyn std::io::Write> = if output == "-" {
                Box::new(std::io::stdout())
            } else {
                Box::new(std::fs::File::create(&output)?)
            };

            match format.as_str() {
                "tsv" => dragon::io::summary::write_surveillance_tsv(&mut writer, &report)?,
                "json" => dragon::io::summary::write_surveillance_json(&mut writer, &report)?,
                _ => anyhow::bail!("Unknown format: {}. Use tsv or json", format),
            }

            log::info!(
                "Surveillance report: {} queries, {} species detected",
                report.total_queries,
                report.aggregate_species.len()
            );
        }

        Commands::ExportZarr { index, output } => {
            log::info!("Exporting Dragon index to Zarr v3 store");
            log::info!("Source: {:?}", index);
            log::info!("Dest:   {:?}", output);
            let stats = dragon::index::zarr_backend::export_to_zarr(&index, &output)?;
            log::info!(
                "Export complete: {} unitigs, {} genomes, {} text bytes, {} SA entries, {} bitmap bytes, {} path bytes",
                stats.num_unitigs, stats.num_genomes, stats.text_len, stats.sa_len, stats.colors_bytes, stats.paths_bytes
            );
            if stats.paths_bytes == 0 {
                log::warn!(
                    "/paths was NOT exported. To enable full WFA alignment via 'dragon search-zarr', \
                     run 'dragon migrate-paths -i {:?}' first, then re-run export-zarr.",
                    index
                );
            }
        }

        Commands::SearchZarr { zarr, query, output, format, align_once } => {
            // Dispatch on URL scheme: http(s):// → lazy HTTP reader; else filesystem.
            let zarr_str = zarr.to_string_lossy();
            let is_http = zarr_str.starts_with("http://") || zarr_str.starts_with("https://");

            log::info!(
                "Searching Zarr store {:?} ({})",
                zarr,
                if is_http { "HTTP lazy" } else { "filesystem" }
            );

            let records = dragon::io::fasta::read_sequences(&query)?;
            let mut writer: Box<dyn std::io::Write> = if output == "-" {
                Box::new(std::io::BufWriter::new(std::io::stdout()))
            } else {
                Box::new(std::io::BufWriter::new(std::fs::File::create(&output)?))
            };
            use std::io::Write as _;

            // ── BLAST output: full WFA alignment, reusing the binary-index aligner ──
            // (search-zarr -f blast6/blast7). Reference is sourced from the Zarr's
            // /paths; local store only for now (HTTP-lazy alignment is pending).
            if matches!(format.as_str(), "blast6" | "blast7" | "blast") {
                if is_http {
                    anyhow::bail!(
                        "search-zarr -f {format} (full alignment) needs a local Zarr store with \
                         /paths; HTTP-lazy alignment is not yet implemented — download the store, \
                         or use the default containment output over HTTP."
                    );
                }
                let aref = dragon::query::zarr_align::load_zarr_ref(&zarr)?;
                let want_header = format != "blast6";
                let mut first = true;
                for rec in &records {
                    let paf = dragon::query::zarr_align::align_query(
                        &aref, &rec.seq, &rec.name, 0, 10_000, 0.7, 0.3, align_once,
                    )?;
                    dragon::io::blast::write_blast_tabular(
                        &mut writer, &paf, aref.db_size, want_header && first,
                    )?;
                    first = false;
                }
                log::info!("search-zarr blast: aligned {} queries", records.len());
                return Ok(());
            }

            writeln!(writer, "query\tquery_len\tkmers_hit\tbest_genome\tbest_genome_name\tbest_shared\tcontainment\tgenomes_at_best\tgenomes_hit")?;

            // k-mer seeding containment search.
            //
            // A whole-query exact match (the old behaviour) fails because a
            // long query spans unitig junctions, where the FM-index text has
            // separator bytes — so the contiguous query does not exist in the
            // text.  Instead we extract k-mers (each guaranteed to lie within a
            // single unitig), search each, map hits to genomes via the colour
            // index, and rank genomes by k-mer containment — the same strategy
            // as the in-memory pipeline, but every read is a chunked HTTP/file
            // fetch.
            //
            // `kmer_search` is a closure: |kmer| -> Vec<(unitig_id)>
            // `colors_of`  is a closure: |unitig_id| -> Vec<genome_id>
            /// Reverse complement of a k-mer, for canonical-orientation lookups.
            fn revcomp_kmer(kmer: &[u8]) -> Vec<u8> {
                kmer.iter()
                    .rev()
                    .map(|&b| match b {
                        b'A' | b'a' => b'T',
                        b'T' | b't' => b'A',
                        b'C' | b'c' => b'G',
                        b'G' | b'g' => b'C',
                        other => other,
                    })
                    .collect()
            }

            fn containment_over_zarr(
                seq: &[u8],
                k: usize,
                mut kmer_positions: impl FnMut(&[u8]) -> anyhow::Result<Vec<u64>>,
                mut pos_to_unitig: impl FnMut(u64) -> Option<(u32, u32)>,
                mut colors_of: impl FnMut(u32) -> anyhow::Result<Vec<u32>>,
            ) -> anyhow::Result<(usize, Option<(u32, usize)>, usize, usize)> {
                use std::collections::HashMap;
                if seq.len() < k {
                    return Ok((0, None, 0, 0));
                }
                // Sample up to ~200 k-mers across the query (stride-based).
                let total = seq.len() - k + 1;
                let stride = (total / 200).max(1);
                let mut genome_hits: HashMap<u32, usize> = HashMap::new();
                let mut seen_unitig_colors: HashMap<u32, Vec<u32>> = HashMap::new();
                let mut kmers_hit = 0usize;
                let mut p = 0usize;
                while p + k <= seq.len() {
                    let kmer = &seq[p..p + k];
                    let has_ambig = kmer.iter().any(|&b| {
                        !matches!(b, b'A'|b'C'|b'G'|b'T'|b'a'|b'c'|b'g'|b't')
                    });
                    if !has_ambig {
                        // Search BOTH strands. The compacted de Bruijn graph stores
                        // each unitig in a canonical orientation, so a gene whose
                        // unitig was canonicalised reverse-complemented does not
                        // appear forward in the text at all — searching only the
                        // forward k-mer silently returns nothing for roughly half of
                        // all sequences. The in-memory path (KmerCache) already
                        // searches both strands; this one must match it.
                        let mut positions = kmer_positions(kmer)?;
                        let rc = revcomp_kmer(kmer);
                        if rc != kmer {
                            positions.extend(kmer_positions(&rc)?);
                            positions.sort_unstable();
                            positions.dedup();
                        }
                        if !positions.is_empty() && positions.len() <= 10_000 {
                            kmers_hit += 1;
                            // Collect distinct unitigs this k-mer maps to.
                            let mut distinct = std::collections::HashSet::new();
                            for pos in &positions {
                                if let Some((uid, _)) = pos_to_unitig(*pos) {
                                    distinct.insert(uid);
                                }
                            }
                            // Credit each genome at most once per k-mer: a genome
                            // may appear in several unitigs this k-mer maps to, and
                            // without dedup `shared` can exceed `kmers_hit`, making
                            // the reported containment exceed 1.0.
                            let mut genomes_this_kmer = std::collections::HashSet::new();
                            for uid in distinct {
                                if !seen_unitig_colors.contains_key(&uid) {
                                    seen_unitig_colors.insert(uid, colors_of(uid)?);
                                }
                                for &g in &seen_unitig_colors[&uid] {
                                    genomes_this_kmer.insert(g);
                                }
                            }
                            for g in genomes_this_kmer {
                                *genome_hits.entry(g).or_insert(0) += 1;
                            }
                        }
                    }
                    p += stride;
                }
                // Deterministic best: highest shared count, ties broken by the
                // smallest genome id (avoids run-to-run variation from HashMap's
                // randomized iteration order). Also count how many genomes tie at
                // that maximum — prevalence of the matched k-mer set.
                let max_shared = genome_hits.values().copied().max();
                let (best, genomes_at_best) = match max_shared {
                    Some(mx) => {
                        let mut best_g = u32::MAX;
                        let mut n = 0usize;
                        for (&g, &c) in &genome_hits {
                            if c == mx {
                                n += 1;
                                if g < best_g { best_g = g; }
                            }
                        }
                        (Some((best_g, mx)), n)
                    }
                    None => (None, 0usize),
                };
                let genomes_hit = genome_hits.len();
                Ok((kmers_hit, best, genomes_at_best, genomes_hit))
            }

            if is_http {
                let idx = dragon::index::zarr_http::HttpZarrIndex::open(&zarr_str)
                    .context("open HTTP Zarr index")?;
                log::info!(
                    "HTTP Zarr: {} unitigs, {} genomes, k={}, SA={} entries",
                    idx.num_unitigs, idx.num_genomes, idx.kmer_size, idx.sa_len
                );
                let k = idx.kmer_size;
                let names = &idx.genome_names;
                for rec in records {
                    let (kmers_hit, best, genomes_at_best, genomes_hit) = containment_over_zarr(
                        &rec.seq, k,
                        |kmer| idx.search(kmer),
                        |pos| idx.position_to_unitig(pos),
                        |uid| Ok(idx.get_colors(uid)?.iter().collect()),
                    )?;
                    match best {
                        Some((g, shared)) => {
                            let containment = shared as f64 / kmers_hit.max(1) as f64;
                            let gname = names.get(g as usize).map(String::as_str).unwrap_or("");
                            writeln!(writer, "{}\t{}\t{}\t{}\t{}\t{}\t{:.4}\t{}\t{}",
                                rec.name, rec.seq.len(), kmers_hit, g, gname, shared, containment, genomes_at_best, genomes_hit)?;
                        }
                        None => writeln!(writer, "{}\t{}\t0\t\t\t\t0\t0\t0", rec.name, rec.seq.len())?,
                    }
                }
            } else {
                let fm = dragon::index::zarr_backend::ZarrFmIndex::open(&zarr)?;
                let colors = dragon::index::zarr_backend::ZarrColorIndex::open(&zarr)?;
                log::info!(
                    "Filesystem Zarr: {} unitigs, {} genomes, k={}, {} text bytes",
                    fm.num_unitigs, fm.num_genomes, fm.kmer_size, fm.text_len
                );
                let k = fm.kmer_size;
                let names = &fm.genome_names;
                for rec in records {
                    let (kmers_hit, best, genomes_at_best, genomes_hit) = containment_over_zarr(
                        &rec.seq, k,
                        |kmer| fm.search(kmer),
                        |pos| fm.position_to_unitig(pos),
                        |uid| Ok(colors.get_colors(uid)?.iter().collect()),
                    )?;
                    match best {
                        Some((g, shared)) => {
                            let containment = shared as f64 / kmers_hit.max(1) as f64;
                            let gname = names.get(g as usize).map(String::as_str).unwrap_or("");
                            writeln!(writer, "{}\t{}\t{}\t{}\t{}\t{}\t{:.4}\t{}\t{}",
                                rec.name, rec.seq.len(), kmers_hit, g, gname, shared, containment, genomes_at_best, genomes_hit)?;
                        }
                        None => writeln!(writer, "{}\t{}\t0\t\t\t\t0\t0\t0", rec.name, rec.seq.len())?,
                    }
                }
            }
        }

        Commands::MigratePaths { index } => {
            log::info!("Migrating paths.bin in {:?} to v2 format", index);
            let stats = dragon::index::paths::migrate_paths_to_v2(&index)?;
            if stats.already_v2 {
                log::info!("paths.bin already in v2 format — nothing to do");
            } else {
                let old_gb = stats.old_size as f64 / 1_073_741_824.0;
                let new_gb = stats.new_size as f64 / 1_073_741_824.0;
                let saved = old_gb - new_gb;
                log::info!(
                    "Migrated {} genomes: {:.2} GB -> {:.2} GB ({:.2} GB saved); legacy backup at paths.bin.legacy",
                    stats.num_genomes, old_gb, new_gb, saved
                );
            }
        }
    }

    Ok(())
}
