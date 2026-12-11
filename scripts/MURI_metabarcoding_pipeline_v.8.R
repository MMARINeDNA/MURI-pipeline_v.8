##############################################################################
##                  Kelly Lab Metabarcoding Pipeline -- v8.0                 ##
##                  Stage-and-run model with self-archiving                  ##
##############################################################################
## Two-mode design:                                                          ##
##   STAGE MODE: when sourced from SCRIPTS_DIR, copies all needed scripts    ##
##     into a timestamped archive folder, then either exits (STAGE_ONLY=T)   ##
##     or sources the archived copy of itself to run the actual analysis.    ##
##   RUN MODE: when sourced from inside an archive folder, sources its own   ##
##     local copies of LCA function and BLAST template and runs the pipeline.##
##                                                                           ##
## You only ever edit the live file in SCRIPTS_DIR. The archive is a frozen  ##
## record of exactly what code ran for each project.                         ##
##############################################################################

suppressMessages({
  library(tidyverse)
  library(dada2)
  library(digest)
  library(seqinr)
  library(sys)
  library(ShortRead)
  library(here)
  library(reticulate)
})

# =============================================================================
# CONFIG -- edit only this block
# =============================================================================
#
# This pipeline separates two kinds of paths:
#
#   CENTRAL paths -- pipeline code (SCRIPTS_DIR), BLAST DB (BLAST_DB_*),
#   hash DB (HASH_DB_DIR), and the negative taxids list -- all live under
#   PIPELINE_ROOT. These don't change between projects. The hash DB grows
#   organically; every run learns from prior ones regardless of which
#   project they belonged to.
#
#   PER-PROJECT paths -- PROJECT_ROOT (this project's home; contains both
#   the trimmed/ inputs and the output/, dada2-filtered/, script_archive/
#   outputs), TRIMMED_DIR (input fastqs), RUN_NAME. These are the only
#   things you edit between subset/project runs.

# --- CENTRAL paths (rarely change) -------------------------------------------

PIPELINE_ROOT <- "/Users/Eldridge/Desktop/z.Scripps_Postdoc_work/MURI-pipeline_v.8"
SCRIPTS_DIR   <- file.path(PIPELINE_ROOT, "scripts")
HASH_DB_DIR   <- file.path(PIPELINE_ROOT, "hash_db")  # canonical <PRIMER>_database.csv lives here

# BLAST DB paths -- the value is the prefix passed to blastn -db, i.e. the
# path up to but not including the .nhr/.nin/.nsq extensions. Set the one
# you're using for your current BLASTSCOPE; leave the others as NA_character_
# until you set them up.
BLAST_DB_VERTEBRATE <- file.path(PIPELINE_ROOT, "vert_mito_blastdb/vertebrate_mito_blast")
BLAST_DB_EUKARYOTE  <- NA_character_

# Optional taxid exclusion list (central, alongside the BLAST DB)
NEGATIVE_TAXIDS_FILE <- file.path(PIPELINE_ROOT, "MURI_taxids_to_exclude.txt")

# --- PER-PROJECT paths (edit per project / subset) ---------------------------

PROJECT_ROOT  <- "/Users/Eldridge/Desktop/z.Scripps_Postdoc_work/March26_inshore_and_Winters/results_run1_RL2601"
TRIMMED_DIR   <- "/Users/Eldridge/Desktop/z.Scripps_Postdoc_work/March26_inshore_and_Winters/01.Cleaned_trimmed/run1_RL2601"

RUN_NAME      <- "GGBC2604_RL2601"
PRIMERNAME    <- "MV1"
BLASTSCOPE    <- "vertebrate"   # "vertebrate" or "eukaryote"

# --- Sample name extraction --------------------------------------------------
# The basename is matched against SAMPLE_NAME_PATTERN; the part *before* the
# match is the sample name. The default pattern catches "_R1" or "_R2"
# anywhere downstream of the sample name (and any suffix that follows like
# "_001.fastq.gz", ".trimmed.fastq.gz", etc.).
# Examples:
#   "eOWT_100_1_MV1_R1.trimmed.fastq.gz"      -> "eOWT_100_1_MV1"
#   "RL2501_F046_1_MV1_R1.trimmed.fastq.gz"   -> "RL2501_F046_1_MV1"
#   "RL2501_F047_1_1_MV1_R1.trimmed.fastq.gz" -> "RL2501_F047_1_1_MV1"
#   "PrefixJunk_91925_1_S12_R1_001.fastq.gz"  -> "PrefixJunk_91925_1_S12"
# This handles variable-field naming (e.g. some samples have an extra
# replicate field) so you don't have to count fields per dataset.
# The regex requires _R[12] followed by '.' or '_' so a bare "R10000" in a
# sample name won't false-match.
SAMPLE_NAME_PATTERN <- "_R[12](\\.|_).*$"

# --- Staging behavior --------------------------------------------------------
# FALSE = stage AND run (most common)
# TRUE  = stage only, then exit; you can inspect/edit the archive before running
STAGE_ONLY    <- FALSE

# --- Hash database: which canonical to load ----------------------------------
# By default the canonical filename is <PRIMER>_database.csv (i.e. the file
# named after PRIMERNAME). Set HASH_DB_NAME to the basename of an alternate
# DB in HASH_DB_DIR when you want to load a curated/regional build instead
# (e.g. a Washington+California DB for MV1). NULL or "" = use the default.
HASH_DB_NAME            <- "MV1_database_WA_and_CA.csv"  # NULL = use default <PRIMER>_database.csv

# --- Hash database use -------------------------------------------------------
# Whether to load the canonical hash DB and skip BLAST for hashes already
# annotated. Off by default so each run is self-contained unless you
# explicitly opt in.
# FALSE = ignore any canonical DB; BLAST every ASV from scratch
# TRUE  = try to load the canonical; if missing, fall through to fresh BLAST
USE_HASHDB              <- FALSE

# --- Hash database carry-forward ---------------------------------------------
# Independent of USE_HASHDB: a USE_HASHDB=FALSE + PROMOTE=TRUE run is the
# normal way to seed/refresh the canonical from a known-clean run.
# FALSE = safe: write merged DB tagged with RUN_NAME, leave canonical alone
# TRUE  = promote: also overwrite canonical so next run picks it up
PROMOTE_DB_TO_CANONICAL <- FALSE

# --- Conda + taxonkit --------------------------------------------------------
CONDA_ENV     <- "MURI"
TAXONKIT_PATH <- "/Users/Eldridge/opt/anaconda3/envs/MURI/bin/taxonkit"

# --- Threading ---------------------------------------------------------------
# Thread cap for dada2 steps. dada()'s memory use scales roughly linearly with
# threads on macOS (each forked worker holds a copy of the working set), so on
# memory-constrained machines it's better to cap this. Set to TRUE for "all
# cores" (was the previous default), or an integer.
# On HPC, set the MAX_THREADS_ENV environment variable before running R to
# override this -- the Puma submit script does this automatically with
# SLURM_CPUS_PER_TASK so you don't have to edit the pipeline per-job.
MAX_THREADS   <- {
  .env_threads <- Sys.getenv("MAX_THREADS_ENV", unset = NA)
  if (is.na(.env_threads) || !nzchar(.env_threads)) {
    6                                       # default for laptop runs
  } else {
    as.integer(.env_threads)
  }
}

# --- BLAST templates (live in SCRIPTS_DIR) -----------------------------------
# At stage time, the template is copied into the archive AND its path lines
# are rewritten to match this run's directories. The template in SCRIPTS_DIR
# is read but never written. Only the BLAST parameters (-perc_identity etc.)
# need to be maintained in the template -- paths are injected by the pipeline.
BLAST_TEMPLATES <- list(
  vertebrate = "MURIblast_vertebrate_template_2-localnteuk_EKW.sh",
  eukaryote  = "MURIblast_eukaryote_template_2-localnteuk_EKW.sh"  # adjust when added
)
# Lookup table mapping BLASTSCOPE to the corresponding DB path, set above
# in the CENTRAL paths block.
BLAST_DB_PER_SCOPE <- list(
  vertebrate = BLAST_DB_VERTEBRATE,
  eukaryote  = BLAST_DB_EUKARYOTE
)
stopifnot("BLASTSCOPE must match a key in BLAST_TEMPLATES" =
            BLASTSCOPE %in% names(BLAST_TEMPLATES))
stopifnot("BLASTSCOPE must match a key in BLAST_DB_PER_SCOPE" =
            BLASTSCOPE %in% names(BLAST_DB_PER_SCOPE))

# =============================================================================
# DERIVED PATHS -- do not edit
# =============================================================================

FILTERED_DIR <- file.path(PROJECT_ROOT, "dada2-filtered")
OUTPUT_DIR   <- file.path(PROJECT_ROOT, "output")
TMP_DIR      <- file.path(PROJECT_ROOT, "tmp")

# =============================================================================
# DETECT WHERE THIS FILE IS RUNNING FROM (drives stage vs run mode)
# =============================================================================

# Robust path detection: works for source(), Rscript, and RStudio interactive.
.this_file <- (function() {
  # source() puts $ofile in one of the frames; find it by walking the stack.
  for (i in seq_len(sys.nframe())) {
    f <- tryCatch(sys.frame(-i)$ofile, error = function(e) NULL)
    if (!is.null(f) && nzchar(f)) return(normalizePath(f, mustWork = FALSE))
  }
  args <- commandArgs(trailingOnly = FALSE)
  m <- grep("^--file=", args, value = TRUE)
  if (length(m) > 0) return(normalizePath(sub("^--file=", "", m[1]), mustWork = FALSE))
  if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
    p <- rstudioapi::getActiveDocumentContext()$path
    if (nzchar(p)) return(normalizePath(p, mustWork = FALSE))
  }
  NA_character_
})()

if (is.na(.this_file)) {
  stop("Could not detect this file's path. Source the file via source('...path...'), ",
       "Rscript, or save it in RStudio before running.")
}

.this_dir <- normalizePath(dirname(.this_file), mustWork = FALSE)
.IS_STAGED <- normalizePath(.this_dir, mustWork = FALSE) !=
              normalizePath(SCRIPTS_DIR, mustWork = FALSE)

# =============================================================================
# UPFRONT PATH VALIDATION
# Fail fast (before staging, before doing any work) if anything's wrong.
# Collects all problems and reports them together so you don't fix one and
# discover the next on the next run.
# =============================================================================

if (!.IS_STAGED) {
  .problems <- character(0)

  # Required directories that must exist before we start
  .required_dirs <- list(
    PIPELINE_ROOT = PIPELINE_ROOT,
    PROJECT_ROOT  = PROJECT_ROOT,
    TRIMMED_DIR   = TRIMMED_DIR,
    SCRIPTS_DIR   = SCRIPTS_DIR
  )
  for (nm in names(.required_dirs)) {
    p <- .required_dirs[[nm]]
    if (!dir.exists(p)) {
      .problems <- c(.problems,
        sprintf("  %-13s does not exist or is not a directory:\n                %s",
                nm, p))
    }
  }

  # Required files
  .required_files <- list(
    `LCA function`     = file.path(SCRIPTS_DIR, "LCA_function_5.0.R"),
    `Primer data CSV`  = file.path(SCRIPTS_DIR, "primer.data.csv"),
    `BLAST template`   = file.path(SCRIPTS_DIR, BLAST_TEMPLATES[[BLASTSCOPE]])
  )
  for (nm in names(.required_files)) {
    p <- .required_files[[nm]]
    if (!file.exists(p)) {
      .problems <- c(.problems,
        sprintf("  %-13s missing:\n                %s", nm, p))
    }
  }

  # BLAST DB (only the .nhr/.nin/.nsq triplet check would be exhaustive; do a
  # cheap check that something with that prefix exists)
  .blast_db <- BLAST_DB_PER_SCOPE[[BLASTSCOPE]]
  if (is.na(.blast_db) || !nzchar(.blast_db)) {
    .problems <- c(.problems,
      sprintf("  BLAST DB      BLAST_DB_PER_SCOPE$%s is not set", BLASTSCOPE))
  } else {
    .blast_db_files <- list.files(dirname(.blast_db),
                                  pattern = paste0("^", basename(.blast_db), "\\."),
                                  full.names = FALSE)
    if (length(.blast_db_files) == 0) {
      .problems <- c(.problems,
        sprintf("  BLAST DB      no files found matching prefix:\n                %s", .blast_db))
    }
  }

  # TRIMMED_DIR sanity: should contain _R1 files either directly (single-run)
  # or in subdirectories (multi-run).
  if (dir.exists(TRIMMED_DIR)) {
    .r1_top    <- list.files(TRIMMED_DIR, pattern = "_R1", recursive = FALSE)
    .r1_recur  <- list.files(TRIMMED_DIR, pattern = "_R1", recursive = TRUE)
    if (length(.r1_recur) == 0) {
      .problems <- c(.problems,
        sprintf("  TRIMMED_DIR   contains no files matching '_R1' (top-level or in subdirs):\n                %s",
                TRIMMED_DIR))
    }
  }

  # Optional files: warn but do not fail
  .optional_files <- list(
    `Negative taxids` = NEGATIVE_TAXIDS_FILE
  )
  for (nm in names(.optional_files)) {
    p <- .optional_files[[nm]]
    if (!is.null(p) && nzchar(p) && !file.exists(p)) {
      message(sprintf("Note: %s not found (this may be expected on a first run): %s",
                      nm, p))
    }
  }

  # Canonical hash DB: when USE_HASHDB = TRUE we look for the canonical, but
  # missing is not fatal -- we just note it and the run falls through to a
  # fresh BLAST. The per-run hash DB is written out either way.
  if (isTRUE(USE_HASHDB)) {
    .canonical_basename <- if (!is.null(HASH_DB_NAME) && nzchar(HASH_DB_NAME)) {
      HASH_DB_NAME
    } else {
      sprintf("%s_database.csv", PRIMERNAME)
    }
    .canonical_hashdb <- file.path(HASH_DB_DIR, .canonical_basename)
    if (!file.exists(.canonical_hashdb)) {
      message(sprintf("Note: USE_HASHDB = TRUE but canonical DB not found at:\n  %s\n  Falling through to fresh BLAST; the per-run hash DB will still be written.",
                      .canonical_hashdb))
    }
  }

  if (length(.problems) > 0) {
    stop("Pre-flight path checks failed. Nothing has been staged or modified.\n",
         "Fix these and re-source:\n\n",
         paste(.problems, collapse = "\n"),
         call. = FALSE)
  }
  message("Pre-flight path checks passed.")
}

# =============================================================================
# STAGE MODE: copy everything into a timestamped archive and re-source from there
# =============================================================================

if (!.IS_STAGED) {

  # Archive dir, with timestamp suffix if a same-day archive already exists
  .stamp_base <- format(Sys.time(), "%Y%m%d")
  .archive_candidate <- file.path(PROJECT_ROOT, "script_archive",
                                  sprintf("%s_%s", RUN_NAME, .stamp_base))
  if (dir.exists(.archive_candidate)) {
    .stamp <- format(Sys.time(), "%Y%m%d_%H%M")
    .archive_candidate <- file.path(PROJECT_ROOT, "script_archive",
                                    sprintf("%s_%s", RUN_NAME, .stamp))
    # Extreme edge case: same minute -- add seconds
    if (dir.exists(.archive_candidate)) {
      .stamp <- format(Sys.time(), "%Y%m%d_%H%M%S")
      .archive_candidate <- file.path(PROJECT_ROOT, "script_archive",
                                      sprintf("%s_%s", RUN_NAME, .stamp))
    }
  }
  SCRIPT_ARCHIVE_DIR <- .archive_candidate
  dir.create(SCRIPT_ARCHIVE_DIR, showWarnings = FALSE, recursive = TRUE)

  # Files to snapshot. The archive captures only files that are EDITABLE --
  # pipeline code, BLAST template, LCA function, primer data. Stable shared
  # resources (BLAST DB, canonical hash DB, taxid exclusion list) are
  # referenced by path at run time, not copied; they're managed centrally
  # at PIPELINE_ROOT.
  .blast_template_src <- file.path(SCRIPTS_DIR, BLAST_TEMPLATES[[BLASTSCOPE]])
  if (!file.exists(.blast_template_src)) {
    stop(sprintf("BLAST template not found: %s", .blast_template_src))
  }

  .files_to_archive <- c(
    .this_file,
    file.path(SCRIPTS_DIR, "LCA_function_5.0.R"),
    .blast_template_src,
    file.path(SCRIPTS_DIR, "primer.data.csv")
  )
  .files_to_archive <- .files_to_archive[file.exists(.files_to_archive)]
  file.copy(.files_to_archive, SCRIPT_ARCHIVE_DIR, overwrite = TRUE)

  # ---------------------------------------------------------------------------
  # Rewrite path lines in the archived BLAST template so it points at THIS run.
  # The template in SCRIPTS_DIR is untouched; only the archive copy is edited.
  # ---------------------------------------------------------------------------

  .blast_db <- BLAST_DB_PER_SCOPE[[BLASTSCOPE]]
  if (is.na(.blast_db) || !nzchar(.blast_db)) {
    stop(sprintf("BLAST_DB_PER_SCOPE$%s is not set; fill it in before running.",
                 BLASTSCOPE))
  }

  .blast_template_dst <- file.path(SCRIPT_ARCHIVE_DIR,
                                   basename(.blast_template_src))
  .seqs_to_blast <- file.path(PROJECT_ROOT, "output", "seqs_to_annotate.fasta")
  .blast_output  <- file.path(PROJECT_ROOT, "output", "new_annotations.txt")
  .conda_bin     <- dirname(TAXONKIT_PATH)

  # Replace the first uncommented line matching `pattern` with `replacement`.
  # Comments are preserved. If a line isn't found, we warn and continue.
  .rewrite_path_line <- function(lines, pattern, replacement, label) {
    is_comment <- grepl("^\\s*#", lines)
    hit <- which(grepl(pattern, lines) & !is_comment)
    if (length(hit) == 0) {
      warning(sprintf("BLAST template: %s line not found (pattern /%s/); leaving unchanged.",
                      label, pattern))
      return(lines)
    }
    lines[hit[1]] <- replacement
    lines
  }

  .tmpl <- readLines(.blast_template_dst)

  .tmpl <- .rewrite_path_line(.tmpl, "^\\s*cd\\s+\\S",
    sprintf("cd %s", shQuote(dirname(.blast_db))),
    "cd")
  .tmpl <- .rewrite_path_line(.tmpl, "^\\s*PATH=\\$PATH:",
    sprintf("PATH=$PATH:%s/", .conda_bin),
    "PATH")
  .tmpl <- .rewrite_path_line(.tmpl, "^\\s*BLAST_DB\\s*=",
    sprintf("BLAST_DB=%s", shQuote(.blast_db)),
    "BLAST_DB")
  .tmpl <- .rewrite_path_line(.tmpl, "^\\s*QUERY_FASTA\\s*=",
    sprintf("QUERY_FASTA=%s", shQuote(.seqs_to_blast)),
    "QUERY_FASTA")
  .tmpl <- .rewrite_path_line(.tmpl, "^\\s*BLAST_OUTPUT\\s*=",
    sprintf("BLAST_OUTPUT=%s", shQuote(.blast_output)),
    "BLAST_OUTPUT")
  if (!is.null(NEGATIVE_TAXIDS_FILE) && nzchar(NEGATIVE_TAXIDS_FILE)) {
    .tmpl <- .rewrite_path_line(.tmpl, "^\\s*NEGATIVE_TAXIDLIST\\s*=",
      sprintf("NEGATIVE_TAXIDLIST=%s", shQuote(NEGATIVE_TAXIDS_FILE)),
      "NEGATIVE_TAXIDLIST")
  }

  writeLines(.tmpl, .blast_template_dst)
  Sys.chmod(.blast_template_dst, mode = "0755")

  # Run metadata
  .pkgs <- c("tidyverse","dada2","digest","seqinr","ShortRead","reticulate","here","sys")
  .pkg_versions <- vapply(.pkgs, function(p) {
    tryCatch(as.character(packageVersion(p)),
             error = function(e) "not installed")
  }, character(1))
  .git_commit <- tryCatch(
    suppressWarnings(system2("git",
                             c("-C", shQuote(SCRIPTS_DIR), "rev-parse", "HEAD"),
                             stdout = TRUE, stderr = FALSE)),
    error = function(e) character(0)
  )
  .run_info <- c(
    sprintf("RUN_NAME:      %s", RUN_NAME),
    sprintf("PRIMERNAME:    %s", PRIMERNAME),
    sprintf("BLASTSCOPE:    %s", BLASTSCOPE),
    sprintf("Staged at:     %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
    sprintf("R version:     %s", R.version.string),
    sprintf("PIPELINE_ROOT: %s", PIPELINE_ROOT),
    sprintf("SCRIPTS_DIR:   %s", SCRIPTS_DIR),
    sprintf("PROJECT_ROOT:  %s", PROJECT_ROOT),
    sprintf("TRIMMED_DIR:   %s", TRIMMED_DIR),
    sprintf("HASH_DB_DIR:   %s", HASH_DB_DIR),
    sprintf("HASH_DB_NAME:  %s",
            if (is.null(HASH_DB_NAME) || !nzchar(HASH_DB_NAME))
              sprintf("(default: %s_database.csv)", PRIMERNAME)
            else HASH_DB_NAME),
    sprintf("USE_HASHDB:    %s", USE_HASHDB),
    sprintf("PROMOTE_DB:    %s", PROMOTE_DB_TO_CANONICAL),
    sprintf("Source file:   %s", .this_file),
    "",
    "Archived files:",
    paste0("  ", basename(.files_to_archive)),
    "",
    "Package versions:",
    paste0("  ", .pkgs, ": ", .pkg_versions),
    if (length(.git_commit) > 0) c("", sprintf("scripts/ git commit: %s", .git_commit))
  )
  writeLines(.run_info, file.path(SCRIPT_ARCHIVE_DIR, "run_info.txt"))

  message(sprintf("Staged %d files to:\n  %s",
                  length(.files_to_archive), SCRIPT_ARCHIVE_DIR))

  if (STAGE_ONLY) {
    message("STAGE_ONLY = TRUE; stopping here.")
    message("To run: source('", file.path(SCRIPT_ARCHIVE_DIR, basename(.this_file)), "')")
  } else {
    # Source the archived copy of THIS file. The archived run will see itself
    # in the archive dir (.IS_STAGED becomes TRUE) and proceed to run mode.
    .archived_self <- file.path(SCRIPT_ARCHIVE_DIR, basename(.this_file))
    message("Sourcing archived pipeline:\n  ", .archived_self)
    source(.archived_self, local = FALSE)
  }

} else {

# =============================================================================
# RUN MODE: we're sourced from inside the archive. Use local copies.
# =============================================================================

SCRIPT_ARCHIVE_DIR <- .this_dir
message("Run mode active. Sourcing local copies from:\n  ", SCRIPT_ARCHIVE_DIR)

# Output filename helper -- one source of truth for naming
out <- function(kind, ext = "csv") {
  file.path(OUTPUT_DIR, sprintf("%s_%s_%s.%s", RUN_NAME, PRIMERNAME, kind, ext))
}

HASH_KEY_CSV     <- out("hash_key",           "csv")
HASH_KEY_FASTA   <- out("hash_key",           "fasta")
ASV_TABLE_CSV    <- out("ASV_table",          "csv")
TRACKING_CSV     <- out("tracking_reads",     "csv")
FILTERED_OUT_CSV <- out("filtered_out_asv",   "csv")
TAXON_TABLE_CSV  <- out("taxon_table",        "csv")
TAXON_HASH_CSV   <- out("taxon_table_hashes", "csv")
TAXON_WIDE_CSV   <- out("taxon_table_wide",   "csv")
HAPLOTYPE_CSV    <- out("haplotype_table",    "csv")
HASH_WIDE_CSV    <- out("hash_table_wide",     "csv")

SEQS_TO_BLAST    <- file.path(OUTPUT_DIR, "seqs_to_annotate.fasta")
BLAST_OUTPUT     <- file.path(OUTPUT_DIR, "new_annotations.txt")

HASH_DB_CANONICAL <- file.path(
  HASH_DB_DIR,
  if (!is.null(HASH_DB_NAME) && nzchar(HASH_DB_NAME)) {
    HASH_DB_NAME
  } else {
    sprintf("%s_database.csv", PRIMERNAME)
  }
)
HASH_DB_OUT       <- file.path(HASH_DB_DIR, sprintf("%s_database_%s.csv",
                                                   PRIMERNAME, RUN_NAME))

# Effective hash DB state for this run. If USE_HASHDB = TRUE but the
# canonical isn't there, fall through to fresh BLAST (per-run hash DB is
# still written). Pre-flight already noted this; mirror the message here
# in case run mode was sourced directly without going through stage mode.
if (isTRUE(USE_HASHDB) && !file.exists(HASH_DB_CANONICAL)) {
  message(sprintf("Note: USE_HASHDB = TRUE but canonical not found at:\n  %s\n  Falling through to fresh BLAST.",
                  HASH_DB_CANONICAL))
}
.use_db <- isTRUE(USE_HASHDB) && file.exists(HASH_DB_CANONICAL)

# Local archived copies sourced from the archive itself
LCA_FUNCTION_FILE <- file.path(SCRIPT_ARCHIVE_DIR, "LCA_function_5.0.R")
BLAST_SCRIPT      <- file.path(SCRIPT_ARCHIVE_DIR, BLAST_TEMPLATES[[BLASTSCOPE]])

stopifnot("LCA function not found in archive"   = file.exists(LCA_FUNCTION_FILE))
stopifnot("BLAST template not found in archive" = file.exists(BLAST_SCRIPT))

# =============================================================================
# SETUP
# =============================================================================

# Use PROJECT_ROOT as the working directory so any relative paths in user
# code resolve to this run's results location (rather than the central
# pipeline root, which would mix runs together).
setwd(PROJECT_ROOT)
for (d in c(FILTERED_DIR, OUTPUT_DIR, TMP_DIR, HASH_DB_DIR)) {
  dir.create(d, showWarnings = FALSE, recursive = TRUE)
}

source(LCA_FUNCTION_FILE)

use_condaenv(CONDA_ENV)
# Verify taxonkit is reachable. We don't really need its output -- this is
# a sanity check that the binary exists and runs. shQuote on "version"
# would wrap it in quotes that taxonkit doesn't recognize.
system2(TAXONKIT_PATH, args = "version")

# Primer info -- read from the archive copy
primer.data <- read.csv(file.path(SCRIPT_ARCHIVE_DIR, "primer.data.csv"))
.p <- primer.data %>% filter(name == PRIMERNAME)
stopifnot("PRIMERNAME not found in primer.data.csv" = nrow(.p) == 1)
PRIMERSEQ_F         <- .p$seq_f
PRIMERSEQ_R         <- .p$seq_r
PRIMERLENGTH_F      <- .p$primer_length_f
PRIMERLENGTH_R      <- .p$primer_length_r
MAX_AMPLICON_LENGTH <- .p$max_amplicon_length
MIN_AMPLICON_LENGTH <- .p$min_amplicon_length
OVERLAP             <- .p$overlap

# =============================================================================
# DADA2
# =============================================================================
# Per-run processing: each sequencing run gets its own filtered fastqs, its
# own error model, and its own seqtab. Cross-run merging happens at the end
# via mergeSequenceTables(). Chimera removal is done AFTER merging so cross-
# run chimeras get caught.
#
# Auto-detection: if TRIMMED_DIR contains fastq files directly, treat as a
# single run. If it contains subdirectories (and no top-level fastqs), each
# subdirectory is a run.

# Resolve threading config
.threads <- if (isTRUE(MAX_THREADS)) TRUE else as.integer(MAX_THREADS)

# Discover runs
.top_fastqs <- list.files(TRIMMED_DIR, pattern = "\\.fastq(\\.gz)?$",
                          recursive = FALSE)
.top_subdirs <- list.dirs(TRIMMED_DIR, recursive = FALSE)

if (length(.top_fastqs) > 0 && length(.top_subdirs) > 0) {
  stop("TRIMMED_DIR contains both fastq files and subdirectories at the top ",
       "level. Pipeline can't tell if this is single-run or multi-run.\n",
       "  TRIMMED_DIR: ", TRIMMED_DIR, "\n",
       "Either move all fastqs into subdirectories (multi-run) or remove the ",
       "subdirectories (single-run).", call. = FALSE)
}

if (length(.top_fastqs) > 0) {
  RUN_DIRS <- setNames(list(TRIMMED_DIR), "run1")
  .multi_run <- FALSE
  message("Single-run mode: fastqs found directly in TRIMMED_DIR.")
} else {
  RUN_DIRS <- setNames(.top_subdirs, basename(.top_subdirs))
  .multi_run <- TRUE
  message(sprintf("Multi-run mode: found %d run subdirectories: %s",
                  length(RUN_DIRS), paste(names(RUN_DIRS), collapse = ", ")))
}

# Per-run loop
seqtabs_per_run <- list()
track_rows     <- list()
all_samples    <- character(0)

for (.run_idx in seq_along(RUN_DIRS)) {
  .run_name <- names(RUN_DIRS)[.run_idx]
  .run_dir  <- RUN_DIRS[[.run_idx]]
  message(sprintf("\n=== Processing run %d/%d: %s ===",
                  .run_idx, length(RUN_DIRS), .run_name))

  .filelist <- list.files(.run_dir)
  .fnFs <- file.path(.run_dir, .filelist[str_detect(.filelist, "_R1")])
  .fnRs <- file.path(.run_dir, .filelist[str_detect(.filelist, "_R2")])

  if (length(.fnFs) == 0) {
    warning(sprintf("Run '%s' has no _R1 files; skipping.", .run_name))
    next
  }
  if (length(.fnFs) != length(.fnRs)) {
    stop(sprintf("Run '%s': %d R1 files but %d R2 files. Mismatched pairs.",
                 .run_name, length(.fnFs), length(.fnRs)), call. = FALSE)
  }

  # Sample name: strip the _R[12]... suffix from the basename. The part
  # before the regex match is the sample name. Robust to variable-field
  # filenames (some samples have an extra replicate field, others don't).
  .sn <- sub(SAMPLE_NAME_PATTERN, "", basename(.fnFs))
  # Sanity: did the pattern actually match? If basename == result, it didn't.
  .didnt_match <- which(.sn == basename(.fnFs))
  if (length(.didnt_match) > 0) {
    stop(sprintf("Run '%s': SAMPLE_NAME_PATTERN didn't match %d filenames.\nFirst few unmatched:\n  %s",
                 .run_name, length(.didnt_match),
                 paste(head(basename(.fnFs)[.didnt_match], 5), collapse = "\n  ")),
         call. = FALSE)
  }
  if (anyDuplicated(.sn)) {
    dups <- unique(.sn[duplicated(.sn)])
    stop(sprintf("Run '%s': SAMPLE_NAME_PATTERN gives non-unique sample names. %d duplicates.\nFirst few:\n  %s",
                 .run_name, length(dups),
                 paste(head(dups, 10), collapse = "\n  ")),
         call. = FALSE)
  }

  # Cross-run name collision check (do this incrementally)
  .collisions <- intersect(.sn, all_samples)
  if (length(.collisions) > 0) {
    stop(sprintf("Run '%s' has sample names that already appeared in a previous run: %s\n",
                 .run_name, paste(head(.collisions, 5), collapse = ", ")),
         "If these are technical replicates of the same biological sample, ",
         "they need disambiguation in the sample naming.",
         call. = FALSE)
  }
  all_samples <- c(all_samples, .sn)

  # Per-run filtered output directory mirrors input structure
  .filtered_run_dir <- if (.multi_run) {
    file.path(FILTERED_DIR, .run_name)
  } else {
    FILTERED_DIR
  }
  dir.create(.filtered_run_dir, showWarnings = FALSE, recursive = TRUE)

  .filtFs <- file.path(.filtered_run_dir, paste0(.sn, "_F_filt.fastq.gz"))
  .filtRs <- file.path(.filtered_run_dir, paste0(.sn, "_R_filt.fastq.gz"))
  names(.filtFs) <- .sn
  names(.filtRs) <- .sn

  # filterAndTrim is single-threaded here even when MAX_THREADS > 1.
  # Reason: on macOS (and occasionally on HPC), parallel gzip reads via
  # mclapply produce spurious "error reading from the connection" failures
  # that don't reproduce single-threaded. The bottleneck for the rest of
  # dada2 is denoising, not filterAndTrim, so the wall-time cost is small
  # (a few minutes) while the reliability gain is large.
  # If you want to re-enable parallel filterAndTrim later, change to .threads.
  .ftout <- filterAndTrim(
    .fnFs, .filtFs, .fnRs, .filtRs,
    truncLen    = round(MAX_AMPLICON_LENGTH / 2) + OVERLAP,
    maxN        = 0,
    maxEE       = c(2, 2),
    truncQ      = 2,
    rm.phix     = TRUE,
    compress    = TRUE,
    multithread = FALSE,
    matchIDs    = TRUE
  )

  .exists_post <- file.exists(.filtFs) & file.exists(.filtRs)
  .filtFs <- .filtFs[.exists_post]
  .filtRs <- .filtRs[.exists_post]
  .sn_kept <- .sn[.exists_post]

  if (length(.filtFs) == 0) {
    warning(sprintf("Run '%s' had no samples survive filterAndTrim; skipping.",
                    .run_name))
    next
  }

  message(sprintf("  Run '%s': learning errors...", .run_name))
  .errF <- learnErrors(.filtFs, multithread = .threads)
  .errR <- learnErrors(.filtRs, multithread = .threads)

  message(sprintf("  Run '%s': denoising forward reads...", .run_name))
  .dadaFs <- dada(.filtFs, err = .errF, selfConsist = TRUE,
                  multithread = .threads, MAX_CONSIST = 20)
  message(sprintf("  Run '%s': denoising reverse reads...", .run_name))
  .dadaRs <- dada(.filtRs, err = .errR, selfConsist = TRUE,
                  multithread = .threads, MAX_CONSIST = 20)

  .mergers <- mergePairs(.dadaFs, .filtFs, .dadaRs, .filtRs,
                         minOverlap = OVERLAP, verbose = TRUE,
                         trimOverhang = TRUE)
  .seqtab_run <- makeSequenceTable(.mergers)
  seqtabs_per_run[[.run_name]] <- .seqtab_run

  # Per-run read tracking
  getN <- function(x) sum(getUniques(x))
  .denoisedF <- sapply(.sn_kept, function(s) if (s %in% names(.dadaFs))    getN(.dadaFs[[s]])    else 0)
  .denoisedR <- sapply(.sn_kept, function(s) if (s %in% names(.dadaRs))    getN(.dadaRs[[s]])    else 0)
  .merged_v  <- sapply(.sn_kept, function(s) if (s %in% names(.mergers))   getN(.mergers[[s]])   else 0)

  .ftout_kept <- .ftout[basename(.fnFs)[.exists_post], , drop = FALSE]
  .row <- cbind(.ftout_kept, .denoisedF, .denoisedR, .merged_v)
  colnames(.row) <- c("input", "filtered", "denoisedF", "denoisedR", "merged")
  rownames(.row) <- .sn_kept
  track_rows[[.run_name]] <- list(track = .row, samples = .sn)

  # Free memory before next run
  rm(.errF, .errR, .dadaFs, .dadaRs, .mergers, .ftout, .ftout_kept, .row)
  gc(verbose = FALSE)
}

# Merge across runs
if (length(seqtabs_per_run) == 0) {
  stop("No runs produced a sequence table. Check input fastqs.", call. = FALSE)
} else if (length(seqtabs_per_run) == 1) {
  seqtab <- seqtabs_per_run[[1]]
} else {
  message(sprintf("\nMerging %d per-run sequence tables...",
                  length(seqtabs_per_run)))
  # mergeSequenceTables expects either positional `table1`/`table2` or a list
  # via `tables=`. Passing seqtabs_per_run via do.call splatted the named list
  # entries (run1_RL2501, run2_SR2507, ...) as NAMED args, which dada2 doesn't
  # recognize. Use `tables=` explicitly with an unnamed list so dada2 gets it.
  seqtab <- mergeSequenceTables(tables = unname(seqtabs_per_run),
                                repeats = "error")
}

# --- Diagnostic: ASV length distribution (pre-chimera, pre-length-filter) ----
# Histogram of ASV sizes on the merged table, with the primer's in-range
# amplicon window shaded. Written BEFORE any length-based removal so the full
# size distribution -- including out-of-range primer dimers / off-target -- is
# visible for deciding/justifying the length window. Diagnostic only: a failure
# here must warn, not abort the run.
LENGTH_HIST_PDF <- out("length_histogram", "pdf")
tryCatch({
  .len_tbl <- tibble(
    Length = nchar(colnames(seqtab)),
    Reads  = as.numeric(colSums(seqtab))
  ) %>%
    mutate(Flag = if_else(Length >= MIN_AMPLICON_LENGTH &
                            Length <= MAX_AMPLICON_LENGTH,
                          "in range", "out of range")) %>%
    group_by(Length, Flag) %>%
    summarise(ASVs = dplyr::n(), Reads = sum(Reads), .groups = "drop") %>%
    pivot_longer(c(ASVs, Reads), names_to = "Metric", values_to = "Count")

  # Wong colorblind-safe palette (umbrella convention)
  .wong <- c("in range" = "#0072B2", "out of range" = "#D55E00")
  .p <- ggplot(.len_tbl, aes(Length, Count, fill = Flag)) +
    annotate("rect", xmin = MIN_AMPLICON_LENGTH, xmax = MAX_AMPLICON_LENGTH,
             ymin = 0, ymax = Inf, fill = "#0072B2", alpha = 0.08) +
    geom_col(width = 1) +
    geom_vline(xintercept = c(MIN_AMPLICON_LENGTH, MAX_AMPLICON_LENGTH),
               linetype = "dashed", colour = "grey40") +
    facet_wrap(~ Metric, ncol = 1, scales = "free_y") +
    scale_fill_manual(values = .wong, name = NULL) +
    labs(
      title = sprintf("%s %s -- ASV length distribution", RUN_NAME, PRIMERNAME),
      subtitle = sprintf("In-range window %d-%d bp (shaded); pre-chimera, pre-length-filter",
                         MIN_AMPLICON_LENGTH, MAX_AMPLICON_LENGTH),
      x = "ASV length (bp)", y = "Count"
    ) +
    theme_bw() +
    theme(legend.position = "top")

  ggsave(LENGTH_HIST_PDF, .p, device = cairo_pdf, width = 8, height = 6)
  message("Wrote ASV length histogram: ", LENGTH_HIST_PDF)
}, error = function(e) {
  warning(sprintf("Length-distribution histogram failed (non-fatal): %s",
                  conditionMessage(e)), call. = FALSE)
})

# Cross-run chimera removal on the combined table
message("Removing bimeras across the full merged table...")
seqtab.nochim <- removeBimeraDenovo(seqtab, method = "consensus",
                                    multithread = .threads, verbose = TRUE)
freq.nochim <- sum(seqtab.nochim) / sum(seqtab)

# --- Two-tier length filtering ---
# Instead of dropping out-of-range ASVs, flag them and let them through to BLAST.
# Out-of-range ASVs often turn out to be primer dimers, chimeras, or off-target
# hits; identifying *what* they are is more useful than throwing them away.
# A diagnostic CSV is still written so out-of-range stuff is easy to find.
asv_lengths <- nchar(colnames(seqtab.nochim))
length_flags <- case_when(
  asv_lengths < MIN_AMPLICON_LENGTH ~ "too_short",
  asv_lengths > MAX_AMPLICON_LENGTH ~ "too_long",
  TRUE                              ~ "in_range"
)
length_flag_table <- tibble(
  Sequence    = colnames(seqtab.nochim),
  Length      = asv_lengths,
  LengthFlag  = length_flags
)

# Diagnostic: out-of-range ASVs by sample (kept as CSV for backward compat /
# quick inspection). Counts only -- the actual sequences are in the main
# outputs below, with the LengthFlag column to identify them.
out_of_range_idx <- which(length_flags != "in_range")
if (length(out_of_range_idx) > 0) {
  filteredout.seqtab.nochim <- seqtab.nochim[, out_of_range_idx, drop = FALSE]
  write.csv(filteredout.seqtab.nochim, FILTERED_OUT_CSV)
} else {
  # write empty stub so downstream tooling that expects this file doesn't break
  write.csv(data.frame(), FILTERED_OUT_CSV)
}

# Everything goes forward, in_range and out_of_range alike
cleaned.seqtab.nochim <- seqtab.nochim

# =============================================================================
# Read tracking (combined across runs)
# =============================================================================

# Stack per-run tracking matrices, then add the cross-run nonchim column.
track <- do.call(rbind, lapply(track_rows, function(x) x$track))
nonchim <- sapply(rownames(track), function(s) {
  if (s %in% rownames(seqtab.nochim)) rowSums(seqtab.nochim)[s] else 0
})
track <- cbind(track, nonchim = nonchim)

# Zero-fill any samples that vanished entirely (filtered out before any seqtab)
.full_samples <- unlist(lapply(track_rows, function(x) x$samples))
.missing <- setdiff(.full_samples, rownames(track))
if (length(.missing) > 0) {
  .extra <- matrix(0, nrow = length(.missing), ncol = ncol(track),
                   dimnames = list(.missing, colnames(track)))
  track <- rbind(track, .extra)
}
track <- track[sort(rownames(track)), , drop = FALSE]

# Add a "run" column so you can see in the tracking CSV which run each sample came from
.run_of_sample <- unlist(
  lapply(names(track_rows), function(rn) {
    sn <- track_rows[[rn]]$samples
    setNames(rep(rn, length(sn)), sn)
  })
)
track <- cbind(track, run = .run_of_sample[rownames(track)])

write.csv(track, TRACKING_CSV)

# Restore sample.names for the rest of the pipeline (hashing block uses it)
sample.names <- rownames(seqtab.nochim)

# =============================================================================
# Hashing
# =============================================================================

seqtab.nochim.df <- as.data.frame(cleaned.seqtab.nochim)
Hashes <- map_chr(colnames(seqtab.nochim.df),
                  ~ digest(.x, algo = "sha1", serialize = FALSE, skip = "auto"))
conv_table <- tibble(Hash = Hashes, Sequence = colnames(seqtab.nochim.df))

write_csv(conv_table, HASH_KEY_CSV)
write.fasta(sequences = as.list(conv_table$Sequence),
            names     = as.list(conv_table$Hash),
            file.out  = HASH_KEY_FASTA)

sample.df <- tibble::rownames_to_column(seqtab.nochim.df, "Sample_name") %>%
  { data.frame(append(., c(Label = PRIMERNAME), after = 1)) }

current_asv <- bind_cols(sample.df %>% dplyr::select(Sample_name, Label),
                         seqtab.nochim.df) %>%
  pivot_longer(cols = c(-Sample_name, -Label),
               names_to = "Sequence", values_to = "nReads") %>%
  filter(nReads > 0) %>%
  left_join(length_flag_table, by = "Sequence") %>%
  merge(conv_table, by = "Sequence") %>%
  select(-Sequence) %>%
  relocate(Hash, .after = Label) %>%
  relocate(LengthFlag, Length, .after = Hash)

write_csv(current_asv, ASV_TABLE_CSV)

# =============================================================================
# Annotation: write seqs to BLAST (only new hashes if canonical DB exists)
# =============================================================================

if (.use_db) {
  db <- read.csv(HASH_DB_CANONICAL, row.names = 1)
  notseen <- which(!conv_table$Hash %in% db$Hash)
  message(sprintf("Hash DB found: %d/%d hashes already annotated; BLASTing %d new.",
                  length(conv_table$Hash) - length(notseen),
                  length(conv_table$Hash),
                  length(notseen)))
  write.fasta(sequences = as.list(conv_table$Sequence[notseen]),
              names     = as.list(conv_table$Hash[notseen]),
              file.out  = SEQS_TO_BLAST)
} else {
  message("USE_HASHDB = FALSE (or no canonical DB); BLASTing every ASV.")
  write.fasta(sequences = as.list(conv_table$Sequence),
              names     = as.list(conv_table$Hash),
              file.out  = SEQS_TO_BLAST)
}

# Remove any stale BLAST output before running. If a previous run failed
# partway and left an old new_annotations.txt, we don't want to silently
# read it as if it were the current run's output.
if (file.exists(BLAST_OUTPUT)) {
  file.remove(BLAST_OUTPUT)
}

# Run BLAST. Capture the exit status so a failure doesn't get masked.
.blast_status <- system2("sh", args = shQuote(BLAST_SCRIPT))
if (.blast_status != 0) {
  warning(sprintf("BLAST script exited with status %d. Check the BLAST template ",
                  "(%s) for errors. The pipeline will continue using whatever ",
                  "output exists, if any.", .blast_status, BLAST_SCRIPT),
          call. = FALSE)
}

# =============================================================================
# LCA + taxonomy tables
# =============================================================================

# Be defensive: file.size() returns NA when the file doesn't exist, and
# `NA == 0L` is NA, which `if` can't use. Check existence first.
.blast_empty <- !file.exists(BLAST_OUTPUT) || file.size(BLAST_OUTPUT) == 0L

if (.blast_empty) {
  if (.use_db) {
    message("BLAST output empty (no new hashes annotated). Using existing canonical DB.")
    db <- read.csv(HASH_DB_CANONICAL, row.names = 1)
  } else {
    stop("BLAST output is empty and USE_HASHDB = FALSE. ",
         "Without either, no taxonomy can be assigned. ",
         "Check the BLAST template/log for why BLAST didn't produce output.",
         call. = FALSE)
  }
} else if (.use_db) {
  LCA(BLASTOUTPUT = BLAST_OUTPUT,
      FASTA       = SEQS_TO_BLAST,
      DB_PATH_IN  = HASH_DB_CANONICAL,
      DB_PATH_OUT = HASH_DB_OUT,
      TAXONKIT    = TAXONKIT_PATH,
      TMP_DIR     = TMP_DIR,
      CONDA_ENV   = CONDA_ENV)
  db <- read.csv(HASH_DB_OUT, row.names = 1)
} else {
  LCA(BLASTOUTPUT = BLAST_OUTPUT,
      FASTA       = SEQS_TO_BLAST,
      DB_PATH_IN  = NULL,
      DB_PATH_OUT = HASH_DB_OUT,
      TAXONKIT    = TAXONKIT_PATH,
      TMP_DIR     = TMP_DIR,
      CONDA_ENV   = CONDA_ENV)
  db <- read.csv(HASH_DB_OUT, row.names = 1)
}

if (PROMOTE_DB_TO_CANONICAL && file.exists(HASH_DB_OUT)) {
  message(sprintf("Promoting %s -> %s",
                  basename(HASH_DB_OUT), basename(HASH_DB_CANONICAL)))
  file.copy(HASH_DB_OUT, HASH_DB_CANONICAL, overwrite = TRUE)
}

# =============================================================================
# Output taxonomy tables
# =============================================================================

tax_table <- current_asv %>%
  left_join(db %>% dplyr::select(Hash, BestTaxon, Class), by = "Hash") %>%
  group_by(Sample_name, BestTaxon, Class) %>%
  summarise(nReads = sum(nReads), .groups = "drop")

# Per-hash table now carries the length flag so out-of-range ASVs can be
# identified and either kept or filtered downstream.
tax_table_hash <- current_asv %>%
  left_join(db %>% dplyr::select(Hash, BestTaxon, Class), by = "Hash") %>%
  group_by(Sample_name, BestTaxon, Class, Hash, LengthFlag, Length) %>%
  summarise(nReads = sum(nReads), .groups = "drop")

write_csv(tax_table,      TAXON_TABLE_CSV)
write_csv(tax_table_hash, TAXON_HASH_CSV)

# Wide table: ALL reads (matches v6 / v7-pre-twotier behavior)
tax_table %>%
  pivot_wider(id_cols = c(BestTaxon, Class),
              names_from = Sample_name, values_from = nReads, values_fill = 0) %>%
  write_csv(TAXON_WIDE_CSV)

# Wide table: in_range ASVs only (the conservative analysis-ready version)
TAXON_WIDE_INRANGE_CSV <- out("taxon_table_wide_in_range", "csv")
current_asv %>%
  filter(LengthFlag == "in_range") %>%
  left_join(db %>% dplyr::select(Hash, BestTaxon, Class), by = "Hash") %>%
  group_by(Sample_name, BestTaxon, Class) %>%
  summarise(nReads = sum(nReads), .groups = "drop") %>%
  pivot_wider(id_cols = c(BestTaxon, Class),
              names_from = Sample_name, values_from = nReads, values_fill = 0) %>%
  write_csv(TAXON_WIDE_INRANGE_CSV)

# Diagnostic summary: what taxa are showing up in out-of-range ASVs?
# Useful for spotting primer dimers, off-target taxa, chimeric junk.
LENGTHFLAG_SUMMARY_CSV <- out("length_flag_summary", "csv")
current_asv %>%
  left_join(db %>% dplyr::select(Hash, BestTaxon, Class), by = "Hash") %>%
  group_by(LengthFlag, BestTaxon, Class) %>%
  summarise(n_hashes = n_distinct(Hash),
            n_reads  = sum(nReads),
            min_len  = min(Length, na.rm = TRUE),
            max_len  = max(Length, na.rm = TRUE),
            .groups = "drop") %>%
  arrange(LengthFlag, desc(n_reads)) %>%
  write_csv(LENGTHFLAG_SUMMARY_CSV)

# Haplotype table
merged_data <- current_asv %>%
  left_join(db, by = "Hash") %>%
  mutate(BestTaxon_Haplotype = paste(BestTaxon, HaplotypeNumber, sep = "_"))

merged_data %>%
  group_by(BestTaxon_Haplotype, Sample_name, Class) %>%
  summarise(nReads = sum(nReads, na.rm = TRUE), .groups = "drop") %>%
  pivot_wider(id_cols = c(BestTaxon_Haplotype, Class),
              names_from = Sample_name, values_from = nReads, values_fill = 0) %>%
  write_csv(HAPLOTYPE_CSV)

# Hash-level wide table: one row per Hash carrying its taxonomy/identity
# metadata, with one column per sample holding that hash's read count in that
# sample (0 if absent). BestTaxon_Haplotype, BestTaxon, Sequence and
# PercentIdentity (Max_pident from the hash DB) are hash-level attributes, so
# grouping by them alongside Hash is safe. Two versions are written: one with
# all ASVs (matches the all-reads TAXON_WIDE_CSV) and one restricted to
# in-range ASVs (matches TAXON_WIDE_INRANGE_CSV).
HASH_WIDE_INRANGE_CSV <- out("hash_table_wide_in_range", "csv")
.write_hash_wide <- function(data, path) {
  data %>%
    rename(PercentIdentity = Max_pident) %>%
    group_by(Hash, BestTaxon_Haplotype, PercentIdentity, Sequence, BestTaxon,
             Sample_name) %>%
    summarise(nReads = sum(nReads, na.rm = TRUE), .groups = "drop") %>%
    pivot_wider(id_cols = c(Hash, BestTaxon_Haplotype, PercentIdentity,
                            Sequence, BestTaxon),
                names_from = Sample_name, values_from = nReads, values_fill = 0) %>%
    write_csv(path)
}
.write_hash_wide(merged_data, HASH_WIDE_CSV)
.write_hash_wide(merged_data %>% filter(LengthFlag == "in_range"),
                 HASH_WIDE_INRANGE_CSV)

message("Pipeline complete. Outputs in: ", OUTPUT_DIR)
message("Run archive:                    ", SCRIPT_ARCHIVE_DIR)

}  # end of run-mode else block
