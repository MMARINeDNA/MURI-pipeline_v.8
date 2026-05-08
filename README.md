# MURI metabarcoding pipeline

R-based eDNA metabarcoding pipeline for vertebrate (and eventually eukaryote) datasets.
Combines `dada2` ASV calling with `blastn` + `taxonkit` LCA taxonomy assignment.

Originally developed in the Kelly Lab; this version (v8) is the local-Mac line of
development used for MURI eDNA work at SIO.

## What it does

For each sequencing run under `TRIMMED_DIR`:

1. `dada2` filter → learn errors → infer ASVs → merge pairs → per-run seqtab.
2. Cross-run merge, then chimera removal.
3. Length filter against the primer's expected amplicon range.
4. (Optional) skip BLAST for any ASV hash already in a curated hash DB.
5. `blastn` against a local mito DB, with a taxid-exclusion list.
6. `taxonkit lca` → kingdom..species lineage per ASV.
7. Haplotype numbering per `BestTaxon`, merged into the hash DB.
8. Write ASV / taxon / haplotype / tracking tables.

## Repository layout

```
MURI-pipeline/                     # = PIPELINE_ROOT
├── README.md
├── MURI_taxids_to_exclude.txt     # taxid exclusion list for BLAST (cetaceans, etc.)
├── hash_db/                       # accumulated ASV-taxonomy reference DB(s)
│   └── MV1_database_WA_and_CA.csv
└── scripts/                       # = SCRIPTS_DIR -- code snapshotted per run
    ├── MURI_metabarcoding_pipeline_v.8.R   # main pipeline (edit only the CONFIG block)
    ├── LCA_function_5.0.R                  # LCA + haplotype-assignment function
    ├── primer.data.csv                     # primer metadata (sequences, lengths, amplicon size)
    ├── MURIblast_vertebrate_template_2-localnteuk_EKW.sh   # BLAST shell template
    └── make_primer_shell_script.R          # standalone helper (emits a cutadapt trim script)
```

Per-project working directories live **outside** this repo, under `PROJECT_ROOT`:

```
<PROJECT_ROOT>/
├── dada2-filtered/      # filtered fastqs, per-run
├── output/              # ASV / taxon / haplotype CSVs (final results)
├── script_archive/      # timestamped snapshots of the code that ran
│   └── <RUN_NAME>_<YYYYMMDD>/
│       ├── MURI_metabarcoding_pipeline_v.8.R
│       ├── LCA_function_5.0.R
│       ├── primer.data.csv
│       ├── MURIblast_vertebrate_template_2-localnteuk_EKW.sh   # paths rewritten for this run
│       └── run_info.txt          # config snapshot, package versions, git commit
└── tmp/                 # taxonkit intermediates
```

External resources NOT in this repo (you supply these):

- **BLAST DB** at `PIPELINE_ROOT/vert_mito_blastdb/vertebrate_mito_blast.{nhr,nin,nsq,...}`
- **NCBI taxonomy** at `~/.taxonkit/{names,nodes,delnodes,merged}.dmp` (from the NCBI FTP taxdump)
- **Conda env `MURI`** with: `r-base=4.4 r-tidyverse r-digest r-seqinr r-here r-reticulate r-sys bioconductor-dada2 bioconductor-shortread blast taxonkit csvtk`

## Setup

One-time, per machine.

### 1. Create the `MURI` conda environment

```bash
conda create -n MURI -c conda-forge -c bioconda \
  r-base=4.4 r-tidyverse r-digest r-seqinr r-here r-reticulate r-sys \
  bioconductor-dada2 bioconductor-shortread \
  blast taxonkit csvtk

conda activate MURI
```

Swap `conda` for `mamba` if you have it — the solver is much faster.

### 2. NCBI taxonomy data for `taxonkit`

```bash
mkdir -p ~/.taxonkit
cd ~/.taxonkit
curl -O https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump.tar.gz
tar -xzf taxdump.tar.gz
rm taxdump.tar.gz
```

You should now have `names.dmp`, `nodes.dmp`, `delnodes.dmp`, and `merged.dmp` in `~/.taxonkit/`.

### 3. Build the BLAST DB

The pipeline expects a custom DB at `PIPELINE_ROOT/vert_mito_blastdb/vertebrate_mito_blast.{nhr,nin,nsq,...}`. Activate the env first so `makeblastdb` is on `$PATH`.

```bash
conda activate MURI
mkdir -p "$PIPELINE_ROOT/vert_mito_blastdb"
cd "$PIPELINE_ROOT/vert_mito_blastdb"

# Build from a vertebrate-mito FASTA you've already curated.
# -parse_seqids is required for the BLAST template to extract
# staxids / sscinames / scomnames during searches.
makeblastdb \
  -in /path/to/your/vertebrate_mito_seqs.fasta \
  -dbtype nucl \
  -parse_seqids \
  -out vertebrate_mito_blast \
  -title "Vertebrate mitochondrial reference"

# So that sscinames / scomnames populate, fetch NCBI's BLAST taxdb
# files into the same directory:
curl -O https://ftp.ncbi.nlm.nih.gov/blast/db/taxdb.tar.gz
tar -xzf taxdb.tar.gz
rm taxdb.tar.gz
```

If your FASTA doesn't have NCBI accessions, you'll also need a `taxid_map.txt` (two columns: `accession<TAB>taxid`) and pass it via `-taxid_map taxid_map.txt` so each sequence is associated with the right NCBI taxon.

## Quick start

After setup is done:

1. Edit the **CONFIG** block at the top of `scripts/MURI_metabarcoding_pipeline_v.8.R`. The variables you'll touch per project are clearly grouped (CENTRAL paths, PER-PROJECT paths, hash DB knobs, etc.).
2. From R:
   ```r
   source("scripts/MURI_metabarcoding_pipeline_v.8.R")
   ```

## Stage-and-run model

When sourced from `SCRIPTS_DIR`, the pipeline copies itself + the LCA function + `primer.data.csv` + the BLAST template into `<PROJECT_ROOT>/script_archive/<RUN_NAME>_<timestamp>/`, rewrites I/O path lines in the archived BLAST template, and then sources the archived copy of itself to do the work. **You only ever edit the live file in `scripts/`.** The archive is a frozen record of what code ran for each project.

Set `STAGE_ONLY <- TRUE` to stop after staging if you want to inspect or tweak the archive before running.

## CONFIG block reference

| Variable | Purpose |
|---|---|
| `PIPELINE_ROOT`, `SCRIPTS_DIR`, `HASH_DB_DIR` | Central paths. Set once per machine. |
| `BLAST_DB_VERTEBRATE`, `BLAST_DB_EUKARYOTE` | BLAST DB prefix per scope. |
| `NEGATIVE_TAXIDS_FILE` | Path to the taxid exclusion list. |
| `PROJECT_ROOT` | Per-project home. Outputs land here. |
| `TRIMMED_DIR` | Input fastqs. Single-run = files at top level; multi-run = one subdir per run. |
| `RUN_NAME` | Short label used in output filenames. |
| `PRIMERNAME` | Must match a `name` row in `primer.data.csv`. |
| `BLASTSCOPE` | `"vertebrate"` or `"eukaryote"`. |
| `STAGE_ONLY` | `TRUE` = stage and stop; `FALSE` = stage and run. |
| `HASH_DB_NAME` | Override the canonical hash DB filename. `NULL` → `<PRIMER>_database.csv`. |
| `USE_HASHDB` | Load the canonical and skip BLAST for known hashes. Default `FALSE`. |
| `PROMOTE_DB_TO_CANONICAL` | After this run, copy the merged DB back to the canonical name. Default `FALSE`. |
| `CONDA_ENV`, `TAXONKIT_PATH` | Local conda env + absolute taxonkit binary path. |
| `MAX_THREADS` | Thread cap for dada2. Override with `MAX_THREADS_ENV` env var (HPC-friendly). |
| `SAMPLE_NAME_PATTERN` | Regex matched on filenames to extract sample names. Default handles the `_R[12]` layout. |

## Hash DB workflow

The hash DB grows organically across runs. Each ASV is keyed by an MD5 hash of its sequence; once an ASV has been BLAST'd and LCA'd, future runs can re-use that annotation rather than re-BLAST.

| Scenario | `USE_HASHDB` | `PROMOTE_DB_TO_CANONICAL` |
|---|---|---|
| Fresh start, no canonical yet | `FALSE` | `TRUE` (seeds the canonical from this run) |
| Routine run that should learn from prior runs | `TRUE` | `FALSE` |
| Promote a known-clean run to canonical | either | `TRUE` |

If `USE_HASHDB <- TRUE` but the canonical file is missing, the pipeline prints a note and falls through to fresh BLAST — the per-run snapshot still gets written. (Not a hard failure.)

`HASH_DB_NAME` lets you swap in alternate canonicals — e.g. a region-specific `MV1_database_WA_and_CA.csv` vs. a global one — without renaming files. `NULL` falls back to the standard `<PRIMER>_database.csv`.

The hash DB is tracked in git for reproducibility. If it ever grows unwieldy, switch to Git LFS rather than gitignoring it — the haplotype numbering depends on continuity across runs.

## Outputs

In `<PROJECT_ROOT>/output/`, named `<RUN_NAME>_<PRIMER>_<kind>.csv`:

| File | Contents |
|---|---|
| `ASV_table.csv` | ASV × sample read counts (with hash, sequence, length flag) |
| `taxon_table.csv` | Collapsed to `BestTaxon` per sample |
| `taxon_table_hashes.csv` | Same, rows keyed by hash (haplotype-resolved) |
| `taxon_table_wide.csv` | Wide-format taxa × samples |
| `haplotype_table.csv` | Haplotype-numbered counts |
| `tracking_reads.csv` | Per-sample read counts at each pipeline step |
| `filtered_out_asv.csv` | ASVs dropped by length filter (primer dimers, off-target, etc.) |
| `hash_key.csv` / `.fasta` | Hash ↔ sequence mapping |
| `seqs_to_annotate.fasta` / `new_annotations.txt` | BLAST input/output for this run |

Per-run hash DB snapshot lands at `hash_db/<PRIMER>_database_<RUN_NAME>.csv`.

## Pre-flight checks

The pipeline validates everything before staging and lists ALL problems together rather than failing on the first one. Common items:

- Required directories: `PIPELINE_ROOT`, `PROJECT_ROOT`, `TRIMMED_DIR`, `SCRIPTS_DIR`.
- Required files: LCA function, primer CSV, BLAST template.
- BLAST DB exists at the configured prefix.
- `TRIMMED_DIR` contains `_R1` files (top-level or in subdirs).
- (Soft note, not a failure) When `USE_HASHDB <- TRUE`, whether the canonical hash DB is present.

## Notes and gotchas

- The `reticulate::use_condaenv("MURI")` line is largely cosmetic — `taxonkit` is invoked via absolute path. A "no env activation" warning is harmless.
- Filename parsing: the default `SAMPLE_NAME_PATTERN` handles variable-field naming so you don't need to count fields per dataset. Sample IDs starting before `_R1`/`_R2` are extracted; a bare `R10000` in a sample name won't false-match because the regex requires `_R[12]` followed by `.` or `_`.
- Don't put `set -euo pipefail` in any SLURM wrapper for this pipeline. The `module()` function and conda activation hooks reference unset variables and the script will silently exit before producing output.

## Related

- Inherits research-wide conventions from `~/.claude/CLAUDE.md` and `../CLAUDE.md` (umbrella).
- Outputs feed downstream into phyloseq-format CSVs (see umbrella's "Phyloseq data interchange" section).
- Shares input format conventions with the MOSAIC manuscript work (FilterID + PCR replicate structure).
