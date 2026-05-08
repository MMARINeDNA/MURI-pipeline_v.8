# MURI metabarcoding pipeline

Inherits from `~/.claude/CLAUDE.md` and `../CLAUDE.md` (umbrella).

## Status

**Top priority. Active development on laptop.** Currently working well
on my local Mac; that's where I want to keep iterating. Per the
umbrella's compute-environment rules, default to local for this project.

The Puma port is **deferred** — context for it is below for when I get
back to it, but don't suggest Puma migration work as a current task.

## What this is

R-based metabarcoding pipeline. Combines dada2 ASV calling with BLAST +
taxonkit-based LCA taxonomy assignment. Designed for vertebrate eDNA
datasets. Currently runs on laptop; Puma version exists but has issues.

## Compute setup (deferred — Puma port)

The eventual goal is for this pipeline to run on Puma. That work is
**deferred**. The notes below capture what was set up before so we don't
have to rediscover it; do not propose Puma changes unless I bring it up.

General Puma rules (account, partition, 5 GB/CPU, scratch behavior, no
`set -euo pipefail` in SLURM scripts) are in the umbrella.

MURI-specific paths used in past Puma sessions (verify before reuse —
they were the convention as of April 2026 but may have changed):

- Code: `/xdisk/mculver/eldridgewisely/MURI_pipeline_scripts/`
- Working data: `/scratch/eldridgewisely/MURI/`
- Archive of results: `/xdisk/mculver/eldridgewisely/MURI_results/`

## Environment

Local conda/mamba env name: `MURI` (or whatever the pipeline expects —
ask if unclear). Includes the same packages as the Puma version:

```
r-base=4.4 r-tidyverse r-digest r-seqinr r-here r-reticulate r-sys
bioconductor-dada2 bioconductor-shortread
blast taxonkit csvtk
```

Taxonkit reference data (`names.dmp`, `nodes.dmp`, `delnodes.dmp`,
`merged.dmp`) lives at `~/.taxonkit/` from the NCBI FTP taxdump. The
pipeline calls taxonkit via absolute path, so the
`reticulate::use_condaenv("MURI")` warning is cosmetic.

## Pipeline structure

Single self-contained R script (the canonical version was named like
`pipeline_code_7_0-EKW-MOSAIC.R` — confirm current version before
editing). Reads input from a directory structure with `run1/`, `run2/`
subdirectories of trimmed FASTQs, processes through dada2, then BLAST
+ taxonkit LCA for taxonomy assignment.

The pipeline includes a staging step that snapshots each run into its
own directory before processing — this is intentional, makes individual
runs reproducible, and shouldn't be optimized away.

## Common failure modes

- **`/scratch` got purged between submission and the job starting.**
  The pipeline detects this with an empty-directory check. Re-transfer
  the data and re-submit.
- **Pipeline complains about `use_condaenv("MURI")`.** Cosmetic on Puma
  — taxonkit is called via absolute path. Comment out the line if the
  warning is noisy.
- **OOM-killed in dada2.** Run `seff <jobid>`. If memory efficiency near
  100%, bump the `--mem` request following the 5 GB/CPU rule (see
  umbrella).

## Related

This pipeline shares input format conventions with the MOSAIC
manuscript work (FilterID + PCR replicate structure — see umbrella).
Outputs feed downstream into phyloseq-format CSVs (see umbrella's
"Phyloseq data interchange" section).
