# MURI-pipeline_v.8 — development log

Chronological narrative of substantive sessions. Code specifics live in git;
this captures intent, decisions, and open threads. See `README.md` for usage
and `.claude/CLAUDE.md` for conventions.

## 2026-12-11 — Length-filter redesign (drop out-of-range before chimera), new outputs

- **Context:** A supervisor run errored at the BLAST step ("BLAST output is
  empty and USE_HASHDB = FALSE") and flagged a high bimera count
  (12,518 / 19,533 input sequences). Two separate issues.

- **Investigated the chimera step (did we change it?):** No. Compared v5.0,
  v6.0 (from `MMARINeDNA/Pipeline`), v7.0 (`7_0-EKW-MOSAIC-3`, this repo's
  history) and v8. `removeBimeraDenovo(seqtab, method = "consensus")` is
  unchanged across all of them and has always run *before* length filtering.
  The real cross-version changes were introduced at **v7**: per-run error
  models + `mergeSequenceTables()` (v5/v6 pooled into one error model/table),
  and two-tier "flag-but-keep" length filtering (v5/v6 dropped out-of-range).
  Neither the chimera algorithm nor the recent `hash_table_wide` additions
  touched chimera behavior.

- **Length histogram from real data:** Built `length_histogram.pdf` from
  `GGBC2604_RL2601_MV1_ASV_table.csv` (post-chimera). Out-of-range ASVs were
  **50.6% of unique ASVs but only 4.8% of reads** (in-range = 95.2% of reads,
  tight peak ~160–167 bp; in-range window 150–202 bp). Note: that ASV table
  has 27,301 ASVs, so it is from a different/larger run than the pasted log
  (19,533 pre-chimera) — the proportions are representative, not that exact run.

- **Decided (methods change):** Drop out-of-range ASVs by length **before**
  chimera removal and BLAST (fits the "prevention over post-hoc correction"
  preference — chimera detection and BLAST now see only real in-range
  amplicons). Prune the now-redundant outputs. Keep the histogram.

- **Did:**
  - New order: per-run denoise → `mergeSequenceTables()` → length histogram →
    drop out-of-range (merged table) → `removeBimeraDenovo` on in-range table →
    hashing → BLAST.
  - Added `length_histogram.pdf` (faceted ASV-count + read-count, in-range
    shaded, Wong palette, `cairo_pdf`, non-fatal).
  - Removed two-tier machinery: `LengthFlag`/`Length` columns,
    `taxon_table_wide_in_range.csv`, `hash_table_wide_in_range.csv`,
    `length_flag_summary.csv`. `filtered_out_asv.csv` retained (now the
    dropped-by-length set). Updated README.
  - PR #4 on branch `claude/length-histogram`.

- **Open / next:**
  - **BLAST empty-output failure is still undiagnosed** — needs the run's
    archived BLAST template (`script_archive/<run>/`) and BLAST stderr. Likely
    a path/env issue (blastn on PATH, DB prefix, conda env in the `sh`
    subshell), not confirmed.
  - Pipeline not yet run end-to-end with the new order (parse + wrangling
    smoke-tested only).
