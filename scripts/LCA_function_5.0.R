# LCA function v5.1
# Changes from v5.0:
#   - No hardcoded default paths to old runs
#   - TAXONKIT path passed in (was relying on a global)
#   - TMP_DIR passed in (was using here("tmp") regardless of project)
#   - Required args have no defaults; optional args default to NULL

LCA <- function(
    BLASTOUTPUT,                     # tabular blast output (fmt 6, see pipeline)
    FASTA,                           # fasta of sequences to annotate
    DB_PATH_IN  = NULL,              # existing DB to extend (NULL = first run)
    DB_PATH_OUT = NULL,              # where to write merged DB (NULL = return df)
    TAXONKIT    = NULL,              # full path to taxonkit binary
    TMP_DIR     = tempdir(),         # for taxonkit intermediate files
    CONDA_ENV   = NULL,              # optional conda env to activate
    SP_MAX_THOLD = 96,               # below this pident: drop species call
    SP_MIN_THOLD = 98.7              # below this: relax pident filter
) {

  suppressMessages({
    require(tidyverse)
    require(sys)
    require(ShortRead)
    require(reticulate)
  })

  if (!is.null(CONDA_ENV)) use_condaenv(CONDA_ENV)
  if (is.null(TAXONKIT))   stop("TAXONKIT path is required.")

  if (!dir.exists(TMP_DIR)) dir.create(TMP_DIR, recursive = TRUE)

  blastoutput <- read_delim(BLASTOUTPUT, delim = "\t", col_names = FALSE,
                            show_col_types = FALSE)
  fasta <- readFasta(FASTA)

  # Existing DB or empty skeleton
  if (!is.null(DB_PATH_IN) && file.exists(DB_PATH_IN)) {
    db <- read.csv(DB_PATH_IN, row.names = 1) %>%
      mutate(
        BlastTaxIDs     = as.character(BlastTaxIDs),
        HaplotypeNumber = as.numeric(HaplotypeNumber)
      )
  } else {
    db <- data.frame(
      Hash = character(), BestTaxon = character(),
      HaplotypeNumber = numeric(), Tax_list = character(),
      Max_pident = character(), Mismatches = character(),
      BlastTaxIDs = character(), AccessionNumbers = character(),
      LCA_taxid = character(),
      Kingdom = character(), Phylum = character(), Class = character(),
      Order = character(), Family = character(), Genus = character(),
      Species = character(), Sequence = character(), DateAdded = character(),
      stringsAsFactors = FALSE
    )
  }

  names(blastoutput) <- c("Taxon", "CommonName", "Hash", "Accession",
                          "pident", "length", "mismatch", "gapopen",
                          "qcovus", "qstart", "qend", "sstart", "send",
                          "evalue", "bitscore", "staxids", "qlen", "qcovs")

  # Drop predicted/unconfirmed accessions
  blastoutput <- blastoutput %>%
    filter(
      !str_detect(Accession, "XM_") &
      !str_detect(Accession, "XP_") &
      !str_detect(Accession, "XR_")
    )

  # pident decision tree per hash
  result_list <- list()
  for (hash_id in unique(blastoutput$Hash)) {
    hash_hits <- blastoutput %>% filter(Hash == hash_id)
    selected_hits <- hash_hits %>% filter(pident == 100)
    if (nrow(selected_hits) == 0) selected_hits <- hash_hits %>% filter(pident > SP_MIN_THOLD)
    if (nrow(selected_hits) == 0) selected_hits <- hash_hits %>% filter(pident > 96)
    if (nrow(selected_hits) == 0) selected_hits <- hash_hits %>% filter(pident > 94)
    if (nrow(selected_hits) == 0) selected_hits <- hash_hits
    result_list[[hash_id]] <- selected_hits
  }
  selected_data <- do.call(rbind, result_list)

  Max_pident_df <- selected_data %>%
    group_by(Hash) %>%
    summarise(Max_pident = max(pident, na.rm = TRUE), .groups = "drop")

  # Build taxid list per hash, run taxonkit LCA
  a <- selected_data %>%
    select(Hash, staxids) %>%
    drop_na() %>%
    unique() %>%
    group_by(Hash) %>%
    summarise(tax_list = paste(staxids, collapse = " "), .groups = "drop") %>%
    mutate(tax_list = gsub(";", " ", tax_list))

  acc_df <- selected_data %>%
    select(Hash, Accession) %>%
    group_by(Hash) %>%
    summarise(AccessionNumbers = paste(Accession, collapse = ", "), .groups = "drop")

  if (!is.null(DB_PATH_IN) && nrow(db) > 0) {
    a <- a %>% filter(!Hash %in% db$Hash)
  }

  filepath     <- file.path(TMP_DIR, "taxids.txt")
  fileout      <- file.path(TMP_DIR, "taxids_lca.txt")
  lineagesout  <- file.path(TMP_DIR, "taxids_lineages.txt")

  write.table(a, file = filepath, row.names = FALSE, col.names = FALSE,
              quote = FALSE, sep = "\t")
  exec_internal(TAXONKIT, args = c("lca", filepath, "-i", "2", "-o", fileout))
  exec_internal(
    TAXONKIT,
    args = c("reformat", fileout, "-I", "3",
             "-f", "{k}\t{p}\t{c}\t{o}\t{f}\t{g}\t{s}",
             "-o", lineagesout)
  )

  b <- read.table(lineagesout, sep = "\t", quote = "", comment.char = "",
                  stringsAsFactors = FALSE, header = FALSE)
  names(b)[1:10] <- c("Hash", "BlastTaxIDs", "LCA_taxid",
                      "Kingdom", "Phylum", "Class", "Order", "Family",
                      "Genus", "Species")

  d <- blastoutput %>%
    select(Hash, Taxon) %>% drop_na() %>% unique() %>%
    group_by(Hash) %>%
    summarise(Tax_list = paste(Taxon, collapse = ", "), .groups = "drop")

  e <- blastoutput %>%
    select(Hash, mismatch) %>% drop_na() %>% unique() %>%
    group_by(Hash) %>%
    summarise(Mismatches = paste(mismatch, collapse = ", "), .groups = "drop")

  f <- d %>%
    left_join(e,             by = "Hash") %>%
    left_join(b,             by = "Hash") %>%
    left_join(acc_df,        by = "Hash") %>%
    left_join(Max_pident_df, by = "Hash") %>%
    filter(Order != "") %>%
    mutate(Max_pident = suppressWarnings(as.numeric(Max_pident))) %>%
    mutate(Species = if_else(!is.na(Max_pident) & Max_pident < SP_MAX_THOLD, "", Species)) %>%
    mutate(BestTaxon = case_when(
      Species != ""                                            ~ Species,
      Genus   != "" & Species == ""                            ~ Genus,
      Family  != "" & Genus   == "" & Species == ""            ~ Family,
      Order   != "" & Family  == "" & Genus   == ""            ~ Order,
      TRUE                                                     ~ NA_character_
    ))

  # Haplotype assignment
  # Pre-compute max existing haplotype per taxon from the existing DB so that
  # if_else doesn't evaluate max() on empty subsets (which produces -Inf and
  # warnings for brand-new taxa).
  db_max_hap <- if (nrow(db) > 0) {
    db %>%
      filter(!is.na(HaplotypeNumber)) %>%
      group_by(BestTaxon) %>%
      summarise(MaxHaplotypeNumber = max(HaplotypeNumber, na.rm = TRUE),
                .groups = "drop")
  } else {
    tibble(BestTaxon = character(), MaxHaplotypeNumber = numeric())
  }

  f <- f %>%
    left_join(db_max_hap, by = "BestTaxon") %>%
    mutate(MaxHaplotypeNumber = replace_na(MaxHaplotypeNumber, 0)) %>%
    group_by(BestTaxon) %>%
    mutate(HaplotypeNumber = row_number() + MaxHaplotypeNumber) %>%
    ungroup() %>%
    select(-MaxHaplotypeNumber) %>%
    relocate(Hash, BestTaxon, HaplotypeNumber, Tax_list, Mismatches)

  f <- f %>%
    mutate(
      HaplotypeNumber  = as.numeric(HaplotypeNumber),
      AccessionNumbers = as.character(AccessionNumbers),
      BlastTaxIDs      = as.character(BlastTaxIDs)
    ) %>%
    filter(!is.na(HaplotypeNumber) & !is.na(BestTaxon) &
           !is.na(Hash)            & !is.na(BlastTaxIDs) &
           is.finite(HaplotypeNumber))

  # Attach sequences from FASTA
  ids_in_fasta <- as.character(ShortRead::id(fasta))
  f <- f %>% filter(Hash %in% ids_in_fasta)
  f$Sequence  <- sread(fasta[match(f$Hash, ids_in_fasta)]) %>% as.character()
  f$DateAdded <- format(Sys.Date(), "%Y-%m-%d")

  # Merge with existing DB (if any) and write
  if (!is.null(DB_PATH_IN) && nrow(db) > 0) {
    g <- db %>%
      mutate(Mismatches = as.character(Mismatches)) %>%
      bind_rows(f %>% mutate(Mismatches = as.character(Mismatches)))
  } else {
    g <- f
  }

  if (!is.null(DB_PATH_OUT)) {
    write.csv(g, file = DB_PATH_OUT)
    invisible(g)
  } else {
    return(f)
  }
}
