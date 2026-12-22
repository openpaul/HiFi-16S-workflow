# Rank layout helpers for the SILVA DADA2 reference databases.
#
# SILVA 144 introduced a kingdom rank below the domain (LPSN names: Bacillati,
# Pseudomonadati, Thermoproteati, ...), so its DADA2 trainsets carry one rank
# more than the 138.x trainsets do. dada2::assignTaxonomy() cannot know this: it
# names the output columns after the first length(taxLevels) entries of a fixed
# 7-name default (Kingdom ... Species), so an 8-level reference shifts every
# rank by one and leaves the last column unnamed. SILVA documents the fix in the
# README shipped with the DADA2 reference files: pass the taxLevels that match
# the release.
#
# silva_tax_levels()          taxLevels to hand to assignTaxonomy() for a
#                             reference, detected from its FASTA headers
# silva_label()               version label for the "Assignment" column
# silva_pipeline_table()      fold a SILVA classification back onto the 7 ranks
#                             the rest of the pipeline merges on
#
# Sourced by dada2_assign_tax.R and flag_organelles.R.

PIPELINE_RANKS <- c(
  "Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species"
)

# Number of ranks in the reference and the names to pass to assignTaxonomy()
silva_rank_layout <- function(ref, n_headers = 5000) {
  con <- if (grepl("\\.gz$", ref)) gzfile(ref, "rt") else file(ref, "rt")
  on.exit(close(con), add = TRUE)
  headers <- character(0)
  while (length(headers) < n_headers) {
    chunk <- readLines(con, n = 2000, warn = FALSE)
    if (length(chunk) == 0) break
    headers <- c(headers, grep("^>", chunk, value = TRUE))
  }
  if (length(headers) == 0) {
    stop("No FASTA headers in SILVA reference: ", ref, call. = FALSE)
  }
  fields <- strsplit(sub("^>", "", headers), ";", fixed = TRUE)
  depth <- max(lengths(fields))
  # SILVA >= 144 puts a kingdom below the domain. LPSN kingdom names end in
  # "ati" (Bacillati, Pseudomonadati, ...) and phylum names in "ota", so the
  # rank below the domain tells the layouts apart without hard-coding names.
  second <- vapply(fields[lengths(fields) >= 2], `[`, character(1), 2)
  kingdoms <- length(second) > 0 && mean(grepl("ati(--other)?$", second)) > 0.5
  levels <- if (kingdoms) {
    c("Domain", "Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species")
  } else {
    c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species")
  }
  if (depth > length(levels)) {
    stop(
      "SILVA reference ", ref, " has ", depth, " ranks, but only ",
      length(levels), " rank names are known; update silva_ranks.R",
      call. = FALSE
    )
  }
  list(depth = depth, levels = levels[seq_len(depth)], kingdoms = kingdoms)
}

# taxLevels for assignTaxonomy(), detected from the reference itself
silva_tax_levels <- function(ref, n_headers = 5000) {
  silva_rank_layout(ref, n_headers)$levels
}

# Version label for the "Assignment" column, e.g. "Silva 144"
silva_label <- function(ref) {
  base <- basename(ref)
  at <- regexpr("v[0-9]+(\\.[0-9]+)?", base)
  if (at < 0) {
    return("Silva")
  }
  paste("Silva", sub("^v", "", regmatches(base, at)))
}

# Fold a SILVA classification table onto the pipeline's 7 ranks.
#
# `spec` holds the taxonomy columns followed by the bootstrap columns of
# assignTaxonomy(outputBootstraps = TRUE), as named by fix_rank_colnames().
# For SILVA >= 144 the kingdom rank is dropped, because the shared table the
# three databases are merged in has no kingdom rank; the domain keeps the
# "Kingdom" slot, exactly as it already does for GTDB and GreenGenes2. Ranks the
# reference does not provide (e.g. Species for a toGenus trainset) become NA.
silva_pipeline_table <- function(spec, levels) {
  n <- length(levels)
  if (ncol(spec) < 2 * n) {
    stop(
      "Expected ", 2 * n, " taxonomy and bootstrap columns for ", n,
      " SILVA ranks, found ", ncol(spec), call. = FALSE
    )
  }
  keep <- seq_len(n)
  ranks <- levels
  if (n > 1 && levels[1] == "Domain") {
    keep <- keep[-2] # drop the kingdom rank of SILVA >= 144
    ranks <- c("Kingdom", levels[-c(1, 2)])
  }
  tax <- as.data.frame(spec[, keep, drop = FALSE], stringsAsFactors = FALSE)
  boot <- as.data.frame(spec[, keep + n, drop = FALSE], stringsAsFactors = FALSE)
  missing <- length(PIPELINE_RANKS) - length(ranks)
  if (missing > 0) {
    for (i in seq_len(missing)) {
      tax[[length(tax) + 1L]] <- NA_character_
      boot[[length(boot) + 1L]] <- NA_real_
    }
    ranks <- c(ranks, PIPELINE_RANKS[length(ranks) + seq_len(missing)])
  }
  out <- cbind(tax, boot)
  colnames(out) <- c(ranks, paste0("boot.", ranks))
  out
}
