library(dada2)

# Flag ASVs that SILVA classifies as chloroplast, mitochondria or eukaryote.
#
# Usage:
#   Rscript flag_organelles.R <asv.fasta> <threads> <silva_trainset.fa.gz> <minBoot> \
#       <silva_ranks_script>
#
# Writes:
#   organelle_ids.tsv      QIIME 2 feature metadata (feature-id + reason) of the
#                          ASVs to remove; header only if there are none
#   silva_organelle_nb.tsv SILVA Naive-Bayes classification of all ASVs

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 5) {
  stop("Usage: flag_organelles.R <asv.fasta> <threads> <silva_db> <minBoot> <silva_ranks_script>",
    call. = FALSE
  )
}

seqs <- getSequences(args[1])
threads <- as.numeric(args[2])
silva_db <- args[3]
min_boot <- as.numeric(args[4])
source(args[5])

tax <- assignTaxonomy(seqs,
  refFasta = silva_db, minBoot = min_boot, multithread = threads,
  taxLevels = silva_tax_levels(silva_db)
)
# Convert to df to handle n=1
tax <- as.data.frame(tax, stringsAsFactors = FALSE)
# TRUE for ASVs with the pattern in any rank (case-insensitive). SILVA puts
# Chloroplast at Order and Mitochondria at Family, but match any rank in case
# the reference places them elsewhere.
in_any_rank <- function(pattern) {
  hits <- vapply(tax, function(x) grepl(pattern, x, ignore.case = TRUE), logical(nrow(tax)))
  rowSums(matrix(hits, nrow = nrow(tax))) > 0
}

reason <- rep(NA_character_, nrow(tax))
reason[in_any_rank("^Eukaryota$")] <- "Eukaryota"
reason[in_any_rank("chloroplast")] <- "Chloroplast"
reason[in_any_rank("mitochondria")] <- "Mitochondria"

write.table(data.frame("Feature ID" = names(seqs), tax, check.names = FALSE),
  "silva_organelle_nb.tsv",
  quote = FALSE, sep = "\t", row.names = FALSE
)

flagged <- !is.na(reason)
write.table(data.frame("feature-id" = names(seqs)[flagged], "reason" = reason[flagged], check.names = FALSE),
  "organelle_ids.tsv",
  quote = FALSE, sep = "\t", row.names = FALSE
)

counts <- table(factor(reason[flagged], levels = c("Chloroplast", "Mitochondria", "Eukaryota")))
cat(sprintf("%s: %d ASVs\n", names(counts), as.integer(counts)), sep = "")
