library(dada2)

# Usage:
#   Rscript dada2_assign_tax.R <asv.fasta> <threads> <minBoot> <nb_db> \
#       <db_to_prioritize> <silva_ranks_script> <ref_db>...
#
# nb_db = "all"                 -> classify against Silva, GTDB and GG2 and merge the
#                                  results (preferring db_to_prioritize); expects three
#                                  reference files in the order Silva, GTDB, GG2.
# nb_db = "Silva"|"GTDB"|"GG2"  -> classify against that one database only, no merging;
#                                  expects one reference file. db_to_prioritize is ignored.
#
# The SILVA reference works whether it is a 138.x trainset or a 144 trainset with
# the extra kingdom rank; silva_ranks.R detects which layout the file uses.

args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 7) {
  stop("Wrong number of arguments", call. = FALSE)
}

seqs <- args[1]
threads <- as.numeric(args[2])
minBoot_num <- as.numeric(args[3])
nb_db <- args[4]
db_to_prioritize <- args[5]
ranks_script <- args[6]
ref_dbs <- args[7:length(args)]

source(ranks_script)

valid_dbs <- c("GG2", "GTDB", "Silva")
if (!(nb_db %in% c("all", valid_dbs))) {
  stop("Invalid nb_db (Must be one of all, GG2, GTDB or Silva)", call. = FALSE)
}
if (!(db_to_prioritize %in% valid_dbs)) {
  stop("Invalid (Typo?) database to prioritize (Must be either GG2, GTDB or Silva)", call. = FALSE)
}
if (nb_db == "all" && length(ref_dbs) != 3) {
  stop("nb_db 'all' needs three reference databases (Silva, GTDB, GG2)", call. = FALSE)
}
if (nb_db != "all" && length(ref_dbs) != 1) {
  stop("A single nb_db needs exactly one reference database", call. = FALSE)
}

seqs <- getSequences(seqs)
otu_id <- names(seqs)

# Strip the "tax." prefix that outputBootstraps = TRUE adds to the rank columns
fix_rank_colnames <- function(df) {
  is_tax <- grepl("^tax\\.", colnames(df))
  colnames(df)[is_tax] <- gsub("^tax\\.(.*)", "\\1", colnames(df)[is_tax])
  df
}

# Paste genus and species name to be species (Only if species is not NA)
binomial_species <- function(df) {
  has_species <- !is.na(df[, "Species"])
  df[has_species, "Species"] <- paste(df[has_species, "Genus"], df[has_species, "Species"], sep = " ")
  df
}

classify_silva <- function(ref) {
  # SILVA >= 144 has a kingdom rank below the domain; the taxLevels have to
  # match the reference or every rank shifts by one
  levels <- silva_tax_levels(ref)
  spec <- assignTaxonomy(seqs,
    refFasta = ref, minBoot = minBoot_num,
    multithread = threads, outputBootstraps = TRUE,
    taxLevels = levels
  )
  # Convert to df to handle n=1
  spec <- fix_rank_colnames(as.data.frame(spec))
  spec <- binomial_species(spec)
  spec <- cbind(spec, data.frame("Assignment" = rep(silva_label(ref), nrow(spec))))
  # silva_nb.tsv keeps the full SILVA lineage, including the kingdom rank of
  # SILVA >= 144, which the shared 7-rank table cannot hold
  write.table(data.frame("Feature ID" = otu_id, spec), "silva_nb.tsv",
    quote = FALSE, sep = "\t", row.names = FALSE
  )
  folded <- silva_pipeline_table(spec[, seq_len(2 * length(levels)), drop = FALSE], levels)
  cbind(folded, data.frame("Assignment" = spec[, "Assignment"]))
}

classify_gtdb <- function(ref) {
  spec <- assignTaxonomy(seqs,
    refFasta = ref, minBoot = minBoot_num,
    multithread = threads, outputBootstraps = TRUE
  )
  spec <- fix_rank_colnames(as.data.frame(spec))
  # Rename species (remove the part in parentheses, GTDB has the exact strain of the species)
  spec[, "Species"] <- gsub("(.*)\\(.*", "\\1", spec[, "Species"])
  # Replace GTDB underscore with space
  spec[, "Species"] <- gsub("_", "\\ ", spec[, "Species"])
  spec <- cbind(spec, data.frame("Assignment" = rep("GTDB r220", nrow(spec))))
  write.table(data.frame("Feature ID" = otu_id, spec), "gtdb_nb.tsv",
    quote = FALSE, sep = "\t", row.names = FALSE
  )
  spec
}

classify_gg2 <- function(ref) {
  spec <- assignTaxonomy(seqs,
    refFasta = ref, minBoot = minBoot_num,
    multithread = threads, outputBootstraps = TRUE
  )
  spec <- as.data.frame(spec)
  # Remove the rank prefix (e.g. "g__") from the taxon names
  for (col in colnames(spec)[grepl("^tax\\.", colnames(spec))]) {
    spec[[col]] <- gsub("^.*__(.*)", "\\1", spec[[col]])
  }
  spec <- fix_rank_colnames(spec)
  spec <- cbind(spec, data.frame("Assignment" = rep("GreenGenes2", nrow(spec))))
  spec <- binomial_species(spec)
  write.table(data.frame("Feature ID" = otu_id, spec), "gg2_nb.tsv",
    quote = FALSE, sep = "\t", row.names = FALSE
  )
  spec
}

if (nb_db != "all") {
  # Single database: keep its classification as is, one consistent nomenclature
  final_spec <- switch(nb_db,
    "Silva" = classify_silva(ref_dbs[1]),
    "GTDB" = classify_gtdb(ref_dbs[1]),
    "GG2" = classify_gg2(ref_dbs[1])
  )
} else {
  silva_spec <- classify_silva(ref_dbs[1])
  gtdb_spec <- classify_gtdb(ref_dbs[2])
  gg2_spec <- classify_gg2(ref_dbs[3])

  # Iteratively join at species level and Genus level
  if (db_to_prioritize == "GTDB") {
    final_spec <- gtdb_spec
    final_spec[is.na(final_spec[, "Species"]), ] <-
      gg2_spec[is.na(final_spec[, "Species"]), ]
    final_spec[is.na(final_spec[, "Species"]), ] <-
      silva_spec[is.na(final_spec[, "Species"]), ]

    final_spec[is.na(final_spec[, "Genus"]), ] <-
      gtdb_spec[is.na(final_spec[, "Genus"]), ]
    final_spec[is.na(final_spec[, "Genus"]), ] <-
      gg2_spec[is.na(final_spec[, "Genus"]), ]
    final_spec[is.na(final_spec[, "Genus"]), ] <-
      silva_spec[is.na(final_spec[, "Genus"]), ]
  } else if (db_to_prioritize == "GG2") {
    final_spec <- gg2_spec
    final_spec[is.na(final_spec[, "Species"]), ] <-
      gtdb_spec[is.na(final_spec[, "Species"]), ]
    final_spec[is.na(final_spec[, "Species"]), ] <-
      silva_spec[is.na(final_spec[, "Species"]), ]

    final_spec[is.na(final_spec[, "Genus"]), ] <-
      gtdb_spec[is.na(final_spec[, "Genus"]), ]
    final_spec[is.na(final_spec[, "Genus"]), ] <-
      silva_spec[is.na(final_spec[, "Genus"]), ]
  } else if (db_to_prioritize == "Silva") {
    final_spec <- silva_spec
    final_spec[is.na(final_spec[, "Species"]), ] <-
      gg2_spec[is.na(final_spec[, "Species"]), ]
    final_spec[is.na(final_spec[, "Species"]), ] <-
      gtdb_spec[is.na(final_spec[, "Species"]), ]

    final_spec[is.na(final_spec[, "Genus"]), ] <-
      gg2_spec[is.na(final_spec[, "Genus"]), ]
    final_spec[is.na(final_spec[, "Genus"]), ] <-
      gtdb_spec[is.na(final_spec[, "Genus"]), ]
  }
}

rownames(final_spec) <- otu_id

# For each row, look for the deepest level assigned and assign confidence value
to_save <- data.frame()
to_save2 <- data.frame()
for (i in 1:nrow(final_spec)) {
  row <- final_spec[i, ]
  all_na <- which(is.na(row))
  if (length(all_na) != 0) {
    min_ind <- min(all_na)
  } else {
    min_ind <- 14
  }
  # Max level 7. If no NA, set to species confidence (col 14)
  if (min_ind <= 7) {
    conf <- row[[min_ind + 7]]
  } else {
    conf <- row[[min_ind]]
  }
  # If NA, set to unclassified
  for (j in all_na) {
    if (j <= 7) {
      row[j] <- "Unclassified"
    }
  }
  tosave_row <- data.frame(
    "Feature ID" = rownames(row),
    "Taxon" = paste(
      paste(c("d__", "p__", "c__", "o__", "f__", "g__", "s__"),
        c(row[, c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species")]),
        sep = ""
      ),
      collapse = "; "
    ),
    "Confidence" = conf,
    "Assignment Database" = row["Assignment"]
  )
  to_save <- rbind(to_save, tosave_row[, 1:3])
  to_save2 <- rbind(to_save2, tosave_row)
}

write.table(to_save, "best_taxonomy.tsv",
  quote = FALSE,
  sep = "\t", row.names = FALSE, col.names = c("Feature ID", "Taxon", "Confidence")
)

write.table(to_save2, "best_taxonomy_withDB.tsv",
  quote = FALSE,
  sep = "\t", row.names = FALSE,
  col.names = c("Feature ID", "Taxon", "Confidence", "Assignment Database")
)
