# Unreleased changelog
- Added `--group_samples_by` to combine libraries from the same biological sample:
  libraries are still denoised per pool, then the ASV table is summed per group and
  combined diversity, taxonomy and barplot outputs are written to `results/combined`.
- Added a `phyloseq` export: `results/physeq_vsearch.rds` per library and
  `results/combined/physeq_combined.rds` for the combined samples.
- Added `--merge_overlap_method` (default `error_on_overlapping_sample`) for
  `qiime feature-table merge`.
- Added `--nb_db` (default `all`) to run Naive-Bayes classification against a single
  database (`Silva`, `GTDB` or `GG2`) instead of merging all three.
- Added `--tax_source` (default `vsearch`) to choose whether the phyloseq objects,
  the combined-sample outputs and PICRUSt2 use the VSEARCH or the Naive-Bayes taxonomy.
- Added `--organelle_filter` to remove chloroplast, mitochondrial and eukaryotic ASVs
  (classified with SILVA) right after ASV filtering, so all downstream steps use the
  cleaned table.
- Checked the other reference databases: GreenGenes2 2024.09 is still the current release, but
  GTDB is at r232 (Apr 2026) while the pipeline uses r220. Both GTDB paths stay on r220 because
  GTDB publishes no DADA2-formatted reference after r220, and moving only the VSEARCH reference
  would leave the two GTDB references two releases apart. Documented in the README instead.
- The phyloseq export sets uninformative labels ("uncultured ...", "... metagenome",
  "unidentified", "Unassigned") to NA.
- Fixed a typo in the `filter_dada2` branch that uses only `--p-min-frequency`.
- Updated the Naive Bayes SILVA reference to SILVA 144 (SSU, August 2026), the current release:
  `--download_db` now fetches `silva_nr99_v144_toSpecies_trainset.fa.gz` from arb-silva.de and
  verifies its md5. SILVA 144 introduced a kingdom rank below the domain (`Bacillati`,
  `Pseudomonadati`, ...) and thereby one rank more than the 138.x trainsets; `assignTaxonomy()` was
  silently mislabelling every rank after the domain for such a reference, so `scripts/silva_ranks.R`
  now detects the layout from the reference and passes the matching `taxLevels`. The kingdom is
  dropped from the merged 7-rank table (the domain keeps the `Kingdom` slot, as for GTDB and GG2)
  and kept in `results/nb_tax/silva_nb.tsv`. 138.x trainsets still work unchanged, and the
  `Assignment` column now reads `Silva 144` / `Silva 138.2` according to the reference used.
- SILVA 144 clusters Ref NR 99 at 99% identity, which raises reference coverage (659,032 sequences
  and 5,457 genera, from 452,055 and 4,056) but lowers species-level coverage (12.2% of entries
  reach a species name, from 23.6%), so species-level calls shift more of the workload onto
  GreenGenes2/GTDB via `--db_to_prioritize`. The Naive Bayes step also needs more memory, as the
  reference is ~46% larger.

# v0.9 changelog
- Refactored codes, split sections into modules
- Added GreenGenes 2024.10, updated GTDB to r220, and Silva to 138.2, please rerun download_db to get the latest version
- Added new parameter `--db_to_prioritize` to allow users to specify which database to prioritize for taxonomy assignment.
  - Prioritization of assignment by default is now GG2, then GTDB, then Silva.
- Attempt to make tmpdir and cachedir more robust for QIIME2-related processes
  - TMPDIR is now set to the current working directory
- Update QIIME2 to 2024.10 version. Workflow tested with Nextflow 24.11.0
- Switched to using QIIME2 official container instead of self-built one.
- Disable Krona (It has not been maintained for a while).

# v0.8 changelog
* Added new omegac parameter that can be tuned if wish (default 1e-40)
* Added function to use a specific sample for error model learning

# v0.7 changelog
* New feature to limit reads to N reads (`--downsample`) in case of samples with extremely high depth.
* Updated Qiime2 to 2023.2 version (This should not affect downstream results) to get rid of
annoying installation issue with old Qiime2 version.

# v0.5 changelog
* Allow splitting samples into group for dada2 noise (pool column in metadata TSV, see
  GitHub documentation [here](https://github.com/PacificBiosciences/pb-16S-nf#pooling)).
* #22: Added `--publish_dir_mode` to allow users to specify if they want the outputs in
  other modes such as hardcopy instead of the default Nextflow behaviour (absolute symlinks).
* Handle a minor bug in `visualize_biom.Rmd` script whereby if the samples are extremely
  similar to each other, MDS plotting will fail.
* Cleaned up code with small changes to allow pipeline to run on AWS. Big thanks to
  collaborator from AGRF Australia for initiating, testing and providing feedbacks.

# v0.4 changelog
* Fix some bugs wrongly displaying Naive-Bayes statistics as VSEARCH stats in HTML
* Allow manually specifying primers with `--forward_p` and `--adapter_p` for
  `cutadapt`
* Allow skipping Naive-Bayes classification via the `--skip_nb` parameter. This
  allows user to easily use any database with VSEARCH and generate report. See FAQ.
* Fixed bug preventing single sample heatmap from displaying
* Save versions and parameters in `parameters.txt` for reproducibility
* Updated QIIME 2 environment YAML.
* Fixed issue 17 reported by Stephane. Nextflow and Mamba do not need to be installed
  at base conda environment.

# v0.3 changelog
* Updated naive classifier approach to use GTDB r207 (updated from r202) and make GTDB r207 the first priority so it's more consistent with VSEARCH-based classification. I.e. in the naive classification approach, ASVs are classified firstly by GTDB before Silva and RefSeq (In v0.2, Silva was the first priority).
* New feature: Optional  `PICRUSt2` for pathway inference.
* Databases are now downloaded from a central Zenodo DOI to make process more robust: https://zenodo.org/record/6912512 

# v0.2 changelog
* Starts tracking version, no main changes compared to previous version except that the pipeline is now versioned.
