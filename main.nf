/*
===============================================================================

Nextflow pipeline using QIIME 2 to process CCS data via DADA2 plugin. Takes
in demultiplexed 16S amplicon sequencing FASTQ file.

===============================================================================

Author: Khi Pin, Chua
Updated: 2024-12-17
*/

nextflow.enable.dsl=2
version = "0.9"

// Import modules
include { write_log } from './modules/utils'
include { QC_fastq; QC_fastq_post_trim; collect_QC; collect_QC_skip_cutadapt } from './modules/qc'
include { cutadapt } from './modules/qc'
include { prepare_qiime2_manifest; prepare_qiime2_manifest_skip_cutadapt; merge_manifest } from './modules/qc'
include { import_qiime2; demux_summarize } from './modules/qc'

include { learn_error; dada2_denoise; dada2_denoise_with_error_model } from './modules/dada2'
include { mergeASV; filter_dada2; dada2_qc; dada2_rarefaction; asv_nearest_neighbor } from './modules/dada2'

include { class_tax; dada2_assignTax; organelle_filter } from './modules/taxonomy'
include { export_biom; export_biom_skip_nb } from './modules/taxonomy'

include { combine_runs; export_combined; barplot_combined; qiime2_diversity_combined } from './modules/combine'
include { make_phyloseq; make_phyloseq_combined } from './modules/phyloseq'

include { qiime2_phylogeny_diversity } from './modules/visualization'
include { barplot; barplot_nb; html_rep; html_rep_skip_cutadapt } from './modules/visualization'

include { picrust2; download_db; helpMessage } from './modules/utils'

// Show help message
if (params.help) exit 0, helpMessage()
if (params.version) exit 0, log.info(version)

// Validate merge overlap method early, before the long DADA2 steps
valid_overlap_methods = ['average', 'error_on_overlapping_feature',
                         'error_on_overlapping_sample', 'sum']
if (!(params.merge_overlap_method in valid_overlap_methods)) {
    exit 1, "Invalid --merge_overlap_method '${params.merge_overlap_method}'. " +
            "Choose from: ${valid_overlap_methods.join(', ')}."
}

// Taxonomy feeding phyloseq and the combined-sample outputs
if (!(params.tax_source in ['vsearch', 'nb'])) {
    exit 1, "Invalid --tax_source '${params.tax_source}'. Choose from: vsearch, nb."
}
if (params.tax_source == 'nb' && params.skip_nb) {
    exit 1, "--tax_source nb needs Naive Bayes classification; remove --skip_nb."
}

// Naive Bayes reference database(s): all three (merged), or a single one
nb_db_paths = [Silva: params.silva_db, GTDB: params.gtdb_db, GG2: params.gg2_db]
if (params.nb_db == 'all') {
    // Order matters: dada2_assign_tax.R expects Silva, GTDB, GG2
    nb_ref_dbs = [file(params.silva_db), file(params.gtdb_db), file(params.gg2_db)]
} else if (nb_db_paths.containsKey(params.nb_db)) {
    nb_ref_dbs = [file(nb_db_paths[params.nb_db])]
} else {
    exit 1, "Invalid --nb_db '${params.nb_db}'. Choose from: all, ${nb_db_paths.keySet().join(', ')}."
}

// Dynamic parameter settings based on input
if (params.input) {
    n_sample = file(params.input).countLines() - 1
    if (n_sample == 1) {
        dynamic_min_asv_totalfreq = 0
        dynamic_min_asv_sample = 0
        println("Only 1 sample. min_asv_sample and min_asv_totalfreq set to 0.")
    } else {
        dynamic_min_asv_totalfreq = params.min_asv_totalfreq
        dynamic_min_asv_sample = params.min_asv_sample
    }
} else {
    println("No input file given to --input!")
    n_sample = 0
    dynamic_min_asv_totalfreq = 0
    dynamic_min_asv_sample = 0
}

// Set primer trimming parameters
if (params.skip_primer_trim) {
    dynamic_front_p = 'none'
    dynamic_adapter_p = 'none'
    trim_cutadapt = "No"
} else {
    dynamic_front_p = params.front_p
    dynamic_adapter_p = params.adapter_p
    trim_cutadapt = "Yes"
}

// Generate log text for parameters
log_text = """
    Parameters set for pb-16S-nf pipeline for PacBio HiFi 16S
    =========================================================
    Number of samples in samples TSV: $n_sample
    Group libraries into samples using metadata column: $params.group_samples_by
    Feature table overlap method when merging pools: $params.merge_overlap_method
    Filter input reads above Q: $params.filterQ
    Trim primers with cutadapt: $trim_cutadapt
    Limit to N reads if exceeding N reads (0 = disabled): $params.downsample
    Forward primer: $params.front_p
    Reverse primer: $params.adapter_p
    Minimum amplicon length filtered in DADA2: $params.min_len
    Maximum amplicon length filtered in DADA2: $params.max_len
    Using specified FASTQ for DADA2 error model: $params.learn_error_sample
    DADA2 OMEGA_C parameter (default 1e-40): $params.omegac
    maxEE parameter for DADA2 filterAndTrim: $params.max_ee
    minQ parameter for DADA2 filterAndTrim: $params.minQ
    Pooling method for DADA2 denoise process: $params.pooling_method
    Minimum number of samples required to keep any ASV: $dynamic_min_asv_sample
    Minimum number of reads required to keep any ASV: $dynamic_min_asv_totalfreq 
    Taxonomy sequence database for VSEARCH: $params.vsearch_db
    Taxonomy annotation database for VSEARCH: $params.vsearch_tax
    Skip Naive Bayes classification: $params.skip_nb
    SILVA database for Naive Bayes classifier: $params.silva_db
    GTDB database for Naive Bayes classifier: $params.gtdb_db
    GreenGenes2 database for Naive Bayes classifier: $params.gg2_db
    Naive Bayes database(s) to use: $params.nb_db
    Taxonomy used for phyloseq and combined outputs: $params.tax_source
    Remove chloroplast/mitochondria/eukaryote ASVs (SILVA): $params.organelle_filter
    Database to prioritize for Naive Bayes classifier (only with --nb_db all): $params.db_to_prioritize
    VSEARCH maxreject: $params.maxreject
    VSEARCH maxaccept: $params.maxaccept
    VSEARCH perc-identity: $params.vsearch_identity
    QIIME 2 rarefaction curve sampling depth: $params.rarefaction_depth
    Number of threads specified for cutadapt: $params.cutadapt_cpu
    Number of threads specified for DADA2: $params.dada2_cpu
    Number of threads specified for VSEARCH: $params.vsearch_cpu
    Script location for HTML report generation: $params.rmd_vis_biom_script
    Container enabled via docker/singularity: $params.enable_container
    Version of Nextflow pipeline: $version
"""

workflow pb16S {
    if (params.download_db) {
        download_db()
    } else {
        log.info(log_text)
        write_log(log_text)
        
        // Create input channels
        sample_file = channel
            .fromPath(params.input)
            .splitCsv(header: ['sample', 'fastq'], skip: 1, sep: "\t")
            .map{ row -> tuple(row.sample, file(row.fastq)) }
        
        metadata_file = channel.fromPath(params.metadata)

        // Initial QC
        QC_fastq(sample_file)

        if (params.skip_primer_trim) {
            // Skip primer trimming workflow branch
            collect_QC_skip_cutadapt(
                QC_fastq.out.all_seqkit_stats.collect(),
                QC_fastq.out.all_seqkit_summary.collect()
            )
            
            prepare_qiime2_manifest_skip_cutadapt(QC_fastq.out.filtered_fastq.collect(), metadata_file)
            qiime2_manifest = prepare_qiime2_manifest_skip_cutadapt.out.sample_trimmed_file.flatten()
            merge_manifest(prepare_qiime2_manifest_skip_cutadapt.out.sample_trimmed_file.collect())
            
            
            cutadapt_summary = "none"
            post_trim_readstats = "none"
            collect_QC_readstats = collect_QC_skip_cutadapt.out.all_samples_readstats
            collect_QC_summarised_sample_stats = collect_QC_skip_cutadapt.out.summarised_sample_readstats
            import_qiime2(qiime2_manifest, QC_fastq.out.filtered_fastq_files.collect())
        } else {
            // Normal workflow branch with primer trimming
            cutadapt(
                QC_fastq.out.filtered_fastq,
                dynamic_front_p,
                dynamic_adapter_p
            )
            QC_fastq_post_trim(cutadapt.out.cutadapt_fastq)
            
            collect_QC(
                QC_fastq.out.all_seqkit_stats.collect(),
                QC_fastq.out.all_seqkit_summary.collect(),
                cutadapt.out.summary_tocollect.collect(),
                QC_fastq_post_trim.out.all_seqkit_stats.collect()
            )
            
            prepare_qiime2_manifest(cutadapt.out.cutadapt_fastq.collect(), metadata_file)
            qiime2_manifest = prepare_qiime2_manifest.out.sample_trimmed_file.flatten()
            merge_manifest(prepare_qiime2_manifest.out.sample_trimmed_file.collect())
            
            
            cutadapt_summary = collect_QC.out.cutadapt_summary
            post_trim_readstats = collect_QC.out.all_samples_readstats_post_trim
            collect_QC_readstats = collect_QC.out.all_samples_readstats
            collect_QC_summarised_sample_stats = collect_QC.out.summarised_sample_readstats
            import_qiime2(qiime2_manifest, cutadapt.out.cutadapt_fastq_files.collect())
        }

        // QIIME2 import and demux summary
        demux_summarize(import_qiime2.out)

        // DADA2 processing
        if (params.learn_error_sample) {
            learn_error(params.learn_error_sample, params.learnError_script)
            dada2_denoise_with_error_model(import_qiime2.out, params.dadaCCS_script, params.minQ, learn_error.out.dada2_error_model)
            mergeASV(
                dada2_denoise_with_error_model.out.asv_seq.collect(), 
                dada2_denoise_with_error_model.out.asv_freq.collect(), 
                dada2_denoise_with_error_model.out.asv_stats.collect()
            )
        } else {
            dada2_denoise(import_qiime2.out, params.dadaCCS_script, params.minQ)
            mergeASV(
                dada2_denoise.out.asv_seq.collect(), 
                dada2_denoise.out.asv_freq.collect(), 
                dada2_denoise.out.asv_stats.collect()
            )
        }

        // Filter and QC DADA2 results
        filter_dada2(mergeASV.out.asv_freq, mergeASV.out.asv_seq, dynamic_min_asv_totalfreq, dynamic_min_asv_sample)

        // Optionally drop chloroplast, mitochondrial and eukaryotic ASVs (SILVA)
        // so that every downstream step works on the cleaned table
        if (params.organelle_filter) {
            organelle_filter(filter_dada2.out.asv_freq, filter_dada2.out.asv_seq,
                             filter_dada2.out.asv_seq_fasta, file(params.silva_db),
                             params.flag_organelles_script, params.silva_ranks_script)
            asv_freq_final = organelle_filter.out.asv_freq
            asv_seq_final = organelle_filter.out.asv_seq
            asv_fasta_final = organelle_filter.out.asv_seq_fasta
        } else {
            asv_freq_final = filter_dada2.out.asv_freq
            asv_seq_final = filter_dada2.out.asv_seq
            asv_fasta_final = filter_dada2.out.asv_seq_fasta
        }
        dada2_qc(mergeASV.out.asv_stats, asv_freq_final, metadata_file)

        // Most similar other ASV for every ASV (added to the phyloseq objects)
        asv_nearest_neighbor(asv_fasta_final)

        // Rarefaction and phylogeny
        if (params.rarefaction_depth > 0) {
            qiime2_phylogeny_diversity(metadata_file, asv_seq_final,
                asv_freq_final, params.rarefaction_depth, n_sample)
        } else {
            qiime2_phylogeny_diversity(metadata_file, asv_seq_final,
                asv_freq_final, dada2_qc.out.rarefaction_depth, n_sample)
        }
        
        dada2_rarefaction(asv_freq_final, metadata_file, dada2_qc.out.alpha_depth)

        // Taxonomy classification
        class_tax(asv_seq_final, asv_freq_final, 
                 params.vsearch_db, params.vsearch_tax)

        if (params.skip_nb) {
            export_biom_skip_nb(asv_freq_final, class_tax.out.tax_tsv)
            barplot(asv_freq_final, class_tax.out.tax_vsearch, 
                   metadata_file, "taxonomy_barplot_vsearch.qzv")
            nb_tax = []
            biom_file = export_biom_skip_nb.out.biom_vsearch
        } else {
            dada2_assignTax(asv_fasta_final, asv_seq_final,
                          asv_freq_final, nb_ref_dbs, params.dadaAssign_script,
                          params.silva_ranks_script,
                          params.nb_db, params.db_to_prioritize)
            export_biom(asv_freq_final, dada2_assignTax.out.best_nb_tax, 
                       class_tax.out.tax_tsv)
            barplot(asv_freq_final, class_tax.out.tax_vsearch, 
                   metadata_file, "taxonomy_barplot_vsearch.qzv")
            barplot_nb(asv_freq_final, dada2_assignTax.out.best_nb_tax_qza, 
                      metadata_file, "taxonomy_barplot_nb.qzv")
            nb_tax = dada2_assignTax.out.best_nb_tax_tsv
            biom_file = params.tax_source == "nb" ? export_biom.out.biom : export_biom.out.biom_vsearch
        }

        // Taxonomy used for phyloseq and the combined-sample outputs (--tax_source)
        tax_main = params.tax_source == "nb" ? dada2_assignTax.out.best_nb_tax_qza : class_tax.out.tax_vsearch

        // Build a phyloseq object for the per-library analysis
        make_phyloseq(asv_freq_final, tax_main,
                      qiime2_phylogeny_diversity.out.qiime2_tree_qza,
                      metadata_file, asv_nearest_neighbor.out.nn_tsv,
                      params.make_phyloseq_script)

        // Combine libraries from the same biological sample
        if (params.group_samples_by) {
            combine_runs(asv_freq_final, metadata_file,
                         params.combine_metadata_script, params.group_samples_by)
            export_combined(combine_runs.out.grouped_table,
                            asv_seq_final, tax_main)
            barplot_combined(combine_runs.out.grouped_table, tax_main,
                             combine_runs.out.grouped_metadata,
                             "taxonomy_barplot_${params.tax_source}_combined.qzv")
            make_phyloseq_combined(combine_runs.out.grouped_table,
                                   tax_main,
                                   qiime2_phylogeny_diversity.out.qiime2_tree_qza,
                                   combine_runs.out.grouped_metadata,
                                   asv_nearest_neighbor.out.nn_tsv,
                                   params.make_phyloseq_script)

            if (params.rarefaction_depth > 0) {
                qiime2_diversity_combined(combine_runs.out.grouped_table,
                    combine_runs.out.grouped_metadata,
                    qiime2_phylogeny_diversity.out.qiime2_tree_qza,
                    params.rarefaction_depth, dada2_qc.out.alpha_depth)
            } else {
                qiime2_diversity_combined(combine_runs.out.grouped_table,
                    combine_runs.out.grouped_metadata,
                    qiime2_phylogeny_diversity.out.qiime2_tree_qza,
                    dada2_qc.out.rarefaction_depth, dada2_qc.out.alpha_depth)
            }
        }

        // Optional PICRUSt2 analysis
        if (params.run_picrust2) {
            picrust2(asv_fasta_final, biom_file)
        }

        // Generate reports
        if (params.skip_primer_trim) {
            html_rep_skip_cutadapt(
                nb_tax, metadata_file, merge_manifest.out.merged_manifest,
                dada2_qc.out.dada2_qc_tsv, collect_QC_readstats,
                collect_QC_summarised_sample_stats, cutadapt_summary,
                class_tax.out.tax_freq_tab_tsv, qiime2_phylogeny_diversity.out.bray_mat,
                qiime2_phylogeny_diversity.out.unifrac_mat,
                qiime2_phylogeny_diversity.out.wunifrac_mat, params.colorby,
                post_trim_readstats, params.rmd_vis_biom_script, params.rmd_helper
            )
        } else {
            html_rep(
                nb_tax, metadata_file, merge_manifest.out.merged_manifest,
                dada2_qc.out.dada2_qc_tsv, collect_QC_readstats,
                collect_QC_summarised_sample_stats, cutadapt_summary,
                class_tax.out.tax_freq_tab_tsv, qiime2_phylogeny_diversity.out.bray_mat,
                qiime2_phylogeny_diversity.out.unifrac_mat,
                qiime2_phylogeny_diversity.out.wunifrac_mat, params.colorby,
                post_trim_readstats, params.rmd_vis_biom_script, params.rmd_helper
            )
        }
    }
}

workflow {
    pb16S()
}
