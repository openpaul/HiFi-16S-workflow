process class_tax {
    conda (params.enable_conda ? "$projectDir/env/qiime2-amplicon-2024.10-py310-ubuntu-conda.yml" : null)
    container "quay.io/qiime2/amplicon@sha256:4038fd785bf4e76ddd6ec7a7f57abe94cdca6c5cd0a93d0924971a74eabd7cf2"
    publishDir "$params.outdir/results", mode: params.publish_dir_mode
    cpus params.vsearch_cpu

    input:
    path asv_seq
    path asv_freq
    path vsearch_db
    path vsearch_tax

    output:
    path "taxonomy.vsearch.qza", emit: tax_vsearch
    path "tax_export/taxonomy.tsv", emit: tax_tsv
    path "merged_freq_tax.qzv", emit: tax_freq_tab
    path "vsearch_merged_freq_tax.tsv", emit: tax_freq_tab_tsv
    path "taxonomy.vsearch.blast_results.qza", emit: tax_vsearch_blast

    script:
    """
    qiime feature-classifier classify-consensus-vsearch --i-query $asv_seq \
        --o-classification taxonomy.vsearch.qza \
        --i-reference-reads $vsearch_db \
        --i-reference-taxonomy $vsearch_tax \
        --p-threads $task.cpus \
        --p-maxrejects $params.maxreject \
        --p-maxaccepts $params.maxaccept \
        --p-perc-identity $params.vsearch_identity \
        --p-top-hits-only \
        --o-search-results taxonomy.vsearch.blast_results.qza

    qiime tools export --input-path taxonomy.vsearch.qza --output-path tax_export

    qiime feature-table transpose --i-table $asv_freq \
        --o-transposed-feature-table transposed-asv.qza

    qiime metadata tabulate --m-input-file $asv_seq \
        --m-input-file taxonomy.vsearch.qza \
        --m-input-file transposed-asv.qza \
        --o-visualization merged_freq_tax.qzv

    qiime tools export --input-path merged_freq_tax.qzv \
        --output-path merged_freq_tax_tsv

    mv merged_freq_tax_tsv/metadata.tsv vsearch_merged_freq_tax.tsv
    """
}

process dada2_assignTax {
    conda (params.enable_conda ? "$projectDir/env/qiime2-amplicon-2024.10-py310-ubuntu-conda.yml" : null)
    container "quay.io/qiime2/amplicon@sha256:4038fd785bf4e76ddd6ec7a7f57abe94cdca6c5cd0a93d0924971a74eabd7cf2"
    publishDir "$params.outdir/results", pattern: 'best_tax*', mode: params.publish_dir_mode
    publishDir "$params.outdir/nb_tax", mode: params.publish_dir_mode
    cpus params.vsearch_cpu

    input:
    path asv_seq_fasta
    path asv_seq
    path asv_freq
    path nb_ref_dbs
    path assign_script
    path ranks_script
    val(nb_db)
    val(db_to_prioritize)

    output:
    path "best_tax.qza", emit:best_nb_tax_qza
    path "best_taxonomy.tsv", emit: best_nb_tax
    path "best_taxonomy_withDB.tsv"
    path "best_tax_merged_freq_tax.tsv", emit: best_nb_tax_tsv
    path "*_nb.tsv"

    script:
    """
    Rscript --vanilla $assign_script $asv_seq_fasta $task.cpus 80 $nb_db $db_to_prioritize $ranks_script $nb_ref_dbs

    qiime feature-table transpose --i-table $asv_freq \
        --o-transposed-feature-table transposed-asv.qza

    qiime tools import --type "FeatureData[Taxonomy]" \
        --input-format "TSVTaxonomyFormat" \
        --input-path best_taxonomy.tsv --output-path best_tax.qza

    qiime metadata tabulate --m-input-file $asv_seq \
        --m-input-file best_tax.qza \
        --m-input-file transposed-asv.qza \
        --o-visualization merged_freq_tax.qzv

    qiime tools export --input-path merged_freq_tax.qzv \
        --output-path merged_freq_tax_tsv

    mv merged_freq_tax_tsv/metadata.tsv best_tax_merged_freq_tax.tsv
    """
}

process export_biom {
    conda (params.enable_conda ? "$projectDir/env/qiime2-amplicon-2024.10-py310-ubuntu-conda.yml" : null)
    container "quay.io/qiime2/amplicon@sha256:4038fd785bf4e76ddd6ec7a7f57abe94cdca6c5cd0a93d0924971a74eabd7cf2"
    publishDir "$params.outdir/results", mode: params.publish_dir_mode
    label 'cpu_def'

    input:
    path asv_freq
    path tax_tsv
    path tax_tsv_vsearch

    output:
    path "feature-table-tax.biom", emit:biom
    path "feature-table-tax_vsearch.biom", emit:biom_vsearch

    script:
    """
    qiime tools export --input-path $asv_freq --output-path asv_freq/

    sed 's/Feature ID/#OTUID/' $tax_tsv | sed 's/Taxon/taxonomy/' | \
        sed 's/Consensus/confidence/' > biom-taxonomy.tsv

    biom add-metadata -i asv_freq/feature-table.biom \
        -o feature-table-tax.biom \
        --observation-metadata-fp biom-taxonomy.tsv \
        --sc-separated taxonomy

    sed 's/Feature ID/#OTUID/' $tax_tsv_vsearch | sed 's/Taxon/taxonomy/' | \
        sed 's/Consensus/confidence/' > biom-taxonomy_vsearch.tsv

    biom add-metadata -i asv_freq/feature-table.biom \
        -o feature-table-tax_vsearch.biom \
        --observation-metadata-fp biom-taxonomy_vsearch.tsv \
        --sc-separated taxonomy
    """
}

process export_biom_skip_nb {
    conda (params.enable_conda ? "$projectDir/env/qiime2-amplicon-2024.10-py310-ubuntu-conda.yml" : null)
    container "quay.io/qiime2/amplicon@sha256:4038fd785bf4e76ddd6ec7a7f57abe94cdca6c5cd0a93d0924971a74eabd7cf2"
    publishDir "$params.outdir/results", mode: params.publish_dir_mode
    label 'cpu_def'

    input:
    path asv_freq
    path tax_tsv_vsearch

    output:
    path "feature-table-tax_vsearch.biom", emit:biom_vsearch

    script:
    """
    qiime tools export --input-path $asv_freq --output-path asv_freq/

    sed 's/Feature ID/#OTUID/' $tax_tsv_vsearch | sed 's/Taxon/taxonomy/' | \
        sed 's/Consensus/confidence/' > biom-taxonomy_vsearch.tsv

    biom add-metadata -i asv_freq/feature-table.biom \
        -o feature-table-tax_vsearch.biom \
        --observation-metadata-fp biom-taxonomy_vsearch.tsv \
        --sc-separated taxonomy
    """
}
process organelle_filter {
    conda (params.enable_conda ? "$projectDir/env/qiime2-amplicon-2024.10-py310-ubuntu-conda.yml" : null)
    container "quay.io/qiime2/amplicon@sha256:4038fd785bf4e76ddd6ec7a7f57abe94cdca6c5cd0a93d0924971a74eabd7cf2"
    publishDir "$params.outdir/organelle_filter", mode: params.publish_dir_mode
    cpus params.vsearch_cpu

    input:
    path asv_freq
    path asv_seq
    path asv_seq_fasta
    path silva_db
    path flag_script
    path ranks_script

    output:
    path "table_no_organelles.qza", emit: asv_freq
    path "rep_no_organelles.qza", emit: asv_seq
    path "ASV_no_organelles.fasta", emit: asv_seq_fasta
    path "organelle_ids.tsv"
    path "organelle_reads_per_sample.tsv"
    path "silva_organelle_nb.tsv"
    path "organelle_summary.txt"

    script:
    """
    Rscript --vanilla $flag_script $asv_seq_fasta $task.cpus $silva_db 80 $ranks_script > organelle_summary.txt
    cat organelle_summary.txt

    if [ \$(tail -n +2 organelle_ids.tsv | wc -l) -gt 0 ]
    then
        qiime feature-table filter-features --i-table $asv_freq \
            --m-metadata-file organelle_ids.tsv \
            --p-exclude-ids \
            --p-filter-empty-samples \
            --o-filtered-table table_no_organelles.qza
        qiime feature-table filter-features --i-table $asv_freq \
            --m-metadata-file organelle_ids.tsv \
            --o-filtered-table table_organelles.qza
        qiime tools export --input-path table_organelles.qza --output-path organelle_table
        biom convert -i organelle_table/feature-table.biom -o organelle_table.tsv --to-tsv
    else
        cp $asv_freq table_no_organelles.qza
        : > organelle_table.tsv
    fi

    qiime feature-table filter-seqs --i-data $asv_seq \
        --i-table table_no_organelles.qza \
        --o-filtered-data rep_no_organelles.qza
    qiime tools export --input-path rep_no_organelles.qza --output-path rep_export
    mv rep_export/dna-sequences.fasta ASV_no_organelles.fasta

    # Reads per sample before filtering and assigned to organelles
    qiime tools export --input-path $asv_freq --output-path all_table
    biom convert -i all_table/feature-table.biom -o all_table.tsv --to-tsv
    awk -F'\\t' '
        FNR == 1 { next }
        FNR == 2 {
            for (i = 2; i <= NF; i++) {
                name[FILENAME, i] = \$i
                if (FILENAME == "all_table.tsv") samples[++n] = \$i
            }
            next
        }
        { for (i = 2; i <= NF; i++) sum[FILENAME, name[FILENAME, i]] += \$i }
        END {
            print "sample\\ttotal_reads\\torganelle_reads\\torganelle_fraction"
            for (j = 1; j <= n; j++) {
                s = samples[j]; t = sum["all_table.tsv", s]; o = sum["organelle_table.tsv", s] + 0
                printf "%s\\t%d\\t%d\\t%.4f\\n", s, t, o, (t > 0 ? o / t : 0)
            }
        }' all_table.tsv organelle_table.tsv > organelle_reads_per_sample.tsv
    """
}
