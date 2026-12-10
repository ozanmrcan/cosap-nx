/*
 * Gene fusions with GeneFuse (COSAP's genefuse), same command as COSAP's GeneFuse:
 * genefuse on the raw FASTQ pair with the gene list, JSON + HTML report.
 * Needs references.genefuse_cancer_gene_list (e.g. GeneFuse's genes/cancer.hg38.csv).
 * gene_fusion_<name>.json/.html like COSAP's output.
 */
process GENEFUSE {
    tag "${meta.id}"
    container 'quay.io/biocontainers/genefuse:0.8.0--h5ca1c30_4'  // COSAP doesn't pin it, latest bioconda
    cpus   { meta.cpus ?: params.defaults.cpus }
    memory { meta.memory ?: params.defaults.memory }
    publishDir "${params.outdir}/gene_fusion/genefuse", mode: 'copy'

    input:
    tuple val(meta), path(reads)
    path fasta
    path ref_index
    path gene_list

    output:
    tuple val(meta), path("gene_fusion_${meta.id}.json"), path("gene_fusion_${meta.id}.html")

    script:
    """
    genefuse -r ${fasta} -f ${gene_list} -1 ${reads[0]} -2 ${reads[1]} \\
        -j gene_fusion_${meta.id}.json -h gene_fusion_${meta.id}.html -t ${task.cpus}
    """

    stub:
    """
    touch gene_fusion_${meta.id}.json gene_fusion_${meta.id}.html
    """
}
