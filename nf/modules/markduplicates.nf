/*
 * Duplicate marking, same commands as COSAP's MarkDuplicate.
 * spark: GATK MarkDuplicatesSpark, otherwise Picard MarkDuplicates (bundled in GATK).
 * duplicate_handling_method "delete" removes duplicates, anything else only flags them.
 */
process MARKDUPLICATES {
    tag "${meta.id}"
    container 'broadinstitute/gatk:4.5.0.0'
    cpus   { meta.cpus ?: params.defaults.cpus }
    memory { meta.memory ?: params.defaults.memory }
    publishDir "${params.outdir}/bam/mdup", mode: 'copy'

    input:
    tuple val(meta), path(bam_files)

    output:
    tuple val(meta), path("mdup_${meta.id}.bam"), path("mdup_${meta.id}.bam.bai"), emit: bam
    path "mdup_${meta.id}.bam_metrics", emit: metrics

    script:
    def bam = bam_files.find { it.name.endsWith('.bam') }
    def out = "mdup_${meta.id}.bam"
    def delete = meta.duplicate_handling_method == 'delete'

    if (meta.spark) {
        """
        mkdir -p tmp
        gatk MarkDuplicatesSpark \\
            -I ${bam} \\
            -O ${out} \\
            -M ${out}_metrics \\
            --create-output-bam-index \\
            --spark-master 'local[${task.cpus}]' \\
            --tmp-dir tmp \\
            --verbosity WARNING \\
            ${delete ? '--remove-all-duplicates' : ''}
        """
    } else {
        """
        mkdir -p tmp
        gatk MarkDuplicates \\
            --INPUT ${bam} \\
            --OUTPUT ${out} \\
            --METRICS_FILE ${out}_metrics \\
            --CREATE_INDEX true \\
            --TMP_DIR tmp \\
            ${delete ? '--REMOVE_DUPLICATES true' : ''}

        # Picard names the index mdup_<name>.bai, Spark mdup_<name>.bam.bai
        mv mdup_${meta.id}.bai ${out}.bai
        """
    }

    stub:
    """
    touch mdup_${meta.id}.bam mdup_${meta.id}.bam.bai mdup_${meta.id}.bam_metrics
    """
}
