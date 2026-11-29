/*
 * fastp read trimming, same command as COSAP's Trimmer.
 * Only the trimmed reads go to the next step, the JSON report is just published.
 */
process FASTP {
    tag "${meta.id}"
    container 'community.wave.seqera.io/library/fastp:0.24.0--62c97b06e8447690'
    cpus   { meta.cpus ?: params.defaults.cpus }
    memory { meta.memory ?: params.defaults.memory }
    publishDir "${params.outdir}/fastq/fastp", mode: 'copy'

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("trimmed_${meta.id}_1.fastq.gz"), path("trimmed_${meta.id}_2.fastq.gz"), emit: reads
    path "${meta.id}.fastp.json", emit: report

    script:
    """
    fastp \\
        -w ${task.cpus} \\
        --in1 ${reads[0]} \\
        --in2 ${reads[1]} \\
        --out1 trimmed_${meta.id}_1.fastq.gz \\
        --out2 trimmed_${meta.id}_2.fastq.gz \\
        -h /dev/null \\
        -j ${meta.id}.fastp.json
    """

    stub:
    """
    touch trimmed_${meta.id}_1.fastq.gz trimmed_${meta.id}_2.fastq.gz ${meta.id}.fastp.json
    """
}
