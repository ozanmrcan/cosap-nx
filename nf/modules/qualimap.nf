/*
 * BAM QC with qualimap bamqc, same command as COSAP's Qualimap (HTML report).
 * With a bed file it reports the reads inside the regions too (--feature-file).
 * COSAP gives Java all the memory per job; here it's 3/4 of the task's memory,
 * the rest is headroom for the JVM itself.
 */
process QUALIMAP {
    tag "${meta.id}"
    container 'quay.io/biocontainers/qualimap:2.2.2d--hdfd78af_2'  // COSAP's version
    cpus   { meta.cpus ?: params.defaults.cpus }
    memory { meta.memory ?: params.defaults.memory }
    publishDir "${params.outdir}/bamqc/qualimap", mode: 'copy'

    input:
    tuple val(meta), path(bam_files), path(bed)

    output:
    tuple val(meta), path("${meta.id}")

    script:
    def bam = bam_files.find { it.name.endsWith('.bam') }
    def java_mem = Math.max(1, (task.memory.toGiga() * 0.75) as int)
    def feature = bed ? "--feature-file ${bed}" : ''
    """
    qualimap bamqc \\
        -bam ${bam} \\
        --java-mem-size=${java_mem}G \\
        -outdir ${meta.id} \\
        -outformat HTML \\
        --nt ${task.cpus} \\
        ${feature}
    """

    stub:
    """
    mkdir ${meta.id}
    touch ${meta.id}/genome_results.txt ${meta.id}/qualimapReport.html
    """
}
