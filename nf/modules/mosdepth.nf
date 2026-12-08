/*
 * Coverage with mosdepth, same command as COSAP's Mosdepth (-n --fast-mode).
 * With a bed file it also reports the coverage per region (--by).
 * COSAP passes its output file name as the prefix, so its summary ends up as
 * <name>.mosdepth.summary.txt.mosdepth.summary.txt; the prefix here is the step name.
 */
process MOSDEPTH {
    tag "${meta.id}"
    container 'quay.io/biocontainers/mosdepth:0.3.14--h87be163_2'  // COSAP doesn't pin mosdepth
    cpus   { meta.cpus ?: params.defaults.cpus }
    memory { meta.memory ?: params.defaults.memory }
    publishDir "${params.outdir}/bamqc/mosdepth", mode: 'copy'

    input:
    tuple val(meta), path(bam_files), path(bed)

    output:
    // Per-region files (regions.bed.gz, region.dist.txt) only with a bed file
    tuple val(meta), path("${meta.id}.mosdepth.summary.txt"), path("${meta.id}.{mosdepth.*.dist.txt,regions.bed.gz*}")

    script:
    def bam = bam_files.find { it.name.endsWith('.bam') }
    def by = bed ? "--by ${bed}" : ''
    """
    mosdepth -n --fast-mode -t ${task.cpus} ${by} ${meta.id} ${bam}
    """

    stub:
    """
    touch ${meta.id}.mosdepth.summary.txt ${meta.id}.mosdepth.global.dist.txt
    """
}
