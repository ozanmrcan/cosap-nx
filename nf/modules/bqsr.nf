/*
 * Base quality score recalibration, same commands as COSAP's BaseRecalibrator:
 * gatk BaseRecalibrator with every known sites file, then gatk ApplyBQSR.
 * With a bed file, both run with --intervals.
 */
process BQSR {
    tag "${meta.id}"
    container 'broadinstitute/gatk:4.5.0.0'
    cpus   { meta.cpus ?: params.defaults.cpus }
    memory { meta.memory ?: params.defaults.memory }
    publishDir "${params.outdir}/bam/calibrate", mode: 'copy'

    input:
    tuple val(meta), path(bam_files), path(bed)
    path fasta
    path ref_index
    path known_sites

    output:
    tuple val(meta), path("calibrated_${meta.id}.bam"), path("calibrated_${meta.id}.bam.bai"), emit: bam
    path "calibration_table_${meta.id}.table", emit: table

    script:
    def bam = bam_files.find { it.name.endsWith('.bam') }
    def out = "calibrated_${meta.id}.bam"
    def table = "calibration_table_${meta.id}.table"
    def sites = known_sites.findAll { it.name ==~ /.*\.vcf(\.gz)?$/ }.collect { "--known-sites ${it}" }.join(' ')
    def intervals = bed ? "--intervals ${bed}" : ''
    """
    # GATK expects ref.dict next to ref.fasta, link it if only ref.fasta.dict exists
    DICT=\$(basename ${fasta} .fasta).dict
    [ -e \$DICT ] || ln -s ${fasta}.dict \$DICT

    gatk BaseRecalibrator \\
        -R ${fasta} \\
        -I ${bam} \\
        ${sites} \\
        -O ${table} \\
        ${intervals}

    gatk ApplyBQSR \\
        -R ${fasta} \\
        -I ${bam} \\
        --bqsr-recal-file ${table} \\
        -O ${out} \\
        ${intervals}

    # ApplyBQSR names the index calibrated_<name>.bai
    mv calibrated_${meta.id}.bai ${out}.bai
    """

    stub:
    """
    touch calibrated_${meta.id}.bam calibrated_${meta.id}.bam.bai calibration_table_${meta.id}.table
    """
}
