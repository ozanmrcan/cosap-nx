/*
 * SomaticSniper somatic calling (COSAP's somaticsniper), same command as COSAP's
 * SomaticSniperVariantCaller: bam-somaticsniper -G -L on tumor + normal, VCF output.
 * -G leaves out gain of reference sites, -L leaves out LOH sites. Needs a normal.
 * No bed file option, like COSAP.
 */
process SOMATICSNIPER {
    tag "${meta.id}"
    container 'community.wave.seqera.io/library/somatic-sniper_samtools:b4d0b01cde3fcf71'  // somatic-sniper 1.0.5.0 (COSAP's version), samtools 1.16.1 for bgzip/tabix
    cpus   { meta.cpus ?: params.defaults.cpus }
    memory { meta.memory ?: params.defaults.memory }
    publishDir "${params.outdir}/vcf/somaticsniper", mode: 'copy'

    input:
    tuple val(meta), path(bam_files)
    path fasta
    path ref_index

    output:
    tuple val(meta), path("${meta.id}.vcf.gz"), path("${meta.id}.vcf.gz.tbi")

    script:
    // Files come normal first, then tumor
    def bams = bam_files.findAll { it.name.endsWith('.bam') }
    """
    bam-somaticsniper -G -L -f ${fasta} -F vcf ${bams[1]} ${bams[0]} ${meta.id}.vcf

    bgzip ${meta.id}.vcf
    tabix -p vcf ${meta.id}.vcf.gz
    """

    stub:
    """
    touch ${meta.id}.vcf.gz ${meta.id}.vcf.gz.tbi
    """
}
