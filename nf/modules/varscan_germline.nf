/*
 * VarScan germline calling (COSAP's varscan_germline): samtools mpileup piped into
 * varscan mpileup2snp, so SNPs only. COSAP's command, plus --output-vcf 1: COSAP
 * leaves it out and saves VarScan's own table format under a .vcf name.
 */
process VARSCAN_GERMLINE {
    tag "${meta.id}"
    container 'community.wave.seqera.io/library/samtools_varscan:f78699f5c0e18820'  // samtools 1.16.1, varscan 2.4.4 (COSAP's versions)
    cpus   { meta.cpus ?: params.defaults.cpus }
    memory { meta.memory ?: params.defaults.memory }
    publishDir "${params.outdir}/vcf/varscan_germline", mode: 'copy'

    input:
    tuple val(meta), path(bam_files)
    path fasta
    path ref_index

    output:
    tuple val(meta), path("${meta.id}.vcf.gz"), path("${meta.id}.vcf.gz.tbi")

    script:
    def bam = bam_files.find { it.name.endsWith('.bam') }
    """
    samtools mpileup -B -q 1 -f ${fasta} ${bam} \\
        | varscan mpileup2snp --p-value 99e-02 --output-vcf 1 \\
        > ${meta.id}.vcf

    bgzip ${meta.id}.vcf
    tabix -p vcf ${meta.id}.vcf.gz
    """

    stub:
    """
    touch ${meta.id}.vcf.gz ${meta.id}.vcf.gz.tbi
    """
}
