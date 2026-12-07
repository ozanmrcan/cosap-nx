/*
 * MuSE somatic calling (COSAP's muse), same commands as COSAP's MuseVariantCaller:
 * MuSE call on tumor + normal, then MuSE sump -E (exome mode, like COSAP) with dbSNP.
 * SNVs only. Needs a normal and references.dbsnp (bgzipped, with a .tbi).
 * No bed file option, like COSAP.
 */
process MUSE {
    tag "${meta.id}"
    container 'community.wave.seqera.io/library/muse_htslib:d887c99ba2fcfb8e'  // muse 2.1.2 (COSAP builds 2.0.1 from source, not on bioconda; same CLI), htslib 1.24 for bgzip/tabix
    cpus   { meta.cpus ?: params.defaults.cpus }
    memory { meta.memory ?: params.defaults.memory }
    publishDir "${params.outdir}/vcf/muse", mode: 'copy'

    input:
    tuple val(meta), path(bam_files)
    path fasta
    path ref_index
    path dbsnp

    output:
    tuple val(meta), path("${meta.id}.vcf.gz"), path("${meta.id}.vcf.gz.tbi")

    script:
    // Files come normal first, then tumor
    def bams = bam_files.findAll { it.name.endsWith('.bam') }
    def dbsnp_vcf = (dbsnp instanceof List ? dbsnp : [dbsnp]).find { it.name.endsWith('.vcf.gz') }
    """
    MuSE call -O ${meta.id} -f ${fasta} ${bams[1]} ${bams[0]} -n ${task.cpus}
    MuSE sump -I ${meta.id}.MuSE.txt -E -O ${meta.id}.vcf -D ${dbsnp_vcf} -n ${task.cpus}

    bgzip ${meta.id}.vcf
    tabix -p vcf ${meta.id}.vcf.gz
    """

    stub:
    """
    touch ${meta.id}.vcf.gz ${meta.id}.vcf.gz.tbi
    """
}
