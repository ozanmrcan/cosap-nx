/*
 * Strelka2 somatic calling (COSAP's strelka), same commands as COSAP's
 * StrelkaVariantCaller: configureStrelkaSomaticWorkflow.py on tumor + normal, then
 * runWorkflow.py in local mode. Needs a normal. No bed file option, no Manta
 * candidate indels, like COSAP.
 *
 * Main output (<name>.vcf.gz): Strelka's somatic SNVs and indels in one file.
 * COSAP's step output is the SNVs only, with the indels in a separate file.
 * Also published: the SNV and indel files as Strelka writes them (snp_, indel_).
 */
process STRELKA {
    tag "${meta.id}"
    container 'community.wave.seqera.io/library/strelka_bcftools:067f89921f9411d2'  // strelka 2.9.10 build h9ee0642_1 (same version as COSAP's image; build hdfd78af_2 segfaults), bcftools 1.16 (COSAP's version)
    cpus   { meta.cpus ?: params.defaults.cpus }
    memory { meta.memory ?: params.defaults.memory }
    publishDir "${params.outdir}/vcf/strelka", mode: 'copy'

    input:
    tuple val(meta), path(bam_files)
    path fasta
    path ref_index

    output:
    tuple val(meta), path("${meta.id}.vcf.gz"), path("${meta.id}.vcf.gz.tbi"), emit: vcf
    path "{snp,indel}_${meta.id}.vcf.gz{,.tbi}", emit: other

    script:
    // Files come normal first, then tumor
    def bams = bam_files.findAll { it.name.endsWith('.bam') }
    """
    configureStrelkaSomaticWorkflow.py \\
        --tumorBam=${bams[1]} \\
        --normalBam=${bams[0]} \\
        --referenceFasta=${fasta} \\
        --runDir=strelka_run

    strelka_run/runWorkflow.py -m local -j ${task.cpus}

    mv strelka_run/results/variants/somatic.snvs.vcf.gz snp_${meta.id}.vcf.gz
    mv strelka_run/results/variants/somatic.snvs.vcf.gz.tbi snp_${meta.id}.vcf.gz.tbi
    mv strelka_run/results/variants/somatic.indels.vcf.gz indel_${meta.id}.vcf.gz
    mv strelka_run/results/variants/somatic.indels.vcf.gz.tbi indel_${meta.id}.vcf.gz.tbi

    # SNVs + indels in one file, in reference order
    bcftools concat -a snp_${meta.id}.vcf.gz indel_${meta.id}.vcf.gz -Oz -o ${meta.id}.vcf.gz
    tabix -p vcf ${meta.id}.vcf.gz
    """

    stub:
    """
    touch ${meta.id}.vcf.gz ${meta.id}.vcf.gz.tbi snp_${meta.id}.vcf.gz indel_${meta.id}.vcf.gz
    """
}
