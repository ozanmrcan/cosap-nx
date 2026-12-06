/*
 * VarScan somatic calling (COSAP's varscan / varscan2), same commands as COSAP's
 * VarScanVariantCaller: samtools mpileup of normal + tumor piped into varscan somatic,
 * then varscan processSomatic on the SNP and the indel output. Needs a normal.
 *
 * Main output (<name>.vcf.gz): the SNP and indel calls processSomatic marks Somatic.
 * COSAP's step output is varscan somatic's raw SNP file instead, which has every
 * germline, LOH and somatic site, all with FILTER PASS.
 * Also published: the raw SNP and indel files and every processSomatic split.
 */
process VARSCAN {
    tag "${meta.id}"
    container 'community.wave.seqera.io/library/samtools_varscan:f78699f5c0e18820'  // samtools 1.16.1, varscan 2.4.4 (COSAP's versions)
    cpus   { meta.cpus ?: params.defaults.cpus }
    memory { meta.memory ?: params.defaults.memory }
    publishDir "${params.outdir}/vcf/varscan", mode: 'copy'

    input:
    tuple val(meta), path(bam_files), path(bed)
    path fasta
    path ref_index

    output:
    tuple val(meta), path("${meta.id}.vcf.gz"), path("${meta.id}.vcf.gz.tbi"), emit: vcf
    path "{snp,indel}_${meta.id}*.vcf.gz{,.tbi}", emit: other

    script:
    // Files come normal first, then tumor
    def bams = bam_files.findAll { it.name.endsWith('.bam') }
    def positions = bed ? "--positions ${bed}" : ''
    """
    samtools mpileup -B -q 1 -f ${fasta} ${positions} ${bams[0]} ${bams[1]} \\
        | varscan somatic \\
            --output-snp snp_${meta.id}.vcf \\
            --output-indel indel_${meta.id}.vcf \\
            --mpileup 1 \\
            --min-coverage-normal 8 \\
            --min-coverage-tumor 6 \\
            --min-var-freq 0.10 \\
            --min-freq-for-hom 0.75 \\
            --normal-purity 1.0 \\
            --tumor-purity 1.00 \\
            --p-value 0.99 \\
            --somatic-p-value 0.05 \\
            --strand-filter 0 \\
            --output-vcf 1

    # Splits each file into .Somatic, .Germline, .LOH and their high-confidence (.hc) subsets
    for vcf in snp_${meta.id}.vcf indel_${meta.id}.vcf; do
        varscan processSomatic \$vcf \\
            --min-tumor-freq 0.1 \\
            --max-normal-freq 0.05 \\
            --p-value 0.07
    done

    # Somatic SNPs + indels in one file, sorted in reference order
    grep '^#' snp_${meta.id}.Somatic.vcf > ${meta.id}.vcf
    cat snp_${meta.id}.Somatic.vcf indel_${meta.id}.Somatic.vcf \\
        | grep -v '^#' \\
        | awk 'NR == FNR { order[\$1] = NR; next } { print order[\$1] "\\t" \$0 }' ${fasta}.fai - \\
        | sort -k1,1n -k3,3n \\
        | cut -f 2- \\
        >> ${meta.id}.vcf

    # VarScan writes no ##contig lines, bcftools can only read these after tabix
    for vcf in *.vcf; do
        bgzip \$vcf
        tabix -p vcf \$vcf.gz
    done
    """

    stub:
    """
    touch ${meta.id}.vcf.gz ${meta.id}.vcf.gz.tbi snp_${meta.id}.vcf.gz indel_${meta.id}.vcf.gz
    """
}
