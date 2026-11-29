/*
 * GATK Mutect2 somatic calling, same commands as COSAP's Mutect2VariantCaller:
 * Mutect2 on tumor (+ normal), FilterMutectCalls, then SelectVariants splits the
 * passing calls into SNPs, indels and other variants.
 * Without a normal it runs tumor-only. With a bed file, Mutect2 runs only on those regions.
 */
process MUTECT2 {
    tag "${meta.id}"
    container 'broadinstitute/gatk:4.5.0.0'
    cpus   { meta.cpus ?: params.defaults.cpus }
    memory { meta.memory ?: params.defaults.memory }
    publishDir "${params.outdir}/vcf/mutect2", mode: 'copy'

    input:
    tuple val(meta), path(bam_files), path(bed)
    path fasta
    path ref_index

    output:
    tuple val(meta), path("${meta.id}.vcf.gz"), path("${meta.id}.vcf.gz.tbi"), emit: vcf
    path "{unfiltered,snp,indel,other_variants}_${meta.id}.vcf.gz{,.tbi,.stats}", emit: other

    script:
    // Files come normal first, then tumor
    def bams = bam_files.findAll { it.name.endsWith('.bam') }
    def tumor = bams[-1]
    def normal = meta.normal ? bams[0] : null
    // -normal takes the normal's SM. COSAP uses params.germline_sample_name, otherwise read it from the BAM
    def normal_name = meta.params.germline_sample_name ?: '$(cat normal_name.txt)'
    def get_name = normal && !meta.params.germline_sample_name ? "gatk GetSampleName -I ${normal} -O normal_name.txt" : ''
    def intervals = bed ? "--intervals ${bed}" : ''
    def unfiltered = "unfiltered_${meta.id}.vcf.gz"
    """
    # GATK expects ref.dict next to ref.fasta, link it if only ref.fasta.dict exists
    DICT=\$(basename ${fasta} .fasta).dict
    [ -e \$DICT ] || ln -s ${fasta}.dict \$DICT

    ${get_name}

    gatk Mutect2 \\
        -R ${fasta} \\
        -I ${tumor} \\
        ${normal ? "-I ${normal} -normal \"${normal_name}\"" : ''} \\
        -O ${unfiltered} \\
        ${intervals} \\
        --native-pair-hmm-threads ${task.cpus}

    gatk FilterMutectCalls \\
        -R ${fasta} \\
        -V ${unfiltered} \\
        -O ${meta.id}.vcf.gz

    gatk SelectVariants -R ${fasta} -V ${meta.id}.vcf.gz --exclude-filtered \\
        --select-type-to-include SNP -O snp_${meta.id}.vcf.gz
    gatk SelectVariants -R ${fasta} -V ${meta.id}.vcf.gz --exclude-filtered \\
        --select-type-to-include INDEL -O indel_${meta.id}.vcf.gz
    gatk SelectVariants -R ${fasta} -V ${meta.id}.vcf.gz --exclude-filtered \\
        --select-type-to-exclude SNP --select-type-to-exclude INDEL -O other_variants_${meta.id}.vcf.gz
    """

    stub:
    """
    touch ${meta.id}.vcf.gz ${meta.id}.vcf.gz.tbi unfiltered_${meta.id}.vcf.gz
    touch snp_${meta.id}.vcf.gz indel_${meta.id}.vcf.gz other_variants_${meta.id}.vcf.gz
    """
}
