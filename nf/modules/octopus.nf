/*
 * Octopus somatic calling (COSAP's octopus), same command as COSAP's OctopusVariantCaller:
 * octopus on normal + tumor with --normal-sample. Needs a normal. No bed file option, like COSAP.
 *
 * Main output (<name>.vcf.gz): the records Octopus flags SOMATIC (INFO), with their FILTER.
 * COSAP's step output is Octopus's whole file, which also has the germline calls, most
 * with FILTER PASS.
 * Also published: that whole file (all_).
 */
process OCTOPUS {
    tag "${meta.id}"
    container 'quay.io/biocontainers/octopus:0.7.4--ha3c1580_2'  // octopus 0.7.4 (COSAP doesn't install or pin it; latest on bioconda), htslib for the sample name and bgzip/tabix
    cpus   { meta.cpus ?: params.defaults.cpus }
    memory { meta.memory ?: params.defaults.memory }
    publishDir "${params.outdir}/vcf/octopus", mode: 'copy'

    input:
    tuple val(meta), path(bam_files)
    path fasta
    path ref_index

    output:
    tuple val(meta), path("${meta.id}.vcf.gz"), path("${meta.id}.vcf.gz.tbi"), emit: vcf
    path "all_${meta.id}.vcf.gz{,.tbi}", emit: other

    script:
    // Files come normal first, then tumor
    def bams = bam_files.findAll { it.name.endsWith('.bam') }
    // --normal-sample takes the normal's SM. COSAP uses params.germline_sample_name, otherwise read it from the BAM
    def normal_name = meta.params.germline_sample_name ?:
        "\$(htsfile -h -c ${bams[0]} | awk -F '\\t' '/^@RG/ && !name { for (i = 2; i <= NF; i++) if (\$i ~ /^SM:/) name = substr(\$i, 4) } END { print name }')"
    """
    NORMAL="${normal_name}"

    octopus \\
        -R ${fasta} \\
        -I ${bams[0]} ${bams[1]} \\
        --normal-sample "\$NORMAL" \\
        -o all_${meta.id}.vcf \\
        --threads ${task.cpus}

    # Somatic calls only
    awk -F '\\t' '/^#/ || \$8 ~ /(^|;)SOMATIC(;|\$)/' all_${meta.id}.vcf > ${meta.id}.vcf

    for vcf in all_${meta.id}.vcf ${meta.id}.vcf; do
        bgzip \$vcf
        tabix -p vcf \$vcf.gz
    done
    """

    stub:
    """
    touch ${meta.id}.vcf.gz ${meta.id}.vcf.gz.tbi all_${meta.id}.vcf.gz
    """
}
