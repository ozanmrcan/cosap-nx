/*
 * VarDict somatic calling (COSAP's vardict / vardictjava), same commands as COSAP's
 * VarDictVariantCaller: vardict-java on tumor + normal in the bed's regions, piped into
 * testsomatic.R and var2vcf_paired.pl. Needs a normal and a bed file.
 *
 * Main output (<name>.vcf.gz): the records VarDict marks StrongSomatic or LikelySomatic
 * (INFO STATUS), with their FILTER. COSAP's step output is var2vcf's whole file, which
 * also has every germline and LOH site, most with FILTER PASS.
 * Also published: that whole file (all_).
 */
process VARDICT {
    tag "${meta.id}"
    container 'community.wave.seqera.io/library/vardict-java_samtools:c6afdd75b6b8b0e2'  // vardict-java 1.8.3 (COSAP's version), samtools 1.16.1 for the sample names and bgzip/tabix
    cpus   { meta.cpus ?: params.defaults.cpus }
    memory { meta.memory ?: params.defaults.memory }
    publishDir "${params.outdir}/vcf/vardict", mode: 'copy'

    input:
    tuple val(meta), path(bam_files), path(bed)
    path fasta
    path ref_index

    output:
    tuple val(meta), path("${meta.id}.vcf.gz"), path("${meta.id}.vcf.gz.tbi"), emit: vcf
    path "all_${meta.id}.vcf.gz{,.tbi}", emit: other

    script:
    // Files come normal first, then tumor
    def bams = bam_files.findAll { it.name.endsWith('.bam') }
    // COSAP uses params.tumor_sample_name / germline_sample_name, otherwise read the SM from the BAM
    def tumor_name = meta.params.tumor_sample_name ?: "\$(samtools samples ${bams[1]} | awk 'NR == 1 { print \$1 }')"
    def normal_name = meta.params.germline_sample_name ?: "\$(samtools samples ${bams[0]} | awk 'NR == 1 { print \$1 }')"
    """
    TUMOR="${tumor_name}"
    NORMAL="${normal_name}"

    vardict-java \\
        -G ${fasta} \\
        -f 0.01 \\
        -N "\$TUMOR" \\
        -b "${bams[1]}|${bams[0]}" \\
        -Q 1 \\
        -c 1 \\
        -S 2 \\
        -E 3 \\
        -g 4 \\
        ${bed} \\
        -th ${task.cpus} \\
        | testsomatic.R \\
        | var2vcf_paired.pl -N "\$TUMOR|\$NORMAL" -f 0.01 \\
        > raw.vcf

    # Sorted in reference order (VarDict goes region by region, in the bed's order)
    grep '^#' raw.vcf > all_${meta.id}.vcf
    awk 'NR == FNR { order[\$1] = NR; next } !/^#/ { print order[\$1] "\\t" \$0 }' ${fasta}.fai raw.vcf \\
        | sort -k1,1n -k3,3n \\
        | cut -f 2- \\
        >> all_${meta.id}.vcf

    # Somatic calls only
    awk '/^#/ || /STATUS=(Strong|Likely)Somatic;/' all_${meta.id}.vcf > ${meta.id}.vcf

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
