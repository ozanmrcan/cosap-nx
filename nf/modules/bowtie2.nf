/*
 * Bowtie2 alignment, sorted and indexed with samtools
 */
process BOWTIE2 {
    tag "${meta.id}"
    container 'community.wave.seqera.io/library/bowtie2_samtools:2ce91d0e6b685b6f'  // bowtie2 2.5.1, samtools 1.16.1 (COSAP's versions)
    cpus   { meta.cpus ?: params.defaults.cpus }
    memory { meta.memory ?: params.defaults.memory }
    publishDir "${params.outdir}/bam/bowtie2", mode: 'copy'

    input:
    tuple val(meta), path(reads)
    path fasta
    path ref_index

    output:
    tuple val(meta), path("${meta.id}.bam"), path("${meta.id}.bam.bai")

    script:
    // Same read group as the BWA module, bowtie2 takes the ID and each field as separate flags
    def rg = [ID: meta.sample, SM: meta.sample, PL: 'ILLUMINA', LB: meta.sample] + (meta.params.read_groups ?: [:])
    def rg_args = "--rg-id ${rg.ID} " + rg.findAll { k, v -> k != 'ID' }.collect { k, v -> "--rg ${k}:${v}" }.join(' ')
    // Index built with bowtie2-build <ref> <ref>, so it sits next to the fasta like the bwa index
    """
    bowtie2 -p ${task.cpus} -x ${fasta} -1 ${reads[0]} -2 ${reads[1]} ${rg_args} | \\
        samtools sort -@ ${task.cpus} -o ${meta.id}.bam -
    samtools index ${meta.id}.bam
    """

    stub:
    """
    touch ${meta.id}.bam ${meta.id}.bam.bai
    """
}
