#!/usr/bin/env python3
"""Tumor/normal BAMs → somatic VCF with GATK Mutect2 (SEQC2 HCC1395 pair, chr17 slice)."""

from cosap_nx import BamReader, VariantCaller, Pipeline, PipelineRunner

DATA = "/home/ozan/grad_project/data"
TUMOR_BAM = f"{DATA}/bam/seqc2/WGS_FD_T_1.chr17_79_81mb.bam"
NORMAL_BAM = f"{DATA}/bam/seqc2/WGS_FD_N_1.chr17_79_81mb.bam"
REF_PATH = f"{DATA}/refs/Homo_sapiens_assembly38.chr17.fasta"
WORKDIR = "./workdir_mutect2"


def main():
    normal = BamReader(filename=NORMAL_BAM, name="seqc2_normal")
    tumor = BamReader(filename=TUMOR_BAM, name="seqc2_tumor")

    # The normal's sample name is read from its BAM, or give it as params={"germline_sample_name": ...}
    caller = VariantCaller(library="mutect2", germline=normal, tumor=tumor)

    pipeline = Pipeline(ref_fasta=REF_PATH)
    pipeline.add(caller)

    config_path = pipeline.build(workdir=WORKDIR, cpus=4, memory="8 GB")

    runner = PipelineRunner()
    output_dir = runner.run_pipeline(config_path)

    print(f"\nDone. Output: {WORKDIR}/results/vcf/mutect2/seqc2_normal_seqc2_tumor_mutect2.vcf.gz")


if __name__ == "__main__":
    main()
