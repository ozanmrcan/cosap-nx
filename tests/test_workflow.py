import json
import shutil
import subprocess
from pathlib import Path

import pytest

from cosap_nx import MDUP, FastqReader, Mapper, Pipeline, Recalibrator, Trimmer, VariantCaller

# Runs nf/main.nf with -stub-run: no tools or containers, only checks that
# every step runs and gets the right inputs. Run with: pytest -m stub

MAIN_NF = Path(__file__).parent.parent / "nf" / "main.nf"

pytestmark = [
    pytest.mark.stub,
    pytest.mark.skipif(not shutil.which("nextflow"), reason="nextflow not found"),
]


def stub_run(pipeline, tmp_path, dbsnp=True):
    (tmp_path / "ref.fasta").touch()
    (tmp_path / "ref.fasta.fai").touch()
    (tmp_path / "sites.vcf.gz").touch()
    (tmp_path / "sites.vcf.gz.tbi").touch()
    pipeline.set_reference(str(tmp_path / "ref.fasta")).set_known_sites([str(tmp_path / "sites.vcf.gz")])
    if dbsnp:
        pipeline.set_dbsnp(str(tmp_path / "sites.vcf.gz"))
    params = pipeline.build(workdir=str(tmp_path / "work"), cpus=1, memory="1 GB")
    cmd = ["nextflow", "run", str(MAIN_NF), "-params-file", params, "-stub-run"]
    subprocess.run(cmd, cwd=tmp_path / "work", check=True, capture_output=True)
    return tmp_path / "work" / "results"


def reads(tmp_path, sample):
    for i in [1, 2]:
        (tmp_path / f"{sample}_R{i}.fastq.gz").touch()
    return [FastqReader(str(tmp_path / f"{sample}_R{i}.fastq.gz"), read=i) for i in [1, 2]]


def test_matrix(tmp_path):
    pipeline = Pipeline()
    for m in ["bwa", "bwa2", "bowtie2"]:
        mapped = Mapper(library=m, input_step=reads(tmp_path, "normal"), params={"read_groups": {"SM": "normal"}})
        for c in ["deepvariant", "haplotypecaller", "varscan_germline"]:
            pipeline.add(VariantCaller(library=c, germline=mapped))
    results = stub_run(pipeline, tmp_path)

    vcfs = sorted(p.name for p in results.rglob("*.vcf*") if not p.name.endswith(".tbi"))
    assert vcfs == [
        "normal_bowtie2_deepvariant.vcf.gz",
        "normal_bowtie2_haplotypecaller.vcf.gz",
        "normal_bowtie2_varscan_germline.vcf.gz",
        "normal_bwa2_deepvariant.vcf.gz",
        "normal_bwa2_haplotypecaller.vcf.gz",
        "normal_bwa2_varscan_germline.vcf.gz",
        "normal_bwa_deepvariant.vcf.gz",
        "normal_bwa_haplotypecaller.vcf.gz",
        "normal_bwa_varscan_germline.vcf.gz",
    ]

    # variants.json lists every call with its labels, at its published path
    entries = json.loads((results / "variants.json").read_text())
    assert sorted((e["mapper"], e["caller"]) for e in entries) == sorted(
        (m, c) for m in ["bwa", "bwa2", "bowtie2"] for c in ["deepvariant", "haplotypecaller", "varscan_germline"]
    )
    assert all(Path(e["path"]).exists() and e["sample"] == "normal" for e in entries)


def test_somatic_preprocessing_chain(tmp_path):
    def chain(sample):
        mapped = Mapper(library="bwa", input_step=Trimmer(input_step=reads(tmp_path, sample)),
                        params={"read_groups": {"SM": sample}})
        return Recalibrator(input_step=MDUP(input_step=mapped))

    normal, tumor = chain("normal"), chain("tumor")
    (tmp_path / "regions.bed").touch()
    pipeline = (
        Pipeline()
        .add(VariantCaller(library="mutect", germline=normal, tumor=tumor))
        .add(VariantCaller(library="mutect2", tumor=tumor))
        .add(VariantCaller(library="varscan", germline=normal, tumor=tumor))
        .add(VariantCaller(library="somaticsniper", germline=normal, tumor=tumor))
        .add(VariantCaller(library="strelka", germline=normal, tumor=tumor))
        .add(VariantCaller(library="vardict", germline=normal, tumor=tumor, bed_file=str(tmp_path / "regions.bed")))
        .add(VariantCaller(library="muse", germline=normal, tumor=tumor))
        .add(VariantCaller(library="octopus", germline=normal, tumor=tumor))
        .add(VariantCaller(library="varnet", germline=normal, tumor=tumor))
    )
    results = stub_run(pipeline, tmp_path)

    assert (results / "fastq" / "fastp" / "trimmed_normal_1.fastq.gz").exists()
    assert (results / "bam" / "mdup" / "mdup_normal_bwa.bam").exists()
    assert (results / "bam" / "calibrate" / "calibrated_normal_bwa.bam").exists()
    # mutect and mutect2 are the same tool, paired and tumor-only
    names = ["normal_bwa_tumor_bwa_mutect", "tumor_bwa_mutect2"]
    prefixes = ["", "unfiltered_", "snp_", "indel_", "other_variants_"]
    expected = {f"{p}{n}.vcf.gz" for n in names for p in prefixes} | {f"{n}.vcf.gz.tbi" for n in names}
    assert {p.name for p in (results / "vcf" / "mutect2").iterdir()} == expected
    name = "normal_bwa_tumor_bwa_varscan"
    assert {p.name for p in (results / "vcf" / "varscan").iterdir()} == {
        f"{name}.vcf.gz", f"{name}.vcf.gz.tbi", f"snp_{name}.vcf.gz", f"indel_{name}.vcf.gz"
    }
    assert (results / "vcf" / "somaticsniper" / "normal_bwa_tumor_bwa_somaticsniper.vcf.gz").exists()
    name = "normal_bwa_tumor_bwa_strelka"
    assert {p.name for p in (results / "vcf" / "strelka").iterdir()} == {
        f"{name}.vcf.gz", f"{name}.vcf.gz.tbi", f"snp_{name}.vcf.gz", f"indel_{name}.vcf.gz"
    }
    name = "normal_bwa_tumor_bwa_vardict"
    assert {p.name for p in (results / "vcf" / "vardict").iterdir()} == {
        f"{name}.vcf.gz", f"{name}.vcf.gz.tbi", f"all_{name}.vcf.gz"
    }
    assert {p.name for p in (results / "vcf" / "muse").iterdir()} == {
        "normal_bwa_tumor_bwa_muse.vcf.gz", "normal_bwa_tumor_bwa_muse.vcf.gz.tbi"
    }
    name = "normal_bwa_tumor_bwa_octopus"
    assert {p.name for p in (results / "vcf" / "octopus").iterdir()} == {
        f"{name}.vcf.gz", f"{name}.vcf.gz.tbi", f"all_{name}.vcf.gz"
    }
    # Only the main VCF goes to variants.json
    entries = json.loads((results / "variants.json").read_text())
    assert sorted((Path(e["path"]).name, e["sample"]) for e in entries) == [
        ("normal_bwa_tumor_bwa_muse.vcf.gz", "normal"),
        ("normal_bwa_tumor_bwa_mutect.vcf.gz", "normal"),
        ("normal_bwa_tumor_bwa_octopus.vcf.gz", "normal"),
        ("normal_bwa_tumor_bwa_somaticsniper.vcf.gz", "normal"),
        ("normal_bwa_tumor_bwa_strelka.vcf.gz", "normal"),
        ("normal_bwa_tumor_bwa_vardict.vcf.gz", "normal"),
        ("normal_bwa_tumor_bwa_varnet.vcf", "normal"),
        ("normal_bwa_tumor_bwa_varscan.vcf.gz", "normal"),
        ("tumor_bwa_mutect2.vcf.gz", "tumor"),
    ]
    # The placeholder writes "<tool> on: <input files>", normal first
    varnet = results / "variant_calling" / "normal_bwa_tumor_bwa_varnet.vcf"
    assert varnet.read_text().strip() == (
        "varnet on: calibrated_normal_bwa.bam calibrated_normal_bwa.bam.bai "
        "calibrated_tumor_bwa.bam calibrated_tumor_bwa.bam.bai"
    )


@pytest.mark.parametrize("library, tool", [("varscan", "VarScan somatic"), ("somaticsniper", "SomaticSniper"), ("strelka", "Strelka"),
                                            ("vardict", "VarDict"), ("muse", "MuSE"),
                                            ("octopus", "Octopus")])
def test_needs_normal(tmp_path, library, tool):
    # These compare tumor against normal, a tumor-only step stops before anything runs
    tumor = Mapper(library="bwa", input_step=reads(tmp_path, "tumor"), params={"read_groups": {"SM": "tumor"}})
    pipeline = Pipeline().add(VariantCaller(library=library, tumor=tumor))

    with pytest.raises(subprocess.CalledProcessError) as error:
        stub_run(pipeline, tmp_path)
    assert f"{tool} needs a normal (germline) and a tumor" in error.value.stdout.decode()
    assert not (tmp_path / "work" / "results" / "bam").exists()


def test_bed_file_not_supported(tmp_path):
    # A caller that would ignore bed_file stops before anything runs, instead of calling everywhere
    (tmp_path / "regions.bed").touch()
    sample = Mapper(library="bwa", input_step=reads(tmp_path, "sample"), params={"read_groups": {"SM": "sample"}})
    pipeline = Pipeline().add(VariantCaller(library="haplotypecaller", germline=sample, bed_file=str(tmp_path / "regions.bed")))

    with pytest.raises(subprocess.CalledProcessError) as error:
        stub_run(pipeline, tmp_path)
    assert "haplotypecaller does not support bed_file" in error.value.stdout.decode()
    assert not (tmp_path / "work" / "results" / "bam").exists()


def test_vardict_needs_bed(tmp_path):
    # VarDict only calls in a bed file's regions, like COSAP
    normal = Mapper(library="bwa", input_step=reads(tmp_path, "normal"), params={"read_groups": {"SM": "normal"}})
    tumor = Mapper(library="bwa", input_step=reads(tmp_path, "tumor"), params={"read_groups": {"SM": "tumor"}})
    pipeline = Pipeline().add(VariantCaller(library="vardict", germline=normal, tumor=tumor))

    with pytest.raises(subprocess.CalledProcessError) as error:
        stub_run(pipeline, tmp_path)
    assert "VarDict needs a bed_file" in error.value.stdout.decode()
    assert not (tmp_path / "work" / "results" / "bam").exists()


def test_muse_needs_dbsnp(tmp_path):
    # MuSE sump always gets COSAP's dbSNP, the pipeline has to set one
    normal = Mapper(library="bwa", input_step=reads(tmp_path, "normal"), params={"read_groups": {"SM": "normal"}})
    tumor = Mapper(library="bwa", input_step=reads(tmp_path, "tumor"), params={"read_groups": {"SM": "tumor"}})
    pipeline = Pipeline().add(VariantCaller(library="muse", germline=normal, tumor=tumor))

    with pytest.raises(subprocess.CalledProcessError) as error:
        stub_run(pipeline, tmp_path, dbsnp=False)
    assert "MuSE needs dbSNP" in error.value.stdout.decode()
    assert not (tmp_path / "work" / "results" / "bam").exists()
