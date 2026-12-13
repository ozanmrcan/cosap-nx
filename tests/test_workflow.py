import json
import shutil
import subprocess
from pathlib import Path

import pytest

from cosap_nx import (MDUP, Annotator, CNVCaller, FastqReader, GeneFusionCaller, Mapper, MSICaller, Pipeline, QualityController, Recalibrator,
                      Trimmer, VariantCaller)

# Runs nf/main.nf with -stub-run: no tools or containers, only checks that
# every step runs and gets the right inputs. Run with: pytest -m stub

MAIN_NF = Path(__file__).parent.parent / "nf" / "main.nf"

pytestmark = [
    pytest.mark.stub,
    pytest.mark.skipif(not shutil.which("nextflow"), reason="nextflow not found"),
]


def stub_run(pipeline, tmp_path, dbsnp=True, msisensor_microsatellites=True, cnvkit=True, genefuse=True, vep_cache=True):
    (tmp_path / "ref.fasta").touch()
    (tmp_path / "ref.fasta.fai").touch()
    (tmp_path / "sites.vcf.gz").touch()
    (tmp_path / "sites.vcf.gz.tbi").touch()
    (tmp_path / "microsatellites.list").touch()
    (tmp_path / "refFlat.txt").touch()
    (tmp_path / "access.bed").touch()
    (tmp_path / "genes.csv").touch()
    (tmp_path / "vep_cache").mkdir(exist_ok=True)
    pipeline.set_reference(str(tmp_path / "ref.fasta")).set_known_sites([str(tmp_path / "sites.vcf.gz")])
    if dbsnp:
        pipeline.set_dbsnp(str(tmp_path / "sites.vcf.gz"))
    if msisensor_microsatellites:
        pipeline.set_msisensor_microsatellites(str(tmp_path / "microsatellites.list"))
    if cnvkit:
        pipeline.set_cnvkit_annotation(str(tmp_path / "refFlat.txt")).set_cnvkit_access(str(tmp_path / "access.bed"))
    if genefuse:
        pipeline.set_genefuse_cancer_gene_list(str(tmp_path / "genes.csv"))
    if vep_cache:
        pipeline.set_vep_cache(str(tmp_path / "vep_cache"))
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
        .add(VariantCaller(library="manta", germline=normal, tumor=tumor, bed_file=str(tmp_path / "regions.bed")))
        .add(VariantCaller(library="manta", tumor=tumor))
        .add(VariantCaller(library="varnet", germline=normal, tumor=tumor))
        .add(QualityController(library="mosdepth", input_step=normal, bed_file=str(tmp_path / "regions.bed")))
        .add(QualityController(library="qualimap", input_step=tumor))
        .add(QualityController(library="bamstats", input_step=tumor, name="tumor_bamstats"))
        .add(MSICaller(library="msisensor", normal=normal, tumor=tumor))
        .add(CNVCaller(library="cnvkit", normal=normal, tumor=tumor))
        .add(CNVCaller(library="cnvkit", normal=normal, tumor=tumor, bed_file=str(tmp_path / "regions.bed"), name="targeted"))
        .add(GeneFusionCaller(library="genefuse", input_step=reads(tmp_path, "tumor")))
    )
    # VEP on two callers' VCFs, and the placeholder annotator on one
    calls = {s.name: s for s in pipeline.steps if isinstance(s, VariantCaller)}
    pipeline.add(Annotator("vep", calls["normal_bwa_tumor_bwa_mutect"]))
    pipeline.add(Annotator("vep", calls["normal_bwa_tumor_bwa_strelka"]))
    pipeline.add(Annotator("annovar", calls["normal_bwa_tumor_bwa_mutect"]))
    results = stub_run(pipeline, tmp_path)

    assert (results / "fastq" / "fastp" / "trimmed_normal_1.fastq.gz").exists()
    assert (results / "bam" / "mdup" / "mdup_normal_bwa.bam").exists()
    assert (results / "bam" / "calibrate" / "calibrated_normal_bwa.bam").exists()
    # QC reports, named after their input like in COSAP
    assert (results / "bamqc" / "mosdepth" / "normal_bwa.mosdepth.summary.txt").exists()
    assert (results / "bamqc" / "qualimap" / "tumor_bwa" / "genome_results.txt").exists()
    assert (results / "quality_control" / "tumor_bamstats.txt").read_text().strip() == (
        "bamstats on: calibrated_tumor_bwa.bam calibrated_tumor_bwa.bam.bai"
    )
    # MSI summary plus msisensor-pro's other files, named like COSAP's msi_<name>.txt
    name = "msi_normal_bwa_tumor_bwa_msisensor.txt"
    assert {p.name for p in (results / "msi" / "msisensor").iterdir()} == {
        name, f"{name}_all", f"{name}_dis", f"{name}_unstable"
    }
    # CNVkit gene metrics like COSAP's cnv_<name>.txt, batch's files in <name>/
    names = ["normal_bwa_tumor_bwa_cnvkit", "targeted"]
    assert {p.name for p in (results / "cnv" / "cnvkit").iterdir()} == {f"cnv_{n}.txt" for n in names} | set(names)
    assert (results / "cnv" / "cnvkit" / "targeted" / "reference.cnn").exists()
    # GeneFuse reports on the raw tumor reads, named like COSAP's gene_fusion_<name>.json
    assert {p.name for p in (results / "gene_fusion" / "genefuse").iterdir()} == {
        "gene_fusion_tumor.json", "gene_fusion_tumor.html"
    }
    # VEP tables named like COSAP's annotated_<name>.tsv, with VEP's stats page; the placeholder gets the caller's VCF + index
    names = ["normal_bwa_tumor_bwa_mutect_vep", "normal_bwa_tumor_bwa_strelka_vep"]
    assert {p.name for p in (results / "annotation" / "vep").iterdir()} == {
        f"annotated_{n}.tsv{ext}" for n in names for ext in ["", "_summary.html"]
    }
    assert (results / "annotation" / "normal_bwa_tumor_bwa_mutect_annovar.tsv").read_text().strip() == (
        "annovar on: normal_bwa_tumor_bwa_mutect.vcf.gz normal_bwa_tumor_bwa_mutect.vcf.gz.tbi"
    )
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
    # Manta paired (somaticSV) and tumor-only (tumorSV), diploidSV only with a normal
    names = ["normal_bwa_tumor_bwa_manta", "tumor_bwa_manta"]
    expected = {f"{p}{n}.vcf.gz{ext}" for n in names for p in ["", "candidateSV_", "candidateSmallIndels_"] for ext in ["", ".tbi"]}
    expected |= {"diploidSV_normal_bwa_tumor_bwa_manta.vcf.gz", "diploidSV_normal_bwa_tumor_bwa_manta.vcf.gz.tbi"}
    assert {p.name for p in (results / "vcf" / "manta").iterdir()} == expected
    # Only the main VCF goes to variants.json
    entries = json.loads((results / "variants.json").read_text())
    assert sorted((Path(e["path"]).name, e["sample"]) for e in entries) == [
        ("normal_bwa_tumor_bwa_manta.vcf.gz", "normal"),
        ("normal_bwa_tumor_bwa_muse.vcf.gz", "normal"),
        ("normal_bwa_tumor_bwa_mutect.vcf.gz", "normal"),
        ("normal_bwa_tumor_bwa_octopus.vcf.gz", "normal"),
        ("normal_bwa_tumor_bwa_somaticsniper.vcf.gz", "normal"),
        ("normal_bwa_tumor_bwa_strelka.vcf.gz", "normal"),
        ("normal_bwa_tumor_bwa_vardict.vcf.gz", "normal"),
        ("normal_bwa_tumor_bwa_varnet.vcf", "normal"),
        ("normal_bwa_tumor_bwa_varscan.vcf.gz", "normal"),
        ("tumor_bwa_manta.vcf.gz", "tumor"),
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


@pytest.mark.parametrize("stage, step, role, ref, message", [
    ("quality_control", "sample", "input", "inputs/sample", "'inputs/sample' is not a BAM"),
    ("variant_calling", "sample_bwa_deepvariant", "normal", "quality_control/sample_bwa", "is a QC step, nothing can read its output"),
    ("msi", "sample_bwa_tumor_bwa_msisensor", "tumor", "inputs/sample", "'inputs/sample' is not a BAM, MSI needs"),
    ("variant_calling", "sample_bwa_deepvariant", "normal", "msi/sample_bwa_tumor_bwa_msisensor", "is an MSI step, nothing can read"),
    ("msi", "sample_bwa_tumor_bwa_msisensor", "normal", None, "MSIsensor-pro needs a normal and a tumor"),
    ("cnv", "sample_bwa_tumor_bwa_cnvkit", "tumor", "inputs/sample", "'inputs/sample' is not a BAM, CNV needs"),
    ("cnv", "sample_bwa_tumor_bwa_cnvkit", "normal", "variant_calling/sample_bwa_deepvariant", "is not a BAM, CNV needs"),
    ("variant_calling", "sample_bwa_deepvariant", "normal", "cnv/sample_bwa_tumor_bwa_cnvkit", "is a CNV step, nothing can read"),
    ("cnv", "sample_bwa_tumor_bwa_cnvkit", "normal", None, "CNVkit needs a normal and a tumor"),
    ("genefusion", "sample", "input", "trim/tumor", "'trim/tumor' is not a FASTQ input, gene fusion needs the raw FASTQ pair"),
    ("genefusion", "sample", "input", "mapping/sample_bwa", "'mapping/sample_bwa' is not a FASTQ input"),
    ("variant_calling", "sample_bwa_deepvariant", "normal", "genefusion/sample", "is a gene fusion step, nothing can read"),
    ("annotation", "sample_bwa_deepvariant_vep", "input", "mapping/sample_bwa", "is not a VCF, annotation needs a variant_calling step"),
    ("annotation", "sample_bwa_deepvariant_vep", "input", "inputs/sample", "is not a VCF, annotation needs"),
    ("annotation", "sample_bwa_deepvariant_vep", "input", "quality_control/sample", "is a QC step, nothing can read"),
    ("variant_calling", "sample_bwa_deepvariant", "normal", "annotation/sample_bwa_deepvariant_vep", "is an annotation step, nothing can read"),
    ("variant_calling", "sample_bwa_deepvariant", "gvcf", True, "writes a gVCF, annotation needs a VCF"),
])
def test_report_graph_checks(tmp_path, stage, step, role, ref, message):
    # The API can't build these, a hand-written params.json can
    sample = Mapper(library="bwa", input_step=reads(tmp_path, "sample"), params={"read_groups": {"SM": "sample"}})
    tumor = Mapper(library="bwa", input_step=reads(tmp_path, "tumor"), params={"read_groups": {"SM": "tumor"}})
    pipeline = (
        Pipeline()
        .add(QualityController(library="mosdepth", input_step=sample))
        .add(VariantCaller(library="deepvariant", germline=sample))
        .add(QualityController(library="qualimap", input_step=sample, name="sample"))
        .add(MSICaller(library="msisensor", normal=sample, tumor=tumor))
        .add(CNVCaller(library="cnvkit", normal=sample, tumor=tumor))
        .add(GeneFusionCaller(library="genefuse", input_step=reads(tmp_path, "sample")))
        .add(Trimmer(input_step=reads(tmp_path, "tumor")))
    )
    pipeline.add(Annotator("vep", next(s for s in pipeline.steps if isinstance(s, VariantCaller))))
    for f in ["ref.fasta", "ref.fasta.fai", "microsatellites.list", "refFlat.txt", "access.bed", "genes.csv"]:
        (tmp_path / f).touch()
    (tmp_path / "vep_cache").mkdir()
    pipeline.set_vep_cache(str(tmp_path / "vep_cache"))
    pipeline.set_reference(str(tmp_path / "ref.fasta")).set_msisensor_microsatellites(str(tmp_path / "microsatellites.list"))
    pipeline.set_cnvkit_annotation(str(tmp_path / "refFlat.txt")).set_cnvkit_access(str(tmp_path / "access.bed"))
    pipeline.set_genefuse_cancer_gene_list(str(tmp_path / "genes.csv"))
    params = Path(pipeline.build(workdir=str(tmp_path / "work")))
    config = json.loads(params.read_text())
    config[stage][step][role] = ref
    params.write_text(json.dumps(config))

    cmd = ["nextflow", "run", str(MAIN_NF), "-params-file", str(params), "-stub-run"]
    run = subprocess.run(cmd, cwd=tmp_path / "work", capture_output=True, text=True)
    assert run.returncode != 0
    assert message in run.stdout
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


def test_manta_needs_tumor(tmp_path):
    # COSAP's Manta reads the tumor only, a germline-only step stops before anything runs
    normal = Mapper(library="bwa", input_step=reads(tmp_path, "normal"), params={"read_groups": {"SM": "normal"}})
    pipeline = Pipeline().add(VariantCaller(library="manta", germline=normal))

    with pytest.raises(subprocess.CalledProcessError) as error:
        stub_run(pipeline, tmp_path)
    assert "Manta needs a tumor" in error.value.stdout.decode()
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


def test_msisensor_needs_microsatellites(tmp_path):
    # Like dbSNP for MuSE, the microsatellite list is set on the pipeline
    normal = Mapper(library="bwa", input_step=reads(tmp_path, "normal"), params={"read_groups": {"SM": "normal"}})
    tumor = Mapper(library="bwa", input_step=reads(tmp_path, "tumor"), params={"read_groups": {"SM": "tumor"}})
    pipeline = Pipeline().add(MSICaller(library="msisensor", normal=normal, tumor=tumor))

    with pytest.raises(subprocess.CalledProcessError) as error:
        stub_run(pipeline, tmp_path, msisensor_microsatellites=False)
    assert "MSIsensor-pro needs a microsatellite list" in error.value.stdout.decode()
    assert not (tmp_path / "work" / "results" / "bam").exists()


@pytest.mark.parametrize("missing", ["annotation", "access"])
def test_cnvkit_needs_references(tmp_path, missing):
    # The refFlat annotation and the access file are set on the pipeline, like COSAP's LibraryPaths
    normal = Mapper(library="bwa", input_step=reads(tmp_path, "normal"), params={"read_groups": {"SM": "normal"}})
    tumor = Mapper(library="bwa", input_step=reads(tmp_path, "tumor"), params={"read_groups": {"SM": "tumor"}})
    pipeline = Pipeline().add(CNVCaller(library="cnvkit", normal=normal, tumor=tumor))
    (tmp_path / "other.bed").touch()
    if missing == "annotation":
        pipeline.set_cnvkit_access(str(tmp_path / "other.bed"))
    else:
        pipeline.set_cnvkit_annotation(str(tmp_path / "other.bed"))

    with pytest.raises(subprocess.CalledProcessError) as error:
        stub_run(pipeline, tmp_path, cnvkit=False)
    assert "CNVkit needs an annotation and an access file" in error.value.stdout.decode()
    assert not (tmp_path / "work" / "results" / "bam").exists()


def test_genefuse_needs_gene_list(tmp_path):
    # Like COSAP's LibraryPaths.GENEFUSE_CANCER_GENE_LIST, the gene list is set on the pipeline
    pipeline = Pipeline().add(GeneFusionCaller(library="genefuse", input_step=reads(tmp_path, "tumor")))

    with pytest.raises(subprocess.CalledProcessError) as error:
        stub_run(pipeline, tmp_path, genefuse=False)
    assert "GeneFuse needs a gene list" in error.value.stdout.decode()
    assert not (tmp_path / "work" / "results" / "gene_fusion").exists()


def test_vep_needs_cache(tmp_path):
    # Like COSAP's LibraryPaths.ENSEMBL_VEP, the cache directory is set on the pipeline
    sample = Mapper(library="bwa", input_step=reads(tmp_path, "sample"), params={"read_groups": {"SM": "sample"}})
    pipeline = Pipeline().add(Annotator("vep", VariantCaller(library="deepvariant", germline=sample)))

    with pytest.raises(subprocess.CalledProcessError) as error:
        stub_run(pipeline, tmp_path, vep_cache=False)
    assert "VEP needs a cache directory" in error.value.stdout.decode()
    assert not (tmp_path / "work" / "results" / "bam").exists()
