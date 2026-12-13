import json

import pytest

from cosap_nx import (MDUP, Annotator, BamReader, CNVCaller, FastqReader, GeneFusionCaller, Mapper, MSICaller, Pipeline, QualityController,
                      Recalibrator, Trimmer, VariantCaller)

# build() only checks that input files exist, so empty placeholder files are enough.


@pytest.fixture
def files(tmp_path):
    names = ["ref.fasta", "ref.fasta.fai", "sample.bam", "sample.bam.bai", "sample_R1.fastq.gz", "sample_R2.fastq.gz",
             "dbsnp.vcf.gz", "dbsnp.vcf.gz.tbi", "regions.bed", "sites.list", "refFlat.txt", "access.bed", "genes.csv"]
    (tmp_path / "vep_cache").mkdir()
    for name in names:
        (tmp_path / name).touch()
    return {name: str(tmp_path / name) for name in names + ["vep_cache"]}


def fastqs(files):
    return [
        FastqReader(files["sample_R1.fastq.gz"], read=1),
        FastqReader(files["sample_R2.fastq.gz"], read=2),
    ]


def mapper(files, library="bwa", read_groups={"SM": "sample"}):
    return Mapper(library=library, input_step=fastqs(files), params={"read_groups": read_groups})


def build(files, tmp_path, *steps):
    pipeline = Pipeline(ref_fasta=files["ref.fasta"], known_sites=[files["dbsnp.vcf.gz"]])
    for step in steps:
        pipeline.add(step)
    path = pipeline.build(workdir=str(tmp_path / "work"))
    assert (tmp_path / "work" / "params.json").samefile(path)
    return json.load(open(path))


# The JSON format is the contract with nf/main.nf, so its shape is checked here.


def test_bam_caller(files, tmp_path):
    caller = VariantCaller(library="deepvariant", germline=BamReader(files["sample.bam"]))
    config = build(files, tmp_path, caller)

    assert config["inputs"] == {"sample": {"type": "bam", "bam": files["sample.bam"]}}
    assert config["variant_calling"]["sample_deepvariant"]["normal"] == "inputs/sample"


def test_mapper_feeds_callers(files, tmp_path):
    bwa = mapper(files)
    dv = VariantCaller(library="deepvariant", germline=bwa)
    hc = VariantCaller(library="haplotypecaller", germline=bwa)
    config = build(files, tmp_path, bwa, dv, hc)

    assert config["mapping"]["sample_bwa"]["input"] == "inputs/sample"
    assert config["variant_calling"]["sample_bwa_deepvariant"]["normal"] == "mapping/sample_bwa"
    assert config["variant_calling"]["sample_bwa_haplotypecaller"]["normal"] == "mapping/sample_bwa"


def test_upstream_steps_are_added(files, tmp_path):
    # Only the caller is added, the mapper comes with it
    caller = VariantCaller(library="deepvariant", germline=mapper(files))
    config = build(files, tmp_path, caller)

    assert "sample_bwa" in config["mapping"]


def test_matrix(files, tmp_path):
    steps = []
    for m in ["bwa", "bowtie2"]:
        mapped = mapper(files, library=m)
        steps += [VariantCaller(library=c, germline=mapped) for c in ["deepvariant", "haplotypecaller", "strelka"]]
    config = build(files, tmp_path, *steps)

    assert len(config["inputs"]) == 1
    assert len(config["mapping"]) == 2
    assert len(config["variant_calling"]) == 6


def test_somatic_preprocessing_chain(files, tmp_path):
    # Same shape as COSAP's examples/example_run.py
    def chain(sample):
        reads = [FastqReader(files["sample_R1.fastq.gz"], read=1, name=sample),
                 FastqReader(files["sample_R2.fastq.gz"], read=2, name=sample)]
        mapped = Mapper(library="bwa", input_step=Trimmer(input_step=reads), params={"read_groups": {"SM": sample}})
        return Recalibrator(input_step=MDUP(input_step=mapped))

    mutect = VariantCaller(library="mutect", germline=chain("normal"), tumor=chain("tumor"))
    config = build(files, tmp_path, mutect)

    assert config["trim"]["normal"]["library"] == "fastp"
    assert config["mapping"]["normal_bwa"]["input"] == "trim/normal"
    assert config["mdup"]["normal_bwa"] == {
        "input": "mapping/normal_bwa",
        "library": "markduplicates",
        "spark": True,
        "duplicate_handling_method": "delete",
    }
    assert config["calibrate"]["tumor_bwa"] == {"input": "mdup/tumor_bwa", "library": "bqsr"}
    assert config["variant_calling"]["normal_bwa_tumor_bwa_mutect"]["normal"] == "calibrate/normal_bwa"
    assert config["variant_calling"]["normal_bwa_tumor_bwa_mutect"]["tumor"] == "calibrate/tumor_bwa"


def test_mutect_tumor_only_with_bed(files, tmp_path):
    tumor = BamReader(files["sample.bam"], name="tumor")
    mutect = VariantCaller(library="mutect2", tumor=tumor, bed_file=files["regions.bed"])
    config = build(files, tmp_path, mutect)

    assert config["variant_calling"]["tumor_mutect2"] == {
        "tumor": "inputs/tumor",
        "library": "mutect2",
        "params": {},
        "bed_file": files["regions.bed"],
    }


def test_caller_missing_bed(files):
    with pytest.raises(FileNotFoundError):
        VariantCaller(library="mutect2", tumor=BamReader(files["sample.bam"]), bed_file="missing.bed")


def test_recalibrator(files, tmp_path):
    bqsr = Recalibrator(input_step=BamReader(files["sample.bam"]), bed_file=files["regions.bed"])
    config = build(files, tmp_path, bqsr)

    assert config["references"]["known_sites"] == [files["dbsnp.vcf.gz"]]
    assert config["calibrate"]["sample"] == {"input": "inputs/sample", "library": "bqsr", "bed_file": files["regions.bed"]}


def test_quality_controller(files, tmp_path):
    # Default name is the input's, as in COSAP; QC on the same input needs another name
    bwa = mapper(files)
    mosdepth = QualityController(library="mosdepth", input_step=bwa, bed_file=files["regions.bed"])
    qualimap = QualityController(library="Qualimap", input_step=MDUP(input_step=bwa), name="sample_qualimap")
    config = build(files, tmp_path, mosdepth, qualimap)

    assert config["quality_control"] == {
        "sample_bwa": {"input": "mapping/sample_bwa", "library": "mosdepth", "bed_file": files["regions.bed"]},
        "sample_qualimap": {"input": "mdup/sample_bwa", "library": "qualimap"},
    }
    assert "variant_calling" not in config


def test_quality_controller_needs_bam(files):
    with pytest.raises(TypeError, match="needs a BAM"):
        QualityController(library="mosdepth", input_step=fastqs(files))


def test_msi_caller(files, tmp_path):
    # Default name as in COSAP; the microsatellite list is Pipeline-level like dbsnp, main.nf checks it's there
    normal = BamReader(files["sample.bam"], name="normal")
    tumor = MDUP(input_step=BamReader(files["sample.bam"], name="tumor"))
    msi = MSICaller(library="MSIsensor", normal=normal, tumor=tumor)
    path = (Pipeline(ref_fasta=files["ref.fasta"]).set_msisensor_microsatellites(files["sites.list"]).add(msi)
            .build(workdir=str(tmp_path / "work")))
    config = json.load(open(path))

    assert config["msi"] == {"normal_tumor_msisensor": {"normal": "inputs/normal", "tumor": "mdup/tumor", "library": "msisensor"}}
    assert config["references"] == {"fasta": files["ref.fasta"], "msisensor_microsatellites": files["sites.list"]}
    assert "variant_calling" not in config


def test_msi_caller_needs_bams(files):
    with pytest.raises(TypeError, match="needs BAMs"):
        MSICaller(library="msisensor", normal=fastqs(files), tumor=BamReader(files["sample.bam"]))


def test_missing_microsatellites(files, tmp_path):
    msi = MSICaller(library="msisensor", normal=BamReader(files["sample.bam"], name="normal"),
                    tumor=BamReader(files["sample.bam"], name="tumor"))
    with pytest.raises(FileNotFoundError, match="Microsatellite list"):
        Pipeline(ref_fasta=files["ref.fasta"], msisensor_microsatellites="missing.list").add(msi).build(workdir=str(tmp_path / "work"))


def test_cnv_caller(files, tmp_path):
    # Default name as in COSAP; annotation and access are Pipeline-level like COSAP's LibraryPaths
    normal = BamReader(files["sample.bam"], name="normal")
    tumor = Recalibrator(input_step=BamReader(files["sample.bam"], name="tumor"))
    cnv = CNVCaller(library="CNVkit", normal=normal, tumor=tumor, bed_file=files["regions.bed"])
    path = (Pipeline(ref_fasta=files["ref.fasta"], known_sites=[files["dbsnp.vcf.gz"]],
                     cnvkit_annotation=files["refFlat.txt"])
            .set_cnvkit_access(files["access.bed"]).add(cnv).build(workdir=str(tmp_path / "work")))
    config = json.load(open(path))

    assert config["cnv"] == {"normal_tumor_cnvkit": {"normal": "inputs/normal", "tumor": "calibrate/tumor",
                                                      "library": "cnvkit", "bed_file": files["regions.bed"]}}
    assert config["references"]["cnvkit_annotation"] == files["refFlat.txt"]
    assert config["references"]["cnvkit_access"] == files["access.bed"]
    assert "variant_calling" not in config


def test_cnv_caller_needs_bams(files):
    with pytest.raises(TypeError, match="needs BAMs"):
        CNVCaller(library="cnvkit", normal=BamReader(files["sample.bam"]), tumor=VariantCaller(
            library="deepvariant", germline=BamReader(files["sample.bam"])))


def test_missing_cnvkit_files(files, tmp_path):
    cnv = CNVCaller(library="cnvkit", normal=BamReader(files["sample.bam"], name="normal"),
                    tumor=BamReader(files["sample.bam"], name="tumor"))
    with pytest.raises(FileNotFoundError, match="CNVkit access file"):
        (Pipeline(ref_fasta=files["ref.fasta"], cnvkit_annotation=files["refFlat.txt"], cnvkit_access="missing.bed")
         .add(cnv).build(workdir=str(tmp_path / "work")))
    with pytest.raises(FileNotFoundError, match="CNVkit annotation"):
        Pipeline(ref_fasta=files["ref.fasta"], cnvkit_annotation="missing.txt").add(cnv).build(workdir=str(tmp_path / "work"))


def test_gene_fusion_caller(files, tmp_path):
    # Reads the raw FASTQ pair, default name is the reads' name as in COSAP; the gene list is Pipeline-level
    reads = fastqs(files)
    fusion = GeneFusionCaller(library="GeneFuse", input_step=reads)
    path = (Pipeline(ref_fasta=files["ref.fasta"]).set_genefuse_cancer_gene_list(files["genes.csv"])
            .add(fusion).add(Mapper(library="bwa", input_step=reads, params={"read_groups": {"SM": "sample"}}))
            .build(workdir=str(tmp_path / "work")))
    config = json.load(open(path))

    assert config["genefusion"] == {"sample": {"input": "inputs/sample", "library": "genefuse"}}
    assert config["mapping"]["sample_bwa"]["input"] == "inputs/sample"
    assert config["references"] == {"fasta": files["ref.fasta"], "genefuse_cancer_gene_list": files["genes.csv"]}


def test_gene_fusion_caller_needs_fastqs(files):
    with pytest.raises(TypeError, match="needs a FASTQ pair"):
        GeneFusionCaller(library="genefuse", input_step=Trimmer(input_step=fastqs(files)))
    with pytest.raises(TypeError, match="needs a FASTQ pair"):
        GeneFusionCaller(library="genefuse", input_step=BamReader(files["sample.bam"]))
    with pytest.raises(ValueError, match="read=1"):
        GeneFusionCaller(library="genefuse", input_step=fastqs(files)[:1])


def test_missing_gene_fusion_list(files, tmp_path):
    fusion = GeneFusionCaller(library="genefuse", input_step=fastqs(files))
    with pytest.raises(FileNotFoundError, match="GeneFuse gene list"):
        (Pipeline(ref_fasta=files["ref.fasta"], genefuse_cancer_gene_list="missing.csv")
         .add(fusion).build(workdir=str(tmp_path / "work")))


def test_annotator(files, tmp_path):
    # COSAP's argument order (input_step first) and default name; the cache is Pipeline-level
    caller = VariantCaller(library="mutect2", germline=BamReader(files["sample.bam"], name="normal"),
                           tumor=BamReader(files["sample.bam"], name="tumor"))
    vep = Annotator("VEP", caller)
    path = (Pipeline(ref_fasta=files["ref.fasta"]).set_vep_cache(files["vep_cache"]).add(vep)
            .build(workdir=str(tmp_path / "work")))
    config = json.load(open(path))

    assert config["annotation"] == {"normal_tumor_mutect2_vep": {"input": "variant_calling/normal_tumor_mutect2", "library": "vep"}}
    assert config["variant_calling"]["normal_tumor_mutect2"]["tumor"] == "inputs/tumor"
    assert config["references"] == {"fasta": files["ref.fasta"], "vep_cache": files["vep_cache"]}


def test_annotator_needs_vcf(files):
    with pytest.raises(TypeError, match="needs a VCF"):
        Annotator(input_step=mapper(files), library="vep")
    with pytest.raises(ValueError, match="gVCF"):
        Annotator(input_step=VariantCaller(library="haplotypecaller", germline=mapper(files), gvcf=True), library="vep")


def test_missing_vep_cache(files, tmp_path):
    vep = Annotator(input_step=VariantCaller(library="deepvariant", germline=mapper(files)), library="vep")
    with pytest.raises(FileNotFoundError, match="VEP cache directory"):
        Pipeline(ref_fasta=files["ref.fasta"], vep_cache="missing").add(vep).build(workdir=str(tmp_path / "work"))
    # A file is not a cache directory
    with pytest.raises(FileNotFoundError, match="VEP cache directory"):
        Pipeline(ref_fasta=files["ref.fasta"], vep_cache=files["genes.csv"]).add(vep).build(workdir=str(tmp_path / "work"))


def test_recalibrator_needs_known_sites(files, tmp_path):
    bqsr = Recalibrator(input_step=BamReader(files["sample.bam"]))
    with pytest.raises(ValueError, match="known sites"):
        Pipeline(ref_fasta=files["ref.fasta"]).add(bqsr).build(workdir=str(tmp_path / "work"))


def test_missing_known_sites_index(files, tmp_path):
    (tmp_path / "dbsnp.vcf.gz.tbi").unlink()
    caller = VariantCaller(library="deepvariant", germline=BamReader(files["sample.bam"]))
    with pytest.raises(FileNotFoundError):
        build(files, tmp_path, caller)


def test_dbsnp(files, tmp_path):
    # Pipeline-level like known_sites; main.nf checks that a muse step has one
    caller = VariantCaller(library="muse", germline=BamReader(files["sample.bam"], name="normal"),
                           tumor=BamReader(files["sample.bam"], name="tumor"))
    path = Pipeline(ref_fasta=files["ref.fasta"]).set_dbsnp(files["dbsnp.vcf.gz"]).add(caller).build(workdir=str(tmp_path / "work"))

    assert json.load(open(path))["references"] == {"fasta": files["ref.fasta"], "dbsnp": files["dbsnp.vcf.gz"]}


def test_missing_dbsnp_index(files, tmp_path):
    (tmp_path / "dbsnp.vcf.gz.tbi").unlink()
    caller = VariantCaller(library="deepvariant", germline=BamReader(files["sample.bam"]))
    with pytest.raises(FileNotFoundError, match="dbSNP index"):
        Pipeline(ref_fasta=files["ref.fasta"], dbsnp=files["dbsnp.vcf.gz"]).add(caller).build(workdir=str(tmp_path / "work"))


def test_resources_are_defaults(files, tmp_path):
    caller = VariantCaller(library="deepvariant", germline=BamReader(files["sample.bam"]))
    path = Pipeline(ref_fasta=files["ref.fasta"]).add(caller).build(workdir=str(tmp_path / "work"), cpus=2, memory="4 GB")

    assert json.load(open(path))["defaults"] == {"cpus": 2, "memory": "4 GB"}


def test_same_name_twice(files, tmp_path):
    a = VariantCaller(library="deepvariant", germline=BamReader(files["sample.bam"]), name="calls")
    b = VariantCaller(library="haplotypecaller", germline=BamReader(files["sample.bam"]), name="calls")
    with pytest.raises(ValueError):
        build(files, tmp_path, a, b)


def test_caller_needs_input():
    with pytest.raises(ValueError):
        VariantCaller(library="deepvariant")


def test_mapper_needs_sample_name(files):
    with pytest.raises(ValueError):
        mapper(files, read_groups={"ID": "run1"})


def test_fastq_reads_must_be_1_and_2(files):
    reads = [
        FastqReader(files["sample_R1.fastq.gz"], read=1),
        FastqReader(files["sample_R2.fastq.gz"], read=1),
    ]
    with pytest.raises(ValueError):
        Mapper(library="bwa", input_step=reads, params={"read_groups": {"SM": "s"}})


def test_missing_fastq(tmp_path):
    with pytest.raises(FileNotFoundError):
        FastqReader(str(tmp_path / "nope_R1.fastq.gz"), read=1)


def test_missing_bam_index(files, tmp_path):
    (tmp_path / "sample.bam.bai").unlink()
    caller = VariantCaller(library="deepvariant", germline=BamReader(files["sample.bam"]))
    with pytest.raises(FileNotFoundError):
        build(files, tmp_path, caller)


def test_missing_reference_index(files, tmp_path):
    (tmp_path / "ref.fasta.fai").unlink()
    caller = VariantCaller(library="deepvariant", germline=BamReader(files["sample.bam"]))
    with pytest.raises(FileNotFoundError):
        build(files, tmp_path, caller)
