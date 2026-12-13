"""
COSAP-like API for building pipelines.

Steps point at the step(s) they read from (input_step, germline, tumor), the
same way as in COSAP. Pipeline.build() walks this graph and writes a params.json
where every stage lists its steps by name, and every step names its inputs as
"stage/name". The Nextflow workflow in nf/ runs that file.
"""

import json
import os
import re
from dataclasses import dataclass, field
from datetime import datetime
from importlib.metadata import version
from pathlib import Path
from typing import Any, ClassVar, Dict, List, Optional, Union

# Fixed stage order, same as the workflow
STAGES = ["trim", "mapping", "mdup", "calibrate", "quality_control", "variant_calling", "msi", "cnv", "genefusion", "annotation"]


@dataclass
class FastqReader:
    """
    One FASTQ file. For paired-end reads, create two (read=1 and read=2) with the same name.
    """

    filename: str
    read: int
    name: Optional[str] = None
    platform: str = "ILLUMINA"

    def __post_init__(self):
        self.filename = os.path.abspath(os.path.normpath(self.filename))

        if not os.path.isfile(self.filename):
            raise FileNotFoundError(f"FASTQ file not found: {self.filename}")

        # Sample name from filename if not given: sample_R1.fastq.gz -> sample
        if self.name is None:
            basename = os.path.basename(self.filename)
            self.name = re.sub(r'[._][Rr]?[12]\.f(ast)?q(\.gz)?$', '', basename)

        if self.read not in [1, 2]:
            raise ValueError(f"Read number must be 1 or 2, got: {self.read}")


@dataclass
class BamReader:
    """
    An aligned BAM file (needs a .bai next to it).
    """

    filename: str
    name: Optional[str] = None

    def __post_init__(self):
        self.filename = os.path.abspath(os.path.normpath(self.filename))

        if self.name is None:
            self.name = Path(self.filename).stem

    def validate(self) -> None:
        if not os.path.isfile(self.filename):
            raise FileNotFoundError(f"BAM file not found: {self.filename}")

        bai_path1 = f"{self.filename}.bai"
        bai_path2 = re.sub(r"\.bam$", ".bai", self.filename)
        if not os.path.isfile(bai_path1) and not os.path.isfile(bai_path2):
            raise FileNotFoundError(
                f"BAM index not found. Expected: {bai_path1} or {bai_path2}"
            )


def _reads_name(reads: List[FastqReader]) -> str:
    """Name of a FASTQ pair: the shared sample name, or the names joined."""
    names = list(dict.fromkeys(r.name for r in reads))
    return "-".join(names)


def _check_reads(reads: List[FastqReader]) -> None:
    if not isinstance(reads, list) or not all(isinstance(r, FastqReader) for r in reads):
        raise TypeError("Expected a list of FastqReader")
    if sorted(r.read for r in reads) != [1, 2]:
        raise ValueError("Paired-end input needs one FastqReader with read=1 and one with read=2")


@dataclass
class Trimmer:
    """
    Read trimming (fastp). Input is a FASTQ pair.
    """

    input_step: List[FastqReader]
    name: Optional[str] = None

    STAGE: ClassVar[str] = "trim"

    def __post_init__(self):
        _check_reads(self.input_step)
        if self.name is None:
            self.name = _reads_name(self.input_step)

    def _inputs(self) -> Dict[str, Any]:
        return {"input": self.input_step}

    def _config(self) -> Dict[str, Any]:
        # COSAP only has fastp, so it's not an option
        return {"library": "fastp"}


@dataclass
class Mapper:
    """
    Read alignment. Input is a FASTQ pair or a Trimmer.
    params must have read_groups with at least SM, like in COSAP.
    """

    library: str
    input_step: Union[List[FastqReader], Trimmer]
    params: Dict[str, Any] = field(default_factory=dict)
    name: Optional[str] = None

    STAGE: ClassVar[str] = "mapping"

    def __post_init__(self):
        self.library = self.library.lower()

        if isinstance(self.input_step, Trimmer):
            input_name = self.input_step.name
        else:
            _check_reads(self.input_step)
            input_name = _reads_name(self.input_step)

        if self.name is None:
            self.name = f"{input_name}_{self.library}"

        if "SM" not in self.params.get("read_groups", {}):
            raise ValueError("Please specify a sample name (SM) in params['read_groups'].")

    def _inputs(self) -> Dict[str, Any]:
        return {"input": self.input_step}

    def _config(self) -> Dict[str, Any]:
        return {"library": self.library, "params": self.params}


@dataclass
class MDUP:
    """
    Duplicate marking. spark=True uses GATK MarkDuplicatesSpark, False uses Picard.
    duplicate_handling_method="delete" removes duplicates (COSAP's default),
    anything else only flags them.
    """

    input_step: Union[Mapper, BamReader]
    name: Optional[str] = None
    spark: bool = True
    duplicate_handling_method: str = "delete"

    STAGE: ClassVar[str] = "mdup"

    def __post_init__(self):
        if self.name is None:
            self.name = self.input_step.name

    def _inputs(self) -> Dict[str, Any]:
        return {"input": self.input_step}

    def _config(self) -> Dict[str, Any]:
        # Picard or Spark is chosen by spark, not by library (same as COSAP)
        return {
            "library": "markduplicates",
            "spark": self.spark,
            "duplicate_handling_method": self.duplicate_handling_method,
        }


@dataclass
class Recalibrator:
    """
    Base quality score recalibration (GATK BaseRecalibrator + ApplyBQSR).
    Known sites come from the Pipeline. With bed_file, both run only on those regions.
    """

    input_step: Union[MDUP, Mapper, BamReader]
    name: Optional[str] = None
    bed_file: Optional[str] = None

    STAGE: ClassVar[str] = "calibrate"

    def __post_init__(self):
        if self.name is None:
            self.name = self.input_step.name

        if self.bed_file is not None:
            self.bed_file = os.path.abspath(os.path.normpath(self.bed_file))
            if not os.path.isfile(self.bed_file):
                raise FileNotFoundError(f"BED file not found: {self.bed_file}")

    def _inputs(self) -> Dict[str, Any]:
        return {"input": self.input_step}

    def _config(self) -> Dict[str, Any]:
        # COSAP only has GATK BQSR, so it's not an option
        config = {"library": "bqsr"}
        if self.bed_file is not None:
            config["bed_file"] = self.bed_file
        return config


@dataclass
class QualityController:
    """
    BAM quality control: "mosdepth" (coverage) or "qualimap" (bamqc report).
    Input is a BAM-producing step or a BamReader. With bed_file, mosdepth also reports
    coverage per region and qualimap the reads inside the regions. Nothing reads its output.
    Default name is the input's name, as in COSAP, so a second QC on the same input needs a name.
    """

    library: str
    input_step: Union[Mapper, MDUP, Recalibrator, BamReader]
    bed_file: Optional[str] = None
    name: Optional[str] = None

    STAGE: ClassVar[str] = "quality_control"

    def __post_init__(self):
        self.library = self.library.lower()

        if not isinstance(self.input_step, (Mapper, MDUP, Recalibrator, BamReader)):
            raise TypeError("QualityController needs a BAM: a Mapper, MDUP, Recalibrator or BamReader")

        if self.name is None:
            self.name = self.input_step.name

        if self.bed_file is not None:
            self.bed_file = os.path.abspath(os.path.normpath(self.bed_file))
            if not os.path.isfile(self.bed_file):
                raise FileNotFoundError(f"BED file not found: {self.bed_file}")

    def _inputs(self) -> Dict[str, Any]:
        return {"input": self.input_step}

    def _config(self) -> Dict[str, Any]:
        config = {"library": self.library}
        if self.bed_file is not None:
            config["bed_file"] = self.bed_file
        return config


@dataclass
class VariantCaller:
    """
    Variant calling. germline is the normal sample, tumor the tumor sample
    (germline callers only use germline). Each is a BAM-producing step or a BamReader.
    With bed_file, Mutect2, VarScan somatic, VarDict and Manta only call in those regions
    (VarDict needs one). The workflow refuses bed_file for the other callers instead of ignoring it.
    """

    library: str
    germline: Optional[Union[Mapper, MDUP, Recalibrator, BamReader]] = None
    tumor: Optional[Union[Mapper, MDUP, Recalibrator, BamReader]] = None
    params: Dict[str, Any] = field(default_factory=dict)
    name: Optional[str] = None
    gvcf: bool = False
    bed_file: Optional[str] = None

    STAGE: ClassVar[str] = "variant_calling"

    def __post_init__(self):
        self.library = self.library.lower()

        if self.germline is None and self.tumor is None:
            raise ValueError("VariantCaller needs a germline and/or tumor input.")

        if self.name is None:
            names = [s.name for s in (self.germline, self.tumor) if s is not None]
            self.name = "_".join(names + [self.library])

        if self.bed_file is not None:
            self.bed_file = os.path.abspath(os.path.normpath(self.bed_file))
            if not os.path.isfile(self.bed_file):
                raise FileNotFoundError(f"BED file not found: {self.bed_file}")

    def _inputs(self) -> Dict[str, Any]:
        inputs = {"normal": self.germline, "tumor": self.tumor}
        return {role: step for role, step in inputs.items() if step is not None}

    def _config(self) -> Dict[str, Any]:
        config = {"library": self.library, "params": self.params}
        if self.gvcf:
            config["gvcf"] = True
        if self.bed_file is not None:
            config["bed_file"] = self.bed_file
        return config


@dataclass
class MSICaller:
    """
    Microsatellite instability: "msisensor" (MSIsensor-pro, COSAP's name for it).
    normal and tumor are BAM-producing steps or BamReaders, both are needed.
    Needs the microsatellite list on the Pipeline. Nothing reads its output.
    Default name is "<normal>_<tumor>_<library>", as in COSAP.
    """

    library: str
    normal: Union[Mapper, MDUP, Recalibrator, BamReader]
    tumor: Union[Mapper, MDUP, Recalibrator, BamReader]
    name: Optional[str] = None

    STAGE: ClassVar[str] = "msi"

    def __post_init__(self):
        self.library = self.library.lower()

        for step in (self.normal, self.tumor):
            if not isinstance(step, (Mapper, MDUP, Recalibrator, BamReader)):
                raise TypeError("MSICaller needs BAMs: a Mapper, MDUP, Recalibrator or BamReader as normal and tumor")

        if self.name is None:
            self.name = f"{self.normal.name}_{self.tumor.name}_{self.library}"

    def _inputs(self) -> Dict[str, Any]:
        return {"normal": self.normal, "tumor": self.tumor}

    def _config(self) -> Dict[str, Any]:
        return {"library": self.library}


@dataclass
class CNVCaller:
    """
    Copy number variation: "cnvkit" (CNVkit batch + genemetrics).
    normal and tumor are BAM-producing steps or BamReaders, both are needed.
    With bed_file, CNVkit uses it as the targets (hybrid capture), without it it runs in WGS mode.
    Needs the CNVkit annotation (refFlat) and access file on the Pipeline. Nothing reads its output.
    Default name is "<normal>_<tumor>_<library>", as in COSAP.
    """

    library: str
    normal: Union[Mapper, MDUP, Recalibrator, BamReader]
    tumor: Union[Mapper, MDUP, Recalibrator, BamReader]
    name: Optional[str] = None
    bed_file: Optional[str] = None

    STAGE: ClassVar[str] = "cnv"

    def __post_init__(self):
        self.library = self.library.lower()

        for step in (self.normal, self.tumor):
            if not isinstance(step, (Mapper, MDUP, Recalibrator, BamReader)):
                raise TypeError("CNVCaller needs BAMs: a Mapper, MDUP, Recalibrator or BamReader as normal and tumor")

        if self.name is None:
            self.name = f"{self.normal.name}_{self.tumor.name}_{self.library}"

        if self.bed_file is not None:
            self.bed_file = os.path.abspath(os.path.normpath(self.bed_file))
            if not os.path.isfile(self.bed_file):
                raise FileNotFoundError(f"BED file not found: {self.bed_file}")

    def _inputs(self) -> Dict[str, Any]:
        return {"normal": self.normal, "tumor": self.tumor}

    def _config(self) -> Dict[str, Any]:
        config = {"library": self.library}
        if self.bed_file is not None:
            config["bed_file"] = self.bed_file
        return config


@dataclass
class GeneFusionCaller:
    """
    Gene fusions: "genefuse" (GeneFuse). Input is a FASTQ pair (two FastqReaders), as in
    COSAP, which runs it on the raw reads. Needs the GeneFuse gene list on the Pipeline.
    Nothing reads its output. Default name is the reads' name, as in COSAP.
    """

    library: str
    input_step: List[FastqReader]
    name: Optional[str] = None

    STAGE: ClassVar[str] = "genefusion"

    def __post_init__(self):
        self.library = self.library.lower()

        if not isinstance(self.input_step, list):
            raise TypeError("GeneFusionCaller needs a FASTQ pair: a list of two FastqReaders")
        _check_reads(self.input_step)

        if self.name is None:
            self.name = _reads_name(self.input_step)

    def _inputs(self) -> Dict[str, Any]:
        return {"input": self.input_step}

    def _config(self) -> Dict[str, Any]:
        return {"library": self.library}


@dataclass
class Annotator:
    """
    Variant annotation: "vep" (Ensembl VEP, tab-separated output). Input is a VariantCaller,
    as in COSAP (but library first, like the other steps). Needs the VEP cache on the Pipeline.
    Nothing reads its output. Default name is "<input>_<library>", as in COSAP.
    sample_name is accepted like COSAP's, but VEP doesn't use it (COSAP only uses it for ANNOVAR).
    A gVCF step is refused, its reference blocks aren't variants.
    """

    library: str
    input_step: VariantCaller
    sample_name: Optional[str] = None
    name: Optional[str] = None

    STAGE: ClassVar[str] = "annotation"

    def __post_init__(self):
        self.library = self.library.lower()

        if not isinstance(self.input_step, VariantCaller):
            raise TypeError("Annotator needs a VCF: a VariantCaller as input_step")
        if self.input_step.gvcf:
            raise ValueError("Annotator can't read a gVCF, use a VariantCaller with gvcf=False")

        if self.name is None:
            self.name = f"{self.input_step.name}_{self.library}"

    def _inputs(self) -> Dict[str, Any]:
        return {"input": self.input_step}

    def _config(self) -> Dict[str, Any]:
        return {"library": self.library}


Step = Union[Trimmer, Mapper, MDUP, Recalibrator, QualityController, VariantCaller, MSICaller, CNVCaller, GeneFusionCaller, Annotator]


@dataclass
class Pipeline:
    """
    Collects pipeline steps and writes params.json.

    Usage:
        mapper = Mapper(library="bwa", input_step=reads, params={"read_groups": {"SM": "normal"}})
        dv = VariantCaller(library="deepvariant", germline=mapper)
        hc = VariantCaller(library="haplotypecaller", germline=mapper)

        config_path = Pipeline(ref_fasta="ref.fasta").add(mapper).add(dv).add(hc).build(workdir="work")

    Steps that feed an added step are included automatically.
    known_sites are the VCFs for BQSR (e.g. dbSNP, Mills, 1000G), each with a .tbi or .idx.
    dbsnp is the bgzipped dbSNP VCF (with a .tbi) for MuSE, like COSAP's LibraryPaths.DBSNP.
    microsatellites is the site list for MSIsensor-pro (from msisensor-pro scan on the reference),
    like COSAP's LibraryPaths.MSISENSOR_MICROSATELLITES.
    cnvkit_annotation (a refFlat file) and cnvkit_access (from cnvkit.py access) are for CNVkit,
    like COSAP's LibraryPaths.CNVKIT_ANNOTATION and CNVKIT_ACCESS.
    genefuse_cancer_gene_list is the gene list for GeneFuse (e.g. GeneFuse's genes/cancer.hg38.csv),
    like COSAP's LibraryPaths.GENEFUSE_CANCER_GENE_LIST.
    vep_cache is the VEP cache directory (the one holding homo_sapiens/<version>_<assembly>/),
    like COSAP's LibraryPaths.ENSEMBL_VEP.
    """

    ref_fasta: Optional[str] = None
    known_sites: List[str] = field(default_factory=list)
    dbsnp: Optional[str] = None
    msisensor_microsatellites: Optional[str] = None
    cnvkit_annotation: Optional[str] = None
    cnvkit_access: Optional[str] = None
    genefuse_cancer_gene_list: Optional[str] = None
    vep_cache: Optional[str] = None
    steps: List[Step] = field(default_factory=list)

    def add(self, step: Step) -> "Pipeline":
        if not hasattr(step, "STAGE"):
            raise TypeError(f"Not a pipeline step: {type(step).__name__}")
        self.steps.append(step)
        return self

    def set_reference(self, ref_fasta: str) -> "Pipeline":
        self.ref_fasta = ref_fasta
        return self

    def set_known_sites(self, known_sites: List[str]) -> "Pipeline":
        self.known_sites = known_sites
        return self

    def set_dbsnp(self, dbsnp: str) -> "Pipeline":
        self.dbsnp = dbsnp
        return self

    def set_msisensor_microsatellites(self, microsatellites: str) -> "Pipeline":
        self.msisensor_microsatellites = microsatellites
        return self

    def set_cnvkit_annotation(self, cnvkit_annotation: str) -> "Pipeline":
        self.cnvkit_annotation = cnvkit_annotation
        return self

    def set_cnvkit_access(self, cnvkit_access: str) -> "Pipeline":
        self.cnvkit_access = cnvkit_access
        return self

    def set_genefuse_cancer_gene_list(self, genefuse_cancer_gene_list: str) -> "Pipeline":
        self.genefuse_cancer_gene_list = genefuse_cancer_gene_list
        return self

    def set_vep_cache(self, vep_cache: str) -> "Pipeline":
        self.vep_cache = vep_cache
        return self

    def build(self, workdir: str, cpus: int = 4, memory: str = "8 GB") -> str:
        """
        Write <workdir>/params.json and return its path.

        cpus and memory are the defaults for every step.
        """
        if not self.steps:
            raise ValueError("Pipeline has no steps. Use pipeline.add(step).")

        if self.ref_fasta is None:
            raise ValueError(
                "Reference genome not set. Use Pipeline(ref_fasta=path) or pipeline.set_reference(path)."
            )

        ref_fasta = os.path.abspath(os.path.normpath(self.ref_fasta))
        for path in [ref_fasta, f"{ref_fasta}.fai"]:
            if not os.path.isfile(path):
                raise FileNotFoundError(f"Reference file not found: {path}")

        known_sites = [os.path.abspath(os.path.normpath(p)) for p in self.known_sites]
        for path in known_sites:
            if not os.path.isfile(path):
                raise FileNotFoundError(f"Known sites file not found: {path}")
            if not any(os.path.isfile(path + ext) for ext in [".tbi", ".idx"]):
                raise FileNotFoundError(f"Known sites index not found. Expected: {path}.tbi or {path}.idx")

        dbsnp = os.path.abspath(os.path.normpath(self.dbsnp)) if self.dbsnp else None
        if dbsnp:
            if not os.path.isfile(dbsnp):
                raise FileNotFoundError(f"dbSNP file not found: {dbsnp}")
            if not os.path.isfile(dbsnp + ".tbi"):
                raise FileNotFoundError(f"dbSNP index not found. Expected: {dbsnp}.tbi")

        microsatellites = os.path.abspath(os.path.normpath(self.msisensor_microsatellites)) if self.msisensor_microsatellites else None
        if microsatellites and not os.path.isfile(microsatellites):
            raise FileNotFoundError(f"Microsatellite list not found: {microsatellites}")

        cnvkit_refs = {}
        for key, label in [("cnvkit_annotation", "CNVkit annotation"), ("cnvkit_access", "CNVkit access file")]:
            path = getattr(self, key)
            if path:
                path = os.path.abspath(os.path.normpath(path))
                if not os.path.isfile(path):
                    raise FileNotFoundError(f"{label} not found: {path}")
                cnvkit_refs[key] = path

        gene_list = self.genefuse_cancer_gene_list
        gene_list = os.path.abspath(os.path.normpath(gene_list)) if gene_list else None
        if gene_list and not os.path.isfile(gene_list):
            raise FileNotFoundError(f"GeneFuse gene list not found: {gene_list}")

        vep_cache = os.path.abspath(os.path.normpath(self.vep_cache)) if self.vep_cache else None
        if vep_cache and not os.path.isdir(vep_cache):
            raise FileNotFoundError(f"VEP cache directory not found: {vep_cache}")

        workdir = os.path.abspath(workdir)
        outdir = os.path.join(workdir, "results")

        inputs: Dict[str, Dict] = {}
        stages: Dict[str, Dict] = {stage: {} for stage in STAGES}

        for step in self.steps:
            self._add_to_config(step, inputs, stages)

        if stages["calibrate"] and not known_sites:
            raise ValueError(
                "Recalibrator needs known sites. Use Pipeline(known_sites=[...]) or pipeline.set_known_sites([...])."
            )

        references = {"fasta": ref_fasta}
        if known_sites:
            references["known_sites"] = known_sites
        if dbsnp:
            references["dbsnp"] = dbsnp
        if microsatellites:
            references["msisensor_microsatellites"] = microsatellites
        references.update(cnvkit_refs)
        if gene_list:
            references["genefuse_cancer_gene_list"] = gene_list
        if vep_cache:
            references["vep_cache"] = vep_cache

        config = {
            "version": version("cosap-nx"),
            "created": datetime.now().strftime(r"%Y-%m-%d--%H-%M-%S"),
            "outdir": outdir,
            "defaults": {"cpus": cpus, "memory": memory},
            "references": references,
            "inputs": inputs,
        }
        config.update({stage: steps for stage, steps in stages.items() if steps})

        os.makedirs(outdir, exist_ok=True)
        config_path = os.path.join(workdir, "params.json")
        with open(config_path, "w") as f:
            json.dump(config, f, indent=2)

        print(f"Pipeline config written to: {config_path}")
        return config_path

    def _add_to_config(self, step, inputs: Dict, stages: Dict) -> str:
        """Adds a step (and everything it reads from) to the config. Returns its "stage/name"."""
        if isinstance(step, list):
            _check_reads(step)
            reads = {r.read: r.filename for r in step}
            name = _reads_name(step)
            _put(inputs, name, {"type": "fastq", "r1": reads[1], "r2": reads[2]}, "inputs")
            return f"inputs/{name}"

        if isinstance(step, BamReader):
            step.validate()
            _put(inputs, step.name, {"type": "bam", "bam": step.filename}, "inputs")
            return f"inputs/{step.name}"

        entry = {role: self._add_to_config(s, inputs, stages) for role, s in step._inputs().items()}
        entry.update(step._config())
        _put(stages[step.STAGE], step.name, entry, step.STAGE)
        return f"{step.STAGE}/{step.name}"


def _put(section: Dict, name: str, entry: Dict, stage: str) -> None:
    """Adds an entry, two different steps with the same name in a stage is an error."""
    if name in section and section[name] != entry:
        raise ValueError(
            f"Two different steps are named '{name}' in {stage}. Give one of them another name."
        )
    section[name] = entry
