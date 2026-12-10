import json
import re
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

from cosap_nx import FastqReader, GeneFusionCaller, Pipeline, PipelineRunner

# GeneFuse on simulated reads with one known fusion. Run with: pytest -m slow
#
# tests/data/simulate_fusion.py joins chr17 up to CLTC intron 31 (59,692,000) to chr17 from
# RARA intron 2 (40,340,001) on, and writes 400 read pairs across the junction plus 3000
# background pairs from the rest of chr17. Both genes are in GeneFuse's cancer.hg38.csv
# (COSAP's genefuse_cancer.hg38.csv).

INPUTS = Path(__file__).parent.parent.parent / "data"
REF = INPUTS / "refs" / "Homo_sapiens_assembly38.chr17.fasta"
GENE_LIST = INPUTS / "refs" / "genefuse" / "cancer.hg38.csv"
SIMULATOR = Path(__file__).parent / "data" / "simulate_fusion.py"

pytestmark = [
    pytest.mark.slow,
    pytest.mark.skipif(not REF.exists(), reason=f"chr17 reference not found in {INPUTS}"),
    pytest.mark.skipif(not GENE_LIST.exists(), reason="GeneFuse gene list not found"),
    pytest.mark.skipif(not shutil.which("docker"), reason="docker not found"),
    pytest.mark.skipif(not shutil.which("nextflow"), reason="nextflow not found"),
]


@pytest.fixture(scope="module")
def results(tmp_path_factory):
    workdir = tmp_path_factory.mktemp("work")
    subprocess.run([sys.executable, str(SIMULATOR), str(REF), str(workdir / "fastq")], check=True)
    reads = [FastqReader(str(workdir / "fastq" / f"fusion_R{i}.fastq.gz"), read=i, name="sim") for i in [1, 2]]

    pipeline = (
        Pipeline(ref_fasta=str(REF), genefuse_cancer_gene_list=str(GENE_LIST))
        .add(GeneFusionCaller(library="genefuse", input_step=reads))
    )
    params = pipeline.build(workdir=str(workdir), cpus=4, memory="4 GB")
    return PipelineRunner().run_pipeline(params, resume=False)


def test_genefuse_finds_fusion(results):
    out = results / "gene_fusion" / "genefuse"
    assert (out / "gene_fusion_sim.html").exists()
    report = json.loads((out / "gene_fusion_sim.json").read_text())

    # Exactly the simulated fusion, nothing from the background reads
    assert len(report["fusions"]) == 1
    title, fusion = next(iter(report["fusions"].items()))
    left, right = fusion["left"], fusion["right"]
    assert left["gene_name"].startswith("CLTC_") and right["gene_name"].startswith("RARA_")
    assert (left["exon_or_intron"], left["exon_or_intron_id"]) == ("intron", 31)
    assert (right["exon_or_intron"], right["exon_or_intron_id"]) == ("intron", 2)
    # GeneFuse reports 0-based positions: last CLTC base and first RARA base
    assert left["gene_chr"] == right["gene_chr"] == "chr17"
    assert abs(left["position"] - (59692000 - 1)) <= 5
    assert abs(right["position"] - (40340001 - 1)) <= 5

    # Supporting reads: 59 total, 45-46 unique (the unique count moves by one between runs with 4 threads)
    total, unique = map(int, re.search(r"total: (\d+), unique:(\d+)", title).groups())
    assert total >= 55 and 40 <= unique <= total
