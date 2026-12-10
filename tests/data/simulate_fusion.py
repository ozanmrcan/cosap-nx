"""
Simulates a small paired-end FASTQ pair with one known gene fusion, for the GeneFuse test.

The fusion is genomic: chr17 up to the end of CLTC intron 31 is joined to chr17 from
RARA intron 2 on (both genes are + strand and in GeneFuse's cancer.hg38.csv), so the
fused transcript is CLTC exons 1-31 + RARA exons 3-9. Reads spanning the junction are
mixed with random background reads from the rest of chr17. Fixed seed, so the output
is the same every time.

    python simulate_fusion.py <chr17 GRCh38 fasta> <out_dir>

Writes <out_dir>/fusion_R1.fastq.gz and fusion_R2.fastq.gz.
"""

import gzip
import os
import random
import sys

CHROM = "chr17"
# Last base kept from CLTC, first base kept from RARA (1-based, GRCh38)
CLTC_BREAK = 59692000
RARA_BREAK = 40340001
FLANK = 700            # bases taken on each side of the junction
FUSION_PAIRS = 400
BACKGROUND_PAIRS = 3000
READ_LEN = 150
ERROR_RATE = 0.002
SEED = 17

COMP = str.maketrans("ACGTN", "TGCAN")


def read_region(fasta, start, end):
    """chr17 bases start..end (1-based, inclusive), using the .fai offsets."""
    with open(fasta + ".fai") as fai:
        for line in fai:
            name, length, offset, line_bases, line_bytes = line.split("\t")[:5]
            if name == CHROM:
                length, offset, line_bases, line_bytes = map(int, (length, offset, line_bases, line_bytes))
                break
        else:
            raise ValueError(f"{CHROM} not in {fasta}")
    first = offset + (start - 1) // line_bases * line_bytes + (start - 1) % line_bases
    last = offset + (end - 1) // line_bases * line_bytes + (end - 1) % line_bases
    with open(fasta) as f:
        f.seek(first)
        return f.read(last - first + 1).replace("\n", "").upper(), length


def revcomp(seq):
    return seq.translate(COMP)[::-1]


def add_errors(rng, seq):
    bases = list(seq)
    for i in range(len(bases)):
        if rng.random() < ERROR_RATE:
            bases[i] = rng.choice([b for b in "ACGT" if b != bases[i]])
    return "".join(bases)


def pair(rng, template):
    """One read pair from a random fragment of template, random orientation."""
    frag_len = rng.randint(250, 400)
    start = rng.randint(0, len(template) - frag_len)
    frag = template[start:start + frag_len]
    if rng.random() < 0.5:
        frag = revcomp(frag)
    return add_errors(rng, frag[:READ_LEN]), add_errors(rng, revcomp(frag)[:READ_LEN])


def main(fasta, out_dir):
    rng = random.Random(SEED)
    left, chrom_len = read_region(fasta, CLTC_BREAK - FLANK + 1, CLTC_BREAK)
    right, _ = read_region(fasta, RARA_BREAK, RARA_BREAK + FLANK - 1)
    fused = left + right

    pairs = [pair(rng, fused) for _ in range(FUSION_PAIRS)]
    while len(pairs) < FUSION_PAIRS + BACKGROUND_PAIRS:
        start = rng.randint(1, chrom_len - 1000)
        region, _ = read_region(fasta, start, start + 999)
        if region.count("N") == 0:
            pairs.append(pair(rng, region))
    rng.shuffle(pairs)

    os.makedirs(out_dir, exist_ok=True)
    for idx in (0, 1):
        path = os.path.join(out_dir, f"fusion_R{idx + 1}.fastq.gz")
        # mtime=0 keeps the gzip bytes the same between runs
        with gzip.GzipFile(path, "wb", mtime=0) as f:
            for n, reads in enumerate(pairs):
                seq = reads[idx]
                f.write(f"@sim_{n}/{idx + 1}\n{seq}\n+\n{'I' * len(seq)}\n".encode())


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
