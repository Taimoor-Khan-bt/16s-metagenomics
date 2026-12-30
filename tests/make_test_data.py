#!/usr/bin/env python3
"""Simulate a small paired-end 16S V4 study with a known answer.

Takes real 16S sequences (the reference FASTA shipped with PICRUSt2), cuts out the
V4 region and writes 2 x 6 samples. The first N_UP taxa are 8x more abundant in
group Case. Sex and Age have no effect. Deterministic; needs only the stdlib.

Usage: python tests/make_test_data.py <reference.fna> <out_dir>
"""
import gzip
import random
import re
import sys
from pathlib import Path

N_TAXA, N_UP, READS, READ_LEN = 60, 10, 6000, 200
FWD = re.compile("GTG[CT]CAGC[AC]GCCGCGGTAA")
REV = re.compile("ATTAGA[AT]ACCC[CGT][ACGT]GTAGTCC")
COMP = str.maketrans("ACGT", "TGCA")


def fasta(path):
    name, seq = None, []
    for line in open(path):
        if line.startswith(">"):
            if name:
                yield name, "".join(seq)
            name, seq = line[1:].split()[0], []
        else:
            seq.append(line.strip().replace("-", "").replace(".", "").upper())
    yield name, "".join(seq)


def read(seq, rng):
    """Add errors that agree with the reported quality, which falls along the read."""
    bases, quals = [], []
    for i, base in enumerate(seq[:READ_LEN]):
        q = max(12, min(38, int(rng.gauss(37 - 8 * (i / READ_LEN) ** 2, 2))))
        if rng.random() < 10 ** (-q / 10):
            base = rng.choice([b for b in "ACGT" if b != base])
        bases.append(base)
        quals.append(chr(q + 33))
    return "".join(bases), "".join(quals)


def main():
    ref, out = sys.argv[1], Path(sys.argv[2])
    out.mkdir(parents=True, exist_ok=True)
    rng = random.Random(16)
    amplicons = {}
    for name, seq in fasta(ref):
        f = FWD.search(seq)
        r = REV.search(seq, f.end()) if f else None
        if r and 240 <= r.start() - f.end() <= 265 and not set(seq[f.end():r.start()]) - set("ACGT"):
            amplicons.setdefault(seq[f.end():r.start()], name)
    chosen = rng.sample(sorted(amplicons), N_TAXA)
    base = [rng.lognormvariate(0, 0.8) for _ in chosen]

    with open(out / "truth.tsv", "w") as fh:
        fh.write("name\tup_in_case\tsequence\n")
        for i, seq in enumerate(chosen):
            fh.write(f"{amplicons[seq]}\t{int(i < N_UP)}\t{seq}\n")
    samples = open(out / "samples.tsv", "w")
    metadata = open(out / "metadata.tsv", "w")
    samples.write("sample_id\tr1\tr2\n")
    metadata.write("#SampleID\tGroup\tSex\tAge\n#q2:types\tcategorical\tcategorical\tnumeric\n")
    for n in range(12):
        sid, group = f"S{n + 1:02d}", "Control" if n < 6 else "Case"
        weights = [w * rng.lognormvariate(0, 0.3) * (8 if group == "Case" and i < N_UP else 1)
                   for i, w in enumerate(base)]
        r1, r2 = out / f"{sid}_R1.fastq.gz", out / f"{sid}_R2.fastq.gz"
        with gzip.open(r1, "wt") as f1, gzip.open(r2, "wt") as f2:
            for k, seq in enumerate(rng.choices(chosen, weights, k=READS)):
                for handle, s in ((f1, seq), (f2, seq.translate(COMP)[::-1])):
                    bases, quals = read(s, rng)
                    handle.write(f"@{sid}:{k}\n{bases}\n+\n{quals}\n")
        samples.write(f"{sid}\t{r1}\t{r2}\n")
        metadata.write(f"{sid}\t{group}\t{'Male' if n % 2 else 'Female'}\t{rng.randint(24, 60)}\n")


if __name__ == "__main__":
    main()
