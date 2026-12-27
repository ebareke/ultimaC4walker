#!/usr/bin/env python3
"""Synthetic data for tests/test_real_tools.sh. Usage: make_test_data.py DIR

A 400-kb nuclear contig, a second 100-kb contig and a 5-kb chrM, with known
enriched windows. Every library has a fixed composition, so the expected counts
at each pipeline step can be stated exactly. Standard library only, fixed seed.
"""
import gzip
import json
import os
import random
import sys

random.seed(7)
OUT = sys.argv[1]
os.makedirs(OUT, exist_ok=True)
GENOME = {n: "".join(random.choice("ACGT") for _ in range(size))
          for n, size in (("chr1", 400000), ("chr2", 100000), ("chrM", 5000))}
PEAKS = [("chr1", s, s + 400) for s in range(20000, 380000, 20000)]
BLACKLIST = ("chr2", 40000, 45000)


def revcomp(s):
    return s.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def background():
    """Fragment start outside the blacklisted region."""
    while True:
        c = random.choice(["chr1"] * 4 + ["chr2"])
        size = random.randint(150, 350)
        s = random.randint(500, len(GENOME[c]) - 1000)
        if c != BLACKLIST[0] or s + size < BLACKLIST[1] - 500 or s > BLACKLIST[2] + 500:
            return c, s, size


def in_peak():
    c, a, b = random.choice(PEAKS)
    size = random.randint(150, 350)
    return c, random.randint(a, b) - size // 2, size


def library(name, length, paired, n_bg, n_peak, n_mito=0, n_black=0, dup=0):
    """dup: how many of the background fragments are written a second time."""
    seen, frags = set(), []
    for maker, n in ((background, n_bg), (in_peak, n_peak)):
        k = 0
        while k < n:
            f = maker()
            if f not in seen:                    # no accidental duplicates
                seen.add(f)
                frags.append(f)
                k += 1
    frags += frags[:dup]
    frags += [("chrM", 100 + 7 * i % 4000, 200) for i in range(n_mito)]
    frags += [("chr2", BLACKLIST[1] + 100 + 5 * i, 200) for i in range(n_black)]
    random.shuffle(frags)
    paths = [os.path.join(OUT, "%s_R%d.fastq.gz" % (name, m)) for m in (1, 2)[:2 if paired else 1]]
    fhs = [gzip.open(p, "wt") for p in paths]
    five_prime = set()                           # what single-end markdup can tell apart
    for i, (c, s, size) in enumerate(frags):
        frag = GENOME[c][s:s + size]
        ends = [frag[:length], revcomp(frag[-length:])]
        if random.random() < 0.5:
            ends.reverse()
            five_prime.add((c, s + size - 1, "-"))
        else:
            five_prime.add((c, s, "+"))
        for fh, seq in zip(fhs, ends):
            fh.write("@%s.%d\n%s\n+\n%s\n" % (name, i, seq, "I" * length))
    for fh in fhs:
        fh.close()
    return {"fragments": len(frags), "mito": n_mito, "blacklist": n_black, "dup": dup,
            "five_prime_ends": len(five_prime)}


with open(os.path.join(OUT, "ref.fa"), "w") as fh:
    for n, s in GENOME.items():
        fh.write(">%s\n" % n + "\n".join(s[i:i + 80] for i in range(0, len(s), 80)) + "\n")
with open(os.path.join(OUT, "blacklist.bed"), "w") as fh:
    fh.write("%s\t%d\t%d\ttest\n" % BLACKLIST)
with open(os.path.join(OUT, "peaks.bed"), "w") as fh:
    fh.writelines("%s\t%d\t%d\n" % p for p in PEAKS)
with open(os.path.join(OUT, "tss.bed"), "w") as fh:
    fh.writelines("%s\t%d\t%d\tt%d\t0\t%s\n" % (c, (a + b) // 2, (a + b) // 2 + 1, i, "+-"[i % 2])
                  for i, (c, a, b) in enumerate(PEAKS))

truth = {
    "atac": library("atac", 50, True, 6000, 6000, n_mito=1500, n_black=300, dup=900),
    "cuttag": library("cuttag", 50, True, 4000, 6000, dup=500),
    "cutrun25": library("cutrun25", 25, True, 4000, 6000, dup=500),
    "igg": library("igg", 25, True, 5000, 0),
    "chip_se": library("chip_se", 50, False, 6000, 6000, dup=500),
    "input_se": library("input_se", 50, False, 6000, 0),
}
json.dump(truth, open(os.path.join(OUT, "truth.json"), "w"), indent=1)
