#!/usr/bin/env python3
"""Per-pair nexus alignments for ecoevolity (Oaks, Siler & Brown 2019 design).

Input: the all-sites VCF (invariant + biallelic SNP records,
05_all_sites_vcf/filtered/orchid_173.primary.biallelic_snps_invariant.vcf.gz) and the population map
(25_robustness/dsuite/popmap.txt). Pairs from 28_ecoevolity/population_pairs.tsv.
For each pair: all sites (constant sites kept, as recommended by Oaks 2018/2019) at which each of
the two populations has at least MIN_CALLED individual genotyped (default 1; ecoevolity models
missing gene copies per site; the earlier >= 50% rule kept only ~22,000 sites because the primary
profile masks low-depth genotypes - that version is kept in nexus_min50/); unphased diploid genotypes coded as
IUPAC nucleotides (heterozygote -> ambiguity code), missing -> '?'; taxon label
<sample>_<population> (population_name_delimiter "_", suffix; NCL treats "-" as punctuation). Plastid (NC_017609.1) sites dropped.
Output: 28_ecoevolity/nexus/<pair>.nex and nexus/summary.tsv.
"""
import os
import csv, gzip, subprocess, sys
from pathlib import Path

R = Path(os.environ.get("ORCHID_PROJECT_ROOT", "/gpfs/ycga/work/coughlan/ps2327/orchid_project") + "/orchid_paper2")
MIN_CALLED = int(sys.argv[1]) if len(sys.argv) > 1 else 1
MAX_IND = int(sys.argv[3]) if len(sys.argv) > 3 else 0   # >0: keep at most MAX_IND individuals per population
                                                    # (fewest missing genotypes; ecoevolity cost rises steeply with alleles sampled;
                                                    # Oaks et al. 2019 sampled 2-5 individuals per population)
PROFILE = sys.argv[2] if len(sys.argv) > 2 else "primary"   # primary | paper1_like (see docs/rad_vcf_filtering_and_window_feasibility.md)
VCF = R / f"05_all_sites_vcf/filtered/orchid_173.{PROFILE}.biallelic_snps_invariant.vcf.gz"
OUT = R / ("28_ecoevolity/nexus" if PROFILE == "primary" else f"28_ecoevolity/nexus_{PROFILE}")
if MAX_IND: OUT = OUT.with_name(OUT.name + f"_max{MAX_IND}")
OUT.mkdir(parents=True, exist_ok=True)
pop_of = dict(l.split()[:2] for l in open(R / "25_robustness/dsuite/popmap.txt") if l.strip())
pairs = list(csv.DictReader(open(R / "28_ecoevolity/population_pairs.tsv"), delimiter="\t"))
IUPAC = {frozenset("AG"): "R", frozenset("CT"): "Y", frozenset("CG"): "S", frozenset("AT"): "W",
         frozenset("GT"): "K", frozenset("AC"): "M"}

summ = []
for pr in pairs:
    p1, p2 = pr["pop1"], pr["pop2"]
    s1 = sorted(s for s, p in pop_of.items() if p == p1); s2 = sorted(s for s, p in pop_of.items() if p == p2)
    samples = s1 + s2
    cmd = ["bcftools", "query", "-s", ",".join(samples), "-e", 'CHROM=="NC_017609.1"',
           "-f", "%REF\t%ALT[\t%GT]\n", str(VCF)]
    seqs = {s: [] for s in samples}; nsites = nvar = 0
    proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
    for line in proc.stdout:
        f = line.rstrip("\n").split("\t"); ref, alt, gts = f[0], f[1], f[2:]
        alleles = [ref] + ([] if alt in (".", "*") else alt.split(","))
        if any(len(a) != 1 for a in alleles):
            continue
        codes = []
        for g in gts:
            g = g.replace("|", "/")
            if "." in g:
                codes.append("?"); continue
            a, b = (alleles[int(x)] for x in g.split("/"))
            codes.append(a if a == b else IUPAC.get(frozenset(a + b), "N"))
        c1 = sum(c != "?" for c in codes[:len(s1)]); c2 = sum(c != "?" for c in codes[len(s1):])
        if c1 < MIN_CALLED or c2 < MIN_CALLED:
            continue
        nsites += 1; nvar += len(set(c for c in codes if c != "?")) > 1
        for s, c in zip(samples, codes):
            seqs[s].append(c)
    proc.wait()
    if MAX_IND:
        keep = []
        for grp in (s1, s2):
            grp_sorted = sorted(grp, key=lambda s: sum(c == "?" for c in seqs[s]))
            keep += sorted(grp_sorted[:MAX_IND])
        s1 = [s for s in s1 if s in keep]; s2 = [s for s in s2 if s in keep]; samples = s1 + s2
        cols = [i for i in range(nsites) if any(seqs[s][i] != "?" for s in s1) and any(seqs[s][i] != "?" for s in s2)]
        seqs = {s: [seqs[s][i] for i in cols] for s in samples}; nsites = len(cols)
        nvar = sum(len(set(seqs[s][i] for s in samples) - {"?"}) > 1 for i in range(nsites))
    lab = {s: f"{s}_{pop_of[s]}" for s in samples}; w = max(len(v) for v in lab.values()) + 2
    with open(OUT / f"{pr['pair']}.nex", "w") as fh:
        fh.write(f"#NEXUS\nBEGIN DATA;\n    DIMENSIONS NTAX={len(samples)} NCHAR={nsites};\n"
                 "    FORMAT DATATYPE=DNA MISSING=? GAP=-;\n    MATRIX\n")
        for s in samples:
            fh.write(f"        {lab[s]:<{w}}{''.join(seqs[s])}\n")
        fh.write("    ;\nEND;\n")
    miss = sum(c == "?" for s in samples for c in seqs[s]) / max(1, nsites * len(samples))
    summ.append([pr["pair"], p1, len(s1), p2, len(s2), nsites, nvar, round(miss, 3)])
    print(*summ[-1], flush=True)
with open(OUT / "summary.tsv", "w") as fh:
    fh.write("pair\tpop1\tn1\tpop2\tn2\tsites\tvariable_sites\tmissing_fraction\n")
    for r in summ: fh.write("\t".join(map(str, r)) + "\n")
