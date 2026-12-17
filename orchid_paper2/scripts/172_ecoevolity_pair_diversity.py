#!/usr/bin/env python3
"""Per-pair pi (within each population) and dXY from the ecoevolity nexus files, used to scale
ecoevolity priors (units: substitutions per site; theta = 4 Ne mu ~ pi; ecoevolity population_size
is Ne*mu = theta/4 for diploids).  Usage: 172_ecoevolity_pair_diversity.py NEXUS_DIR"""
import sys, re, itertools
from pathlib import Path
from collections import Counter
AMB = {"R": "AG", "Y": "CT", "S": "CG", "W": "AT", "K": "GT", "M": "AC"}
def alleles(c):
    return list(AMB[c]) if c in AMB else ([c, c] if c in "ACGT" else None)
d = Path(sys.argv[1]); print("pair\tpi1\tpi2\tdxy\tnet_div")
for f in sorted(d.glob("*.nex")):
    rows = [l.split() for l in open(f) if re.match(r"\s+\S+_\S+\s+[ACGTRYSWKM?N]+$", l)]
    pops = {}
    for lab, s in rows: pops.setdefault(lab.rsplit("_", 1)[1], []).append(s)
    (p1, a), (p2, b) = pops.items(); L = len(a[0])
    sw1 = sw2 = sb = n1s = n2s = nbs = 0
    for i in range(L):
        g1 = [x for s in a if (x := alleles(s[i]))]; g2 = [x for s in b if (x := alleles(s[i]))]
        h1 = [y for x in g1 for y in x]; h2 = [y for x in g2 for y in x]
        def pi(h):
            n = len(h)
            if n < 2: return None
            c = Counter(h); return (n * n - sum(v * v for v in c.values())) / (n * (n - 1))
        x1, x2 = pi(h1), pi(h2)
        if x1 is not None: sw1 += x1; n1s += 1
        if x2 is not None: sw2 += x2; n2s += 1
        if h1 and h2:
            c1, c2 = Counter(h1), Counter(h2)
            sb += 1 - sum(c1[k] * c2[k] for k in c1) / (len(h1) * len(h2)); nbs += 1
    pi1, pi2, dxy = sw1 / n1s, sw2 / n2s, sb / nbs
    print(f"{f.stem}\t{pi1:.5f}\t{pi2:.5f}\t{dxy:.5f}\t{dxy - (pi1 + pi2) / 2:.5f}", flush=True)
