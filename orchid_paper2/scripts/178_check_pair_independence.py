#!/usr/bin/env python3
"""Check that ecoevolity population pairs are phylogenetically independent on the BEAST MCC tree
(Maddison 2000 pairwise comparisons: tree paths between paired tips share no branch) and report
path length (nodes) and patristic distance.  Usage: 178_check_pair_independence.py PAIRS_TSV MCC_NEWICK"""
import sys, itertools
import pandas as pd
from Bio import Phylo
pairs = pd.read_csv(sys.argv[1], sep="\t"); tree = Phylo.read(sys.argv[2], "newick")
E = {}
for r in pairs.itertuples():
    ca = tree.common_ancestor(r.pop1, r.pop2); anc = set(map(id, tree.get_path(ca)))
    E[r.pair] = {id(c) for c in tree.get_path(r.pop1) + tree.get_path(r.pop2) if id(c) not in anc}
    print(f"{r.pair}\tbranches={len(E[r.pair])}\tpatristic={tree.distance(r.pop1, r.pop2):.3f}")
bad = [(a, b) for a, b in itertools.combinations(E, 2) if E[a] & E[b]]
print("overlapping pairs:", bad if bad else "none")
used = list(pairs.pop1) + list(pairs.pop2); print("populations reused:", sorted({x for x in used if used.count(x) > 1}) or "none")
