#!/usr/bin/env python3
"""Prepare Dsuite guide trees from the new ORC nuclear BEAST Givnish MCC (2026-12-16).

Same format as the old guide trees in 25_robustness/dsuite/
(tree_givnish_old_mcc.nwk, tree_min3_oldmcc.nwk): topology only (no branch lengths),
outgroup tip labelled "Outgroup" (the name Dsuite's popmap uses for the PEQ reference allele),
rooted as (ingroup, Outgroup).

Checks:
  1. In the full NEXUS MCC (givnish_mcc_medianheights.tree), PEQ is sister to all 29 ingroup tips.
  2. The ingroup topology of the NEXUS tree equals orc_nuclear_givnish_mcc_ingroup.newick.
  3. Tip names equal the popmap population names.
Writes:
  tree_orc_givnish_mcc.nwk   29 populations + Outgroup (popmap.txt)
  tree_min3_orc.nwk          20 populations with n >= 3 + Outgroup (popmap_min3.txt; tree pruned)
"""
import re
import sys
from io import StringIO
from pathlib import Path

from Bio import Phylo

R = Path(__file__).resolve().parents[1]
B = R / "24_rad_beast_orc_nuclear/final_summary"
NEX = B / "givnish_mcc_medianheights.tree"
ING = B / "tree_summaries/orc_nuclear_givnish_mcc_ingroup.newick"
OLD = R / "25_robustness/dsuite"
OUT = R / "29_newtree_reruns/dsuite"
OUT.mkdir(parents=True, exist_ok=True)

# --- parse NEXUS: translate table + tree string, strip [&...] annotations ---
txt = NEX.read_text()
tr = dict(re.findall(r"^\s*(\d+)\s+([A-Za-z0-9_]+)[,;]?\s*$", txt.split("Translate", 1)[1].split(";", 1)[0], re.M))
m = re.search(r"tree\s+\S+\s*=\s*(?:\[&[RU]\]\s*)?(\(.*;)", txt)
nwk = re.sub(r"\[[^\]]*\]", "", m.group(1))
nwk = re.sub(r"(?<=[(,])(\d+)(?=[:,)])", lambda x: tr[x.group(1)], nwk)
full = Phylo.read(StringIO(nwk), "newick")


def splits(tree, tips):
    out = set()
    for c in tree.find_clades():
        s = frozenset(t.name for t in c.get_terminals())
        if 1 < len(s) < len(tips):
            out.add(s)
    return out


tips_full = {t.name for t in full.get_terminals()}
if len(tips_full) != 30 or "PEQ" not in tips_full:
    sys.exit(f"unexpected tips in NEXUS tree: {sorted(tips_full)}")
root_kids = full.root.clades
if len(root_kids) != 2 or not any(c.is_terminal() and c.name == "PEQ" for c in root_kids):
    sys.exit("PEQ is not sister to the ingroup at the root of the NEXUS MCC")
ingroup_clade = [c for c in root_kids if not (c.is_terminal() and c.name == "PEQ")][0]

ing = Phylo.read(ING, "newick")
tips_ing = {t.name for t in ing.get_terminals()}
if tips_ing != tips_full - {"PEQ"}:
    sys.exit("ingroup newick tips differ from NEXUS ingroup tips")
s_nex = splits(Phylo.BaseTree.Tree(root=ingroup_clade), tips_ing)
s_ing = splits(ing, tips_ing)
if s_nex != s_ing:
    sys.exit(f"ingroup topology differs between NEXUS MCC and ingroup newick: {len(s_nex ^ s_ing)} splits")
print(f"OK: PEQ sister to ingroup; ingroup topology identical ({len(s_ing)} internal splits)")


def topo(c):
    return c.name if c.is_terminal() else "(" + ",".join(topo(k) for k in c.clades) + ")"


def popmap_pops(f):
    return {l.split("\t")[1].strip() for l in open(f) if l.strip()} - {"Outgroup", "xxx"}


def write(clade, keep, fn):
    t = Phylo.BaseTree.Tree(root=Phylo.read(StringIO(topo(clade) + ";"), "newick").root)
    for tip in list(t.get_terminals()):
        if tip.name not in keep:
            t.prune(tip)
    got = {x.name for x in t.get_terminals()}
    if got != keep:
        sys.exit(f"{fn}: tips {sorted(got ^ keep)} mismatch popmap")
    s = f"({topo(t.root)},Outgroup);"
    (OUT / fn).write_text(s + "\n")
    print(fn, s)
    return t


p29 = popmap_pops(OLD / "popmap.txt")
p20 = popmap_pops(OLD / "popmap_min3.txt")
if p29 != tips_ing:
    sys.exit(f"popmap populations differ from tree tips: {sorted(p29 ^ tips_ing)}")
write(ingroup_clade, p29, "tree_orc_givnish_mcc.nwk")
write(ingroup_clade, p20, "tree_min3_orc.nwk")

# topology comparison with the old guide trees (Robinson-Foulds, ingroup splits)
for new, old in (("tree_orc_givnish_mcc.nwk", "tree_givnish_old_mcc.nwk"), ("tree_min3_orc.nwk", "tree_min3_oldmcc.nwk")):
    tn, to = Phylo.read(OUT / new, "newick"), Phylo.read(OLD / old, "newick")
    tips = {x.name for x in tn.get_terminals()}
    a, b = splits(tn, tips), splits(to, tips)
    a = {s if "Outgroup" not in s else frozenset(tips - s) for s in a}
    b = {s if "Outgroup" not in s else frozenset(tips - s) for s in b}
    print(f"{new} vs {old}: RF = {len(a ^ b)} (shared {len(a & b)} of {len(a)} / {len(b)} splits)")
