#!/usr/bin/env python3
"""Table S11 (Appendix S1): candidate genes near the single-base-only PAP-PSA balancing-like loci.

Inputs
  results/rad_locus_classes_snvonly_manuscript/rad_locus_statistics.four_models_central25_dxy_nuclear.tsv  (192)
  23_balancing_function/snvonly_manuscript/tables/balancing14_locus_annotation_status.tsv               (193)
  23_balancing_function/snvonly_manuscript/tables_v2/Table_S2_all_candidate_windows_v2.tsv               (194)
  plan_manuscript_section/manuscript_display_items/tables/Table_S2_candidate_genes_and_functional_evidence.tsv
      (previous table, original classification): functional/literature text is reused verbatim for genes that remain.
Output
  display_sources/tables/Table_S11_candidate_genes_snvonly.tsv
One row per candidate locus x orchid gene (<= 10 kb); candidate loci without a gene get one row; loci of the previous
candidate set that are no longer candidates get a row marked 'dropped'. Same method as before (nearest mRNA <= 10 kb,
Paper-1 Arabidopsis homolog mapping); no new literature curation (new genes: homolog GO annotation only).
"""
from pathlib import Path

import pandas as pd

R = Path(__file__).resolve().parents[1]
CLS = R / "results/rad_locus_classes_snvonly_manuscript/rad_locus_statistics.four_models_central25_dxy_nuclear.tsv"
FUN = R / "23_balancing_function/snvonly_manuscript"
OLD = R / "plan_manuscript_section/manuscript_display_items/tables/Table_S2_candidate_genes_and_functional_evidence.tsv"
OLD_CAND = R / "23_balancing_function/inputs/old_pap_psa_balancing14.tsv"
OUT = R / "display_sources/tables/Table_S11_candidate_genes_snvonly.tsv"

cls = pd.read_csv(CLS, sep="\t")
bal = cls[cls.four_model_class_central25_dxy == "balancing_selection"]
pairs_by_locus = bal.groupby("locus_id").pair.apply(lambda s: ";".join(sorted(s)))
cand = sorted(bal[bal.pair == "PAP-PSA"].locus_id)
old_cand = sorted(pd.read_csv(OLD_CAND, sep="\t").locus_id)
in_snv = set(cls[cls.pair == "PAP-PSA"].locus_id)
status = pd.read_csv(FUN / "tables/balancing14_locus_annotation_status.tsv", sep="\t").set_index("locus_id")
win = pd.read_csv(FUN / "tables_v2/Table_S2_all_candidate_windows_v2.tsv", sep="\t", dtype=str).fillna("")
old = pd.read_csv(OLD, sep="\t", dtype=str).fillna("")
old_cols = list(old.columns)
old_by = {(r.locus_id, r.orchid_gene): r for r in old.itertuples(index=False)}
FUNC = ["literature_gene_name", "putative_function_summary", "potential_environmental_role", "evidence_type",
        "reference_citation", "reference_url", "interpretation_caution", "general_caution"]
GENERAL = old.general_caution.iloc[0]

rows = []
for w in win.itertuples(index=False):
    loc = w.locus_id
    r = {c: getattr(w, c, "") for c in old_cols if c not in FUNC}
    r.update(pair="PAP-PSA", signature_class="balancing-like",
             also_balancing_like_in=";".join(p for p in pairs_by_locus[loc].split(";") if p != "PAP-PSA"),
             annotation_status=status.loc[loc, "status"],
             arabidopsis_symbols=w.arabidopsis_symbols,
             status_vs_previous_table=("retained" if loc in old_cand else "added (single-base-only classification)"))
    if w.orchid_gene and (loc, w.orchid_gene) in old_by:
        o = old_by[(loc, w.orchid_gene)]._asdict()
        r.update({c: o[c] for c in FUNC})
    elif w.orchid_gene:
        r.update({c: w._asdict()[c] for c in FUNC})
        if w.arabidopsis_homolog_ids:  # new gene with homolog: no curated literature, describe from annotation only
            bp = [t.split(" | ")[1] for t in w.GO_biological_process_annotations.split("; ") if " | " in t]
            key = [t for t in bp if any(k in t for k in ("auxin", "hormone", "stress", "temperature", "light", "water"))]
            r["literature_gene_name"] = f"{w.arabidopsis_homolog_ids} (orchid product: {w.putative_reference_function})"
            r["putative_function_summary"] = ("Arabidopsis homolog GO:BP annotation: " + "; ".join(key or bp[:5])) if bp else ""
            r["potential_environmental_role"] = "Not evaluated: no curated literature evidence (locus added under the single-base-only classification)"
            r["evidence_type"] = "Homolog GO annotation (g:Profiler); not a literature-curated functional study"
        r["general_caution"] = GENERAL
    else:
        r.update({c: "" for c in FUNC})
        r["potential_environmental_role"] = "Not evaluated: no mRNA assigned within 10 kb"
        r["general_caution"] = GENERAL
    rows.append(r)

for loc in sorted(set(old_cand) - set(cand)):
    o = pd.read_csv(OLD_CAND, sep="\t").set_index("locus_id").loc[loc]
    rows.append(dict(locus_id=loc, scaffold=o.chrom, start=o.start, end=o.end, pair="PAP-PSA",
                     signature_class=("not a candidate: locus absent from the single-base-only table" if loc not in in_snv
                                      else "not balancing-like under the single-base-only classification"),
                     status_vs_previous_table="dropped", annotation_status="",
                     potential_environmental_role="", general_caution=""))

cols = (["locus_id", "pair", "signature_class", "status_vs_previous_table", "also_balancing_like_in", "annotation_status"]
        + [c for c in old_cols if c not in FUNC] + ["arabidopsis_symbols"] + FUNC)
cols = list(dict.fromkeys(cols))
t = pd.DataFrame(rows).reindex(columns=cols).fillna("")
# Reported in the old 650-locus status table but ignored above for dropped rows: annotation (no gene within 10 kb)
old_status = pd.read_csv(R / "23_balancing_function/tables/balancing14_locus_annotation_status.tsv", sep="\t").set_index("locus_id")
for i in t.index[t.status_vs_previous_table == "dropped"]:
    t.loc[i, "annotation_status"] = old_status.loc[t.loc[i, "locus_id"], "status"]
t = t.sort_values(["status_vs_previous_table", "locus_id"], key=lambda s: s.map({"retained": 0}).fillna(1) if s.name == "status_vs_previous_table" else s)
t.to_csv(OUT, sep="\t", index=False)
print(t[["locus_id", "status_vs_previous_table", "annotation_status", "nearest_mrna_distance_bp", "orchid_gene",
         "arabidopsis_homolog_ids", "also_balancing_like_in"]].to_string())
print(f"{len(cand)} PAP-PSA candidates; {t.orchid_gene.replace('', pd.NA).nunique()} orchid genes; "
      f"{len({a for v in t.arabidopsis_homolog_ids for a in v.split(';') if a})} Arabidopsis homologs")
