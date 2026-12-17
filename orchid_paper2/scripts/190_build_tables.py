#!/usr/bin/env python3
"""Build Table 1 and Appendix S1 Tables S1-S11 from archived outputs (no analysis rerun).

Writes only to display_sources/tables/:
  Table_1_BioGeoBEARS_model_comparison.tsv, Table_1.xlsx
  Table_S<n>[a-z]_*.tsv and Appendix_S1_tables.xlsx (one sheet per table number; sub-tables
  stacked in the sheet, each preceded by its title row)
  table_sources_190.tsv (output -> source paths)
Run with a python that has pandas + openpyxl + yaml (e.g. ~/miniconda3/envs/feems_e/bin/python).
"""
import ast, glob, json, re
from pathlib import Path
import numpy as np
import pandas as pd
import yaml

R = Path(__file__).resolve().parents[1]
OUT = R / "display_sources/tables"; OUT.mkdir(parents=True, exist_ok=True)
SOURCES = []
BG = R / "29_newtree_reruns/biogeobears"
ECO = R / "28_ecoevolity"; ECO_OLD = ECO / "superseded_v3_geographic_pairs"
CAL = ["givnish", "zhang"]


def rel(p):
    return str(Path(p).resolve().relative_to(R))


def save(df, name, sources, note=""):
    df.to_csv(OUT / f"{name}.tsv", sep="\t", index=False)
    SOURCES.append((name, ";".join(rel(s) for s in sources), note))
    return df


# ---------------------------------------------------------------- Table 1
NAME = {"DEC": "DEC", "DECJ": "DEC+J", "DIVALIKE": "DIVALIKE", "DIVALIKEJ": "DIVALIKE+J",
        "BAYAREALIKE": "BAYAREALIKE", "BAYAREALIKEJ": "BAYAREALIKE+J"}
MAT = {"": "none", "ADJW": "adjacency (1/0.1)", "LGM3W": "LGM land bridge + adjacency (1/0.5/0.1)",
       "LGM2W": "LGM land bridge only (1/0.5)"}


def split_model(m):
    base, _, mat = m.partition("_")
    return NAME[base] + ("+w" if mat else ""), MAT[mat], base.endswith("J")


rows = {}
for c in CAL:
    t = pd.read_csv(BG / c / "all24/mcc_model_comparison_table.tsv", sep="\t")
    w = pd.read_csv(BG / c / "all24/posterior_model_winner_frequencies.tsv", sep="\t").set_index("model")["winning_tree_count"]
    t["post_wins"] = t.model.map(w).fillna(0).astype(int)
    rows[c] = t.set_index("model")
models = rows["givnish"].index.tolist()
t1 = []
for m in models:
    nm, mat, isj = split_model(m)
    if not (isj and mat != "none") and mat != "none":
        continue  # keep: all +J models with multipliers, and the 6 standard models
    r = dict(model=nm, dispersal_multiplier_matrix=mat, k=int(rows["givnish"].loc[m, "n_parameters"]))
    for c in CAL:
        x = rows[c].loc[m]
        r[f"{c}_LnL"] = round(x.log_likelihood, 2)
        r[f"{c}_j"] = round(x.j, 3)
        r[f"{c}_w"] = "" if pd.isna(x.w) else round(x.w, 2)
        r[f"{c}_AICc"] = round(x.AICc, 2)
        r[f"{c}_dAICc"] = round(x.delta_AICc, 2)
        r[f"{c}_AICc_weight"] = float(f"{x.AICc_weight:.3g}") if x.AICc_weight >= 1e-3 else "<0.001"
        r[f"{c}_posterior_tree_wins_of_100"] = int(x.post_wins)
    t1.append(r)
t1 = pd.DataFrame(t1).sort_values("givnish_AICc")
isJ = lambda idx: idx.str.split("_").str[0].str.endswith("J")
lb = {c: rows[c][isJ(rows[c].index)][["d", "e"]] for c in CAL}
nj = pd.concat([rows[c][~isJ(rows[c].index)][["d", "e"]] for c in CAL])
foot = ("Models: the six standard models (DEC, DIVALIKE, BAYAREALIKE, each +/- J) and every +J model with an "
        "estimated dispersal-multiplier exponent w (three matrices); the 6 non-J +w models are in Table S4a. "
        "k = number of free parameters. AICc uses n = 29 tips. dAICc and Akaike weights are computed over all "
        "24 models per calibration. Posterior-tree wins: number of 100 posterior trees on which the model had the "
        "lowest AICc among the 24 models. d and e were at the 1e-12 lower bound in every +J model "
        f"(max d = {max(lb[c].d.max() for c in CAL):.0e}, max e = {max(lb[c].e.max() for c in CAL):.0e} across both calibrations), "
        "so range changes are cladogenetic only. Non-J models: d = "
        f"{nj.d.min():.2f}-{nj.d.max():.2f}, e = {nj.e.min():.2f}-{nj.e.max():.2f} (both calibrations; Table S4a). "
        "The Zhang BAYAREALIKE fit (LnL -123.95) is a local optimum (BAYAREALIKE+w reaches -93.8); it does not affect model choice. "
        "+J likelihoods depend on topology only (d = e at the bound), and the two calibrated MCC trees share one topology, "
        "hence near-identical values.")
save(t1, "Table_1_BioGeoBEARS_model_comparison", [BG / c / f"all24/{f}" for c in CAL for f in
     ["mcc_model_comparison_table.tsv", "posterior_model_winner_frequencies.tsv"]], foot)
with pd.ExcelWriter(OUT / "Table_1.xlsx") as xw:
    t1.to_excel(xw, sheet_name="Table 1", index=False, startrow=1)
    ws = xw.sheets["Table 1"]
    ws.cell(row=1, column=1, value="Table 1. BioGeoBEARS model comparison on the Givnish- and Zhang-calibrated nuclear MCC trees (29 populations, 10 areas, maximum range size 3).")
    ws.cell(row=len(t1) + 4, column=1, value=foot)

# ---------------------------------------------------------------- S1 sampling
pg = pd.read_csv(R / "27_habitat_vs_landbridge/population_groups.tsv", sep="\t")
area = pd.read_csv(BG / "givnish/inputs/lgm_population_area_paic.tsv", sep="\t")[["pop", "area_code", "area_name"]]
pm = pd.read_csv(R / "29_newtree_reruns/dsuite/popmap.txt", sep="\t", header=None, names=["ind", "pop"])
pm3 = pd.read_csv(R / "29_newtree_reruns/dsuite/popmap_min3.txt", sep="\t", header=None, names=["ind", "pop"])
taxa = pd.read_csv(R / "16_rad_beast/inputs/taxa.tsv", sep="\t")
pairs = pd.read_csv(ECO / "population_pairs.tsv", sep="\t")
nex = pd.read_csv(ECO / "nexus_paper1_like_max5/summary.tsv", sep="\t")
eco_n = {}
for _, r in nex.iterrows():
    eco_n[r.pop1] = (r.pair, r.n1); eco_n[r.pop2] = (r.pair, r.n2)
s1 = pg[["pop", "species", "lat", "lon", "island", "paic"]].merge(area, on="pop", how="left")
s1["n_SNP_matrix_170"] = s1["pop"].map(pm[pm["pop"] != "Outgroup"].groupby("pop").size()).fillna(0).astype(int)
s1["in_Dsuite_min3"] = s1["pop"].isin(pm3["pop"]).map({True: "yes", False: "no (n < 3)"})
s1["n_BEAST_consensus_tip"] = s1["pop"].map(taxa.set_index("taxon")["n_individuals"]).fillna(0).astype(int)
s1["ecoevolity_pair"] = s1["pop"].map(lambda p: eco_n.get(p, ("", ""))[0])
s1["n_ecoevolity"] = s1["pop"].map(lambda p: eco_n.get(p, ("", ""))[1])
# 2026-12-16: BA3 analysis unit for each population (Appendix S1, BA3-SNPs)
_ba3 = pd.read_csv(R / "18_contemporary_migration/final_18_population_classification.tsv", sep="\t")
_ba3["pop"] = _ba3["original_population"].replace({"PALam": "PAL", "PALap": "PALp"})
s1["BA3_unit"] = s1["pop"].map(_ba3.set_index("pop")["primary_ba3_population"])
assert s1["BA3_unit"].notna().all()
s1 = s1.rename(columns={"pop": "population", "island": "island", "paic": "LGM_landmass_PAIC",
                        "area_code": "BioGeoBEARS_area", "area_name": "BioGeoBEARS_area_name"})
s1 = s1.sort_values(["species", "BioGeoBEARS_area", "population"])
save(s1, "Table_S1a_populations_and_sampling", [R / "27_habitat_vs_landbridge/population_groups.tsv",
     BG / "givnish/inputs/lgm_population_area_paic.tsv", R / "29_newtree_reruns/dsuite/popmap.txt",
     R / "29_newtree_reruns/dsuite/popmap_min3.txt", R / "16_rad_beast/inputs/taxa.tsv", ECO / "nexus_paper1_like_max5/summary.tsv"])
old_ds = pd.read_csv(R / "plan_manuscript_section/manuscript_display_items/tables/Table_S3a_analytical_datasets.tsv", sep="\t")
keep = ~old_ds.dataset.str.contains("Archived VCF classification|Functional candidates", regex=True)
old_ds = old_ds[keep].copy()
old_ds.loc[old_ds.dataset == "RAD dating alignment", ["marker_count", "analyses", "notes"]] = [
    "266 nuclear RAD loci; 73,747 nt (8 plastid loci removed)", "BEAST 2 ORC relaxed clock, HKY+G4+I; 4 chains x 100M states x 2 calibrations",
    "Real reference outgroup (P. equestris); IUPAC consensus per population"]
# 2026-12-16: single-base-corrected locus counts (Appendix S1 S12)
old_ds.loc[old_ds.dataset == "Nuclear VCF summaries", "marker_count"] = "666 / 633 / 645 loci"
old_ds.loc[old_ds.dataset == "Common nuclear outlier set", "marker_count"] = "572 loci"
old_ds.loc[old_ds.dataset == "PAP-PSA all-locus genealogy", "marker_count"] = "650 loci attempted (pre-correction locus set); 647 usable normalized metrics"
old_ds["analyses"] = old_ds["analyses"].astype(str).str.replace("Fig6;", "Fig. S13;", regex=False)
old_ds.loc[old_ds.dataset == "Downstream phylogenetic samples", ["analyses", "notes"]] = [
    "BioGeoBEARS (24 models), Dsuite guide tree", "1 MCC + 100 posterior trees per calibration; BSM (100 maps) and modal maps under the all-24 best model DIVALIKE+J+w (adjacency)"]
extra = pd.DataFrame([
    dict(dataset="Dsuite SNP matrix", individuals_or_taxa="170 + P. equestris reference allele", units="29 populations (20 with n >= 3 primary)",
         marker_count="14,797 SNPs", site_type="variant only", analyses="Dtrios/Fbranch on the new Givnish MCC; geography test", notes="20 jackknife blocks; BH-FDR q < 0.05"),
    dict(dataset="ecoevolity sister pairs", individuals_or_taxa="<= 5 per population", units=f"{len(pairs)} within-lineage population pairs",
         marker_count=f"{nex.sites.min():,}-{nex.sites.max():,} sites per pair ({nex.variable_sites.min():,}-{nex.variable_sites.max():,} variable)",
         site_type="all sites, IUPAC diploid", analyses="ecoevolity 1.1.2", notes="paper1_like all-sites VCF (DP >= 30), plastid removed"),
    dict(dataset="Occurrence records (ENM)", individuals_or_taxa="project localities + GBIF records, thinned to one per 2.5-arcmin cell",
         units="all 103; PAM 74; PAP+PSA 29 cells", marker_count="10,000 background cells in a 500-km buffer",
         site_type="presence/background", analyses="MaxEnt (maxnet) tuned with ENMeval 2, spatial block CV",
         notes="WorldClim 1.4 2.5 arc-min; MH and LGM: CCSM4, MIROC-ESM, MPI-ESM-P; LIG; counts from enm_v2_maxent/logs"),
])
s1b = pd.concat([old_ds, extra], ignore_index=True)
save(s1b, "Table_S1b_analytical_datasets", [R / "plan_manuscript_section/manuscript_display_items/tables/Table_S3a_analytical_datasets.tsv",
     ECO / "nexus_paper1_like_max5/summary.tsv"], "Rows edited for the new nuclear-only ORC BEAST alignment")

# ---------------------------------------------------------------- S2 diagnostics
d = []
for c in CAL:
    x = pd.read_csv(R / f"24_rad_beast_orc_nuclear/final_summary/{c}_scalar_diagnostics.tsv", sep="\t"); x.insert(0, "calibration", c); d.append(x)
s2a = pd.concat(d, ignore_index=True)
num = s2a.select_dtypes("number").columns
s2a[num] = s2a[num].apply(lambda v: v.map(lambda z: float(f"{z:.6g}") if pd.notna(z) else z))
save(s2a, "Table_S2a_BEAST_nuclear_ORC_scalar_diagnostics", [R / f"24_rad_beast_orc_nuclear/final_summary/{c}_scalar_diagnostics.tsv" for c in CAL])
d = []
for c in CAL:
    x = pd.read_csv(R / f"24_rad_beast_orc_nuclear/final_summary/{c}_chain_summary.tsv", sep="\t")
    d.append(x.drop(columns=[k for k in ["log", "trees"] if k in x.columns]))
save(pd.concat(d, ignore_index=True), "Table_S2b_BEAST_chain_summary", [R / f"24_rad_beast_orc_nuclear/final_summary/{c}_chain_summary.tsv" for c in CAL])
mt = R / "plan_manuscript_section/manuscript_display_items/tables/Table_S1b_orthologue_MCMCTree_diagnostics.tsv"
save(pd.read_csv(mt, sep="\t"), "Table_S2c_orthologue_MCMCTree_diagnostics", [mt])

# ---------------------------------------------------------------- S3 clades
ts = R / "24_rad_beast_orc_nuclear/final_summary/tree_summaries"
cf = pd.read_csv(ts / "orc_nuclear_clade_frequencies.tsv", sep="\t")
cf = cf[(cf.givnish_frequency >= 0.05) | (cf.zhang_frequency >= 0.05)].sort_values(["n_descendants", "givnish_frequency"], ascending=[True, False])
save(cf.round(4), "Table_S3a_BEAST_clade_frequencies", [ts / "orc_nuclear_clade_frequencies.tsv"], "clades with posterior frequency >= 0.05 under either calibration (full list in source)")
save(pd.read_csv(ts / "orc_nuclear_lineage_monophyly_frequencies.tsv", sep="\t").round(4), "Table_S3b_lineage_monophyly", [ts / "orc_nuclear_lineage_monophyly_frequencies.tsv"])
save(pd.read_csv(ts / "orc_nuclear_topology_agreement_by_chain.tsv", sep="\t").round(3), "Table_S3c_chain_topology_agreement", [ts / "orc_nuclear_topology_agreement_by_chain.tsv"])
for c in CAL:
    f = R / f"24_rad_beast_orc_nuclear/final_summary/figures/orc_nuclear_{c}_node_ages_support_hpd.tsv"
    save(pd.read_csv(f, sep="\t").round(4), f"Table_S3{'d' if c == 'givnish' else 'e'}_{c}_node_ages_support_HPD", [f])

# ---------------------------------------------------------------- S4 BioGeoBEARS
d = []
for c in CAL:
    x = pd.read_csv(BG / c / "all24/mcc_model_comparison_table.tsv", sep="\t"); x.insert(0, "calibration", c); d.append(x)
s4a = pd.concat(d, ignore_index=True)
s4a.insert(2, "model_label", s4a.model.map(lambda m: split_model(m)[0]))
s4a.insert(3, "multiplier_matrix", s4a.model.map(lambda m: split_model(m)[1]))
save(s4a.round(6), "Table_S4a_BioGeoBEARS_all24_MCC", [BG / c / "all24/mcc_model_comparison_table.tsv" for c in CAL])
d = []
for c in CAL:
    f = pd.read_csv(BG / c / "all24/all_model_fits.tsv", sep="\t")
    f = f[f.tree_id.astype(str) != "mcc"]
    f["dA"] = f.AICc - f.groupby("tree_id").AICc.transform("min")
    g = f.groupby("model").agg(trees=("tree_id", "nunique"), wins=("dA", lambda v: int((v == 0).sum())),
                               median_dAICc=("dA", "median"), q025_dAICc=("dA", lambda v: v.quantile(.025)),
                               q975_dAICc=("dA", lambda v: v.quantile(.975)), median_lnL=("log_likelihood", "median")).reset_index()
    g.insert(0, "calibration", c); d.append(g)
s4b = pd.concat(d).sort_values(["calibration", "median_dAICc"]).round(3)
save(s4b, "Table_S4b_BioGeoBEARS_posterior_tree_summary", [BG / c / "all24/all_model_fits.tsv" for c in CAL], "100 posterior trees per calibration; dAICc relative to the best of 24 models on each tree")
d = []
for c in CAL:
    x = pd.read_csv(BG / c / "all24/major_nodes_top3_ancestral_ranges.tsv", sep="\t"); x.insert(0, "calibration", c)
    x.insert(1, "model", "DIVALIKEJ_ADJW"); d.append(x.drop(columns=["target_tips"]))
save(pd.concat(d).round(4), "Table_S4c_major_node_ancestral_ranges", [BG / c / "all24/major_nodes_top3_ancestral_ranges.tsv" for c in CAL])
ref = BG / "givnish/all24/major_internal_clades_reference.tsv"
save(pd.read_csv(ref, sep="\t"), "Table_S4d_major_clade_definitions", [ref])
mat = BG / "givnish/inputs"
lc = pd.read_csv(mat / "lgm_area_connectivity.tsv", sep="\t")
save(lc, "Table_S4e_area_pairs_LGM_connectivity", [mat / "lgm_area_connectivity.tsv"])

# ---------------------------------------------------------------- S5 Dsuite
DS = R / "29_newtree_reruns/dsuite"
pt = pd.read_csv(DS / "geo/geo_min3_orc_per_trio.tsv", sep="\t")
sig = pt[pt.sig_FDR05 == 1].drop(columns=["legacy_156"]).sort_values("q_BH")
save(sig.round(6), "Table_S5a_Dsuite_significant_trios_min3", [DS / "geo/geo_min3_orc_per_trio.tsv"], "20 populations with n >= 3; tree mode on the new Givnish MCC; BH-FDR q < 0.05")
save(pd.read_csv(DS / "fig1/Fig1b_dsuite_links.tsv", sep="\t"), "Table_S5b_Dsuite_interspecific_links", [DS / "fig1/Fig1b_dsuite_links.tsv"])
d = []
for tag in ["min3_orc", "orc29"]:
    for st in ["species", "lineage"]:
        x = pd.read_csv(DS / f"geo/geo_{tag}_strata-{st}.tsv", sep="\t"); x.insert(0, "population_set", "20 pops (n >= 3)" if tag == "min3_orc" else "29 pops"); d.append(x)
save(pd.concat(d), "Table_S5c_Dsuite_geography_test", [DS / f"geo/geo_{t}_strata-{s}.tsv" for t in ["min3_orc", "orc29"] for s in ["species", "lineage"]])

# ---------------------------------------------------------------- S6 ecoevolity
div = pd.read_csv(ECO / "pair_diversity_paper1_like_max5.tsv", sep="\t")
s6a = pairs.merge(nex[["pair", "n1", "n2", "sites", "variable_sites", "missing_fraction"]].rename(columns={"n1": "n1_used", "n2": "n2_used"}), on="pair", how="left").merge(div, on="pair", how="left")
s6a = s6a.rename(columns={"n1": "n1_available", "n2": "n2_available"})
save(s6a, "Table_S6a_ecoevolity_pairs_and_data", [ECO / "population_pairs.tsv", ECO / "nexus_paper1_like_max5/summary.tsv", ECO / "pair_diversity_paper1_like_max5.tsv"], "final 10 sister-pair design (run in progress)")
pr = []
for f in sorted((ECO / "configs").glob("*.yml")):
    y = yaml.safe_load(open(f))
    emp = y["event_model_prior"]["dirichlet_process"]["parameters"]["concentration"]["prior"]["gamma_distribution"]
    gp = y["global_comparison_settings"]["parameters"]
    pr.append(dict(config=f.stem, concentration_gamma_shape=emp["shape"], concentration_gamma_scale=emp["scale"],
                   event_time_exponential_mean=y["event_time_prior"]["exponential_distribution"]["mean"],
                   population_size_gamma=f"shape {gp['population_size']['prior']['gamma_distribution']['shape']}, mean {gp['population_size']['prior']['gamma_distribution']['mean']}",
                   root_relative_size_gamma=f"shape {gp['root_relative_population_size']['prior']['gamma_distribution']['shape']}, mean {gp['root_relative_population_size']['prior']['gamma_distribution']['mean']}",
                   mutation_rate=gp["mutation_rate"]["value"], chain_length=y["mcmc_settings"]["chain_length"], sample_frequency=y["mcmc_settings"]["sample_frequency"],
                   n_comparisons=len(y["comparisons"])))
save(pd.DataFrame(pr), "Table_S6b_ecoevolity_priors", sorted((ECO / "configs").glob("*.yml")), "final 10-pair configs")
PH = "PLACEHOLDER: superseded 9-pair geographic-pair run (superseded_v3); replace after the 10-pair run finishes"
cv = pd.read_csv(ECO_OLD / "summary/convergence.tsv", sep="\t")
cvs = cv.groupby("config").agg(max_PSRF=("psrf", "max"), min_ESS=("ess", "min"), n_parameters=("psrf", "size")).reset_index().round(4)
cvs.insert(0, "status", PH)
save(cvs, "Table_S6c_ecoevolity_convergence_PLACEHOLDER", [ECO_OLD / "summary/convergence.tsv"], PH)
dt = pd.read_csv(ECO_OLD / "summary/divergence_times.tsv", sep="\t"); dt.insert(0, "status", PH)
save(dt, "Table_S6d_ecoevolity_divergence_times_PLACEHOLDER", [ECO_OLD / "summary/divergence_times.tsv"], PH)
ne = pd.read_csv(ECO_OLD / "summary/number_of_events.tsv", sep="\t"); ne.insert(0, "status", PH)
save(ne.round(4), "Table_S6e_ecoevolity_number_of_events_PLACEHOLDER", [ECO_OLD / "summary/number_of_events.tsv"], PH)
tm = pd.read_csv(ECO_OLD / "summary/top_event_models.tsv", sep="\t"); tm.insert(0, "status", PH)
save(tm.round(4), "Table_S6f_ecoevolity_top_event_models_PLACEHOLDER", [ECO_OLD / "summary/top_event_models.tsv"], PH)

# ---------------------------------------------------------------- S7 ENM
EN = R / "enm_v2_maxent"
for sub, fn in [("a", "enmeval_results"), ("b", "selected_model"), ("c", "selected_predictors"), ("d", "projection_summary")]:
    d = []
    for ds in ["all", "pam", "pap_psa"]:
        f = EN / ds / f"{fn}.tsv"
        if f.exists():
            x = pd.read_csv(f, sep="\t"); x.insert(0, "dataset", {"all": "all populations", "pam": "PAM", "pap_psa": "PAP+PSA"}[ds]); d.append(x)
    save(pd.concat(d).round(4), f"Table_S7{sub}_ENM_{fn}", [EN / ds / f"{fn}.tsv" for ds in ["all", "pam", "pap_psa"] if (EN / ds / f"{fn}.tsv").exists()])

# ---------------------------------------------------------------- S8 MLPE
ML = R / "27_habitat_vs_landbridge/mlpe"
for sub, fn in [("a", "mlpe"), ("b", "commonality"), ("c", "predictor_correlations")]:
    d = []
    for ds in ["all", "pam", "pap_psa"]:
        x = pd.read_csv(ML / f"{fn}_{ds}.tsv", sep="\t"); x.insert(0, "dataset", {"all": "all populations", "pam": "PAM", "pap_psa": "PAP+PSA"}[ds]); d.append(x)
    save(pd.concat(d).round(4), f"Table_S8{sub}_MLPE_{fn}", [ML / f"{fn}_{ds}.tsv" for ds in ["all", "pam", "pap_psa"]])

# ---------------------------------------------------------------- S9 moments
MO = R / "25_robustness"


def best_rep(f):
    j = json.load(open(f)); reps = j["reps"] if isinstance(j["reps"], list) else ast.literal_eval(j["reps"])
    ok = [r for r in reps if "ll" in r]
    b = max(ok, key=lambda r: r["ll"])
    return j, b, len(ok), sum(abs(r["ll"] - b["ll"]) < 1 for r in ok)


d = []
for f in sorted((MO / "moments_fits").glob("*.json")):
    if f.stem.endswith("_G"):
        continue
    j, b, n, n1 = best_rep(f); stage = "first pass (20 starts)"
    fr = MO / "moments_refined" / f.name
    if fr.exists():
        j, b, n, n1 = best_rep(fr); stage = "refined (3 x 20 starts)"
    d.append(dict(pair=j["pair"], model=j["model"], k=j["n_params"], logL=round(b["ll"], 2), AIC=round(2 * j["n_params"] - 2 * b["ll"], 2),
                  fit_stage=stage, starts_ok=n, starts_within_1LL=n1, theta_per_site=float(f"{b['theta_per_site']:.4g}")))
s9 = pd.DataFrame(d)
s9["dAIC"] = (s9.AIC - s9.groupby("pair").AIC.transform("min")).round(2)
s9["akaike_weight"] = s9.groupby("pair").dAIC.transform(lambda v: np.exp(-v / 2) / np.exp(-v / 2).sum()).map(lambda z: float(f"{z:.3g}"))
s9 = s9.sort_values(["pair", "AIC"])
save(s9, "Table_S9a_moments_model_comparison", [MO / "moments_fits", MO / "moments_refined"], "constant-size models only (growth _G fits ignored); SC_2N2m and IM_2N2m from the refined runs")
d = []
for f in sorted((MO / "moments_refined").glob("*_SC_2N2m.json")) + sorted((MO / "moments_refined").glob("*_IM_2N2m.json")):
    j, b, n, n1 = best_rep(f)
    r = dict(pair=j["pair"], model=j["model"], logL=round(b["ll"], 3), theta=round(b["theta"], 2), theta_per_site=float(f"{b['theta_per_site']:.4g}"))
    r.update({k: float(f"{v:.4g}") for k, v in b["params"].items()})
    d.append(r)
save(pd.DataFrame(d), "Table_S9b_moments_parameters_best_models", sorted((MO / "moments_refined").glob("*_2N2m.json")),
     "moments units: nu relative to N_anc; times in 2*N_anc generations; m in 2*N_anc*m")

# ---------------------------------------------------------------- S10 null simulations
CN = MO / "class_null_snvonly"
CLS = ["divergence_with_gene_flow", "allopatric_selection", "recurrent_selection", "balancing_selection"]
d = []
for f in sorted(CN.glob("*_null.tsv")):
    head = open(f).readline().lstrip("# ").strip()
    meta = dict(kv.split("=", 1) for kv in re.findall(r"(\w+=\S+)", head.split(" params=")[0]))
    obs_f = Path(str(f).replace("_null.tsv", "_observed.tsv"))
    sim = pd.read_csv(f, sep="\t", comment="#"); obs = pd.read_csv(obs_f, sep="\t", comment="#")
    for tail, g in sim.groupby("tail"):
        o = obs[obs["tail"] == tail].iloc[0]
        for c in CLS:
            v = g[c]
            d.append(dict(pair=meta.get("pair"), null=("barrier/linked selection (2N2m)" if meta.get("mode") == "heterogeneous" else "homogeneous neutral"),
                          moments_model=meta.get("model"), mu_cv=meta.get("mu_cv"), rho_ratio=meta.get("rho_ratio"), tail=tail, class_=c,
                          observed=int(o[c]), sim_median=float(v.median()), sim_q025=round(float(v.quantile(.025)), 1), sim_q975=round(float(v.quantile(.975)), 1),
                          P_sim_ge_obs=round(float((v >= o[c]).mean()), 4), replicates=len(v), file=f.name))
s10 = pd.DataFrame(d).rename(columns={"class_": "class"})
save(s10, "Table_S10_null_simulation_class_counts", [CN], "all *_null.tsv in class_null_snvonly (single-base locus table); P = fraction of replicates with count >= observed")

# ---------------------------------------------------------------- S11 candidates
# 2026-12-16: S11 now = single-base-only manuscript classes (14 PAP-PSA balancing-like loci; built by
# scripts/195_build_table_S11_snvonly.py). The earlier Table_S11_candidate_genes.tsv (original classification,
# from manuscript_display_items Table_S2) is left on disk as superseded and is no longer written or put in the workbook.
cg = OUT / "Table_S11_candidate_genes_snvonly.tsv"
save(pd.read_csv(cg, sep="\t", dtype=str).fillna(""), "Table_S11_candidate_genes_snvonly", [cg],
     "14 PAP-PSA balancing-like windows, single-base-only locus table, nuclear central-25% classifier (Fig. 5); "
     "genes = nearest mRNA <= 10 kb; status_vs_previous_table marks added/dropped loci")

# ---------------------------------------------------------------- workbook
groups = {}
for name, src, note in SOURCES:
    m = re.match(r"Table_(S\d+)", name)
    if m:
        groups.setdefault(m.group(1), []).append((name, note))
with pd.ExcelWriter(OUT / "Appendix_S1_tables.xlsx") as xw:
    for key in sorted(groups, key=lambda k: int(k[1:])):
        row = 0
        for name, note in groups[key]:
            df = pd.read_csv(OUT / f"{name}.tsv", sep="\t")
            pd.DataFrame([[name.replace("_", " ") + (f"  [{note}]" if note else "")]]).to_excel(xw, sheet_name=f"Table {key}", startrow=row, index=False, header=False)
            df.to_excel(xw, sheet_name=f"Table {key}", startrow=row + 1, index=False)
            row += len(df) + 4
pd.DataFrame(SOURCES, columns=["table", "sources", "note"]).to_csv(OUT / "table_sources_190.tsv", sep="\t", index=False)
print(t1.to_string())
for n, s, no in SOURCES: print(n)
