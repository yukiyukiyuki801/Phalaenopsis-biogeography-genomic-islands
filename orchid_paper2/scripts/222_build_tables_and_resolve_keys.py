#!/usr/bin/env python3
"""Build supplementary tables and Supporting Data, and resolve citation keys (2026-12-16).

Author rules: supplementary tables have no lettered panels (one table per number, numbered by first
citation); large tables go to Supporting Data files (Data S#), not to tables; tables use three
horizontal rules only, first column left-aligned, other columns centred.

Text sources cite tables with keys {T:name} or {D:name} (the prefix is informal; the kind is set
in DEFS). This script scans Methods, Results, Appendix S1 Supplementary Methods, Supplementary
Results and the figure captions in that order, numbers Tables S# and Data S# by first citation, writes
  tables/Appendix_S1_tables_v2.xlsx      one sheet per table, caption in row 1
  supporting_data/Data_S#_<name>.xlsx    one workbook per Data S file
  build/*.md                             text with keys replaced by "Table S#" / "Data S#"
  build/table_data_numbering.tsv
Run with a Python that has openpyxl (miniconda3/envs/feems_e)."""
import os
import csv, re, sys
from pathlib import Path
import openpyxl
from openpyxl.styles import Border, Side, Alignment, Font

J = Path(os.environ.get("ORCHID_PROJECT_ROOT", "/gpfs/ycga/work/coughlan/ps2327/orchid_project") + "/orchid_paper2/display_sources")
T = J / "tables"
(J / "build").mkdir(exist_ok=True); (J / "supporting_data").mkdir(exist_ok=True)
TEXTS = ["02_methods.md", "03_results.md", "04_appendix_S1_supplementary_methods_v1.md",
         "04b_appendix_S1_supplementary_results_v1.md", "captions_final.md"]


def rd(name):
    with open(T / name) as f:
        return list(csv.reader(f, delimiter="\t"))


def pick(rows, cols, names=None, keep=lambda r: True):
    h = rows[0]; idx = [h.index(c) for c in cols]
    out = [names or cols]
    for r in rows[1:]:
        d = dict(zip(h, r))
        if keep(d):
            out.append([r[i] for i in idx])
    return out


def node_ages():
    g, z = rd("Table_S3d_givnish_node_ages_support_HPD.tsv"), rd("Table_S3e_zhang_node_ages_support_HPD.tsv")
    gh, zh = g[0], z[0]
    zmap = {frozenset(dict(zip(zh, r))["descendants"].split(",")): dict(zip(zh, r)) for r in z[1:]}
    out = [["Node", "Number of tips", "Descendant populations", "Posterior probability",
            "Givnish median age, Ma (95% HPD)", "Zhang median age, Ma (95% HPD)"]]
    f = lambda d: f"{float(d['CAheight_median']):.2f} ({float(d['CAheight_hpd95_low']):.2f}–{float(d['CAheight_hpd95_high']):.2f})"
    for r in g[1:]:
        d = dict(zip(gh, r)); zd = zmap.get(frozenset(d["descendants"].split(",")))
        out.append([d["node"], d["n_descendants"], d["descendants"].replace(",", ", "), d["posterior"], f(d), f(zd) if zd else "–"])
    return out


NODE_NAMES = {"all_tips": "Ingroup crown", "root_child_clade_9_tips": "Northern *P. aphrodite* clade (9 populations)",
              "root_child_clade_20_tips": "Southern clade (20 populations)", "PAM_MRCA": "*P. amabilis* crown"}


def node_ranges():
    rows = rd("Table_S4c_major_node_ancestral_ranges.tsv"); h = rows[0]
    out = [["Calibration", "Node", "Rank", "Ancestral range", "Probability"]]
    for r in rows[1:]:
        d = dict(zip(h, r))
        if d["focal_node"] in NODE_NAMES:
            out.append([d["calibration"].capitalize(), NODE_NAMES[d["focal_node"]], d["rank"], d["ancestral_range"].replace("-", "–"), f"{float(d['probability']):.2f}"])
    return out


def enm_models():
    m, p = rd("Table_S7b_ENM_selected_model.tsv"), rd("Table_S7c_ENM_selected_predictors.tsv")
    preds = {}
    for r in p[1:]:
        preds.setdefault(r[0], []).append(r[1].upper().replace("BIO", "BIO"))
    h = m[0]; out = [["Dataset", "Feature classes", "Regularization multiplier", "Training AUC", "Validation AUC (SD)", "10% omission rate (SD)", "Predictors"]]
    for r in m[1:]:
        d = dict(zip(h, r))
        out.append([d["dataset"], d["fc"], d["rm"], f"{float(d['auc.train']):.2f}", f"{float(d['auc.val.avg']):.2f} ({float(d['auc.val.sd']):.2f})",
                    f"{float(d['or.10p.avg']):.2f} ({float(d['or.10p.sd']):.2f})", ", ".join(preds.get(d["dataset"], []))])
    return out


def candidates():
    return pick(rd("Table_S11_candidate_genes_snvonly.tsv"),
                ["locus_id", "also_balancing_like_in", "nearest_mrna_distance_bp", "orchid_gene", "arabidopsis_symbols", "putative_function_summary"],
                ["Locus", "Also balancing-like in", "Distance to nearest mRNA (bp)", "Orchid gene", "*Arabidopsis* homolog", "Putative function"],
                keep=lambda d: d["status_vs_previous_table"] != "dropped")


# kind, title/caption, builder (list of rows) or list of (sheet, tsv) for data
DEFS = {
 "sampling": ("T", "Populations of the *Phalaenopsis amabilis* complex analyzed in the Indo-Australian Archipelago. Species, island, Pleistocene aggregate island complex (PAIC) or LGM landmass, BioGeoBEARS area, coordinates, sample sizes in each dataset, ecoevolity pair and BA3-SNPs analysis unit.",
              lambda: pick(rd("Table_S1a_populations_and_sampling.tsv"), ["population", "species", "island", "LGM_landmass_PAIC", "BioGeoBEARS_area_name", "lat", "lon", "n_SNP_matrix_170", "n_BEAST_consensus_tip", "ecoevolity_pair", "BA3_unit"],
                           ["Population", "Species", "Island", "PAIC or LGM landmass", "BioGeoBEARS area", "Latitude", "Longitude", "Individuals (SNP matrix)", "Individuals (BEAST consensus)", "ecoevolity pair", "BA3 unit"])),
 "datasets": ("T", "Analytical datasets. Individuals, units, markers and site types used in each analysis.", lambda: rd("Table_S1b_analytical_datasets.tsv")),
 "node_ages": ("T", "Node ages of the nuclear BEAST MCC tree. Common-ancestor median ages and 95% highest posterior density (HPD) intervals under the Givnish and Zhang calibrations, with posterior clade probabilities (Givnish).", node_ages),
 "node_ranges": ("T", "Ancestral ranges at major nodes. The three most probable ranges under DIVALIKE+J+*w* with adjacency multipliers on the MCC tree of each calibration.", node_ranges),
 "bsm_events": ("T", "Biogeographic stochastic mapping (100 maps) of the *Phalaenopsis amabilis* complex under the best model (DIVALIKE+J+*w*, adjacency multipliers) on the Givnish- and Zhang-calibrated nuclear MCC trees. Mean and standard deviation (SD) of the number of each event type per map and percentage of all events.", lambda: rd("Table_bsm_event_counts.tsv")),
 "range_states": ("T", "Range states allowed in the BioGeoBEARS analyses. Maximum range size three; only geographically adjacent combinations; identical for both calibrations.", lambda: rd("Table_S4f_allowed_range_states.tsv")),
 "dsuite_geography": ("T", "Test of whether excess allele sharing involves the geographically closer population. Spearman correlation between the *f*~4~-ratio and the log ratio of geographic distances, and the fraction of significant trios pointing to the closer population, against permutations of population coordinates.", lambda: rd("Table_S5c_Dsuite_geography_test.tsv")),
 "ecoevolity_pairs": ("T", "Population pairs and data used in ecoevolity. Gap separating each pair, LGM land connection, individuals available and used, alignment size, missing data, within-population diversity and divergence.", lambda: rd("Table_S6a_ecoevolity_pairs_and_data.tsv")),
 "ecoevolity_priors": ("T", "ecoevolity prior settings. Main analysis and four sensitivity analyses.", lambda: rd("Table_S6b_ecoevolity_priors.tsv")),
 "enm_models": ("T", "Selected MaxEnt models. Feature classes, regularization multiplier, performance and predictors for all populations and each lineage.", enm_models),
 "enm_projection": ("T", "Projected climatic suitability through time. Number of suitable cells (10th-percentile training threshold) and correlation with present suitability for each period and dataset.", lambda: rd("Table_S7d_ENM_projection_summary.tsv")),
 "mlpe_commonality": ("T", "Commonality analysis of two-predictor MLPE models. Total, unique and common variance explained.", lambda: rd("Table_S8b_MLPE_commonality.tsv")),
 "moments": ("T", "Comparison of refined demographic models in moments. Secondary contact (SC) and isolation with migration (IM) with heterogeneous effective size (2N) and migration (2m) for each species pair.",
             lambda: pick(rd("Table_S9a_moments_model_comparison.tsv"), ["pair", "model", "k", "logL", "AIC", "dAIC", "akaike_weight"], ["Species pair", "Model", "Parameters", "log-likelihood", "AIC", "ΔAIC", "Akaike weight"], keep=lambda d: "refined" in d["fit_stage"])),
 "moments_params": ("T", "Parameter estimates of the best demographic model for each species pair (moments units).", lambda: rd("Table_S9b_moments_parameters_best_models.tsv")),
 "candidate_genes": ("T", "Balancing-like candidate loci in *P. aphrodite*–*P. sanderiana*. Nearest annotated gene within 10 kb and *Arabidopsis* homolog; proximity does not establish a causal gene or selection.", candidates),
 # Supporting Data
 "beast_chains": ("D", "BEAST chain summaries for both calibrations.", [("chains", "Table_S2b_BEAST_chain_summary.tsv")]),
 "beast_diagnostics": ("D", "BEAST scalar convergence diagnostics (rank-normalized R-hat, bulk and tail ESS).", [("diagnostics", "Table_S2a_BEAST_nuclear_ORC_scalar_diagnostics.tsv")]),
 "mcmctree_diagnostics": ("D", "MCMCTree dating of 353 single-copy nuclear orthologues from ten taxa (eight orchids including the *Phalaenopsis amabilis* complex, *Asparagus* and rice) under the Givnish and Zhang secondary-calibration sets: convergence diagnostics and posterior node ages (Ma; median, mean and 95% interval).", [("convergence", "Table_S2c_orthologue_MCMCTree_diagnostics.tsv"), ("node_ages_givnish", "MCMCTree_givnish_node_ages.tsv"), ("node_ages_zhang", "MCMCTree_zhang_node_ages.tsv")]),
 "ba3_diagnostics": ("D", "BA3-SNPs recent migration among 18 analysis units of the *Phalaenopsis amabilis* complex (Indo-Australian Archipelago): posterior summaries for all 306 directional migration rates and 18 self-retention rates (pooled median, mean, SD and 95% credible interval, rank-normalized split R-hat, bulk ESS, range of chain-specific medians and convergence flags) after burn-ins of 1 and 8 million iterations.", [("burnin_1M", "BA3_burnin1M_pooled.tsv"), ("burnin_8M", "BA3_burnin8M_pooled.tsv")]),
 "clade_freqs": ("D", "BEAST clade frequencies, species monophyly by chain and among-chain agreement of majority-rule clades.", [("clade_frequencies", "Table_S3a_BEAST_clade_frequencies.tsv"), ("monophyly", "Table_S3b_lineage_monophyly.tsv"), ("chain_agreement", "Table_S3c_chain_topology_agreement.tsv")]),
 "biogeobears_mcc": ("D", "All 24 BioGeoBEARS models fitted to the MCC trees.", [("all24_MCC", "Table_S4a_BioGeoBEARS_all24_MCC.tsv")]),
 "biogeobears_posterior": ("D", "BioGeoBEARS model selection on 100 posterior trees per calibration.", [("posterior_trees", "Table_S4b_BioGeoBEARS_posterior_tree_summary.tsv")]),
 "area_pairs": ("D", "Area pairs, adjacency and LGM connectivity used to build the dispersal-multiplier matrices.", [("area_pairs", "Table_S4e_area_pairs_LGM_connectivity.tsv")]),
 "dsuite_trios": ("D", "Dsuite trios with significant excess allele sharing (BH *q* < 0.05).", [("significant_trios", "Table_S5a_Dsuite_significant_trios_min3.tsv")]),
 "dsuite_links": ("D", "Interspecific links in the f-branch statistic.", [("interspecific_links", "Table_S5b_Dsuite_interspecific_links.tsv")]),
 "ecoevolity_results": ("D", "ecoevolity results for the ten population pairs under the main and four sensitivity priors: convergence, divergence times (τ, substitutions per site × 10⁻³), posterior and prior probabilities of the number of divergence events, the most probable event models and the posterior probability that each two pairs share a divergence.",
                        [("convergence", "Table_S6c_ecoevolity_convergence.tsv"), ("divergence_times", "Table_S6d_ecoevolity_divergence_times.tsv"), ("number_of_events", "Table_S6e_ecoevolity_number_of_events.tsv"), ("top_models", "Table_S6f_ecoevolity_top_event_models.tsv"), ("coassignment", "Table_S6g_ecoevolity_coassignment.tsv")]),
 "enm_tuning": ("D", "ENMeval tuning results for all feature-class and regularization combinations.", [("enmeval", "Table_S7a_ENM_enmeval_results.tsv")]),
 "mlpe_models": ("D", "All MLPE models, ranked by AICc, with resampling support.", [("mlpe", "Table_S8a_MLPE_mlpe.tsv")]),
 "mlpe_correlations": ("D", "Correlations among landscape distance predictors.", [("correlations", "Table_S8c_MLPE_predictor_correlations.tsv")]),
 "null_counts": ("D", "Observed and simulated signature-class counts under the demographic nulls.", [("class_counts", "Table_S10_null_simulation_class_counts.tsv")]),
}

KEY = re.compile(r"\{[TD]:([a-z_0-9]+)\}")
order = {"T": [], "D": []}
for f in TEXTS:
    for k in KEY.findall((J / f).read_text()):
        if k not in DEFS:
            sys.exit(f"unknown key {k} in {f}")
        kind = DEFS[k][0]
        if k not in order[kind]:
            order[kind].append(k)
uncited = [k for k in DEFS if k not in order["T"] + order["D"]]
num = {k: f"Table S{i+1}" for i, k in enumerate(order["T"])}
num.update({k: f"Data S{i+1}" for i, k in enumerate(order["D"])})
for f in TEXTS:
    s = KEY.sub(lambda m: num[m.group(1)], (J / f).read_text())
    (J / "build" / f).write_text(s)
with open(J / "build/table_data_numbering.tsv", "w") as fo:
    fo.write("number\tkey\ttitle\n")
    for k in order["T"] + order["D"]:
        fo.write(f"{num[k]}\t{k}\t{DEFS[k][1]}\n")

# ---- tables workbook (three-line format)
thin = Side(style="thin")
wb = openpyxl.Workbook(); wb.remove(wb.active)
for k in order["T"]:
    rows = DEFS[k][2]()
    ws = wb.create_sheet(num[k])
    ws.cell(1, 1, f"{num[k]}. {re.sub(r'[*~^]', '', DEFS[k][1])}").font = Font(bold=False)
    for i, r in enumerate(rows):
        for j, v in enumerate(r):
            try:
                v = float(v) if re.fullmatch(r"-?\d+(\.\d+)?(e-?\d+)?", v) else v
                v = int(v) if isinstance(v, float) and v.is_integer() and "." not in r[j] else v
            except Exception:
                pass
            c = ws.cell(3 + i, 1 + j, re.sub(r"[*~^]", "", v) if isinstance(v, str) else ("" if v is None else v))
            if isinstance(v, float) and "." in r[j] and "e" not in r[j].lower():
                c.number_format = "0." + "0" * len(r[j].split(".")[1])
            c.alignment = Alignment(horizontal="left" if j == 0 else "center", vertical="top", wrap_text=True)
            top = thin if i in (0, 1) else None
            bottom = thin if i == len(rows) - 1 else None
            c.border = Border(top=top, bottom=bottom)
            if i == 0:
                c.font = Font(bold=True)
    for j in range(len(rows[0])):
        ws.column_dimensions[openpyxl.utils.get_column_letter(j + 1)].width = min(45, max(10, max(len(str(r[j])) for r in rows) + 2))
wb.save(T / "Appendix_S1_tables_v2.xlsx")

# ---- supporting data
for old in (J / "supporting_data").glob("Data_S*.xlsx"):
    old.unlink()
for k in order["D"]:
    wb = openpyxl.Workbook(); wb.remove(wb.active)
    for sheet, tsv in DEFS[k][2]:
        ws = wb.create_sheet(sheet)
        for r in rd(tsv):
            ws.append(r)
    wb.save(J / "supporting_data" / f"{num[k].replace(' ', '_')}_{k}.xlsx")

print("Tables:", [(num[k], k) for k in order["T"]])
print("Data:", [(num[k], k) for k in order["D"]])
print("UNCITED:", uncited)
