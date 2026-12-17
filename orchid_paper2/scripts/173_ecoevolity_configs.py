#!/usr/bin/env python3
"""Write ecoevolity configs (Oaks, Siler & Brown 2019 design, scaled to Phalaenopsis diversity).

10 sister/near-sister population pairs from the nuclear BEAST MCC tree (edge-disjoint paths, scripts/178), each population used once (28_ecoevolity/population_pairs.tsv), alignments from
28_ecoevolity/nexus_paper1_like_max5 (<= 5 individuals per population, fewest missing; all sites incl. constant; unphased diploid IUPAC).
Mutation rate fixed to 1 for all pairs (same genus; time in substitutions/site).
freq_1 fixed at 0.5 (recommended for nucleotide data recoded as biallelic).
Population size (Ne*mu) ~ Gamma(shape 2, mean 0.002): observed pi 0.0014-0.0060 -> Ne*mu 0.0004-0.0016.
Root relative size ~ Gamma(shape 100, mean 1) as Oaks et al. (2019).
Event-time prior Exponential(mean 0.002) [main]; 0.0005 and 0.01 sensitivity (net divergence
0.0005-0.0032 per site).  DP concentration (calibrated with dpprobs 1.1.2, 10 pairs, 200,000 draws):
  dp_indep : Gamma(1.1, scale 96.555)  p(k = 10) = 0.51 (no sharing)  [main; as Oaks main]
  dp_mean  : Gamma(1.5, scale 2.201)   prior mean 5 events
  dp_one   : Gamma(0.5, scale 1.18601) p(k = 1) = 0.50 (all shared)
MCMC: 150,000 generations, sample every 100 (Oaks et al. 2019); chains run as separate seeds.
"""
import os
import csv
from pathlib import Path
R = Path(os.environ.get("ORCHID_PROJECT_ROOT", "/gpfs/ycga/work/coughlan/ps2327/orchid_project") + "/orchid_paper2/28_ecoevolity")
pairs = [r["pair"] for r in csv.DictReader(open(R / "population_pairs.tsv"), delimiter="\t")]
DP = {"dp_indep": (1.1, 96.555), "dp_mean": (1.5, 2.201), "dp_one": (0.5, 1.18601)}
CONFIGS = {"main": ("dp_indep", 0.002), "time0005": ("dp_indep", 0.0005), "time01": ("dp_indep", 0.01),
           "dpmean": ("dp_mean", 0.002), "dpone": ("dp_one", 0.002)}
out = R / "configs"; out.mkdir(exist_ok=True)
for name, (dp, tmean) in CONFIGS.items():
    sh, sc = DP[dp]
    comps = "\n".join(f"- comparison:\n    path: {R}/nexus_paper1_like_max5/{p}.nex" for p in pairs)
    (out / f"{name}.yml").write_text(f"""---
event_model_prior:
    dirichlet_process:
        parameters:
            concentration:
                estimate: true
                prior:
                    gamma_distribution:
                        shape: {sh}
                        scale: {sc}
event_time_prior:
    exponential_distribution:
        mean: {tmean}
mcmc_settings:
    chain_length: 150000
    sample_frequency: 100
global_comparison_settings:
    ploidy: 2
    genotypes_are_diploid: true
    markers_are_dominant: false
    population_name_delimiter: " "   # NCL reads "_" in NEXUS labels as a space
    population_name_is_prefix: false
    constant_sites_removed: false
    equal_population_sizes: false
    parameters:
        population_size:
            estimate: true
            prior:
                gamma_distribution:
                    shape: 2.0
                    mean: 0.002
        root_relative_population_size:
            estimate: true
            prior:
                gamma_distribution:
                    shape: 100.0
                    mean: 1.0
        freq_1:
            value: 0.5
            estimate: false
        mutation_rate:
            value: 1.0
            estimate: false
comparisons:
{comps}
""")
    print(name, dp, tmean)
