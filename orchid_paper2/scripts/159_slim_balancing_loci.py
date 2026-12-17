#!/usr/bin/env python3
"""Forward simulation (SLiM 5) of RAD loci linked to a balanced polymorphism, under the
fitted two-population demography of one species pair (step 3 of the classifier check).

Design follows Fijarczyk et al. (2018, Proc B 285: 20181140): balancing selection as
symmetric overdominance (heterozygote fitness 1+s, both homozygotes 1), simulated in SLiM
under the empirically fitted demography with population sizes rescaled by a factor Q
(scaled N = N/Q, generations/Q, and mu, r, s and m multiplied by Q, which keeps the
population-scaled parameters theta, rho, Ns and Nm unchanged), plus a neutral run (s = 0)
to validate the SLiM demography against the msprime coalescent (script 158).
The linked-neutral-locus layout follows Roux et al. (2013, MBE 30: 435).

Each run simulates K independent segments (free recombination between segments). Each
segment carries one selected site and four non-overlapping RAD windows starting 0, 1, 5
and 20 kb from it; window length is drawn from the observed nuclear RAD loci of the pair.
Selection ages:
  ancient   balanced allele introduced at 50% in the ancestor 10*N_anc generations before
            the split (long-term balancing selection shared by both daughters)
  atsplit   balanced allele introduced at 50% on standing haplotypes at the split
Demography: AIC-best plain moments model (no 2m/2N components; or --model), i.e. the
best single-category fit to the average SFS;
growth (_G) models change daughter sizes exponentially from nu_b to nu.

Output: JSON with, per segment and window, the derived-allele positions carried by each
sampled haplosome (full sample: PAM 88, PAP 78, PSA 7 diploids), the window length, and
the final frequency of the balanced allele in each daughter population.
"""
import argparse, importlib.util, json, math, subprocess, tempfile, time
from pathlib import Path
import numpy as np

R = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("m158", R / "scripts/158_simulate_class_null_thresholds.py")
m158 = importlib.util.module_from_spec(spec); spec.loader.exec_module(m158)
SLIM = R / "envs/popgen/bin/slim"
DISTANCES = (0, 1000, 5000, 20000)


def build(model, p, mu, rho_ratio, Q, s, age, K, wlen, n1, n2, seed):
    NANC = int(round(m158.NREF / Q))
    core = model.split("_")[0]; growth = model.endswith("_G")
    G = lambda T: max(1, int(round(T * 2 * NANC)))
    tsplit = {"SI": p.get("T"), "IM": p.get("T"), "AM": (p.get("Tam", 0) + p.get("Ts", 0)),
              "SC": (p.get("Ts", 0) + p.get("Tsc", 0))}[core]
    TG = G(tsplit); BURN = 10 * NANC; SPLIT = BURN + 1; END = SPLIT + TG
    nu1, nu2 = p["nu1"], p["nu2"]; nu1b, nu2b = (p["nu1b"], p["nu2b"]) if growth else (nu1, nu2)
    mig = lambda M: M / (2 * NANC)                       # scaled per-generation migrant fraction
    m12, m21 = mig(p.get("m12", 0.0)), mig(p.get("m21", 0.0))
    # migration on/off generations (forward time)
    if core == "IM": on, off = SPLIT, END
    elif core == "SC": on, off = END - G(p["Tsc"]), END
    elif core == "AM": on, off = SPLIT, SPLIT + G(p["Tam"])
    else: on, off = END, END
    SEG = max(DISTANCES) + max(wlen) + 10
    rates, ends = [], []
    r = mu * rho_ratio * Q
    for k in range(K):
        if k < K - 1:
            rates += [r, 0.5]; ends += [(k + 1) * SEG - 2, (k + 1) * SEG - 1]
        else:
            rates += [r]; ends += [K * SEG - 1]
    sel = [k * SEG for k in range(K)]
    intro = 1 if age == "ancient" else SPLIT - 1
    S = s * Q
    eidos = f"""
initialize() {{
    setSeed({seed});
    initializeMutationRate({mu * Q:.6e});
    initializeMutationType("m1", 0.5, "f", 0.0);
    m1.convertToSubstitution = T;
    initializeMutationType("m2", 0.5, "f", 0.0);
    m2.convertToSubstitution = F;
    initializeGenomicElementType("g1", m1, 1.0);
    initializeGenomicElement(g1, 0, {K * SEG - 1});
    initializeRecombinationRate(c({','.join(f'{x:.6e}' for x in rates)}), c({','.join(map(str, ends))}));
}}
mutationEffect(m2) {{ if (homozygous) return 1.0; else return {1 + S:.6f}; }}
1 early() {{ sim.addSubpop("p0", {NANC}); }}
{intro} late() {{
    if ({S} > 0) {{
        for (pos in c({','.join(map(str, sel))})) {{
            hs = sample(p0.haplosomes, asInteger(p0.individualCount));
            hs.addNewDrawnMutation(m2, pos);
        }}
    }}
}}
{SPLIT} early() {{
    sim.addSubpopSplit("p1", {max(2, int(round(nu1b * NANC)))}, p0);
    sim.addSubpopSplit("p2", {max(2, int(round(nu2b * NANC)))}, p0);
    p0.setSubpopulationSize(0);
}}
{SPLIT}:{END} early() {{
    t = (community.tick - {SPLIT}) / {TG};
    if (community.tick > {SPLIT}) {{
        p1.setSubpopulationSize(max(2, asInteger(round({nu1b * NANC} * ({nu1 / nu1b}) ^ t))));
        p2.setSubpopulationSize(max(2, asInteger(round({nu2b * NANC} * ({nu2 / nu2b}) ^ t))));
    }}
    if (community.tick == {on}) {{ p1.setMigrationRates(p2, {m12:.6e}); p2.setMigrationRates(p1, {m21:.6e}); }}
    if (community.tick == {off} & {off} < {END}) {{ p1.setMigrationRates(p2, 0.0); p2.setMigrationRates(p1, 0.0); }}
}}
{END} late() {{
    out = c();
    for (pop in c(p1, p2)) {{
        inds = pop.sampleIndividuals(pop == p1 ? {n1} else {n2});
        for (h in inds.haplosomes)
            out = c(out, pop.name + "\\t" + paste(h.positionsOfMutationsOfType(m1), sep=","));
    }}
    for (pos in c({','.join(map(str, sel))})) {{
        mm = sim.mutations[sim.mutations.mutationType == m2 & sim.mutations.position == pos];
        f1 = size(mm) ? sim.mutationFrequencies(p1, mm) else 0.0;
        f2 = size(mm) ? sim.mutationFrequencies(p2, mm) else 0.0;
        out = c(out, "BAL\\t" + pos + "\\t" + f1 + "\\t" + f2);
    }}
    writeFile("OUTFILE", out);
}}
"""
    meta = dict(NANC=NANC, BURN=BURN, SPLIT=SPLIT, END=END, SEG=SEG, sel=sel, on=on, off=off, S_scaled=S)
    return eidos, meta


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("pair"); ap.add_argument("--fitdirs", nargs="+", required=True)
    ap.add_argument("--locus-table", required=True); ap.add_argument("--outdir", required=True)
    ap.add_argument("--s", type=float, required=True, help="heterozygote advantage (unscaled); 0 = neutral check")
    ap.add_argument("--age", choices=("ancient", "atsplit"), default="ancient")
    ap.add_argument("--Q", type=float, default=10.0); ap.add_argument("--K", type=int, default=10)
    ap.add_argument("--rho-ratio", type=float, default=1.0); ap.add_argument("--model", default=None)
    ap.add_argument("--run", type=int, required=True)
    a = ap.parse_args()
    aic, model, best, src = m158.pick_model(a.fitdirs, a.pair, a.model, plain=True)
    p = best["params"]; mu = best["theta_per_site"] / (4 * m158.NREF)
    g1, g2 = a.pair.split("-"); n1, n2 = m158.N[g1], m158.N[g2]
    _, lengths = m158.observed(a.locus_table, a.pair)
    rng = np.random.default_rng(1000003 * a.run + int(a.s * 1e6) + (7 if a.age == "atsplit" else 0) + sum(map(ord, a.pair)))
    pick = [lengths[i] for i in rng.integers(0, len(lengths), a.K)]
    wlen = [x[0] for x in pick]
    seed = int(rng.integers(1, 2**31 - 1))
    eidos, meta = build(model, p, mu, a.rho_ratio, a.Q, a.s, a.age, a.K, wlen, n1, n2, seed)
    out = Path(a.outdir); out.mkdir(parents=True, exist_ok=True)
    tag = f"{a.pair}_s{a.s:g}_{a.age}_Q{a.Q:g}_rho{a.rho_ratio:g}_run{a.run:03d}"
    with tempfile.TemporaryDirectory() as td:
        res = Path(td) / "res.txt"; sf = Path(td) / "run.slim"
        sf.write_text(eidos.replace("OUTFILE", str(res)))
        t0 = time.time()
        subprocess.run([str(SLIM), str(sf)], check=True, capture_output=True, text=True)
        lines = res.read_text().splitlines()
    haps = {"p1": [], "p2": []}; bal = []
    for ln in lines:
        f = ln.split("\t")
        if f[0] == "BAL": bal.append(dict(pos=int(f[1]), f1=float(f[2]), f2=float(f[3])))
        else: haps[f[0]].append(np.array([int(x) for x in f[1].split(",")], dtype=np.int64) if len(f) > 1 and f[1] else np.array([], dtype=np.int64))
    loci = []
    for k in range(a.K):
        for d in DISTANCES:
            lo = meta["sel"][k] + d; hi = lo + wlen[k]
            win = lambda v: v[(v >= lo) & (v < hi)]
            loci.append(dict(segment=k, distance=d, length=wlen[k], an_obs=[pick[k][1], pick[k][2]],
                             p1=[win(v).tolist() for v in haps["p1"]], p2=[win(v).tolist() for v in haps["p2"]],
                             bal_f1=bal[k]["f1"], bal_f2=bal[k]["f2"]))
    json.dump(dict(pair=a.pair, model=model, AIC=aic, source=src, s=a.s, age=a.age, Q=a.Q, rho_ratio=a.rho_ratio,
                   mu=mu, params=p, meta=meta, sec=round(time.time() - t0, 1), loci=loci),
              open(out / f"{tag}.json", "w"))
    print(tag, "sec", round(time.time() - t0, 1), "balanced freqs", [(round(b["f1"], 2), round(b["f2"], 2)) for b in bal])


if __name__ == "__main__":
    main()
