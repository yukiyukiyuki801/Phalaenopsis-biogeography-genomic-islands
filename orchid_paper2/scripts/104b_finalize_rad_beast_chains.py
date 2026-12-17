#!/usr/bin/env python3
"""Finalize BEAST 2 chains: truncate, de-duplicate, burn-in, diagnostics, merged trees.

Generalised replacement for 104_finalize_rad_beast_unconstrained_60m.py (review area 02, F2-F4).
Run-specific settings come from the arguments; nothing about the run is hard-coded.

Per chain:
  * rows/trees with state > --max-state are dropped (a BEAST 2 `-resume` continues for a
    further chainLength, so a resumed chain can run past the intended length);
  * duplicate states are removed, keeping the first occurrence, and reported; a partially
    written final line (from a live or killed run) is ignored;
  * burn-in = --burnin-frac x (last retained state of that chain), applied to both log and trees.
Diagnostics follow Vehtari et al. (2021, Bayesian Analysis 16:667): rank-normalised split-R-hat
(max of bulk and folded), bulk-ESS and tail-ESS (5%/95% quantile indicators), using the
ArviZ 0.x algorithm (biased FFT autocovariance, Geyer initial positive + monotone sequences),
reimplemented here because ArviZ is not installed. Chains must have equal post-burn-in length
for these statistics, so the LAST n_min post-burn-in samples of each chain are used
(n_min = shortest chain); the count is written to the chain summary.
"""
import argparse, json, re, sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import rankdata, norm

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--run-dir", required=True, type=Path)
ap.add_argument("--scenarios", nargs="+", required=True)
ap.add_argument("--chains", nargs="+", required=True, type=int)
ap.add_argument("--chain-dir-template", default="{run_dir}/{scenario}/chain{chain}",
                help="python format string; fields run_dir, scenario, chain")
ap.add_argument("--log-glob", default="*.log")
ap.add_argument("--trees-glob", default="*.trees")
ap.add_argument("--burnin-frac", required=True, type=float)
ap.add_argument("--max-state", required=True, type=int, help="truncate each chain at this state (e.g. 100000000)")
ap.add_argument("--log-every", required=True, type=int, help="expected logging interval; checked")
ap.add_argument("--allow-partial", action="store_true",
                help="allow chains that have not reached --max-state (test runs only)")
ap.add_argument("--out-dir", required=True, type=Path)
a = ap.parse_args()
if not 0 <= a.burnin_frac < 1:
    sys.exit("--burnin-frac must be in [0,1)")
a.out_dir.mkdir(parents=True, exist_ok=True)


def die(msg):
    sys.exit("ERROR: " + msg)


# ----------------------------------------------------------------- diagnostics (Vehtari 2021)
def _autocov(x):
    """Biased autocovariance along axis 1 (ArviZ _autocov)."""
    n = x.shape[1]
    m = 1 << (2 * n - 1).bit_length()
    y = x - x.mean(axis=1, keepdims=True)
    f = np.fft.rfft(y, n=m, axis=1)
    return np.fft.irfft(f * np.conjugate(f), n=m, axis=1)[:, :n] / n


def _ess(x):
    x = np.asarray(x, float)
    if not np.all(np.isfinite(x)):
        return np.nan
    if x.max() - x.min() < np.finfo(float).resolution:
        return float(x.size)
    m, n = x.shape
    acov = _autocov(x)
    chain_mean = x.mean(axis=1)
    mean_var = acov[:, 0].mean() * n / (n - 1.0)
    var_plus = mean_var * (n - 1.0) / n
    if m > 1:
        var_plus += np.var(chain_mean, ddof=1)
    rho = np.zeros(n)
    rho_even = 1.0
    rho[0] = rho_even
    rho_odd = 1.0 - (mean_var - acov[:, 1].mean()) / var_plus
    rho[1] = rho_odd
    t = 1
    while t < n - 3 and (rho_even + rho_odd) > 0.0:
        rho_even = 1.0 - (mean_var - acov[:, t + 1].mean()) / var_plus
        rho_odd = 1.0 - (mean_var - acov[:, t + 2].mean()) / var_plus
        if rho_even + rho_odd >= 0:
            rho[t + 1] = rho_even
            rho[t + 2] = rho_odd
        t += 2
    max_t = t - 2
    if rho_even > 0:
        rho[max_t + 1] = rho_even
    t = 1
    while t <= max_t - 2:
        if rho[t + 1] + rho[t + 2] > rho[t - 1] + rho[t]:
            rho[t + 1] = (rho[t - 1] + rho[t]) / 2.0
            rho[t + 2] = rho[t + 1]
        t += 2
    ess = m * n
    tau = -1.0 + 2.0 * rho[: max_t + 1].sum() + rho[max_t + 1: max_t + 2].sum()
    tau = max(tau, 1 / np.log10(ess))
    return np.nan if np.isnan(rho).any() else ess / tau


def _split(x):
    h = x.shape[1] // 2
    return np.concatenate([x[:, :h], x[:, -h:]], axis=0)


def _z(x):
    r = rankdata(x, method="average").reshape(x.shape)
    return norm.ppf((r - 0.375) / (x.size + 0.25))


def _rhat(x):
    n = x.shape[1]
    w = np.var(x, axis=1, ddof=1).mean()
    if w == 0:
        return np.nan
    b = n * np.var(x.mean(axis=1), ddof=1)
    return float(np.sqrt((b / w + n - 1) / n))


def ess_bulk(x):
    return _ess(_z(_split(x)))


def ess_tail(x):
    q05, q95 = np.quantile(x, [0.05, 0.95])
    return min(_ess(_split((x <= q05).astype(float))), _ess(_split((x <= q95).astype(float))))


def rhat_rank(x):
    if x.max() - x.min() < np.finfo(float).resolution:
        return np.nan
    bulk = _rhat(_z(_split(x)))
    tail = _rhat(_z(_split(np.abs(x - np.median(x)))))
    return max(bulk, tail)


# ----------------------------------------------------------------- reading chains
def one(pattern_dir, glob):
    hits = sorted(pattern_dir.glob(glob))
    hits = [h for h in hits if not h.name.endswith(".bu")]
    if len(hits) != 1:
        die(f"expected exactly one {glob} in {pattern_dir}, found {[h.name for h in hits]}")
    return hits[0]


def read_log(path):
    lines = [l for l in open(path) if not l.startswith("#")]
    header = lines[0].rstrip("\n").split("\t")
    rows, partial = [], 0
    for l in lines[1:]:
        f = l.rstrip("\n").split("\t")
        if len(f) != len(header) or not l.endswith("\n"):
            partial += 1
            continue
        rows.append(f)
    x = pd.DataFrame(rows, columns=header).apply(pd.to_numeric, errors="coerce")
    bad = x.isna().any(axis=1)
    partial += int(bad.sum())
    return x[~bad].copy(), partial


def tree_header(path):
    out = []
    for l in open(path):
        if l.startswith("tree STATE_"):
            break
        out.append(l)
    return out


def translate_block(header_lines):
    txt = "".join(header_lines)
    m = re.search(r"Translate(.*?);", txt, flags=re.S | re.I)
    return m.group(1).strip() if m else ""


settings = vars(a).copy()
settings = {k: str(v) for k, v in settings.items()}
(a.out_dir / "run_settings.json").write_text(json.dumps(settings, indent=1) + "\n")

for s in a.scenarios:
    chain_rows, logs, tree_sets = [], {}, {}
    headers = {}
    for c in a.chains:
        d = Path(a.chain_dir_template.format(run_dir=a.run_dir, scenario=s, chain=c))
        if not d.is_dir():
            die(f"missing chain directory {d}")
        lf, tf = one(d, a.log_glob), one(d, a.trees_glob)
        x, partial = read_log(lf)
        n_raw = len(x)
        x = x[x.Sample <= a.max_state]
        n_trunc = n_raw - len(x)
        dup = int(x.Sample.duplicated().sum())
        x = x.drop_duplicates("Sample", keep="first").sort_values("Sample", kind="stable")
        steps = np.diff(x.Sample.to_numpy())
        gaps = int((steps != a.log_every).sum())
        last = int(x.Sample.max())
        if last < a.max_state and not a.allow_partial:
            die(f"{s} chain{c} ends at state {last} < --max-state {a.max_state}; resume it or pass --allow-partial")
        burn = int(round(a.burnin_frac * last))
        post = x[x.Sample >= burn].copy()
        post.insert(0, "chain", c)
        logs[c] = post
        # trees
        hdr = tree_header(tf)
        headers[c] = translate_block(hdr)
        trees, seen, tdup, tpart, ttrunc = [], set(), 0, 0, 0
        for l in open(tf):
            if not l.startswith("tree STATE_"):
                continue
            if not l.rstrip().endswith(";"):
                tpart += 1
                continue
            st = int(re.match(r"tree STATE_(\d+)", l).group(1))
            if st > a.max_state:
                ttrunc += 1
                continue
            if st in seen:
                tdup += 1
                continue
            seen.add(st)
            if st >= burn:
                trees.append((st, l))
        tree_sets[c] = (hdr, trees)
        chain_rows.append(dict(scenario=s, chain=c, log=str(lf), trees=str(tf), log_rows_read=n_raw,
                               log_partial_or_nan_rows_dropped=partial, log_rows_beyond_max_state=n_trunc,
                               log_duplicate_states_dropped=dup, log_interval_irregularities=gaps,
                               last_state=last, reached_max_state=last >= a.max_state,
                               burnin_state=burn, postburn_log_rows=len(post),
                               tree_partial_lines=tpart, trees_beyond_max_state=ttrunc,
                               tree_duplicate_states_dropped=tdup, postburn_trees=len(trees)))
        if dup or tdup:
            print(f"WARNING {s} chain{c}: dropped {dup} duplicate log states and {tdup} duplicate tree states", file=sys.stderr)
        if gaps:
            print(f"WARNING {s} chain{c}: {gaps} logging intervals differ from {a.log_every}", file=sys.stderr)
    if len(set(headers.values())) != 1:
        die(f"{s}: tree-file translate tables differ between chains")
    # ---- diagnostics on equal-length tails
    n_min = min(len(v) for v in logs.values())
    if n_min < 20:
        die(f"{s}: only {n_min} post-burn-in samples in the shortest chain")
    cols = [p for p in logs[a.chains[0]].columns if p not in ("chain", "Sample")]
    rows = []
    for p in cols:
        arr = np.stack([logs[c][p].to_numpy(float)[-n_min:] for c in a.chains])
        pooled_all = np.concatenate([logs[c][p].to_numpy(float) for c in a.chains])
        r = dict(parameter=p, mean=pooled_all.mean(), median=np.median(pooled_all),
                 q025=np.quantile(pooled_all, .025), q975=np.quantile(pooled_all, .975),
                 ess_bulk=ess_bulk(arr), ess_tail=ess_tail(arr), rhat_rank=rhat_rank(arr))
        for i, c in enumerate(a.chains):
            r[f"ess_bulk_chain{c}"] = ess_bulk(arr[i:i + 1])
        r["min_chain_ess_bulk"] = min(r[f"ess_bulk_chain{c}"] for c in a.chains)
        r["constant"] = bool(np.ptp(pooled_all) == 0)
        r["n_draws_per_chain_used"] = n_min
        rows.append(r)
    pd.DataFrame(rows).to_csv(a.out_dir / f"{s}_scalar_diagnostics.tsv", sep="\t", index=False)
    for c in a.chains:
        logs[c].to_csv(a.out_dir / f"{s}_chain{c}_postburn.log", sep="\t", index=False)
    cs = pd.DataFrame(chain_rows)
    cs["n_draws_per_chain_for_diagnostics"] = n_min
    cs.to_csv(a.out_dir / f"{s}_chain_summary.tsv", sep="\t", index=False)
    # ---- merged trees + index
    out = a.out_dir / f"{s}_merged_postburn.trees"
    idx = []
    with open(out, "w") as h:
        h.writelines(tree_sets[a.chains[0]][0])
        n = 0
        for c in a.chains:
            for st, l in tree_sets[c][1]:
                h.write(re.sub(r"tree STATE_\d+", f"tree STATE_{n}", l, count=1))
                idx.append((n, c, st))
                n += 1
        h.write("End;\n")
    pd.DataFrame(idx, columns=["merged_index", "chain", "original_state"]).to_csv(
        a.out_dir / f"{s}_merged_tree_index.tsv", sep="\t", index=False)
    print(f"{s}: chains {a.chains}; post-burn-in trees {n}; draws/chain used for diagnostics {n_min}")
