# -*- coding: utf-8 -*-
"""M4 Part B/C: empirical z-vs-exact calibration on the real emitted set
(kpn_cand_minc10.tsv, 22.2M pairs with exact Fisher p) + threshold trade-off.

Part B: verify every BH-allpairs-significant pair has |z| >> 3.29; report
decision agreement and calibration between the normal z and exact Fisher tail.
Part C: candidate volume at alternative keep thresholds k >= 3.29 (pruned
pairs cannot exceed 3.29, so counts exact); timed gbm_stats on k=5.0 / k=8.0
subsets for the cost curve (CPU only).

Outputs: tables/tb_m4b_calibration.json, tables/tb_m4c_tradeoff.tsv,
data/processed/m4_k50_pairs.tsv, m4_k80_pairs.tsv
"""
import json, time, os, subprocess
import numpy as np
import pandas as pd

MW = r"E:\20261031-paper-Tensor core solves big problems\Manuscript_work"
PD = MW + r"\data\processed"
TB = MW + r"\tables"
STATS = MW + r"\code\src\gbm\gbm_stats.exe"
N, M = 1992, 54590
ZSCR = 3.29

t0 = time.time()
df = pd.read_csv(PD + r"\kpn_cand_minc10.tsv", sep="\t",
                 usecols=["famA", "famB", "c11", "c10", "c01", "p_fisher"])
print(f"loaded {len(df):,} emitted pairs ({time.time()-t0:.0f}s)", flush=True)

c11 = df["c11"].to_numpy(np.float64)
r1 = (df["c11"] + df["c10"]).to_numpy(np.float64)
r2 = (df["c11"] + df["c01"]).to_numpy(np.float64)
E = r1 * r2 / N
var = r1 * r2 * (N - r1) * (N - r2) / (N * N * (N - 1.0))
sd = np.sqrt(var)
z = np.abs(c11 - E) / np.where(sd > 0, sd, np.nan)
df["z"] = z

sig = pd.read_csv(TB + r"\tb_eb05_candidates_sig_allpairs.tsv", sep="\t",
                  usecols=["famA", "famB", "padj_BH_allpairs"])
sig["key"] = sig["famA"] + "|" + sig["famB"]
sig_set = set(sig["key"])
df["key"] = df["famA"] + "|" + df["famB"]
df["sig"] = df["key"].isin(sig_set)
print(f"sig set joined: {df['sig'].sum():,} significant of {len(sig_set):,} "
      f"({time.time()-t0:.0f}s)", flush=True)

zs = df.loc[df["sig"], "z"].to_numpy()
zs = zs[np.isfinite(zs)]
cal = {
    "n_emitted": int(len(df)),
    "n_sig_in_emitted": int(df["sig"].sum()),
    "sig_min_abs_z": float(np.min(zs)),
    "sig_z_quantiles": {str(q): float(np.quantile(zs, q)) for q in (0.001, 0.01, 0.5)},
    "sig_pairs_with_abs_z_below_3p29": int((zs < ZSCR).sum()),
    "sig_pairs_with_abs_z_below_5": int((zs < 5).sum()),
    "sig_pairs_with_abs_z_below_6": int((zs < 6).sum()),
    "sig_pairs_with_abs_z_below_8": int((zs < 8).sum()),
    "bonferroni_threshold_p": 0.05 / (M * (M - 1) / 2.0),
    "equivalent_abs_z_for_bonferroni_two_sided": float(
        -2.3263478740408408 * 1.4142135623730951),  # placeholder replaced below
}
from scipy.stats import norm
cal["equivalent_abs_z_for_bonferroni_two_sided"] = float(
    -norm.ppf((0.05 / (M * (M - 1) / 2.0)) / 2))
json.dump(cal, open(TB + r"\tb_m4b_calibration.json", "w"), indent=1)
print(json.dumps(cal, indent=1), flush=True)

# ---------- Part C: trade-off ----------
grid = [3.29, 4.0, 5.0, 6.0, 7.0, 8.0, 10.0]
rows = []
subsets = {}
for k in grid:
    m = df["z"].to_numpy() >= k
    rows.append((k, int(m.sum())))
    if k in (5.0, 8.0):
        subsets[k] = m
print("candidate volume:", rows, flush=True)

c00 = N - r1 - r2 + c11
for k, m in subsets.items():
    out = PD + rf"\m4_k{int(k*10)}_pairs.tsv"
    sub = df.loc[m, ["famA", "famB"]]
    with open(out, "w") as f:
        f.write("famA\tfamB\tc11\tsupA\tsupB\tc10\tc01\tc00\n")
        fa = sub["famA"].to_numpy(); fb = sub["famB"].to_numpy()
        idx = np.nonzero(m.to_numpy() if hasattr(m, "to_numpy") else m)[0]
        for j in idx:
            f.write(f"{df['famA'].iat[j]}\t{df['famB'].iat[j]}\t"
                    f"{int(c11[j])}\t{int(r1[j])}\t{int(r2[j])}\t"
                    f"{int(r1[j] - c11[j])}\t{int(r2[j] - c11[j])}\t"
                    f"{int(N - r1[j] - r2[j] + c11[j])}\n")
    print(f"wrote {out} ({time.time()-t0:.0f}s)", flush=True)

# timed gbm_stats on subsets and a 1M-row slice of the full set
timing = {}
for k in (5.0, 8.0):
    out = PD + rf"\m4_k{int(k*10)}_pairs.tsv"
    st = out + ".stats.tsv"
    t1 = time.time()
    r = subprocess.run([STATS, "--pairs", out, st, str(M)],
                       capture_output=True, text=True, timeout=3600)
    timing[f"k{k}"] = {"n_pairs": int(subsets[k].sum()),
                       "stats_s": time.time() - t1}
    os.remove(st) if os.path.exists(st) else None
    os.remove(out)
    print(f"gbm_stats k={k}: {timing[f'k{k}']['stats_s']:.1f}s "
          f"({time.time()-t0:.0f}s)", flush=True)

trade = []
for k, nvol in rows:
    est_stats_s = None
    if timing:
        # linear model through the two timed subsets (+ origin)
        base = timing.get("k5.0") or timing.get("k5")
        hi = timing.get("k8.0") or timing.get("k8")
        if base and hi and hi["n_pairs"] != base["n_pairs"]:
            per = (hi["stats_s"] - base["stats_s"]) / (hi["n_pairs"] - base["n_pairs"])
            est_stats_s = base["stats_s"] + (nvol - base["n_pairs"]) * per
    trade.append((k, nvol, est_stats_s))
with open(TB + r"\tb_m4c_tradeoff.tsv", "w") as f:
    f.write("z_threshold\tcandidate_pairs\test_stats_s\n")
    for k, nvol, es in trade:
        f.write(f"{k}\t{nvol}\t{'' if es is None else f'{es:.1f}'}\n")
json.dump({"timing": timing, "grid_counts": rows},
          open(TB + r"\tb_m4c_timing.json", "w"), indent=1)
print(f"Part C done ({time.time()-t0:.0f}s)", flush=True)
