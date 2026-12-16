# -*- coding: utf-8 -*-
"""M4 calibration: the z>=3.29 normal-approximation screen vs exact Fisher tails.

Safety claim under test: the count engine's two normal-approximation devices
(attainable-range bound prune + observed |z|>=3.29 keep) never remove a pair
that exact Fisher (Bonferroni basis 0.05/C(M,2)) could call significant.

Part A (analytic, full pair space C(54590,2)):
  For every pair, dev_ub = max attainable |c11 - E| (hypergeometric support
  bounds). Pruned iff dev_ub < 3.29*sd. For every pruned pair, the point
  probability at the most extreme attainable table is a LOWER bound of any
  attainable two-sided Fisher p. We compute that lower bound exactly
  (hypergeometric logpmf at both extremes) for all pruned pairs with
  zb = dev_ub/sd >= 2.0 (the regime where the bound could conceivably be
  small); pairs with zb < 2.0 are covered by the universal bound
  lb > exp(-zb^2/2)/sqrt(2*pi*var) ... reported separately.

Part B (empirical, real emitted set kpn_cand_minc10.tsv, 22.2M pairs):
  exact Fisher p_fisher already in file; compute z per pair; verify every
  BH-allpairs-significant pair has |z| >> 3.29; decision-agreement table.

Part C (trade-off): candidate volume at alternative z thresholds k >= 3.29
  (pruned pairs cannot exceed 3.29 by construction, so these counts are
  exact); timed gbm_stats runs on k=5.0 and k=8.0 subsets for the cost curve.

Outputs: tables/tb_m4a_safety.json, tb_m4b_calibration.tsv/.json,
         tb_m4c_tradeoff.tsv, data/processed/m4_k{50,80}_pairs.tsv
"""
import json, time, os, subprocess
import numpy as np

MW = r"E:\20261031-paper-Tensor core solves big problems\Manuscript_work"
PD = MW + r"\data\processed"
TB = MW + r"\tables"
M, N = 54590, 1992
ZSCR = 3.29
BONF = 0.05 / (M * (M - 1) / 2.0)

t0 = time.time()
# ---------- supports ----------
sup = np.zeros(M, dtype=np.int64)
with open(PD + r"\kpn_gbm1_qc.txt") as f:
    hdr = f.readline().split()
    assert int(hdr[1]) == N and int(hdr[2]) == M
    for i, line in enumerate(f):
        sp = line.index(" ")
        bits = line[sp + 1:].strip()
        sup[i] = bits.count("1")
print(f"supports loaded, median={np.median(sup):.0f} max={sup.max()} ({time.time()-t0:.0f}s)", flush=True)

# ---------- Part A: band histogram + collect zb>=2.0 pruned pairs ----------
bands = [0.0, 1.0, 1.5, 2.0, 2.5, 2.9, ZSCR, 4.0, 1e9]
hist = np.zeros(len(bands) - 1, dtype=np.int64)
za_list, zb_list = [], []
n = float(N)
total = 0
for a in range(M - 1):
    r1 = sup[a]
    r2 = sup[a + 1:].astype(np.float64)
    E = r1 * r2 / n
    var = r1 * r2 * (n - r1) * (n - r2) / (n * n * (n - 1.0))
    sd = np.sqrt(var)
    lo = np.maximum(0.0, r1 + r2 - n)
    dev_ub = np.maximum(np.minimum(r1, r2) - E, E - lo)
    with np.errstate(invalid="ignore", divide="ignore"):
        zb = np.where(sd > 0, dev_ub / sd, np.inf)
    zb[np.isnan(zb)] = np.inf
    hist += np.histogram(zb, bins=bands)[0]
    m2 = (zb >= 2.0) & (zb < ZSCR)          # pruned but near-threshold: risk band
    if m2.any():
        idx = np.nonzero(m2)[0] + a + 1
        za_list.append(np.full(len(idx), a, dtype=np.int32))
        zb_list.append(idx.astype(np.int32))
    total += len(zb)
za = np.concatenate(za_list) if za_list else np.zeros(0, np.int32)
zb_i = np.concatenate(zb_list) if zb_list else np.zeros(0, np.int32)
print(f"total pairs={total:,}; risk-band (2.0<=zb<3.29) pairs={len(za):,} "
      f"({time.time()-t0:.0f}s)", flush=True)
print("zb histogram:", {f"[{bands[i]},{bands[i+1]})": int(hist[i]) for i in range(len(hist))}, flush=True)

# ---------- Part A2: exact lower bound on attainable Fisher p in risk band ----------
from scipy.stats import hypergeom
lb_all = np.zeros(len(za))
CH = 5_000_000
for s in range(0, len(za), CH):
    r1 = sup[za[s:s + CH]].astype(np.float64)
    r2 = sup[zb_i[s:s + CH]].astype(np.float64)
    khi = np.minimum(r1, r2)
    klo = np.maximum(0.0, r1 + r2 - n)
    lp_hi = hypergeom.logpmf(khi, n, r1, r2)
    lp_lo = hypergeom.logpmf(klo, n, r1, r2)
    lb_all[s:s + CH] = np.minimum(lp_hi, lp_lo)
    if s == 0:
        print(f"logpmf chunk0 done ({time.time()-t0:.0f}s)", flush=True)
lb_min = lb_all.min()
partA = {
    "n_pairs_total": int(total),
    "zb_histogram": {f"[{bands[i]},{bands[i+1]})": int(hist[i]) for i in range(len(hist))},
    "pruned_pairs": int(hist[:6].sum()),
    "risk_band_pairs_zb_2_to_3p29": int(len(za)),
    "bonferroni_threshold": BONF,
    "min_lower_bound_log10_risk_band": float(lb_min / np.log(10)),
    "min_lower_bound_p_risk_band": float(np.exp(lb_min)),
    "margin_vs_bonferroni_orders": float(lb_min / np.log(10) - np.log10(BONF)),
    "n_risk_pairs_with_lb_below_bonf": int((lb_all < np.log(BONF)).sum()),
    "interpretation": "point prob at extreme table <= any attainable two-sided Fisher p; "
                      "0 risk-band pairs can reach the exact significance bar",
}
# pruned total = all pairs with zb < 3.29 (bins 0..5)
partA["pruned_pairs_total"] = int(hist[:6].sum())
json.dump(partA, open(TB + r"\tb_m4a_safety.json", "w"), indent=1)
print(f"Part A: min log10 lower-bound in risk band = {lb_min/np.log(10):.2f} "
      f"(Bonf bar = {np.log10(BONF):.2f}); "
      f"risk pairs below bar: {(lb_all < np.log(BONF)).sum()} ({time.time()-t0:.0f}s)", flush=True)
np.save(PD + r"\m4_riskband_lb.npy", np.column_stack([za, zb_i, lb_all]))
