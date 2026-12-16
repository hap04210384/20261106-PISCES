# -*- coding: utf-8 -*-
"""M4 Part A extension: exact lower-bound scan over pruned pairs with
zb = dev_ub/sd in [1.5, 2.0) (below the [2.0,3.29) band already scanned).
Appends result to tb_m4a_safety_band10.json and m4_band10_lb.npy.
"""
import json, time
import numpy as np
from scipy.stats import hypergeom

PD = r"E:\20261031-paper-Tensor core solves big problems\Manuscript_work\data\processed"
TB = r"E:\20261031-paper-Tensor core solves big problems\Manuscript_work\tables"
M, N = 54590, 1992

t0 = time.time()
sup = np.zeros(M, dtype=np.int64)
with open(PD + r"\kpn_gbm1_qc.txt") as f:
    hdr = f.readline().split()
    for i, line in enumerate(f):
        sp = line.index(" ")
        sup[i] = line[sp + 1:].strip().count("1")
print(f"supports loaded ({time.time()-t0:.0f}s)", flush=True)

n = float(N)
za_l, zb_l = [], []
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
    m2 = (zb >= 1.0) & (zb < 1.5)
    if m2.any():
        idx = np.nonzero(m2)[0] + a + 1
        za_l.append(np.full(len(idx), a, dtype=np.int32))
        zb_l.append(idx.astype(np.int32))
za = np.concatenate(za_l); zb_i = np.concatenate(zb_l)
print(f"band [1.0,1.5) pairs = {len(za):,} ({time.time()-t0:.0f}s)", flush=True)

lb = np.zeros(len(za))
CH = 5_000_000
for s in range(0, len(za), CH):
    r1 = sup[za[s:s + CH]].astype(np.float64)
    r2 = sup[zb_i[s:s + CH]].astype(np.float64)
    khi = np.minimum(r1, r2)
    klo = np.maximum(0.0, r1 + r2 - n)
    lb[s:s + CH] = np.minimum(hypergeom.logpmf(khi, n, r1, r2),
                              hypergeom.logpmf(klo, n, r1, r2))
res = {
    "band": "[1.0,1.5)", "n_pairs": int(len(za)),
    "min_log10_lower_bound": float(lb.min() / np.log(10)),
    "min_lower_bound_p": float(np.exp(lb.min())),
    "n_below_bonferroni": int((lb < np.log(0.05 / (M * (M - 1) / 2.0))).sum()),
    "bonferroni_log10": float(np.log10(0.05 / (M * (M - 1) / 2.0))),
}
json.dump(res, open(TB + r"\tb_m4a_safety_band10.json", "w"), indent=1)
np.save(PD + r"\m4_band10_lb.npy", np.column_stack([za, zb_i, lb]))
print(json.dumps(res, indent=1), flush=True)
print(f"({time.time()-t0:.0f}s)", flush=True)
