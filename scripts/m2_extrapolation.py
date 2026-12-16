# -*- coding: utf-8 -*-
"""M2 extrapolation: million-genome emission under REAL species marginals.

Model: N = 1e6 genomes, M = 54,590 families (the paper's million rung).
Family f present ~ Bernoulli(pi_f) i.i.d. across genomes, pi_f drawn from a
species' empirical presence distribution (80-species core set + KPN cohort).
Then c11 ~ Bin(N, pi_a*pi_b) exactly; the engine's keep rule
|c11 - E| >= 3.29*sd (E = Np, sd = sqrt(Np(1-p))) gives P(pass | pi_a, pi_b)
= P(X >= hi) + P(X <= lo), hi = ceil(E + 3.29 sd), lo = floor(E - 3.29 sd).
Anti-monotone floor minc = 10 applied as eligibility N*pi >= 10 (production
screen used minc=10, cf. kpn_cand_minc10).

Quadrature: 200x200 quantile grid of each species' pi vector (uniform in
probability), mean of eligible pass probabilities -> q_s; expected emitted
E_s = q_s * C(54590,2).

Sanity anchors: uniform pi=0.5 null should reproduce the paper's
"1.49 million expected" for the synthetic million rung (measured 1.71 M).

Output: tables/tb_m2_extrapolation.tsv (per-species), tb_m2_summary.json
"""
import json, time, os
import numpy as np
from scipy.stats import binom

MW = r"E:\20261031-paper-Tensor core solves big problems\Manuscript_work"
PD = MW + r"\data\processed"
TB = MW + r"\tables"
GBM_DIR = PD + r"\sweep20261206"
RUN_CSV = MW + r"\results\species_rerun_20261212\rerun_core80.csv"
N1M = 1_000_000
M_RUNG = 54590
ZSCR = 3.29
MINC = 10
GRID = 200
CPAIR = M_RUNG * (M_RUNG - 1) / 2.0

t0 = time.time()

def pass_prob_grid(pi_q):
    """pi_q: 1D quantile grid of family presence probs -> (GRID,GRID) pass prob."""
    pa = pi_q[:, None]
    pb = pi_q[None, :]
    p = pa * pb
    E = N1M * p
    sd = np.sqrt(N1M * p * (1.0 - p))
    hi = np.ceil(E + ZSCR * sd - 1e-9)
    lo = np.floor(E - ZSCR * sd + 1e-9)
    p_pass = binom.sf(hi - 1, N1M, p) + binom.cdf(lo, N1M, p)
    p_pass = np.where((p > 0) & (hi <= N1M), p_pass, 0.0)
    elig = (N1M * pa >= MINC) & (N1M * pb >= MINC)
    return np.where(elig, p_pass, 0.0)

def quantiles_of_pi(path):
    sups = []
    N = None
    with open(path, "rb") as f:
        hdr = f.readline().split()
        N = int(hdr[1])
        for line in f:
            sp = line.index(b" ")
            sups.append(line[sp + 1:].strip().count(b"1"))
    sup = np.asarray(sups, dtype=np.float64)
    pi = sup / N
    return pi, N

def expected_emitted(pi):
    pi_q = np.quantile(pi, np.linspace(0, 1, GRID))
    P = pass_prob_grid(pi_q)
    q = P.mean()
    return q * CPAIR, q

# --- uniform null sanity anchor ---
uni, q_uni = expected_emitted(np.full(1000, 0.5))
print(f"uniform-null expected emission = {uni:,.0f} (paper: 1.49 M expected, "
      f"1.71 M measured) ({time.time()-t0:.0f}s)", flush=True)

# --- KPN primary cohort ---
pi_kpn, N_kpn = quantiles_of_pi(PD + r"\kpn_gbm1_qc.txt")
ekpn, qkpn = expected_emitted(pi_kpn)
print(f"KPN-marginals expected emission = {ekpn:,.0f} (pi median "
      f"{np.median(pi_kpn):.2e}) ({time.time()-t0:.0f}s)", flush=True)

# --- 80-species core set ---
import csv
ids = []
with open(RUN_CSV, newline='', encoding="utf-8") as f:
    for row in csv.DictReader(f):
        ids.append(row)
print(f"core80 list: {len(ids)} species", flush=True)

rows = []
E_list = []
for i, r in enumerate(ids):
    sid = r.get("id") or r.get("pangenome") or list(r.values())[0]
    g = os.path.join(GBM_DIR, f"{sid}_gbm1.txt")
    if not os.path.exists(g):
        # id column name may differ; try first field raw
        sid2 = list(r.values())[0]
        g = os.path.join(GBM_DIR, f"{sid2}_gbm1.txt")
        sid = sid2
    pi_s, N_s = quantiles_of_pi(g)
    Es, qs = expected_emitted(pi_s)
    E_list.append(Es)
    rows.append((sid, N_s, len(pi_s), float(np.median(pi_s)), qs, Es))
    if (i + 1) % 10 == 0:
        print(f"  {i+1}/80 done ({time.time()-t0:.0f}s)", flush=True)

E_arr = np.asarray(E_list)
summary = {
    "model": "N=1e6, M=54590, Bernoulli(pi) iid genomes, c11~Bin(N, pi_a*pi_b), "
             "keep |c11-E|>=3.29*sd, minc=10 eligibility, 200x200 quantile quadrature",
    "uniform_null_expected": uni,
    "uniform_null_note": "paper: 1.49 M expected / 1.71 M measured on synthetic null",
    "kpn_expected": ekpn,
    "species_expected_median": float(np.median(E_arr)),
    "species_expected_q25": float(np.quantile(E_arr, 0.25)),
    "species_expected_q75": float(np.quantile(E_arr, 0.75)),
    "species_expected_p2p5": float(np.quantile(E_arr, 0.025)),
    "species_expected_p97p5": float(np.quantile(E_arr, 0.975)),
    "species_expected_min": float(E_arr.min()),
    "species_expected_max": float(E_arr.max()),
}
with open(TB + r"\tb_m2_extrapolation.tsv", "w") as f:
    f.write("pangenome_id\tN_genomes\tM_families\tpi_median\tpass_prob_density\texpected_emitted_1M\n")
    for r in rows:
        f.write("\t".join(map(str, r)) + "\n")
json.dump(summary, open(TB + r"\tb_m2_summary.json", "w"), indent=1)
print(json.dumps(summary, indent=1), flush=True)
print(f"({time.time()-t0:.0f}s) -> tb_m2_extrapolation.tsv, tb_m2_summary.json", flush=True)
