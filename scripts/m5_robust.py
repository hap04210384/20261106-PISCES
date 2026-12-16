# -*- coding: utf-8 -*-
"""M5 robustness: lineage-stratified permutation under CLADE_CAP in {50, 500}.
Reuses the E-E03 pipeline (gbm_pair_gpu count + gbm_stats + retention vs the
same real BH-allpairs significant set), only the UPGMA recursive-bisection
partition changes. 20 seeds each, same RNG base as the cap=200 baseline.
Outputs: data/processed/ee03_cap{cap}/, tables/tb_m5_cap{cap}_phylo_retention.tsv,
data/processed/ee03_cap{cap}_summary.json
"""
import subprocess, time, os, sys, pickle, json
import numpy as np
from scipy.cluster.hierarchy import linkage, fcluster

MW = r"E:\20261031-paper-Tensor core solves big problems\Manuscript_work"
PD = MW + r"\data\processed"
EXE = MW + r"\code\src\gbm\gbm_pair_gpu.exe"
STATS = MW + r"\code\src\gbm\gbm_stats.exe"
M = 54590
BONF = 0.05 / (M * (M - 1) / 2)
NSEEDS = 20

def load_matrix():
    names, bits = [], []
    with open(PD + r"\kpn_gbm1_qc.txt") as f:
        hdr = f.readline().split()
        N, M2 = int(hdr[1]), int(hdr[2])
        assert M2 == M
        for line in f:
            sp = line.index(" ")
            names.append(line[:sp])
            b = line[sp + 1:].strip()
            bits.append(b)
    nb = len(bits[0])
    X = np.zeros((len(bits), nb), dtype=np.uint8)
    for i, b in enumerate(bits):
        X[i] = np.frombuffer(b.encode("ascii"), dtype=np.uint8) - 48
    return names, X[:, :N], N

def build_partition(cap, names, X, N, WORK):
    t0 = time.time()
    Xf = X.T.astype(np.float32)
    inter = Xf @ Xf.T
    sup = Xf.sum(1)
    union = sup[:, None] + sup[None, :] - inter
    with np.errstate(invalid="ignore", divide="ignore"):
        D = 1.0 - inter / union
    D[~np.isfinite(D)] = 1.0
    np.fill_diagonal(D, 0.0)
    def split(idx):
        if len(idx) <= cap:
            return [idx]
        sub = D[np.ix_(idx, idx)]
        Zs = linkage(sub[np.triu_indices(len(idx), 1)], method="average")
        lab = fcluster(Zs, t=2, criterion="maxclust")
        return split(idx[lab == 1]) + split(idx[lab == 2])
    clades = split(np.arange(N))
    clade = np.zeros(N, dtype=np.int32)
    sizes = []
    for ci, idx in enumerate(clades):
        clade[idx] = ci
        sizes.append(len(idx))
    sizes = np.array(sizes)
    print(f"cap={cap}: clades={len(clades)} min/med/max={sizes.min()}/{int(np.median(sizes))}/{sizes.max()} "
          f"({time.time()-t0:.0f}s)", flush=True)
    sig_allpairs = set()
    with open(MW + r"\tables\tb_eb05_candidates_sig_allpairs.tsv") as f:
        f.readline()
        for line in f:
            p = line.rstrip("\n").split("\t")
            sig_allpairs.add(p[0] + "|" + p[1])
    pickle.dump({"names": names, "N": N, "clade": clade, "sizes": sizes.tolist(),
                 "sig_allpairs": sig_allpairs}, open(WORK + r"\prep.pkl", "wb"))
    np.save(WORK + r"\X.npy", X)
    with open(WORK + r"\clade_report.txt", "w") as f:
        f.write(f"clades={len(clades)} cap={cap}\n")
        for ci, s in enumerate(sizes):
            f.write(f"clade{ci}\t{s}\n")

def run_seed(seed, WORK):
    tag = f"s{seed}"
    gbm1 = WORK + rf"\{tag}.gbm1"
    pairs = WORK + rf"\{tag}_pairs.tsv"
    st = WORK + rf"\{tag}_stats.tsv"
    if stage_done(WORK, tag):
        return
    prep = pickle.load(open(WORK + r"\prep.pkl", "rb"))
    clade = prep["clade"]
    X = np.load(WORK + r"\X.npy")
    N = X.shape[1]
    names = prep["names"]
    t0 = time.time()
    rng = np.random.default_rng(90210 + seed)
    for ci in np.unique(clade):
        idx = np.where(clade == ci)[0]
        s = len(idx)
        if s < 2:
            continue
        arr = X[:, idx]
        perm = np.argsort(rng.random((M, s)), axis=1)
        row = np.broadcast_to(np.arange(M)[:, None], (M, s))
        X[:, idx] = arr[row, perm]
    with open(gbm1, "w") as g:
        g.write(f"GBM1 {N} {M}\n")
        for i in range(M):
            g.write(names[i] + " " + X[i].tobytes().decode("ascii").replace("\x00", "0").replace("\x01", "1") + "\n")
    print(f"perm {tag}: written ({time.time()-t0:.0f}s)", flush=True)
    t0 = time.time()
    r = subprocess.run([EXE, "--count", gbm1, pairs, str(1 << 26)],
                       capture_output=True, text=True, timeout=1200)
    tail = (r.stdout or r.stderr).strip().splitlines()
    print(f"count {tag}: {tail[-1] if tail else ''} ({time.time()-t0:.0f}s)", flush=True)
    t0 = time.time()
    r = subprocess.run([STATS, "--pairs", pairs, st, str(M)],
                       capture_output=True, text=True, timeout=1200)
    tail = (r.stdout or r.stderr).strip().splitlines()
    print(f"stats {tag}: ...{tail[-1][-80:] if tail else ''} ({time.time()-t0:.0f}s)", flush=True)
    prep = pickle.load(open(WORK + r"\prep.pkl", "rb"))
    sig_all = prep["sig_allpairs"]
    with open(st) as f:
        head = f.readline().rstrip("\n").split("\t")
        ip = head.index("p_fisher")
        iba = head.index("padj_BH_allpairs") if "padj_BH_allpairs" in head else None
    cnt_file = WORK + r"\overlap.pkl"
    ov = pickle.load(open(cnt_file, "rb")) if os.path.exists(cnt_file) else {}
    bonf_hits = all_hits = 0
    with open(st) as f:
        f.readline()
        for line in f:
            p = line.rstrip("\n").split("\t")
            pv = float(p[ip])
            hit_b = pv <= BONF
            hit_a = float(p[iba]) <= 0.05 if iba is not None else False
            if hit_b or hit_a:
                key = p[0] + "|" + p[1]
                if key in sig_all:
                    ov[key] = ov.get(key, 0) + 1
                    if hit_b: bonf_hits += 1
                    if hit_a: all_hits += 1
    pickle.dump(ov, open(cnt_file, "wb"))
    os.remove(pairs); os.remove(gbm1)
    state = json.load(open(WORK + r"\state.json")) if os.path.exists(WORK + r"\state.json") else {"done": []}
    state["done"].append(tag)
    json.dump(state, open(WORK + r"\state.json", "w"))
    print(f"stats {tag}: bonf={bonf_hits} allpairs={all_hits}; overlap={len(ov)}", flush=True)

def stage_done(WORK, tag):
    if not os.path.exists(WORK + r"\state.json"):
        return False
    return tag in json.load(open(WORK + r"\state.json"))["done"]

def finalize(cap, WORK):
    NSEEDS_ = 20
    ov = pickle.load(open(WORK + r"\overlap.pkl", "rb"))
    prep = pickle.load(open(WORK + r"\prep.pkl", "rb"))
    sig = prep["sig_allpairs"]
    dist = {i: 0 for i in range(NSEEDS_ + 1)}
    for key in sig:
        dist[ov.get(key, 0)] += 1
    total = len(sig)
    summary = {
        "cap": cap, "n_seeds": NSEEDS_, "n_real_sig": total,
        "ever_recurrent": len(ov), "ever_recurrent_frac": len(ov) / total,
        "recurrence_distribution": {str(k): dist[k] for k in range(NSEEDS_ + 1)},
        "class_counts": {
            "robust_0of20": sum(dist[k] for k in range(0, 1)),
            "partial_1to15": sum(dist[k] for k in range(1, 16)),
            "lineage_recurrent_ge16": sum(dist[k] for k in range(16, NSEEDS_ + 1)),
        },
        "clade_partition": {"n_clades": len(prep["sizes"]), "max_clade": max(prep["sizes"]), "cap": cap},
    }
    json.dump(summary, open(PD + rf"\ee03_cap{cap}_summary.json", "w"), indent=1)
    cc = summary["class_counts"]
    print(f"CAP {cap}: robust={cc['robust_0of20']} ({cc['robust_0of20']/total:.1%}) "
          f"partial={cc['partial_1to15']} ({cc['partial_1to15']/total:.1%}) "
          f"recurrent={cc['lineage_recurrent_ge16']} ({cc['lineage_recurrent_ge16']/total:.1%})", flush=True)
    with open(MW + rf"\tables\tb_m5_cap{cap}_summary.tsv", "w") as f:
        f.write("cap\tn_seeds\tn_real_sig\trobust_0of20\tpartial_1to15\tlineage_recurrent_ge16\t"
                "robust_frac\tpartial_frac\trecurrent_frac\tn_clades\tmax_clade\n")
        f.write(f"{cap}\t{NSEEDS_}\t{total}\t{cc['robust_0of20']}\t{cc['partial_1to15']}\t"
                f"{cc['lineage_recurrent_ge16']}\t{cc['robust_0of20']/total:.4f}\t"
                f"{cc['partial_1to15']/total:.4f}\t{cc['lineage_recurrent_ge16']/total:.4f}\t"
                f"{len(prep['sizes'])}\t{max(prep['sizes'])}\n")

if __name__ == "__main__":
    names, X, N = load_matrix()
    for cap in (500, 50):
        WORK = PD + rf"\ee03_cap{cap}"
        os.makedirs(WORK, exist_ok=True)
        if not os.path.exists(WORK + r"\prep.pkl"):
            build_partition(cap, names, X, N, WORK)
        for seed in range(1, NSEEDS + 1):
            t0 = time.time()
            run_seed(seed, WORK)
            print(f"[cap={cap} seed={seed}] done in {time.time()-t0:.0f}s "
                  f"({len(json.load(open(WORK + chr(92) + 'state.json'))['done'])}/{NSEEDS})", flush=True)
        finalize(cap, WORK)
    print("M5 ALL DONE", flush=True)
