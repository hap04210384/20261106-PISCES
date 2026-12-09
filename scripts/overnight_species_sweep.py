# -*- coding: utf-8 -*-
"""overnight_species_sweep.py - 多物种真实数据规模筛选（2026-12-06 夜）

流程：PanGBank API 拉候选 -> 按基因组数降序 -> 并行分块下载 h5 ->
pangbank_to_gbm1.py 转位图 -> gbm_router --count 逐物种精确筛选 -> 汇总 CSV。
已有 6 个物种（11756, 615, 774, 8874, 1318, 1463）跳过。
预算：不限总时长，全池跑完为止（2026-12-07 决策：做事要完美，不设时限），先到大先下。
"""
import json, os, subprocess, sys, time, urllib.request, datetime

MW = r"E:\20261031-paper-Tensor core solves big problems\Manuscript_work"
RAW = MW + r"\data\raw\pangbank_sweep"
OUTP = MW + r"\data\processed\sweep20261206"
RES = MW + r"\results\species_sweep_20261206"
GBM2TXT = MW + r"\code\src\gbm\pangbank_to_gbm1.py"
ROUTER = MW + r"\code\src\gbm\gbm_router.exe"
API = "https://pangbank-api.genoscope.cns.fr/pangenomes"
DONE_IDS = {11756, 615, 774, 8874, 1318, 1463}          # 已有数据的 6 物种
BYTE_CAP = 999 * 1024**3                                # 2026-12-07 全池模式：预算放开
# 核心集保护：下列 id 的 gbm/pairs 产物永久保留；其余物种跑完即删（仅留 log 统计）。
# 核心集固化在 planned_core80.json（2026-12-07 全池模式建立时由 planned.json 复制而来），
# 防止后续重跑时 planned.json 已被全池计划覆盖导致保护集扩大。
_CORE_FILE = RES + r"\planned_core80.json" if \
    os.path.exists(RES + r"\planned_core80.json") else RES + r"\planned.json"
if os.path.exists(_CORE_FILE):
    CORE_IDS = {d["id"] for d in json.load(open(_CORE_FILE))}
else:
    CORE_IDS = set()
CHUNK_STREAMS = 8           # 每个文件的分块并发数（2026-12-07 实测：服务器按 IP 限速 ~0.25MB/s，流越多每流越慢，24路(0.15-0.21) 反不如 12路(0.23-0.29)，取 8 路）
PARALLEL_FILES = 2          # 同时下载的文件数
os.makedirs(RAW, exist_ok=True); os.makedirs(OUTP, exist_ok=True); os.makedirs(RES, exist_ok=True)
LOG = open(RES + r"\log.csv", "a", encoding="utf-8")
if LOG.tell() == 0:
    LOG.write("id,name,genomes,families,h5_bytes,dl_s,gen_s,count_s,tiles,emitted,total_s,status\n")
    LOG.flush()

def log(*a):
    print(datetime.datetime.now().strftime("%H:%M:%S"), *a, flush=True)

def fetch_candidates():
    cache = os.path.join(RES, "all_pangenomes.json")
    if os.path.exists(cache):
        return json.load(open(cache))
    all_p = []
    off = 0
    while True:
        url = f"{API}/?collection_name=GTDB_refseq&release_version=2.0.0&limit=100&offset={off}"
        data = json.load(urllib.request.urlopen(url, timeout=120))
        if not data:
            break
        all_p.extend(data)
        log("list offset", off, "total", len(all_p))
        if len(data) < 100:
            break
        off += 100
        time.sleep(0.2)
    json.dump(all_p, open(cache, "w"))
    return all_p

def file_size(pid):
    req = urllib.request.Request(f"{API}/{pid}/file", headers={"Range": "bytes=0-0"})
    r = urllib.request.urlopen(req, timeout=60)
    cr = r.headers.get("Content-Range", "")
    return int(cr.split("/")[-1])

def download(pid, out, size):
    """并行分块下载，带重试；返回耗时秒。"""
    if os.path.exists(out) and os.path.getsize(out) == size:
        return 0.0
    part = out + ".part"
    os.makedirs(part, exist_ok=True)
    bounds = []
    step = size // CHUNK_STREAMS + 1
    for i in range(CHUNK_STREAMS):
        lo = i * step
        hi = min(size - 1, (i + 1) * step - 1)
        if lo > hi:
            break
        bounds.append((i, lo, hi))
    t0 = time.time()
    for attempt in range(4):
        procs = []
        for i, lo, hi in bounds:
            fp = os.path.join(part, f"c{i:03d}")
            want = hi - lo + 1
            if os.path.exists(fp) and os.path.getsize(fp) == want:
                continue
            procs.append(subprocess.Popen(
                ["curl", "-sSL", "--max-time", "5400", "-r", f"{lo}-{hi}", "-o", fp,
                 f"{API}/{pid}/file"],
                stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL))
        rc = [p.wait() for p in procs]
        ok = all(os.path.exists(os.path.join(part, f"c{i:03d}")) and
                 os.path.getsize(os.path.join(part, f"c{i:03d}")) == hi - lo + 1
                 for i, lo, hi in bounds)
        if ok:
            break
        log(f"  pid={pid} chunks incomplete (attempt {attempt}), retrying")
        time.sleep(5)
    else:
        raise RuntimeError(f"download failed pid={pid}")
    with open(out, "wb") as w:
        for i, lo, hi in bounds:
            with open(os.path.join(part, f"c{i:03d}"), "rb") as r:
                w.write(r.read())
    for i, lo, hi in bounds:
        os.remove(os.path.join(part, f"c{i:03d}"))
    os.rmdir(part)
    got = os.path.getsize(out)
    if got != size:
        raise RuntimeError(f"size mismatch pid={pid}: {got} != {size}")
    return time.time() - t0

def run(cmd, timeout=3600):
    t0 = time.time()
    p = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout,
                       encoding="utf-8", errors="replace")
    return time.time() - t0, (p.stdout or "") + (p.stderr or "")

def load_done_ids():
    """从 log.csv 读取已完成的 pangenome id（断点续跑）。"""
    done = set()
    lp = RES + r"\log.csv"
    if os.path.exists(lp):
        with open(lp, encoding="utf-8") as f:
            header = f.readline()
            for line in f:
                parts = line.rstrip("\n").split(",")
                if len(parts) >= 12 and parts[11] == "OK":
                    try:
                        done.add(int(parts[0]))
                    except ValueError:
                        pass
    return done

def main():
    t_start = time.time()
    full = sorted(fetch_candidates(), key=lambda p: -p["genome_count"])
    half = len(full) // 2
    work = full[half:]                              # 2026-12-08：前一半已于今晨完成(1021/1021, 0失败)；本机接着跑后一半（原家里分工，已放弃双机）
    done_ids = load_done_ids()
    if done_ids:
        log(f"resume: skipping {len(done_ids)} completed pangenomes")
    cands = [p for p in work if p["id"] not in DONE_IDS and p["id"] not in done_ids]
    log(f"office half: {len(work)} of full pool {len(full)}; pending on this machine: {len(cands)}")
    log(f"candidates: {len(cands)}; genomes total in pool: "
        f"{sum(p['genome_count'] for p in cands):,}")
    budget = BYTE_CAP
    queue = []
    for p in cands:
        sz = p.get("_size")
        if sz is None:
            try:
                sz = file_size(p["id"]); p["_size"] = sz
            except Exception as e:
                log("size probe fail", p["id"], e); continue
            time.sleep(0.3)
        if sz <= budget:
            queue.append(p); budget -= sz
        # 2026-12-07 全池模式：不再限 80 个，跑完整池
    log(f"planned: {len(queue)} pangenomes, "
        f"{sum(p['genome_count'] for p in queue):,} genomes, "
        f"{sum(p['_size'] for p in queue)/1024**3:.1f} GB")
    json.dump([{k: p[k] for k in ('id','name','genome_count','family_count','_size')} for p in queue],
              open(RES + r"\planned.json", "w"), indent=1)

    # 串行处理（下载内部已并行；筛选吃 GPU 不宜并发）；不限总时长——全池跑完为止
    for n, p in enumerate(queue, 1):
        pid, name = p["id"], p["name"]
        h5 = os.path.join(RAW, f"{pid}.h5")
        gbm = os.path.join(OUTP, f"{pid}_gbm1.txt")
        pairs = os.path.join(OUTP, f"{pid}_pairs.tsv")
        rec = dict(id=pid, name=name, genomes=p["genome_count"],
                   families=p["family_count"], h5_bytes=p["_size"])
        try:
            rec["dl_s"] = round(download(pid, h5, p["_size"]), 1)
            rec["gen_s"], out1 = run([sys.executable, GBM2TXT, h5, gbm], timeout=3600)
            rec["gen_s"] = round(rec["gen_s"], 1)
            rec["count_s"], out2 = run([ROUTER, "--count", gbm, pairs], timeout=3600)
            rec["count_s"] = round(rec["count_s"], 1)
            tiles = emitted = total = ""
            for line in out2.splitlines():
                if "ROUTE-DONE" in line:
                    kv = dict(x.split("=", 1) for x in line.split()[2:] if "=" in x)
                    tiles, emitted, total = kv.get("tiles", ""), kv.get("emitted", ""), kv.get("total", "")
            rec.update(tiles=tiles, emitted=emitted, total_s=total, status="OK")
            log(f"[{n}/{len(queue)}] {name}: N={p['genome_count']} M={p['family_count']} "
                f"dl={rec['dl_s']}s emitted={emitted} total={total}")
            os.remove(h5)   # h5 本体必删
            if pid not in CORE_IDS:
                # 非核心集物种：位图与配对结果也删，只留 log.csv 统计行
                for f in (gbm, pairs):
                    if os.path.exists(f):
                        os.remove(f)
        except Exception as e:
            rec.update(status=f"FAIL: {e}")
            log(f"[{n}/{len(queue)}] {name} pid={pid} FAIL: {e}")
        LOG.write(",".join(str(rec.get(k, "")) for k in
                  ("id","name","genomes","families","h5_bytes","dl_s","gen_s",
                   "count_s","tiles","emitted","total_s","status")) + "\n")
        LOG.flush()
    log("DONE. elapsed %.1f h" % ((time.time() - t_start) / 3600))
    retime_core()

def retime_core():
    """全池跑完后自动执行：核心集 80 物种在 GPU 完全闲置状态下重测计数计时。
    理由：边下边计的 count_s 受下载并发轻微污染，论文中的逐物种计时必须用本文件。
    重测输出到独立文件 retime_core80.csv，不复用 log.csv。"""
    out_csv = RES + r"\retime_core80.csv"
    with open(out_csv, "w", encoding="utf-8") as f:
        f.write("id,name,genomes,families,gbm_bytes,count_s_clean,tiles,emitted,total_s,status\n")
    n_ok = 0
    cands = fetch_candidates()
    by_id = {p["id"]: p for p in cands}
    for pid in sorted(CORE_IDS):
        gbm = os.path.join(OUTP, f"{pid}_gbm1.txt")
        info = by_id.get(pid, {})
        name = info.get("name", str(pid))
        fams = info.get("family_count", "")
        gens = info.get("genome_count", "")
        if not os.path.exists(gbm):
            log(f"retime skip {pid} (gbm missing)"); continue
        pairs_tmp = os.path.join(OUTP, f"{pid}_pairs_retime.tsv")
        rec = dict(id=pid, name=name, genomes=gens, families=fams,
                   gbm_bytes=os.path.getsize(gbm), count_s_clean="", tiles="",
                   emitted="", total_s="", status="OK")
        try:
            t0 = time.time()
            _, out = run([ROUTER, "--count", gbm, pairs_tmp], timeout=3600)
            rec["count_s_clean"] = round(time.time() - t0, 3)
            for line in out.splitlines():
                if "ROUTE-DONE" in line:
                    kv = dict(x.split("=", 1) for x in line.split()[2:] if "=" in line)
                    rec["tiles"] = kv.get("tiles", "")
                    rec["emitted"] = kv.get("emitted", "")
                    rec["total_s"] = kv.get("total", "")
            os.remove(pairs_tmp)
            n_ok += 1
        except Exception as e:
            rec["status"] = f"FAIL: {e}"
        with open(out_csv, "a", encoding="utf-8") as f:
            f.write(",".join(str(rec.get(k, "")) for k in
                    ("id","name","genomes","families","gbm_bytes","count_s_clean",
                     "tiles","emitted","total_s","status")) + "\n")
        log(f"retime [{n_ok}/{len(CORE_IDS)}] {name}: {rec['count_s_clean']}s")
    log(f"retime done. {n_ok}/{len(CORE_IDS)} re-timed idle -> {out_csv}")

if __name__ == "__main__":
    main()
