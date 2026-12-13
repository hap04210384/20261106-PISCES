# -*- coding: utf-8 -*-
"""PISCES core80 洁净重跑（2026-12-12 夜）
输入：data/processed/sweep20261206/{id}_gbm1.txt（12-06 抽取，字节未动）
动作：gbm_router --count 逐物种精确筛选（GPU 独占计时）
输出：results/species_rerun_20261212/rerun_core80.csv（每物种一行，即时 flush 断点续跑）
      results/species_rerun_20261212/pairs/{id}_pairs.tsv
      results/species_rerun_20261212/logs/{id}.log（exe 原始输出）
核验：emitted/pairs md5 与 12-06 结果对拍（确定性）；时间仅作洁净环境参考。
"""
import csv
import hashlib
import json
import os
import re
import subprocess
import sys
import time

MW = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
ROUTER = os.path.join(MW, r"code\src\gbm\gbm_router.exe")
GBM_DIR = os.path.join(MW, r"data\processed\sweep20261206")
OUT = os.path.join(MW, r"results\species_rerun_20261212")
PAIRS = os.path.join(OUT, "pairs")
LOGS = os.path.join(OUT, "logs")
CSV = os.path.join(OUT, "rerun_core80.csv")
for d in (OUT, PAIRS, LOGS):
    os.makedirs(d, exist_ok=True)

plan = json.load(open(os.path.join(MW, r"results\species_sweep_20261206\planned_core80.json"), encoding="utf-8"))


def md5(path, _bufsize=1 << 22):
    h = hashlib.md5()
    with open(path, "rb") as f:
        while True:
            b = f.read(_bufsize)
            if not b:
                break
            h.update(b)
    return h.hexdigest()


def parse_route_done(text):
    for line in text.splitlines():
        if "ROUTE-DONE" in line:
            kv = {}
            for tok in line.split():
                if "=" in tok:
                    k, v = tok.split("=", 1)
                    kv[k] = v
            def sec(key):
                m = re.match(r"([0-9.]+)", kv.get(key, ""))
                return m.group(1) if m else ""
            return {
                "tiles": kv.get("tiles", ""), "emitted": kv.get("emitted", ""),
                "calib_s": sec("calib"), "simt_s": sec("simt"),
                "bmma_s": sec("bmma"), "sort_s": sec("sort"), "io_s": sec("io"),
                "total_s": sec("total"),
                "engine": kv.get("engine", ""),
            }
    return None


done = {}
if os.path.exists(CSV):
    with open(CSV, newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            if r["status"] == "OK":
                done[int(r["id"])] = r

queue = [p for p in plan if p["id"] not in done]
_lim = int(os.environ.get("RERUN_LIMIT", "0"))
if _lim:
    queue = queue[:_lim]
queue.sort(key=lambda p: os.path.getsize(os.path.join(GBM_DIR, "%d_gbm1.txt" % p["id"])))
print("total %d, done %d, todo %d" % (len(plan), len(done), len(queue)), flush=True)

newfile = not os.path.exists(CSV)
FIELDS = ["id", "name", "genomes", "families", "gbm_bytes", "gbm_md5",
          "calib_s", "simt_s", "bmma_s", "sort_s", "io_s", "total_s",
          "tiles", "emitted", "engine", "pairs_bytes", "pairs_md5", "wall_s", "status"]

t_start = time.time()
with open(CSV, "a", newline="", encoding="utf-8") as cf:
    wr = csv.DictWriter(cf, fieldnames=FIELDS)
    if newfile:
        wr.writeheader()
    for n, p in enumerate(queue, 1):
        pid = p["id"]
        gbm = os.path.join(GBM_DIR, "%d_gbm1.txt" % pid)
        pairs = os.path.join(PAIRS, "%d_pairs.tsv" % pid)
        logf = os.path.join(LOGS, "%d.log" % pid)
        rec = {k: "" for k in FIELDS}
        rec.update({"id": pid, "name": p["name"], "genomes": p["genome_count"],
                    "families": p.get("family_count") or "",
                    "gbm_bytes": os.path.getsize(gbm), "status": "FAIL"})
        try:
            rec["gbm_md5"] = md5(gbm)
            t0 = time.time()
            proc = subprocess.run([ROUTER, "--count", gbm, pairs],
                                  stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                  timeout=3600)
            wall = round(time.time() - t0, 1)
            out = proc.stdout.decode("utf-8", "replace")
            with open(logf, "w", encoding="utf-8") as lf:
                lf.write(out)
            if proc.returncode != 0:
                raise RuntimeError("router rc=%s" % proc.returncode)
            info = parse_route_done(out)
            if not info:
                raise RuntimeError("no ROUTE-DONE line")
            rec.update(info)
            rec["pairs_bytes"] = os.path.getsize(pairs)
            rec["pairs_md5"] = md5(pairs)
            rec["wall_s"] = wall
            rec["status"] = "OK"
        except Exception as e:
            rec["error"] = str(e)[:200]
            print("[%d/%d] %s FAIL: %s" % (n, len(queue), p["name"], e), flush=True)
        wr.writerow(rec)
        cf.flush()
        os.fsync(cf.fileno())
        if rec["status"] == "OK":
            print("[%d/%d] %s OK total=%ss io=%ss emitted=%s" %
                  (n, len(queue), p["name"], rec["total_s"], rec["io_s"], rec["emitted"]), flush=True)

print("ALL DONE in %.1f min" % ((time.time() - t_start) / 60), flush=True)
