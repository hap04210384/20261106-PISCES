# -*- coding: utf-8 -*-
"""probe_all_sizes.py - 给候选池全部泛基因组补 _size 并合并进缓存。
只发 Range: bytes=0-0 探测请求，不下载正文。2026-12-07 全池模式准备。"""
import json, os, time, urllib.request

MW = r"E:\20261031-paper-Tensor core solves big problems\Manuscript_work"
RES = MW + r"\results\species_sweep_20261206"
API = "https://pangbank-api.genoscope.cns.fr/pangenomes"

def file_size(pid):
    req = urllib.request.Request(f"{API}/{pid}/file", headers={"Range": "bytes=0-0"})
    r = urllib.request.urlopen(req, timeout=60)
    cr = r.headers.get("Content-Range", "")
    return int(cr.split("/")[-1])

cache = os.path.join(RES, "all_pangenomes.json")
cands = json.load(open(cache))
need = [p for p in cands if p.get("_size") is None]
print("total", len(cands), "need probe", len(need), flush=True)
done = 0
for p in need:
    for attempt in range(3):
        try:
            p["_size"] = file_size(p["id"]); break
        except Exception as e:
            print("retry", p["id"], e, flush=True); time.sleep(2)
    done += 1
    if done % 100 == 0:
        json.dump(cands, open(cache, "w"))
        print(f"probed {done}/{len(need)}", flush=True)
    time.sleep(0.15)
json.dump(cands, open(cache, "w"))
total_sz = sum(p.get("_size", 0) for p in cands)
print("ALL DONE. pool size %.1f GB" % (total_sz / 1024**3), flush=True)
