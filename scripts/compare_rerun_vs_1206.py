# -*- coding: utf-8 -*-
"""12-12 洁净重跑 vs 12-06 首轮：逐物种对拍（emitted/tiles 应完全一致=确定性；
时间只做双环境参考，不判等）。输出核验报告 markdown。"""
import csv, os, sys

MW = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OLD = os.path.join(MW, r"results\species_sweep_20261206\retime_core80.csv")
NEW = os.path.join(MW, r"results\species_rerun_20261212\rerun_core80.csv")
OUT = os.path.join(MW, r"results\species_rerun_20261212\verify_vs_1206.md")

old = {int(r["id"]): r for r in csv.DictReader(open(OLD, encoding="utf-8"))}
new = {int(r["id"]): r for r in csv.DictReader(open(NEW, encoding="utf-8")) if r["status"] == "OK"}

mismatch, missing, old_only = [], [], []
for pid, o in old.items():
    n = new.get(pid)
    if not n:
        missing.append(pid)
        continue
    if str(o["emitted"]) != str(n["emitted"]) or str(o["tiles"]) != str(n["tiles"]):
        mismatch.append((pid, o["name"], o["emitted"], n["emitted"], o["tiles"], n["tiles"]))
new_only = [p for p in new if p not in old]

def f(x):
    try:
        return float(x)
    except Exception:
        return None

L = []
L.append("# 80 物种洁净重跑核验（2026-12-12 夜 vs 2026-12-06 首轮）\n")
L.append("- 新跑：GPU 独占（后台无其他任务）、gbm_router 12-06 同一份位图输入、增量落盘 %d/80 OK" % len(new))
L.append("- 判据：emitted / tiles 两轮逐物种一致（路由选择与输出确定性，与环境无关）\n")
L.append("| 项目 | 结果 |")
L.append("|---|---|")
L.append("| 两轮均完成 | %d |" % len(set(old) & set(new)))
L.append("| emitted/tiles 不一致 | %d %s |" % (len(mismatch), mismatch[:5]))
L.append("| 新跑缺失 | %d %s |" % (len(missing), missing[:10]))
L.append("| 新跑多出 | %d %s |" % (len(new_only), new_only[:10]))
L.append("")
rows = []
for pid in sorted(set(old) & set(new)):
    o, n = old[pid], new[pid]
    oc, nc = f(o["count_s_clean"]), f(n["total_s"])
    rows.append((o["name"], oc, nc))
old_sum = sum(r[1] for r in rows if r[1])
new_sum = sum(r[2] for r in rows if r[2] is not None)
L.append("| 计时口径 | 12-06 count_s_clean 合计 | 12-12 total_s 合计 |")
L.append("|---|---|---|")
L.append("| 80 物种 | %.1f s | %.1f s |" % (old_sum, new_sum))
L.append("")
L.append("注：12-12 total_s 含 io/sort（写对文件）；两口径不可直接相减，各自内部一致即可。")
open(OUT, "w", encoding="utf-8").write("\n".join(L))
print("\n".join(L))
