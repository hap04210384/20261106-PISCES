#!/usr/bin/env python3
"""Quick PISCES CPU benchmark with an optional GPU-router comparison.

Usage: python benchmark/run_benchmark.py [exe-dir] [--repeats 5]
                                      [--gpu-exe path/to/gbm_router]
All measured computation runs in C++/CUDA. No third-party packages, downloads,
or persistent input data are required. GPU testing is opt-in.
"""
import argparse
import csv
import datetime
import hashlib
import json
import os
from pathlib import Path
import platform
import re
import statistics
import subprocess
import sys
import tempfile
import time

ROOT = Path(__file__).resolve().parents[1]
CASES = (
    ("baseline", 2000, 2000, 11),
    ("more_samples", 8000, 2000, 22),
    ("more_features", 2000, 8000, 33),
)
CPU_DONE = re.compile(r"COUNT-DONE pairs=(\d+) emitted=(\d+)")
GPU_DONE = re.compile(r"ROUTE-DONE.*?emitted=(\d+).*?total=([0-9.]+)s")


def executable(exe_dir, stem):
    suffix = ".exe" if os.name == "nt" else ""
    return exe_dir / (stem + suffix)


def default_exe_dir():
    candidates = (ROOT / "dist" / "cpu-windows-x64", ROOT / "src" / "gbm", ROOT / "bin")
    for candidate in candidates:
        if executable(candidate, "gbm_count").is_file():
            return candidate
    return candidates[0]


def sha256(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def measure_windows(command, log_path):
    """Measure wall time and poll the process peak working set using only stdlib."""
    import ctypes
    from ctypes import wintypes

    class ProcessMemoryCountersEx(ctypes.Structure):
        _fields_ = (
            ("cb", wintypes.DWORD),
            ("PageFaultCount", wintypes.DWORD),
            ("PeakWorkingSetSize", ctypes.c_size_t),
            ("WorkingSetSize", ctypes.c_size_t),
            ("QuotaPeakPagedPoolUsage", ctypes.c_size_t),
            ("QuotaPagedPoolUsage", ctypes.c_size_t),
            ("QuotaPeakNonPagedPoolUsage", ctypes.c_size_t),
            ("QuotaNonPagedPoolUsage", ctypes.c_size_t),
            ("PagefileUsage", ctypes.c_size_t),
            ("PeakPagefileUsage", ctypes.c_size_t),
            ("PrivateUsage", ctypes.c_size_t),
        )

    get_info = ctypes.windll.psapi.GetProcessMemoryInfo
    get_info.argtypes = (wintypes.HANDLE, ctypes.c_void_p, wintypes.DWORD)
    get_info.restype = wintypes.BOOL
    started = time.perf_counter()
    process = subprocess.Popen(command, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    peak = 0
    while process.poll() is None:
        counters = ProcessMemoryCountersEx()
        counters.cb = ctypes.sizeof(counters)
        if get_info(int(process._handle), ctypes.byref(counters), counters.cb):
            peak = max(peak, counters.PeakWorkingSetSize)
        time.sleep(0.001)
    output = process.communicate()[0]
    elapsed = time.perf_counter() - started
    Path(log_path).write_text(output, encoding="utf-8")
    return process.returncode, elapsed, peak / 1048576 if peak else None, output


def measure_posix(command, log_path):
    """Use wait4 rusage for the exact child rather than a process-wide maximum."""
    started = time.perf_counter()
    with open(log_path, "wb") as log:
        actions = [
            (os.POSIX_SPAWN_DUP2, log.fileno(), 1),
            (os.POSIX_SPAWN_DUP2, log.fileno(), 2),
        ]
        pid = os.posix_spawn(command[0], command, dict(os.environ), file_actions=actions)
        _, status, usage = os.wait4(pid, 0)
    elapsed = time.perf_counter() - started
    output = Path(log_path).read_text(encoding="utf-8", errors="replace")
    divisor = 1048576 if sys.platform == "darwin" else 1024
    peak = usage.ru_maxrss / divisor
    return os.waitstatus_to_exitcode(status), elapsed, peak, output


def measure(command, log_path):
    command = [str(part) for part in command]
    if os.name == "nt":
        return measure_windows(command, log_path)
    if hasattr(os, "posix_spawn") and hasattr(os, "wait4"):
        return measure_posix(command, log_path)
    started = time.perf_counter()
    result = subprocess.run(command, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    elapsed = time.perf_counter() - started
    Path(log_path).write_text(result.stdout, encoding="utf-8")
    return result.returncode, elapsed, None, result.stdout


def write_tsv(path, fieldnames, rows):
    with open(path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def run_route(route, engine, case, samples, features, matrix, repeats, work, reference=None):
    hashes = set()
    case_rows = []
    expected_pairs = features * (features - 1) // 2
    for repeat in range(1, repeats + 1):
        pairs_file = work / f"{case}.{route}.pairs.{repeat}.tsv"
        if route == "cpu_avx2":
            command = [engine, "--count", matrix, pairs_file, "3", "screen"]
        else:
            command = [engine, "--count", matrix, pairs_file]
        code, seconds, peak_mb, output = measure(
            command, work / f"{case}.{route}.run.{repeat}.log",
        )
        if route == "cpu_avx2":
            match = CPU_DONE.search(output)
            pairs, emitted = map(int, match.groups()) if match else (None, None)
        else:
            match = GPU_DONE.search(output)
            pairs, emitted = (expected_pairs, int(match.group(1))) if match else (None, None)
        if code or not match or pairs != expected_pairs:
            raise RuntimeError(f"{case} {route} repeat {repeat} failed:\n{output}")
        digest = sha256(pairs_file)
        hashes.add(digest)
        case_rows.append((seconds, peak_mb, pairs, emitted, digest))
        print(f"  {case:14s} {route:10s} run {repeat}/{repeats}: {seconds:.4f} s")

    if len(hashes) != 1:
        raise RuntimeError(f"{case} {route}: repeated runs produced different output hashes")
    digest = next(iter(hashes))
    if reference is not None:
        if digest != reference["output_sha256"] or case_rows[0][3] != reference["emitted_pairs"]:
            raise RuntimeError(f"{case} {route}: GPU output is not byte-identical to the CPU reference")

    times = [row[0] for row in case_rows]
    peaks = [row[1] for row in case_rows if row[1] is not None]
    median = statistics.median(times)
    raw_rows = [{
        "case": case, "route": route, "samples": samples, "features": features,
        "candidate_pairs": row[2], "repeat": repeat,
        "wall_seconds": f"{row[0]:.6f}",
        "peak_rss_mb": "" if row[1] is None else f"{row[1]:.3f}",
        "emitted_pairs": row[3], "output_sha256": row[4],
    } for repeat, row in enumerate(case_rows, 1)]
    summary = {
        "case": case, "route": route, "samples": samples, "features": features,
        "candidate_pairs": expected_pairs, "repeats": repeats,
        "median_seconds": f"{median:.6f}", "min_seconds": f"{min(times):.6f}",
        "max_seconds": f"{max(times):.6f}",
        "median_mpair_per_second": f"{expected_pairs / median / 1e6:.3f}",
        "peak_rss_mb": "" if not peaks else f"{max(peaks):.3f}",
        "emitted_pairs": case_rows[0][3], "output_sha256": digest,
        "speedup_vs_cpu": "1.000" if route == "cpu_avx2" else "",
        "correctness": "PASS", "determinism": "PASS",
    }
    return raw_rows, summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("exe_dir", nargs="?", type=Path, default=default_exe_dir())
    parser.add_argument("--repeats", type=int, default=5)
    parser.add_argument("--gpu-exe", type=Path, help="optional gbm_router executable")
    parser.add_argument("--output", type=Path, default=Path(__file__).resolve().parent / "out")
    args = parser.parse_args()
    if args.repeats < 1:
        parser.error("--repeats must be at least 1")

    exe_dir = args.exe_dir.resolve()
    count = executable(exe_dir, "gbm_count")
    if not count.is_file():
        raise SystemExit(f"ERROR: missing {count}; build the Release engines first (see README).")
    gpu = args.gpu_exe.resolve() if args.gpu_exe else None
    if gpu and not gpu.is_file():
        raise SystemExit(f"ERROR: missing GPU engine {gpu}; build gbm_router first (see README).")
    out_dir = args.output.resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    raw_rows, summary_rows = [], []

    print(f"PISCES quick benchmark | CPU: {count} | repeats: {args.repeats}")
    print(f"GPU: {gpu if gpu else 'SKIP (optional; use --gpu-exe to enable)'}")
    with tempfile.TemporaryDirectory(prefix="work_", dir=out_dir) as temporary:
        work = Path(temporary)
        for case, samples, features, seed in CASES:
            # The C++ self-test checks every AVX2 count against the scalar route.
            checked = subprocess.run(
                [str(count), "--selftest", str(samples), str(features), str(seed)],
                stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
            )
            if checked.returncode or "SELFTEST-OK" not in checked.stdout:
                raise RuntimeError(f"{case} correctness self-test failed:\n{checked.stdout}")

            matrix = work / f"{case}.gbm1.txt"
            subprocess.run(
                [str(count), "--gen", str(samples), str(features), str(seed), str(matrix)],
                check=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
            )
            cpu_raw, cpu_summary = run_route(
                "cpu_avx2", count, case, samples, features, matrix, args.repeats, work,
            )
            raw_rows.extend(cpu_raw)
            summary_rows.append(cpu_summary)
            if gpu:
                gpu_raw, gpu_summary = run_route(
                    "gpu_router", gpu, case, samples, features, matrix, args.repeats, work,
                    reference=cpu_summary,
                )
                gpu_summary["speedup_vs_cpu"] = (
                    f"{float(cpu_summary['median_seconds']) / float(gpu_summary['median_seconds']):.3f}"
                )
                raw_rows.extend(gpu_raw)
                summary_rows.append(gpu_summary)

    raw_fields = (
        "case", "route", "samples", "features", "candidate_pairs", "repeat", "wall_seconds",
        "peak_rss_mb", "emitted_pairs", "output_sha256",
    )
    summary_fields = (
        "case", "route", "samples", "features", "candidate_pairs", "repeats", "median_seconds",
        "min_seconds", "max_seconds", "median_mpair_per_second", "peak_rss_mb",
        "emitted_pairs", "output_sha256", "speedup_vs_cpu", "correctness", "determinism",
    )
    write_tsv(out_dir / "runs.tsv", raw_fields, raw_rows)
    write_tsv(out_dir / "summary.tsv", summary_fields, summary_rows)
    environment = {
        "created_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "os": platform.platform(),
        "cpu": os.environ.get("PROCESSOR_IDENTIFIER") or platform.processor(),
        "logical_cpu_count": os.cpu_count(),
        "python_harness": platform.python_version(),
        "cpu_engine": "gbm_count (C++ Release; AVX2)",
        "gpu_engine": "gbm_router (CUDA)" if gpu else None,
        "gpu_status": "tested" if gpu else "SKIP",
        "mode": "exact all-pairs count + hypergeometric screen; minc=3",
        "repeats": args.repeats,
    }
    (out_dir / "environment.json").write_text(
        json.dumps(environment, indent=2, ensure_ascii=False) + "\n", encoding="utf-8",
    )

    print("\ncase            route       samples features  median_s  Mpair/s speedup correctness determinism")
    for row in summary_rows:
        print(f"{row['case']:15s} {row['route']:11s} {row['samples']:7d} {row['features']:8d} "
              f"{float(row['median_seconds']):9.4f} {float(row['median_mpair_per_second']):8.2f} "
              f"{row['speedup_vs_cpu']:>7s} {row['correctness']:>11s} {row['determinism']:>12s}")
    print(f"\nBENCHMARK PASS\nRaw runs: {out_dir / 'runs.tsv'}\nSummary:  {out_dir / 'summary.tsv'}")


if __name__ == "__main__":
    main()
