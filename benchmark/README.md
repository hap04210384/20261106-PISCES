# Quick benchmark

This small benchmark complements the demo: the demo checks an end-to-end example;
this benchmark measures scaling and run-to-run variation. It uses the existing C++
Release engine and temporary synthetic matrices. No downloads, third-party Python
packages, or persistent benchmark datasets are needed. A GPU is optional.

Build `gbm_count` first (see the main README), then run from the repository root:

```bat
benchmark\run_benchmark.bat        :: Windows
```

```bash
bash benchmark/run_benchmark.sh   # Linux / macOS
```

An optional executable directory can be supplied, for example
`benchmark\run_benchmark.bat dist\cpu-windows-x64` or
`bash benchmark/run_benchmark.sh bin`. The default is five repetitions; use
`--repeats 3` for a shorter run.

## Optional GPU comparison

Build `gbm_router` (see the main README), then append its path, for example:

```bat
benchmark\run_benchmark.bat dist\cpu-windows-x64 --gpu-exe src\gbm\gbm_router.exe
```

```bash
bash benchmark/run_benchmark.sh bin --gpu-exe ./gbm_router
```

The GPU route uses the same matrices and repetitions as the CPU route. Every output
must be byte-identical to the CPU reference. `runs.tsv` contains separate CPU/GPU
rows; `summary.tsv` adds the same-machine GPU speedup over the median CPU time.
Without `--gpu-exe`, the GPU route is reported as `SKIP`. An explicitly requested
GPU run fails on CUDA errors or output mismatches rather than silently skipping.

Three cases separate sample scaling (2,000 to 8,000 samples) from feature scaling
(2,000 to 8,000 features). Before timing each case, the C++ `--selftest` checks every
AVX2 pair count against the scalar route. All timed runs must be byte-identical.
Python only orchestrates the benchmark; it performs no measured counting.

Outputs are written to the ignored `benchmark/out/` directory:

- `runs.tsv`: wall time, peak resident memory, emitted pairs and SHA-256 for every run;
- `summary.tsv`: median/min/max time, throughput and correctness/determinism checks;
- `environment.json`: operating system, CPU and benchmark configuration.

Peak RSS is host-process memory, not GPU device memory. Timing includes process startup, input reading, exact counting, screening and output
writing. Results depend on the machine and background load; do not require them to
match the study's hardware-specific numbers. Use an otherwise idle machine for clean
timing. `BENCHMARK PASS` denotes correct and deterministic execution, not a fixed speed.
The full study-scale experiments remain in `scripts/` and `results/`.
