# PISCES

Exact population-scale interaction discovery formulated as a native matrix workload.

Gene Bitmap Mining (GBM) reproducibility code: exact pair-level co-occurrence mining
on genome x gene-family presence/absence bitmaps. GBM is the counting engine of the
PISCES framework (SIMT + tensor-core routes, bit-identical output).

The engines are also a **standalone tool**: any feature-by-sample
presence/absence table (microbial gene families, GWAS variants, protein
domains, binarized k-mers, ...) can be screened for exactly tested,
multiplicity-controlled pairwise associations — see
[Using PISCES on your own data](tutorials/your_own_data.md) and the
one-command entry point `pisces_run.bat` / `pisces_run.sh`.

## Run the demo first (about a minute, no downloads, no GPU)

Requirements: Python 3, an AVX2-capable CPU, and MSVC C++ on Windows or g++ on
Linux/macOS. Windows build scripts automatically locate the installed MSVC toolset;
CUDA is needed only for the optional GPU engines.

The fastest way to see the pipeline work end to end is the bundled synthetic demo
(2,000 genomes x 600 families, 18 planted interactions with known ground truth).
Build the two CPU engines, then run one command:

```
# 1. build (Release; MSVC on Windows, g++ elsewhere — one command either way)
src\gbm\build_dist.bat                              # Windows (MSVC, produces dist\cpu-windows-x64\)
g++ -O3 -mavx2 -DNDEBUG -std=c++17 -o src/gbm/gbm_count src/gbm/gbm_count.cpp   # Linux/macOS
g++ -O3 -mavx2 -DNDEBUG -std=c++17 -o src/gbm/gbm_stats src/gbm/gbm_stats.cpp

# 2. run
demo\run_demo.bat        # Windows
bash demo/run_demo.sh    # Linux / macOS
```

It exact-counts all pairs, applies the deviation screen, runs the Fisher layer and
checks the calls against the planted truth, printing `DEMO PASS` in about a second.
What to look for, and the reference output your run should reproduce byte-for-byte:
[demo/README.md](demo/README.md). To screen your own table instead, see
[Using PISCES on your own data](#using-pisces-on-your-own-data) below.

## Quick benchmark (CPU; optional GPU, no downloads)

After building `gbm_count`, run `benchmark\run_benchmark.bat` on Windows or
`bash benchmark/run_benchmark.sh` on Linux/macOS. This complements the demo with
three scaling cases, five repeated timings per case, peak-memory measurement, and
C++ scalar-vs-AVX2 correctness checks. To compare a built `gbm_router`, append
`--gpu-exe <path>`; every GPU result must be byte-identical to its CPU reference,
and the summary reports the same-machine speedup. Outputs go to `benchmark/out/`;
generated data are temporary. See [benchmark/README.md](benchmark/README.md).
`BENCHMARK PASS` checks correctness and determinism, not a hardware-independent
speed target.

## Contents

- `src/gbm/gbm_count.cpp` — all-pairs exact co-occurrence counting (AVX2, Release).
  Modes: `--gen`, `--count` (with optional `dep` depletion rule), `--countpruned`, `--selftest`.
- `src/gbm/gbm_stats.cpp` — pair-level statistics: two-sided Fisher exact (R-compatible
  definition), odds ratio, BH-FDR. Modes: `--randtables`, `--fisherfile`, `--pairs`.
- `src/gbm/gbm_sim.cpp` — ground-truth interaction planting (co-occurrence / mutual
  exclusion / conditional) and permutation-null verification. Modes: `--plant`, `--permnull`.
- `src/gbm/gbm_approx.cpp` — MinHash-LSH approximate prefilter baseline (E-group comparison).
  Modes: `--lsh`, `--compare`.
- `src/gbm/gbm_router.cu` — CUDA tensor-core (BMMA) counting engine with a measurement-driven
  router that prices each enumeration wave on the matrix engine vs the SIMT engine and routes
  it to the cheaper one (hysteresis + wave cap; byte-identical output on both paths).
  Anti-monotone pruning and the hypergeometric deviation screen run in the same pass.
- `src/gbm/gbm_pair_gpu.cu` — CUDA pair census (matrix engine only; timing/campaign binary).
- `src/gbm/gpu_probe.cu` — FP32 / tensor-core / memory-bandwidth capability probe used to
  calibrate the router cost table on a new GPU.
- `src/gbm/to_gbm1.py` — generic encoder from any presence/absence input to GBM1:
  plain CSV/TSV matrices (features x genomes), roary `gene_presence_absence.csv`,
  Panaroo `gene_presence_absence.Rtab`, and two-column long lists; format is
  auto-detected (`--style` to force). Deterministic: the same input always yields
  byte-identical GBM1.
- `src/gbm/h5_to_gbm1.py` — converts a PPanGGOLiN/PanGBank pangenome HDF5 file into the
  GBM1 text bitmap matrix (data preparation only; all experiments run in the C++ engines).
- `src/gbm/pangbank_to_gbm1.py` — converts a PanGBank pangenome HDF5 (flat layout, blosc2
  compression; requires `pip install hdf5plugin`) into the GBM1 text bitmap matrix.
- `scripts/gen_pooled_gbm1.py` — pools several per-species GBM1 matrices into one
  multi-species genome-by-family bitmap (families namespaced per species as
  `prefix|family` to avoid collisions). Data preparation only.
- `scripts/filter_cross_species_gbm1.py` — from a pooled multi-species GBM1 matrix,
  keeps only families present in >=2 species (per-species column ranges are passed
  on the command line). Data preparation only.
- `scripts/overnight_species_sweep.py` — scripted, resumable exact screen of every
  species pangenome in a PanGBank collection: per species it downloads the pangenome
  via the REST API, converts it to GBM1, runs `gbm_router.exe --count`, and appends a
  row to a run log; completed species are skipped on restart. This is the script
  behind the catalog-scale screen.
- `scripts/probe_all_sizes.py` — clean GPU-idle re-measurement of per-species counting
  wall-clock from a sweep run log (the core-set timing protocol).
- `src/gbm/annotate_vfdb.py` — maps gene families to VFDB virulence factors (k-mer Jaccard).
- `src/gbm/*.bat` — MSVC Release build scripts (`/O2 /arch:AVX2 /DNDEBUG`); GPU builds:
  `build_router.bat` (single-arch sm_86) and `build_fatbin.bat` (fat binary sm_86/89/90/120
  + PTX JIT for gbm_router, gbm_pair_gpu, gpu_probe); `build_probe.bat` (probe fat binary);
  `build_dist.bat` (static-runtime CPU pack into `dist/cpu-windows-x64/`, no MSVC runtime
  DLLs needed); and the real-data end-to-end pipeline (`run_pipeline_real.bat`).

## Data availability

**Demo data (ships with the repository).** `data/demo/` contains a synthetic GBM1
matrix (2,000 genomes x 600 gene families) with 18 planted interactions and their
ground truth — generated by `gbm_count --gen` + `gbm_sim --plant`, free of any
data-provider terms. Run the full pipeline on it in one step (`demo/run_demo.sh`
or `demo\run_demo.bat`, about a second on a laptop); see `demo/README.md`.

**Study data (download from public sources; not redistributed).** The genome x
gene-family presence/absence matrices behind the reported experiments are
derived from a public, precomputed microbial pangenome resource (PanGBank, built
with PPanGGOLiN). Because of data-provider terms, the derived matrices and the
source pangenome file are NOT redistributed here. To reproduce:

1. Query the PanGBank REST API for the species-level pangenome of interest
   (`GET /pangenomes/?pangenome_name=<species>`), then download the pangenome file
   (`GET /pangenomes/{id}/file`). API base: `https://pangbank-api.genoscope.cns.fr`.
   The study used the GTDB_refseq collection release 2.0.0
   pangenome of Klebsiella pneumoniae (2001 genomes, 54590 gene families, PanGBank
   id 11756): `https://pangbank-api.genoscope.cns.fr/pangenomes/11756/file`.
2. Convert with `python src/gbm/h5_to_gbm1.py <pangenome.h5> <matrix.txt>`.
3. Run the pipeline (`run_pipeline_real.bat` shows the exact steps and parameters).

**Catalog-scale screen (Fig. 3b).** Fig. 3b reports clean GPU-idle counting
wall-clock for an 80-species core set (76,239 genomes, 1.81M gene families;
median 5.0 s per species, range 0.43–35.9 s) drawn from a complete exact screen
of all 2,044 GTDB_refseq 2.0.0 species pangenomes in the PanGBank resource —
219,611 genomes and 19.8M gene families in total, 4.04 billion candidate pairs
emitted from 151 billion tested in about one hour of GPU counting on one
workstation. To reproduce the sweep, run `python scripts/overnight_species_sweep.py`
(it walks every pangenome of the collection: download via the API above, convert
with `src/gbm/h5_to_gbm1.py` or `src/gbm/pangbank_to_gbm1.py` for the blosc2 flat
layout, then `gbm_router.exe --count <species>_gbm1.txt <species>_pairs.tsv`); the
per-species run log and the core-80 re-timed table are published under `results/`
(`species_sweep_log.csv`, `species_retime_core80.csv`). Clean per-species timing is
re-measured with `python scripts/probe_all_sizes.py` on an otherwise idle GPU.

**Six-pathogen panel.** Six release-2.0.0 pangenomes are also screened separately:
K. pneumoniae (id 11756; 2,001 genomes x 54,590 families),
E. coli (id 615; 2,006 x 58,774), M. tuberculosis (id 8874; 2,001 x 36,370),
P. aeruginosa (id 1318; 2,002 x 57,960), S. aureus (id 1463; 2,002 x 15,203),
and a second K. pneumoniae pangenome (id 774; 2,002 x 55,185; the external
replication cohort of experiment E-E04). Download each pangenome via the API as
above and convert each to GBM1, then run the exact counting screen per species.
The pooled 12,014-genome matrix (12,014 genomes x 278,082
families) can be rebuilt with `scripts/gen_pooled_gbm1.py pooled.txt
kpn=kpn_gbm1.txt eco=eco_gbm1.txt mtb=mtb_gbm1.txt pau=pau_gbm1.txt sau=sau_gbm1.txt
pang774=pang774_gbm1.txt`; on the 8-GB reference card a full pooled-matrix count
exceeded single-card working memory, which is why the panel is reported as
per-species screens.

**Any other input.** The engines consume a GBM1 presence/absence bitmap, and GBM1 is
the only PISCES-specific format in the pipeline. Any tool that can emit a feature x
genome presence/absence table can therefore feed the pipeline through
`src/gbm/to_gbm1.py` — including standard pangenome toolchains (roary, Panaroo,
PPanGGOLiN/PanGBank via the HDF5 converters above) or a hand-built CSV/TSV matrix.
Encoding is a one-pass linear, deterministic step: the same input table always
produces byte-identical GBM1, so results do not depend on how the bitmap was
produced. See `src/gbm/to_gbm1.py --help` (header docstring) for the accepted
layouts and the auto-detection rules.

VFDB virulence factor database: http://www.mgc.ac.cn/VFs/ (VFDB_setA_pro).
ResFinder resistance database: https://bitbucket.org/genomicepidemiology/resfinder_db

SHA-256 checksums of the derived matrices used in the study are listed in
`data_manifest_sha256.txt`; rebuild the inputs as above and verify before
re-running experiments. Synthetic equivalents for all planted benchmarks are
generated by `gbm_sim --plant` (no download needed).

## Quick start

Build (Windows/MSVC): run `src/gbm/build_gbm.bat`, `src/gbm/build_stats.bat`,
`src/gbm/build_sim.bat` and `src/gbm/build_approx.bat` (one engine per script;
`build_gbm.bat` builds `gbm_count.exe` only). All builds are Release (`/O2 /arch:AVX2 /DNDEBUG`). Then:

```
gbm_count.exe --gen 512 2000 42 demo.txt        # synthetic GBM1 matrix
gbm_count.exe --count demo.txt pairs.tsv 5 dep  # exact all-pairs count + depletion rule
gbm_stats.exe --pairs pairs.tsv stats.tsv       # Fisher two-sided p + odds ratio
gbm_sim.exe --plant demo.txt planted.txt truth.tsv 10 10 10 7   # planted ground truth
```

Build (Linux/macOS): `g++ -O3 -mavx2 -DNDEBUG -std=c++17 -o gbm_count src/gbm/gbm_count.cpp`
(same for `gbm_stats`, `gbm_sim`, `gbm_approx`).

Build (GPU engines, any OS with CUDA 12.x): `nvcc -O3 -DNDEBUG -std=c++17
-gencode=arch=compute_86,code=sm_86 -gencode=arch=compute_89,code=sm_89
-gencode=arch=compute_90,code=sm_90 -gencode=arch=compute_120,code=sm_120
-gencode=arch=compute_120,code=compute_120 -o gbm_router src/gbm/gbm_router.cu`
(same for `gbm_pair_gpu.cu`, `gpu_probe.cu`). The fat binary runs on Ampere, Ada
Lovelace, Hopper and Blackwell cards; older architectures fall back to PTX JIT.
On Windows, `src/gbm/build_fatbin.bat` builds all three engines at once.

## Using PISCES on your own data

`pisces_run.bat` (Windows) / `pisces_run.sh` (Linux/macOS) runs the full
pipeline in one command — encode any presence/absence table (roary, Panaroo,
PPanGGOLiN/PanGBank HDF5, plain CSV/TSV, two-column long list), count all
pairs exactly, and emit a candidate table with odds ratio, two-sided Fisher
exact p and BH-FDR:

```
pisces_run.bat gene_presence_absence.csv my_run        # Windows
./pisces_run.sh gene_presence_absence.Rtab my_run      # Linux/macOS
```

Output `my_run/candidates.tsv`: `famA famB c11 c10 c01 c00 odds_ratio p_fisher
padj_BH_screened padj_BH_allpairs rank`; filter `padj_BH_allpairs < 0.05` for
the conservative call set. A worked roary-to-candidates walkthrough, the input
formats accepted by the encoder, and the scope of applicable feature types are
in [tutorials/your_own_data.md](tutorials/your_own_data.md).

## Installation options

- **Docker, CPU reference build** (AVX2, no CUDA): `docker build -t gbm . && docker run --rm gbm`.
- **Docker, GPU build** (tensor-core engines, needs the NVIDIA container runtime):
  `docker build -f Dockerfile.gpu -t gbm-gpu . && docker run --rm --gpus all gbm-gpu`.
- **conda** (CPU engines): `conda build conda-recipe && conda install --use-local gbm-tools`.
- **Prebuilt static Windows binaries** (no MSVC runtime needed): build with
  `src/gbm/build_dist.bat`; output lands in `dist/cpu-windows-x64/`. Release zips
  are attached to GitHub Releases when published.
- **Demo**: `bash demo/run_demo.sh` (or `demo\run_demo.bat`) — the full pipeline on
  the bundled synthetic dataset with planted ground truth; finishes in about a
  second and self-checks recovery of the planted interactions.

- **Tests**: `python3 tests/smoke_test.py <exe-dir>` — end-to-end checks
  (determinism, exactness against an independent recount, R-compatible Fisher
  p-values, planted-pair recoverability, depletion eligibility rule).
- **Tutorial**: `tutorials/demo_walkthrough.ipynb` walks through the full pipeline
  on a synthetic matrix.
- **CI**: `.github/workflows/ci.yml` builds the engines and runs the smoke test
  on Linux (g++) and Windows (MSVC) for every push.

## Baselines

pyseer (>=1.3.11, FE and LMM modes) and Scoary (1.1.4) are used as gene-level association
baselines. They are standard open-source tools installed from their official repositories.
Note for Windows users: the Windows port used in early development required two
compatibility patches to Scoary and stubs for pyseer's VCF/enet paths; on Linux/macOS
the stock releases work unchanged.

## License and attribution

MIT (see LICENSE). If you use this code, please cite the associated study.
