# A light Milky Way and the fate of the Local Group

Code and results for the paper

> **Does a Light Milky Way Merge with Andromeda within 10 Gyr? Merger Probabilities for Gaia-era Milky Way Masses and
> Andromeda Proper Motions**
> Y. W. Jong (2026), PHYS1002 research essay, The Hong Kong University of Science and Technology.

The declining *Gaia* rotation curve has been read as implying a Milky Way (MW) of only ≈2 × 10¹¹ M☉, well below the
masses used in recent MW–M31 merger calculations. This repository extends the public semi-analytic orbit model of
**Sawala et al. (2025, *Nature Astronomy* 9, 1206; [TillSawala/MW-M31](https://github.com/TillSawala/MW-M31))** to MW
halo masses of 2–14 × 10¹¹ M☉, for two sets of M31 proper motions:

* **S25**: the *Gaia* EDR3 motions of Sawala et al. (2025);
* **W26**: the systematics-corrected motions of Wu et al. (2026, *ApJL* 1001, L19).

**Main result.** For NFW haloes with the standard concentration, the probability of a merger within 10 Gyr falls
from 0.92 (W26) and 0.55 (S25) at 10¹² M☉ to 0.35 and 0.24 at 2 × 10¹¹ M☉ with the fiducial M31 and M33 (0.47 and 0.28 with the 2.6 × 10¹² M☉ M31 and M33 at its rotation-curve mass, below); the merger is delayed rather than avoided
(0.76 and 0.61 within 20 Gyr). A light MW merges promptly mainly when the M31–M33 pair's transverse velocity is small,
so M33's proper motion and mass matter (`analysis/m33_interaction.py`). For the light MW closest to the data (c = 15–30,
M33 at its rotation-curve mass expressed as M200c), the 10-Gyr probability is 0.50–0.57 (S25) and 0.49–0.59 (W26) with
the fiducial M31 (1.3 × 10¹² M☉), and 0.66–0.80 and 0.80–0.89 with the 2.6 × 10¹² M☉ M31 that the simulation-calibrated
Local Group mass requires: roughly even or better odds, within NFW models.

## Repository layout

```
model/         the orbit model and the wrapper that runs it
experiments/   shell scripts that produce every run in results/ (run from anywhere; they cd to the root)
analysis/      summaries, diagnostics and auxiliary calculations on the saved runs
checks/        consistency checks and the author's independent checks of key numbers
figures/       plotting scripts and the paper figures (PDF, PNG; file numbers follow the order they were made, see below)
results/       every run: a .json summary and a .npz of per-sample masses and merger times
```

| Path | What it is |
|---|---|
| `model/sawala_core.py` | Model functions copied **verbatim** from code cells 4–28 of `galaxies.ipynb` in TillSawala/MW-M31 (commit `e04820e`). Not modified. |
| `model/run_model.py` | Driver. Caches sky positions (`coord_cache.json`, from NED), vectorises the initial-condition transform (bit-identical to the original), integrates in parallel, saves per-sample masses and merger times, and tracks merged remnants (bookkeeping only; see below). Presets `sawala` and `wu`; options `--mw`, `--set KEY=VALUE`, `--df`, `--soft`, `--thresh`, `--clip`, `--tend`. |
| `model/tracked.py` | Reads the remnant-tracked merger probability within a given horizon from a run's `.npz`. |
| `checks/check_ics.py` | Verifies that the vectorised initial conditions equal the original `CreateICs` exactly. |
| `checks/check_table_value.py` | Re-counts one Table 5 value from the raw per-sample output, without `tracked.py` or the JSON summaries (check H2). |
| `checks/my_checks.py` | Converts Corbelli et al. (2014)'s virial mass of M33 to M200c (check H1); NFW mass within 20 kpc of a 2 × 10¹¹ M☉ MW for c = 10–30, against the observed value and the ΛCDM mean concentration (check H3). |

## From the paper to the code

| Paper | Experiment script(s) | Results | Analysis / plot |
|---|---|---|---|
| Table 2: reproduction of S25 and W26 | `reproduce.sh` | `results/*.json` (top level) | — |
| App. A: S25 Fig. 6 rebinning check | (50,000-sample fiducial run) | `results/sawala_MW-M31-M33-LMC_N50000.*` | `analysis/fig6_binning.py` |
| Fig. 1 (`fig1_Pmerge_vs_MMW.pdf`): P_merge vs MW mass | `grid.sh`; 20 Gyr: `round2.sh` (R1) | `results/grid/`, `results/round2/t20/` | `figures/plot_grid.py` |
| Fig. 2 (`fig4_mw_lmc_plane.pdf`): MW × LMC plane | `lmc_grid.sh`, `lmc_grid_missing.sh`, `round2.sh` (R3) | `results/lmc/`, `results/round2/lmc/` | `figures/plot_lmc.py` |
| Fig. 3 (`fig3_timing_plane.pdf`): MW × M31 plane, timing argument | `timing_grid.sh`, `round2.sh` (R7) | `results/timing/`, `results/round2/timing/` | `analysis/timing.py`, `figures/plot_timing.py` |
| Fig. 4 (`fig2_robustness.pdf`, App. B): robustness | `robust.sh`, `cm_grid.sh`, `round2.sh` (R6), `round2b.sh` | `results/robust/`, `results/cm/`, `results/round2/{robust,cm}/` | `figures/plot_robust.py` |
| Table 4 (App. C): friction diagnostic | `diag_grid.sh` | `results/diag/` | `analysis/diag_friction.py`, `analysis/diag_summary.py` |
| Table 5 (App. D): one input changed | `round2.sh` (R2, R4, R5), `round2c.sh`, `round3.sh` | `results/round2/`, `results/round3/` | `analysis/round2_summary.py` |
| Table 5: most defensible scenario (M33 = 3.6 × 10¹¹, M200c) | `round5.sh` (c = 20), `round5b.sh` (c = 15, 30) | `results/round5/t20/` | `model/tracked.py` |
| Table 5: most defensible scenario with M31 at the Local Group-consistent 2.6 × 10¹² M☉ (c = 10–30) | `round6.sh` | `results/round6/t20/` | `model/tracked.py` |
| Table 6 (App. D): M31+M33 barycentre diagnostic (Sect. 4) | — (no integrations) | `results/round6/m33_interaction.json` | `analysis/m33_interaction.py` |
| Table 5: same with M33 = 4.3 × 10¹¹ (superseded) | `round3b.sh` (c = 20), `round4.sh` (c = 15, 30) | `results/round3/t20/`, `results/round4/t20/` | `model/tracked.py` |
| Sect. 3.5: compact MW, enclosed mass | — | `results/round2/compact_mw_enclosed_mass.json` | `analysis/mass_definition.py`, `checks/my_checks.py` |
| Sect. 3.3: LMC fate in 20-Gyr runs | — | `results/round2/lmc_fate_t20.json` | `analysis/lmc_fate_t20.py` |
| Sect. 4: fraction of samples with v_t > 66.5 km/s | — | `results/round2/vt_fraction.json` | `analysis/vt_fraction.py` |

The `round*` scripts are named after the stage of the project in which they were added; each starts with a comment
saying what it runs and why. Every run uses fixed per-parameter seeds, as in the original code, so runs that share N
and seeds are paired sample by sample, and results are reproducible exactly.

## Reproducing

```bash
git clone https://github.com/JYWTom/light-milky-way-m31.git && cd light-milky-way-m31
python3 -m venv venv && venv/bin/pip install -r requirements.txt
venv/bin/python checks/check_ics.py              # consistency check (seconds)
PY=venv/bin/python experiments/reproduce.sh      # Table 2; ~10 min on 48 cores
venv/bin/python figures/plot_grid.py             # Fig. 1 from the saved results
venv/bin/python checks/my_checks.py              # checks H1 and H3 (seconds)
```

All figures and tables can be rebuilt from `results/` without rerunning the model. A full 2500-sample four-body run
takes 3–8 minutes on 48 cores. The runs used Python 3.12 on a 48-core
Linux server, with the package versions in `requirements.txt`.

### Reproduction of the published values (N = 2500 unless stated)

| System | Published | This code |
|---|---|---|
| MW+M31 (S25) | 44% | 43.7 ± 1.0% |
| MW+M31+M33 (S25) | 63% | 63.4 ± 1.0% |
| MW+M31+LMC (S25) | 37% | 37.2 ± 1.0% |
| MW+M31+M33+LMC (S25) | 54% | 53.5 ± 1.0% |
| MW+M31+M33+LMC (S25, N = 50,000) | "just over 50%" | 52.4 ± 0.2% |
| MW+M31+M33+LMC (W26) | 90% | 91.0 ± 0.6% |

The S25 values agree to within 0.5σ (binomial); the W26 value is 1.7σ above the published 90%, which is rounded.

## Merger bookkeeping (paper Appendix E)

`calculate_mergers` in the original code records an MW–M31 merger when *either* galaxy ceases to exist, including
when a third body absorbed it. At low MW mass M33 can outweigh and absorb the MW (the LMC never did in any of our
runs). `run_model.py` therefore attributes each absorption to the absorbing body and follows the merged remnant, so
an MW–M31 merger is counted when the material of both galaxies first ends up in one body. The raw records are kept
unchanged (`idx_merger_M31_MW`) and reproduce the original code exactly; the tracked value
(`idx_merger_M31_MW_tracked`) differs from the raw one by ≤ 0.005 in the mass grid.

## Licence and credit

GPL-3.0, inherited from the upstream code by T. Sawala et al., whose model this repository uses unchanged. If you use
this code, please cite Sawala et al. (2025) and Wu et al. (2026).

## AI assistance

The wrapper, analysis and plotting scripts were written with the assistance of Claude (Anthropic) via Claude Code,
under the author's direction; see the paper's acknowledgements.
