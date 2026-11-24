# A light Milky Way and the fate of the Local Group

Code and results for the paper *"Does a Light Milky Way Still Merge with Andromeda? Merger Probabilities for Gaia-era Milky Way Masses and Andromeda Proper Motions"* (PHYS1002 research essay, HKUST, 2026).

The analysis extends the public semi-analytic orbit model of **Sawala et al. (2025, Nature Astronomy 9, 1206; [github.com/TillSawala/MW-M31](https://github.com/TillSawala/MW-M31))** to Milky Way halo masses of 2–14 ×10¹¹ M☉. It runs for the proper-motion solutions of Sawala et al. (2025, "S25") and Wu et al. (2026, ApJL 1001, L19, "W26").

## Contents

| File | Purpose |
|---|---|
| `sawala_core.py` | Model functions copied **verbatim** from code cells 4–28 of `galaxies.ipynb` in TillSawala/MW-M31 (commit `e04820e`). Not modified. |
| `run_model.py` | Driver/wrapper. Caches sky positions (NED; `coord_cache.json`), vectorises the initial-condition transform (bit-identical to the original), integrates in parallel, saves per-sample masses and merger times. Presets `sawala` and `wu`; options `--mw`, `--set KEY=VALUE`, `--df`, `--soft`, `--thresh`, `--clip`. |
| `check_ics.py` | Verifies that the vectorised initial conditions equal the original `CreateICs` exactly. |
| `reproduce.sh` | Experiment 1: reproduce the published S25 and W26 merger probabilities. |
| `grid.sh` | Experiment 2: fixed MW mass grid (Fig. 1). |
| `robust.sh` | Experiment 3: robustness variants (Appendix figure). |
| `timing.py`, `timing_grid.sh` | Experiment 4: classical timing-argument masses; MW × M31 mass grid (Fig. 3). |
| `lmc_grid.sh`, `lmc_grid_missing.sh` | Experiment 5: MW × LMC mass grid (Fig. 4). The second script reran cells that failed to save because of a disk-quota error. |
| `mass_definition.py` | NFW M200 equivalent to published enclosed-mass measurements. |
| `plot_*.py` | Figures 1–4 from the saved results. |
| `results/` | All run outputs: one `.json` summary and one `.npz` of per-sample merger times and masses for each run. |
| `figures/` | The paper figures (PDF and PNG). |

## Reproducing

```bash
git clone https://github.com/TillSawala/MW-M31.git sawala_MW-M31   # upstream, for reference only
python -m venv venv && venv/bin/pip install numpy scipy astropy colossus tqdm matplotlib pillow
venv/bin/python check_ics.py                     # consistency check (seconds)
PY=venv/bin/python ./reproduce.sh                # ~10 min on 48 cores
venv/bin/python plot_grid.py                     # figures from results/
```

The original runs used Python 3.12, numpy 2.5.5, astropy 8.0.3 and COLOSSUS, on a 48-core Linux server. Each configuration uses fixed per-parameter seeds (as in the original code), so the results are reproducible sample by sample.

### Reproduction of the published values (N = 2500 unless stated)

| System | Published | This code |
|---|---|---|
| MW+M31 (S25) | 44% | 43.7 ± 1.0% |
| MW+M31+M33 (S25) | 63% | 63.4 ± 1.0% |
| MW+M31+LMC (S25) | 37% | 37.2 ± 1.0% |
| MW+M31+M33+LMC (S25) | 54% | 53.5 ± 1.0% |
| MW+M31+M33+LMC (S25, N = 50,000) | "just over 50%" | 52.4 ± 0.2% |
| MW+M31+M33+LMC (W26) | 90% | 91.0 ± 0.6% |

## Known limitation of the merger bookkeeping
`calculate_mergers` (original code) records an MW–M31 merger when *either* galaxy ceases to exist. When the LMC is heavier than the MW, it can absorb the MW. The original code then does not follow the merged remnant. For those samples we report a bracket: the value with them excluded (lower bound) and with them counted (upper bound). See the paper, Sect. 3.2.

## Licence and credit
GPL-3.0, inherited from the upstream code by T. Sawala et al., whose model this repository uses unchanged. If you use this code, please cite Sawala et al. (2025) and Wu et al. (2026).

## AI assistance
The wrapper, analysis and plotting scripts were written with the assistance of Claude (Anthropic) via Claude Code, under the author's direction; see the paper's acknowledgements.
