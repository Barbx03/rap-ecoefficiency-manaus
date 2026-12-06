# rap-ecoefficiency-manaus

Data and code for the paper **"High-RAP Asphalt Mixtures in Manaus: Strength-Based Carbon Efficiency"**
(Barboza, Barbosa and Seixas — IABSE Congress Milan 2027, submission 797).

The experimental data were first reported in Portuguese in
Barboza B.S. and Barbosa K.M., *RECIMA21*, 2026, 7(12): e71210086, doi: 10.47820/recima21.v7i11.10086.

## Contents

| Path | Description |
|---|---|
| `DATA_DICTIONARY.md` | Columns, units, sources and fixed parameters |
| `reproduce.py` | One-command reproduction with automatic checks against the paper |
| `tests/test_pareto.py` | Unit tests of the dominance routine |
| `data/specimens_individual.csv` | 120 individual specimen results (Marshall and ITS) |
| `data/mixtures_summary.csv` | Means and standard deviations of 3 individually mixed Marshall specimens for each of the 20 combinations (RAP 20–50 %, binder 4,5–6,5 %): stability, flow, ITS, Gmb, Gmm and indicative volumetrics |
| `stats_simple_effects.py` | Two-way ANOVA check from summary statistics, simple effects of RAP at each binder content and Tukey groups |
| `ecoefficiency_mc.py` | Monte Carlo framework: per-tonne cost and emissions, strength-based intensities (CI, CC), probabilistic air-void feasibility, Pareto screening, convergence and sensitivity |
| `figures.py` | Figures 1–3 of the paper (EN and PT) |
| `results/` | Outputs: `baseline.json`, `convergence.json`, `sensitivity.json`, `simple_effects.json`, `pareto_threshold_sensitivity.json` (P(Pareto-optimal) of each mixture for thresholds of 0; 0,5; 1; 2 and 5 %) and `mass_balance.csv` (memory of calculation: masses of virgin aggregate, RAP, RAP binder, RAP mineral and virgin binder, cost and emissions per tonne for D = 1; 0,75; 0,5) |

## How to run

One command reproduces every number, table and figure of the paper and checks them against the published values:

```bash
pip install -r requirements.txt
python reproduce.py            # prints OK/FAIL for each check; exit code 0 = all match
```

Unit tests of the Pareto dominance routine (clear dominance, trade-offs, ties within the 1 % threshold):

```bash
python -m pytest tests          # or: python tests/test_pareto.py
```

Individual steps:

```bash
pip install -r requirements.txt
python stats_simple_effects.py
python ecoefficiency_mc.py      # about 10 s
python figures.py
```

Random seed: 2027 (baseline). All results in the paper are reproduced by the commands above.

## Model summary

- Mass balance per tonne with the RAP binder (5,92 %) credited and a blending degree D: `B_v = B_v,full + (1 − D)·p_RAP·M_RAP`; RAP mass fixed by the design proportions, extra virgin binder replaces virgin aggregate (total = 1 000 kg)
- Cost `C = Σ m_i p_i`; emissions `E = E0·[(1 − kR) + f_d·m_w·Δw·R/100] + EF_b·(B_v − B_v,full)` — literature model at full blending, drying penalty for extra RAP moisture Δw (scenario variable; f_d = 0,40, m_w = 0,11) and production of the extra virgin binder when D < 1 (EF_b = 0,530 kg CO2e/kg, Eurobitume LCA 4.0; range 0,205–1,098, De Bortoli et al. 2024)
- Strength-based intensities `CI = E/ITS`, `CC = C/ITS` — these express eco-efficiency per unit of tensile strength, **not** pavement performance or service life
- Air-void criterion (not full DNIT 031/2024-ES compliance; the filler-to-binder ratio is not met by any mixture): `3 % ≤ Vv ≤ 5 %` with Vv uncertainty from specimen scatter, Rice reading resolution (±0,8 pp), Gmm estimation error (0,45 pp) and a common systematic shift U(−1,2; 0) pp
- Pareto screening: minimise cost and emissions per tonne, maximise ITS, with a 1 % indifference threshold (`PARETO_TOL`): differences below 1 % in any objective are treated as ties. Strict dominance (`p_par3_strict` in `baseline.json`) keeps almost all 50 % RAP mixtures on the front only because of emission differences of about 0,06 kg CO2e/t (0,2 %)
- Input distributions are listed in `BASE` inside `ecoefficiency_mc.py` and in Table 1 of the paper; they are assumptions and should be replaced by regional data where available

## Limitations

ITS is the only tensile property measured on all mixtures; fatigue, resilient modulus and moisture damage were not tested.
The emission model depends only on RAP content and is extrapolated beyond 30 % RAP. Replicates represent laboratory, not plant, variability.

## License

Code: MIT. Data: CC BY 4.0. Please cite the paper and the RECIMA21 article when using the data.
