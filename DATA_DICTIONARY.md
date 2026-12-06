# Data dictionary — `data/mixtures_summary.csv`

One row per combination of RAP content and total binder content (4 × 5 = 20 combinations).
Each combination has **n = 3 individually mixed Marshall specimens per test** (3 for stability/flow and 3 for ITS; 120 specimens in total).
Values are means and sample standard deviations reported in the original study (Barboza and Barbosa, RECIMA21, 2026, 7(12): e71210086).
Decimal separator in this file: point.

| Column | Unit | Description |
|---|---|---|
| `rap_pct` | % | RAP content, by mass of virgin aggregate plus RAP (20, 30, 40, 50) |
| `binder_pct` | % | Total binder content, including the RAP binder (4.5 to 6.5) |
| `n` | – | Specimens per test and combination |
| `gmb` | – | Bulk specific gravity of the compacted specimens (DNIT 428/2022-ME), mean |
| `stability_kgf_mean`, `stability_kgf_sd` | kgf | Marshall stability (DNIT 447/2024-ME); 1 kgf = 9,80665 N |
| `flow_mm_mean`, `flow_mm_sd` | mm | Marshall flow |
| `its_mpa_mean`, `its_mpa_sd` | MPa | Indirect tensile strength (DNIT 136/2018-ME) |
| `gmm` | – | Theoretical maximum specific gravity |
| `gmm_source` | – | `measured` (Rice method, DNIT 427/2020-ME, 5 g balance) for 20 % and 30 % RAP; `estimated` (effective specific gravity of the blend) for 40 % and 50 % RAP |
| `vv_pct_mean`, `vv_pct_sd` | % | Air voids (SD from the Gmb scatter of the 3 specimens) |
| `vma_pct` | % | Voids in the mineral aggregate |
| `vfa_pct` | % | Voids filled with asphalt (RBV) |

**Fixed parameters** (in `ecoefficiency_mc.py`): RAP binder content 5,92 % (centrifuge extraction, DNER-ME 053/94);
aggregate price BRL 81,51/t (SINAPI 104361, Sept. 2026); binder price BRL 5 000,67/t (DER-PR, Mar. 2025); RAP processing BRL 25/t;
E0 = 51,2 kg CO2e/t (Vieira da Silva et al., 50th RAPv, 2025; cradle-to-gate: materials, transport to plant, plant processing);
k = 0,0056 per % RAP (Frota, 2023); EF_b = 0,530 kg CO2e/kg (Eurobitume LCA 4.0, 2025); f_d = 0,40; m_w = 0,11 per % moisture (NAPA).

**Individual specimen records** (120 rows) are not yet included; they will be added if the laboratory records are released.
The two-way ANOVA in the paper (Table 2) was computed from the individual records; `stats_simple_effects.py` reproduces it from
this summary within rounding.
