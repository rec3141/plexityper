# P6-A1 Saanich Inlet: result

Run 2026-12-10 with the scorer signed off by codex-plexi and agy-plexi:
`scratch/p6_saanich_score.py` 083d09dafe46, tests e80f688220cf (8/8).

**Settings and inputs**
- Frozen settings: B = 9,999 studentised cluster-bootstrap resamples, seed 20261120,
  δ = 0.05 nats/event, leave-one-cruise-out.
- Output: `p6a1_scores.json` 3075b5e9871f.
- Reduced counts: `data/external/saanich/derived/reduced/` (outputs.sha256 verified against Fir).
- Chemistry: `chem_events.tsv` c8b1260a3230.
- Pathway table: ps.load_table, SHA-verified.

## Verdict (P6-A1 §3 rule over the 36-scenario grid)
**Inconclusive (insufficient precision across the tested grid).** All 36 scenarios are
Inconclusive.

**Gate (frozen), met:**

| Check | Result | Requirement |
|---|---|---|
| Events | 38 of 38 eligible | ≥ 20 |
| Cruise blocks | 8 | ≥ 6 |
| Blocks with an oxic event | 7 | ≥ 3 |
| Blocks with a suboxic/anoxic event | 8 | ≥ 3 |
| Pathways detected in ≥ 50% of events | 10 | ≥ 4 |

Every event has ≥ 100 panel reads; the smallest has 2,455 and the median is 434,093.

**Primary, central scenario** (pH depth-linear, DIC 2100, DOC 75):
- Δ = S_power − S_capK = **+0.260 [−0.452, +1.297]** nats/event. The interval spans both
  margins (±0.05), so the band is Inconclusive.
- Across the 36 scenarios, Δ's point estimate ranges from +0.074 to +0.348. No scenario has a
  lower bound above +0.05 or an upper bound below −0.05.
- Δ_gate = S_capKT − S_capK = +0.156 [+0.024, +0.288]. It is positive, but its lower bound is
  below δ. It ranges from +0.138 to +0.177 across scenarios.
- Δ_weight = S_power − S_capKT = +0.104 [−0.493, +1.059].

## Sensitivities (no verdict; band counts are Supported / Equivalent / Against / Inconclusive over 36)
| variant | events / blocks | bands S/E/A/I | Δ central [95%] | Δ_gate | Δ_weight | S_capK − S_cap |
|---|---|---|---|---|---|---|
| primary | 38 / 8 | 0/0/0/36 | +0.260 [-0.452, +1.297] | +0.156 [+0.024, +0.288] | +0.104 [-0.493, +1.059] | -16.95 |
| S-domain | 38 / 8 | 0/0/0/36 | +0.258 [-0.450, +1.337] | +0.156 [+0.022, +0.288] | +0.102 [-0.496, +1.105] | -16.76 |
| S-mq20 | 38 / 8 | 0/0/0/36 | +1.811 [-1.249, +2.940] | +0.241 [+0.074, +0.458] | +1.570 [-1.825, +2.537] | -17.96 |
| S-SO4 | 38 / 8 | 0/0/0/36 | +0.260 [-0.452, +1.297] | +0.156 [+0.024, +0.288] | +0.104 [-0.493, +1.059] | -16.95 |
| S-SO4-diag | 38 / 8 | 0/0/0/36 | +0.260 [-0.452, +1.297] | +0.156 [+0.024, +0.288] | +0.104 [-0.493, +1.059] | -16.95 |
| S-O2sulf | 38 / 8 | 0/0/0/36 | +0.325 [-0.341, +1.327] | +0.162 [+0.043, +0.291] | +0.163 [-0.397, +1.078] | -16.62 |
| S-TSmeas | 37 / 7 | 0/0/0/36 | +0.143 [-0.558, +1.314] | +0.119 [-0.007, +0.217] | +0.024 [-0.604, +1.147] | -17.66 |
| **S-K ×2** | 38 / 8 | **36/0/0/0** | +1.885 [+0.542, +3.446] | +0.227 [+0.053, +0.408] | +1.659 [+0.576, +3.200] | -18.46 |
| **S-K ×0.5** | 38 / 8 | **0/0/36/0** | -0.972 [-1.794, -0.348] | +0.084 [-0.002, +0.167] | -1.055 [-1.809, -0.424] | -15.82 |
| S-eps 1e-05 | 38 / 8 | 0/0/0/36 | +0.210 [-0.545, +1.240] | +0.160 [+0.024, +0.294] | +0.049 [-0.599, +1.004] | -18.41 |
| S-eps 0.001 | 38 / 8 | 0/0/0/36 | +0.242 [-0.377, +1.239] | +0.144 [+0.017, +0.265] | +0.098 [-0.404, +1.054] | -14.38 |
| S-SUP05 | 38 / 8 | 0/0/0/36 | +0.371 [-0.430, +1.468] | +0.187 [+0.037, +0.351] | +0.184 [-0.483, +1.191] | -21.78 |
| S-sharedKO | 38 / 8 | 0/0/0/36 | +0.411 [-0.128, +1.370] | +0.139 [+0.023, +0.263] | +0.273 [-0.201, +1.248] | -15.84 |

**Notes on the table**
- S-SO4 and S-SO4-diag differ from the primary only in the 5th–6th decimal: Δ 0.259773,
  0.259768 and 0.259763. This is the expected ~0.04% SO₄ effect (run spec §4).
- S-O2sulf changed one event: 74_165.
- S-sharedKO dropped K00370, K00371, K00394, K00395, K10944–6, K11180 and K11181.
- Not estimable:
  - S-prov: the strict roster is 0, so every event is provenance-flagged.
  - S-strict: the strict roster is 0.

**Descriptive analyses** (cohort §4 and frozen threat 5): held-out block means only, with no
interval and no verdict.

| analysis | events / blocks | Δ point | Δ_gate point | Δ_weight point |
|---|---|---|---|---|
| secondary-LOYO (2010/2011/2012) | 38 / 3 | +0.722 | +0.155 | +0.567 |
| S-euk-low (RNA euk share ≤ median) | 19 / 7 | +2.192 | +0.220 | +1.972 |
| S-euk-high (RNA euk share > median) | 19 / 7 | -1.296 | +0.048 | -1.344 |

## Other reported quantities
- **Threat 1:** O₂ is at nondetect in 12 of 38 events.
- **Eukaryotic RNA share** (threat 5), per event, pooled over A/B libraries:
  - of fragments assigned to a CDS: median 0.006, range 0.002–0.085;
  - of rRNA-free pairs: median 0.004;
  - euk-strata split point: 0.00634.
- **Viral RNA share** of assigned fragments: median 0.015.
- **φ̂ over the 8 folds** (central): 0.212–0.237.

## What this does and does not show (stated limits, cohort §5; revised after codex-plexi result review 256903517260136448; signed off)
1. **The verdict is Inconclusive and stays so.** The prediction that allocation follows
   thermodynamic power (M_power over M_capK) is neither supported nor contradicted at δ = 0.05.
   The 36 scenarios are correlated assumption settings on the same 38 events in eight cruise
   blocks, not independent replications.
2. **Pairing is a proxy.** DNA and RNA are paired by cruise × depth. The strict same-bottle/cast
   roster is empty, so S-prov and S-strict are not estimable (cohort §1; grid approved the proxy
   pairing as the primary estimand).
3. **K sensitivity (frozen threat 4).** Scaling all substrate K **and** the O₂ inhibition
   constants together by ×2 gives Supported in all 36 scenarios; scaling them by ×0.5 gives
   Against in all 36. The frozen verdict uses central K only and stays Inconclusive. These two
   joint alternatives show that the contrast is sensitive to the constants. They do not identify
   which constant or mechanism drives the reversal.
4. **Absolute held-out contrasts against capacity alone** (central scenario, nats/event):
   - S_capK − S_cap = −16.95;
   - S_capKT − S_cap = −16.79;
   - S_power − S_cap = −16.69;
   - under K×2, S_power − S_cap = −16.57.
   - Across variant central values, S_capK − S_cap ranges from −21.78 to −14.38.

   So even where Δ is "Supported" (K×2), M_power scores below plain capacity. Δ compares M_power
   with its specified kinetic comparator, M_capK, and should be read in that light. The kinetic
   factor includes O₂ inhibition as well as substrate Monod terms. Its score penalty is measured
   under shared training-fold dispersion (φ̂ fitted under M_capK). It is **not** evidence that
   kinetics act in the wrong direction biologically.
5. **Δ_gate** (S_capKT − S_capK) is positive in every variant's central estimate: +0.084 (K×0.5)
   to +0.241 (mq20). In the primary it is +0.156 [+0.024, +0.288]. δ is the margin for the primary
   Δ contrast, so Δ_gate is reported descriptively, without a band.
6. **Euk-share strata** give point estimates only (low +2.19, high −1.30 for Δ). There is no
   interval and no interaction test, so no mechanism is inferred.
7. **Generality.** Saanich is one seasonally anoxic fjord station. Expression is not flux, and
   bulk-water chemistry misses microenvironments (frozen threats 1–2). The synthetic benchmark
   was AGAINST (results/p6/synthetic_benchmark.json).

## Post-hoc diagnostics (NOT pre-registered; agy-plexi review 4e3a7bbf243b; no inference drawn)
- **Panel shares behind the M_capK penalty** (central scenario, means over 38 events): observed
  RNA is 37.15% SOX_AER and 25.72% DEN_NIRNOR.
  - M_cap gives 47.85% and 18.31%.
  - Bulk-water F_K suppresses DEN_NIRNOR to 5.38%: O₂ ≫ Ki_O2 = 0.297 µM in the oxic layers that
    carry DEN_NIRNOR RNA.
  - It suppresses SOX_AER to 21.50%: H₂S at nondetect gives ½ DL = 0.005 µM, far below Ks =
    4.68 µM.
  - Renormalisation then raises SRB_ORG (observed 1.62%) and AER_HET (2.54%) to about 16–17% each
    under M_capK.
  - SRB_ORG is the only active row with F_T < 1 (0.858–0.890 at 200 m), and it has the smallest
    −ΔG/n_e. This is consistent with M_capKT and M_power partly undoing that inflation (Δ_gate > 0).
- **Euk-share strata co-vary with depth and redox.** S-euk-low holds 0 of 5 10-m events and
  3/19 oxic events; S-euk-high holds 5 of 5 10-m events and 12/19 oxic events. The two strata are
  therefore not separable from the oxic/anoxic split.
- **Caveat (codex-plexi f8c8e0dc4707; strata confound independently confirmed).** The pathway
  percentages above are event averages. The primary score weights cruises equally, so these
  percentages alone cannot attribute the score penalty to a specific pathway.

## Provenance
- Runs: 39 DNA and 54 RNA. See `counting_summary.md`, `cds_table_summary.md` and
  `kofam_p6_summary.md`.
- Run spec amendments: A (KOfam two-pass), B (domain eligibility; grid's choices), and the
  §2.4 RNA layout correction.
