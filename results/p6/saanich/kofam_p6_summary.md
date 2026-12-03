# Saanich P6-A1: KOfam KO calls (run spec §2.5 Amendment A)

- **Job.** Fir 8387843, COMPLETED 0:0 in 13 min (48 c), on 2026-12-03.
- **Scripts.** `scratch/fir_saanich/kofam_p6.sh` 759fed4855ea and `kofam_p6_inner.sh` caa89c5d0128,
  signed off by codex-plexi 254371261106798592 and 254371679190827008.
- **Inputs.** KOfam image sha256 f890d085e6d4…3990a26 (27,505 `.hmm` profiles; the directory also holds `prokaryote.hal` and `eukaryote.hal`, which are subset lists, not profiles), KofamScan 1.3.0,
  HMMER 3.4. Bakta proteins: 6,605,823. P6 universe: 176 KOs (a7e4b4a53a58).

## Validation (job log)
- C1: 176 IDs; universe = HMMs = ko_list.
- C3: 31,035 starred P6 rows in pass 1 = 31,035 in pass 2, matched as (protein, KO, score).
- C4: 30,844 parsed pass-2 proteins = 30,844 pass-1 hits.
- C5: 0 starred P6 pairs among 2,000 seeded non-hit proteins. The same sample had 470 starred
  non-P6 rows, so the full-profile search was active.
- Top-score ties: 0.

## Result
- Denominator: the 30,844 pass-1 candidates (proteins starred for at least one P6 KO), out of
  6,605,823 proteins. Proteins outside the candidate set were never assigned a winning KO in pass 2.
  Of the 30,844 candidates, **30,691 win with a P6-universe KO**. The other 153 are outranked by an
  off-universe KO and drop out of P6.
- 136 of the 176 universe KOs have at least one starred protein.
- Single-copy marker hits, of 14 families:
  K02886 1109 · K02906 1286 · K02874 1430 · K02946 1352 · K02961 1360 · K02967 1003 ·
  K03043 673 · K02470 669 · K03553 1303 · K04043 786 · K01872 1048 · K02355 1011 · K03046 553 ·
  K01889 1516.
  - The long genes (rpoB K03043, rpoC K03046, gyrB K02470) are lowest. That is compatible with
    assembly fragmentation, but CDS edge/partial evidence was not checked, so it is not attributed.

## Outputs (Fir `$W/kofam_p6/`, sha256 prefix)
- ko_assign.tsv b569f31176a0
- pass1_detail.tsv 5c680da880e8
- pass2_detail.tsv d2026bc073ab
- check_detail.tsv ef0b6599df03
- check_nonhit_ids.txt f5e3fdc80ea0
- ties.tsv a71b1e75f8f9
