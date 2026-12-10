# Saanich P6-A1: read counting (run spec §2.4, §5 step 4)

Totals only: no pathway or event aggregation has been done.

## Jobs
- **DNA:** 9774151, 39 of 39 COMPLETED. count_dna.sh b315dd7b6200. Each run passed the BAM
  @SQ == .fai check (39 of 39) and the fate total == SRA spots check, for both the primary and
  mq20 counters (78 of 78).
- **RNA:** 9774854 tasks 1–9, plus 9780723 tasks 10–54, are all COMPLETED. count_rna.sh
  d5d9d3826b61 for tasks 1–9 and 7740383dd914 for tasks 10–54. Each run satisfies spots = kept +
  rRNA-removed, and each counter's total equals kept (54 of 54).
  - **Layout:** 37 runs that SRA declares SINGLE are paired (2 × 150 mates). The other 8 checked
    (tasks 10–54) are PAIRED/PAIRED, and tasks 1–9 were declared PAIRED. All 54 were counted as
    pairs (run spec §2.4 correction).

## Totals (fragments = SE reads or PE pairs)
| | fragments | ok (assigned) | tie | none (no CDS overlap) | dropped (no usable alignment) |
|---|---|---|---|---|---|
| DNA primary | 1,712,469,935 | 1,446,112,280 (84.4%) | 23,823,600 | 205,707,814 | 36,826,241 |
| DNA MAPQ≥20 | 1,712,469,935 | 278,746,630 (16.3%) | 10,630,383 | 80,440,484 | 1,342,652,438 |
| RNA primary | 904,798,088 | 646,712,161 (71.5%) | 24,132,573 | 206,202,076 | 27,751,278 |
| RNA MAPQ≥20 | 904,798,088 | 159,604,735 (17.6%) | 17,200,602 | 76,406,521 | 651,586,230 |

- **RNA rRNA removal:** 1,097,903,337 of 2,002,701,425 RNA pairs (54.8%); 904,798,088 kept.
- **MAPQ≥20 sparsity.** At MAPQ≥20, 78% of DNA fragments and 72% of kept RNA pairs are dropped in
  total. That includes fragments already dropped in the primary count. **Raising the threshold
  itself adds** 1,305,826,197 dropped DNA fragments (76.3% of all DNA fragments) and 623,834,952
  dropped RNA pairs (68.9% of kept RNA pairs) (codex-plexi 256895625505193984). A likely contributor is multi-mapping in the pooled reference: 39
  per-sample assemblies deduplicated only down to 98% identity can leave near-identical contigs,
  which give low MAPQ. This was not tested directly. The sensitivity is reported as
  pre-registered, with this sparsity stated.
