# Saanich P6-A1: CDS table (run spec §2.6 Amendment B)

- **Jobs.**
  - geNomad 8471248: COMPLETED in 16:59. geNomad 1.13.0, db 1.9, default preset. 90,771 virus
    rows: 90,730 whole contigs and 41 provirus regions. 4,540 plasmid rows (not used).
  - CDS table 9770092: COMPLETED in 1:32 with `problems: []`. build_cds_table.py 691c357ab1c2;
    sbatch 9769dcfc7c66. A first attempt, 8471249, failed on the snapshot guard because of my
    Tiara count error.
- **Outputs.** `cds_table.tsv` sha256 1bbd0a4a6369; `cds_table.tsv.summary.json` 8a017ff14967.
  KO input b569f31176a0.

## CDSs by domain (all 6,605,823)
| domain | binned | unbinned | marker CDS | non-marker KO CDS* |
|---|---|---|---|---|
| prok_bin | 648,971 | – | 3,326 | 2,891 |
| prok_tiara | – | 1,501,320 | 6,592 | 8,484 |
| unresolved | – | 4,069,413 | 4,873 | 4,258 |
| viral (excluded) | 1,390 | 286,771 | 115 | 28 |
| euk (excluded) | 4,152 | 93,806 | 187 | 90 |

\* Any KO that is not a marker, including off-universe winners. These are **not** panel counts;
panel counts come after classification, in the loader.

- Sums: CDSs 6,605,823; marker CDSs 15,093.
- Joins: bin 654,513 CDSs; Tiara 2,312,260; virus 288,161; KO 30,844, which equals ko_assign.

## Marker-family support (eligible marker CDSs per family)
- **Primary** (excludes euk and viral): min 548 (K03046), max 1,506 (K01889).
- **S-domain** (prok_bin + prok_tiara only): min 543 (K03046), max 857 (K01889).
- All 14 families are supported in both modes.

## Notes
- **Viral share.** geNomad flags 4.4% of CDSs viral (default preset), including 115 marker CDSs
  (0.8% of marker CDSs). This table gives no independent evidence for why markers sit on
  viral-called regions. They are excluded per the amendment.
- **Mask reconciliation (codex-plexi 256869037220741120).** The primary keeps 6,219,704 CDSs and
  14,791 marker CDSs; S-domain keeps 2,150,291 and 9,918. The differences are exactly the unresolved
  rows (4,069,413 and 4,873). Markers plus non-marker KO CDSs = 30,844, the KOfam candidate count.
- **Unresolved share.** Unresolved contigs hold 32% of marker CDSs (4,873 / 15,093). That is why the
  S-domain sensitivity matters.
