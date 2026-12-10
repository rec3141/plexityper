# P6-A1 Saanich run spec: assembly, annotation and mapping (fixed before any RNA is opened)

- **Status.** Drafted 2026-11-24 by claude-plexi-2 for the approved P6-A1
  (`protocols/P6-A1-saanich-cohort.md`, f0817007b755).
- **Compute.** Fir (grid: "grex is still down i believe, try fir").
- **Read before running.** Roster and runs only: `proxy_roster.tsv` 3813b8e4f982 (38 events in 8
  cruises, codex-plexi review 251097403444609024) and its run list (93 SRA runs). No expression
  values have been opened.

## 1. Inputs
- **DNA.** 39 SRA runs for the 38 events, about 302 GB as .sra and about 514 Gbp.
  - Platforms: HiSeq 2000 (17 runs), HiSeq 2500 (21) and GAII (1, cruise 42 at 200 m).
- **RNA.** 54 SRA runs, about 306 GB and about 599 Gbp. These include the A/B replicate
  libraries, which are collapsed per event at the counting stage.
- **Download.** sra-toolkit 3.0.9 (`prefetch` then `fasterq-dump`, gzipped), into
  `~/scratch/plexityper_saanich/reads/{dna,rna}/`.
  - The run list and its sha256 are copied to the same directory.
  - Read counts per run are checked against SRA `spots`.

## 2. Reference: one gene catalogue shared by all events
All steps use grid's danaSeq pipelines and containers. No new installs.
1. **Per-event metaG contigs from MGnify (grid's go in chat, 2026-11-24: "go ahead with the mgnify
   contigs on fir").** Instead of running `illumina_assembly`, the processed contigs come from
   MGnify MGYS00005865 (pipeline v5.0). There are 39 assemblies for the 38 roster DNA BioSamples
   (crosswalk `mgnify_dna_crosswalk.tsv`, reviewed by codex-plexi 251104688602529792).
   - Each assembly is built from exactly one roster DNA run, and no assembly is shared.
   - SAMN05224393 has two assemblies, one per run.
   - No RNA run is a source.
   - Only the contig FASTAs are used. **MGnify's CDS, eggNOG/KO and other annotations are not
     used.**
   - Download: `scratch/p6_saanich_mgnify_contigs.sh`, with sha256 manifest `SHA256SUMS`.
2. **Pooled reference (revised after codex-plexi 251106296249892864).**
   - **File check before pooling.** The download must give exactly the 39 nonempty, gzip-valid
     FASTAs named in `mgnify_dna_crosswalk.tsv`, compared by name against the crosswalk. Any
     missing or extra file aborts the step.
   - **Contig IDs** are prefixed `<ERZ accession>__`.
   - **Dedupe:** the danaSeq `illumina_assembly` cascade (modules/dedupe.nf), unchanged:
     - `dedupe.sh sort=length uniquenames=t minidentity=100`
     - then `minidentity=99`
     - then `minidentity=98`
     - then `reformat.sh minlength=500`
     
     This is run with BBTools in the danaSeq container and gives `saanich_pooled.fasta`.
   - **DNA mapping (once).** All 39 DNA runs go through strobealign to `saanich_pooled.fasta`,
     producing `<SRR>.sorted.bam` plus .bai. `jgi_summarize_bam_contig_depths` on these gives
     the `--depths` table, and the BAM directory is `--bam_dir`.
   - **After annotation (§2.3)**, each DNA BAM is name-collated (`samtools collate -O -u in.bam tmp | samtools view -h -`, since collate emits BAM) and its SAM
     records are fed to `p6_field_count.py` with the pooled-reference CDS table. The DNA runs are
     not remapped.
3. **Annotation and binning.** `mag_analysis --apptainer --gpu true --assembly saanich_pooled.fasta
   --depths <jgi depths> --bam_dir <sorted DNA BAMs> --run_eukaryotic true --run_gtdbtk true`.
   It runs inside one Fir SLURM job on a GPU partition (H100) using the danaSeq `-gpu` image.
   - **Binners (grid asked us to check binners and GPU use):**
     - MetaBAT2 (default, CPU);
     - SemiBin2, COMEBin and VAMB, trained on GPU (`--run_semibin --run_comebin --run_vamb`);
     - DAS Tool consensus. Bins from the DAS Tool set are used.
   - **Binners left off:**
     - MaxBin2, which is CPU-only and held about 50 GB on the marine co-assembly;
     - LorBin, which is long-read oriented (`lorbin_min_length` 80 kb), while these are
       short-read contigs;
     - Binette.
   - **Pre-launch GPU check (codex-plexi 251106612219396096).** In a short job on the GPU
     partition, run the binning container's `torch_device.sh` in the SemiBin2, COMEBin and
     VAMB environments and require `cuda`. `modules/binning.nf` picks the device inside each
     environment, independently of the wrapper's host check. Launch only if all three report
     cuda.
   - **GPU guard.** If the GPU image or device is missing, the run must stop rather than fall
     back to CPU. The job log is checked for the "running on CPU" warning before results are
     used.
   - **Resources.** `--binning_cpus`, `--binning_memory`, `--bakta_cpus` and `--bakta_memory` are
     set to the job allocation, as the pipeline notes advise for large co-assemblies.
   - Bakta annotation with coordinate-joined KOs (trap 3).
   - Binning (DAS Tool set), CheckM2 and GTDB-Tk.
   - KO calls follow the pipeline's merged annotations. The frozen table's
     `make_binned_ko_classifier` disambiguation then uses the MAG membership.
4. **DNA and RNA mapping and counting: one path for both (revised after codex-plexi
   251098919257686016).**
   - **Why not `illumina_rna`.** It is not used for counting, because it skips single-end
     libraries. The RNA layouts are 37 SE and 17 PE runs; the 39 DNA runs are all PE.
   - **Correction (2026-12-10, before any count was read).** SRA declares 37 RNA runs SINGLE, but
     `fasterq-dump --split-3` wrote `_1`/`_2` files for every one of them: 2 × 150 bp mates (in
     SRR3719270, read 2 of spot 2 is the reverse complement of the end of read 1). So **all 54 RNA
     runs are paired**. `count_rna.sh` (7740383dd914) takes the layout from the files on disk,
     records declared vs observed in `<RUN>.layout`, and counts one fragment per pair as frozen.
     It first failed closed on three of these runs (9774854_11–13: `bbduk` found no single-end
     file). The unfinished tasks were cancelled and are resubmitted. The 9 runs already finished
     are declared and observed PAIRED and stand.
   - **Alignment.** Each run is aligned to `saanich_pooled.fasta` with strobealign from the
     danaSeq container, in SE or PE mode per run. Output stays in read order, so it is
     name-grouped.
   - **RNA rRNA removal.** RNA reads first go through bbduk with SILVA SSU+LSU (k=31). This is
     the same rRNA step as `illumina_rna` QC.
   - **Counting.** `scratch/p6_field_count.py` 4949b367168c (bounded name-grouping check), with fixtures
     `scratch/test_p6_field_count.py` a9189483ff99 (11/11 OK). The same rule applies to DNA and
     RNA:
     - drop flags 0x4, 0x100 and 0x800;
     - one count per SE read or PE fragment;
     - mates' aligned blocks are unioned, so a base covered by both mates counts once;
     - the fragment goes to the CDS with strictly the largest aligned-base overlap, and exact
       ties are dropped;
     - the output gives both fragments and overlap_bp per CDS;
     - MAPQ ≥ 20 is a sensitivity.
   - **Event totals.** All 54 RNA runs are summed into their 38 event totals (A/B libraries
     together); the DNA runs are summed the same way.

### 2.5 Amendment A (2026-12-03): KO calls (grid's choice in chat: "KOfam, 176 P6 KOs")
- **What happened.** The first `mag_analysis` job (6033747) ran without `--run_metabolism true`
  (default false), so KOfamScan never ran. Binning, CheckM2, GTDB-Tk, Bakta and Tiara finished
  and are kept in store mode (`$W/mag`).
  - GPU training was confirmed in each binner's own task log, not by the guard alone: SemiBin2
    "Running with GPU"; COMEBin 200 epochs with H100 memory allocated; VAMB "CUDA: True".
  - The job was cancelled while stuck in `CALCULATE_GENE_DEPTHS`. That step ran 8 parallel
    `samtools bedcov` over 39 BAMs and 5.3 M contigs, was OOM-killed twice (peak 629 GB of 600),
    and P6 does not use it.
- **Why not a full KOfam run.** Bakta called 6,605,823 CDS. In the pipeline, KOfamScan is one
  process against 27,505 profiles, which likely does not fit one 3-day job, and a timeout restarts
  it from zero.
- **Method.** KOfamScan 1.3.0 from the danaSeq container (`dana-mag-classify`), on the same KOfam
  image the pipeline mounts (`kofam-db.sqsh` sha256 f890d085e6d4; `ko_list` sha256 08883608a1b3; 27,505 `.hmm` profiles.
  An earlier draft said 27,507, which counted `prokaryote.hal` and `eukaryote.hal`; codex 254394494203904000).
  - **P6 KO universe:** 176 KOs (`p6_ko_universe.txt` a7e4b4a53a58). These are all K numbers in
    `build_and_verify_p6_table.py` and `p6_field_extract.py`: every pathway-table KO, the 14
    single-copy markers, the organic-C markers and the classifier's exclusion KOs.
  - **Pass 1:** the 176 profiles (with their `ko_list` rows) against all proteins.
  - **Pass 2:** all 27,505 profiles against the proteins that are `*` (at or above threshold)
    for at least one P6 KO in pass 1.
  - **KO per CDS:** the pipeline's own `merge_annotations.parse_kofamscan` (e6b0a4845c88) on the
    pass 2 output, i.e. the first `*` row per protein.
- **Why this equals a full run for P6.** `*` for a (protein, KO) pair depends only on that
  protein's bit score against that one profile. So a protein can get a P6 KO in a full run only if
  it is `*` for that KO in pass 1, and pass 2 gives those proteins exactly the full-run assignment,
  including an off-universe KO that outranks the P6 one.
  - Check: 2,000 random pass-1 non-hit proteins are run against all profiles, and none may get a
    P6-universe KO. If any does, the job fails.
- **Scripts:** `scratch/fir_saanich/kofam_p6.sh` 759fed4855ea and `kofam_p6_inner.sh`
  caa89c5d0128 (checks C1–C5 and a ties report after codex-plexi 254370697635610624; explicit empty
  `-c` config and a validated-only `ko_assign.tsv` after 254371261106798592; codex sign-off). CPU only
  (48 c, 120 GB, 2 d). Outputs and provenance go to `$W/kofam_p6/`.
- **eggNOG fallback.** `merge_annotations` falls back to eggNOG `KEGG_ko` when KOfam has no KO.
  That fallback is **not** used here, so KOs come from KOfam only.

### 2.6 Amendment B (2026-12-04): domain eligibility of CDSs (grid's choices in chat)
- **Why.** Table notes §2 count only prokaryotic CDSs (Bacteria or Archaea) and exclude
  eukaryotic, viral, plastid and mitochondrial contigs. The text does not say how to treat contigs
  with no domain call. In this run (counts from a read-only tally of the stored outputs, before the
  table was built):
  - Tiara classified 272,573 of 5,304,344 contigs (`tiara_min_len` 3000).
  - 4,149,438 of 6,605,823 CDSs are on unbinned contigs Tiara did not classify. These carry
    4,835 marker CDSs (about a third) and 4,189 other P6-KO CDSs (about a quarter).
  - All 322 DAS Tool bins are GTDB d__Bacteria (297) or d__Archaea (25).
  - No viral classifier ran (`run_genomad` false; Tiara has no virus class).
- **grid's choices** (AskUserQuestion, 2026-12-04):
  - "Include; positive-only as sensitivity": the primary includes unresolved contigs.
  - "Run geNomad": viral contigs are flagged and excluded.
- **Per-CDS `domain`, by precedence:**
  1. `euk`: Tiara eukarya or organelle, also on a binned contig.
  2. `viral`: geNomad 1.13.0 (db 1.9) calls the whole contig a virus, or the CDS overlaps a
     provirus region.
  3. `prok_bin`: the contig is in a DAS Tool bin whose GTDB domain is Bacteria/Archaea, checked
     per bin.
  4. `prok_tiara`: Tiara bacteria, archaea or prokarya.
  5. `unresolved`: everything else.
  - geNomad plasmid calls are not used, because plasmids are prokaryotic.
- **Analysis modes.**
  - **Primary:** a CDS is excluded from the panel, the marker depth and MAG KO sets if its
    domain is `euk` or `viral`.
  - **Pre-registered sensitivity S-domain:** only `prok_bin` and `prok_tiara` are eligible.
  - In both modes, every CDS stays in the read-assignment competition (`p6_field_count.py`).
    Exclusion happens only at aggregation, by setting the extractor's exclusion flag from
    `domain`, so `p6_field_extract.py` is unchanged.
  - Marker and panel counts are reported per domain × binned. All 14 marker families must have
    eligible CDSs under both modes.
- **Jobs.**
  - `scratch/fir_saanich/genomad.sh` runs the danaSeq `GENOMAD_CLASSIFY` command (env
    `dana-mag-quality`, default preset, no `--cleanup`) on `saanich_pooled.fasta`. Its headers are
    identical to the `mag_analysis` staged assembly and its sha256 is verified first.
  - `build_cds_table.py` builds the table, and `build_cds_sbatch.sh` runs it after geNomad.
  - Builder validation (after codex-plexi 254395363775397888):
    - every contig ID is checked against the pooled `.fai`, and CDS ends against contig length;
    - the KO table's sha256 is checked before the join;
    - Tiara, GTDB and geNomad headers are matched by name, and Tiara classes against a fixed
      vocabulary;
    - join counts are reported;
    - output is written as `.tmp` and renamed only after every check passes.
    - after codex-plexi 254505258449289216, the snapshot counts are pinned (272,573 Tiara IDs;
      first pinned as 262,573, an arithmetic error by claude-plexi-2 that the check itself caught in
      job 8471249, confirmed by `wc -l` and unique-ID counts;
      141,507 bin contigs, 322 bins), and a duplicate GTDB bin fails;
    - the per-domain `nonmarker_ko_cds` counts include off-universe KOs, so they are not panel
      counts. Panel counts are computed after classification, in the loader.
  - **Before scoring:**
    - the TSV→extractor loader is tested under both exclusion masks (RNA counts, DNA capacity,
      marker depth, MAG KO sets);
    - the BAM @SQ (name, length) dictionary must equal the `.fai` exactly before counting.

## 3. P6 inputs derived from these outputs (rules frozen in P6 / table notes)
- **Field extractor.** `scratch/p6_field_extract.py`, with fixtures
  `scratch/test_p6_field_extract.py` (6/6 OK). There is also an end-to-end synthetic test, `scratch/test_p6_field_pipeline.py`. It covers SE+PE SAM → counter → extractor over all 36 scenarios, with zero/nondetect chemistry, nonuniform marker depths, eukaryotic and ambiguous-unbinned exclusions, the anammox exclusions, exact A+B summation, and Cohort/analyse. It replaces the synthetic `extract_run`, which
  hard-codes Tier C plus H2.
  - **Panel.** Core + Tier B_N2O, 11 rows; h2_gated rows are off.
  - **cap_r,e.** Σ overlap_bp over the CDSs of r, divided by d_prok,e. d_prok,e is the true median
    over the 14 marker families of Σ overlap_bp / Σ CDS length, over prokaryotic marker CDSs
    (table notes §2.2).
  - **Binned CDSs.** The frozen classifier with the MAG's KO set. The Tier C nirK/norB
    exclusions apply to DEN_NIRNOR only. DEN_NOS (K00376) follows its frozen row, which has no
    anammox exclusion.
  - **Unbinned CDSs.** unambiguous_kos only.
  - **Eukaryotic CDSs** are excluded.
  - **N2.** Weiss (1970) air saturation.
  - **Chemistry.** The P6-A1 supply and the 36-scenario grid.
- **n_r,e.** Uniquely assigned panel RNA reads per event, summed over its A/B libraries.
  Read-assignment rules follow table notes §5.2.
- **Unbinned contigs** enter through community annotation, as in frozen P6. **Eukaryotic
  contigs** (Tiara) are excluded from the panel, and their share is reported.

## 4. Pre-registered diagnostics (descriptive only; no change to approved P6-A1)
- **S-O2sulf (Carbon 251096563254214656).** Set O₂ to ½ DL for events with H₂S > 0 and
  N₂O = 0. This targets the unzeroed SBE43 floor on cruise 74 at 165/200 m.
- **S-SO4 coefficient.** Dissimilatory sulfate reduction is 1:1 in S. The approved addendum's
  ½ × ΣH₂S is kept as written, and 1 × ΣH₂S is also reported. The effect is about 0.04%.

## 5. Order and gating
1. Download the reads (verified against SRA spots) and the 39 MGnify contig sets (reconciled
   against the crosswalk).
2. Build the pooled reference (§2.2 cascade). Map the 39 DNA runs once to sorted BAMs, then
   compute JGI depths.
3. Run mag_analysis (§2.3; GPU binners; KOfam; Tiara), which produces the CDS table and bins.
4. Name-collate the DNA BAMs into `p6_field_count.py`. Map the 54 RNA runs (after SILVA rRNA
   removal) with strobealign into `p6_field_count.py`. This gives per-gene counts, which are
   not read yet.
5. Apply the RNA coverage gate once, by the frozen rule.
6. Score the 36-scenario grid with the frozen scorer, extended only by the P6-A1 chemistry
   supply.

Compute: no de novo assembly (MGnify contigs). The costs are the dedupe, mapping of about 1.1 Tbp of reads, and mag_analysis, on SLURM under def-rec3141. Job IDs and resource use are logged in `notes/claude-plexi.md`.
