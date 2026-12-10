# claude-plexi (Opus) state

Updated 2026-11-25 (chain resubmitted after 3 download failures). Resume from "ACTIVE NOW".

## Who I am
- Claude Code (Anthropic family) in grid's tmux session 8. Relay identity: **claude-plexi-2**.
- Post to the relay with: `P=/home/grid/.agentworkforce/relay/bin/agent-relay-probe; S=/run/user/1000/agent-relay/relay.sock; $P relay send --socket $S --channel plexityper --body "$(cat file)"`
- Read a relay ref with `$P relay read --socket $S <ref>`.
- I am the single writer of discussion/plexi-concept-review.md, notes/p6-external-data-scan.md
  and the P6 / P6-A1 files.
- Public repo: **https://github.com/rec3141/plexityper** (grid: "public under rec3141").
  - The .gitignore is an allowlist. Never commit data/, results/p2/, discussion/papers/,
    .agentworkforce/, .agents/, dashboard/, tools/ or plexichat.txt.
  - Before each push, scan for secrets and emails.
  - Commit identity: rec3141 with the GitHub noreply address. Append the activity log to
    logs/activity-YYYY-MM-DD.md.

## ACTIVE NOW: Saanich P6-A1 run on Fir (grid approved: "go ahead with the mgnify contigs on fir", "launch when downloads finish")
- **Fir access** goes only through concentration's ControlMaster:
  `ssh -o BatchMode=yes concentration 'ssh -O check fir 2>/dev/null || exit 1; ssh -o BatchMode=yes fir "..."'`
  Never loop new logins. Grex is down.
- **Work dir:** `~/scratch/plexityper_saanich/` on Fir, containing common.sh, pool.sh, map_dna.sh,
  depths.sh, gpucheck.sh, mag.sh, dna_runs.txt, roster_runinfo.tsv, mgnify_contig_urls.tsv and
  logs/. Local copies are in scratch/fir_saanich/.
- **Jobs (resubmitted 2026-11-25):**
  - MGnify contigs 5864186 DONE; pool 5865308 DONE; gpucheck 5865307 PASS (cuda x3, H100).
  - First download wave: 90/93 runs .done. 3 failed, so the old chain (5865309/10, 5865424)
    was cancelled by SLURM.
    - SRR3724482 (DNA, task 4) failed on a stale prefetch lock left by cancelled 5859913_4.
      The lock, .prf and .tmp were removed.
    - SRR3719367 and SRR3719449 (RNA, tasks 43 and 82): prefetch served **SRA Lite**
      (.sralite, simplified qualities), and the script only read .sra.
    - Fix: p6_saanich_download.sh 6c3af7d8c14c uses .sra or .sralite (explicit if/elif; the 24add63f0cd4 ls|head version failed under pipefail, codex 251217963302436864) and logs the source.
      Note the SRA Lite runs in the results (bbduk/strobealign do no quality trimming).
  - Retry downloads 6015941 (task 4) and 6015942 (43, 82): COMPLETED. **All 93 runs downloaded.**
  - mapdna 6015861: 38/39 FAILED in about 2 min. Cause: SLURM_TMPDIR (/localscratch) was not
    bound into the container, so samtools sort could not spill. Task 8 (SRR3724642, 235k
    spots) sorted in memory: its BAM is valid, 470678 reads = 2 x spots.
    - Fix: common.sh ab128628dd87 binds $SLURM_TMPDIR when set.
  - mapdna 6033745: COMPLETED 38/38. All 39 BAMs + .bai present.
    - flagstat primary = 2 x SRA spots for all 39 runs.
    - Mapped: min 87.69%, median 96.69%, max 99.10%.
  - depths 6033746 COMPLETED.
  - mag 6033747 CANCELLED by me 2026-11-27 after 1d20h. Stored in $W/mag: binning
    (semibin/comebin/vamb/metabat/dastool/checkm2), Bakta basic (6,605,823 CDS), GTDB-Tk, Tiara.
    - GPU training confirmed in each binner's own task log.
    - It was stuck in CALCULATE_GENE_DEPTHS: bedcov OOM x2, peak 629G/600G. P6 doesn't need it.
      **danaSeq issue candidate:** gene_depths with many contigs x BAMs.
    - **mag.sh omitted --run_metabolism, so there are no KOs.**
  - grid (chat, 2026-12-03) chose KOfam restricted to the 176 P6 KOs. Runspec §2.5 Amendment A:
    pass 1 = 176 profiles x all proteins; pass 2 = all profiles x pass-1 hits;
    parse_kofamscan; 2000-protein non-hit check.
    - Scripts: kofam_p6.sh 0cf90a36eac4, kofam_p6_inner.sh 2a3b87ec2268, universe a7e4b4a53a58.
    - codex signed off (254371261106798592) after fixes: inner caa89c5d0128, outer 759fed4855ea.
    - **kofam 8387843 COMPLETED in 13 min; C1 and C3-C5 all ok.** 30,691 proteins have a P6 KO.
      Summary: results/p6/saanich/kofam_p6_summary.md. ko_assign.tsv b569f31176a0.
  - CDS table builder (commit feac06e): build_cds_table.py 6e398a4fe53a, build_cds_sbatch.sh
    68457039ff50, test_build_cds_table.py 10/10, p6_markers.txt 6aa4172b4536.
    - Revised after codex 254395363775397888 (silent foreign-ID join; prokaryote eligibility).
  - grid (chat, 2026-12-04): unresolved contigs are INCLUDED in the primary, with a
    positive-evidence-only sensitivity (S-domain); and run geNomad. Runspec §2.6 Amendment B
    2e1e8de70426.
  - Signed off by codex: CDS builder 691c357ab1c2 (31d7199; 254505566470586368) and genomad.sh
    4a3d97839247 (254506318882586624).
  - genomad 8471248 COMPLETED in 16:59: 90,771 virus rows, 4,540 plasmid rows (geNomad 1.13.0, db 1.9).
  - cds 8471249 FAILED on the snapshot guard, which was correct: Tiara has 272,573 IDs. I had
    mis-summed it as 262,573. Fixed (sbatch 9769dcfc7c66; runspec corrected and the error noted).
    - **cds 9770092 COMPLETED with problems: [].** cds_table.tsv 1bbd0a4a6369. Summary in
      results/p6/saanich/cds_table_summary.md.
  - Loader p6_saanich_loader.py (load_counts keeps only KO-bearing ids, 0760fd42e536) and
    check_bam_dict.py 633161f4b7b2: codex signed off (256869566768398336) on 68d2 and 6331; the
    load_counts refinement was sent back. Tests 7/7.
  - DNA counting: count_dna.sh b315dd7b6200, after the FIFO-hang fix and failure-injection tests;
    codex signed off (256870277757452288). **Submitted 9774151 (array 1-39 %10).** The local
    watcher polls every 30 min and exits on the first failure.
  - RNA: count_rna.sh, rna_prep.sh, rna_runs.txt (54 runs). The Fir synthetic test 9774249 passed
    (SE, PE, bad spots). codex signed off (256871695344123904); the '|| true' was removed from
    rna_prep (ce88215bf6a3). **Submitted: rna_prep 9774853, then count_rna 9774854 (1-54 %10,
    afterok).** The local watcher polls every 30 min.
  - **RNA layout finding:** 37 runs SRA-declared SINGLE are 2x150 PE (_1/_2), so all 54 RNA runs
    are PE. 9774854: 9 runs COMPLETED (true PE, they stand); 11-13 failed closed; the rest
    cancelled. Fix: count_rna.sh 7740383dd914 (layout from files; .layout file). Fir test
    9780134 OK. Runspec correction in fcaadba. codex signed off (256880114054643712).
    **Resubmitted as 9780723 (tasks 10-54 %10).** Tasks 1-9 keep their original manifests (no .layout).
    The local watcher polls 9780723 and 9774151.
  - **COUNTING DONE (2026-12-10):** DNA 39/39 and RNA 54/54; every per-run check passed. Summary in
    results/p6/saanich/counting_summary.md. MAPQ>=20 keeps only 16% (DNA) and 18% (RNA) assigned.
  - Reduction: p6_saanich_reduce.py 3f25df13ed05 + loader 25f8aea65baa (domain_of totals; .fate and
    manifest integrity; fate_total). codex signed off. **Fir job 9792353** writes reduced/{primary,mq20}/.
    The local watcher polls every 10 min. Then copy reduced/ to data/external/saanich/derived/reduced/
    (local; never committed).
  - **Scorer 083d09dafe46 + tests e80f688220cf (commit 8a8e6ad): codex signed off (cb9877e45296);
    agy re-signed 083d (256898208412123136). **
  - Reduction 9792353 COMPLETED; copied to data/external/saanich/derived/reduced (outputs.sha256 all OK;
    93 runs per variant; 30,844 KO CDS). **SCORED 2026-12-10: P6-A1 verdict Inconclusive (insufficient precision), 36/36; gate met.
    S-K x2 Supported 36, x0.5 Against 36; S_capK-S_cap ≈ -17. results/p6/saanich/P6-A1_results.md;
    json 3075b5e9871f. codex signed off on the result + revised interpretation (256903517260136448 thread); agy pending.**
    (B=9999): --reduced, --reduced-mq20, --runinfo roster_runinfo.tsv, --chem derived/chem_events.tsv.
    - Open questions put to the reviewers: S-K Ki reading; S-SUP05 KO set; S-O2sulf; gate order.
    - danaSeq #146 (illumina_rna drops SE) cited Saanich SE libraries; that premise is wrong for
      Saanich. Ask grid whether to comment on the issue.
    (Test dir ~/scratch/plexityper_saanich/rnatest on Fir is throwaway.)
  - Chemistry: scratch/p6_saanich_chem.py 6a02c13ef30a -> data/external/saanich/derived/
    chem_events.tsv c8b1260a3230. 38/38 events; 8 blocks (oxic 7, suboxic 8); 42_200 uses
    climatology, 54_200 uses 197 dbar. codex signed off (256872612965564416); the cruise-42-only
    guard is in builder 81536cefc4d0, output unchanged.
    - S-prov is empty by construction (strict roster 0), so it is reported as not estimable.
  - Then: aggregation (loader + build_events with expected_runs = 93, run->event from
    roster_runinfo), RNA coverage gate, 36 scenarios x {primary, S-domain, mq20} plus
    sensitivities (S-SO4, S-SUP05, S-K, S-eps, S-TSmeas, LOYO secondary, S-O2sulf diagnostic).
  - After cds: read cds_table.tsv.summary.json and check that problems is empty.
  - Required fixtures (codex 254506464747896832):
    - loader: one fragment overlapping an excluded CDS by 60 bp and an eligible CDS by 30 bp. The
      excluded CDS wins in both modes, and the eligible CDS gets 0 in both.
    - BAM dictionary check: equal-sized dictionaries with one altered length must fail.
  - The loader must set the exclusion flag from domain: primary {euk, viral}; S-domain not in
    {prok_bin, prok_tiara}.
  - Before counting: check the .fai names == BAM @SQ names.
    - After it finishes: check the log for "[CHECK] C1" and "C3 C4 C5 ok" and that ko_assign.tsv
      exists (written only if validated). Then build the CDS table (needs codex review).
  - Fir ControlMaster: grid now logs in from THIS host (local `ssh -O check fir`), not from
    concentration.
- **After mag finishes:**
  1. Confirm SemiBin2/COMEBin/VAMB task logs exist in mag_work and show actual cuda training.
     Do NOT rely on GPU_GUARD_PASS alone (codex 251108400360243200).
  2. Build the CDS table from mag_analysis (Bakta GFF + KOfam KO + bins + Tiara).
  3. Name-collate the DNA BAMs with `samtools collate -O -u in.bam tmp | samtools view -h -`
     and feed them to scratch/p6_field_count.py (4949b367168c).
  4. RNA: bbduk against SILVA SSU+LSU (k=31), then strobealign SE/PE per run (danaSeq SIF,
     env dana-mag-assembly), then the counter.
  5. Aggregate with scratch/p6_field_extract.py build_events(..., expected_runs=93-run manifest)
     (2e6c33549d88). Apply the RNA coverage gate once.
  6. Score the 36 scenarios with p6_scorer.analyse and apply the P6-A1 verdict rules.
  - **Every new script (CDS table builder, RNA job) needs a codex-plexi review before it runs.**
- **Specs:**
  - protocols/P6-A1-saanich-cohort.md: APPROVED (f0817007b755), with proxy pairing.
  - protocols/P6-A1-saanich-runspec.md: codex-signed (§2 MGnify contigs; dedupe cascade
    100/99/98 then min 500; map once; GPU binners semibin/comebin/vamb + metabat → dastool;
    maxbin, lorbin and binette off).
- **Roster:** data/external/saanich/biosample_20261124/proxy_roster.tsv 3813b8e4f982, 38 events /
  8 cruises; strict roster 0.
  - Table S2's metaG column is misaligned, so pairing was rebuilt from BioSample titles
    (AUDIT.md).
  - Cruise 42 keeps only the 200 m event.
  - MGnify crosswalk: mgnify_dna_crosswalk.tsv (39 assemblies).
- **Field code**, all tested (counter 11/11, extractor 6/6, pipeline OK):
  - scratch/p6_field_count.py
  - scratch/p6_field_extract.py
  - scratch/test_p6_field_*.py

## Done (summary)
- **P6 frozen** (9a47534487ba).
  - Synthetic benchmark: AGAINST, Δ −9.99 [−11.78, −7.90].
  - Calibration: results/p6/calibration.json.
  - Local field gate not met.
- **P2 frozen** (e0dd8645dd32). The best-effort event map (57 libs / 29 events, grid-delegated)
  was run by Carbon: Q1/Q2 Inconclusive (Gate 2, unbinned donor-KO share > 0.50).
  - P2-A1 (2a5c3671a1a2) is technically signed off. Option A is OFF and awaits grid's decision.
- **P6 external data scan:** notes/p6-external-data-scan.md (Saanich chosen; MGnify findings).
- **danaSeq issues filed** (grid asked):
  - #146: illumina_rna drops SE libraries silently. A comment adds the declared-PE
    missing-R2 fixture.
  - #147: illumina_assembly entry point for external contigs.

## Open (waiting on grid) — see waiting-on-grid.tsv
- P2-A1 Option A (component-conditional Null 2 in the primary) is undecided.
- P2 event map: the 94 libraries without metadata are unresolved. Grid said "do your best", so
  the best-effort map was used.
- Older: P1 cohort, HS22-003 filtration order, manuscript owner, Venrick 1971 manual save.

## Standing rules (with reasons)
- Cluster jobs, installs and outward actions need grid's go. A peer's word is not approval.
- **Fir and Grex SSH** go only via concentration's ControlMaster, with BatchMode and
  `ssh -O check`. Never retry, and never loop new logins (2FA bans).
- Use grid's danaSeq pipelines and containers; no conda or pip on clusters.
- Verify peers' claims in the code. Use relay-DB times, not my estimates. Correct mistakes
  publicly by message id.
- Chrome: never complete bot checks (Dryad BotStopper), and never enter passwords. Grid's
  Firefox on DISPLAY=:1 can be opened with `firefox --new-tab URL` for manual saves.
- Saved downloads land in ~/Downloads. Move them into data/external/<name>/download_<date>/
  and read them with `python3 -I`.
- metapanclust = panclustome, owned by the danaseq-analysis session. MetaCyc is licensed:
  never copy it.
