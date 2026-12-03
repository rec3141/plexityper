#!/bin/bash
# P6-A1 KO calls: KOfamScan restricted to the P6 KO universe, then a full-profile confirmation.
# Runs INSIDE the danaSeq container (env dana-mag-classify), KOfam image at /data/dbimg/kofam_db.
# Called by kofam_p6.sh. Args: W TMP MERGE_BIN CPU
#
# Why this equals the pipeline's full KOfamScan for P6 (run spec §2.3 amendment, grid 2026-12-03):
#  - merge_annotations.parse_kofamscan keeps rows marked '*' (score >= that KO's adaptive
#    threshold) and assigns each protein its FIRST such row.
#  - '*' for (protein, KO) depends only on the hmmsearch bit score of that protein against that
#    one profile, not on the other profiles searched. So a protein can receive a P6 KO in a full
#    run only if it is '*' for that KO in pass 1.
#  - Pass 2 reruns those proteins against ALL profiles and applies parse_kofamscan itself, so
#    proteins whose best significant KO is outside the universe get that KO (and drop out of P6),
#    exactly as in a full run.
#  - Check: a random sample of pass-1 non-hit proteins is run against all profiles; none may get a
#    P6-universe KO.
set -euo pipefail
W=$1; T=$2; MERGE_BIN=$3; CPU=$4
DB=/data/dbimg/kofam_db
FAA=$W/mag/annotation/bakta/basic/annotation.faa
U=$W/p6_ko_universe.txt
O=$W/kofam_p6
mkdir -p "$O" "$T/sub_profiles"

NU=$(grep -c . "$U")
[ "$NU" -eq 176 ] || { echo "[ERROR] universe has $NU KOs, expected 176" >&2; exit 1; }

{ sha256sum "$FAA" "$U" "$DB/ko_list" "$MERGE_BIN/merge_annotations.py"
  echo "profiles_total $(ls "$DB/profiles" | grep -c '\.hmm$')"
  echo "proteins_total $(grep -c '^>' "$FAA")"
  exec_annotation --version
  hmmsearch -h | sed -n 2p
} > "$O/provenance.txt"
cat "$O/provenance.txt"

# ---- pass 1: 176 P6 profiles x all proteins (subset dir + matching subset ko_list)
while read -r k; do cp "$DB/profiles/$k.hmm" "$T/sub_profiles/"; done < "$U"
awk -F'\t' 'NR==FNR{s[$1]=1; next} FNR==1 || ($1 in s)' "$U" "$DB/ko_list" > "$T/sub_ko_list"
[ "$(ls "$T/sub_profiles" | wc -l)" -eq 176 ] && [ "$(($(wc -l < "$T/sub_ko_list") - 1))" -eq 176 ] \
  || { echo "[ERROR] subset profiles/ko_list not 176" >&2; exit 1; }
echo "[INFO] $(date -Is) pass 1 start"
exec_annotation --cpu "$CPU" --tmp-dir "$T/tmp1" -p "$T/sub_profiles" -k "$T/sub_ko_list" \
  -f detail-tsv -o "$O/pass1_detail.tsv" "$FAA"
awk -F'\t' '$1=="*"{print $2}' "$O/pass1_detail.tsv" | sort -u > "$O/pass1_hit_ids.txt"
NH=$(wc -l < "$O/pass1_hit_ids.txt")
echo "[INFO] $(date -Is) pass 1 done: $NH proteins significant for >=1 P6 KO"
awk -F'\t' '$1=="*"{print $3}' "$O/pass1_detail.tsv" | sort | uniq -c | sort -k2 > "$O/pass1_ko_counts.txt"

# ---- pass 2: all profiles x pass-1 hit proteins
awk 'NR==FNR{s[$1]=1; next} /^>/{id=substr($1,2); keep=(id in s)} keep' \
  "$O/pass1_hit_ids.txt" "$FAA" > "$T/hits.faa"
[ "$(grep -c '^>' "$T/hits.faa")" -eq "$NH" ] || { echo "[ERROR] hits.faa count != $NH" >&2; exit 1; }
echo "[INFO] $(date -Is) pass 2 start"
exec_annotation --cpu "$CPU" --tmp-dir "$T/tmp2" -p "$DB/profiles" -k "$DB/ko_list" \
  -f detail-tsv -o "$O/pass2_detail.tsv" "$T/hits.faa"
echo "[INFO] $(date -Is) pass 2 done"

# ---- check: 2000 random pass-1 NON-hit proteins x all profiles -> no P6 KO allowed
grep '^>' "$FAA" | awk '{print substr($1,2)}' | sort > "$T/all_ids.txt"
comm -23 "$T/all_ids.txt" "$O/pass1_hit_ids.txt" | shuf -n 2000 --random-source=<(yes 20261203) \
  > "$O/check_nonhit_ids.txt"
awk 'NR==FNR{s[$1]=1; next} /^>/{id=substr($1,2); keep=(id in s)} keep' \
  "$O/check_nonhit_ids.txt" "$FAA" > "$T/check.faa"
exec_annotation --cpu "$CPU" --tmp-dir "$T/tmp3" -p "$DB/profiles" -k "$DB/ko_list" \
  -f detail-tsv -o "$O/check_detail.tsv" "$T/check.faa"

# ---- assign with the pipeline's own parser
python3 -I - "$MERGE_BIN" "$O/pass2_detail.tsv" "$O/check_detail.tsv" "$U" "$O/ko_assign.tsv" <<'PY'
import sys
sys.path.insert(0, sys.argv[1])
import merge_annotations as m
p2 = m.parse_kofamscan(sys.argv[2])
chk = m.parse_kofamscan(sys.argv[3])
U = set(open(sys.argv[4]).read().split())
bad = {p: k for p, k in chk.items() if k in U}
print(f"[CHECK] non-hit sample: {len(chk)} of 2000 got a KO; {len(bad)} got a P6-universe KO")
if bad:
    print("[ERROR] equivalence check failed:", sorted(bad.items())[:20])
    sys.exit(1)
n_in = 0
with open(sys.argv[5], "w") as fh:
    fh.write("protein_id\tKO\tin_p6_universe\n")
    for p in sorted(p2):
        u = int(p2[p] in U); n_in += u
        fh.write(f"{p}\t{p2[p]}\t{u}\n")
print(f"[INFO] pass 2: {len(p2)} proteins with a KO; {n_in} with a P6-universe KO")
PY
( cd "$O" && sha256sum pass1_detail.tsv pass2_detail.tsv check_detail.tsv ko_assign.tsv > outputs.sha256 )
echo "[INFO] $(date -Is) done"
