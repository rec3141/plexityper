#!/bin/bash
# P6-A1 KO calls: KOfamScan restricted to the P6 KO universe, then a full-profile confirmation.
# Runs INSIDE the danaSeq container (env dana-mag-classify), KOfam image at /data/dbimg/kofam_db.
# Called by kofam_p6.sh. Args: W TMP MERGE_BIN CPU
#
# Why this equals the pipeline's KOfamScan stage for P6 (run spec §2.5 Amendment A; grid's choice
# 2026-12-03; codex-plexi review 254370697635610624):
#  - KofamScan 1.3.0 runs an independent `hmmsearch -T0 --tblout` per profile. A row is '*' when
#    the full-sequence or best-domain bit score >= that KO's threshold. Bit scores do not depend on
#    the other profiles or on the target-set size; only E-values do, and no E-value gate is used.
#  - merge_annotations.parse_kofamscan keeps '*' rows and assigns each protein its FIRST one;
#    detail-tsv is sorted by score, descending, per protein.
#  - So a protein can get a P6 KO in a full run only if it is '*' for that KO in pass 1. Pass 2
#    reruns those proteins against ALL profiles and applies parse_kofamscan itself.
#  - Scope: KOfam-stage assignments only; the eggNOG KEGG_ko fallback is not used.
# Checks (any failure exits nonzero):
#  C1 the universe, the copied HMMs and the subset ko_list hold exactly the same 176 IDs
#  C2 every exec_annotation call gets -c <empty {} config>; neither -E nor -T is passed;
#     default config.yml files are only logged
#  C3 the starred (protein, P6 KO, score) set in pass 1 == the P6 subset of starred rows in pass 2
#  C4 parsed pass-2 proteins == pass-1 hit proteins (catches a partial parse, since
#     parse_kofamscan swallows exceptions)
#  C5 seeded uniform sample of 2000 distinct pass-1 non-hits x all profiles: NO starred P6 pair at
#     all, winner or not (smoke test, not a proof)
#  Ties for the top starred score are reported (ties.tsv); upstream order is kept, as in the
#  pipeline.
set -euo pipefail
W=$1; T=$2; MERGE_BIN=$3; CPU=$4
DB=/data/dbimg/kofam_db
FAA=$W/mag/annotation/bakta/basic/annotation.faa
U=$W/p6_ko_universe.txt
O=$W/kofam_p6
mkdir -p "$O"
SUB=$(mktemp -d "$T/sub.XXXXXX"); mkdir -p "$SUB/profiles"
CFG=$SUB/empty_config.yml; echo '{}' > "$CFG"   # C2: explicit empty config on every call (codex 254371261106798592)

# ---- provenance and C2
EXE=$(readlink -f "$(command -v exec_annotation)")
{ sha256sum "$FAA" "$U" "$DB/ko_list" "$MERGE_BIN/merge_annotations.py"
  echo "profiles_total $(ls "$DB/profiles" | grep -c '\.hmm$')"
  echo "profiles_listing_sha256 $(ls "$DB/profiles" | sha256sum | cut -c1-64)"
  echo "proteins_total $(grep -c '^>' "$FAA")"
  echo "exec_annotation $EXE"; exec_annotation --version
  hmmsearch -h | sed -n 2p
} > "$O/provenance.txt"
for cfg in "$(dirname "$EXE")/config.yml" "$(dirname "$EXE")/../config.yml" ./config.yml; do
  if [ -e "$cfg" ]; then
    echo "config_file $cfg" >> "$O/provenance.txt"; sed 's/^/  /' "$cfg" >> "$O/provenance.txt"
    if grep -E -q '^\s*(e_value|threshold_scale)\s*:' "$cfg"; then
      echo "[ERROR] C2: $cfg sets e_value/threshold_scale" >&2; exit 1; fi
  fi
done
cat "$O/provenance.txt"

# ---- pass 1 inputs and C1
while read -r k; do cp "$DB/profiles/$k.hmm" "$SUB/profiles/"; done < "$U"
awk -F'\t' 'NR==FNR{s[$1]=1; next} FNR==1 || ($1 in s)' "$U" "$DB/ko_list" > "$SUB/ko_list"
diff <(sort -u "$U") <(ls "$SUB/profiles" | sed 's/\.hmm$//' | sort -u) \
  || { echo "[ERROR] C1: universe != copied HMMs" >&2; exit 1; }
diff <(sort -u "$U") <(tail -n +2 "$SUB/ko_list" | cut -f1 | sort -u) \
  || { echo "[ERROR] C1: universe != subset ko_list" >&2; exit 1; }
[ "$(sort -u "$U" | wc -l)" -eq 176 ] && [ "$(grep -c . "$U")" -eq 176 ] \
  || { echo "[ERROR] C1: universe not 176 unique IDs" >&2; exit 1; }
echo "[CHECK] C1 ok: 176 IDs in universe = HMMs = ko_list"

# ---- pass 1: 176 P6 profiles x all proteins
echo "[INFO] $(date -Is) pass 1 start"
exec_annotation -c "$CFG" --cpu "$CPU" --tmp-dir "$(mktemp -d "$T/tmp1.XXXXXX")" -p "$SUB/profiles" -k "$SUB/ko_list" \
  -f detail-tsv -o "$O/pass1_detail.tsv" "$FAA"
awk -F'\t' '$1=="*"{print $2}' "$O/pass1_detail.tsv" | sort -u > "$O/pass1_hit_ids.txt"
NH=$(wc -l < "$O/pass1_hit_ids.txt")
echo "[INFO] $(date -Is) pass 1 done: $NH proteins starred for >=1 P6 KO"
awk -F'\t' '$1=="*"{print $3}' "$O/pass1_detail.tsv" | sort | uniq -c | sort -k2 > "$O/pass1_ko_counts.txt"

# ---- pass 2: all profiles x pass-1 hit proteins
awk 'NR==FNR{s[$1]=1; next} /^>/{id=substr($1,2); keep=(id in s)} keep' \
  "$O/pass1_hit_ids.txt" "$FAA" > "$SUB/hits.faa"
[ "$(grep '^>' "$SUB/hits.faa" | awk '{print $1}' | sort -u | wc -l)" -eq "$NH" ] \
  || { echo "[ERROR] hits.faa distinct records != $NH" >&2; exit 1; }
echo "[INFO] $(date -Is) pass 2 start"
exec_annotation -c "$CFG" --cpu "$CPU" --tmp-dir "$(mktemp -d "$T/tmp2.XXXXXX")" -p "$DB/profiles" -k "$DB/ko_list" \
  -f detail-tsv -o "$O/pass2_detail.tsv" "$SUB/hits.faa"
echo "[INFO] $(date -Is) pass 2 done"

# ---- C5 sample: seeded uniform, without replacement, from sorted non-hit IDs
grep '^>' "$FAA" | awk '{print substr($1,2)}' | sort > "$SUB/all_ids.txt"
comm -23 "$SUB/all_ids.txt" "$O/pass1_hit_ids.txt" > "$SUB/nonhit_ids.txt"
python3 -I - "$SUB/nonhit_ids.txt" "$O/check_nonhit_ids.txt" <<'PY'
import random, sys
ids = [l.strip() for l in open(sys.argv[1]) if l.strip()]
assert ids == sorted(ids) and len(ids) == len(set(ids))
s = random.Random(20261203).sample(ids, 2000)
open(sys.argv[2], "w").write("\n".join(s) + "\n")
PY
awk 'NR==FNR{s[$1]=1; next} /^>/{id=substr($1,2); keep=(id in s)} keep' \
  "$O/check_nonhit_ids.txt" "$FAA" > "$SUB/check.faa"
[ "$(grep '^>' "$SUB/check.faa" | awk '{print $1}' | sort -u | wc -l)" -eq 2000 ] \
  || { echo "[ERROR] C5: check.faa is not 2000 distinct records" >&2; exit 1; }
exec_annotation -c "$CFG" --cpu "$CPU" --tmp-dir "$(mktemp -d "$T/tmp3.XXXXXX")" -p "$DB/profiles" -k "$DB/ko_list" \
  -f detail-tsv -o "$O/check_detail.tsv" "$SUB/check.faa"

# ---- assignment with the pipeline's own parser, plus C3/C4/C5 and ties
python3 -I - "$MERGE_BIN" "$O" "$U" <<'PY'
import sys
sys.path.insert(0, sys.argv[1])
import merge_annotations as m
O, U = sys.argv[2], set(open(sys.argv[3]).read().split())

def starred(path):
    out = []
    for line in open(path):
        if line.startswith('#') or not line.strip():
            continue
        p = line.rstrip('\n').split('\t')
        if p[0].strip() == '*':
            out.append((p[1].strip(), p[2].strip(), p[4].strip()))
    return out

fail = []
s1 = {r for r in starred(f"{O}/pass1_detail.tsv") if r[1] in U}
s2_all = starred(f"{O}/pass2_detail.tsv")
s2 = {r for r in s2_all if r[1] in U}
if s1 != s2:
    fail.append(f"C3: pass1 vs pass2 P6 starred rows differ: only1={len(s1-s2)} only2={len(s2-s1)} "
                f"e.g. {sorted(s1 ^ s2)[:5]}")
hit_ids = {l.strip() for l in open(f"{O}/pass1_hit_ids.txt") if l.strip()}
p2 = m.parse_kofamscan(f"{O}/pass2_detail.tsv")
if set(p2) != hit_ids:
    fail.append(f"C4: parsed pass-2 proteins {len(p2)} != pass-1 hits {len(hit_ids)}")
chk = [r for r in starred(f"{O}/check_detail.tsv") if r[1] in U]
if chk:
    fail.append(f"C5: {len(chk)} starred P6 pairs among non-hit sample, e.g. {chk[:5]}")
print(f"[CHECK] C3 {len(s1)} starred P6 rows pass1 vs {len(s2)} pass2; C4 {len(p2)} vs {len(hit_ids)}; "
      f"C5 {len(chk)} starred P6 pairs in 2000 non-hits")

# ties for the top starred score (upstream order is kept, as in the pipeline)
best = {}
for prot, ko, sc in s2_all:
    v = float(sc)
    b = best.setdefault(prot, [v, []])
    if v > b[0]:
        best[prot] = [v, [ko]]
    elif v == b[0]:
        b[1].append(ko)
ties = {p: v for p, v in best.items() if len(v[1]) > 1}
with open(f"{O}/ties.tsv", "w") as fh:
    fh.write("protein_id\ttop_score\ttied_kos\tassigned\n")
    for p in sorted(ties):
        fh.write(f"{p}\t{ties[p][0]}\t{','.join(ties[p][1])}\t{p2.get(p, '')}\n")
for p, ko in p2.items():   # first starred row must hold the top score
    if p in best and ko not in best[p][1]:
        fail.append(f"ordering: {p} assigned {ko}, not a top-score KO {best[p][1]}"); break
n_in = 0
with open(f"{O}/ko_assign.tsv.tmp", "w") as fh:
    fh.write("protein_id\tKO\tin_p6_universe\n")
    for p in sorted(p2):
        u = int(p2[p] in U); n_in += u
        fh.write(f"{p}\t{p2[p]}\t{u}\n")
print(f"[INFO] pass 2: {len(p2)} proteins with a KO; {n_in} with a P6-universe KO; {len(ties)} top-score ties")
if fail:
    for f in fail:
        print("[ERROR]", f)
    sys.exit(1)
print("[CHECK] C3 C4 C5 ok")
import os
os.replace(f"{O}/ko_assign.tsv.tmp", f"{O}/ko_assign.tsv")   # only a validated table gets the final name
PY
( cd "$O" && sha256sum pass1_detail.tsv pass2_detail.tsv check_detail.tsv check_nonhit_ids.txt \
    ko_assign.tsv ties.tsv > outputs.sha256 )
echo "[INFO] $(date -Is) done"
