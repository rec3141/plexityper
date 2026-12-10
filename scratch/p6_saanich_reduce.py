"""P6-A1 Saanich: reduce per-run counter outputs to KO-bearing CDSs (run on Fir, before scoring).

Uses the signed-off loader (p6_saanich_loader.py): load_cds_table validates the full CDS table and
keeps only KO-bearing rows (exact for build_events); load_counts validates every winner against
all CDS ids and keeps the KO-bearing ones, with all-CDS totals.
Inputs: --cds cds_table.tsv; --manifest TSV of run, kind (DNA|RNA), path to the counter .tsv
        (one row per run x variant; variants 'primary' and 'mq20' come from separate manifests).
Outputs to --out:
  cds_ko.tsv     the KO-bearing rows of the CDS table (same columns; the domain is kept and the mask
                 is applied at scoring time)
  counts.tsv     run, kind, cds_id, fragments, overlap_bp (KO-bearing ids only)
  totals.tsv     run, kind, all_fragments, all_bp, kept_fragments, kept_bp, fate_total (= all
                 fragments the counter saw: ok + tie + none + dropped; for RNA, the rRNA-free pairs)
  domain_totals.tsv run, kind, domain, fragments, overlap_bp over ALL winners (before KO filtering)
  provenance.txt sha256 of every input, including each .fate and per-run .sha256 manifest
Checks per run: the count TSV and .fate sha256 match the counting job's <RUN>.sha256; the all-CDS
winner total == the .fate 'ok' line; the domain totals sum to the all-CDS totals.
Fails if the manifest has a duplicate run, if any input is missing, or if a loader check fails.
"""
import argparse
import csv
import hashlib
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import p6_saanich_loader as ld


def sha(p):
    h = hashlib.sha256()
    with open(p, 'rb') as fh:
        for b in iter(lambda: fh.read(1 << 22), b''):
            h.update(b)
    return h.hexdigest()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--cds', required=True); ap.add_argument('--manifest', required=True)
    ap.add_argument('--out', required=True)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    cds, all_ids = ld.load_cds_table(a.cds, 'primary', ko_only=True)   # mode irrelevant: domain is re-read below
    keep = set(cds)
    domain_of = {}
    with open(a.cds) as fh:
        for r in csv.DictReader(fh, delimiter='\t'):
            domain_of[r['cds_id']] = r['domain']
    man = [r for r in csv.DictReader(open(a.manifest), delimiter='\t')]
    runs = [r['run'] for r in man]
    if len(runs) != len(set(runs)):
        sys.exit('[ERROR] duplicate run in manifest')
    prov = [f'{sha(a.cds)}  {a.cds}', f'{sha(a.manifest)}  {a.manifest}']
    with open(a.cds) as fi, open(os.path.join(a.out, 'cds_ko.tsv.tmp'), 'w') as fo:
        rd = csv.reader(fi, delimiter='\t'); hdr = next(rd); fo.write('\t'.join(hdr) + '\n')
        n = 0
        for r in rd:
            if r[0] in keep:
                fo.write('\t'.join(r) + '\n'); n += 1
    if n != len(keep):
        sys.exit(f'[ERROR] cds_ko rows {n} != {len(keep)}')
    with open(os.path.join(a.out, 'counts.tsv.tmp'), 'w') as fc, open(os.path.join(a.out, 'totals.tsv.tmp'), 'w') as ft, \
            open(os.path.join(a.out, 'domain_totals.tsv.tmp'), 'w') as fd:
        fd.write('run\tkind\tdomain\tfragments\toverlap_bp\n')
        fc.write('run\tkind\tcds_id\tfragments\toverlap_bp\n')
        ft.write('run\tkind\tall_fragments\tall_bp\tkept_fragments\tkept_bp\tfate_total\n')
        for r in man:
            if r['kind'] not in ('DNA', 'RNA'):
                sys.exit(f'[ERROR] kind {r["kind"]}')
            # integrity: the count TSV and its .fate must match the counting job's per-run manifest
            man_p = os.path.join(os.path.dirname(r['path']), r['run'] + '.sha256')
            want = dict((ln.split()[1], ln.split()[0]) for ln in open(man_p) if ln.strip())
            for f in (r['path'], r['path'] + '.fate'):
                if want.get(os.path.basename(f)) != sha(f):
                    sys.exit(f'[ERROR] {r["run"]}: {os.path.basename(f)} sha256 does not match {man_p}')
            got, tot = ld.load_counts(r['path'], all_ids, keep, domain_of=domain_of)
            fate = dict(l.rstrip('\n').split('\t') for l in open(r['path'] + '.fate'))
            if tot['all_fragments'] != int(fate.get('ok', 0)):
                sys.exit(f'[ERROR] {r["run"]}: winners {tot["all_fragments"]} != fate ok {fate.get("ok")}')
            bd = tot.get('by_domain', {})
            if sum(v[0] for v in bd.values()) != tot['all_fragments'] or sum(v[1] for v in bd.values()) != tot['all_bp']:
                sys.exit(f'[ERROR] {r["run"]}: domain totals do not sum to all-CDS totals')
            for dom in sorted(bd):
                fd.write(f'{r["run"]}\t{r["kind"]}\t{dom}\t{bd[dom][0]}\t{bd[dom][1]}\n')
            for f in (r['path'], r['path'] + '.fate', man_p):
                prov.append(f'{sha(f)}  {f}')
            for cid in sorted(got):
                f, b = got[cid]
                fc.write(f'{r["run"]}\t{r["kind"]}\t{cid}\t{f}\t{b}\n')
            ft.write(f'{r["run"]}\t{r["kind"]}\t{tot["all_fragments"]}\t{tot["all_bp"]}\t'
                     f'{tot["kept_fragments"]}\t{tot["kept_bp"]}\t{sum(int(v) for v in fate.values())}\n')
    for f in ('cds_ko.tsv', 'counts.tsv', 'totals.tsv', 'domain_totals.tsv'):
        os.replace(os.path.join(a.out, f + '.tmp'), os.path.join(a.out, f))
    open(os.path.join(a.out, 'provenance.txt'), 'w').write('\n'.join(prov) + '\n')
    print(f'[INFO] cds_ko {n} rows; {len(man)} run files reduced')


if __name__ == '__main__':
    main()
