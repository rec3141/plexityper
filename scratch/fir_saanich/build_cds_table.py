"""P6-A1 Saanich CDS table: one row per Bakta CDS of the pooled reference.

Run spec §2.3/§2.5 and §3. The output feeds both p6_field_count.py (cds_id, contig, start, end)
and p6_field_extract.build_events (length, mag, ko, euk, marker_family).

Inputs (all from the stored mag_analysis run and the validated KOfam job):
  --gff      Bakta annotation.gff3 (CDS features; cds_id = locus_tag, else ID)
  --faa      Bakta annotation.faa (protein IDs; must equal the CDS set exactly)
  --ko       kofam_p6/ko_assign.tsv (protein_id, KO, in_p6_universe); validated-only output
  --bins     DAS Tool contig2bin.tsv (contig <tab> bin); the DAS Tool set is the MAG set
  --tiara    Tiara tiara_output.tsv (sequence_id, class_fst_stage, ...)
  --markers  14 prokaryotic single-copy marker KOs, one per line
             (= build_and_verify_p6_table.HOUSEKEEPING_PROK_KOS)
Rules:
  - length = end - start + 1 (table notes: effective CDS length L_g).
  - mag = DAS Tool bin of the CDS's contig, else empty (unbinned).
  - ko  = KOfam KO from ko_assign.tsv, else empty. Only the pass-1 candidates have a KO; every
          other protein has no starred P6-universe KO, so it cannot enter the panel or the markers.
  - euk = 1 if Tiara class_fst_stage is 'eukarya' or 'organelle', else 0. Contigs Tiara did not
          classify (below its length cutoff) and 'unknown' / 'prokarya' / 'bacteria' / 'archaea'
          count as non-eukaryotic. This is reported, not hidden.
  - marker_family = KO if KO is one of the 14 markers, else empty. The extractor drops euk markers.
Fails (nonzero exit, no final output) on: duplicate cds_id; CDS set != FAA set; a KO protein not
in the CDS set; start < 1 or end < start; a contig in two bins; a duplicate Tiara ID; or a
marker list that is not 14 unique KOs. The table is written to <out>.tmp and renamed only after
every check passes.
"""
import argparse
import collections
import json
import os
import sys

EUK_CLASSES = {'eukarya', 'organelle'}


def read_gff_cds(path):
    rows, seen = [], set()
    with open(path) as fh:
        for line in fh:
            if line.startswith('#'):
                if line.startswith('##FASTA'):
                    break
                continue
            f = line.rstrip('\n').split('\t')
            if len(f) < 9 or f[2] != 'CDS':
                continue
            attrs = dict(kv.split('=', 1) for kv in f[8].split(';') if '=' in kv)
            cid = attrs.get('locus_tag') or attrs.get('ID')
            if not cid:
                sys.exit(f'[ERROR] CDS without locus_tag/ID: {line[:120]}')
            if cid in seen:
                sys.exit(f'[ERROR] duplicate cds_id {cid}')
            seen.add(cid)
            s, e = int(f[3]), int(f[4])
            if s < 1 or e < s:
                sys.exit(f'[ERROR] bad coordinates for {cid}: {s}-{e}')
            rows.append((cid, f[0], s, e))
    return rows


def read_faa_ids(path):
    ids = set()
    with open(path) as fh:
        for line in fh:
            if line.startswith('>'):
                pid = line[1:].split()[0]
                if pid in ids:
                    sys.exit(f'[ERROR] duplicate protein {pid}')
                ids.add(pid)
    return ids


def read_two_col(path, header):
    with open(path) as fh:
        for i, line in enumerate(fh):
            if i == 0 and header:
                continue
            f = line.rstrip('\n').split('\t')
            if not f or not f[0]:
                continue
            yield f


def main():
    ap = argparse.ArgumentParser()
    for a in ('gff', 'faa', 'ko', 'bins', 'tiara', 'markers', 'out'):
        ap.add_argument('--' + a, required=True)
    a = ap.parse_args()

    markers = [l.strip() for l in open(a.markers) if l.strip()]
    if len(markers) != 14 or len(set(markers)) != 14:
        sys.exit(f'[ERROR] marker list must be 14 unique KOs, got {len(markers)}/{len(set(markers))}')
    markers = set(markers)

    cds = read_gff_cds(a.gff)
    cds_ids = {r[0] for r in cds}
    faa = read_faa_ids(a.faa)
    if cds_ids != faa:
        sys.exit(f'[ERROR] CDS set != FAA set: only_gff={len(cds_ids - faa)} only_faa={len(faa - cds_ids)}')

    ko = {}
    for f in read_two_col(a.ko, header=True):
        if f[0] in ko:
            sys.exit(f'[ERROR] duplicate protein in ko_assign: {f[0]}')
        ko[f[0]] = f[1]
    missing = set(ko) - cds_ids
    if missing:
        sys.exit(f'[ERROR] {len(missing)} ko_assign proteins not in CDS set, e.g. {sorted(missing)[:3]}')

    c2b = {}
    for f in read_two_col(a.bins, header=False):
        if f[0] in c2b and c2b[f[0]] != f[1]:
            sys.exit(f'[ERROR] contig {f[0]} in two bins')
        c2b[f[0]] = f[1]

    tiara = {}
    for f in read_two_col(a.tiara, header=True):
        if f[0] in tiara:
            sys.exit(f'[ERROR] duplicate Tiara id {f[0]}')
        tiara[f[0]] = f[1]

    gff_contigs = {r[1] for r in cds}
    st = collections.Counter()
    st['cds_total'] = len(cds)
    st['contigs_with_cds'] = len(gff_contigs)
    st['bin_contigs'] = len(c2b)
    st['bin_contigs_without_cds'] = len(set(c2b) - gff_contigs)
    st['bins'] = len(set(c2b.values()))
    st['tiara_contigs'] = len(tiara)
    tiara_cls = collections.Counter()
    mk_fam = collections.Counter()
    tmp = a.out + '.tmp'
    with open(tmp, 'w') as fh:
        fh.write('cds_id\tcontig\tstart\tend\tlength\tmag\tko\teuk\tmarker_family\n')
        for cid, contig, s, e in cds:
            cls = tiara.get(contig, 'not_classified')
            tiara_cls[cls] += 1
            euk = int(cls in EUK_CLASSES)
            mag = c2b.get(contig, '')
            k = ko.get(cid, '')
            fam = k if k in markers else ''
            st['cds_binned'] += bool(mag)
            st['cds_euk'] += euk
            st['cds_with_ko'] += bool(k)
            st['cds_euk_with_ko'] += bool(k) and euk
            st['cds_binned_euk'] += bool(mag) and euk
            if fam:
                mk_fam[(fam, 'euk' if euk else 'prok')] += 1
            fh.write(f'{cid}\t{contig}\t{s}\t{e}\t{e - s + 1}\t{mag}\t{k}\t{euk}\t{fam}\n')
    missing_prok = sorted(m for m in markers if mk_fam[(m, 'prok')] == 0)
    if missing_prok:
        os.unlink(tmp)
        sys.exit(f'[ERROR] marker families with no prokaryotic CDS: {missing_prok}')
    summary = dict(stats=dict(st), tiara_class_by_cds=dict(tiara_cls),
                   marker_cds={f'{k}|{c}': v for (k, c), v in sorted(mk_fam.items())})
    os.replace(tmp, a.out)
    with open(a.out + '.summary.json', 'w') as fh:
        json.dump(summary, fh, indent=1, sort_keys=True)
    print(json.dumps(summary, indent=1, sort_keys=True))


if __name__ == '__main__':
    main()
