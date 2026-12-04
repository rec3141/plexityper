"""P6-A1 Saanich CDS table: one row per Bakta CDS of the pooled reference.

Run spec §2.3, §2.5 (KO) and §2.6 (domain eligibility, Amendment B), and §3. Output feeds
p6_field_count.py (cds_id, contig, start, end; ALL CDSs compete for reads) and, through the
aggregation loader, p6_field_extract.build_events (length, mag, ko, marker_family, and an exclusion
flag derived from `domain` per analysis mode).

Columns: cds_id contig start end length mag ko domain marker_family
  length = end - start + 1 (table notes: effective CDS length L_g)
  mag    = DAS Tool bin of the contig (all DAS Tool bins; no CheckM2 gate in frozen P6), else ''
  ko     = KOfam KO from the validated ko_assign.tsv (§2.5), else ''
  marker_family = ko if ko is one of the 14 prokaryotic single-copy markers, else ''
  domain, by precedence (first rule that applies):
    euk        Tiara class_fst_stage eukarya or organelle (also when binned)
    viral      geNomad virus call: the whole contig, or a provirus region the CDS overlaps
    prok_bin   contig in a DAS Tool bin whose GTDB domain is Bacteria/Archaea (checked per bin)
    prok_tiara Tiara bacteria, archaea or prokarya
    unresolved anything else (Tiara unknown, or not classified because below its length cutoff)
  Analysis modes (applied by the loader, not here):
    primary     excluded = domain in {euk, viral}
    S-domain    excluded = domain not in {prok_bin, prok_tiara}
  geNomad plasmid calls are not used: plasmids are prokaryotic.
Fails closed (nonzero exit, no final table): the ko_assign sha256 prefix does not match; a duplicate
cds_id or protein; GFF CDS set != FAA IDs; a ko_assign protein not in the CDS set; any GFF, bin,
Tiara or geNomad contig absent from the pooled .fai; a CDS end beyond its contig length or start < 1
or end < start; a provirus region outside its contig; a contig in two bins; a bin missing from GTDB or
with a non-prokaryotic GTDB domain; a duplicate Tiara ID; Tiara/geNomad/GTDB header columns missing
by name; a Tiara class outside the known vocabulary; markers not 14 unique KOs; any marker family with
no eligible CDS in either mode; or any input that joins to zero CDSs.
Also fails if the Tiara, bin-contig or bin counts differ from --expect_* (the stored snapshot),
or on a duplicate GTDB bin. by_domain_binned *_nonmarker_ko_cds counts any non-marker KO
(including off-universe winners), not panel counts; panel counts come after classification.
Writes <out>.tmp and renames it only after every check passes; writes <out>.summary.json.
"""
import argparse
import bisect
import collections
import hashlib
import json
import os
import sys

TIARA_VOCAB = {'archaea', 'bacteria', 'prokarya', 'eukarya', 'organelle', 'unknown'}
TIARA_EUK = {'eukarya', 'organelle'}
TIARA_PROK = {'archaea', 'bacteria', 'prokarya'}
GTDB_PROK = {'d__Bacteria', 'd__Archaea'}
PRIMARY_EXCL = {'euk', 'viral'}
SDOMAIN_OK = {'prok_bin', 'prok_tiara'}


def die(msg):
    sys.exit(f'[ERROR] {msg}')


def sha256(path):
    h = hashlib.sha256()
    with open(path, 'rb') as fh:
        for b in iter(lambda: fh.read(1 << 22), b''):
            h.update(b)
    return h.hexdigest()


def read_tsv(path, need):
    """Yield dict rows of a headed TSV; the columns in `need` must exist by name."""
    with open(path) as fh:
        head = fh.readline().rstrip('\n').split('\t')
        miss = [c for c in need if c not in head]
        if miss:
            die(f'{os.path.basename(path)}: missing columns {miss} (header {head[:6]})')
        for line in fh:
            if line.strip():
                yield dict(zip(head, line.rstrip('\n').split('\t')))


def read_fai(path):
    out = {}
    with open(path) as fh:
        for line in fh:
            f = line.split('\t')
            if f[0] in out:
                die(f'duplicate contig in .fai: {f[0]}')
            out[f[0]] = int(f[1])
    return out


def read_gff_cds(path, fai):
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
                die(f'CDS without locus_tag/ID: {line[:120]}')
            if cid in seen:
                die(f'duplicate cds_id {cid}')
            seen.add(cid)
            if f[0] not in fai:
                die(f'GFF contig not in .fai: {f[0]}')
            s, e = int(f[3]), int(f[4])
            if s < 1 or e < s or e > fai[f[0]]:
                die(f'bad coordinates for {cid}: {s}-{e} on {f[0]} (length {fai[f[0]]})')
            rows.append((cid, f[0], s, e))
    return rows


def read_faa_ids(path):
    ids = set()
    with open(path) as fh:
        for line in fh:
            if line.startswith('>'):
                pid = line[1:].split()[0]
                if pid in ids:
                    die(f'duplicate protein {pid}')
                ids.add(pid)
    return ids


def main():
    ap = argparse.ArgumentParser()
    for a in ('gff', 'faa', 'fai', 'ko', 'ko_sha256', 'bins', 'gtdb', 'tiara', 'virus', 'markers', 'out'):
        ap.add_argument('--' + a, required=True)
    # known snapshot of the stored mag_analysis outputs (codex-plexi 254505258449289216)
    for a in ('expect_tiara', 'expect_bin_contigs', 'expect_bins'):
        ap.add_argument('--' + a, type=int, required=True)
    a = ap.parse_args()

    ko_hash = sha256(a.ko)
    if not ko_hash.startswith(a.ko_sha256) or len(a.ko_sha256) < 12:
        die(f'ko_assign sha256 {ko_hash[:12]} != expected {a.ko_sha256}')

    markers = [l.strip() for l in open(a.markers) if l.strip()]
    if len(markers) != 14 or len(set(markers)) != 14:
        die(f'marker list must be 14 unique KOs, got {len(markers)}/{len(set(markers))}')
    markers = set(markers)

    fai = read_fai(a.fai)
    cds = read_gff_cds(a.gff, fai)
    cds_ids = {r[0] for r in cds}
    faa = read_faa_ids(a.faa)
    if cds_ids != faa:
        die(f'CDS set != FAA set: only_gff={len(cds_ids - faa)} only_faa={len(faa - cds_ids)}')

    ko = {}
    for r in read_tsv(a.ko, ['protein_id', 'KO']):
        if r['protein_id'] in ko:
            die(f'duplicate protein in ko_assign: {r["protein_id"]}')
        ko[r['protein_id']] = r['KO']
    missing = set(ko) - cds_ids
    if missing:
        die(f'{len(missing)} ko_assign proteins not in CDS set, e.g. {sorted(missing)[:3]}')

    c2b = {}
    with open(a.bins) as fh:
        for line in fh:
            f = line.rstrip('\n').split('\t')
            if not f[0]:
                continue
            if f[0] not in fai:
                die(f'bin contig not in .fai: {f[0]}')
            if f[0] in c2b and c2b[f[0]] != f[1]:
                die(f'contig {f[0]} in two bins')
            c2b[f[0]] = f[1]
    gtdb = {}
    for r in read_tsv(a.gtdb, ['user_genome', 'classification']):
        if r['user_genome'] in gtdb:
            die(f'duplicate GTDB bin {r["user_genome"]}')
        gtdb[r['user_genome']] = r['classification'].split(';')[0]
    for b in set(c2b.values()):
        if b not in gtdb:
            die(f'bin {b} missing from GTDB-Tk taxonomy')
        if gtdb[b] not in GTDB_PROK:
            die(f'bin {b} GTDB domain {gtdb[b]} is not Bacteria/Archaea')

    tiara = {}
    for r in read_tsv(a.tiara, ['sequence_id', 'class_fst_stage']):
        sid, cls = r['sequence_id'], r['class_fst_stage']
        if sid in tiara:
            die(f'duplicate Tiara id {sid}')
        if sid not in fai:
            die(f'Tiara contig not in .fai: {sid}')
        if cls not in TIARA_VOCAB:
            die(f'unknown Tiara class {cls!r} for {sid}')
        tiara[sid] = cls

    snap = dict(tiara=(len(tiara), a.expect_tiara), bin_contigs=(len(c2b), a.expect_bin_contigs),
                bins=(len(set(c2b.values())), a.expect_bins))
    bad = {k: v for k, v in snap.items() if v[0] != v[1]}
    if bad:
        die(f'input snapshot mismatch (got, expected): {bad}')

    vir_whole, vir_regions = set(), collections.defaultdict(list)
    n_vir_rows = 0
    for r in read_tsv(a.virus, ['seq_name', 'topology']):
        n_vir_rows += 1
        name = r['seq_name']
        if '|provirus_' in name:
            contig, coords = name.split('|provirus_', 1)
            s, e = (int(x) for x in coords.split('_'))
            if contig not in fai or s < 1 or e < s or e > fai[contig]:
                die(f'bad provirus region {name}')
            vir_regions[contig].append((s, e))
        else:
            if name not in fai:
                die(f'geNomad virus contig not in .fai: {name}')
            vir_whole.add(name)
    vir_idx = {c: sorted(v) for c, v in vir_regions.items()}

    def in_provirus(contig, s, e):
        lst = vir_idx.get(contig)
        if not lst:
            return False
        i = bisect.bisect_right(lst, (e, float('inf')))
        return any(rs <= e and re_ >= s for rs, re_ in lst[:i])

    def domain_of(contig, s, e):
        cls = tiara.get(contig)
        if cls in TIARA_EUK:
            return 'euk'
        if contig in vir_whole or in_provirus(contig, s, e):
            return 'viral'
        if contig in c2b:
            return 'prok_bin'
        if cls in TIARA_PROK:
            return 'prok_tiara'
        return 'unresolved'

    st = collections.Counter(cds_total=len(cds), fai_contigs=len(fai), bin_contigs=len(c2b),
                             bins=len(set(c2b.values())), tiara_contigs=len(tiara),
                             virus_rows=n_vir_rows, virus_whole_contigs=len(vir_whole),
                             provirus_regions=sum(len(v) for v in vir_idx.values()))
    joined = collections.Counter()
    by = collections.Counter()          # (domain, binned) -> cds, marker cds, P6/other-KO cds
    fam_ok = {'primary': collections.Counter(), 'S-domain': collections.Counter()}
    tmp = a.out + '.tmp'
    with open(tmp, 'w') as fh:
        fh.write('cds_id\tcontig\tstart\tend\tlength\tmag\tko\tdomain\tmarker_family\n')
        for cid, contig, s, e in cds:
            mag = c2b.get(contig, '')
            k = ko.get(cid, '')
            dom = domain_of(contig, s, e)
            fam = k if k in markers else ''
            joined['bin'] += bool(mag)
            joined['tiara'] += contig in tiara
            joined['virus'] += dom == 'viral'
            joined['ko'] += bool(k)
            key = f'{dom}|{"binned" if mag else "unbinned"}'
            by[key + '|cds'] += 1
            if fam:
                by[key + '|marker_cds'] += 1
                if dom not in PRIMARY_EXCL:
                    fam_ok['primary'][fam] += 1
                if dom in SDOMAIN_OK:
                    fam_ok['S-domain'][fam] += 1
            elif k:   # any non-marker KO, incl. off-universe winners: NOT a panel count
                by[key + '|nonmarker_ko_cds'] += 1
            fh.write(f'{cid}\t{contig}\t{s}\t{e}\t{e - s + 1}\t{mag}\t{k}\t{dom}\t{fam}\n')

    problems = []
    for name, n_rows in (('bin', len(c2b)), ('tiara', len(tiara)), ('ko', len(ko))):
        if n_rows and not joined[name]:
            problems.append(f'{name} input has {n_rows} rows but joined to 0 CDSs')
    if n_vir_rows and not joined['virus']:
        problems.append(f'geNomad has {n_vir_rows} virus rows but no CDS is viral')
    if joined['ko'] != len(ko):
        problems.append(f'ko joined {joined["ko"]} != ko_assign rows {len(ko)}')
    for mode, cnt in fam_ok.items():
        miss = sorted(m for m in markers if not cnt[m])
        if miss:
            problems.append(f'marker families with no eligible CDS under {mode}: {miss}')
    summary = dict(stats=dict(st), joined=dict(joined), ko_assign_sha256=ko_hash,
                   by_domain_binned=dict(sorted(by.items())),
                   marker_cds_eligible={m: dict(sorted(c.items())) for m, c in fam_ok.items()},
                   problems=problems)
    with open(a.out + '.summary.json', 'w') as fh:
        json.dump(summary, fh, indent=1, sort_keys=True)
    print(json.dumps(summary, indent=1, sort_keys=True))
    if problems:
        os.unlink(tmp)
        die('; '.join(problems))
    os.replace(tmp, a.out)


if __name__ == '__main__':
    main()
