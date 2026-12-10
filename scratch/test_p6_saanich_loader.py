"""Tests for p6_saanich_loader.py and check_bam_dict.py (run: python3 test_p6_saanich_loader.py).
Synthetic data only."""
import csv
import os
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import p6_field_count as fc
import p6_field_extract as fx
import p6_saanich_loader as ld
import build_and_verify_p6_table as bv
import check_bam_dict as cb

ROOT = os.path.dirname(HERE)
ROWS = list(csv.DictReader(open(os.path.join(ROOT, 'protocols', 'P6-pathway-table.tsv')), delimiter='\t'))
SP = bv.load_obigt_species(); PR = fx.panel_rows(ROWS)
PIDS = [r['pathway_id'] for r in PR]
UNAMB = [(r['pathway_id'], r['unambiguous_kos'].split(',')[0]) for r in PR if r['unambiguous_kos'] != 'NONE']
PID0, KO0 = UNAMB[0]
CHEM = (dict(depth=100, O2=0.0, NO3=20.0, NO2=1.0, NH4=5.0, H2S=0.0, CH4_nM=500.0, N2O_nM=10.0),
        dict(T_C=9.0, S=30.5, sigma_theta=23.6), 'B0')


def write_table(path, rows):
    with open(path, 'w') as fh:
        fh.write('\t'.join(ld.COLS) + '\n')
        for cid, contig, s, e, mag, ko, dom, fam in rows:
            fh.write(f'{cid}\t{contig}\t{s}\t{e}\t{e - s + 1}\t{mag}\t{ko}\t{dom}\t{fam}\n')


def base_rows(y_domain='prok_tiara', vmarker=True, umarker=True):
    rows = [('X', 'cA', 1, 100, '', KO0, 'viral', ''),          # excluded in both modes
            ('Y', 'cA', 101, 200, '', KO0, y_domain, ''),       # eligible (or as given)
            ('N', 'cN', 1, 300, '', '', 'prok_tiara', '')]      # no KO: never loaded
    for i, m in enumerate(bv.HOUSEKEEPING_PROK_KOS):            # binned prokaryotic markers
        rows.append((f'M{i}', 'cM', 1 + 400 * i, 300 + 400 * i, 'MAG1', m, 'prok_bin', m))
    if vmarker:   # viral-called marker with high depth: must not move d_prok
        rows.append(('VM', 'cV', 1, 300, '', bv.HOUSEKEEPING_PROK_KOS[0], 'viral', bv.HOUSEKEEPING_PROK_KOS[0]))
    if umarker:   # unresolved marker: in the primary d_prok, not in S-domain
        rows.append(('UM', 'cU', 1, 300, '', bv.HOUSEKEEPING_PROK_KOS[1], 'unresolved', bv.HOUSEKEEPING_PROK_KOS[1]))
    return rows


def counts_from_sam(table_path, sam):
    idx = fc.load_cds(table_path)
    frag, bp, fate = fc.count(sam, idx)
    return {c: (frag[c], bp[c]) for c in frag}


def dna_sam(rows):
    out, k = [], 0
    for cid, contig, s, e, *_ in rows:
        # distinct family depths (M_i -> i+1) so one extra marker moves the median
        depth = 50 if cid == 'VM' else 100 if cid == 'UM' else int(cid[1:]) + 1 if cid[0] == 'M' else 1
        for _ in range(depth):
            k += 1; out.append(f'd{k}\t0\t{contig}\t{s}\t60\t{e - s + 1}M\t*\t0\t0\t*\t*')
    return out


def events(table, rna_sam, mode, ko_only=True):
    cds, ids = ld.load_cds_table(table, mode, ko_only=ko_only)
    rc = {'R_D': {'kind': 'DNA', 'counts': counts_from_sam(table, dna_sam(ROWS_CACHE[table]))},
          'R_R': {'kind': 'RNA', 'counts': counts_from_sam(table, rna_sam)}}
    for r in rc.values():
        assert set(r['counts']) <= ids
    return fx.build_events(cds, rc, {'R_D': 'E0', 'R_R': 'E0'}, {'E0': CHEM}, fx.CENTRAL, ROWS, SP)[0], cds


ROWS_CACHE = {}


def main():
    ok = 0
    with tempfile.TemporaryDirectory() as tmp:
        def mk(name, **kw):
            p = os.path.join(tmp, name); r = base_rows(**kw); write_table(p, r); ROWS_CACHE[p] = r; return p
        t = mk('t.tsv')
        i0 = PIDS.index(PID0)
        # 1. codex fixture: 60 bp on excluded X, 30 bp on eligible Y -> X wins; Y gets 0 in both modes
        read = ['r1\t0\tcA\t41\t60\t90M\t*\t0\t0\t*\t*']
        c = counts_from_sam(t, read)
        assert c == {'X': (1, 60)}, c
        for mode in ('primary', 'S-domain'):
            e, _ = events(t, read, mode)
            assert e['counts'][i0] == 0, (mode, e['counts'])
        ok += 1
        # 2. control: the same read entirely on Y -> counted in both modes (Y prok_tiara)
        read_y = ['r2\t0\tcA\t111\t60\t90M\t*\t0\t0\t*\t*']
        for mode in ('primary', 'S-domain'):
            e, _ = events(t, read_y, mode)
            assert e['counts'][i0] == 1, (mode, e['counts'])
        ok += 1
        # 3. Y unresolved -> counted in primary, not in S-domain
        tu = mk('tu.tsv', y_domain='unresolved')
        assert events(tu, read_y, 'primary')[0]['counts'][i0] == 1
        assert events(tu, read_y, 'S-domain')[0]['counts'][i0] == 0
        ok += 1
        # 4. marker depth: the viral marker never enters; the unresolved marker only in primary
        e_p, cds_p = events(t, read_y, 'primary'); e_s, cds_s = events(t, read_y, 'S-domain')
        assert cds_p['VM']['euk'] and cds_s['VM']['euk']
        assert not cds_p['UM']['euk'] and cds_s['UM']['euk']
        tn = mk('tn.tsv', vmarker=False, umarker=False)
        e_n, _ = events(tn, read_y, 'primary')
        assert e_s['d_prok'] == e_n['d_prok'], (e_s['d_prok'], e_n['d_prok'])   # VM and UM both out
        assert e_p['d_prok'] != e_n['d_prok']                                     # UM moves primary
        ok += 1
        # 5. KO-only load is exact: identical events with a full load
        for mode in ('primary', 'S-domain'):
            a, ca = events(t, read_y, mode, ko_only=True); b, cb_ = events(t, read_y, mode, ko_only=False)
            assert 'N' not in ca and 'N' in cb_
            assert a == b, mode
        ok += 1
        # 6. validation: unknown counter cds_id, bad columns, unknown domain, length mismatch
        cp = os.path.join(tmp, 'c.tsv')
        open(cp, 'w').write('cds_id\tfragments\toverlap_bp\nGHOST\t1\t10\n')
        _, ids = ld.load_cds_table(t, 'primary')
        for fn, args, msg in ((ld.load_counts, (cp, ids, set()), 'not in CDS table'),):
            try:
                fn(*args); raise AssertionError('accepted ' + msg)
            except ValueError as ex:
                assert msg in str(ex)
        bad = os.path.join(tmp, 'bad.tsv'); r = base_rows(); r[1] = r[1][:6] + ('weird', '')
        write_table(bad, r)
        try:
            ld.load_cds_table(bad, 'primary'); raise AssertionError('unknown domain accepted')
        except ValueError as ex:
            assert 'unknown domain' in str(ex)
        try:
            ld.load_cds_table(t, 'secondary'); raise AssertionError('unknown mode accepted')
        except ValueError:
            pass
        # load_counts keeps only KO-bearing ids but validates and totals all winners
        cp2 = os.path.join(tmp, 'c2.tsv')
        open(cp2, 'w').write('cds_id\tfragments\toverlap_bp\nY\t2\t60\nN\t5\t500\n')
        cds_t, ids_t = ld.load_cds_table(t, 'primary')
        got, tot = ld.load_counts(cp2, ids_t, set(cds_t))
        assert got == {'Y': (2, 60)} and tot == dict(all_fragments=7, all_bp=560, kept_fragments=2, kept_bp=60), (got, tot)
        ok += 1
        # 7. BAM dictionary: identical passes; equal-sized with one altered length fails; extra/dup fail
        fai = os.path.join(tmp, 'r.fai')
        open(fai, 'w').write('c1\t1000\t0\t60\t61\nc2\t500\t0\t60\t61\n')
        hdr = lambda sq: ''.join(f'@SQ\tSN:{n}\tLN:{L}\n' for n, L in sq) + '@PG\tID:x\n'
        run = lambda h: subprocess.run([sys.executable, '-I', os.path.join(HERE, 'check_bam_dict.py'), fai, 't'],
                                       input=h, capture_output=True, text=True)
        assert run(hdr([('c1', 1000), ('c2', 500)])).returncode == 0
        assert run(hdr([('c2', 500), ('c1', 1000)])).returncode == 0                 # order-free
        assert run(hdr([('c1', 1000), ('c2', 501)])).returncode == 1                 # same size, one length
        assert run(hdr([('c1', 1000), ('c3', 500)])).returncode == 1                 # renamed
        assert run(hdr([('c1', 1000)])).returncode == 1                              # missing
        r = run(hdr([('c1', 1000), ('c1', 1000), ('c2', 500)]))
        assert r.returncode != 0 and 'duplicate' in r.stderr                       # duplicate @SQ
        ok += 1
    print(f'OK {ok}/7')


if __name__ == '__main__':
    main()
