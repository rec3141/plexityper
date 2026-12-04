"""Fixture tests for build_cds_table.py (run: python3 -I test_build_cds_table.py)."""
import hashlib
import json
import os
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
SCRIPT = os.path.join(HERE, 'build_cds_table.py')
MARKERS = [l.strip() for l in open(os.path.join(HERE, 'p6_markers.txt')) if l.strip()]
LEN = {'c1': 5000, 'c2': 800, 'c3': 4000, 'ceuk': 3500, 'corg': 900, 'cshort': 600, 'cvir': 3200,
       'cpro': 6000, 'cnocds': 700, 'cunk': 3100}


def gff_line(contig, s, e, lt):
    return f'{contig}\tPyrodigal\tCDS\t{s}\t{e}\t.\t+\t0\tID={lt};locus_tag={lt}\n'


def base():
    rows = [('c1', 1, 300, 'p_rnap'), ('c1', 400, 900, 'p_nap'), ('c2', 10, 99, 'p_none'),
            ('ceuk', 5, 605, 'p_euk'), ('corg', 1, 60, 'p_org'), ('cshort', 1, 30, 'p_short'),
            ('cvir', 100, 400, 'p_vir'), ('cpro', 100, 400, 'p_pro_out'), ('cpro', 2000, 2300, 'p_pro_in'),
            ('cunk', 10, 100, 'p_unk')]
    ko = [('p_rnap', 'K03043'), ('p_nap', 'K02567'), ('p_euk', 'K02886'), ('p_short', MARKERS[1])]
    for i, m in enumerate(MARKERS):                     # a binned prokaryotic CDS per marker family
        rows.append(('c3', 100 + i * 200, 150 + i * 200, f'p_m{i}'))
        ko.append((f'p_m{i}', m))
    return dict(rows=rows, ko=ko, fai=dict(LEN),
                bins=[('c1', 'binA'), ('c3', 'binA'), ('ceuk', 'binA'), ('cvir', 'binA'), ('cnocds', 'binA')],
                gtdb=[('binA', 'd__Bacteria;p__X')],
                tiara=[('c1', 'bacteria'), ('c2', 'archaea'), ('ceuk', 'eukarya'), ('corg', 'organelle'),
                       ('c3', 'archaea'), ('cunk', 'unknown')],
                virus=[('cvir', 'Linear'), ('cpro|provirus_1900_2100', 'Provirus')],
                tiara_head='sequence_id\tclass_fst_stage\tclass_snd_stage', ko_sha=None, markers=MARKERS)


def run(d, tmp):
    j = lambda n: os.path.join(tmp, n)
    with open(j('a.gff3'), 'w') as fh:
        fh.write('##gff-version 3\n')
        fh.writelines(gff_line(*r) for r in d['rows'])
        fh.write('##FASTA\n>c1\nACGT\n')
    with open(j('a.faa'), 'w') as fh:
        fh.writelines(f'>{r[3]} product\nMAAA\n' for r in d['rows'])
        fh.writelines(d.get('faa_extra', []))
    with open(j('a.fai'), 'w') as fh:
        fh.writelines(f'{c}\t{n}\t0\t60\t61\n' for c, n in d['fai'].items())
    with open(j('ko.tsv'), 'w') as fh:
        fh.write('protein_id\tKO\tin_p6_universe\n')
        fh.writelines(f'{p}\t{k}\t1\n' for p, k in d['ko'])
    ko_sha = d['ko_sha'] or hashlib.sha256(open(j('ko.tsv'), 'rb').read()).hexdigest()[:12]
    with open(j('c2b.tsv'), 'w') as fh:
        fh.writelines(f'{c}\t{b}\n' for c, b in d['bins'])
    with open(j('gtdb.tsv'), 'w') as fh:
        fh.write('user_genome\tclassification\tother\n')
        fh.writelines(f'{b}\t{c}\tx\n' for b, c in d['gtdb'])
    with open(j('tiara.tsv'), 'w') as fh:
        fh.write(d['tiara_head'] + '\n')
        fh.writelines(f'{c}\t{k}\tn/a\n' for c, k in d['tiara'])
    with open(j('virus.tsv'), 'w') as fh:
        fh.write('seq_name\tlength\ttopology\n')
        fh.writelines(f'{s}\t1\t{t}\n' for s, t in d['virus'])
    with open(j('m.txt'), 'w') as fh:
        fh.write('\n'.join(d['markers']) + '\n')
    out = j('cds.tsv')
    for f in (out, out + '.tmp', out + '.summary.json'):
        if os.path.exists(f):
            os.unlink(f)
    r = subprocess.run([sys.executable, '-I', SCRIPT, '--gff', j('a.gff3'), '--faa', j('a.faa'),
                        '--fai', j('a.fai'), '--ko', j('ko.tsv'), '--ko_sha256', ko_sha,
                        '--bins', j('c2b.tsv'), '--gtdb', j('gtdb.tsv'), '--tiara', j('tiara.tsv'),
                        '--virus', j('virus.tsv'), '--markers', j('m.txt'), '--out', out,
                        '--expect_tiara', str(d.get('et', 6)), '--expect_bin_contigs', str(d.get('ebc', 5)),
                        '--expect_bins', str(d.get('eb', 1))],
                       capture_output=True, text=True)
    return r, out


def table(out):
    rows = [l.rstrip('\n').split('\t') for l in open(out)]
    return {r[0]: dict(zip(rows[0], r)) for r in rows[1:]}


def main():
    ok = 0
    with tempfile.TemporaryDirectory() as tmp:
        r, out = run(base(), tmp)
        assert r.returncode == 0, r.stdout + r.stderr
        t = table(out)
        assert t['p_rnap'] == dict(cds_id='p_rnap', contig='c1', start='1', end='300', length='300', mag='binA',
                                   ko='K03043', domain='prok_bin', marker_family='K03043'), t['p_rnap']
        assert t['p_nap']['length'] == '501' and t['p_nap']['marker_family'] == ''
        assert t['p_none']['domain'] == 'prok_tiara' and t['p_none']['mag'] == ''
        assert t['p_euk']['domain'] == 'euk' and t['p_euk']['mag'] == 'binA'      # euk beats bin
        assert t['p_org']['domain'] == 'euk'                                       # organelle
        assert t['p_vir']['domain'] == 'viral' and t['p_vir']['mag'] == 'binA'    # viral beats bin
        assert t['p_pro_in']['domain'] == 'viral'                                  # inside provirus
        assert t['p_pro_out']['domain'] == 'unresolved'                            # same contig, outside
        assert t['p_short']['domain'] == 'unresolved'                              # Tiara skipped it
        assert t['p_unk']['domain'] == 'unresolved'                                # Tiara unknown
        s = json.load(open(out + '.summary.json'))
        assert s['by_domain_binned']['unresolved|unbinned|marker_cds'] == 1
        assert s['marker_cds_eligible']['primary'][MARKERS[1]] == 2               # binned + unresolved
        assert s['marker_cds_eligible']['S-domain'][MARKERS[1]] == 1               # binned only
        assert 'K02886' not in s['marker_cds_eligible']['primary'] or \
            s['marker_cds_eligible']['primary']['K02886'] == 1                     # euk copy excluded
        assert s['stats']['provirus_regions'] == 1 and s['joined']['virus'] == 2
        assert not os.path.exists(out + '.tmp')
        ok += 1

        def fails(mut, msg):
            nonlocal ok
            d = base(); mut(d)
            r, out = run(d, tmp)
            txt = r.stderr + r.stdout
            assert r.returncode != 0 and msg in txt, (msg, r.returncode, txt[-400:])
            assert not os.path.exists(out), 'final table written on failure'
            ok += 1

        def foreign(d):          # codex repro: every bin and Tiara ID replaced with a foreign ID
            d['bins'] = [('zz' + c, b) for c, b in d['bins']]
            d['tiara'] = [('zz' + c, k) for c, k in d['tiara']]
        fails(foreign, 'not in .fai')
        fails(lambda d: d['rows'].append(('c9', 1, 30, 'p_nap')), 'duplicate cds_id')
        fails(lambda d: d.__setitem__('faa_extra', ['>p_extra x\nM\n']), 'CDS set != FAA set')
        fails(lambda d: d['ko'].append(('p_ghost', 'K00001')), 'not in CDS set')
        fails(lambda d: d['rows'].append(('c2', 700, 900, 'p_over')), 'bad coordinates')   # end > length
        fails(lambda d: d['rows'].append(('cnew', 1, 30, 'p_new')), 'GFF contig not in .fai')
        fails(lambda d: d['bins'].append(('c1', 'binB')), 'in two bins')
        fails(lambda d: d['bins'].append(('c2', 'binX')), 'missing from GTDB')
        fails(lambda d: d.__setitem__('gtdb', [('binA', 'd__Eukaryota;p__Y')]), 'not Bacteria/Archaea')
        fails(lambda d: d['tiara'].append(('c1', 'bacteria')), 'duplicate Tiara id')
        fails(lambda d: d['tiara'].append(('cvir', 'virus')), 'unknown Tiara class')
        fails(lambda d: d.__setitem__('tiara_head', 'seq\tclass_fst_stage\tx'), 'missing columns')
        fails(lambda d: d.__setitem__('ko_sha', '000000000000'), 'ko_assign sha256')
        fails(lambda d: d['virus'].append(('cpro|provirus_5900_6100', 'Provirus')), 'bad provirus region')
        fails(lambda d: d.__setitem__('markers', MARKERS[:13]), '14 unique KOs')
        fails(lambda d: d.__setitem__('ko', [x for x in d['ko'] if x[1] != MARKERS[5]]), 'no eligible CDS')
        fails(lambda d: d['ko'].append(('p_nap', 'K02568')), 'duplicate protein in ko_assign')
        fails(lambda d: d.__setitem__('tiara', []), 'snapshot mismatch')             # header-only Tiara
        fails(lambda d: d['bins'].pop(), 'snapshot mismatch')                       # a bin contig lost
        fails(lambda d: d['gtdb'].append(('binA', 'd__Archaea;p__Z')), 'duplicate GTDB bin')
    print(f'OK {ok}/21')


if __name__ == '__main__':
    main()
