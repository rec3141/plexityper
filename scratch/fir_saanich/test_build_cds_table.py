"""Fixture tests for build_cds_table.py (run: python3 -I test_build_cds_table.py)."""
import json
import os
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
SCRIPT = os.path.join(HERE, 'build_cds_table.py')
MARKERS = [l.strip() for l in open(os.path.join(HERE, 'p6_markers.txt')) if l.strip()]


def gff_line(contig, s, e, lt, extra=''):
    return f'{contig}\tPyrodigal\tCDS\t{s}\t{e}\t.\t+\t0\tID={lt};locus_tag={lt}{extra}\n'


def base():
    g = ['##gff-version 3\n', 'c1\tBakta\tregion\t1\t5000\t.\t+\t.\tID=c1\n']
    faa, ko = [], [('p_rnap', 'K03043'), ('p_nap', 'K02567'), ('p_euk', 'K02886')]
    rows = [('c1', 1, 300, 'p_rnap'), ('c1', 400, 900, 'p_nap'), ('c2', 10, 99, 'p_none'),
            ('ceuk', 5, 605, 'p_euk'), ('corg', 1, 60, 'p_org'), ('cshort', 1, 30, 'p_short')]
    # one prokaryotic CDS for every marker family on binned contig c3
    for i, m in enumerate(MARKERS):
        rows.append(('c3', 1000 + i * 100, 1050 + i * 100, f'p_m{i}'))
        ko.append((f'p_m{i}', m))
    for c, s, e, lt in rows:
        g.append(gff_line(c, s, e, lt))
        faa.append(f'>{lt} product\nMAAA\n')
    g.append('##FASTA\n>c1\nACGT\n')
    bins = [('c1', 'binA'), ('c3', 'binA'), ('ceuk', 'binE')]
    tiara = [('c1', 'bacteria'), ('c2', 'unknown'), ('ceuk', 'eukarya'), ('corg', 'organelle'),
             ('c3', 'archaea')]
    return dict(gff=g, faa=faa, ko=ko, bins=bins, tiara=tiara)


def run(d, tmp):
    p = {}
    with open(os.path.join(tmp, 'a.gff3'), 'w') as fh:
        fh.writelines(d['gff'])
    with open(os.path.join(tmp, 'a.faa'), 'w') as fh:
        fh.writelines(d['faa'])
    with open(os.path.join(tmp, 'ko.tsv'), 'w') as fh:
        fh.write('protein_id\tKO\tin_p6_universe\n')
        fh.writelines(f'{a}\t{b}\t1\n' for a, b in d['ko'])
    with open(os.path.join(tmp, 'c2b.tsv'), 'w') as fh:
        fh.writelines(f'{a}\t{b}\n' for a, b in d['bins'])
    with open(os.path.join(tmp, 'tiara.tsv'), 'w') as fh:
        fh.write('sequence_id\tclass_fst_stage\tclass_snd_stage\n')
        fh.writelines(f'{a}\t{b}\tn/a\n' for a, b in d['tiara'])
    with open(os.path.join(tmp, 'm.txt'), 'w') as fh:
        fh.write('\n'.join(d.get('markers', MARKERS)) + '\n')
    out = os.path.join(tmp, 'cds.tsv')
    for f in (out, out + '.tmp', out + '.summary.json'):
        if os.path.exists(f):
            os.unlink(f)
    r = subprocess.run([sys.executable, '-I', SCRIPT, '--gff', f'{tmp}/a.gff3', '--faa', f'{tmp}/a.faa',
                        '--ko', f'{tmp}/ko.tsv', '--bins', f'{tmp}/c2b.tsv', '--tiara', f'{tmp}/tiara.tsv',
                        '--markers', f'{tmp}/m.txt', '--out', out], capture_output=True, text=True)
    return r, out


def table(out):
    rows = [l.rstrip('\n').split('\t') for l in open(out)]
    h = rows[0]
    return {r[0]: dict(zip(h, r)) for r in rows[1:]}


def main():
    ok = 0
    with tempfile.TemporaryDirectory() as tmp:
        # 1. happy path
        r, out = run(base(), tmp)
        assert r.returncode == 0, r.stderr
        t = table(out)
        assert t['p_rnap'] == dict(cds_id='p_rnap', contig='c1', start='1', end='300', length='300',
                                   mag='binA', ko='K03043', euk='0', marker_family='K03043'), t['p_rnap']
        assert t['p_nap']['length'] == '501' and t['p_nap']['marker_family'] == ''
        assert t['p_none']['mag'] == '' and t['p_none']['ko'] == '' and t['p_none']['euk'] == '0'
        assert t['p_euk']['euk'] == '1' and t['p_euk']['mag'] == 'binE' and t['p_euk']['marker_family'] == 'K02886'
        assert t['p_org']['euk'] == '1'                         # organelle excluded
        assert t['p_short']['euk'] == '0'                       # not classified by Tiara -> non-euk
        s = json.load(open(out + '.summary.json'))
        assert s['stats']['cds_total'] == 6 + 14 and s['stats']['cds_euk'] == 2
        assert s['tiara_class_by_cds']['not_classified'] == 1
        assert s['marker_cds']['K02886|euk'] == 1 and s['marker_cds']['K02886|prok'] == 1
        assert not os.path.exists(out + '.tmp')
        ok += 1

        def fails(mut, msg):
            nonlocal ok
            d = base(); mut(d)
            r, out = run(d, tmp)
            assert r.returncode != 0 and msg in (r.stderr + r.stdout), (msg, r.returncode, r.stderr)
            assert not os.path.exists(out), 'final table written on failure'
            ok += 1
        # 2. duplicate cds_id
        fails(lambda d: d['gff'].insert(3, gff_line('c9', 1, 30, 'p_nap')), 'duplicate cds_id')
        # 3. CDS set != FAA set
        fails(lambda d: d['faa'].append('>p_extra x\nM\n'), 'CDS set != FAA set')
        # 4. KO protein not in CDS set
        fails(lambda d: d['ko'].append(('p_ghost', 'K00001')), 'not in CDS set')
        # 5. bad coordinates
        fails(lambda d: d['gff'].insert(3, gff_line('c9', 50, 10, 'p_bad')) or d['faa'].append('>p_bad\nM\n'),
              'bad coordinates')
        # 6. contig in two bins
        fails(lambda d: d['bins'].append(('c1', 'binB')), 'in two bins')
        # 7. duplicate Tiara id
        fails(lambda d: d['tiara'].append(('c1', 'bacteria')), 'duplicate Tiara id')
        # 8. marker list wrong size
        fails(lambda d: d.__setitem__('markers', MARKERS[:13]), '14 unique KOs')
        # 9. a marker family with no prokaryotic CDS
        fails(lambda d: d.__setitem__('ko', [x for x in d['ko'] if x[1] != MARKERS[5]]),
              'no prokaryotic CDS')
        # 10. duplicate ko_assign protein
        fails(lambda d: d['ko'].append(('p_nap', 'K02568')), 'duplicate protein in ko_assign')
    print(f'OK {ok}/10')


if __name__ == '__main__':
    main()
