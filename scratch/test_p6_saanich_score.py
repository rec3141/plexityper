"""Tests for p6_saanich_score.py on synthetic reduced data (run: python3 test_p6_saanich_score.py)."""
import csv
import json
import os
import random
import subprocess
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import build_and_verify_p6_table as bv
import p6_field_extract as fx
import p6_saanich_score as sc
import test_p6_field_pipeline as tp

rng = random.Random(11)
YEARS = ['2010', '2011', '2012']


def write_dataset(d, n_events=24, clim_event='E5'):
    cds, table = tp.make_reference()
    os.makedirs(os.path.join(d, 'red'), exist_ok=True); os.makedirs(os.path.join(d, 'red20'), exist_ok=True)
    cols = ['cds_id', 'contig', 'start', 'end', 'length', 'mag', 'ko', 'domain', 'marker_family']
    dom = lambda c: 'euk' if c['euk'] else ('prok_bin' if c['mag'] else 'prok_tiara')
    for sub in ('red', 'red20'):
        with open(os.path.join(d, sub, 'cds_ko.tsv'), 'w') as fh:
            fh.write('\t'.join(cols) + '\n')
            for cid, contig, s, e in table:
                c = cds[cid]
                fh.write(f'{cid}\t{contig}\t{s}\t{e}\t{e - s + 1}\t{c["mag"] or ""}\t{c["ko"]}\t{dom(c)}\t{c["marker_family"] or ""}\n')
    runinfo = [('biosample', 'kind', 'cruise', 'depth', 'run')]
    chem_rows = []
    counts = {'red': [], 'red20': []}; totals = {'red': [], 'red20': []}; domt = {'red': [], 'red20': []}
    for i in range(n_events):
        cruise, depth = str(100 + i // 3), [10, 100, 200][i % 3]
        ev = f'{cruise}_{depth}'
        o2 = 0.0 if depth > 30 else 200.0
        chem_rows.append(dict(event=ev, cruise=cruise, depth=depth, date=f'{YEARS[(i // 3) % 3]}-06-01', O2=o2,
                              NO3=0.0 if depth == 200 else 20.0, NO2=0.5, NH4=0.0 if depth == 10 else 5.0,
                              H2S=0.0 if depth < 200 else 10.0, CH4_nM=0.0 if depth == 10 else 500.0,
                              N2O_nM=0.0 if depth == 200 else 10.0, T_C=9.0, S=30.5, sigma_theta=23.6,
                              ctd_source='climatology_month' if f'E{i}' == clim_event else 'cast',
                              ctd_pressure=depth, regime='oxic' if o2 >= 10 else 'suboxic_anoxic', flag=''))
        for run, kind in ((f'D{i}', 'DNA'), (f'RA{i}', 'RNA'), (f'RB{i}', 'RNA')):
            runinfo.append(('bs', kind, cruise, str(depth), run))
            for sub, scale in (('red', 1.0), ('red20', 0.3)):
                tf = tb = 0; dsum = {}
                for cid, contig, s, e in table:
                    L = e - s + 1
                    if kind == 'DNA':
                        f = rng.randint(2, 8); b = int(f * L * scale)
                    else:
                        f = int(rng.randint(0, 60) * scale); b = f * 100
                    if f == 0 and b == 0:
                        continue
                    counts[sub].append(f'{run}\t{kind}\t{cid}\t{f}\t{b}\n')
                    tf += f; tb += b
                    dd = dsum.setdefault(dom(cds[cid]), [0, 0]); dd[0] += f; dd[1] += b
                totals[sub].append(f'{run}\t{kind}\t{tf}\t{tb}\t{tf}\t{tb}\t{tf + 7}\n')
                for k in sorted(dsum):
                    domt[sub].append(f'{run}\t{kind}\t{k}\t{dsum[k][0]}\t{dsum[k][1]}\n')
    for sub in ('red', 'red20'):
        open(os.path.join(d, sub, 'counts.tsv'), 'w').write('run\tkind\tcds_id\tfragments\toverlap_bp\n' + ''.join(counts[sub]))
        open(os.path.join(d, sub, 'totals.tsv'), 'w').write('run\tkind\tall_fragments\tall_bp\tkept_fragments\tkept_bp\tfate_total\n' + ''.join(totals[sub]))
        open(os.path.join(d, sub, 'domain_totals.tsv'), 'w').write('run\tkind\tdomain\tfragments\toverlap_bp\n' + ''.join(domt[sub]))
    with open(os.path.join(d, 'runinfo.tsv'), 'w') as fh:
        fh.writelines('\t'.join(r) + '\n' for r in runinfo)
    with open(os.path.join(d, 'chem.tsv'), 'w') as fh:
        w = csv.DictWriter(fh, fieldnames=list(chem_rows[0]), delimiter='\t'); w.writeheader(); w.writerows(chem_rows)


def run_cli(d, only, boot=49, out='res.json'):
    o = os.path.join(d, out)
    r = subprocess.run([sys.executable, os.path.join(HERE, 'p6_saanich_score.py'), '--reduced', os.path.join(d, 'red'),
                        '--reduced-mq20', os.path.join(d, 'red20'), '--runinfo', os.path.join(d, 'runinfo.tsv'),
                        '--chem', os.path.join(d, 'chem.tsv'), '--out', o, '--boot', str(boot), '--only', only],
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stderr[-2000:]
    return json.load(open(o))


def main():
    ok = 0
    # 1. aggregation rule (P6-A1 §3)
    A = sc.aggregate_bands
    assert A(['against'] * 36) == 'Against'
    assert A(['equivalent'] * 36) == 'Equivalent'
    assert A(['inconclusive'] * 36) == 'Inconclusive (insufficient precision across the tested grid)'
    assert A(['against'] * 35 + ['inconclusive']) == 'Inconclusive (assumption-sensitive)'
    assert A(['supported+power_allocation'] * 36).startswith('Supported (allocation follows power')
    assert A(['supported+power_allocation'] * 35 + ['supported(incremental_energy_weighting_unresolved)']) \
        == 'Supported (power allocation not shown in all 36)'
    ok += 1
    with tempfile.TemporaryDirectory() as d:
        write_dataset(d)
        r = run_cli(d, 'primary,S-TSmeas,S-SUP05,S-K x2,S-eps 0.001,S-domain,S-mq20,secondary-LOYO,S-sharedKO,S-euk-low,S-euk-high')
        V = r['variants']
        # 2. primary: gate met, 36 scenarios, verdict aggregated from them
        p = V['primary']
        assert p['gate']['gate_met'] and len(p['scenarios']) == 36 and p['gate']['blocks'] == 8, p['gate']
        assert r['verdict'] == sc.aggregate_bands([s['result']['verdict'] for s in p['scenarios']])
        assert sum(p['band_counts'].values()) == 36
        ok += 1
        # 3. S-TSmeas drops the climatology event; S-SUP05 adds the SOX_NO3 row
        assert V['S-TSmeas']['gate']['events_total'] == p['gate']['events_total'] - 1
        n_rows = len(fx.panel_rows(tp.ROWS))
        assert len(V['S-SUP05']['scenarios'][0]['result']['S']) == 4
        ok += 1
        # 4. sensitivities change the inputs: S-K and S-eps central estimates differ from primary
        for k in ('S-K x2', 'S-eps 0.001', 'S-mq20'):
            assert V[k]['central']['Delta']['est'] != p['central']['Delta']['est'], k
        L = V['secondary-LOYO']
        assert L['gate']['blocks'] == 3 and not L['gate']['gate_met'] and L['descriptive']
        assert all(x['result'] is not None for x in L['scenarios']) and 'central' in L and 'aggregate' not in L
        # descriptive: no verdict, no interval, no band anywhere (cohort §4; codex-plexi)
        for k in ('secondary-LOYO', 'S-euk-low', 'S-euk-high'):
            v = V[k]
            assert 'band_counts' not in v and 'aggregate' not in v and 'verdict' not in json.dumps(v), k
            assert 'lo95' not in json.dumps(v) and set(v['central']['Delta']) == {'per_block', 'point'}, k
        assert set(L['central']['Delta']['per_block']) == {'2010', '2011', '2012'}
        assert V['S-sharedKO']['shared_kos_dropped'] and V['S-sharedKO']['central'] is not None
        st = r['threat5_euk_strata']
        assert len(st['low']) + len(st['high']) == p['gate']['events_total'] and st['low'] and st['high']
        for k in ('S-euk-low', 'S-euk-high'):
            assert V[k]['descriptive'] and 'aggregate' not in V[k]
        assert r['threat1_O2_nondetect']['n'] == 16 and r['threat1_O2_nondetect']['of'] == 24
        ok += 1
        # 5. domain shares: pooled per event, both denominators, euk present for the EUK CDS
        ds = r['domain_shares']['primary_counts']
        e0 = ds['100_10']['RNA']
        assert abs(sum(e0['share_of_assigned'].values()) - 1.0) < 1e-12
        assert e0['retained'] == e0['assigned'] + 14            # fate_total = assigned + 7, two RNA runs
        assert 'euk' in e0['share_of_assigned']
        ok += 1
        # 6. determinism
        r2 = run_cli(d, 'primary', out='res2.json')
        assert r2['variants']['primary']['central'] == p['central']
        ok += 1
        # 7. in-process: overrides are restored; S-SUP05 panel has one more row and remaps SOX_AER
        before = (fx.panel_rows, fx.make_classifier, fx.EPS_OBS, bv.parse_monod_spec)
        with sc.sup05(tp.ROWS):
            assert len(fx.panel_rows(tp.ROWS)) == n_rows + 1
            cls = fx.make_classifier(tp.ROWS, fx.panel_rows(tp.ROWS))
            sox_ko = [r for r in tp.ROWS if r['pathway_id'] == 'SOX_AER'][0]['unambiguous_kos'].split(',')[0]
            assert cls(sox_ko, {sox_ko, 'K02567', 'K02568'}) == 'SOX_NO3'              # complete napAB
            assert cls(sox_ko, {sox_ko, 'K00370', 'K00371', 'K00374'}) == 'SOX_NO3'    # complete narGHI
            assert cls(sox_ko, {sox_ko, 'K02567'}) == 'SOX_AER'                        # napA alone
            assert cls(sox_ko, {sox_ko, 'K00370'}) == 'SOX_AER'                        # lone narG / nxrA
            assert cls(sox_ko, {sox_ko}) == 'SOX_AER'
            # codex repro: dsrA/sat on a MAG with sqr + complete narGHI stay SOX_AER (not SOX_NO3 markers)
            for k in ('K11180', 'K00394'):
                assert cls(k, {k, 'K17218', 'K00370', 'K00371', 'K00374'}) != 'SOX_NO3', k
            # agy: complete narGHI on an anammox (hzsABC) MAG is not the SNR guild
            hzs = [r for r in tp.ROWS if r['pathway_id'] == 'AMX_HZS'][0]['unambiguous_kos'].split(',')
            assert cls(sox_ko, {sox_ko, 'K00370', 'K00371', 'K00374', *hzs}) == 'SOX_AER'
        # S-sharedKO: a shared KO on a binned MAG is classified normally, and dropped under the override
        mag = {'K00370', 'K00371', 'K00374'}
        assert fx.make_classifier(tp.ROWS, fx.panel_rows(tp.ROWS))('K00370', mag) is not None
        with sc.drop_shared_kos(tp.ROWS) as h:
            c2 = fx.make_classifier(tp.ROWS, fx.panel_rows(tp.ROWS))
            assert 'K00370' in h['shared'] and c2('K00370', mag) is None
            assert c2('K02567', mag) is not None                       # napA is not shared
            assert cls(sox_ko, None) == 'SOX_AER'                    # unbinned: unchanged
        with sc.k_scale(2.0):
            spec = [r for r in tp.ROWS if r['monod_substrates_uM']][0]['monod_substrates_uM']
            assert bv.parse_monod_spec(spec)[0][1] == 2.0 * before[3](spec)[0][1]
        with sc.override(fx, 'EPS_OBS', 1e-3):
            assert fx.EPS_OBS == 1e-3
        assert (fx.panel_rows, fx.make_classifier, fx.EPS_OBS, bv.parse_monod_spec) == before
        ok += 1
    # 7c. describe() with identical fold contrasts: point estimates, no bootstrap, no failure
    class _Co: pass
    co = _Co(); rs = np.random.default_rng(3)
    co.block = np.repeat(np.arange(3), 4); co.C = 3; co.block_labels = ['2010', '2011', '2012']
    co.n = np.tile(rs.integers(0, 50, size=(1, 11)), (12, 1)).astype(float)
    co.P = np.full((4, 12, 11), 1.0 / 11)
    dsc = sc.describe(co)
    assert all(abs(dsc[k]['point']) < 1e-12 for k in sc.CONTRASTS) and 'verdict' not in dsc
    # 7b. integrity: a run with KO winners but no totals.tsv row is rejected (codex-plexi)
    with tempfile.TemporaryDirectory() as d:
        write_dataset(d, n_events=3)
        t = os.path.join(d, 'red', 'totals.tsv'); L = open(t).read().split('\n')
        open(t, 'w').write('\n'.join([L[0]] + [x for x in L[1:] if not x.startswith('RA0\t')]))
        try:
            sc.load_reduced(os.path.join(d, 'red'), 'primary'); raise AssertionError('missing totals accepted')
        except ValueError as ex:
            assert 'without a totals.tsv row' in str(ex)
    # 8. gate failure path: too few events -> not identifiable, nothing else scored
    with tempfile.TemporaryDirectory() as d:
        write_dataset(d, n_events=9)
        r = run_cli(d, '')
        assert r['verdict'].startswith('not identifiable'), r['verdict']
        assert r['variants'] == {} and not r['primary_gate']['gate_met']          # nothing scored
        r = run_cli(d, 'S-domain,secondary-LOYO', out='only.json')                 # --only cannot bypass
        assert r['variants'] == {} and r['verdict'].startswith('not identifiable')
        ok += 1
    print(f'OK {ok}/8')


if __name__ == '__main__':
    main()
