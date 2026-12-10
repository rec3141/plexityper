"""P6-A1 Saanich scoring: reduced counts + chemistry -> gate -> 36-scenario verdict and sensitivities.

Protocols: P6 (frozen), P6-A1 cohort §1-§4, run spec §2.6 (domain masks) and §3.
Frozen code reused unchanged: p6_field_extract.build_events, p6_scorer.Cohort/analyse/verdict.
Sensitivities are applied by temporary, restored overrides of module globals (contextlib), never
by editing frozen code.

Order (P6 frozen gate rule):
 1. Primary events (mask primary, primary counts). Cohort.gate() is checked to be identical in all
    36 scenarios (counts and O2 do not depend on the carbonate/DOC assumptions). If the gate is not
    met: verdict 'not identifiable on local data'; nothing is scored.
 2. Primary: all 36 scenarios, analyse(B=9999, rng seed 20261120 per analysis), and the
    P6-A1 §3 aggregation rule (aggregate_bands).
 3. Sensitivities (no verdict; band counts over the 36 scenarios plus the central-scenario
    estimates): S-domain, S-mq20, S-SO4 (0.5), S-SO4-diag (1.0), S-O2sulf, S-TSmeas, S-K x2,
    S-K x0.5 (every Monod K AND Ki_O2 scaled: 'all K values', frozen threat 4), S-eps 1e-5,
    S-eps 1e-3, S-SUP05 (frozen SOX_NO3 markers only; complete napAB or narGHI on the MAG),
    S-sharedKO (frozen threat 3), and the descriptive analyses: secondary leave-one-year-out and the
    euk-share strata (frozen threat 5; median split). Also reported: the share of events with O2 at
    nondetect (threat 1) and per-event domain shares. S-prov and S-strict: not estimable (strict
    roster 0; all events provenance-flagged).
"""
import argparse
import contextlib
import copy
import csv
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np
import build_and_verify_p6_table as bv
import p6_field_extract as fx
import p6_saanich_loader as ld
import p6_scorer as ps

SEED = 20261120
B_FROZEN = 9999
NAPAB = {'K02567', 'K02568'}                 # napA, napB
NARGHI = {'K00370', 'K00371', 'K00374'}      # narG, narH, narI


# ----------------------------------------------------------------------------- inputs
def load_reduced(d, mode):
    """cds (KO-bearing, mask `mode`), run_counts {run: {'kind', 'counts'}}, totals {run: dict}."""
    cds, _ = ld.load_cds_table(os.path.join(d, 'cds_ko.tsv'), mode, ko_only=True)
    rc = {}
    with open(os.path.join(d, 'counts.tsv')) as fh:
        for r in csv.DictReader(fh, delimiter='\t'):
            if r['cds_id'] not in cds:
                raise ValueError(f'reduced count for unknown CDS {r["cds_id"]}')
            e = rc.setdefault(r['run'], {'kind': r['kind'], 'counts': {}})
            if e['kind'] != r['kind']:
                raise ValueError(f'run {r["run"]} has two kinds')
            e['counts'][r['cds_id']] = (int(r['fragments']), int(r['overlap_bp']))
    tot = {}
    for r in csv.DictReader(open(os.path.join(d, 'totals.tsv')), delimiter='\t'):
        if r['run'] in tot:
            raise ValueError(f'duplicate run in totals.tsv: {r["run"]}')
        tot[r['run']] = r
    # totals.tsv is the authoritative run list: every counted run needs its denominator row
    # (codex-plexi), and runs with zero KO-bearing winners still exist
    if set(rc) - set(tot):
        raise ValueError(f'runs in counts.tsv without a totals.tsv row: {sorted(set(rc) - set(tot))[:5]}')
    for run, r in tot.items():
        e = rc.setdefault(run, {'kind': r['kind'], 'counts': {}})
        if e['kind'] != r['kind']:
            raise ValueError(f'run {run}: kind differs between counts and totals')
    return cds, rc, tot


def load_run_event(runinfo, events):
    """roster_runinfo rows (biosample, kind, cruise, depth, run, ...) -> {run: 'cruise_depth'};
    only runs whose event is in the retained chemistry roster."""
    out = {}
    for r in csv.DictReader(open(runinfo), delimiter='\t'):
        ev = f'{r["cruise"]}_{r["depth"]}'
        if ev in events:
            if r['run'] in out:
                raise ValueError(f'duplicate run {r["run"]}')
            out[r['run']] = ev
    return out


def load_chem(path):
    chem, meta = {}, {}
    for r in csv.DictReader(open(path), delimiter='\t'):
        raw = dict(depth=float(r['depth']), O2=float(r['O2']), NO3=float(r['NO3']), NO2=float(r['NO2']),
                   NH4=float(r['NH4']), H2S=float(r['H2S']), CH4_nM=float(r['CH4_nM']), N2O_nM=float(r['N2O_nM']))
        ctd = dict(T_C=float(r['T_C']), S=float(r['S']), sigma_theta=float(r['sigma_theta']))
        chem[r['event']] = (raw, ctd, r['cruise'])
        meta[r['event']] = dict(ctd_source=r['ctd_source'], year=r['date'][:4], regime=r['regime'])
    return chem, meta


def domain_shares(d, run_event):
    """Per event and kind: fragments pooled over the event's runs, by CDS domain, before KO filtering
    (P6 l. 89-90 and l. 280; runspec §3). Two labelled shares per domain:
      share_of_assigned = domain winners / all-CDS winners
      share_of_retained = domain winners / fate_total (all fragments the counter saw: for RNA, the
                          rRNA-free pairs; ties, none and dropped carry no domain)."""
    tot, dom = {}, {}
    for r in csv.DictReader(open(os.path.join(d, 'totals.tsv')), delimiter='\t'):
        if r['run'] not in run_event:
            continue
        k = (run_event[r['run']], r['kind'])
        t = tot.setdefault(k, [0, 0]); t[0] += int(r['all_fragments']); t[1] += int(r['fate_total'])
    for r in csv.DictReader(open(os.path.join(d, 'domain_totals.tsv')), delimiter='\t'):
        if r['run'] not in run_event:
            continue
        k = (run_event[r['run']], r['kind'])
        dom.setdefault(k, {}).setdefault(r['domain'], 0)
        dom[k][r['domain']] += int(r['fragments'])
    out = {}
    for (ev, kind), (assigned, retained) in sorted(tot.items()):
        dd = dom.get((ev, kind), {})
        if sum(dd.values()) != assigned:
            raise ValueError(f'{ev} {kind}: domain totals {sum(dd.values())} != assigned {assigned}')
        out.setdefault(ev, {})[kind] = {
            'assigned': assigned, 'retained': retained,
            'share_of_assigned': {k: v / assigned if assigned else None for k, v in sorted(dd.items())},
            'share_of_retained': {k: v / retained if retained else None for k, v in sorted(dd.items())}}
    return out


# ----------------------------------------------------------------------------- overrides
@contextlib.contextmanager
def override(obj, name, value):
    old = getattr(obj, name)
    setattr(obj, name, value)
    try:
        yield
    finally:
        setattr(obj, name, old)


@contextlib.contextmanager
def k_scale(f):
    """S-K: every Monod K (parse_monod_spec) and every Ki_O2 multiplied by f."""
    orig = bv.parse_monod_spec
    with override(bv, 'parse_monod_spec', lambda spec: [(s, k * f) for s, k in orig(spec)]):
        yield


def rows_k_scaled(rows, f):
    out = copy.deepcopy(rows)
    for r in out:
        if r.get('o2_inhibited') == 'true':
            r['Ki_O2_uM'] = repr(float(r['Ki_O2_uM']) * f)
    return out


@contextlib.contextmanager
def sup05(all_rows):
    """S-SUP05 (frozen table row SOX_NO3, sensitivity_only): SOX_AER CDSs on MAGs that also carry
    napAB/narGHI are reassigned to SOX_NO3; the panel gains that row."""
    sox = [r for r in all_rows if r['pathway_id'] == 'SOX_NO3']
    assert len(sox) == 1
    orig_panel, orig_cls = fx.panel_rows, fx.make_classifier

    def panel(rows):
        return orig_panel(rows) + sox

    # Targets: only the 13 KOs of the frozen SOX_NO3 row (sqr/fccAB/sox/sHdr). Oxidative dsrAB/aprAB
    # stay SOX_AER: they are not in that row (codex-plexi; agy-plexi proposed moving them).
    targets = set(sox[0]['clade_or_synteny_kos'].split(','))

    def make_cls(rows, prows):
        base = orig_cls(rows, [p for p in prows if p['pathway_id'] != 'SOX_NO3'])

        def classify(ko, kset):
            pid = base(ko, kset)
            if pid == 'SOX_AER' and ko in targets and kset is not None and snr_guild(kset, base):
                return 'SOX_NO3'
            return pid
        return classify
    with override(fx, 'panel_rows', panel), override(fx, 'make_classifier', make_cls):
        yield


def snr_guild(kset, classify):
    """Frozen SOX_NO3 rule: the MAG 'also encodes napAB or narGHI'. Two checks (reviews of
    fb392626711c): the set is complete (a lone shared narG/nxrA KO is not evidence; codex-plexi),
    and its members are classified DEN_NAR on that MAG by the frozen classifier, so narGH on an
    anammox (hzs+) or nitrite-oxidiser MAG does not count (agy-plexi)."""
    for need in (NAPAB, NARGHI):
        if need <= kset and all(classify(k, kset) == 'DEN_NAR' for k in need):
            return True
    return False


@contextlib.contextmanager
def drop_shared_kos(all_rows):
    """Frozen threat 3: drop KOs listed in two or more active panel rows (unambiguous_kos or
    clade_or_synteny_kos). Those KOs are classified as None in every context."""
    orig_cls = fx.make_classifier
    holder = {}

    def make_cls(rows, prows):
        seen = {}
        for r in prows:
            for col in ('unambiguous_kos', 'clade_or_synteny_kos'):
                if r[col] != 'NONE':
                    for k in r[col].split(','):
                        seen.setdefault(k, set()).add(r['pathway_id'])
        shared = {k for k, p in seen.items() if len(p) > 1}
        holder['shared'] = sorted(shared)
        base = orig_cls(rows, prows)
        return lambda ko, kset: None if ko in shared else base(ko, kset)
    with override(fx, 'make_classifier', make_cls):
        yield holder


# ----------------------------------------------------------------------------- scoring
def band(verdict):
    return verdict.split('+')[0].split('(')[0]


def aggregate_bands(verdicts):
    """P6-A1 §3 rule over the 36 scenario verdicts."""
    bands = [band(v) for v in verdicts]
    if len(set(bands)) == 1 and bands[0] in ('supported', 'equivalent', 'against'):
        if bands[0] == 'supported':
            power = all(v == 'supported+power_allocation' for v in verdicts)
            return 'Supported' + (' (allocation follows power in all 36)' if power
                                  else ' (power allocation not shown in all 36)')
        return bands[0].capitalize()
    if all(b == 'inconclusive' for b in bands):
        return 'Inconclusive (insufficient precision across the tested grid)'
    return 'Inconclusive (assumption-sensitive)'


def build_all(cds, rc, run_event, chem, rows, sp, blocks_of, sulfide_so4=0.0, drop_events=()):
    """Events and Cohort for all 36 scenarios; the gate must be identical across them."""
    keep_ev = {e: v for e, v in chem.items() if e not in drop_events}
    re_ = {r: e for r, e in run_event.items() if e in keep_ev}
    rc_ = {r: v for r, v in rc.items() if r in re_}
    built, gates = [], set()
    for scen in fx.scenario_grid():
        evs = fx.build_events(cds, rc_, re_, keep_ev, scen, rows, sp, sulfide_so4=sulfide_so4,
                              expected_runs=set(re_))
        co = ps.Cohort(evs, [blocks_of(e['sample_id']) for e in evs])
        g = co.gate(); gates.add(json.dumps(g, sort_keys=True))
        built.append((scen, evs, co, g))
    if len(gates) != 1:
        raise RuntimeError('gate differs across scenarios')
    return built, json.loads(gates.pop())


CONTRASTS = {'Delta': ('M_power', 'M_capK'), 'Delta_gate': ('M_capKT', 'M_capK'),
             'Delta_weight': ('M_power', 'M_capKT'), 'capK_minus_cap': ('M_capK', 'M_cap')}


def describe(co):
    """Descriptive analyses (secondary LOYO, euk strata; cohort §4: no verdict). Frozen held-out
    scores and block means only: no bootstrap, no interval, no verdict, no band (codex-plexi).
    Returns labelled per-block fold means per model and per contrast, and equal-block point means."""
    S, phis = ps.heldout_scores(co.n, co.P, co.block, co.C)
    bm = {m: ps.block_means(S[i], co.block, co.C) for i, m in enumerate(ps.MODELS)}
    lab = list(co.block_labels)
    out = {'blocks': lab, 'phi_folds': [float(x) for x in phis],
           'block_means': {m: dict(zip(lab, map(float, bm[m]))) for m in ps.MODELS}}
    for k, (a_, b_) in CONTRASTS.items():
        d = bm[a_] - bm[b_]
        out[k] = {'per_block': dict(zip(lab, map(float, d))), 'point': float(d.mean())}
    return out


def run_variant(name, cds, rc, run_event, chem, rows, sp, blocks_of, B, sulfide_so4=0.0, drop_events=(),
                descriptive=False):
    """Score all 36 scenarios for one variant. blocks_of(event) -> block label.
    The variant's own gate is computed for every scenario BEFORE any analyse(). descriptive=True
    (secondary LOYO, euk strata): estimates are computed even if this cohort's own gate is not met
    (e.g. 3 year blocks < 6); there is no band aggregation or verdict, and >= 2 blocks are required."""
    built, gate = build_all(cds, rc, run_event, chem, rows, sp, blocks_of, sulfide_so4, drop_events)
    out = {'name': name, 'scenarios': [], 'gate': gate, 'descriptive': descriptive}
    score = gate['gate_met'] or (descriptive and gate['blocks'] >= 2)
    for scen, evs, co, g in built:
        if not score:
            res = None
        elif descriptive:
            res = describe(co)
        else:
            res = ps.analyse(co.n, co.P, co.block, co.C, B, np.random.default_rng(SEED))
        out['scenarios'].append(dict(scenario=scen, gate=g, result=res,
                                     n_panel=[(e['sample_id'], e['N_panel']) for e in evs]))
    if score and descriptive:
        c = [s for s in out['scenarios'] if s['scenario'] == fx.CENTRAL][0]['result']
        out['central'] = c
    elif score:
        verdicts = [s['result']['verdict'] for s in out['scenarios']]
        out['band_counts'] = {b: sum(band(v) == b for v in verdicts) for b in ('supported', 'equivalent', 'against', 'inconclusive')}
        out['aggregate'] = aggregate_bands(verdicts)
        c = [s for s in out['scenarios'] if s['scenario'] == fx.CENTRAL][0]['result']
        out['central'] = {k: c[k] for k in ('Delta', 'Delta_gate', 'Delta_weight', 'capK_minus_cap', 'verdict')}
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--reduced', required=True, help='reduced/primary dir')
    ap.add_argument('--reduced-mq20', required=True)
    ap.add_argument('--runinfo', required=True)
    ap.add_argument('--chem', required=True)
    ap.add_argument('--out', required=True)
    ap.add_argument('--boot', type=int, default=B_FROZEN)
    ap.add_argument('--only', default='', help='comma list of variants (tests)')
    a = ap.parse_args()
    rows = ps.load_table()          # SHA-verified frozen table (agy-plexi)
    sp = bv.load_obigt_species()
    chem, meta = load_chem(a.chem)
    run_event = load_run_event(a.runinfo, set(chem))
    cruise = lambda e: chem[e][2]
    year = lambda e: meta[e]['year']
    want = set(a.only.split(',')) if a.only else None
    res = {'protocol': 'P6-A1', 'boot': a.boot, 'seed': SEED, 'variants': {},
           'not_estimable': {'S-prov': 'strict roster 0: all events provenance-flagged',
                             'S-strict': 'strict roster 0'}}

    def go(name, mode='primary', red=None, **kw):
        if want and name not in want:
            return
        cds, rc, _ = load_reduced(red or a.reduced, mode)
        res['variants'][name] = run_variant(name, cds, rc, run_event, chem, kw.pop('rows', rows), sp,
                                            kw.pop('blocks', cruise), a.boot, **kw)

    for d in (a.reduced, a.reduced_mq20):     # both variants must hold every roster run (codex-plexi)
        _, _, tot = load_reduced(d, 'primary')
        if set(tot) != set(run_event):
            raise ValueError(f'{d}: totals runs != roster runs: missing {sorted(set(run_event) - set(tot))[:5]}, '
                             f'extra {sorted(set(tot) - set(run_event))[:5]}')
    shares = domain_shares(a.reduced, run_event)
    res['domain_shares'] = {'primary_counts': shares, 'mq20_counts': domain_shares(a.reduced_mq20, run_event)}
    o2_nd = sorted(e for e, (raw, _, _) in chem.items() if raw['O2'] == 0)
    res['threat1_O2_nondetect'] = {'events': o2_nd, 'n': len(o2_nd), 'of': len(chem)}
    # The primary gate is computed for all 36 scenarios BEFORE any analyse, and required for every
    # variant, including --only runs (codex-plexi review).
    cds0, rc0, _ = load_reduced(a.reduced, 'primary')
    _, pgate = build_all(cds0, rc0, run_event, chem, rows, sp, cruise)
    res['primary_gate'] = pgate
    if not pgate['gate_met']:
        res['verdict'] = 'not identifiable on local data (gate not met)'
    else:
        go('primary')
        if 'primary' in res['variants']:
            res['verdict'] = res['variants']['primary']['aggregate']
        go('S-domain', mode='S-domain')
        go('S-mq20', red=a.reduced_mq20)
        go('S-SO4', sulfide_so4=0.5)
        go('S-SO4-diag', sulfide_so4=1.0)
        o2s = {e: v for e, v in chem.items()}
        o2_events = [e for e, (raw, _, _) in chem.items() if raw['H2S'] > 0 and raw['N2O_nM'] == 0 and raw['O2'] > 0]
        for e in o2_events:
            raw, ctd, blk = chem[e]; raw2 = dict(raw, O2=0.0); o2s[e] = (raw2, ctd, blk)
        if not want or 'S-O2sulf' in want:
            cds, rc, _ = load_reduced(a.reduced, 'primary')
            res['variants']['S-O2sulf'] = run_variant('S-O2sulf', cds, rc, run_event, o2s, rows, sp, cruise, a.boot)
            res['variants']['S-O2sulf']['events_set_to_half_DL'] = o2_events
        go('S-TSmeas', drop_events=tuple(e for e in chem if meta[e]['ctd_source'].startswith('climatology')))
        for f in (2.0, 0.5):
            with k_scale(f):
                go(f'S-K x{f:g}', rows=rows_k_scaled(rows, f))
        for eps in (1e-5, 1e-3):
            with override(fx, 'EPS_OBS', eps):
                go(f'S-eps {eps:g}')
        with sup05(rows):
            go('S-SUP05')
        with drop_shared_kos(rows) as h:
            go('S-sharedKO')
        if 'S-sharedKO' in res['variants']:
            res['variants']['S-sharedKO']['shared_kos_dropped'] = h.get('shared')
        go('secondary-LOYO', blocks=year, descriptive=True)
        # frozen threat 5: stratify by the eukaryotic share. Pre-specified here: RNA euk share of
        # assigned fragments (primary counts), split at the median (ties go to 'low'); each stratum
        # is scored descriptively with leave-one-cruise-out over the cruises it contains.
        es = {e: shares[e]['RNA']['share_of_assigned'].get('euk', 0.0) for e in chem if e in shares and 'RNA' in shares[e]}
        med = float(np.median(list(es.values())))
        low = {e for e, v in es.items() if v <= med}
        res['threat5_euk_strata'] = {'median_euk_share_of_assigned': med, 'low': sorted(low),
                                     'high': sorted(set(es) - low)}
        go('S-euk-low', drop_events=tuple(e for e in chem if e not in low), descriptive=True)
        go('S-euk-high', drop_events=tuple(e for e in chem if e in low), descriptive=True)
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    with open(a.out + '.tmp', 'w') as fh:
        json.dump(res, fh, indent=1, sort_keys=True, default=float)
    os.replace(a.out + '.tmp', a.out)
    print(json.dumps({k: (v.get('aggregate'), v.get('band_counts'), v['gate']['gate_met'], v.get('descriptive'))
                      for k, v in res['variants'].items()}, indent=1))
    print('VERDICT:', res.get('verdict'))


if __name__ == '__main__':
    main()
