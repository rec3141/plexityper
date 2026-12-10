"""P6-A1 Saanich chemistry supply per event (protocols/P6-A1-saanich-cohort.md §2), built from
metadata and chemistry only, before any count is read.

Inputs (read with python3 -I; Dryad files use bare CR line endings; the CTD file has a preamble):
  proxy_roster.tsv (3813b8e4f982): events = rows with proxy_eligible True (cruise, depth)
  Saanich_TimeSeries_Chemical_DATA.csv: one row per (Cruise, Depth)
  Saanich_TimeSeries_CTD_DATA.csv: casts by Cruise and Pressure (dbar)
Rules (cohort spec §2):
  analytes: O2 = CTD_O2; NO3; NO2 = Mean_NO2; NH4 = Mean_NH4 (TAN); H2S = Mean_H2S;
            CH4_nM = Mean_CH4; N2O_nM = Mean_N2O (nM; converted to uM in build_chem).
            NAN = missing -> the event is not complete-case and is excluded. A value of 0 is kept as
            a nondetect (build_chem applies 1/2 DL).
  T, S, sigma_theta: the CTD row of the same cruise at the pressure nearest the sample depth, within
            +/-2 dbar ('cast'). Ties: the shallower pressure.
     exception: cruise 54 at 200 m uses the 197 dbar row (the CTD stops at 197 dbar): 'cast_197dbar'.
     cruise 42 (no CTD): for each other-year S3 cast in the same calendar month, take its nearest row
            within +/-2 dbar; T, S, sigma_theta = the medians over those casts ('climatology_month').
            If there are none, use the nearest calendar month with a match (circular distance; a tie
            goes to the earlier month, and the tie is flagged): 'climatology_nearest_month'. If still
            none, the event is excluded.
  regime: oxic if CTD_O2 >= 10 uM.
  Cross-checks against the roster: chem_complete and ctd_o2 must agree.
Output: TSV, one row per retained event, plus a summary on stdout. Exits nonzero on any mismatch.
"""
import csv
import io
import statistics
import sys

ANALYTES = {'O2': 'CTD_O2', 'NO3': 'NO3', 'NO2': 'Mean_NO2', 'NH4': 'Mean_NH4', 'H2S': 'Mean_H2S',
            'CH4_nM': 'Mean_CH4', 'N2O_nM': 'Mean_N2O'}
OXIC_UM = 10.0


def die(msg):
    sys.exit(f'[ERROR] {msg}')


def read_cr_csv(path, header_first=None):
    lines = open(path, newline='').read().replace('\r\n', '\n').replace('\r', '\n').split('\n')
    if header_first:
        i = next((k for k, l in enumerate(lines) if l.startswith(header_first)), None)
        if i is None:
            die(f'{path}: header starting {header_first!r} not found')
        lines = lines[i:]
    rd = csv.DictReader(io.StringIO('\n'.join(l for l in lines if l.strip(',').strip())))
    rd.fieldnames = [f.strip() for f in rd.fieldnames]
    return list(rd)


def fnum(v):
    """'' / NAN / NA -> None (missing). 'ND' is ambiguous in these files (no README definition):
    it raises rather than being read as zero or as missing."""
    v = (v or '').strip()
    if v == '' or v.upper() in ('NAN', 'NA'):
        return None
    if v.upper() == 'ND':
        raise ValueError('ND')
    return float(v)


def nearest(rows, depth, tol=2.0):
    """Nearest-pressure CTD row within tol; a tie goes to the shallower pressure."""
    c = [(abs(fnum(r['Pressure']) - depth), fnum(r['Pressure']), r) for r in rows
         if fnum(r['Pressure']) is not None and abs(fnum(r['Pressure']) - depth) <= tol]
    if not c:
        return None
    c.sort(key=lambda t: (t[0], t[1]))
    return c[0][2]


def tsr(r):
    vals = (fnum(r['Temperature']), fnum(r['Salinity']), fnum(r['Density']))
    return None if any(v is None for v in vals) else vals


def main():
    roster_p, chem_p, ctd_p, out_p = sys.argv[1:5]
    roster = list(csv.DictReader(open(roster_p), delimiter='\t'))
    events = [(int(r['cruise']), int(r['depth']), r) for r in roster if r['proxy_eligible'] == 'True']
    chem = read_cr_csv(chem_p)
    ctd = read_cr_csv(ctd_p, header_first='Longitude,Latitude,Cruise,Date,Pressure')
    for need in ('Cruise', 'Date', 'Pressure', 'Temperature', 'Salinity', 'Density'):
        if need not in ctd[0]:
            die(f'CTD column {need} missing: {list(ctd[0])[:8]}')
    chem_by = {}
    for r in chem:
        k = (int(float(r['Cruise'])), int(float(r['Depth'])))
        if k in chem_by:
            die(f'duplicate Chemical row {k}')
        chem_by[k] = r
    casts, skipped = {}, []
    for r in ctd:
        try:
            p = fnum(r['Pressure'])
        except ValueError:
            p = None
        if p is None:                       # placeholder rows (Pressure 'ND': cruises 41, 42)
            skipped.append(r['Cruise']); continue
        casts.setdefault(int(float(r['Cruise'])), []).append(r)
    print(f'CTD rows skipped for non-numeric Pressure: {len(skipped)} (cruises {sorted(set(skipped))})')
    # one CTD cruise (44) carries a truncated date '2010-4-': parse year and month by '-' split
    ym = lambda d: (int(d.split('-')[0]), int(d.split('-')[1]))
    for c, rs in casts.items():
        if len({r['Date'] for r in rs}) != 1:
            die(f'CTD cruise {c} has several dates')
    cast_year = {c: ym(rs[0]['Date'])[0] for c, rs in casts.items()}
    cast_month = {c: ym(rs[0]['Date'])[1] for c, rs in casts.items()}

    out, excluded, problems = [], [], []
    for cruise, depth, rr in events:
        ev = f'{cruise}_{depth}'
        cr = chem_by.get((cruise, depth))
        if cr is None:
            problems.append(f'{ev}: no Chemical row'); continue
        try:
            raw = {k: fnum(cr[c]) for k, c in ANALYTES.items()}
        except ValueError:
            problems.append(f'{ev}: ambiguous ND in a retained analyte'); continue
        complete = all(v is not None for v in raw.values())
        if str(complete) != rr['chem_complete']:
            problems.append(f'{ev}: complete-case {complete} != roster chem_complete {rr["chem_complete"]}')
        if not complete:
            excluded.append((ev, 'chemistry incomplete')); continue
        if abs(raw['O2'] - float(rr['ctd_o2'])) > 1e-6:
            problems.append(f'{ev}: CTD_O2 {raw["O2"]} != roster ctd_o2 {rr["ctd_o2"]}')
        date = cr['Date']
        flag, src, p_used = '', None, ''
        if cruise in casts and not (cruise == 54 and depth == 200):
            row = nearest(casts[cruise], depth)
            if row is None or tsr(row) is None:
                excluded.append((ev, 'no CTD row within 2 dbar')); continue
            T, S, sig = tsr(row); src = 'cast'; p_used = row['Pressure']
        elif cruise == 54 and depth == 200:
            rows197 = [r for r in casts.get(54, []) if fnum(r['Pressure']) == 197.0]
            pmax = max(fnum(r['Pressure']) for r in casts.get(54, [])) if casts.get(54) else None
            if not rows197 or pmax != 197.0 or tsr(rows197[0]) is None:
                problems.append(f'{ev}: documented 197 dbar exception not reproducible (max P {pmax})'); continue
            T, S, sig = tsr(rows197[0]); src = 'cast_197dbar'; p_used = '197'; flag = 'CTD ends at 197 dbar'
        elif cruise != 42:
            # the climatology fallback is the documented cruise-42 exception only (codex 256872612965564416)
            excluded.append((ev, 'no CTD cast (climatology is reserved for cruise 42)')); continue
        else:
            year, month = ym(date)
            def clim(m):
                vals = []
                for c, rs in casts.items():
                    if cast_month[c] == m and cast_year[c] != year:
                        r = nearest(rs, depth)
                        if r is not None and tsr(r) is not None:
                            vals.append(tsr(r))
                return vals
            vals = clim(month); src = 'climatology_month'; used_m = month
            if not vals:
                for dist in range(1, 7):
                    cand = sorted({(month - 1 - dist) % 12 + 1, (month - 1 + dist) % 12 + 1})
                    hits = [(m, clim(m)) for m in cand]
                    hits = [h for h in hits if h[1]]
                    if hits:
                        used_m, vals = hits[0]
                        src = 'climatology_nearest_month'
                        if len(hits) > 1:
                            flag = f'nearest-month tie {[h[0] for h in hits]} -> {used_m}; '
                        break
            if not vals:
                excluded.append((ev, 'no CTD climatology')); continue
            T = statistics.median(v[0] for v in vals); S = statistics.median(v[1] for v in vals)
            sig = statistics.median(v[2] for v in vals)
            p_used = f'month {used_m}, {len(vals)} casts'
            flag += 'no CTD for this cruise; climatology'
        out.append(dict(event=ev, cruise=cruise, depth=depth, date=date, **raw, T_C=T, S=S, sigma_theta=sig,
                        ctd_source=src, ctd_pressure=p_used, regime='oxic' if raw['O2'] >= OXIC_UM else 'suboxic_anoxic',
                        flag=flag))
    if problems:
        for p in problems:
            print('[ERROR]', p)
        sys.exit(1)
    cols = ['event', 'cruise', 'depth', 'date'] + list(ANALYTES) + ['T_C', 'S', 'sigma_theta', 'ctd_source',
                                                                   'ctd_pressure', 'regime', 'flag']
    with open(out_p, 'w') as fh:
        fh.write('\t'.join(cols) + '\n')
        for o in out:
            fh.write('\t'.join(str(o[c]) for c in cols) + '\n')
    blocks = sorted({o['cruise'] for o in out})
    ox = {o['cruise'] for o in out if o['regime'] == 'oxic'}
    an = {o['cruise'] for o in out if o['regime'] != 'oxic'}
    print(f'events retained {len(out)} of {len(events)} proxy-eligible; excluded {excluded}')
    print(f'blocks {len(blocks)} {blocks}; oxic blocks {len(ox)}; suboxic/anoxic blocks {len(an)}')
    for s in ('cast', 'cast_197dbar', 'climatology_month', 'climatology_nearest_month'):
        print(f'  ctd_source {s}: {[o["event"] for o in out if o["ctd_source"] == s] if s != "cast" else sum(o["ctd_source"] == s for o in out)}')


if __name__ == '__main__':
    main()
