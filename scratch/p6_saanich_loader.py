"""P6-A1 Saanich loader: CDS table + counter outputs -> p6_field_extract.build_events inputs.

Run spec §2.6 Amendment B: the exclusion mask is applied HERE, after read assignment, through the
extractor's existing per-CDS exclusion flag ('euk' key), so p6_field_extract.py is unchanged.
  primary   excluded = domain in {euk, viral}
  S-domain  excluded = domain not in {prok_bin, prok_tiara}
Every CDS competed for reads in p6_field_count.py regardless of mode. A fragment won by an excluded
CDS is NOT redistributed to an eligible CDS (codex-plexi 256866415780741120 fixture).

Only KO-bearing CDSs are loaded. In build_events a CDS without a KO cannot be classified into the
panel, cannot be a marker (marker_family = KO), and adds nothing to MAG KO sets. Its counts are never
summed, so dropping it is exact. test_p6_saanich_loader.py checks this against a full load.
"""
import csv

MODES = {
    'primary': lambda d: d in {'euk', 'viral'},
    'S-domain': lambda d: d not in {'prok_bin', 'prok_tiara'},
}
DOMAINS = {'euk', 'viral', 'prok_bin', 'prok_tiara', 'unresolved'}
COLS = ['cds_id', 'contig', 'start', 'end', 'length', 'mag', 'ko', 'domain', 'marker_family']


def load_cds_table(path, mode, ko_only=True):
    """-> (cds, all_ids). cds: {cds_id: dict(length, mag|None, ko|None, euk=excluded, marker_family|None)}.
    all_ids: the set of every cds_id in the table, used to validate counter outputs."""
    if mode not in MODES:
        raise ValueError(f'unknown mode {mode!r}')
    excl = MODES[mode]
    cds, all_ids = {}, set()
    with open(path) as fh:
        rd = csv.DictReader(fh, delimiter='\t')
        if rd.fieldnames != COLS:
            raise ValueError(f'CDS table columns {rd.fieldnames} != {COLS}')
        for r in rd:
            cid = r['cds_id']
            if cid in all_ids:
                raise ValueError(f'duplicate cds_id {cid}')
            all_ids.add(cid)
            if r['domain'] not in DOMAINS:
                raise ValueError(f'unknown domain {r["domain"]!r} for {cid}')
            L = int(r['length'])
            if L != int(r['end']) - int(r['start']) + 1:
                raise ValueError(f'length mismatch for {cid}')
            if r['marker_family'] and r['marker_family'] != r['ko']:
                raise ValueError(f'marker_family != ko for {cid}')
            if ko_only and not r['ko']:
                continue
            cds[cid] = dict(length=L, mag=r['mag'] or None, ko=r['ko'] or None,
                            euk=excl(r['domain']), marker_family=r['marker_family'] or None)
    return cds, all_ids


def load_counts(path, all_ids, keep, domain_of=None):
    """Counter output (cds_id, fragments, overlap_bp) -> ({cds_id: (fragments, overlap_bp)}, totals).
    Every cds_id is validated against all_ids; only ids in `keep` (the loaded KO-bearing CDSs) are
    retained, so KO-less winners are not held per run (codex-plexi 256869566768398336).
    totals = all-CDS diagnostics: fragments and overlap_bp over every winner, and those retained.
    domain_of (optional {cds_id: domain}): adds totals['by_domain'] = {domain: [fragments, bp]} over
    ALL winners, before KO filtering (eukaryotic/viral read shares; P6 l. 89-90, runspec §3)."""
    out = {}
    seen = set()
    tot = dict(all_fragments=0, all_bp=0, kept_fragments=0, kept_bp=0)
    with open(path) as fh:
        rd = csv.DictReader(fh, delimiter='\t')
        if rd.fieldnames != ['cds_id', 'fragments', 'overlap_bp']:
            raise ValueError(f'{path}: columns {rd.fieldnames}')
        for r in rd:
            cid = r['cds_id']
            if cid not in all_ids:
                raise ValueError(f'{path}: cds_id {cid} not in CDS table')
            if cid in seen:
                raise ValueError(f'{path}: duplicate {cid}')
            seen.add(cid)
            f, b = int(r['fragments']), int(r['overlap_bp'])
            tot['all_fragments'] += f; tot['all_bp'] += b
            if domain_of is not None:
                d = tot.setdefault('by_domain', {}).setdefault(domain_of[cid], [0, 0])
                d[0] += f; d[1] += b
            if cid in keep:
                out[cid] = (f, b); tot['kept_fragments'] += f; tot['kept_bp'] += b
    return out, tot
