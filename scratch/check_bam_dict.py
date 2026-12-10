"""Check that a BAM's @SQ dictionary equals the reference .fai exactly (names AND lengths).

Usage: samtools view -H in.bam | python3 -I check_bam_dict.py ref.fasta.fai [label]
Exit 0 only if both are duplicate-free and the {name: length} maps are identical. A count-only
check would pass an equal-sized dictionary with one altered length (codex-plexi 256866415780741120).
"""
import sys


def parse_header(lines):
    d = {}
    for line in lines:
        if not line.startswith('@SQ'):
            continue
        f = dict(x.split(':', 1) for x in line.rstrip('\n').split('\t')[1:] if ':' in x)
        if 'SN' not in f or 'LN' not in f:
            raise ValueError(f'@SQ without SN/LN: {line[:120]}')
        if f['SN'] in d:
            raise ValueError(f'duplicate @SQ {f["SN"]}')
        d[f['SN']] = int(f['LN'])
    return d


def parse_fai(path):
    d = {}
    with open(path) as fh:
        for line in fh:
            n, L = line.split('\t')[:2]
            if n in d:
                raise ValueError(f'duplicate .fai name {n}')
            d[n] = int(L)
    return d


def compare(bam, fai):
    only_b, only_f = set(bam) - set(fai), set(fai) - set(bam)
    diff_len = [n for n in set(bam) & set(fai) if bam[n] != fai[n]]
    return only_b, only_f, diff_len


def main():
    fai = parse_fai(sys.argv[1]); label = sys.argv[2] if len(sys.argv) > 2 else 'bam'
    bam = parse_header(sys.stdin)
    only_b, only_f, diff_len = compare(bam, fai)
    if only_b or only_f or diff_len:
        print(f'[ERROR] {label}: @SQ != .fai: only_bam={len(only_b)} only_fai={len(only_f)} '
              f'length_diff={len(diff_len)} e.g. {sorted(only_b)[:2]} {sorted(only_f)[:2]} {sorted(diff_len)[:2]}')
        sys.exit(1)
    print(f'[CHECK] {label}: @SQ == .fai ({len(bam)} sequences, names and lengths)')


if __name__ == '__main__':
    main()
