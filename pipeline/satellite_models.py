#!/usr/bin/env python3
"""Drop library records that are mostly a satellite array (step 22b, after the depth checks).

ltr-forage vetoes an element whose LTR is mostly a satellite (veto:satellite), but a consensus can still gather one
from members that each stay below the line: maize fam0189_v1_LTR, built from centromeric elements whose LTRs carry
part of a CentC array, scored 0.72 (period 156) and masked 4.8 Mb of CentC as LTR/Gypsy.  The same test runs here on
every record (LTR and internal): the share of it covered by runs of at least three tandem copies at one period
(satellite_cov, the port of ltr-forage's features::satellite_cov).  On the libraries of the six tuning genomes and the
five other held-out genomes no record reaches 0.41; the three records at 0.6 or more were satellite (maize CentC 0.72,
zebrafish MOSAT 0.64 and BRSATI 0.62).  A record is dropped whole, as the element veto drops a whole element.

usage: satellite_models.py in.fa out.fa [--max 0.6] [--report dropped.tsv]
"""
import argparse
import collections
import sys

K, MAX_COPIES = 12, 60


def satellite_cov(seq):
    """(period, covered share) as ltr-forage's features::satellite_cov: candidate periods are the three most frequent
    distances between copies of an exact 12-mer (12-mers with more than 60 copies skipped); a position counts when its
    12-mer recurs one period later (within 2% or 2 bp) and that copy recurs one period further on."""
    seq = seq.upper()
    if len(seq) < 3 * K: return 0, 0.0
    pos = collections.defaultdict(list)
    for i in range(len(seq) - K + 1): pos[seq[i:i + K]].append(i)
    buckets = [v for v in pos.values() if 1 < len(v) <= MAX_COPIES]
    dist = collections.Counter()
    for v in buckets:
        for a in range(len(v)):
            for b in range(a + 1, len(v)): dist[v[b] - v[a]] += 1
    best = (0, 0.0)
    for p, _ in sorted(dist.items(), key=lambda x: (-x[1], x[0]))[:3]:
        tol = max(2, p // 50); fwd = {}
        for v in buckets:
            for a in range(len(v)):
                for b in v[a + 1:]:
                    if abs(b - v[a] - p) <= tol: fwd[v[a]] = b; break
        cov = bytearray(len(seq))
        for i, j in fwd.items():
            k = fwd.get(j)
            if k is not None:
                for x in (i, j, k): cov[x:x + K] = b'\x01' * K
        c = sum(cov) / len(seq)
        if c > best[1]: best = (p, c)
    return best


def read_fasta(path):
    name, seq = None, []
    for line in open(path):
        line = line.rstrip('\n')
        if line.startswith('>'):
            if name is not None: yield name, ''.join(seq)
            name, seq = line[1:], []
        elif name is not None: seq.append(line.strip())
    if name is not None: yield name, ''.join(seq)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('inp'); ap.add_argument('out')
    ap.add_argument('--max', type=float, default=0.6, help='drop a record covered at least this much (0.6; above 1: off)')
    ap.add_argument('--report', help='TSV of the dropped records: name, length, period, covered share')
    a = ap.parse_args()
    dropped = []; kept = 0
    with open(a.out, 'w') as fo:
        for name, s in read_fasta(a.inp):
            p, c = satellite_cov(s)
            if c >= a.max: dropped.append((name.split()[0], len(s), p, c)); continue
            fo.write(f'>{name}\n{s}\n'); kept += 1
    if a.report:
        with open(a.report, 'w') as fr:
            fr.write('record\tlen\tperiod\tcov\n')
            for d in dropped: fr.write('%s\t%d\t%d\t%.2f\n' % d)
    what = ', '.join(f'{n.split("#")[0]} {c:.2f} at {p} bp' for n, _, p, c in dropped)
    print(f'satellite models: {len(dropped)} record(s) at least {a.max:g} satellite dropped{": " + what if what else ""}; {kept} kept')


if __name__ == '__main__':
    sys.exit(main())
