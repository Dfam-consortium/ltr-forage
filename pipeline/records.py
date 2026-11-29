"""Library record names, shared by the pipeline helpers: a record is <seq>:<start>..<end>_LTR or _INT
(a '#class' may follow), an element <seq>:<start>..<end>."""
import bisect, collections, csv, os, re

NAME = re.compile(r'(.+):(\d+)\.\.(\d+)(?:_(LTR|INT))?$')


def base(name):
    """The record name without its '#class'."""
    return name.split('#')[0]


def is_int(name):
    return base(name).endswith('_INT')


def is_ltr(name):
    return base(name).endswith('_LTR')


def element_lookup(elements, tsv=None):
    """f(record name) -> the element of `elements` the record belongs to, or None.

    With the ltr-forage table (tsv, default the TSV environment variable): by the exact names of each kept
    element's records, the 5' LTR, the internal region and the 3' LTR.  A record not named there, or
    without a table: the smallest element that contains it, so the records of an element nested in another
    are its own and not the outer element's (the first element containing the record was taken before)."""
    elements = set(elements)
    exact = {}
    tsv = tsv or os.environ.get('TSV')
    if tsv and os.path.exists(tsv):
        for r in csv.DictReader(open(tsv), delimiter='\t'):
            if r['keep'] != '1': continue
            s = r['seq']; e = f"{s}:{r['elem_start']}..{r['elem_end']}"
            if e not in elements: continue
            ls, le, rs, re_ = int(r['lltr_start']), int(r['lltr_end']), int(r['rltr_start']), int(r['rltr_end'])
            for n in (f'{s}:{ls}..{le}_LTR', f'{s}:{le + 1}..{rs - 1}_INT', f'{s}:{rs}..{re_}_LTR'):
                exact.setdefault(n, e)
    by = collections.defaultdict(list); longest = collections.Counter()
    for e in elements:
        m = NAME.match(e); c, s, t = m[1], int(m[2]), int(m[3])
        by[c].append((s, t, e)); longest[c] = max(longest[c], t - s)
    for v in by.values(): v.sort()

    def lookup(name):
        n = base(name)
        if n in exact: return exact[n]
        m = NAME.match(n)
        if not m: return None
        c, s, t = m[1], int(m[2]), int(m[3]); v = by.get(c, ())
        i = bisect.bisect_right(v, (s, float('inf'), '')) - 1; best = None
        while i >= 0 and v[i][0] >= s - longest[c]:
            if v[i][1] >= t and (best is None or v[i][1] - v[i][0] < best[1] - best[0]): best = v[i]
            i -= 1
        return best[2] if best else None
    return lookup


def fasta_index(genome, cache=None):
    """{sequence name: [length, offset of its first base, bases per line, bytes per line]} for random access into
    an uncompressed FASTA file (samtools faidx's .fai columns 2-5).  Read from <genome>.fai when it is newer than
    the genome; else from `cache` (default: the GENOME_FAI environment variable, which ltr_library.py points into
    its work directory) when that is newer, else built and written there (only kept in memory without one).
    Nothing is written beside the genome.  Raises ValueError when a sequence's lines are not all the same width
    (all but its last), which byte offsets cannot address."""
    def fresh(p):
        return p and os.path.exists(p) and os.path.getmtime(p) >= os.path.getmtime(genome)
    cache = cache or os.environ.get('GENOME_FAI')
    for p in (genome + '.fai', cache):
        if fresh(p):
            return {l.split('\t')[0]: [int(x) for x in l.split('\t')[1:5]] for l in open(p) if l.strip()}
    rows, name, pos, short = [], None, 0, False
    with open(genome, 'rb') as fh:
        for line in fh:
            if line.startswith(b'>'):
                name = line[1:].split()[0].decode(); rows.append([name, 0, pos + len(line), 0, 0]); short = False
            elif name is not None:
                r, n = rows[-1], len(line.rstrip(b'\r\n'))
                if r[3] == 0: r[3], r[4] = n, len(line)
                elif short or n > r[3] or (n == r[3] and len(line) != r[4]):
                    # a line after a shorter one, or a longer line than the first: not one width
                    if n: raise ValueError(f'{genome}: the lines of sequence {name} are not all the same width; '
                                           f'rewrite the file with one width (e.g. seqkit seq -w 60)')
                if n < r[3]: short = True
                r[1] += n
            pos += len(line)
    idx = {r[0]: r[1:] for r in rows}
    if cache:
        tmp = f'{cache}.{os.getpid()}'
        with open(tmp, 'w') as out:
            for r in rows: out.write('\t'.join(map(str, r)) + '\n')
        os.replace(tmp, cache)
    return idx
