#!/usr/bin/env python3
"""Read statistics for ONTanalyzer.  Quality is always ERROR-PROBABILITY based, never an arithmetic mean of Phred values:
    Q(read)   = -10 * log10( mean over the bases of 10^(-q/10) )
    Q(set)    = -10 * log10( mean over the reads of the error probability of the read )     ("mean_read_Q")
    median_read_Q = the median of the Q(read) values (an order statistic, no averaging of Q values)

  stats.py quick FILE [--sam]     FILE = FASTQ (.gz ok) or '-' (stdin; with --sam: SAM text lines, e.g. from samtools view)
                                  prints one line:  reads <TAB> bases <TAB> N50 <TAB> mean_read_Q <TAB> median_read_Q
  stats.py read-q                 reads Phred+33 quality strings from stdin (one per line), prints Q(read) per line (used by tests)
"""
import gzip
import math
import sys
from collections import Counter

OFFSET = 33
_ERR = [10.0 ** (-(b - OFFSET) / 10.0) if b >= OFFSET else 1.0 for b in range(256)]


def read_error_sum(qual):
    """sum of the base error probabilities of a quality string (bytes)"""
    if not qual:
        return 0.0
    tot = 0.0
    for b, c in Counter(qual).items():
        tot += c * _ERR[b]
    return tot


def q_from_error(p):
    """Phred value of an error probability (capped at Q60 when p is 0)"""
    if p <= 1e-6:
        return 60.0
    return -10.0 * math.log10(p)


def read_q(qual):
    """error-probability based quality of one read (bytes quality string)"""
    n = len(qual)
    if n == 0:
        return 0.0
    return q_from_error(read_error_sum(qual) / n)


def n50(lengths_sorted_desc, total):
    acc = 0
    for l in lengths_sorted_desc:
        acc += l
        if acc * 2 >= total:
            return l
    return 0


class Accumulator:
    """streaming statistics + histograms (length bins of 100 bp up to 100 kb, Q bins of 0.5)"""

    def __init__(self):
        self.n = 0
        self.bases = 0
        self.err_read_sum = 0.0          # sum of the read error probabilities
        self.lengths = Counter()          # exact length -> count (N50)
        self.qbins = Counter()            # int(Q*2) -> count
        self.lbins = Counter()            # min(L//100, 1000) -> count
        self.qlist = []                   # per-read Q kept compactly for the median (rounded to 0.01)

    def add(self, qual):
        n = len(qual)
        if n == 0:
            return
        e = read_error_sum(qual) / n
        q = q_from_error(e)
        self.n += 1
        self.bases += n
        self.err_read_sum += e
        self.lengths[n] += 1
        self.qbins[int(q * 2)] += 1
        self.lbins[min(n // 100, 1000)] += 1
        self.qlist.append(int(q * 100 + 0.5))

    def add_len(self, n):
        """a read without qualities (FASTA): length statistics only"""
        if n == 0:
            return
        self.n += 1
        self.bases += n
        self.lengths[n] += 1
        self.lbins[min(n // 100, 1000)] += 1
        self.noq = getattr(self, "noq", 0) + 1

    def summary(self):
        if self.n == 0:
            return dict(reads=0, bases=0, n50=0, mean_len=0, mean_read_Q=0.0, median_read_Q=0.0)
        # exact N50 without expanding the counts
        acc = 0
        n50v = 0
        for l in sorted(self.lengths, reverse=True):
            acc += l * self.lengths[l]
            if acc * 2 >= self.bases:
                n50v = l
                break
        if not self.qlist:                       # FASTA: no qualities
            return dict(reads=self.n, bases=self.bases, n50=n50v, mean_len=round(self.bases / self.n),
                        mean_read_Q="NA", median_read_Q="NA")
        qs = sorted(self.qlist)
        med = qs[len(qs) // 2] / 100.0 if len(qs) % 2 else (qs[len(qs) // 2 - 1] + qs[len(qs) // 2]) / 200.0
        return dict(reads=self.n, bases=self.bases, n50=n50v, mean_len=round(self.bases / self.n),
                    mean_read_Q=round(q_from_error(self.err_read_sum / self.n), 2), median_read_Q=round(med, 2))


def _open(path):
    if path == "-":
        return sys.stdin.buffer
    if path.endswith(".gz"):
        return gzip.open(path, "rb")
    return open(path, "rb")


def accumulate_fastq(path, acc=None):
    acc = acc or Accumulator()
    fh = _open(path)
    try:
        i = 0
        for line in fh:
            i += 1
            if i % 4 == 0:
                acc.add(line.rstrip(b"\r\n"))
    finally:
        if path != "-":
            fh.close()
    return acc


def accumulate_fasta(path, acc=None):
    acc = acc or Accumulator()
    fh = _open(path)
    try:
        n = 0
        for line in fh:
            if line.startswith(b">"):
                if n:
                    acc.add_len(n)
                n = 0
            else:
                n += len(line.strip())
        if n:
            acc.add_len(n)
    finally:
        if path != "-":
            fh.close()
    return acc


def is_fasta(path):
    if path == "-":
        return False
    fh = _open(path)
    try:
        return fh.read(1) == b">"
    finally:
        fh.close()


def accumulate_sam(path, acc=None):
    acc = acc or Accumulator()
    fh = _open(path)
    for line in fh:
        if line.startswith(b"@"):
            continue
        f = line.split(b"\t", 11)
        if len(f) < 11:
            continue
        q = f[10].rstrip(b"\r\n")
        if q == b"*":
            acc.add(b"")                 # no qualities: counted nowhere (rare)
            continue
        acc.add(q)
    return acc


def fasta_count(path):
    """reads / bases of a FASTA file (.gz ok)"""
    n = b = 0
    fh = _open(path)
    try:
        for line in fh:
            if line.startswith(b">"):
                n += 1
            else:
                b += len(line.strip())
    finally:
        fh.close()
    return n, b


def main():
    a = sys.argv[1:]
    if not a:
        sys.exit(__doc__)
    if a[0] == "quick":
        sam = "--sam" in a
        files = [x for x in a[1:] if not x.startswith("--")]
        if not files:
            sys.exit("stats.py quick FILE [--sam]")
        if sam:
            acc = accumulate_sam(files[0])
        else:
            acc = Accumulator()
            for f in files:                  # several files = one set of reads
                (accumulate_fasta if is_fasta(f) else accumulate_fastq)(f, acc)
        s = acc.summary()
        print(f"{s['reads']}\t{s['bases']}\t{s['n50']}\t{s['mean_read_Q']}\t{s['median_read_Q']}")
    elif a[0] == "read-q":
        for line in sys.stdin.buffer:
            print(round(read_q(line.rstrip(b"\r\n")), 3))
    else:
        sys.exit(__doc__)


if __name__ == "__main__":
    main()
