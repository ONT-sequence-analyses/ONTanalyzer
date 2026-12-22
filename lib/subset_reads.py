#!/usr/bin/env python3
"""Turn a FASTA/FASTQ file (optionally .gz) into a FASTA file, keeping all reads or a subset.

  subset_reads.py --in READS --out OUT.fasta [--mode all|longest|random] [--percent P] [--seed N]

  all      every read
  longest  the P % longest reads
  random   a random P % of the reads (reproducible: --seed)
The kept reads stay in their original order.  (The 'best quality' subset of FASTQ files is done by
select_high_quality_ont_reads.pl, see make_query_fasta in common.sh.)  Prints "total kept" to stdout."""
import argparse, gzip, random, sys

def opener(p):
    return gzip.open(p, "rt") if p.endswith(".gz") else open(p)

def records(path):
    """yield (header, sequence) for FASTA (multi-line ok) and FASTQ"""
    with opener(path) as fh:
        first = fh.readline()
        if not first:
            return
        if first.startswith(">"):
            h, seq = first[1:].rstrip("\r\n"), []
            for line in fh:
                if line.startswith(">"):
                    yield h, "".join(seq)
                    h, seq = line[1:].rstrip("\r\n"), []
                else:
                    seq.append(line.strip())
            yield h, "".join(seq)
        elif first.startswith("@"):
            line = first
            while line:
                h = line[1:].rstrip("\r\n")
                s = fh.readline().strip()
                fh.readline(); fh.readline()
                yield h, s
                line = fh.readline()
        else:
            sys.exit(f"subset_reads: {path} is neither FASTA nor FASTQ")

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--in", dest="inp", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--mode", choices=["all", "longest", "random"], default="all")
    ap.add_argument("--percent", type=float, default=100.0)
    ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args()
    if not 0 < a.percent <= 100:
        sys.exit("subset_reads: --percent must be > 0 and <= 100")
    lengths = [len(s) for _, s in records(a.inp)]
    n = len(lengths)
    keep_n = n if a.mode == "all" or a.percent >= 100 else max(1, int(n * a.percent / 100.0 + 0.5))
    if keep_n >= n:
        keep = None
    elif a.mode == "longest":
        order = sorted(range(n), key=lambda i: (-lengths[i], i))[:keep_n]   # ties: earlier read wins
        keep = set(order)
    else:
        keep = set(random.Random(a.seed).sample(range(n), keep_n))
    kept = 0
    with open(a.out, "w") as fo:
        for i, (h, s) in enumerate(records(a.inp)):
            if keep is None or i in keep:
                fo.write(f">{h}\n{s}\n"); kept += 1
    print(n, kept)

if __name__ == "__main__":
    main()
