#!/usr/bin/env python3
"""Helpers of the TrEase module (no third-party packages).

  ranges   BLAST table -> best hit per query (highest bitscore) + the region of the subject to fetch
  assemble queries + best hits + fetched subject regions -> intermediate FASTA + hits table
  clusters cd-hit .clstr -> table of which sequences were merged into which representative
  clean-aln  MAFFT output -> upper case, '_R_' prefix of reversed sequences removed (+ list of them)
  to-phylip  FASTA alignment -> PHYLIP with short ids (+ id map)
  crop-clean MSA: crop the columns outside the first query sequence, then drop sequences with > X % gaps
  supports   Newick: FastME bootstrap counts on the inner nodes -> percent (count * 100 / replicates)
  fix-lengths  Newick: every branch length <= 0 (negative or 0.000000) -> 0.000001
  restore    Newick with short ids -> Newick with the real names
"""
import argparse, math, re, sys

BLAST_COLS = "qseqid sseqid qstart qend sstart send qlen slen bitscore evalue length pident".split()
COMP = str.maketrans("ACGTRYMKBDHVNacgtrymkbdhvn", "TGCAYRKMVHDBNtgcayrkmvhdbn")

def revcomp(s):
    return s.translate(COMP)[::-1]

def safe(s):
    return re.sub(r"[^A-Za-z0-9_.\-]", "_", s)

def read_fasta(path):
    name, seq, out = None, [], []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None: out.append((name, "".join(seq)))
                name, seq = line[1:].rstrip("\r\n"), []
            else:
                seq.append(line.strip())
    if name is not None: out.append((name, "".join(seq)))
    return out

# ------------------------------------------------------------------ ranges
def flank_region(qstart, qend, qlen, sstart, send, slen, flank_pct):
    """Subject region (1-based, inclusive) that corresponds to the whole query plus flank_pct % of the query
    length on each side, clipped to the subject.  Example: query 10-30 of 30, subject 203-223, 5 %
    -> 192-224.  Returns (ext_start, ext_end, plus_strand)."""
    plus = sstart <= send
    lo, hi = min(sstart, send), max(sstart, send)
    left, right = qstart - 1, qlen - qend              # query bases outside the aligned part
    margin = flank_pct / 100.0 * qlen
    if plus:
        a, b = lo - left - margin, hi + right + margin
    else:                                              # query runs backwards along the subject
        a, b = lo - right - margin, hi + left + margin
    return max(1, int(math.floor(a))), min(slen, int(math.floor(b))), plus

def cmd_ranges(a):
    best = {}
    with open(a.blast) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < len(BLAST_COLS): continue
            r = dict(zip(BLAST_COLS, f))
            for k in ("qstart", "qend", "sstart", "send", "qlen", "slen", "length"): r[k] = int(r[k])
            for k in ("bitscore", "pident"): r[k] = float(r[k])
            q = r["qseqid"]
            # highest bitscore; ties: longer alignment, then the first one seen
            if q not in best or (r["bitscore"], r["length"]) > (best[q]["bitscore"], best[q]["length"]):
                best[q] = r
    batch = {}
    with open(a.best_out, "w") as fo:
        fo.write("\t".join(BLAST_COLS + ["strand", "ext_start", "ext_end"]) + "\n")
        for q, r in best.items():
            s, e, plus = flank_region(r["qstart"], r["qend"], r["qlen"], r["sstart"], r["send"], r["slen"], a.flank)
            batch[(r["sseqid"], s, e)] = 1
            fo.write("\t".join(str(r[c]) for c in BLAST_COLS) + f"\t{'plus' if plus else 'minus'}\t{s}\t{e}\n")
    with open(a.batch, "w") as fo:
        for (acc, s, e) in batch: fo.write(f"{acc} {s}-{e}\n")
    print(len(best), len(batch))

# ------------------------------------------------------------------ assemble
def cmd_assemble(a):
    queries = read_fasta(a.queries)
    qseq, order = {}, []
    for h, s in queries:
        qid = h.split()[0]
        qseq[qid] = s; order.append(qid)
    # fetched regions: header "ID:from-to title"
    fetched = {}
    for h, s in read_fasta(a.fetched):
        m = re.match(r"^(\S+?):(\d+)-(\d+)(?:\s+(.*))?$", h)
        if not m:
            sys.stderr.write(f"phy_tools: cannot read fetched header: {h[:80]}\n"); continue
        fetched.setdefault((int(m.group(2)), int(m.group(3))), []).append((m.group(1), m.group(4) or "", s))
    def find(acc, s, e):
        for ident, title, seq in fetched.get((s, e), []):
            if acc == ident or acc in ident or ident in acc: return title, seq
        return None
    hits, rows, n_hit, n_fail = {}, [], 0, 0      # hits: name -> sequence (insertion ordered)
    best = {}
    with open(a.best) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            r = dict(zip(hdr, line.rstrip("\n").split("\t"))); best[r["qseqid"]] = r
    names = set()
    out_rows = []
    for qid in order:
        qname = safe("Q_" + qid)
        k = 2
        while qname in names: qname = safe(f"Q_{qid}") + f"_{k}"; k += 1
        names.add(qname)
        r = best.get(qid)
        if r is None:
            out_rows.append([qid, qname, "no_hit"] + [""] * 15); continue
        got = find(r["sseqid"], int(r["ext_start"]), int(r["ext_end"]))
        if got is None:
            n_fail += 1
            out_rows.append([qid, qname, "fetch_failed", r["sseqid"]] + [""] * 14); continue
        title, seq = got
        minus = r["strand"] == "minus"
        if minus: seq = revcomp(seq)
        hname = safe(f"H_{r['sseqid']}_{r['ext_start']}-{r['ext_end']}_{'rev' if minus else 'fwd'}")
        if hname not in hits: hits[hname] = seq
        n_hit += 1
        out_rows.append([qid, qname, "hit", r["sseqid"], title, r["strand"], r["qlen"], r["qstart"], r["qend"], r["sstart"], r["send"],
                         r["bitscore"], r["evalue"], r["pident"], r["length"], r["slen"], f"{r['ext_start']}-{r['ext_end']}", len(seq), hname])
    with open(a.out_fasta, "w") as fo:
        for qid, row in zip(order, out_rows):
            fo.write(f">{row[1]}\n{qseq[qid]}\n")
        for n, s in hits.items(): fo.write(f">{n}\n{s}\n")
    with open(a.table, "w") as fo:
        fo.write("query\tquery_name\tstatus\tsubject\ttitle\tstrand\tquery_length\tq_start\tq_end\ts_start\ts_end\tbitscore\tevalue\tpident"
                 "\taln_length\tsubject_length\textracted_range\textracted_length\thit_name\n")
        for row in out_rows: fo.write("\t".join(str(x) for x in row) + "\n")
    print(len(order), n_hit, len(hits), n_fail)

# ------------------------------------------------------------------ clusters
def cmd_clusters(a):
    cl, rep, rows = None, None, []
    members = []
    def flush():
        for m, ident in members: rows.append((rep, m, ident))
    with open(a.clstr) as fh:
        for line in fh:
            if line.startswith(">Cluster"):
                if members: flush()
                members, rep = [], None; continue
            m = re.search(r">(\S+?)\.\.\.\s*(\*|at\s+(\S+))", line)
            if not m: continue
            if m.group(2) == "*": rep = m.group(1); members.append((m.group(1), "representative"))
            else: members.append((m.group(1), m.group(3).replace("+/", "").replace("-/", "rc:")))
    if members: flush()
    with open(a.out, "w") as fo:
        fo.write("representative\tmember\tidentity\n")
        for rp, m, ident in rows: fo.write(f"{rp}\t{m}\t{ident}\n")
    print(len({r[0] for r in rows}), len(rows))

# ------------------------------------------------------------------ alignment / tree helpers
def cmd_clean_aln(a):
    recs = read_fasta(a.inp); rev = []
    with open(a.out, "w") as fo:
        for h, s in recs:
            if h.startswith("_R_"): h = h[3:]; rev.append(h)
            fo.write(f">{h}\n{s.upper()}\n")
    open(a.reversed, "w").write("".join(x + "\n" for x in rev))
    lens = {len(s) for _, s in recs}
    if len(lens) > 1: sys.exit("phy_tools: alignment sequences have different lengths")
    print(len(recs), lens.pop() if lens else 0, len(rev))

def cmd_to_phylip(a):
    recs = read_fasta(a.inp)
    if not recs: sys.exit("phy_tools: empty alignment")
    L = len(recs[0][1])
    with open(a.out, "w") as fo, open(a.map, "w") as fm:
        fo.write(f" {len(recs)} {L}\n")
        for i, (h, s) in enumerate(recs, 1):
            sid = f"s{i:06d}"
            fm.write(f"{sid}\t{h}\n"); fo.write(f"{sid:<10} {s}\n")

def cmd_crop_clean(a):
    """Crop the alignment to the span (first to last non-gap column) of the FIRST QUERY of the query set, then remove
    every sequence whose gaps are > a.max_gap % of the cropped length. The first query is the first record of --order
    (the intermediate dataset, queries come first); if it was merged away by the redundancy step, the first query that
    is in the alignment is used. Prints one line; writes a key/value report and a table of the dropped sequences."""
    recs = read_fasta(a.inp)
    if not recs: sys.exit("phy_tools: empty alignment")
    L = len(recs[0][1]); names = [h for h, _ in recs]; seqs = dict(recs)
    order = [h for h, _ in read_fasta(a.order) if h.startswith("Q_")]
    if not order: sys.exit("phy_tools: no query sequences (Q_...) in the dataset")
    ref = next((h for h in order if h in seqs), None)
    if ref is None: sys.exit("phy_tools: none of the query sequences is in the alignment")
    first_is_ref = (ref == order[0])
    rs = seqs[ref]
    ng = [i for i, c in enumerate(rs) if c != "-"]
    c0, c1 = ng[0], ng[-1]                       # first / last column with a nucleotide of the reference
    cols_left, cols_right = c0, L - 1 - c1
    nt_left = sum(len(seqs[h][:c0]) - seqs[h][:c0].count("-") for h in names)
    nt_right = sum(len(seqs[h][c1 + 1:]) - seqs[h][c1 + 1:].count("-") for h in names)
    new_len = c1 - c0 + 1
    kept, dropped = [], []
    for h in names:
        s = seqs[h][c0:c1 + 1]; gp = 100.0 * s.count("-") / new_len
        if gp > a.max_gap and h != ref: dropped.append((h, gp))
        else: kept.append((h, s))
    with open(a.out, "w") as fo:
        for h, s in kept: fo.write(f">{h}\n{s}\n")
    dq = sum(1 for h, _ in dropped if h.startswith("Q_")); dh = len(dropped) - dq
    with open(a.dropped, "w") as fd:
        fd.write("sequence\tgap_percent\n")
        for h, gp in dropped: fd.write(f"{h}\t{gp:.1f}\n")
    rep = [("reference_sequence", ref), ("reference_is_first_query", "yes" if first_is_ref else "no (first query was merged by the redundancy step)"),
           ("alignment_length_before", L), ("columns_cropped_left", cols_left), ("columns_cropped_right", cols_right),
           ("nucleotides_removed_left_all_sequences", nt_left), ("nucleotides_removed_right_all_sequences", nt_right),
           ("alignment_length_after", new_len), ("max_gap_percent", a.max_gap),
           ("sequences_before", len(names)), ("sequences_dropped", len(dropped)), ("reads_dropped_Q", dq), ("hit_sequences_dropped_H", dh),
           ("sequences_after", len(kept))]
    with open(a.report, "w") as fr:
        for k, v in rep: fr.write(f"{k}\t{v}\n")
    print(ref, "yes" if first_is_ref else "no", cols_left, cols_right, nt_left, nt_right, len(names), len(dropped), dq, dh, len(kept), new_len)

_BL = re.compile(r":\s*([-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?)")
MIN_BL = "0.000001"

def cmd_fix_lengths(a):
    """FastME can give negative branch lengths and 0.000000: all of them become 0.000001."""
    t = open(a.inp).read(); n = [0]
    def fix(m):
        if float(m.group(1)) <= 0:
            n[0] += 1; return ":" + MIN_BL
        return m.group(0)
    t = _BL.sub(fix, t)
    open(a.out, "w").write(t if t.endswith("\n") else t + "\n")
    print(n[0])

_SUP = re.compile(r"\)\s*(\d+(?:\.\d+)?)(?=\s*[:,;)\[])")

def cmd_supports(a):
    """Inner-node labels written by `fastme -b B` are counts out of B replicates -> whole-number percent (rounded half up).
    If no label is larger than 100 although B > 100 the values already look like percentages: left alone.
    Prints:  <converted|kept|none> <number of labels> <largest raw label>"""
    t = open(a.inp).read(); vals = [float(x) for x in _SUP.findall(t)]
    if not vals:
        open(a.out, "w").write(t); print("none 0 0"); return
    mx = max(vals); mode = "converted"
    if a.replicates > 100 and mx <= 100: mode = "kept"
    elif mx > a.replicates: sys.exit(f"phy_tools: support {mx:g} is larger than the number of replicates ({a.replicates})")
    if mode == "converted":
        t = _SUP.sub(lambda m: ")" + str(int(float(m.group(1)) * 100.0 / a.replicates + 0.5)), t)
    open(a.out, "w").write(t); print(mode, len(vals), f"{mx:g}")

def cmd_restore(a):
    m = dict(l.rstrip("\n").split("\t", 1) for l in open(a.map))
    t = open(a.inp).read()
    t = re.sub(r"(?<=[(,])\s*(s\d{6})(?=[:,)\[])", lambda x: m.get(x.group(1), x.group(1)), t)
    open(a.out, "w").write(t if t.endswith("\n") else t + "\n")

def main():
    p = argparse.ArgumentParser(); sp = p.add_subparsers(dest="cmd", required=True)
    r = sp.add_parser("ranges"); r.add_argument("--blast", required=True); r.add_argument("--flank", type=float, default=5)
    r.add_argument("--best-out", required=True); r.add_argument("--batch", required=True); r.set_defaults(f=cmd_ranges)
    s = sp.add_parser("assemble"); s.add_argument("--queries", required=True); s.add_argument("--best", required=True)
    s.add_argument("--fetched", required=True); s.add_argument("--out-fasta", required=True); s.add_argument("--table", required=True); s.set_defaults(f=cmd_assemble)
    c = sp.add_parser("clusters"); c.add_argument("--clstr", required=True); c.add_argument("--out", required=True); c.set_defaults(f=cmd_clusters)
    ca = sp.add_parser("clean-aln"); ca.add_argument("--in", dest="inp", required=True); ca.add_argument("--out", required=True)
    ca.add_argument("--reversed", required=True); ca.set_defaults(f=cmd_clean_aln)
    cc = sp.add_parser("crop-clean"); cc.add_argument("--in", dest="inp", required=True); cc.add_argument("--order", required=True)
    cc.add_argument("--out", required=True); cc.add_argument("--report", required=True); cc.add_argument("--dropped", required=True)
    cc.add_argument("--max-gap", type=float, default=80.0); cc.set_defaults(f=cmd_crop_clean)
    su = sp.add_parser("supports"); su.add_argument("--in", dest="inp", required=True); su.add_argument("--out", required=True)
    su.add_argument("--replicates", type=int, required=True); su.set_defaults(f=cmd_supports)
    fl = sp.add_parser("fix-lengths"); fl.add_argument("--in", dest="inp", required=True); fl.add_argument("--out", required=True); fl.set_defaults(f=cmd_fix_lengths)
    ph = sp.add_parser("to-phylip"); ph.add_argument("--in", dest="inp", required=True); ph.add_argument("--out", required=True)
    ph.add_argument("--map", required=True); ph.set_defaults(f=cmd_to_phylip)
    rs = sp.add_parser("restore"); rs.add_argument("--in", dest="inp", required=True); rs.add_argument("--out", required=True)
    rs.add_argument("--map", required=True); rs.set_defaults(f=cmd_restore)
    a = p.parse_args(); a.f(a)

if __name__ == "__main__":
    main()
