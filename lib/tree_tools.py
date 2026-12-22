#!/usr/bin/env python3
"""Tree helpers of the TrEase module (standard library only).

  to-nexus     aligned FASTA (original names) + name map  ->  NEXUS with a MrBayes block (GTR = nst=6, rates=equal ...)
  mb-to-newick MrBayes consensus tree (.con.tre, with translate table and [&prob=...] comments) -> plain Newick
               (posterior probability on the inner nodes, original taxon names)
  asdsf        last 'average standard deviation of split frequencies' of a MrBayes log
  merge        write the support values of several trees onto the topology of the FIRST tree
                 label per clade = value/value/value in the order of the --tree options, each as a percentage with 3 digits
                 XXX = the clade is not in that method's tree     --- = the clade is there but has no support value
"""
import argparse
import re
import sys


# ----------------------------------------------------------------------------------------------------------------
# Newick
# ----------------------------------------------------------------------------------------------------------------
class Node:
    __slots__ = ("name", "length", "children", "parent", "comments")

    def __init__(self, parent=None):
        self.name = ""
        self.length = None
        self.children = []
        self.parent = parent
        self.comments = []


def parse_newick(txt):
    """Newick with optional [comments] and 'quoted names'  ->  root Node"""
    txt = txt.strip()
    if txt.startswith("["):                      # leading [&U] / [&R]
        j = txt.index("]")
        txt = txt[j + 1:].strip()
    i, n = 0, len(txt)
    root = Node()
    cur = root
    while i < n:
        ch = txt[i]
        if ch.isspace():
            i += 1
        elif ch == "(":
            c = Node(cur)
            cur.children.append(c)
            cur = c
            i += 1
        elif ch == ",":
            cur = cur.parent
            c = Node(cur)
            cur.children.append(c)
            cur = c
            i += 1
        elif ch == ")":
            cur = cur.parent
            i += 1
        elif ch == ";":
            break
        elif ch == "[":
            j = txt.index("]", i)
            cur.comments.append(txt[i + 1:j])
            i = j + 1
        elif ch == ":":
            j = i + 1
            while j < n and txt[j] in " \t":
                j += 1
            k = j
            while k < n and txt[k] not in ",();[ \t\n":
                k += 1
            try:
                cur.length = float(txt[j:k])
            except ValueError:
                pass
            i = k
        elif ch == "'":
            j = txt.index("'", i + 1)
            cur.name = txt[i + 1:j]
            i = j + 1
        else:
            j = i
            while j < n and txt[j] not in ":,();[":
                j += 1
            cur.name = txt[i:j].strip()
            i = j
    return root


def fmt_len(x):
    return ("%.8f" % x).rstrip("0").rstrip(".") if x is not None else None


def to_newick(node, label=None):
    """Node -> Newick text; label(node) may give the name of an inner node"""
    def rec(v):
        if v.children:
            s = "(" + ",".join(rec(c) for c in v.children) + ")"
            nm = label(v) if label else v.name
            if nm:
                s += nm
        else:
            s = v.name
        if v.parent is not None and v.length is not None:
            s += ":" + fmt_len(v.length)
        return s
    return rec(node) + ";"


def leaves_below(node):
    out, stack = [], [node]
    while stack:
        v = stack.pop()
        if v.children:
            stack.extend(v.children)
        else:
            out.append(v.name)
    return out


def all_inner(node):
    """inner nodes, parents before children (root included)"""
    order, stack = [], [node]
    while stack:
        v = stack.pop()
        if v.children:
            order.append(v)
            stack.extend(reversed(v.children))
    return order


def clade_sets(root):
    """node -> frozenset of the leaves below it (iterative, post-order)"""
    res = {}
    for v in reversed(all_inner(root)):
        s = set()
        for c in v.children:
            s |= res[id(c)] if c.children else {c.name}
        res[id(v)] = frozenset(s)
    return res


def label_value(v):
    """inner-node label -> float or None"""
    try:
        return float(v.name)
    except (ValueError, TypeError):
        return None


# ----------------------------------------------------------------------------------------------------------------
# MrBayes
# ----------------------------------------------------------------------------------------------------------------
def fasta_records(path):
    name, seq = None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(seq)
                name = line[1:].strip().split()[0] if line[1:].strip() else ""
                seq = []
            else:
                seq.append(line.strip())
    if name is not None:
        yield name, "".join(seq)


def cmd_to_nexus(a):
    inv = {}
    for line in open(a.map):
        short, orig = line.rstrip("\n").split("\t", 1)
        inv[orig.split()[0] if orig else orig] = short
    recs = list(fasta_records(a.inp))
    if not recs:
        sys.exit("tree_tools: empty alignment")
    L = len(recs[0][1])
    ngen = int(a.ngen)
    bf = float(a.burnin); a.burnin = ("%g" % (bf / 100 if bf > 1 else bf))      # 0.30 or 30 (percent) are both accepted
    sf = max(1, min(int(a.samplefreq), ngen))
    pf = max(1, min(ngen, max(sf, ngen // 100)))
    with open(a.out, "w") as fo:
        fo.write("#NEXUS\nbegin data;\n")
        fo.write(f"  dimensions ntax={len(recs)} nchar={L};\n  format datatype=dna missing=? gap=-;\n  matrix\n")
        for name, seq in recs:
            short = inv.get(name)
            if short is None:
                sys.exit(f"tree_tools: {name} is not in {a.map}")
            fo.write(f"{short} {seq.upper()}\n")
        fo.write("  ;\nend;\n\nbegin mrbayes;\n")
        fo.write(f"  set autoclose=yes nowarn=yes seed={a.seed} swapseed={a.seed};\n")
        fo.write(f"  lset nst={a.nst} rates={a.rates};\n")
        fo.write(f"  mcmc ngen={ngen} nruns={a.nruns} nchains={a.nchains} samplefreq={sf} printfreq={pf} diagnfreq={pf} "
                 f"relburnin=yes burninfrac={a.burnin} filename=mrbayes;\n")
        fo.write(f"  sumt filename=mrbayes relburnin=yes burninfrac={a.burnin} contype=halfcompat;\n")
        fo.write(f"  sump filename=mrbayes relburnin=yes burninfrac={a.burnin};\n")
        fo.write("end;\n")
    print(len(recs), L)


def read_translate(txt):
    tr = {}
    m = re.search(r"translate(.*?);", txt, re.I | re.S)
    if m:
        for part in m.group(1).split(","):
            f = part.split()
            if len(f) >= 2:
                tr[f[0]] = f[1]
    return tr


PROB_RE = re.compile(r"(?<![\w(+-])prob=([0-9.eE+-]+)")


def cmd_mb_to_newick(a):
    txt = open(a.inp).read()
    tr = read_translate(txt)
    m = re.search(r"^\s*tree\s+\S+\s*=\s*(.*?;)", txt, re.I | re.S | re.M)
    if not m:
        sys.exit(f"tree_tools: no tree found in {a.inp}")
    root = parse_newick(m.group(1))
    names = {}
    if a.map:
        for line in open(a.map):
            short, orig = line.rstrip("\n").split("\t", 1)
            names[short] = orig
    nprob = 0
    for v in all_inner(root):
        for c in v.comments:
            pm = PROB_RE.search(c)
            if pm:
                v.name = "%.3f" % float(pm.group(1))
                nprob += 1
                break
    stack = [root]
    while stack:
        v = stack.pop()
        if not v.children:
            v.name = names.get(tr.get(v.name, v.name), tr.get(v.name, v.name))
        stack.extend(v.children)
    # the root carries no support
    root.name = ""
    open(a.out, "w").write(to_newick(root) + "\n")
    print(nprob)


ASDSF_RE = re.compile(r"average standard deviation of split frequencies\s*[:=]\s*([0-9.]+)", re.I)


def cmd_asdsf(a):
    last = None
    with open(a.log, errors="replace") as fh:
        for line in fh:
            m = ASDSF_RE.search(line)
            if m:
                last = m.group(1)
    print(last if last is not None else "NA")


# ----------------------------------------------------------------------------------------------------------------
# merge of the supports
# ----------------------------------------------------------------------------------------------------------------
def canon(clade, universe, ref):
    """unrooted split: the side without the reference leaf; None if trivial"""
    side = clade & universe
    other = universe - side
    if len(side) < 2 or len(other) < 2:
        return None
    return frozenset(other) if ref in side else frozenset(side)


def split_labels(root, universe, ref):
    """canonical split -> inner-node label value (float or None), for the tree restricted to the universe"""
    sets = clade_sets(root)
    out = {}
    for v in all_inner(root):
        if v.parent is None:
            continue
        s = canon(sets[id(v)], universe, ref)
        if s is None:
            continue
        val = label_value(v)
        if s not in out or (out[s] is None and val is not None):
            out[s] = val
    return out


def pct(val, scale):
    return "%03d" % max(0, min(100, int(round(val * scale))))


def cmd_merge(a):
    specs = []                     # (method, file, scale)
    for t in a.tree:
        m = re.fullmatch(r"([^=:]+)=([^:]+):([0-9.]+)", t)
        if not m:
            sys.exit(f"tree_tools: --tree METHOD=FILE:SCALE expected, got {t}")
        specs.append((m.group(1), m.group(2), float(m.group(3))))
    trees = [(n, parse_newick(open(f).read()), sc) for n, f, sc in specs]
    topo_name, topo, _ = trees[0]
    tleaves = frozenset(leaves_below(topo))
    tsets = clade_sets(topo)
    maps = []
    for name, root, scale in trees:
        lv = frozenset(leaves_below(root))
        common = lv & tleaves
        ref = min(common) if common else None
        maps.append((name, scale, common, ref, split_labels(root, common, ref) if common else {}))
    labels = {}
    rows = []
    cid = 0
    for v in all_inner(topo):
        if v.parent is None:
            continue
        cid += 1
        clade = tsets[id(v)]
        parts = []
        for name, scale, common, ref, smap in maps:
            s = canon(clade, common, ref) if ref is not None else None
            if s is None or s not in smap:
                parts.append("XXX")
            else:
                val = smap[s]
                parts.append("---" if val is None else pct(val, scale))
        # trivial in the topology tree (e.g. the child of a rooted binary root): no label
        if canon(clade, tleaves, min(tleaves)) is None:
            continue
        lab = "/".join(parts)
        labels[id(v)] = lab
        rows.append((cid, len(clade), parts, lab, sorted(clade)))
    for v in all_inner(topo):
        v.name = ""
    open(a.out_nwk, "w").write(to_newick(topo, label=lambda v: labels.get(id(v), "")) + "\n")
    with open(a.out_tsv, "w") as fo:
        fo.write("clade\ttaxa_in_clade\t" + "\t".join(f"support_{n}" for n, *_ in maps) + "\tmerged\ttaxa\n")
        for cid, n, parts, lab, members in rows:
            fo.write(f"{cid}\t{n}\t" + "\t".join(parts) + f"\t{lab}\t{';'.join(members)}\n")
    print(len(rows))


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sp = p.add_subparsers(dest="cmd", required=True)
    n = sp.add_parser("to-nexus")
    n.add_argument("--in", dest="inp", required=True); n.add_argument("--map", required=True); n.add_argument("--out", required=True)
    n.add_argument("--ngen", default="5000000"); n.add_argument("--burnin", default="0.30"); n.add_argument("--nruns", default="2")
    n.add_argument("--nchains", default="4"); n.add_argument("--samplefreq", default="1000"); n.add_argument("--seed", default="1")
    n.add_argument("--nst", default="6"); n.add_argument("--rates", default="equal"); n.set_defaults(f=cmd_to_nexus)
    b = sp.add_parser("mb-to-newick")
    b.add_argument("--in", dest="inp", required=True); b.add_argument("--out", required=True); b.add_argument("--map")
    b.set_defaults(f=cmd_mb_to_newick)
    d = sp.add_parser("asdsf"); d.add_argument("--log", required=True); d.set_defaults(f=cmd_asdsf)
    m = sp.add_parser("merge")
    m.add_argument("--tree", action="append", required=True, help="METHOD=FILE:SCALE (scale turns the labels into percent), in the order of the output")
    m.add_argument("--out-nwk", required=True); m.add_argument("--out-tsv", required=True); m.set_defaults(f=cmd_merge)
    a = p.parse_args()
    a.f(a)


if __name__ == "__main__":
    main()
