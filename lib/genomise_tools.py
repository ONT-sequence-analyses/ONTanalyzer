#!/usr/bin/env python3
"""Helpers of the GENOMise module (called from lib/GENOMise.sh).  Standard library only (matplotlib for the dot plot).

  megan-filter    IDs of the reads MEGAN assigned to the contaminant taxa (--contam-taxa) or to anything below them
  bait-reads      reads that align to organelle references (minimap2 PAF)  -> read ID list
  extract-reads   write the reads of an ID list (or all the others with --invert)
  classify-contigs   organelle contigs -> mitochondrion / chloroplast / other (PAF against the references + Flye assembly_info)
  exclude-reads   reads that align to the assembled organelles (PAF)        -> read ID list
  compare         assembled organelle vs a reference: aligned fractions, identity, dot plot
  ncbi-fetch      download the RefSeq organelle genomes of a taxon (NCBI E-utilities)
  fasta-stats     contigs, total length, largest, N50, GC of FASTA files
  qc-summary      collect QUAST / gfastats / Inspector / BUSCO results of one assembly into a key<TAB>value table
"""
import argparse
import gzip
import json
import os
import re
import sys
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET


# ----------------------------------------------------------------------------------------------------------------
# reads
# ----------------------------------------------------------------------------------------------------------------
def open_text(path, mode="rt"):
    return gzip.open(path, mode) if path.endswith(".gz") else open(path, mode)


def read_records(path):
    """yield (header_without_marker, seq, qual-or-None) from FASTA or FASTQ (.gz ok)"""
    fh = open_text(path)
    try:
        c = fh.read(1)
        rest = fh.readline()
        if c == "@":
            hdr = rest.rstrip("\n")
            while hdr is not None:
                seq = fh.readline().rstrip("\n")
                fh.readline()
                qual = fh.readline().rstrip("\n")
                yield hdr, seq, qual
                line = fh.readline()
                hdr = line[1:].rstrip("\n") if line else None
        elif c == ">":
            hdr = rest.rstrip("\n")
            seq = []
            for line in fh:
                if line.startswith(">"):
                    yield hdr, "".join(seq), None
                    hdr = line[1:].rstrip("\n")
                    seq = []
                else:
                    seq.append(line.strip())
            yield hdr, "".join(seq), None
        else:
            sys.exit(f"genomise_tools: {path} is neither FASTA nor FASTQ")
    finally:
        fh.close()


def write_record(out, hdr, seq, qual):
    if qual is None:
        out.write(f">{hdr}\n{seq}\n")
    else:
        out.write(f"@{hdr}\n{seq}\n+\n{qual}\n")


def rid(hdr):
    return hdr.split()[0] if hdr else hdr


def load_ids(path):
    with open(path) as fh:
        return {l.split()[0] for l in fh if l.strip()}


def cmd_extract_reads(a):
    ids = load_ids(a.ids)
    n_in = n_out = 0
    with open(a.out, "w") as out:
        for hdr, seq, qual in read_records(a.inp):
            n_in += 1
            hit = rid(hdr) in ids
            if hit != a.invert:
                write_record(out, hdr, seq, qual)
                n_out += 1
    print(f"{n_in}\t{n_out}")


# ----------------------------------------------------------------------------------------------------------------
# NCBI taxonomy dump (nodes.dmp / names.dmp) helpers
# ----------------------------------------------------------------------------------------------------------------
def load_parents(nodes):
    par = {}
    with open(nodes) as fh:
        for line in fh:
            f = line.split("\t|\t")
            if len(f) >= 2:
                par[int(f[0])] = int(f[1].strip().rstrip("|").strip())
    return par


# ----------------------------------------------------------------------------------------------------------------
# contaminant taxa (--contam-taxa): reads that MEGAN assigned to one of the taxa, or to anything below them
# ----------------------------------------------------------------------------------------------------------------
def load_sci_names(names_dmp):
    d = {}
    with open(names_dmp) as fh:
        for line in fh:
            f = [x.strip() for x in line.split("|")]
            if len(f) >= 4 and f[3] == "scientific name":
                d.setdefault(f[1].lower(), int(f[0]))
    return d


def entrez_ancestors(taxids):
    """{taxid: {itself + all its ancestors}} from NCBI Taxonomy (efetch, 100 ids per request)"""
    out, ids = {}, sorted(taxids)
    for i in range(0, len(ids), 100):
        x = eutils("efetch", db="taxonomy", id=",".join(map(str, ids[i:i + 100])), retmode="xml")
        for tx in ET.fromstring(x).findall("Taxon"):
            tid = int(tx.findtext("TaxId"))
            anc = {int(t.findtext("TaxId")) for t in tx.findall("LineageEx/Taxon") if (t.findtext("TaxId") or "").isdigit()}
            anc.add(tid)
            out[tid] = anc
            for aka in (tx.findtext("AkaTaxIds") or "").split(","):      # merged / renamed taxids point to the current one
                if aka.strip().isdigit():
                    out[int(aka)] = anc
    return out


def cmd_megan_filter(a):
    """rma2info -r2c Taxonomy output (read <TAB> taxid ...)  ->  IDs of the reads assigned to the contaminant taxa (or below)"""
    global EUTILS_HINT
    EUTILS_HINT = "Give the NCBI taxonomy dump of your computer instead (--taxdump DIR, the folder with nodes.dmp and names.dmp) or give TaxIDs."
    specs = [x.strip() for x in re.split(r"[;,]", a.taxa) if x.strip()]
    if not specs:
        sys.exit("genomise_tools: --contam-taxa is empty")
    par = names = None
    if a.taxdump:
        nodes = os.path.join(a.taxdump, "nodes.dmp")
        if not os.path.isfile(nodes):
            sys.exit(f"genomise_tools: {nodes} not found (--taxdump needs the folder of taxdump.tar.gz: nodes.dmp, names.dmp)")
        par = load_parents(nodes)
        nm = os.path.join(a.taxdump, "names.dmp")
        names = load_sci_names(nm) if os.path.isfile(nm) else {}
    wanted = {}                                   # taxid -> the text the user typed
    for sp in specs:
        if re.fullmatch(r"\d+", sp):
            tid = int(sp)
        elif names is not None and sp.lower() in names:
            tid = names[sp.lower()]
        elif names is not None:
            sys.exit(f"genomise_tools: taxon '{sp}' not found in {a.taxdump}/names.dmp (scientific names only; or give its TaxID)")
        else:
            ids = [e.text for e in ET.fromstring(eutils("esearch", db="taxonomy", term=sp, retmax=1)).findall(".//IdList/Id")]
            if not ids:
                sys.exit(f"genomise_tools: NCBI taxonomy does not know '{sp}'")
            tid = int(ids[0])
        wanted[tid] = sp
    assigned = {}                                  # read -> taxid
    with open(a.r2c, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 2:
                continue
            m = re.match(r"\s*(-?\d+)", f[1])
            if m and int(m.group(1)) > 0:          # MEGAN: -1 / -2 / -3 = no hits / not assigned / low complexity
                assigned[f[0].split()[0]] = int(m.group(1))
    uniq = set(assigned.values())
    if par is not None:
        memo = {}

        def anc(t):
            if t not in memo:
                chain, cur = {t}, t
                while cur in par and par[cur] != cur and par[cur] not in chain:
                    cur = par[cur]
                    chain.add(cur)
                memo[t] = chain
            return memo[t]
        lineage = {t: anc(t) for t in uniq}
    else:
        lineage = entrez_ancestors(uniq | set(wanted)) if uniq else {}
    counts = {t: 0 for t in wanted}
    drop, unknown = [], 0
    for r, t in assigned.items():
        chain = lineage.get(t)
        if chain is None:
            unknown += 1
            continue
        hit = [w for w in wanted if w in chain]
        if hit:
            drop.append(r)
            for w in hit:
                counts[w] += 1
    with open(a.out_ids, "w") as fo:
        for r in drop:
            fo.write(r + "\n")
    with open(a.stats, "w") as st:
        st.write("contaminant_taxon\ttaxid\treads_assigned_to_it_or_below\n")
        for w, sp in wanted.items():
            st.write(f"{sp}\t{w}\t{counts[w]}\n")
        st.write(f"(all contaminant taxa)\t-\t{len(drop)}\n")
        st.write(f"(reads assigned to any taxon)\t-\t{len(assigned)}\n")
        if unknown:
            st.write(f"(reads whose taxon is unknown to the taxonomy)\t-\t{unknown}\n")
    print(len(drop))


# ----------------------------------------------------------------------------------------------------------------
# PAF helpers
# ----------------------------------------------------------------------------------------------------------------
def union_len(iv):
    """total length of the union of (start, end) intervals"""
    if not iv:
        return 0
    iv = sorted(iv)
    tot, cs, ce = 0, iv[0][0], iv[0][1]
    for s, e in iv[1:]:
        if s > ce:
            tot += ce - cs
            cs, ce = s, e
        else:
            ce = max(ce, e)
    return tot + ce - cs


def read_paf(path):
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 11:
                continue
            yield dict(q=f[0], qlen=int(f[1]), qs=int(f[2]), qe=int(f[3]), strand=f[4], t=f[5], tlen=int(f[6]),
                       ts=int(f[7]), te=int(f[8]), match=int(f[9]), block=int(f[10]))


def ref_type(tname):
    return tname.split("|", 1)[0] if "|" in tname else "ref"


def cmd_bait_reads(a):
    reads = {}
    for r in read_paf(a.paf):
        d = reads.setdefault(r["q"], dict(qlen=r["qlen"], iv=[], types={}, refs={}))
        d["iv"].append((r["qs"], r["qe"]))
        span = r["qe"] - r["qs"]
        t = ref_type(r["t"])
        d["types"][t] = d["types"].get(t, 0) + span
        d["refs"][r["t"]] = d["refs"].get(r["t"], 0) + span
    n = 0
    with open(a.out_ids, "w") as out, open(a.out_types, "w") as ty:
        ty.write("read\ttype\tbest_reference\taligned_fraction\taligned_bases\n")
        for q, d in reads.items():
            al = union_len(d["iv"])
            frac = al / d["qlen"] if d["qlen"] else 0
            if frac >= a.min_frac and al >= a.min_aln:
                t = max(d["types"], key=d["types"].get)
                best = max(d["refs"], key=d["refs"].get)
                out.write(q + "\n")
                ty.write(f"{q}\t{t}\t{best}\t{frac:.3f}\t{al}\n")
                n += 1
    print(n)


def cmd_exclude_reads(a):
    reads = {}
    for r in read_paf(a.paf):
        d = reads.setdefault(r["q"], dict(qlen=r["qlen"], iv=[], best=(0, 0.0)))
        d["iv"].append((r["qs"], r["qe"]))
        span = r["qe"] - r["qs"]
        ident = r["match"] / r["block"] if r["block"] else 0.0
        if span > d["best"][0]:
            d["best"] = (span, ident)
    n = 0
    with open(a.out_ids, "w") as out:
        for q, d in reads.items():
            frac = union_len(d["iv"]) / d["qlen"] if d["qlen"] else 0
            if frac >= a.min_frac and d["best"][1] >= a.min_ident:
                out.write(q + "\n")
                n += 1
    print(n)


# ----------------------------------------------------------------------------------------------------------------
# FASTA statistics, organelle contigs
# ----------------------------------------------------------------------------------------------------------------
def fasta_dict(path):
    d, name, seq = {}, None, []
    with open_text(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    d[name] = "".join(seq)
                name = line[1:].split()[0]
                seq = []
            else:
                seq.append(line.strip())
    if name is not None:
        d[name] = "".join(seq)
    return d


def seq_stats(seqs):
    lens = sorted((len(s) for s in seqs), reverse=True)
    tot = sum(lens)
    n50, acc = 0, 0
    for l in lens:
        acc += l
        if acc * 2 >= tot:
            n50 = l
            break
    gc = sum(s.upper().count("G") + s.upper().count("C") for s in seqs)
    acgt = sum(sum(s.upper().count(x) for x in "ACGT") for s in seqs)
    return dict(contigs=len(lens), total=tot, largest=lens[0] if lens else 0, n50=n50, gc=(100.0 * gc / acgt) if acgt else 0.0)


def cmd_fasta_stats(a):
    print("file\tcontigs\ttotal_length\tlargest\tN50\tGC_pct")
    for f in a.files:
        s = seq_stats(list(fasta_dict(f).values()))
        print(f"{f}\t{s['contigs']}\t{s['total']}\t{s['largest']}\t{s['n50']}\t{s['gc']:.2f}")


def cmd_classify_contigs(a):
    info = {}
    if a.assembly_info and os.path.exists(a.assembly_info):
        with open(a.assembly_info) as fh:
            for line in fh:
                if line.startswith("#"):
                    continue
                f = line.rstrip("\n").split("\t")
                if len(f) >= 4:
                    info[f[0]] = dict(length=int(f[1]), cov=f[2], circ=f[3])
    asm = fasta_dict(a.assembly)
    al = {}
    for r in read_paf(a.paf):
        d = al.setdefault(r["q"], dict(iv=[], types={}, refs={}, idn=[0, 0]))
        d["iv"].append((r["qs"], r["qe"]))
        t = ref_type(r["t"])
        span = r["qe"] - r["qs"]
        d["types"][t] = d["types"].get(t, 0) + span
        d["refs"][r["t"]] = d["refs"].get(r["t"], 0) + span
        d["idn"][0] += r["match"]
        d["idn"][1] += r["block"]
    os.makedirs(a.outdir, exist_ok=True)
    outs = {"mito": [], "chlo": [], "other": []}
    with open(os.path.join(a.outdir, "organelle_contigs.tsv"), "w") as tsv:
        tsv.write("contig\ttype\tlength\tcoverage\tcircular\taligned_to_references_pct\tidentity_pct\tbest_reference\n")
        for name, seq in asm.items():
            d = al.get(name)
            typ, frac, ident, best = "other", 0.0, 0.0, "-"
            if d:
                alen = union_len(d["iv"])
                frac = alen / len(seq) if seq else 0
                ident = 100.0 * d["idn"][0] / d["idn"][1] if d["idn"][1] else 0
                if frac >= a.min_frac and alen >= a.min_aln:
                    typ = max(d["types"], key=d["types"].get)
                    best = max(d["refs"], key=d["refs"].get)
            typ = typ if typ in ("mito", "chlo") else "other"
            i = info.get(name, {})
            outs[typ].append((name, seq))
            tsv.write(f"{name}\t{typ}\t{len(seq)}\t{i.get('cov', '-')}\t{i.get('circ', '-')}\t{100 * frac:.1f}\t{ident:.1f}\t{best}\n")
    names = {"mito": "mitochondrion.fasta", "chlo": "chloroplast.fasta", "other": "other_contigs.fasta"}
    for k, recs in outs.items():
        p = os.path.join(a.outdir, names[k])
        if recs:
            with open(p, "w") as fo:
                for n, s in recs:
                    fo.write(f">{n}\n" + "\n".join(s[i:i + 80] for i in range(0, len(s), 80)) + "\n")
        elif os.path.exists(p):
            os.remove(p)
    print(f"{len(outs['mito'])}\t{len(outs['chlo'])}\t{len(outs['other'])}")


# ----------------------------------------------------------------------------------------------------------------
# comparison of an assembled organelle with a user reference
# ----------------------------------------------------------------------------------------------------------------
def cmd_compare(a):
    ref = fasta_dict(a.ref)
    asm = fasta_dict(a.asm)
    rl, al = sum(len(s) for s in ref.values()), sum(len(s) for s in asm.values())
    rows = list(read_paf(a.paf))
    riv, qiv = {}, {}
    m = b = plus = minus = 0
    for r in rows:
        riv.setdefault(r["t"], []).append((r["ts"], r["te"]))
        qiv.setdefault(r["q"], []).append((r["qs"], r["qe"]))
        m += r["match"]
        b += r["block"]
        if r["strand"] == "+":
            plus += r["qe"] - r["qs"]
        else:
            minus += r["qe"] - r["qs"]
    rcov = sum(union_len(v) for v in riv.values())
    qcov = sum(union_len(v) for v in qiv.values())
    longest = max(rows, key=lambda r: r["qe"] - r["qs"]) if rows else None
    with open(a.out_tsv, "w") as fo:
        fo.write("metric\tvalue\n")
        fo.write(f"reference\t{os.path.basename(a.ref)}\nreference_length\t{rl}\nassembly\t{os.path.basename(a.asm)}\nassembly_length\t{al}\n")
        fo.write(f"alignments\t{len(rows)}\nreference_covered_pct\t{100.0 * rcov / rl if rl else 0:.2f}\n")
        fo.write(f"assembly_aligned_pct\t{100.0 * qcov / al if al else 0:.2f}\nidentity_pct\t{100.0 * m / b if b else 0:.2f}\n")
        fo.write(f"orientation\t{'same strand' if plus >= minus else 'reverse complement'}\n")
        fo.write(f"aligned_bases_plus_strand\t{plus}\naligned_bases_minus_strand\t{minus}\n")
        fo.write(f"length_difference\t{al - rl}\n")
        if longest:
            fo.write(f"longest_alignment_start_on_reference\t{longest['ts']}\nlongest_alignment_start_on_assembly\t{longest['qs']}\n")
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(figsize=(5.5, 5.5))
        roff, qoff, x0, y0 = {}, {}, 0, 0
        for n, s in ref.items():
            roff[n] = x0
            x0 += len(s)
        for n, s in asm.items():
            qoff[n] = y0
            y0 += len(s)
        for r in rows:
            xs = (roff.get(r["t"], 0) + r["ts"], roff.get(r["t"], 0) + r["te"])
            if r["strand"] == "+":
                ys = (qoff.get(r["q"], 0) + r["qs"], qoff.get(r["q"], 0) + r["qe"])
            else:
                ys = (qoff.get(r["q"], 0) + r["qe"], qoff.get(r["q"], 0) + r["qs"])
            ax.plot(xs, ys, "-", color="#1f5fbf" if r["strand"] == "+" else "#c0392b", lw=1.4)
        ax.set_xlim(0, max(x0, 1))
        ax.set_ylim(0, max(y0, 1))
        ax.set_xlabel("reference (bp)")
        ax.set_ylabel("assembly (bp)")
        ax.set_title(a.title or "assembly vs reference", fontsize=9)
        ax.plot([], [], color="#1f5fbf", label="same strand")
        ax.plot([], [], color="#c0392b", label="reverse")
        ax.legend(fontsize=7, frameon=False)
        fig.tight_layout()
        fig.savefig(a.out_png, dpi=130)
    except Exception as e:                      # the table is the result; the picture is a bonus
        sys.stderr.write(f"dot plot not drawn: {e}\n")
    print(f"{100.0 * rcov / rl if rl else 0:.1f}\t{100.0 * m / b if b else 0:.1f}")


# ----------------------------------------------------------------------------------------------------------------
# NCBI: RefSeq organelle genomes of a taxon
# ----------------------------------------------------------------------------------------------------------------
EUTILS = os.environ.get("ORGANELLE_EUTILS_URL", "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/")   # the variable is a hook for the tests
QUERIES = {
    # titles of RefSeq organelle genome records: "<organism> mitochondrion, complete genome", "... chloroplast, complete genome"
    "mito": "srcdb_refseq[PROP] AND mitochondrion[Title] AND complete genome[Title] AND 10000:3000000[SLEN]",
    "chlo": "srcdb_refseq[PROP] AND (chloroplast[Title] OR plastid[Title]) AND complete genome[Title] AND 30000:1000000[SLEN]",
}
STOP_RANKS = {"phylum", "kingdom", "superkingdom", "domain", "clade", "no rank-top"}


EUTILS_HINT = "Download the organelle genomes yourself and give them with --ref-mito / --ref-chlo."


def eutils(tool, **params):
    params.setdefault("tool", "ONTanalyzer")
    if os.environ.get("NCBI_API_KEY"):
        params["api_key"] = os.environ["NCBI_API_KEY"]
    url = EUTILS + tool + ".fcgi?" + urllib.parse.urlencode(params)
    last = None
    for attempt in range(3):
        try:
            time.sleep(0.4)
            with urllib.request.urlopen(url, timeout=60) as r:
                return r.read().decode("utf-8", "replace")
        except Exception as e:                  # network / rate limit
            last = e
            time.sleep(1.5 * (attempt + 1))
    sys.exit(f"genomise_tools: cannot reach NCBI ({last}). {EUTILS_HINT}")


def resolve_taxon(name):
    """-> list of (taxid, scientific name, rank) from the taxon itself upwards (up to phylum)"""
    if re.fullmatch(r"\d+", name.strip()):
        tid = name.strip()
    else:
        x = eutils("esearch", db="taxonomy", term=name, retmax=1)
        ids = [e.text for e in ET.fromstring(x).findall(".//IdList/Id")]
        if not ids:
            sys.exit(f"genomise_tools: NCBI taxonomy does not know '{name}'")
        tid = ids[0]
    x = eutils("efetch", db="taxonomy", id=tid, retmode="xml")
    root = ET.fromstring(x)
    tx = root.find("Taxon")
    if tx is None:
        sys.exit(f"genomise_tools: NCBI taxonomy returned nothing for taxid {tid}")
    chain = [(tx.findtext("TaxId"), tx.findtext("ScientificName"), tx.findtext("Rank"))]
    for t in reversed(tx.findall("LineageEx/Taxon")):
        chain.append((t.findtext("TaxId"), t.findtext("ScientificName"), t.findtext("Rank")))
    out = []
    for c in chain:
        out.append(c)
        if (c[2] or "") in STOP_RANKS:
            break
    return out


def cmd_ncbi_fetch(a):
    qbase = os.environ.get("ORGANELLE_QUERY_" + a.type.upper(), QUERIES[a.type])
    used = None
    ids = []
    for tid, sci, rank in resolve_taxon(a.taxon):
        term = f"txid{tid}[Organism:exp] AND {qbase}"
        x = eutils("esearch", db="nuccore", term=term, retmax=a.max)
        ids = [e.text for e in ET.fromstring(x).findall(".//IdList/Id")]
        if ids:
            used = (tid, sci, rank)
            break
    meta = dict(type=a.type, requested=a.taxon, used_taxid=used[0] if used else None, used_name=used[1] if used else None,
                used_rank=used[2] if used else None, records=len(ids))
    if not ids:
        open(a.out, "w").close()
        json.dump(meta, open(a.out + ".json", "w"))
        print("NONE")
        return
    txt = eutils("efetch", db="nuccore", id=",".join(ids), rettype="fasta", retmode="text")
    n = 0
    with open(a.out, "w") as fo:
        for line in txt.splitlines():
            if line.startswith(">"):
                acc = line[1:].split()[0]
                fo.write(f">{a.type}|{acc} {' '.join(line[1:].split()[1:])}\n")
                n += 1
            elif line.strip():
                fo.write(line.strip() + "\n")
    meta["records"] = n
    json.dump(meta, open(a.out + ".json", "w"))
    print(f"{n}\t{used[1]} ({used[2]}, taxid {used[0]})")


# ----------------------------------------------------------------------------------------------------------------
# assembly quality summary
# ----------------------------------------------------------------------------------------------------------------
def cmd_qc_summary(a):
    rows = []
    q = os.path.join(a.dir, "quast", "report.tsv")
    if os.path.exists(q):
        for line in open(q):
            f = line.rstrip("\n").split("\t")
            if len(f) >= 2 and f[0] != "Assembly":
                rows.append(("quast." + f[0], f[1]))
    g = os.path.join(a.dir, "gfastats.txt")
    if os.path.exists(g):
        for line in open(g):
            if ":" in line:
                k, v = line.split(":", 1)
                rows.append(("gfastats." + k.strip(), v.strip()))
    s = None
    for cand in (os.path.join(a.dir, "inspector", "summary_statistics"), os.path.join(a.dir, "inspector", "summary_statistics.txt")):
        if os.path.exists(cand):
            s = cand
            break
    if s:
        keep = 0
        for line in open(s):
            line = line.strip()
            if not line:
                continue
            m = re.match(r"^(.*?)(?:\t+|\s{2,}|:\s+)(\S.*)$", line)
            if m and keep < 60:
                rows.append(("inspector." + m.group(1).strip(), m.group(2).strip()))
                keep += 1
    bdir = os.path.join(a.dir, "busco")
    if os.path.isdir(bdir):
        summ = [os.path.join(bdir, f) for f in os.listdir(bdir) if f.startswith("short_summary") and f.endswith(".txt")]
        if not summ:
            for root, _, fs in os.walk(bdir):
                summ += [os.path.join(root, f) for f in fs if f.startswith("short_summary") and f.endswith(".txt")]
        for sp in sorted(summ)[:1]:
            txt = open(sp).read()
            m = re.search(r"C:([\d.]+)%\[S:([\d.]+)%,D:([\d.]+)%\],F:([\d.]+)%,M:([\d.]+)%,n:(\d+)", txt)
            if m:
                for k, v in zip(("complete", "single_copy", "duplicated", "fragmented", "missing", "n_markers"), m.groups()):
                    rows.append(("busco." + k, v))
            m2 = re.search(r"lineage dataset is:\s*(\S+)", txt)
            if m2:
                rows.append(("busco.lineage", m2.group(1)))
    with open(a.out, "w") as fo:
        fo.write("key\tvalue\n")
        for k, v in rows:
            fo.write(f"{k}\t{v}\n")
    print(len(rows))


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sp = p.add_subparsers(dest="cmd", required=True)
    mf = sp.add_parser("megan-filter")
    mf.add_argument("--r2c", required=True); mf.add_argument("--taxa", required=True); mf.add_argument("--taxdump", default="")
    mf.add_argument("--out-ids", required=True); mf.add_argument("--stats", required=True); mf.set_defaults(f=cmd_megan_filter)
    b = sp.add_parser("bait-reads")
    b.add_argument("--paf", required=True); b.add_argument("--min-frac", type=float, default=0.5); b.add_argument("--min-aln", type=int, default=1000)
    b.add_argument("--out-ids", required=True); b.add_argument("--out-types", required=True); b.set_defaults(f=cmd_bait_reads)
    e = sp.add_parser("extract-reads")
    e.add_argument("--in", dest="inp", required=True); e.add_argument("--ids", required=True); e.add_argument("--out", required=True)
    e.add_argument("--invert", action="store_true"); e.set_defaults(f=cmd_extract_reads)
    x = sp.add_parser("exclude-reads")
    x.add_argument("--paf", required=True); x.add_argument("--min-frac", type=float, default=0.9); x.add_argument("--min-ident", type=float, default=0.9)
    x.add_argument("--out-ids", required=True); x.set_defaults(f=cmd_exclude_reads)
    c = sp.add_parser("classify-contigs")
    c.add_argument("--paf", required=True); c.add_argument("--assembly", required=True); c.add_argument("--assembly-info")
    c.add_argument("--outdir", required=True); c.add_argument("--min-frac", type=float, default=0.05); c.add_argument("--min-aln", type=int, default=500)
    c.set_defaults(f=cmd_classify_contigs)
    m = sp.add_parser("compare")
    m.add_argument("--paf", required=True); m.add_argument("--ref", required=True); m.add_argument("--asm", required=True)
    m.add_argument("--out-tsv", required=True); m.add_argument("--out-png", required=True); m.add_argument("--title", default="")
    m.set_defaults(f=cmd_compare)
    n = sp.add_parser("ncbi-fetch")
    n.add_argument("--taxon", required=True); n.add_argument("--type", choices=["mito", "chlo"], required=True)
    n.add_argument("--max", type=int, default=20); n.add_argument("--out", required=True); n.set_defaults(f=cmd_ncbi_fetch)
    f = sp.add_parser("fasta-stats"); f.add_argument("files", nargs="+"); f.set_defaults(f=cmd_fasta_stats)
    q = sp.add_parser("qc-summary"); q.add_argument("--dir", required=True); q.add_argument("--out", required=True); q.set_defaults(f=cmd_qc_summary)
    a = p.parse_args()
    a.f(a)


if __name__ == "__main__":
    main()
