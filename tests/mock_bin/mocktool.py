#!/usr/bin/env python3
"""Stand-ins for dorado/samtools/porechop/NanoFilt/seqkit/blastn/nvidia-smi/blastdbcmd, used only to test the
pipeline plumbing (file naming, resume, counts). 'BAM' files here are plain text SAM-like records."""
import os, sys, random, math, re

tool = os.path.basename(sys.argv[0])
a = sys.argv[1:]


def mock_subject(acc, n=3000):
    rnd = random.Random("subj" + acc)
    return "".join(rnd.choice("ACGT") for _ in range(n))

_COMP = str.maketrans("ACGTacgt", "TGCAtgca")
def rc(s): return s.translate(_COMP)[::-1]

def phred_mean(q):
    e = sum(10 ** (-(ord(c) - 33) / 10) for c in q) / max(len(q), 1)
    return -10 * math.log10(e)

def read_fastq(fh):
    while True:
        h = fh.readline()
        if not h: return
        s = fh.readline().rstrip("\n"); fh.readline(); q = fh.readline().rstrip("\n")
        yield h.rstrip("\n"), s, q

def sam_records(path):
    fh = sys.stdin if path in (None, "-") else open(path)
    for line in fh:
        yield line.rstrip("\n")

if "--version" in a or a[:1] == ["-version"] or a[:1] == ["version"] or (tool == "dorado" and a[:1] == ["--version"]):
    print(f"{tool} 0.0-mock"); sys.exit(0)

if tool == "nvidia-smi":
    print("GPU 0: Mock GPU (UUID: GPU-mock)"); sys.exit(0)
if tool == "blastdbcmd" and "-entry_batch" in a and "%a %T" in a:      # accession -> TaxID
    for l in open(a[a.index("-entry_batch") + 1]):
        acc = l.split()[0] if l.strip() else ""
        if acc.startswith("MK00000"): print(f"{acc.split('.')[0]}.1 {1000 + int(acc[7])}")
        elif acc: sys.stderr.write(f"Error: Skipped {acc}\n")
    sys.exit(0)

if tool == "blastdbcmd" and "-entry_batch" in a:
    for l in open(a[a.index("-entry_batch") + 1]):
        if not l.strip(): continue
        acc, rng = l.split()[:2]; lo, hi = map(int, rng.split("-"))
        if acc not in ("SUBJ1.1", "SUBJ2.1", "SUBJ3.1"):
            sys.stderr.write(f"BLAST Database error: mock: {acc} not found\n"); continue
        sq = mock_subject(acc)[lo - 1:hi]
        print(f">{acc}:{lo}-{hi} Mock organism {acc} 16S ribosomal RNA gene\n{sq}")
    sys.exit(0)
if tool == "blastdbcmd":
    sys.exit(0)

if tool == "dorado":
    sub = a[0]
    if sub in ("duplex", "basecaller"):
        # args: <model> <pod5 dir> [--kit-name KIT] ; pod5 "files" are text: read_id<TAB>barcode
        pdir = a[2]
        if sub == "duplex" and os.environ.get("MOCK_DUPLEX_ARGS"): open(os.environ["MOCK_DUPLEX_ARGS"], "a").write(" ".join(a) + "\n")
        crash = os.environ.get("MOCK_DUPLEX_CRASH")      # "<text in the pod5 path>"  or  "<text>:once" (only the first call crashes)
        if sub == "duplex" and crash:
            pat, _, mode = crash.partition(":")
            marker = os.environ.get("MOCK_DUPLEX_MARK", "/tmp/mock_duplex_crashed") + "." + re.sub(r"\W", "_", pat)
            if pat in pdir and not (mode == "once" and os.path.exists(marker)):
                open(marker, "w").write("x")
                if "--batchsize" in a and mode == "smallbatch": pass          # a smaller batch size 'fixes' it
                else:
                    sys.stderr.write("mock dorado: about to crash\n"); sys.stderr.flush()
                    import signal; os.kill(os.getpid(), signal.SIGSEGV)
        ids = []
        for root, _, fs in os.walk(pdir):
            for f in sorted(fs):
                if f.endswith(".pod5"):
                    ids += [l.rstrip("\n").split("\t") for l in open(os.path.join(root, f)) if l.strip()]
        print("@HD\tVN:1.6"); print("@RG\tID:mock")
        for rid, bc in ids:
            rng = random.Random(rid)
            L = rng.randint(300, 3000)
            qv = rng.randint(8, 34)
            seq = "".join(rng.choice("ACGT") for _ in range(L))
            qual = "".join(chr(33 + max(2, min(40, qv + rng.randint(-3, 3)))) for _ in range(L))
            tags = []
            if sub == "basecaller" and "--kit-name" in a: tags.append(f"BC:Z:barcode{bc}")
            if sub == "duplex": tags.append("dx:i:%d" % (-1 if bc == "05" else rng.choice([1, 1, 0, -1])))
            print("\t".join([rid, "4", "*", "0", "0", "*", "*", "0", "0", seq, qual] + tags))
        sys.exit(0)
    if sub == "demux":
        outdir = a[a.index("--output-dir") + 1]; src = a[-1]
        kit = a[a.index("--kit-name") + 1] if "--kit-name" in a else "SQK-MOCK"
        fq = "--emit-fastq" in a; ext = "fastq" if fq else "bam"
        classify_tags_only = "--no-classify" in a
        os.makedirs(outdir, exist_ok=True); outs = {}
        nested = os.environ.get("MOCK_DEMUX_NESTED") == "1"   # newer dorado: tree derived from the BAM's run info
        recs = []
        if src.endswith((".fastq", ".fq")):
            for h, sq, ql in read_fastq(open(src)): recs.append((h[1:].split()[0], sq, ql, ""))
        else:
            for line in open(src):
                if line.startswith("@"): continue
                f = line.rstrip("\n").split("\t"); recs.append((f[0], f[9], f[10], line))
        n = 0
        for rid, sq, ql, raw in recs:
            n += 1
            bc = [f for f in raw.split("\t") if f.startswith("BC:Z:")]
            if bc: b = bc[0][5:]
            elif not classify_tags_only and "-uuid-" in rid and rid.split("-")[0].isdigit(): b = "barcode" + rid.split("-")[0]
            else: b = "unclassified"
            if nested:                                        # two batch files per barcode
                d = os.path.join(outdir, "exp1", "sampleA", "20250101_1200_X1_PAA123_abcd1234", "bam_pass", b)
                os.makedirs(d, exist_ok=True)
                name = os.path.join(d, f"PAA123_pass_{b}_abcd1234_ef56_{n % 2}.{ext}")
            else:
                name = os.path.join(outdir, f"{kit}_{b}.{ext}" if b != "unclassified" else f"unclassified.{ext}")
            if name not in outs: outs[name] = open(name, "w")
            if fq: outs[name].write(f"@{rid}\n{sq}\n+\n{ql}\n")
            else: outs[name].write(raw)
        for f in outs.values(): f.close()
        sys.exit(0)
    if sub == "trim":
        if "--sequencing-kit" not in a or not a[a.index("--sequencing-kit") + 1].startswith("SQK-"):
            sys.exit("mock dorado trim: --sequencing-kit <kit> missing")
        if "--no-trim-primers" not in a: sys.exit("mock dorado trim: pipeline must pass --no-trim-primers")
        if a[-1].endswith((".fastq", ".fq")):               # FASTQ in -> FASTQ out
            sys.stdout.write(open(a[-1]).read()); sys.exit(0)
        if a[-1].endswith(".gz"):
            sys.exit("mock dorado trim: gz input not accepted (the pipeline must pass plain FASTQ)")
        for line in sam_records(a[-1]):
            if line.startswith("@"): continue
            f = line.split("\t"); print(f"@{f[0]}\n{f[9]}\n+\n{f[10]}")
        sys.exit(0)
    if sub == "summary":
        print("filename\tread_id\tsequence_length_template")
        for line in sam_records(a[-1]):
            if not line.startswith("@"): f = line.split("\t"); print(f"x\t{f[0]}\t{len(f[9])}")
        sys.exit(0)
    sys.exit(f"mock dorado: unsupported subcommand {sub}")

if tool == "samtools":
    if a[0] == "--version": print("samtools 0.0-mock"); sys.exit(0)
    if a[0] == "cat":                                   # samtools cat -o OUT in1 in2 ...
        out = a[a.index("-o") + 1]; ins = [x for x in a[1:] if x != "-o" and x != out]
        with open(out, "w") as fo:
            for f in ins:
                for line in open(f): fo.write(line)
        sys.exit(0)
    assert a[0] == "view"
    count = "-c" in a; out = None; files = []
    i = 1
    while i < len(a):
        if a[i] == "-h": i += 1; continue
        if a[i] in ("-@", "-O"): i += 2; continue
        if a[i] == "-o": out = a[i + 1]; i += 2; continue
        if a[i] == "-c": i += 1; continue
        files.append(a[i]); i += 1
    recs = [l for l in sam_records(files[0] if files else "-") if l and not l.startswith("@")]
    if count: print(len(recs)); sys.exit(0)
    data = "".join(r + "\n" for r in recs)
    (open(out, "w") if out else sys.stdout).write(data)
    sys.exit(0)

if tool == "porechop":
    src = a[a.index("-i") + 1]; dst = a[a.index("-o") + 1]
    open(dst, "w").write(open(src).read()); sys.exit(0)

if tool == "NanoFilt":
    g = lambda f, d=None: a[a.index(f) + 1] if f in a else d
    minl, minq = int(g("-l", 0)), float(g("-q", 0)); mingc, maxgc = float(g("--minGC", 0)), float(g("--maxGC", 1))
    src = [x for x in a if os.path.isfile(x)][-1]
    for h, s, q in read_fastq(open(src)):
        gc = (s.count("G") + s.count("C")) / max(len(s), 1)
        if len(s) >= minl and phred_mean(q) >= minq and mingc <= gc <= maxgc:
            print(f"{h}\n{s}\n+\n{q}")
    sys.exit(0)

if tool == "seqkit" and a[0] == "grep":          # seqkit grep [-v] -f IDS FILE  (IDs = first word of the header), result on stdout
    if os.environ.get("MOCK_SEQKIT_ARGS"): open(os.environ["MOCK_SEQKIT_ARGS"], "a").write(" ".join(a) + "\n")
    if os.environ.get("MOCK_SEQKIT_FAIL"): sys.exit("mock seqkit: simulated failure")
    inv = "-v" in a; ids = {l.strip() for l in open(a[a.index("-f") + 1]) if l.strip()}
    src = [x for x in a[1:] if os.path.isfile(x) and x != a[a.index("-f") + 1]][-1]
    import gzip
    fh = gzip.open(src, "rt") if src.endswith(".gz") else open(src)
    first = fh.read(1); fh.seek(0)
    if first == "@":
        while True:
            h = fh.readline()
            if not h: break
            rec = h + fh.readline() + fh.readline() + fh.readline()
            if (h[1:].split()[0] in ids) != inv: sys.stdout.write(rec)
    else:
        rec, keep = "", None
        for line in fh:
            if line.startswith(">"):
                if rec and keep: sys.stdout.write(rec)
                rec = line; keep = (line[1:].split()[0] in ids) != inv
            else: rec += line
        if rec and keep: sys.stdout.write(rec)
    sys.exit(0)

if tool == "seqkit":
    assert a[0] == "stats"
    out = a[a.index("-o") + 1]; files = [x for x in a[1:] if x.endswith(".fastq")]
    cols = "file format type num_seqs sum_len min_len avg_len max_len Q1 Q2 Q3 sum_gap N50 N50_num Q20(%) Q30(%) AvgQual GC(%)".split()
    rows = ["\t".join(cols)]
    for f in files:
        recs = list(read_fastq(open(f))); L = sorted(len(s) for _, s, _ in recs) or [0]
        tot = sum(L); n = len(recs)
        run = 0; n50 = 0; n50n = 0
        for k, l in enumerate(sorted(L, reverse=True), 1):
            run += l
            if run >= tot / 2: n50, n50n = l, k; break
        allq = [ord(c) - 33 for _, _, q in recs for c in q]
        q20 = 100 * sum(x >= 20 for x in allq) / max(len(allq), 1); q30 = 100 * sum(x >= 30 for x in allq) / max(len(allq), 1)
        gc = 100 * sum(s.count("G") + s.count("C") for _, s, _ in recs) / max(tot, 1)
        aq = sum(phred_mean(q) for _, _, q in recs) / max(n, 1)
        rows.append("\t".join(map(str, [f, "FASTQ", "DNA", n, tot, L[0], f"{tot/max(n,1):.1f}", L[-1], L[len(L)//4], L[len(L)//2], L[3*len(L)//4],
                                        0, n50, n50n, f"{q20:.2f}", f"{q30:.2f}", f"{aq:.2f}", f"{gc:.2f}"])))
    open(out, "w").write("\n".join(rows) + "\n"); sys.exit(0)

if tool == "blastn":
    g = lambda f: a[a.index(f) + 1]
    q, out = g("-query"), g("-out")
    open(os.environ.get("MOCK_BLAST_ARGS", "/tmp/blast_args.txt"), "a").write(" ".join(a) + "\n")
    if os.environ.get("MOCK_BLAST_FAIL") and os.environ["MOCK_BLAST_FAIL"] in q: sys.exit(1)
    ofm = g("-outfmt")
    if ofm.split()[0] == "6":
        cols = ofm.split()[1:]
        recs, h, sq = [], None, []
        for l in open(q):
            if l.startswith(">"):
                if h is not None: recs.append((h, "".join(sq)))
                h, sq = l[1:].split()[0], []
            else: sq.append(l.strip())
        if h is not None: recs.append((h, "".join(sq)))
        accs = ["SUBJ1.1", "SUBJ2.1", "SUBJ3.1"]; SL = 3000
        subs = {x: mock_subject(x, SL) for x in accs}
        with open(out, "w") as fo:
            for qid, qs in recs:
                qs = qs.upper(); ql = len(qs)
                if ql < 40: continue
                anchor = qs[ql // 2: ql // 2 + 25]; found = None
                for acc in accs[:2]:
                    for strand, ref in (("plus", subs[acc]), ("minus", rc(subs[acc]))):
                        j = ref.find(anchor)
                        if j >= 0: found = (acc, strand, ref, j); break
                    if found: break
                if not found: continue
                acc, strand, ref, j = found
                i0 = ql // 2
                ls = i0
                while ls > 0 and j - (i0 - ls) - 1 >= 0 and qs[ls - 1] == ref[j - (i0 - ls) - 1]: ls -= 1
                le = i0 + 25
                while le < ql and j + (le - i0) < len(ref) and qs[le] == ref[j + (le - i0)]: le += 1
                qstart, qend = ls + 1, le
                rs = j - (i0 - ls) + 1; re_ = j + (le - i0)            # 1-based on `ref`
                if strand == "plus": sstart, send = rs, re_
                else: sstart, send = SL - rs + 1, SL - re_ + 1       # back to the real subject
                alnlen = qend - qstart + 1
                rows = []
                if os.environ.get("MOCK_BLAST_DECOY", "1") == "1":   # a weaker hit listed first: the best bitscore must win
                    rows.append({"qseqid": qid, "sseqid": "SUBJ3.1", "qstart": 1, "qend": 20, "sstart": 1, "send": 20, "qlen": ql,
                                 "slen": SL, "bitscore": 10.0, "evalue": "1e-3", "length": 20, "pident": "100.0"})
                rows.append({"qseqid": qid, "sseqid": acc, "qstart": qstart, "qend": qend, "sstart": sstart, "send": send, "qlen": ql,
                             "slen": SL, "bitscore": 2.0 * alnlen, "evalue": "1e-50", "length": alnlen, "pident": "100.0"})
                for r in rows: fo.write("\t".join(str(r[c]) for c in cols) + "\n")
        sys.exit(0)
    heads = [l[1:].rstrip("\n") for l in open(q) if l.startswith(">")]
    with open(out, "w") as fh:
        fh.write('<?xml version="1.0"?>\n<!DOCTYPE BlastOutput PUBLIC "-//NCBI//NCBI BlastOutput/EN" "NCBI_BlastOutput.dtd">\n<BlastOutput><BlastOutput_program>blastn</BlastOutput_program><BlastOutput_iterations>\n')
        for i, h in enumerate(heads, 1):
            k = i % 3 + 1
            acc = "ZZ999999" if i % 7 == 0 else f"MK00000{k}"          # ZZ999999 is not in the mock database
            hits = "" if i % 5 == 0 else (f"<Hit><Hit_num>1</Hit_num><Hit_id>ref|{acc}.1|</Hit_id><Hit_def>mock hit {k}</Hit_def>"
                                          f"<Hit_accession>{acc}</Hit_accession></Hit>")
            fh.write(f"<Iteration><Iteration_iter-num>{i}</Iteration_iter-num><Iteration_query-ID>Query_{i}</Iteration_query-ID>"
                     f"<Iteration_query-def>{h}</Iteration_query-def><Iteration_query-len>100</Iteration_query-len><Iteration_hits>{hits}</Iteration_hits></Iteration>\n")
        fh.write("</BlastOutput_iterations></BlastOutput>\n")
    sys.exit(0)

if tool == "pod5":
    assert a[0] == "subset", a
    pdir = a[1]; csv = a[a.index("--csv") + 1]; outd = a[a.index("--output") + 1]
    want = {}
    for l in open(csv).read().splitlines()[1:]:
        fn, rid = l.split(","); want.setdefault(fn, set()).add(rid)
    have = {}
    for root, _, fs in os.walk(pdir):
        for f in fs:
            if f.endswith(".pod5"):
                for l in open(os.path.join(root, f)):
                    if l.strip(): rid, bc = l.rstrip("\n").split("\t"); have[rid] = bc
    os.makedirs(outd, exist_ok=True)
    for fn, ids in want.items():
        with open(os.path.join(outd, fn), "w") as fo:
            for rid in sorted(ids):
                if rid in have: fo.write(f"{rid}\t{have[rid]}\n")
    sys.exit(0)

if tool == "mocktool.py" and a[:1] == ["mkpod5"]:      # mocktool.py mkpod5 DIR  -> mock pod5 files
    d = a[1]; os.makedirs(d, exist_ok=True)
    spec = {"01": 60, "03": 40, "05": 6, "07": 25}     # barcode gap (02,04,06) + one barcode with only parent reads
    kit_less = len(a) > 2 and a[2] == "nobarcode"
    for i, (bc, n) in enumerate(spec.items()):
        with open(os.path.join(d, f"batch{i}.pod5"), "w") as fo:
            for j in range(n):
                fo.write(f"{bc}-uuid-{j:04d}\t{'00' if kit_less else bc}\n")
    sys.exit(0)

if tool == "flye":
    types = {"--nano-hq", "--nano-raw", "--nano-corr", "--pacbio-raw", "--pacbio-hifi", "--pacbio-corr"}
    files, out, threads, iters, meta, resume, rtype, i = [], None, None, None, False, False, None, 0
    while i < len(a):
        x = a[i]
        if x in types: rtype = x; i += 1; continue
        if x in ("--out-dir", "-o"): out = a[i+1]; i += 2; continue
        if x in ("--threads", "-t"): threads = a[i+1]; i += 2; continue
        if x in ("-i", "--iterations"): iters = a[i+1]; i += 2; continue
        if x == "--meta": meta = True; i += 1; continue
        if x == "--resume": resume = True; i += 1; continue
        if x.startswith("-"): i += 1; continue
        files.append(x); i += 1
    if os.environ.get("MOCK_FLYE_ARGS"):
        with open(os.environ["MOCK_FLYE_ARGS"], "a") as fh:
            fh.write(f"{rtype} files={len(files)} out={out} threads={threads} i={iters} meta={meta} resume={resume} names={','.join(os.path.basename(f) for f in files)}\n")
    if not out or not files or not rtype: sys.exit("mock flye: bad arguments")
    fail = os.environ.get("MOCK_FLYE_FAIL")
    if fail and fail in out: sys.exit("mock flye: simulated failure")
    import gzip
    nreads = 0
    for f in files:
        op = gzip.open if f.endswith(".gz") else open
        with op(f, "rt") as fh:
            first = fh.readline()
            n = 1 if first.startswith(">") else 0
            for line in fh:
                if line.startswith(">"): n += 1
            nreads += n if first.startswith(">") else 0
            if not first.startswith(">"):
                fh.seek(0); nreads += sum(1 for _ in fh) // 4
    os.makedirs(out, exist_ok=True)
    open(os.path.join(out, "params.json"), "w").write("{}")
    open(os.path.join(out, "flye.log"), "w").write("mock flye\n")
    k = max(1, min(3, nreads // 2))
    # read names: reads called *mito* / *chlo* make an organelle-like assembly (contig_mito_1 / contig_chlo_1)
    kinds = {"mito": 0, "chlo": 0, "other": 0}
    for f in files:
        op = gzip.open if f.endswith(".gz") else open
        with op(f, "rt") as fh:
            ln = 0
            for line in fh:
                ln += 1
                if line.startswith(">") or (not line.startswith(">") and ln % 4 == 1 and line.startswith("@")):
                    nm = line[1:].split()[0]
                    kinds["mito" if "mito" in nm else ("chlo" if "chlo" in nm else "other")] += 1
    if os.environ.get("MOCK_FLYE_READS"):
        with open(os.environ["MOCK_FLYE_READS"], "a") as fh:
            fh.write(f"{out} mito={kinds['mito']} chlo={kinds['chlo']} other={kinds['other']} numt={0}\n")
    # organelle-like read set: one contig per organelle kind that has >= 2 reads (contig_mito_1, contig_chlo_1), else ordinary contigs
    org = [kd for kd in ("mito", "chlo") if kinds[kd] >= 2 and kinds[kd] * 2 >= kinds["other"]]
    contigs = []
    if org: contigs = [(f"contig_{kd}_1", 5000 if kd == "mito" else 8000, "Y") for kd in org]
    else: contigs = [(f"contig_{c}", 1000 * (k - c + 2), "Y" if c == 1 else "N") for c in range(1, k + 1)]
    with open(os.path.join(out, "assembly.fasta"), "w") as fa, open(os.path.join(out, "assembly_info.txt"), "w") as inf:
        inf.write("#seq_name\tlength\tcov.\tcirc.\trepeat\tmult.\talt_group\tgraph_path\n")
        for c, (nm, L, circ) in enumerate(contigs, 1):
            fa.write(f">{nm}\n{'ACGT' * (L // 4)}\n")
            inf.write(f"{nm}\t{L}\t{10 * c}\t{circ}\tN\t1\t*\t{c}\n")
    sys.exit(0)

if tool == "cd-hit-est":
    if "-h" in a: print("CD-HIT mock"); sys.exit(0)
    g = lambda f: a[a.index(f) + 1]
    recs, h, sq = [], None, []
    for l in open(g("-i")):
        if l.startswith(">"):
            if h is not None: recs.append((h, "".join(sq)))
            h, sq = l[1:].strip(), []
        else: sq.append(l.strip())
    if h is not None: recs.append((h, "".join(sq)))
    order = sorted(range(len(recs)), key=lambda i: (-len(recs[i][1]), i))
    reps, members = [], {}
    for i in order:
        nm, s_ = recs[i]; hit = None
        for r in reps:
            rs = recs[r][1]
            if s_ in rs: hit = (r, "+"); break
            if rc(s_) in rs: hit = (r, "-"); break
        if hit: members[hit[0]].append((i, hit[1]))
        else: reps.append(i); members[i] = []
    with open(g("-o"), "w") as fo:
        for r in reps: fo.write(f">{recs[r][0]}\n{recs[r][1]}\n")
    with open(g("-o") + ".clstr", "w") as fc:
        for c, r in enumerate(reps):
            fc.write(f">Cluster {c}\n0\t{len(recs[r][1])}nt, >{recs[r][0]}... *\n")
            for k, (m, st) in enumerate(members[r], 1): fc.write(f"{k}\t{len(recs[m][1])}nt, >{recs[m][0]}... at {st}/100.00%\n")
    sys.exit(0)

if tool == "mafft":
    fa = a[-1]; recs, h, sq = [], None, []
    for l in open(fa):
        if l.startswith(">"):
            if h is not None: recs.append((h, "".join(sq)))
            h, sq = l[1:].strip(), []
        else: sq.append(l.strip())
    if h is not None: recs.append((h, "".join(sq)))
    if "--adjustdirection" not in a: sys.stderr.write("mock mafft: expected --adjustdirection\n")
    if os.environ.get("MOCK_MAFFT_REFSHIFT"):        # first query starts N columns later than the others
        recs = [(h, "-" * int(os.environ["MOCK_MAFFT_REFSHIFT"]) + s_ if h == "Q_q1" else s_) for h, s_ in recs]
    if os.environ.get("MOCK_MAFFT_GAPPY"):           # one database hit that is mostly gaps in the first query's span
        recs = [(h, "-" * 95 + s_[95:] if h.startswith("H_SUBJ1") else s_) for h, s_ in recs]
    W = max(len(s_) for _, s_ in recs)
    for k, (h, s_) in enumerate(recs):
        pre = "_R_" if os.environ.get("MOCK_MAFFT_REVERSE") and k == 1 else ""
        print(f">{pre}{h}\n{s_.lower().ljust(W, '-')}")
    sys.exit(0)

if tool == "fastme":
    g = lambda f: a[a.index(f) + 1]
    if os.environ.get("MOCK_FASTME_ARGS"): open(os.environ["MOCK_FASTME_ARGS"], "a").write(" ".join(a) + "\n")
    lines = open(g("-i")).read().split("\n")
    n = int(lines[0].split()[0]); names = [l.split()[0] for l in lines[1:1 + n]]
    if n < 4: sys.exit("mock fastme: needs >= 4 taxa")
    if not any(x.startswith("-d") for x in a): sys.exit("mock fastme: no -d<model>: the file would be read as a distance matrix")
    if any(len(x) > 10 for x in names): sys.exit("mock fastme: taxon name longer than 10 characters")
    if os.environ.get("MOCK_FASTME_NO_T") and "-T" in a: sys.exit("mock fastme: -T not supported (single-thread build)")
    t = "(" + names[0] + ":-0.0123," + names[1] + ":0.000000,(" + ",".join(f"{x}:{0.05 * (k + 1):.2f}" for k, x in enumerate(names[2:])) + ")" + (str(int(int(a[a.index("-b") + 1]) * 0.947)) if "-b" in a else "") + ":0.03);"
    open(g("-o"), "w").write(t + "\n"); sys.exit(0)

# ----------------------------------------------------------------------------------------------------------------
# tools added for ONTanalyzer 1.0.0: minimap2, quast.py, gfastats, inspector.py, busco, raxml-ng, mb
# ----------------------------------------------------------------------------------------------------------------
def fa_records(path):
    import gzip
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as fh:
        first = fh.read(1); fh.seek(0)
        if first == ">":
            name, seq = None, []
            for line in fh:
                if line.startswith(">"):
                    if name is not None: yield name, "".join(seq)
                    name, seq = line[1:].split()[0], []
                else: seq.append(line.strip())
            if name is not None: yield name, "".join(seq)
        elif first == "@":
            while True:
                h = fh.readline()
                if not h: return
                sq = fh.readline().strip(); fh.readline(); fh.readline()
                yield h[1:].split()[0], sq

if tool == "minimap2":
    # minimap2 [-x P] [-c] [-t N] REF QUERY : a PAF written from the NAMES of the query sequences
    #   *mito*  -> the whole sequence, identity 0.97, on a reference called mito|... (or containing 'mito')
    #   *chlo*  -> same with chlo
    #   *numt*  -> only 40 % of the read on the mito reference (identity 0.95)   (a nuclear copy of organelle DNA)
    if "-d" in a:                                       # minimap2 -x map-ont -d OUT.mmi REF.fa : the 'index' is a copy of the FASTA
        import shutil
        if os.environ.get("MOCK_MINIMAP2_ARGS"): open(os.environ["MOCK_MINIMAP2_ARGS"], "a").write(" ".join(a) + "\n")
        if os.environ.get("MOCK_MINIMAP2_INDEXFAIL"): sys.exit("mock minimap2: simulated index failure")
        shutil.copy(a[-1], a[a.index("-d") + 1]); sys.exit(0)
    pos, i = [], 0
    while i < len(a):
        if a[i] in ("-x", "-t", "-k", "-w", "-N", "-f", "-r", "-g", "-z", "-A", "-B", "-O", "-E", "-s", "-u", "-I"): i += 2; continue
        if a[i].startswith("-"): i += 1; continue
        pos.append(a[i]); i += 1
    if os.environ.get("MOCK_MINIMAP2_ARGS"): open(os.environ["MOCK_MINIMAP2_ARGS"], "a").write(" ".join(a) + "\n")
    if os.environ.get("MOCK_MINIMAP2_FAIL") and os.environ["MOCK_MINIMAP2_FAIL"] in " ".join(a): sys.exit("mock minimap2: simulated failure")
    ref, qry = pos[-2], pos[-1]
    refs = [(n, len(sq)) for n, sq in fa_records(ref)]
    def pick(kind):
        c = [r for r in refs if r[0].startswith(kind + "|")] or [r for r in refs if kind in r[0]]
        return c[0] if c else None
    # contaminant tests (--contam-fasta), driven by the read NAME, on the first / second sequence of the contaminant FASTA:
    #   *cfull*  whole read, identity 0.95, MAPQ 60   -> removed          *cpart*  30 % of the read -> kept
    #   *clow*   whole read, identity 0.70            -> kept (identity)  *cmapq*  whole read, MAPQ 5 -> kept
    #   *cmulti* two hits of 30 % each (two contaminant sequences) -> removed    *cnoc*  whole read, but PAF 10/11 are anchor counts (only exact with -c)
    withc = "-c" in a
    for q, sq in fa_records(qry):
        L = len(sq)
        hits = []
        if "cfull" in q: hits = [(0, L, 0.95, 60)]
        elif "cpart" in q: hits = [(0, int(L * 0.3), 0.95, 60)]
        elif "clow" in q: hits = [(0, L, 0.70, 60)]
        elif "cmapq" in q: hits = [(0, L, 0.95, 5)]
        elif "cmulti" in q: hits = [(0, int(L * 0.3), 0.95, 60, 0), (int(L * 0.5), int(L * 0.8), 0.95, 60, 1)]
        elif "cnoc" in q: hits = [(0, L, 0.95 if withc else 0.40, 60)]
        for h in hits:
            t = refs[h[4] if len(h) > 4 and len(refs) > h[4] else 0]
            span = h[1] - h[0]; mt = int(span * h[2])
            print("\t".join(map(str, [q, L, h[0], h[1], "+", t[0], t[1], 0, min(span, t[1]), mt, span, h[3]])))
        for kind in (() if hits else ("mito", "chlo", "numt")):
            if kind in q:
                t = pick("mito" if kind == "numt" else kind)
                if not t: break
                span, ident = (L, 0.97) if kind != "numt" else (max(1, int(L * 0.4)), 0.95)
                span = min(span, t[1])
                blk = span; mt = int(blk * ident)
                print("\t".join(map(str, [q, L, 0, span, "+", t[0], t[1], 0, span, mt, blk, 60])))
                break
    sys.exit(0)

if tool == "quast.py":
    g = lambda f: a[a.index(f) + 1]
    if os.environ.get("MOCK_QUAST_ARGS"): open(os.environ["MOCK_QUAST_ARGS"], "a").write(" ".join(a) + "\n")
    asm = a[0]; out = g("-o"); os.makedirs(out, exist_ok=True)
    recs = list(fa_records(asm)); L = sorted((len(s) for _, s in recs), reverse=True)
    rows = [("# contigs", len(L)), ("Largest contig", L[0] if L else 0), ("Total length", sum(L)), ("N50", L[0] if L else 0), ("GC (%)", "50.00")]
    if "-r" in a: rows += [("Reference length", sum(len(s) for _, s in fa_records(g("-r")))), ("Genome fraction (%)", "97.5"), ("NGA50", L[0] if L else 0)]
    with open(os.path.join(out, "report.tsv"), "w") as fo:
        fo.write("Assembly\t" + os.path.basename(asm).rsplit(".", 1)[0] + "\n")
        for k, v in rows: fo.write(f"{k}\t{v}\n")
    sys.exit(0)

if tool == "gfastats":
    recs = list(fa_records(a[0])); L = sorted((len(s) for _, s in recs), reverse=True)
    print(f"# contigs: {len(L)}\nTotal contig length: {sum(L)}\nLargest contig: {L[0] if L else 0}\nContig N50: {L[0] if L else 0}\nGC content %: 50.0")
    sys.exit(0)

if tool == "inspector.py":
    g = lambda f: a[a.index(f) + 1]
    if os.environ.get("MOCK_INSPECTOR_ARGS"): open(os.environ["MOCK_INSPECTOR_ARGS"], "a").write(" ".join(a) + "\n")
    out = g("-o"); os.makedirs(out, exist_ok=True)
    with open(os.path.join(out, "summary_statistics"), "w") as fo:
        fo.write("Statics of contigs:\nNumber of contigs\t%d\nAssembly QV\t32.1\nRead to Contig alignment rate\t98.2\n" % len(list(fa_records(g("-c")))))
    sys.exit(0)

if tool == "busco":
    g = lambda f: a[a.index(f) + 1]
    if os.environ.get("MOCK_BUSCO_ARGS"): open(os.environ["MOCK_BUSCO_ARGS"], "a").write(" ".join(a) + "\n")
    if os.environ.get("MOCK_BUSCO_FAIL"): sys.exit("mock busco: no internet")
    lin = g("-l") if "-l" in a else "auto_odb10"
    out = os.path.join(g("--out_path"), g("-o")); os.makedirs(out, exist_ok=True)
    with open(os.path.join(out, f"short_summary.specific.{lin}.{g('-o')}.txt"), "w") as fo:
        fo.write(f"# BUSCO version is: 6.0.0-mock\n# The lineage dataset is: {lin} (Creation date: 2024-01-08, number of genomes: 10, number of BUSCOs: 758)\n"
                 "\t***** Results: *****\n\n\tC:96.0%[S:94.0%,D:2.0%],F:1.5%,M:2.5%,n:758\t\n")
    sys.exit(0)

if tool == "raxml-ng":
    g = lambda f: a[a.index(f) + 1]
    if os.environ.get("MOCK_RAXML_ARGS"): open(os.environ["MOCK_RAXML_ARGS"], "a").write(" ".join(a) + "\n")
    if os.environ.get("MOCK_RAXML_FAIL"): sys.exit("mock raxml-ng: simulated failure")
    if os.environ.get("MOCK_RAXML_NO_THREADS") and g("--threads") != "1": sys.exit("mock raxml-ng: this many threads not possible")
    lines = open(g("--msa")).read().split("\n"); n = int(lines[0].split()[0]); names = [l.split()[0] for l in lines[1:1 + n]]
    pre = g("--prefix")
    sup = "91" if "--all" in a else ""; sup2 = "62" if "--all" in a else ""
    inner = (",".join(f"{x}:0.04" for x in names[3:]) + f")" + sup2 + ":0.03") if len(names) > 4 else ""
    if len(names) > 4: t = f"({names[0]}:0.1,{names[1]}:0.1,({names[2]}:0.05,({inner}){sup}:0.02);"
    else: t = f"({names[0]}:0.1,{names[1]}:0.1,({','.join(x + ':0.05' for x in names[2:])}){sup}:0.02);"
    open(pre + ".raxml.bestTree", "w").write(t.replace(")91", ")").replace(")62", ")") + "\n")
    if "--all" in a: open(pre + ".raxml.support", "w").write(t + "\n")
    open(pre + ".raxml.log", "w").write("mock raxml-ng\n")
    sys.exit(0)

if tool == "mb":
    if not a:                                             # `echo "quit;" | mb`  -> version banner
        print("MrBayes v3.2.7-mock"); sys.exit(0)
    if os.environ.get("MOCK_MB_ARGS"): open(os.environ["MOCK_MB_ARGS"], "a").write(" ".join(a) + "\n")
    if os.environ.get("MOCK_MB_FAIL"): sys.exit("mock mb: simulated failure")
    txt = open(a[-1]).read()
    m = re.search(r"matrix\s*(.*?)\s*;", txt, re.S | re.I); names = [l.split()[0] for l in m.group(1).split("\n") if l.strip()]
    for kw in ("nst=6", "rates=equal", "relburnin=yes", "burninfrac", "ngen=", "nruns=", "nchains=", "samplefreq=", "sumt", "sump"):
        if kw not in txt: sys.exit(f"mock mb: {kw} missing in the command block")
    open(os.environ["MOCK_MB_ARGS"] + ".nex" if os.environ.get("MOCK_MB_ARGS") else os.devnull, "w").write(txt)
    n = len(names)
    tr = ",\n".join(f"      {i + 1} {x}" for i, x in enumerate(names))
    ann = '[&prob=%s,prob_stddev=0.0,prob_range={0.9,1.0},prob(percent)="%d",prob+-sd="%d+-0"]'
    leaves = [f"{i + 1}[&prob=1.00000000e+00,prob_stddev=0.0]:1.0e-01[&length_mean=1.0e-01]" for i in range(n)]
    if n > 3:
        t = f"[&U] ({leaves[0]},{leaves[1]},({','.join(leaves[2:])}){ann % ('9.70000000e-01', 97, 97)}:3.0e-02[&length_mean=3.0e-02]);"
    else: t = f"[&U] ({','.join(leaves)});"
    open("mrbayes.con.tre", "w").write(f"#NEXUS\n\nbegin trees;\n   translate\n{tr};\n   tree con_50_majrule = {t}\nend;\n")
    asd = os.environ.get("MOCK_MB_ASDSF", "0.004")
    print("MrBayes mock\n   Chain results:\n   Average standard deviation of split frequencies: 0.350000\n"
          f"   Average standard deviation of split frequencies: {asd}\nAnalysis completed.")
    sys.exit(0)

if tool == "mocktool.py" and a[:1] == ["subject"]:      # mocktool.py subject ACC FROM TO [rc]
    sq = mock_subject(a[1])[int(a[2]) - 1:int(a[3])]
    print(rc(sq) if len(a) > 4 else sq); sys.exit(0)

sys.exit(f"mock: unknown tool {tool}")
