#!/usr/bin/env python3
"""ONTanalyzer report: read statistics through all steps + a self-contained HTML report (plots embedded).

  report.py unit     --outdir OUT     one run: OUT/read_statistics.tsv, OUT/report_tables/*.tsv, OUT/ONTanalyzer_report.html
  report.py combined --outdir TOP     folder with unit_map.tsv (one result folder per input folder):
                                      TOP/combined_read_statistics.tsv, TOP/combined_report.html
  report.py all      --outdir DIR     rebuild everything (what `ONTanalyzer report -o DIR` calls)

Read quality is ALWAYS error-probability based: Q = -10 log10( mean( 10^(-q/10) ) ), never a mean of Phred values
(see lib/stats.py). Standard library + matplotlib only; the sections of the report depend on what the run contains.
"""
import argparse
import base64
import csv
import glob
import html
import io
import os
import re
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import stats as ST  # noqa: E402

VERSION = "1.0.2"
MAX_SAMPLES_PLOT = 8


# ----------------------------------------------------------------------------------------------------------------
# small helpers
# ----------------------------------------------------------------------------------------------------------------
def read_tsv(path, header=True):
    if not os.path.isfile(path) or os.path.getsize(path) == 0:
        return []
    with open(path, newline="") as fh:
        rows = list(csv.reader(fh, delimiter="\t"))
    if not header:
        return rows
    if not rows:
        return []
    h = rows[0]
    return [dict(zip(h, r + [""] * (len(h) - len(r)))) for r in rows[1:]]


def write_tsv(path, header, rows):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", newline="") as fo:
        w = csv.writer(fo, delimiter="\t", lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)


def num(x, default=None):
    try:
        return float(str(x).replace(",", ""))
    except (ValueError, TypeError):
        return default


def fint(x):
    v = num(x)
    return "-" if v is None else f"{int(round(v)):,}"


def fnum(x, nd=2):
    v = num(x)
    return "-" if v is None else f"{v:,.{nd}f}"


def esc(x):
    return html.escape(str(x))


def first_existing(*paths):
    for p in paths:
        if p and os.path.exists(p):
            return p
    return None


def relpath(p, base):
    return os.path.relpath(p, base)


def latest(pattern):
    fs = sorted(glob.glob(pattern), key=os.path.getmtime)
    return fs[-1] if fs else None


def data_uri_file(path):
    with open(path, "rb") as fh:
        return "data:image/png;base64," + base64.b64encode(fh.read()).decode()


class Plots:
    def __init__(self, outdir):
        self.outdir = outdir
        self.n = 0
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        self.plt = plt
        plt.rcParams.update({"font.size": 8, "axes.spines.top": False, "axes.spines.right": False})

    def fig_html(self, fig, name, alt):
        buf = io.BytesIO()
        fig.tight_layout()
        fig.savefig(buf, format="png", dpi=110)
        self.plt.close(fig)
        data = buf.getvalue()
        os.makedirs(os.path.join(self.outdir, "report_plots"), exist_ok=True)
        self.n += 1
        with open(os.path.join(self.outdir, "report_plots", f"{self.n:02d}_{re.sub(r'[^A-Za-z0-9_-]+', '_', name)}.png"), "wb") as fo:
            fo.write(data)
        return f'<img alt="{esc(alt)}" src="data:image/png;base64,{base64.b64encode(data).decode()}">'


PALETTE = ["#1f5fbf", "#d9730d", "#2a9d8f", "#9b5de5", "#e63946", "#6c757d", "#8ab17d", "#b5838d", "#264653", "#e9c46a"]

CSS = """
body{font-family:-apple-system,Segoe UI,Helvetica,Arial,sans-serif;margin:24px auto;max-width:1180px;color:#222;line-height:1.4;padding:0 14px}
h1{font-size:24px;margin-bottom:2px} h2{font-size:18px;border-bottom:2px solid #1f5fbf;padding-bottom:3px;margin-top:34px}
h3{font-size:14px;margin:18px 0 4px} .sub{color:#666;font-size:12px}
table{border-collapse:collapse;font-size:12px;margin:6px 0 12px} th,td{border:1px solid #ccc;padding:3px 7px;text-align:left;vertical-align:top}
th{background:#eef2f8} td.n{text-align:right;font-variant-numeric:tabular-nums} tr.changed td{background:#fff4d6}
code,pre{font-family:Consolas,Menlo,monospace;font-size:11.5px;background:#f4f4f4;padding:1px 4px;border-radius:3px}
pre{padding:8px;overflow-x:auto;white-space:pre-wrap} .note{font-size:12px;color:#555;background:#f7f9fc;border-left:3px solid #1f5fbf;padding:6px 10px;margin:8px 0}
.warn{background:#fff1f0;border-left-color:#d33} .files li{font-size:12px;margin:1px 0} img{max-width:100%;margin:4px 0}
nav a{margin-right:12px;font-size:13px} .ok{color:#1a7f37} .bad{color:#c62828;font-weight:600}
"""


def table(header, rows, numeric=None, cls=None, limit=None):
    numeric = set(numeric or [])
    out = ["<table><tr>" + "".join(f"<th>{esc(h)}</th>" for h in header) + "</tr>"]
    for i, r in enumerate(rows):
        if limit and i >= limit:
            out.append(f'<tr><td colspan="{len(header)}">... {len(rows) - limit} more rows in the TSV file</td></tr>')
            break
        c = f' class="{cls[i]}"' if cls and cls[i] else ""
        out.append(f"<tr{c}>" + "".join(f'<td class="{"n" if j in numeric else ""}">{esc(v)}</td>' for j, v in enumerate(r)) + "</tr>")
    out.append("</table>")
    return "".join(out)


def files_list(base, items):
    """items: (path-or-glob, description); only existing files are listed"""
    lis = []
    for pat, desc in items:
        full = pat if os.path.isabs(pat) else os.path.join(base, pat)
        hits = sorted(glob.glob(full))
        for h in hits[:6]:
            lis.append(f"<li><code>{esc(relpath(h, base))}</code> - {esc(desc)}</li>")
        if len(hits) > 6:
            lis.append(f"<li>... and {len(hits) - 6} more like it</li>")
    return ("<h3>Result files</h3><ul class='files'>" + "".join(lis) + "</ul>") if lis else ""


# ----------------------------------------------------------------------------------------------------------------
# read statistics through all steps
# ----------------------------------------------------------------------------------------------------------------
STAT_HEADER = ["sample", "stage", "step", "reads", "bases", "mean_read_length", "N50", "mean_read_Q", "median_read_Q", "pct_reads_of_first_step"]


def ids_of_fastq(path):
    ids = set()
    fh = ST._open(path)
    try:
        for i, line in enumerate(fh):
            if i % 4 == 0:
                ids.add(line[1:].split()[0].decode())
    finally:
        fh.close()
    return ids


def fasta_lengths(path):
    res, name, n = {}, None, 0
    fh = ST._open(path)
    try:
        for line in fh:
            if line.startswith(b">"):
                if name is not None:
                    res[name] = n
                name, n = line[1:].split()[0].decode(), 0
            else:
                n += len(line.strip())
        if name is not None:
            res[name] = n
    finally:
        fh.close()
    return res


def acc_from_ids(fastq, ids):
    """statistics (with qualities) of the reads of a FASTQ whose ID is in ids"""
    acc = ST.Accumulator()
    fh = ST._open(fastq)
    try:
        rec = []
        for line in fh:
            rec.append(line)
            if len(rec) == 4:
                if rec[0][1:].split()[0].decode() in ids:
                    acc.add(rec[3].rstrip(b"\r\n"))
                rec = []
    finally:
        fh.close()
    return acc


def acc_row(acc):
    s = acc.summary()
    return s["reads"], s["bases"], s["mean_len"], s["n50"], s["mean_read_Q"], s["median_read_Q"]


def blast_hit_ids(xml_path):
    """query IDs (Iteration_query-def first word) of the queries that have at least one hit"""
    import xml.etree.ElementTree as ET
    hit, allq = set(), 0
    for ev, el in ET.iterparse(xml_path, events=("end",)):
        if el.tag == "Iteration":
            qd = (el.findtext("Iteration_query-def") or el.findtext("Iteration_query-ID") or "").split()
            allq += 1
            if qd and el.find("Iteration_hits/Hit") is not None:
                hit.add(qd[0])
            el.clear()
    return hit, allq


def megan_assigned(summary_txt, total):
    """reads placed on a taxon from MEGAN's rma2info summary: total - 'No hits' - 'Not assigned' (if listed), else the largest count"""
    if not summary_txt or not os.path.isfile(summary_txt):
        return None
    counts, special = {}, 0.0
    found_special = False
    for line in open(summary_txt):
        if line.startswith("#") or not line.strip():
            continue
        f = line.rstrip("\n").split("\t")
        v = num(f[-1])
        if v is None or len(f) < 2:
            continue
        nm = f[0].strip().lower()
        if nm in ("no hits", "not assigned", "low complexity"):
            special += v
            found_special = True
        else:
            counts[f[0].strip()] = v
    if found_special and total:
        return max(0, total - special)
    return max(counts.values()) if counts else None


def collect(outdir):
    """-> dict with the module results found in a run folder"""
    O = outdir
    d = {"O": O}
    d["run_info"] = read_tsv(os.path.join(O, "logs", "run_info.tsv"), header=False)
    d["software"] = read_tsv(os.path.join(O, "logs", "software_versions.tsv"))
    d["duplex"] = read_tsv(os.path.join(O, "01_basecalling", "counts", "duplex_counts.tsv"))
    d["clean"] = read_tsv(os.path.join(O, "02_cleanreads", "cleanreads_report.tsv"))
    d["sample_map"] = read_tsv(os.path.join(O, "02_cleanreads", "sample_map.tsv"))
    d["skipped"] = [l.strip() for l in open(os.path.join(O, "02_cleanreads", "skipped_samples.txt"))] if os.path.isfile(os.path.join(O, "02_cleanreads", "skipped_samples.txt")) else []
    d["blast_dir"] = os.path.join(O, "03_MEGANise/blast_xml") if os.path.isdir(os.path.join(O, "03_MEGANise/blast_xml")) else None
    d["megan_dir"] = os.path.join(O, "03_MEGANise") if os.path.isdir(os.path.join(O, "03_MEGANise")) else None
    d["megan_csv"] = latest(os.path.join(O, "03_MEGANise", "megan_batch_summary_*.csv")) if d["megan_dir"] else None
    d["megan"] = []
    if d["megan_csv"]:
        with open(d["megan_csv"], newline="") as fh:
            d["megan"] = list(csv.DictReader(fh))
    gs = first_existing(os.path.join(O, "03_GENOMise", "GENOMise_summary.tsv"), os.path.join(O, "GENOMise_summary.tsv"))
    d["gen_dir"] = os.path.dirname(gs) if gs else None
    d["gen"] = read_tsv(gs) if gs else []
    ps = os.path.join(O, "03_TrEase", "TrEase_summary.tsv")
    d["phy_dir"] = os.path.dirname(ps) if os.path.isfile(ps) else None
    d["phy"] = read_tsv(ps)
    return d


def sample_alias(d):
    """BC01 (name used for FASTA files) -> barcode01 (name of the sample in cleanreads)"""
    return {r.get("name", ""): r.get("sample", "") for r in d["sample_map"] if r.get("name")}


def build_read_stats(d):
    rows = []
    O = d["O"]
    alias = sample_alias(d)
    first = {}

    def add(sample, stage, step, reads, bases="", mlen="", n50="", mq="", medq=""):
        r0 = first.setdefault(sample, num(reads))
        pct = "" if (r0 in (None, 0) or num(reads) is None) else f"{100.0 * num(reads) / r0:.2f}"
        rows.append([sample, stage, step, reads, bases, mlen, n50, mq, medq, pct])

    for r in d["duplex"]:
        add(r["sample"], "basecalling", "all reads of the barcode (simplex + duplex calls)", r["total_reads"])
        add(r["sample"], "basecalling", "duplex reads (dx=1)", r["duplex_reads_dx1"])
    for r in d["clean"]:
        add(r["sample"], "cleanreads", r["step"], r["reads"], r["bases"], r["mean_read_length"], r.get("N50", ""), r.get("mean_read_Q", ""), r.get("median_read_Q", ""))
    # BLAST: query reads, reads with a hit
    if d["blast_dir"]:
        fa_dir = os.path.join(d["blast_dir"], "fasta")
        if not os.path.isdir(fa_dir):
            fa_dir = os.path.join(O, "02_cleanreads", "fasta")
        mrows = {os.path.basename(m.get("fasta_file", "")): m for m in d["megan"]}
        for fa in sorted(glob.glob(os.path.join(fa_dir, "*.fasta")) + glob.glob(os.path.join(fa_dir, "*.fa"))):
            nm = re.sub(r"\.(fasta|fa)$", "", os.path.basename(fa))
            sample = alias.get(nm, nm)
            lens = fasta_lengths(fa)
            fq = first_existing(os.path.join(O, "02_cleanreads", "fastq", f"{sample}.clean.fastq"))
            qids = set(lens)
            acc = None
            if fq and qids & ids_of_fastq(fq):
                acc = acc_from_ids(fq, qids)
            if acc and acc.n:
                n, b, ml, n5, mq, medq = acc_row(acc)
            else:
                a = ST.Accumulator()
                for v in lens.values():
                    a.add_len(v)
                n, b, ml, n5, _, _ = acc_row(a)
                mq = medq = "NA"
            add(sample, "MEGANise-BLAST", "reads sent to BLAST (all reads or the chosen subset)", n, b, ml, n5, mq, medq)
            xml = None
            for cand in glob.glob(os.path.join(d["blast_dir"], f"{os.path.basename(fa)}-*.xml")) + glob.glob(os.path.join(d["blast_dir"], f"{nm}.*.xml")):
                xml = cand
                break
            if xml:
                try:
                    hits, _nq = blast_hit_ids(xml)
                except Exception:
                    hits = set()
                if hits:
                    if fq and hits & ids_of_fastq(fq):
                        n, b, ml, n5, mq, medq = acc_row(acc_from_ids(fq, hits))
                    else:
                        a = ST.Accumulator()
                        for k in hits:
                            a.add_len(lens.get(k, 0))
                        n, b, ml, n5, _, _ = acc_row(a)
                        mq = medq = "NA"
                    add(sample, "MEGANise-BLAST", "reads with a BLAST hit", n, b, ml, n5, mq, medq)
                else:
                    add(sample, "MEGANise-BLAST", "reads with a BLAST hit", 0)
    # MEGAN
    for m in d["megan"]:
        nm = re.sub(r"\.(fasta|fa)$", "", os.path.basename(m.get("fasta_file", "") or m.get("file", "")))
        sample = alias.get(nm, nm)
        total = num(m.get("saved_file_reads")) or num(m.get("xml_unique")) or num(m.get("xml_queries"))
        asg = megan_assigned(m.get("summary_file", ""), total)
        if asg is not None:
            add(sample, "MEGANise", "reads assigned to a taxon (MEGAN)", int(asg))
    # GENOMise
    if d["gen_dir"]:
        for g in d["gen"]:
            flow = read_tsv(os.path.join(d["gen_dir"], g["sample"], "read_flow.tsv"))
            for r in flow:
                n = num(r["reads"])
                mlen = "" if not n else f"{int(round(num(r['bases']) / n))}"
                add(g["sample"], "GENOMise", r["step"], r["reads"], r["bases"], mlen, r["N50"], r["mean_read_Q"], r["median_read_Q"])
            if not flow and g.get("reads_used_for_assembly", "-") not in ("-", ""):
                add(g["sample"], "GENOMise", "reads used for the assembly", g["reads_used_for_assembly"])
    # TrEase
    for r in d["phy"]:
        add(r["sample"], "TrEase", "reads used (queries)", r["queries"])
        add(r["sample"], "TrEase", "reads with a BLAST hit", r["queries_with_hit"])
        if num(r.get("sequences_in_tree")) is not None:
            add(r["sample"], "TrEase", "sequences in the alignment used for the tree(s) (reads + database hits)", r["sequences_in_tree"])
    return rows


# ----------------------------------------------------------------------------------------------------------------
# sections
# ----------------------------------------------------------------------------------------------------------------
def sec_run(d):
    ri = d["run_info"]
    gen = {r[1]: r[2] for r in ri if len(r) >= 3 and r[0] == "general"}
    h = ["<h2 id='run'>1. Run summary</h2>"]
    rows = [[k, gen.get(k, "")] for k in ("ONTanalyzer", "date", "workflow", "modules", "input", "output", "run_name", "config", "host", "threads")]
    h.append(table(["item", "value"], [r for r in rows if r[1] != ""]))
    if gen.get("command"):
        h.append(f"<h3>Command line</h3><pre>{esc(gen['command'])}</pre>")
    mod_rows, cls = [], []
    for r in ri:
        if len(r) >= 3 and r[0] != "general":
            default = r[3] if len(r) > 3 else ""
            changed = r[2] != default
            mod_rows.append([r[0], r[1], r[2], default])
            cls.append("changed" if changed else "")
    if mod_rows:
        n_ch = sum(1 for c in cls if c)
        h.append(f"<h3>Settings of the modules</h3><div class='note'>{n_ch} setting(s) differ from the built-in default (highlighted).</div>")
        h.append(table(["module", "setting", "value used", "built-in default"], mod_rows, cls=cls))
    return "".join(h)


def sec_stats(d, rows, P):
    h = ["<h2 id='stats'>2. Read statistics through the steps</h2>",
         "<div class='note'>Quality of a read = <b>error-probability based</b>: Q = -10 log10(mean of 10<sup>-q/10</sup> over the bases). "
         "No arithmetic mean of Phred values is used anywhere (statistics, filters, plots). "
         "mean_read_Q is the Q of the mean error probability of all reads of the step; median_read_Q is the median of the per-read Q. NA = no qualities (FASTA).</div>"]
    if not rows:
        return "".join(h) + "<p>No read counts found.</p>"
    hdr = ["sample", "step", "reads", "bases", "mean length", "N50", "mean Q", "median Q", "% of first"]
    samples = []
    for r in rows:
        if r[0] not in samples:
            samples.append(r[0])
    for s in samples[:40]:
        rr = [[r[1] + ": " + r[2], fint(r[3]), fint(r[4]), fint(r[5]), fint(r[6]), fnum(r[7]) if r[7] not in ("", "NA") else r[7] or "-",
               fnum(r[8]) if r[8] not in ("", "NA") else r[8] or "-", r[9] or "-"] for r in rows if r[0] == s]
        h.append(f"<h3>{esc(s)}</h3>" + table(hdr[1:], rr, numeric=range(1, 8)))
    if len(samples) > 40:
        h.append(f"<p>{len(samples) - 40} more samples in read_statistics.tsv.</p>")
    # plot: percentage of the first step
    try:
        plt = P.plt
        shown = samples[:MAX_SAMPLES_PLOT]
        fig, ax = plt.subplots(figsize=(9.5, 4.2))
        for k, s in enumerate(shown):
            rr = [r for r in rows if r[0] == s and num(r[9]) is not None and not r[2].startswith("duplex reads")]
            ax.plot(range(len(rr)), [num(r[9]) for r in rr], "o-", color=PALETTE[k % len(PALETTE)], label=s, ms=3)
            if k == 0:
                ax.set_xticks(range(len(rr)))
                ax.set_xticklabels([(r[1] + ": " + r[2])[:38] for r in rr], rotation=60, ha="right", fontsize=6.5)
        ax.set_ylabel("% of the reads of the first step")
        ax.set_title("Reads kept at each step" + (f" (first {MAX_SAMPLES_PLOT} samples)" if len(samples) > MAX_SAMPLES_PLOT else ""))
        ax.legend(fontsize=7, frameon=False)
        h.append(P.fig_html(fig, "reads_per_step", "reads per step"))
    except Exception as e:
        h.append(f"<p class='note warn'>plot not drawn: {esc(e)}</p>")
    h.append(files_list(d["O"], [("read_statistics.tsv", "this table (one row per sample and step)")]))
    return "".join(h)


def sec_basecalling(d, P):
    rows = d["duplex"]
    if not rows:
        return ""
    h = ["<h2 id='basecalling'>3. Basecalling</h2>"]
    h.append(table(["sample", "total reads", "duplex (dx=1)", "simplex, has duplex (dx=-1)", "simplex, no duplex (dx=0)", "no dx tag", "% duplex"],
                   [[r["sample"], fint(r["total_reads"]), fint(r["duplex_reads_dx1"]), fint(r["simplex_with_duplex_offspring_dx-1"]),
                     fint(r["simplex_without_duplex_dx0"]), fint(r["no_dx_tag"]), fnum(r["pct_duplex"])] for r in rows], numeric=range(1, 7)))
    try:
        plt = P.plt
        fig, ax = plt.subplots(figsize=(8, 3.2))
        names = [r["sample"] for r in rows][:30]
        bottom = [0] * len(names)
        for k, (key, lab) in enumerate((("duplex_reads_dx1", "duplex"), ("simplex_with_duplex_offspring_dx-1", "simplex with duplex"), ("simplex_without_duplex_dx0", "simplex without duplex"))):
            v = [num(r[key], 0) for r in rows][:30]
            ax.bar(names, v, bottom=bottom, label=lab, color=PALETTE[k])
            bottom = [a + b for a, b in zip(bottom, v)]
        ax.set_ylabel("reads")
        ax.tick_params(axis="x", rotation=60)
        ax.legend(fontsize=7, frameon=False)
        ax.set_title("Reads by type")
        h.append(P.fig_html(fig, "basecalling_types", "reads by type"))
    except Exception as e:
        h.append(f"<p class='note warn'>plot not drawn: {esc(e)}</p>")
    h.append(files_list(d["O"], [("01_basecalling/duplex/*.bam", "duplex reads (BAM)"), ("01_basecalling/counts/duplex_counts.tsv", "read counts by type")]))
    return "".join(h)


def sec_clean(d, P):
    rows = d["clean"]
    if not rows:
        return ""
    O = d["O"]
    h = ["<h2 id='cleanreads'>4. cleanreads</h2>"]
    steps, samples = [], []
    for r in rows:
        if r["step"] not in steps:
            steps.append(r["step"])
        if r["sample"] not in samples:
            samples.append(r["sample"])
    by = {(r["sample"], r["step"]): r for r in rows}
    h.append("<h3>Reads left after every step</h3>")
    h.append(table(["step"] + samples[:25], [[st] + [fint(by.get((s, st), {}).get("reads")) for s in samples[:25]] for st in steps], numeric=range(1, 26)))
    h.append("<h3>Quality of the reads after every step (Q, error-probability based) and N50</h3>")
    h.append(table(["step"] + [f"{s}: Q / N50" for s in samples[:12]],
                   [[st] + [f"{fnum(by.get((s, st), {}).get('mean_read_Q'), 1)} / {fint(by.get((s, st), {}).get('N50'))}" for s in samples[:12]] for st in steps]))
    if d["skipped"]:
        h.append(f"<div class='note warn'>Samples without clean reads: {esc(', '.join(d['skipped'][:30]))}</div>")
    # histograms of the clean reads
    try:
        plt = P.plt
        fqs = sorted(glob.glob(os.path.join(O, "02_cleanreads", "fastq", "*.clean.fastq")))[:MAX_SAMPLES_PLOT]
        if fqs:
            fig, axs = plt.subplots(1, 2, figsize=(10, 3.4))
            for k, fq in enumerate(fqs):
                acc = ST.accumulate_fastq(fq)
                nm = os.path.basename(fq).replace(".clean.fastq", "")
                lb = sorted(acc.lbins)
                axs[0].plot([b * 100 for b in lb], [acc.lbins[b] for b in lb], color=PALETTE[k % len(PALETTE)], label=nm, lw=1)
                qb = sorted(acc.qbins)
                axs[1].plot([b / 2 for b in qb], [acc.qbins[b] for b in qb], color=PALETTE[k % len(PALETTE)], label=nm, lw=1)
            axs[0].set_xlabel("read length (bp, bins of 100)"); axs[0].set_ylabel("reads"); axs[0].set_xlim(0, None); axs[0].set_title("Read length of the clean reads")
            axs[1].set_xlabel("read Q (error-probability based)"); axs[1].set_ylabel("reads"); axs[1].set_title("Read quality of the clean reads")
            axs[0].legend(fontsize=7, frameon=False)
            h.append(P.fig_html(fig, "clean_histograms", "read length and quality histograms"))
    except Exception as e:
        h.append(f"<p class='note warn'>histograms not drawn: {esc(e)}</p>")
    h.append(files_list(O, [("02_cleanreads/fastq/*.clean.fastq", "clean reads (FASTQ)"), ("02_cleanreads/fasta/*.fasta", "reads for BLAST (FASTA)"),
                            ("02_cleanreads/cleanreads_report.tsv", "reads after each step"), ("02_cleanreads/cleanreads_report.html", "the cleanreads report"),
                            ("02_cleanreads/sample_map.tsv", "sample name <-> input file")]))
    return "".join(h)


def parse_summary_txt(path):
    out = []
    if path and os.path.isfile(path):
        for line in open(path):
            if line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            v = num(f[-1])
            if len(f) >= 2 and v is not None:
                out.append((f[0].strip(), v))
    return out


SKIP_TAXA = {"root", "cellular organisms", "ncbi", "no hits", "not assigned", "low complexity", "unclassified sequences", "other sequences"}


def sec_blast_megan(d, rows, P, tables_dir):
    if not d["blast_dir"] and not d["megan_dir"]:
        return ""
    O = d["O"]
    h = ["<h2 id='blast'>5. BLAST and MEGAN</h2>"]
    bl = [r for r in rows if r[1] == "MEGANise-BLAST"]
    if bl:
        by = {}
        for r in bl:
            by.setdefault(r[0], {})[r[2]] = r
        meg = {r[0]: r for r in rows if r[1] == "MEGANise"}
        trs = []
        for s, dd in by.items():
            q = dd.get("reads sent to BLAST (all reads or the chosen subset)")
            hh = dd.get("reads with a BLAST hit")
            qn = num(q[3]) if q else None
            hn = num(hh[3]) if hh else None
            mg = meg.get(s)
            trs.append([s, fint(qn), fint(hn), (f"{100 * hn / qn:.1f} %" if qn and hn is not None else "-"), fint(mg[3]) if mg else "-"])
        h.append("<h3>From reads to taxa</h3>" + table(["sample", "reads sent to BLAST", "reads with a hit", "hit rate", "reads assigned by MEGAN"], trs, numeric=range(1, 5)))
        sp = [x for x in d["run_info"] if len(x) >= 3 and x[0] == "MEGANise"]
        sub = [x[1] + "=" + x[2] for x in sp if x[1] in ("BEST_Q_PERCENT", "LONGEST_PERCENT", "RANDOM_PERCENT") and x[2] not in ("100", "")]
        h.append(f"<div class='note'>Reads blasted: {'a subset (' + ', '.join(sub) + ')' if sub else 'all clean reads'}. BLAST: {esc(next((x[2] for x in sp if x[1] == 'BLAST_DB'), ''))}; "
                 f"e-value {esc(next((x[2] for x in sp if x[1] == 'BLAST_EVALUE'), ''))}, max_target_seqs {esc(next((x[2] for x in sp if x[1] == 'BLAST_MAX_TARGET_SEQS'), ''))}.</div>")
    if d["megan"]:
        h.append("<h3>MEGAN import and read-count check</h3>")
        h.append(table(["file", "status", "reads type", "queries in XML", "reads in .rma6", "no-hit queries", "notes"],
                       [[os.path.basename(m.get("file", "")), m.get("status", ""), m.get("reads_type", ""), fint(m.get("xml_queries")), fint(m.get("saved_file_reads")),
                         fint(m.get("xml_no_hits")), m.get("notes", "")] for m in d["megan"]], numeric=(3, 4, 5)))
        counting = next((x[2] for x in d["run_info"] if len(x) >= 3 and x[1] == "MEGAN_ASSIGN"), "")
        h.append(f"<div class='note'>MEGAN counts: <b>{'number of reads per taxon' if counting != 'alignedBases' else 'aligned nucleotides per taxon'}</b>"
                 f" ({esc(counting or 'readCount')}).</div>")
        # top taxa
        allrows, shown = [], 0
        try:
            plt = P.plt
            figs = []
            for m in d["megan"]:
                tx = [(n, v) for n, v in parse_summary_txt(m.get("summary_file", "")) if n.lower() not in SKIP_TAXA]
                tx.sort(key=lambda x: -x[1])
                nm = re.sub(r"\.fasta.*$", "", os.path.basename(m.get("file", "")))
                for n, v in tx[:20]:
                    allrows.append([nm, n, int(v)])
                if shown < MAX_SAMPLES_PLOT and tx:
                    figs.append((nm, tx[:12]))
                    shown += 1
            if figs:
                cols = 2 if len(figs) > 1 else 1
                nrow = (len(figs) + cols - 1) // cols
                fig, axs = plt.subplots(nrow, cols, figsize=(5.8 * cols, 2.6 * nrow + 0.4), squeeze=False)
                for i, (nm, tx) in enumerate(figs):
                    ax = axs[i // cols][i % cols]
                    ax.barh([t[0][:32] for t in tx][::-1], [t[1] for t in tx][::-1], color=PALETTE[0])
                    ax.set_title(nm, fontsize=8)
                    ax.set_xlabel("reads" if counting != "alignedBases" else "aligned nucleotides")
                for j in range(len(figs), nrow * cols):
                    axs[j // cols][j % cols].axis("off")
                h.append("<h3>Most frequent taxa</h3>" + P.fig_html(fig, "top_taxa", "top taxa per sample"))
        except Exception as e:
            h.append(f"<p class='note warn'>taxa plot not drawn: {esc(e)}</p>")
        if allrows:
            write_tsv(os.path.join(tables_dir, "megan_top_taxa.tsv"), ["sample", "taxon", "count"], allrows)
    h.append(files_list(O, [("03_MEGANise/blast_xml/*.xml", "BLAST results (XML)"), ("03_MEGANise/blast_xml/fasta/*.fasta", "reads that were blasted"),
                            ("03_MEGANise/*.rma6", "MEGAN files"), ("03_MEGANise/*.summary.txt", "taxonomy summary per sample"),
                            ("03_MEGANise/megan_batch_summary_*.csv", "import summary + read-count check"), ("03_MEGANise/acc2taxid.tsv", "accession -> TaxID table"),
                            ("report_tables/megan_top_taxa.tsv", "top taxa of all samples")]))
    return "".join(h)


def kv_table(path):
    rows = read_tsv(path)
    return [[r.get("key") or r.get("metric") or r.get("item") or "", r.get("value", "")] for r in rows]


def sec_genomise(d, P, tables_dir):
    if not d["gen_dir"] or not d["gen"]:
        return ""
    G = d["gen_dir"]
    O = d["O"]
    h = ["<h2 id='genomise'>6. GENOMise - genome assembly</h2>"]
    h.append("<h3>Assemblies</h3>" + table(["sample", "status", "input files", "reads in", "removed: contaminant FASTA", "removed: contaminant taxa", "removed: organelle", "reads used", "contigs", "total length", "largest", "N50", "circular", "mito contigs", "plastid contigs"],
                                           [[g["sample"], g["status"], g["input_files"], fint(g["reads_input"]), fint(g.get("reads_removed_contam_fasta", "0")), fint(g.get("reads_removed_contam_taxa", "0")), fint(g["reads_removed_organelle"]),
                                             fint(g["reads_used_for_assembly"]), fint(g["contigs"]), fint(g["total_length"]), fint(g["largest_contig"]), fint(g["N50"]),
                                             fint(g["circular_contigs"]), fint(g["mito_contigs"]), fint(g["chloroplast_contigs"])] for g in d["gen"]], numeric=range(2, 15)))
    flye = next((x[2] for x in d["run_info"] if len(x) >= 3 and x[1] == "FLYE_READ_TYPE"), "")
    meta = next((x[2] for x in d["run_info"] if len(x) >= 3 and x[1] == "FLYE_META"), "0")
    h.append(f"<div class='note'>Flye {esc(flye)} reads, mode: {'metagenome (--meta)' if meta == '1' else 'isolate'}.</div>")
    for g in d["gen"][:30]:
        s = g["sample"]
        sd = os.path.join(G, s)
        sec = [f"<h3>{esc(s)}</h3>"]
        # read flow
        flow = read_tsv(os.path.join(sd, "read_flow.tsv"))
        if flow:
            sec.append(table(["step", "reads", "bases", "N50", "mean read Q", "median read Q"],
                             [[r["step"], fint(r["reads"]), fint(r["bases"]), fint(r["N50"]), fnum(r["mean_read_Q"]) if r["mean_read_Q"] != "NA" else "NA", r["median_read_Q"]] for r in flow], numeric=range(1, 6)))
        cs = read_tsv(os.path.join(sd, "contamination", "contaminant_summary.tsv"))
        if cs:
            sec.append("<div class='note'>Contaminant FASTA (minimap2): reads removed, by the contaminant sequence with the longest hit - " +
                       ", ".join(f"{esc(r['contaminant_sequence'])}: {fint(r['reads'])}" for r in sorted(cs, key=lambda r: -int(r['reads']))[:12]) + ".</div>")
        ct = read_tsv(os.path.join(sd, "contamination", "taxa", "contaminant_taxa.tsv"))
        if ct:
            sec.append(table(["contaminant taxon", "TaxID", "reads removed (taxon or below)"],
                             [[r.get("contaminant_taxon", ""), r.get("taxid", ""), fint(r.get("reads_assigned_to_it_or_below", "0")) if r.get("reads_assigned_to_it_or_below", "").isdigit() else r.get("reads_assigned_to_it_or_below", "")] for r in ct], numeric=[2]))
        # contigs + coverage plot
        info = []
        ai = os.path.join(sd, "assembly_info.txt")
        if os.path.isfile(ai):
            for line in open(ai):
                if line.startswith("#") or not line.strip():
                    continue
                f = line.rstrip("\n").split("\t")
                if len(f) >= 4:
                    info.append(f)
        if info:
            sec.append(table(["contig", "length", "coverage", "circular", "repeat", "multiplicity"],
                             [[f[0], fint(f[1]), f[2], f[3], f[4] if len(f) > 4 else "", f[5] if len(f) > 5 else ""] for f in info[:25]], numeric=(1, 2)))
            try:
                plt = P.plt
                fig, ax = plt.subplots(figsize=(6.2, 3.2))
                for f in info:
                    ax.scatter(num(f[1]), num(f[2]), s=18, color=PALETTE[4] if f[3] == "Y" else PALETTE[0], zorder=3)
                ax.set_xscale("log"); ax.set_xlabel("contig length (bp)"); ax.set_ylabel("coverage (Flye)")
                ax.scatter([], [], color=PALETTE[4], label="circular"); ax.scatter([], [], color=PALETTE[0], label="linear")
                ax.legend(fontsize=7, frameon=False); ax.set_title(f"{s}: contig length vs coverage")
                sec.append(P.fig_html(fig, f"coverage_{s}", "contig coverage"))
            except Exception as e:
                sec.append(f"<p class='note warn'>plot not drawn: {esc(e)}</p>")
        # QC
        qc = kv_table(os.path.join(sd, "qc", "qc_summary.tsv"))
        if qc:
            sec.append("<p><b>Assembly quality (QUAST, gfastats, Inspector, BUSCO)</b></p>" + table(["measure", "value"], qc, limit=60))
            write_tsv(os.path.join(tables_dir, f"assembly_qc_{s}.tsv"), ["measure", "value"], qc)
        else:
            sec.append("<div class='note warn'>No quality-control result (the tools are missing, were skipped, or failed - see the log of this module).</div>")
        # organelles
        od = os.path.join(sd, "organelles")
        oc = read_tsv(os.path.join(od, "organelle_contigs.tsv"))
        if os.path.isdir(od):
            osum = kv_table(os.path.join(od, "organelle_summary.tsv"))
            sec.append("<p><b>Organelles</b> (assembled first; their reads were removed before the genome assembly)</p>")
            if osum:
                sec.append(table(["item", "value"], osum))
            if oc:
                sec.append(table(["contig", "type", "length", "coverage", "circular", "aligned to refs %", "identity %", "best reference"],
                                 [[r["contig"], {"mito": "mitochondrion", "chlo": "plastid"}.get(r["type"], r["type"]), fint(r["length"]), r["coverage"], r["circular"],
                                   r["aligned_to_references_pct"], r["identity_pct"], r["best_reference"]] for r in oc], numeric=(2,)))
                write_tsv(os.path.join(tables_dir, f"organelle_contigs_{s}.tsv"), list(oc[0].keys()), [list(r.values()) for r in oc])
            refs = read_tsv(os.path.join(od, "references_used.tsv"))
            if refs:
                sec.append(f"<p>{len(refs)} reference genome(s) used as bait:</p>" + table(["type", "source", "accession / file", "description"], [[r["type"], r["source"], r["accession_or_file"], r["description"]] for r in refs], limit=30))
            for t, lab in (("mito", "mitochondrion"), ("chlo", "plastid")):
                cmpt = kv_table(os.path.join(od, f"comparison_{t}.tsv"))
                if cmpt:
                    sec.append(f"<p>Comparison of the assembled {lab} with the reference you gave</p>" + table(["metric", "value"], cmpt))
                    png = os.path.join(od, f"comparison_{t}.png")
                    if os.path.isfile(png):
                        sec.append(f'<img alt="dot plot {lab}" src="{data_uri_file(png)}" style="max-width:420px">')
        sec.append(files_list(O, [(os.path.join(sd, "assembly.fasta"), "genome assembly"), (os.path.join(sd, "assembly_info.txt"), "contigs: length, coverage, circular"),
                                  (os.path.join(sd, "flye.log"), "Flye log"), (os.path.join(sd, "read_flow.tsv"), "reads / bases / N50 / Q at each read-removing step"),
                                  (os.path.join(sd, "qc", "qc_summary.tsv"), "quality-control summary"), (os.path.join(sd, "qc", "quast", "report.html"), "QUAST report"),
                                  (os.path.join(sd, "qc", "inspector", "*"), "Inspector results"), (os.path.join(sd, "qc", "busco", "short_summary*.txt"), "BUSCO summary"),
                                  (os.path.join(od, "mitochondrion.fasta"), "mitochondrial contigs"), (os.path.join(od, "chloroplast.fasta"), "plastid contigs"),
                                  (os.path.join(od, "organelle_contigs.tsv"), "organelle contigs"),
                                  (os.path.join(sd, "reads_used_for_assembly.*"), "the reads that went into the assembly")]))
        h.append("".join(sec))
    h.append(files_list(O, [(os.path.join(G, "GENOMise_summary.tsv"), "one row per assembly")]))
    return "".join(h)


def sec_phy(d, P):
    if not d["phy_dir"] or not d["phy"]:
        return ""
    D = d["phy_dir"]
    O = d["O"]
    h = ["<h2 id='phy'>7. TrEase - BLAST hits, alignment and trees</h2>"]
    h.append(table(["sample", "reads", "with hit", "hit sequences", "in alignment", "alignment columns", "sequences in tree", "tree methods", "merged support"],
                   [[r["sample"], fint(r["queries"]), fint(r["queries_with_hit"]), fint(r["unique_hit_sequences"]), fint(r["nonredundant_sequences"]), fint(r["alignment_length"]),
                     fint(r["sequences_in_tree"]), r.get("tree_methods", r.get("tree", "")), r.get("merged_support", "")] for r in d["phy"]], numeric=range(1, 7)))
    tm = next((x[2] for x in d["run_info"] if len(x) >= 3 and x[1] == "PHY_TREE_METHODS"), "fastme")
    h.append(f"<div class='note'>Tree methods (in this order; the first gives the topology of the merged tree): {esc(tm)}. "
             "Merged support values are written as percentages in the order of the methods, e.g. <code>100/087/034</code>; "
             "<code>XXX</code> = the clade is not in that method's tree, <code>---</code> = the clade is present but has no value.</div>")
    for r in d["phy"][:12]:
        s = r["sample"]
        sd = os.path.join(D, s)
        h.append(f"<h3>{esc(s)}</h3>")
        conv = kv_table(os.path.join(sd, "trees", "mrbayes", "convergence.tsv"))
        if conv:
            v = num(conv[0][1])
            bad = v is not None and v > 0.01
            h.append(f"<div class='note{' warn' if bad else ''}'>MrBayes: average standard deviation of split frequencies = {esc(conv[0][1])} "
                     f"{'(above 0.01: the chains may not have converged - run more generations)' if bad else '(0.01 or lower: converged)'}.</div>")
        ms = read_tsv(os.path.join(sd, "trees", "merged_support", "merged_support.tsv"))
        if ms:
            hdr = list(ms[0].keys())
            h.append("<p><b>Merged support values</b></p>" + table([x.replace("support_", "") for x in hdr[:-1]], [[r2[k] for k in hdr[:-1]] for r2 in ms], limit=30))
        pngs = [os.path.join(sd, "trees", "merged_support", "tree_merged_support.png")] + [os.path.join(sd, "trees", m, "tree.png") for m in tm.split(",")]
        for png in pngs:
            if os.path.isfile(png):
                h.append(f'<img alt="{esc(os.path.relpath(png, D))}" src="{data_uri_file(png)}" style="max-width:760px"><br><span class="sub">{esc(relpath(png, O))}</span><br>')
    h.append(files_list(O, [(os.path.join(D, "TrEase_summary.tsv"), "summary per sample"), (os.path.join(D, "*", "aligned_clean.fasta"), "alignment the trees were built from"),
                            (os.path.join(D, "*", "trees", "*", "tree.nwk"), "tree of each method (as produced)"), (os.path.join(D, "*", "trees", "merged_support", "tree_merged_support.nwk"), "merged support tree"),
                            (os.path.join(D, "*", "trees", "merged_support", "merged_support.tsv"), "clades and supports"), (os.path.join(D, "*", "hits_table.tsv"), "reads -> BLAST hits")]))
    return "".join(h)


def sec_software(d):
    sw = d["software"]
    if not sw:
        return ""
    return ("<h2 id='software'>8. Software used</h2>" +
            table(["analysis part", "program", "version", "used for", "path"], [[r["analysis_part"], r["program"], r["version"], r["used_for"], r["path"]] for r in sw]))


NAV = [("run", "Run"), ("stats", "Read statistics"), ("basecalling", "Basecalling"), ("cleanreads", "cleanreads"), ("blast", "BLAST/MEGAN"), ("genomise", "GENOMise"), ("phy", "TrEase"), ("software", "Software")]


def page(title, subtitle, body, present):
    nav = "".join(f'<a href="#{a}">{esc(b)}</a>' for a, b in NAV if f"id='{a}'" in body or f'id="{a}"' in body)
    return (f"<!DOCTYPE html><html><head><meta charset='utf-8'><title>{esc(title)}</title><style>{CSS}</style></head><body>"
            f"<h1>{esc(title)}</h1><div class='sub'>{esc(subtitle)}</div><nav>{nav}</nav>{body}"
            f"<p class='sub'>ONTanalyzer {VERSION} - report written {time.strftime('%Y-%m-%d %H:%M:%S')}</p></body></html>")


def unit_report(outdir):
    d = collect(outdir)
    tables_dir = os.path.join(outdir, "report_tables")
    os.makedirs(tables_dir, exist_ok=True)
    P = Plots(outdir)
    rows = build_read_stats(d)
    write_tsv(os.path.join(outdir, "read_statistics.tsv"), STAT_HEADER, rows)
    write_tsv(os.path.join(tables_dir, "read_statistics.tsv"), STAT_HEADER, rows)
    for name in ("duplex", "clean", "gen", "phy", "software"):
        if d[name]:
            write_tsv(os.path.join(tables_dir, f"{name}.tsv"), list(d[name][0].keys()), [list(r.values()) for r in d[name]])
    parts = []
    for fn in (lambda: sec_run(d), lambda: sec_stats(d, rows, P), lambda: sec_basecalling(d, P), lambda: sec_clean(d, P),
               lambda: sec_blast_megan(d, rows, P, tables_dir), lambda: sec_genomise(d, P, tables_dir), lambda: sec_phy(d, P), lambda: sec_software(d)):
        try:
            parts.append(fn())
        except Exception as e:                     # one broken section must not lose the others
            import traceback
            traceback.print_exc()
            parts.append(f"<div class='note warn'>A section could not be built: {esc(e)}</div>")
    gen = {r[1]: r[2] for r in d["run_info"] if len(r) >= 3 and r[0] == "general"}
    title = "ONTanalyzer report - " + (gen.get("run_name") or os.path.basename(outdir.rstrip("/")))
    sub = f"workflow: {gen.get('workflow', '?')} | input: {gen.get('input', '?')} | output: {outdir}"
    # path of the input of nested runs
    ip = os.path.join(outdir, "input_path.txt")
    if os.path.isfile(ip):
        sub += f" | input_path.txt: {open(ip).read().strip()}"
    with open(os.path.join(outdir, "ONTanalyzer_report.html"), "w") as fo:
        fo.write(page(title, sub, "".join(parts), None))
    return rows


# ----------------------------------------------------------------------------------------------------------------
# combined report over all folders
# ----------------------------------------------------------------------------------------------------------------
def combined_report(top):
    um = read_tsv(os.path.join(top, "unit_map.tsv"))
    if not um:
        sys.exit("report: no unit_map.tsv in " + top)
    P = Plots(top)
    allrows, urows, gen_rows, sw = [], [], [], []
    for u in um:
        folder = os.path.join(top, u["output_folder"])
        rs = read_tsv(os.path.join(folder, "read_statistics.tsv"))
        for r in rs:
            allrows.append([u["output_folder"]] + [r.get(h, "") for h in STAT_HEADER])
        rep = os.path.join(u["output_folder"], "ONTanalyzer_report.html")
        first = [r for r in rs if r["sample"] == rs[0]["sample"]] if rs else []
        urows.append([u["output_folder"], u["input_folder"], u["input_files"], u.get("status", ""), fint(first[0]["reads"]) if first else "-", fint(first[-1]["reads"]) if first else "-",
                      (f'{first[-1]["step"]}' if first else "-"), rep if os.path.isfile(os.path.join(top, rep)) else "-"])
        g = read_tsv(first_existing(os.path.join(folder, "03_GENOMise", "GENOMise_summary.tsv"), os.path.join(folder, "GENOMise_summary.tsv")) or "")
        for r in g:
            gen_rows.append([u["output_folder"]] + list(r.values()))
            gen_hdr = list(r.keys())
        if not sw:
            sw = read_tsv(os.path.join(folder, "logs", "software_versions.tsv"))
    write_tsv(os.path.join(top, "combined_read_statistics.tsv"), ["unit"] + STAT_HEADER, allrows)
    parts = ["<h2 id='run'>1. Folders analysed</h2>",
             "<div class='note'>Every folder that holds input files was analysed on its own; its results are in the folder named in the first column, with its own report. "
             "Read statistics of all folders are combined in <code>combined_read_statistics.tsv</code>.</div>"]
    cmd = ""
    for u in um:
        ri = read_tsv(os.path.join(top, u["output_folder"], "logs", "run_info.tsv"), header=False)
        c = next((r[2] for r in ri if len(r) >= 3 and r[1] == "command"), "")
        if c:
            cmd = c
            break
    if cmd:
        parts.append(f"<h3>Command of the first folder (the same options were used for all)</h3><pre>{esc(cmd)}</pre>")
    rows_html = []
    for r in urows:
        rr = list(r)
        link = f'<a href="{esc(r[7])}">report</a>' if r[7] != "-" else "-"
        rows_html.append("<tr>" + "".join(f"<td>{esc(x)}</td>" for x in rr[:7]) + f"<td>{link}</td></tr>")
    parts.append("<table><tr>" + "".join(f"<th>{h}</th>" for h in ["result folder", "input folder", "input files", "status", "reads (first step)", "reads (last step)", "last step", "report"]) + "</tr>" + "".join(rows_html) + "</table>")
    parts.append("<h2 id='stats'>2. Read statistics of all folders</h2><div class='note'>Q = error-probability based (never an arithmetic mean of Phred values).</div>")
    # summary per unit and step: reads
    try:
        plt = P.plt
        units = [u["output_folder"] for u in um]
        fig, ax = plt.subplots(figsize=(9.5, max(2.6, 0.32 * len(units) + 1.2)))
        firsts, lasts = [], []
        for u in units:
            rs = [r for r in allrows if r[0] == u]
            per = {}
            for r in rs:
                per.setdefault(r[1], []).append(r)
            fs = ls = 0
            for s, lst in per.items():
                fs += num(lst[0][4], 0) or 0
                ls += num(lst[-1][4], 0) or 0
            firsts.append(fs)
            lasts.append(ls)
        yy = range(len(units))
        ax.barh([y + 0.2 for y in yy], firsts, height=0.38, color=PALETTE[5], label="first step")
        ax.barh([y - 0.2 for y in yy], lasts, height=0.38, color=PALETTE[0], label="last step")
        ax.set_yticks(list(yy)); ax.set_yticklabels([u[-40:] for u in units], fontsize=7); ax.invert_yaxis()
        ax.set_xlabel("reads (all samples of the folder)"); ax.legend(fontsize=7, frameon=False)
        parts.append(P.fig_html(fig, "combined_reads", "reads per folder"))
    except Exception as e:
        parts.append(f"<p class='note warn'>plot not drawn: {esc(e)}</p>")
    hdr = ["folder", "sample", "step", "reads", "bases", "mean length", "N50", "mean Q", "median Q"]
    parts.append(table(hdr, [[r[0], r[1], r[2] + ": " + r[3], fint(r[4]), fint(r[5]), fint(r[6]), fint(r[7]), fnum(r[8]) if r[8] not in ("", "NA") else r[8] or "-", fnum(r[9]) if r[9] not in ("", "NA") else r[9] or "-"] for r in allrows], numeric=range(3, 9), limit=400))
    if gen_rows:
        write_tsv(os.path.join(top, "combined_assembly_summary.tsv"), ["unit"] + gen_hdr, gen_rows)
        parts.append("<h2 id='genomise'>3. Assemblies of all folders</h2>" + table(["folder"] + gen_hdr, gen_rows, numeric=range(3, len(gen_hdr) + 1), limit=300) +
                     "<ul class='files'><li><code>combined_assembly_summary.tsv</code></li></ul>")
    if sw:
        parts.append("<h2 id='software'>4. Software used</h2>" + table(["analysis part", "program", "version", "used for", "path"], [[r["analysis_part"], r["program"], r["version"], r["used_for"], r["path"]] for r in sw]))
    parts.append("<h3>Result files</h3><ul class='files'><li><code>unit_map.tsv</code> - result folder &lt;-&gt; input folder</li><li><code>combined_read_statistics.tsv</code></li></ul>")
    with open(os.path.join(top, "combined_report.html"), "w") as fo:
        fo.write(page("ONTanalyzer combined report", f"{len(um)} folders | {top}", "".join(parts), None))


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("cmd", choices=["unit", "combined", "all"])
    p.add_argument("--outdir", required=True)
    a = p.parse_args()
    out = os.path.abspath(a.outdir)
    if a.cmd == "unit":
        unit_report(out)
    elif a.cmd == "combined":
        combined_report(out)
    else:
        if os.path.isfile(os.path.join(out, "unit_map.tsv")):
            for u in read_tsv(os.path.join(out, "unit_map.tsv")):
                folder = os.path.join(out, u["output_folder"])
                if os.path.isdir(folder):
                    try:
                        unit_report(folder)
                        print(f"report: {folder}/ONTanalyzer_report.html")
                    except Exception as e:
                        print(f"report: {folder} failed: {e}", file=sys.stderr)
            combined_report(out)
            print(f"report: {out}/combined_report.html")
        else:
            unit_report(out)
            print(f"report: {out}/ONTanalyzer_report.html")


if __name__ == "__main__":
    main()
