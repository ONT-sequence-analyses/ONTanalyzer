#!/usr/bin/env python3
"""
megan_batch.py - batch-convert BLAST XML files into MEGAN .rma6 files (MEGAN Community
Edition, using its `blast2rma` tool) and verify that every sequence (query) in each XML
made it into MEGAN.

For every *.xml file in a folder it:
  1. counts / lists the query sequences in the XML (streaming, so big files are OK) and collects the
     accessions of all BLAST hits; their TaxIDs are read from the BLAST database (blastdbcmd) into
     acc2taxid.tsv  (Accession <tab> TaxID, no header) which is handed to blast2rma  (no MEGAN mapping db needed)
  2. skips the XML if a non-empty .rma6 with the same name already exists
  3. runs:  blast2rma -i <xml> -f BlastXML -bm <BlastN|BlastX|BlastP> -r <query fasta>
                      -o <name>.rma6 -c true  [short- or long-read settings]  -s2t acc2taxid.tsv
  4. checks the .rma6 exists and is non-empty
  5. cross-checks the number of reads in the saved .rma6 (via rma2info) against the XML,
     against the blast2rma log, and optionally every read name (--read-level)
  6. writes a taxonomy summary per sample: rma2info -i <sample>.rma6 -m -c2c Taxonomy -n true -s > <sample>.summary.txt
  7. writes a summary CSV + per-file logs / missing-ID lists

Exit code is 0 only if no file failed.

Usage (minimal):
  python megan_batch.py /path/to/xml_folder --megan-dir /path/to/megan --mode BlastN \\
         --reads short --blast-db /path/to/nt
"""
import argparse
import csv
import datetime as dt
import gzip
import os
import re
import shlex
import shutil
import subprocess
import sys
import tempfile
import xml.etree.ElementTree as ET


# --------------------------------------------------------------------------
# XML side
# --------------------------------------------------------------------------
class _MultiDocXML:
    """File-like wrapper so concatenated BLAST XML documents (several
    <?xml ...?> headers in one file, which old BLAST versions produce) parse as
    a single stream: drops repeated XML declarations / DOCTYPEs and wraps
    everything in one synthetic <root>."""

    def __init__(self, path):
        self._fh = open(path, "r", encoding="utf-8", errors="replace")
        self._gen = self._lines()
        self._buf = ""

    def _lines(self):
        yield "<root>\n"
        for line in self._fh:
            s = line.lstrip()
            if s.startswith("<?xml") or s.startswith("<!DOCTYPE"):
                continue
            yield line
        yield "</root>\n"
        self._fh.close()

    def read(self, n=-1):
        while n < 0 or len(self._buf) < n:
            try:
                self._buf += next(self._gen)
            except StopIteration:
                break
        if n < 0:
            out, self._buf = self._buf, ""
        else:
            out, self._buf = self._buf[:n], self._buf[n:]
        return out


def read_xml_queries(path):
    """Return dict with query ids (ordered), hit counts, etc.
    A query id is the first word of Iteration_query-def (what MEGAN uses as the
    read name), falling back to Iteration_query-ID."""
    ids = []
    with_hits = 0
    no_hits = 0
    iterations = 0
    hit_acc = {}   # unversioned accession -> set of spellings seen (with and without version)
    src = _MultiDocXML(path)
    for _event, el in ET.iterparse(src, events=("end",)):
        if el.tag != "Iteration":
            continue
        iterations += 1
        qdef = (el.findtext("Iteration_query-def") or "").strip()
        qid = (el.findtext("Iteration_query-ID") or "").strip()
        name = qdef.split()[0] if qdef else qid
        ids.append(name)
        hits = el.find("Iteration_hits")
        if hits is not None and len(hits.findall("Hit")) > 0:
            with_hits += 1
            for hit in hits.findall("Hit"):
                collect_accessions(hit, hit_acc)
        else:
            no_hits += 1
        el.clear()  # keep memory flat on huge files
    unique = set(ids)
    return {
        "iterations": iterations,
        "ids": ids,
        "unique_ids": unique,
        "duplicates": iterations - len(unique),
        "with_hits": with_hits,
        "no_hits": no_hits,
        "hit_accessions": hit_acc,
    }


# --------------------------------------------------------------------------
# MEGAN side (blast2rma / rma2info from MEGAN Community Edition's tools folder)
# --------------------------------------------------------------------------
# Settings per read type. Long reads use MEGAN's long-read mode and long-read LCA (blast2rma:
# -lg, -alg longReads). Both presets count the NUMBER OF READS per taxon (-ram readCount); with
# --assign alignedBases the aligned nucleotides are counted instead.
READ_PRESETS = {
    "short": ["-alg", "naive", "-ram", "readCount"],
    "long": ["-lg", "-alg", "longReads", "-ram", "readCount"],
}


_ACC_RE = re.compile(r"[A-Za-z]{1,6}_?[0-9]{5,}(?:\.[0-9]+)?")


def collect_accessions(hit, acc):
    """Add the accession(s) of one <Hit> to acc: {unversioned accession: {spellings}}.
    Spellings: <Hit_accession> as written, and the (usually versioned) accession inside <Hit_id>."""
    names = []
    a = (hit.findtext("Hit_accession") or "").strip()
    if a:
        names.append(a)
    for m in _ACC_RE.findall(hit.findtext("Hit_id") or ""):
        names.append(m)
    if not names:
        return
    base = (names[0].split(".")[0])
    for n in names:
        if n.split(".")[0] == base:
            acc.setdefault(base, set()).add(n)


_TAXA_CACHE = {}


def ensure_taxa_table(table, hit_acc, blast_db, log):
    """Make sure `table` (Accession<TAB>TaxID, no header) has a row for every accession in hit_acc.
    TaxIDs come from the BLAST database: blastdbcmd -db DB -entry_batch ... -outfmt "%a %T".
    Existing rows are kept; only accessions that are not in the table yet are looked up.
    Returns (rows_in_table, accessions_without_taxid)."""
    if table not in _TAXA_CACHE:
        tax_by_base, keys = {}, set()
        if os.path.isfile(table):
            with open(table, encoding="utf-8") as fh:
                for line in fh:
                    f = line.rstrip("\n").split("\t")
                    if len(f) == 2 and f[1].isdigit():
                        keys.add(f[0]); tax_by_base[f[0].split(".")[0]] = f[1]
        _TAXA_CACHE[table] = (tax_by_base, keys)
    tax_by_base, keys = _TAXA_CACHE[table]
    todo = sorted(b for b in hit_acc if b not in tax_by_base)
    unresolved = 0
    if todo:
        exe = shutil.which("blastdbcmd")
        if not exe:
            sys.exit("blastdbcmd not found - it is part of BLAST+ and is needed to read the TaxIDs from the database")
        with tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False) as tf:
            tf.write("".join(b + "\n" for b in todo)); lst = tf.name
        try:
            p = subprocess.run([exe, "-db", blast_db, "-entry_batch", lst, "-outfmt", "%a %T"],
                               stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
        finally:
            os.remove(lst)
        for line in p.stdout.splitlines():
            f = line.split()
            if len(f) == 2 and f[1].isdigit() and f[1] != "0":
                tax_by_base[f[0].split(".")[0]] = f[1]
        unresolved = sum(1 for b in todo if b not in tax_by_base)
        log(f"acc2taxid: {len(todo) - unresolved} of {len(todo)} new accessions found in {os.path.basename(blast_db)}"
            + (f"; {unresolved} without a TaxID (reads that hit only those stay unassigned)" if unresolved else ""))
        if p.returncode != 0 and not tax_by_base:
            log("acc2taxid: blastdbcmd failed: " + p.stderr.strip()[:300])
    new_rows = []
    for base, spellings in hit_acc.items():
        t = tax_by_base.get(base)
        if not t:
            continue
        for sp in sorted(spellings | {base}):
            if sp not in keys:
                keys.add(sp); new_rows.append(f"{sp}\t{t}\n")
    if new_rows:
        with open(table, "a", encoding="utf-8") as fh:
            fh.writelines(new_rows)
    return len(keys), unresolved


def build_blast2rma_cmd(exe, xml, fasta, rma_out, mode, reads, compress, taxa_opt,
                        taxa_file, extra):
    cmd = [exe, "-i", xml, "-f", "BlastXML", "-bm", mode, "-o", rma_out,
           "-c", "true" if compress else "false", "-v"]
    if fasta:
        cmd += ["-r", fasta]
    cmd += READ_PRESETS[reads]
    if taxa_file:
        cmd += [taxa_opt, taxa_file]
    if extra:
        cmd += shlex.split(extra)
    return cmd


def write_summary(rma2info, rma_file, out_file, summary_args, timeout):
    """rma2info -i <rma> <summary_args> > out_file   (default args: -m -c2c Taxonomy -n true -s).
    Returns None on success, otherwise a short note. The file is only kept if rma2info succeeded."""
    cmd = [rma2info, "-i", rma_file] + shlex.split(summary_args)
    tmp = out_file + ".tmp"
    try:
        with open(tmp, "w", encoding="utf-8") as fh:
            p = subprocess.run(cmd, stdout=fh, stderr=subprocess.PIPE, timeout=timeout)
    except (OSError, subprocess.TimeoutExpired) as e:
        if os.path.exists(tmp):
            os.remove(tmp)
        return f"rma2info summary failed: {e}"
    if p.returncode != 0 or os.path.getsize(tmp) == 0:
        err = p.stderr.decode("utf-8", "replace").strip().splitlines()
        os.remove(tmp)
        return "rma2info summary failed" + (f" (exit {p.returncode})" if p.returncode else " (empty output)") + \
               (": " + err[-1] if err else "")
    os.replace(tmp, out_file)
    return None


def run_tool(cmd, log_file, timeout):
    with open(log_file, "w", encoding="utf-8") as lf:
        lf.write("$ " + " ".join(shlex.quote(c) for c in cmd) + "\n\n")
        lf.flush()
        try:
            p = subprocess.run(cmd, stdout=lf, stderr=subprocess.STDOUT, timeout=timeout)
            return p.returncode, None
        except subprocess.TimeoutExpired:
            return None, f"timeout after {timeout}s"
        except OSError as e:
            return None, f"could not start {os.path.basename(cmd[0])}: {e}"


_NUM = r"([\d][\d,\.]*)"


def _to_int(s):
    return int(re.sub(r"[,\.]", "", s))


def parse_log(log_file):
    """Pull read counts and error hints out of the blast2rma console log."""
    text = open(log_file, encoding="utf-8", errors="replace").read()
    totals = [_to_int(m) for m in
              re.findall(r"(?i)(?:total reads|number of reads)\s*[:=]\s*" + _NUM, text)]
    errors = [ln.strip() for ln in text.splitlines()
              if re.search(r"(?i)\b(exception|fatal error|usage exception|error:)", ln)]
    return {"first_total_reads": totals[0] if totals else None, "errors": errors[:5]}


def rma2info_count(rma2info, rma_file, extra=""):
    """Total reads stored in the saved file, via `rma2info -l`.
    NOTE: output format differs between MEGAN versions; adjust the regex if needed."""
    cmd = [rma2info, "-i", rma_file, "-l"] + shlex.split(extra)
    try:
        p = subprocess.run(cmd, capture_output=True, text=True, timeout=600)
    except (OSError, subprocess.TimeoutExpired) as e:
        return None, f"rma2info failed: {e}"
    out = p.stdout + "\n" + p.stderr
    m = re.search(r"(?i)(?:number of reads|total reads|reads)\D{0,15}" + _NUM, out)
    if not m:
        return None, "could not find a read count in rma2info output"
    return _to_int(m.group(1)), None


def rma2info_read_names(rma2info, rma_file, classification, extra=""):
    """Set of read names MEGAN holds, via `rma2info -r2c <classification>`."""
    with tempfile.NamedTemporaryFile("w+", suffix=".txt", delete=False) as tf:
        tmp = tf.name
    cmd = [rma2info, "-i", rma_file, "-o", tmp, "-r2c", classification] + shlex.split(extra)
    try:
        subprocess.run(cmd, capture_output=True, text=True, timeout=3600)
        names = set()
        with open(tmp, encoding="utf-8", errors="replace") as fh:
            for line in fh:
                if line.strip() and not line.startswith("#"):
                    names.add(line.split("\t")[0].split()[0])
        return names, None
    except (OSError, subprocess.TimeoutExpired) as e:
        return None, f"rma2info r2c failed: {e}"
    finally:
        try:
            os.remove(tmp)
        except OSError:
            pass


# --------------------------------------------------------------------------
# FASTA helpers
# --------------------------------------------------------------------------
FASTA_EXTS = (".fasta", ".fa", ".fna", ".faa", ".fas", ".fasta.gz", ".fa.gz")


_FASTA_INDEX = {}


def fasta_index(fasta_dir):
    """basename -> path for every file under fasta_dir (searched once, recursively)."""
    if fasta_dir not in _FASTA_INDEX:
        idx = {}
        for root, dirs, fs in os.walk(fasta_dir):
            dirs.sort()
            for f in sorted(fs):
                idx.setdefault(f, os.path.join(root, f))
        _FASTA_INDEX[fasta_dir] = idx
    return _FASTA_INDEX[fasta_dir]


def find_fasta(xml_path, fasta_dir, sub=""):
    """Find the query FASTA belonging to an XML: same name next to the XML (or in
    --fasta-dir). Also tries with trailing parts stripped, so sample.blastx.xml
    matches sample.fasta. Also handles names like BC24.fasta-10-10e30-nt.xml by trying
    the part before '-nt' etc. (i.e. BC24.fasta)."""
    xml_dir = os.path.dirname(xml_path)
    base = os.path.splitext(os.path.basename(xml_path))[0]
    stems = [base]
    while "." in base:
        base = base.rsplit(".", 1)[0]
        stems.append(base)
    # e.g. "BC24.fasta-10-10e30-nt": the FASTA is the text up to and including ".fasta"
    m = re.match(r"^(.*?\.(?:fasta|fa|fna|faa|fas))(?:[-_.].*)?$", os.path.basename(xml_path), re.I)
    if m:
        stems.insert(0, m.group(1))
    # search order: next to the XML, then the same sub-folder inside --fasta-dir, then --fasta-dir
    # itself, then anywhere below --fasta-dir (so nested FASTA folders work too)
    dirs = [xml_dir] if not fasta_dir else []
    if fasta_dir:
        if sub:
            dirs.append(os.path.join(fasta_dir, sub))
        dirs += [fasta_dir, xml_dir]
    for d in dirs:
        for stem in stems:
            for ext in ("",) + FASTA_EXTS:
                cand = os.path.join(d, stem + ext)
                if os.path.isfile(cand) and cand != xml_path and not cand.lower().endswith(".xml"):
                    return cand
    if fasta_dir and os.path.isdir(fasta_dir):
        idx = fasta_index(fasta_dir)
        for stem in stems:
            for ext in ("",) + FASTA_EXTS:
                cand = idx.get(stem + ext)
                if cand and cand != xml_path and not cand.lower().endswith(".xml"):
                    return cand
    return None


def count_fasta(path):
    op = gzip.open if path.endswith(".gz") else open
    n = 0
    with op(path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith(">"):
                n += 1
    return n


# --------------------------------------------------------------------------
# per-file processing
# --------------------------------------------------------------------------
def process_one(xml, args, out_dir, log_dir, sub=""):
    base = os.path.splitext(os.path.basename(xml))[0]
    xml_dir = os.path.dirname(xml)
    # outputs go next to the XML unless --out-dir is given; XML files found in sub-folders keep
    # their sub-folder inside --out-dir (so equal names in different folders cannot collide)
    dest = os.path.join(out_dir, sub) if out_dir else xml_dir
    os.makedirs(dest, exist_ok=True)
    rma_out = os.path.join(dest, base + args.rma_ext)
    logtag = (sub.replace(os.sep, "__") + "__" if sub else "") + base
    res = {"file": os.path.join(sub, os.path.basename(xml)) if sub else os.path.basename(xml), "status": "FAIL", "reads_type": args.reads,
           "xml_queries": "", "xml_unique": "", "xml_no_hits": "", "fasta_file": "",
           "fasta_seqs": "", "log_reads": "", "saved_file_reads": "",
           "missing_ids": "", "output": rma_out, "summary_file": "", "notes": ""}
    notes = []
    verify_only = False

    # 0. already imported? (an .rma6 for this XML in the output or XML folder)
    if not args.force:
        for cand in dict.fromkeys([rma_out, os.path.join(xml_dir, base + args.rma_ext)]):
            if os.path.isfile(cand) and os.path.getsize(cand) > 0:
                res["output"] = cand
                if not args.verify_existing:
                    res["status"] = "SKIPPED"
                    res["notes"] = f"{os.path.basename(cand)} already exists"
                    sfile = os.path.splitext(cand)[0] + ".summary.txt"
                    if args.summary and args.rma2info and not os.path.isfile(sfile):
                        err = write_summary(args.rma2info, cand, sfile, args.summary_args, args.timeout)
                        res["notes"] += "; " + (err or f"wrote {os.path.basename(sfile)}")
                    return res
                rma_out = cand
                verify_only = True
                notes.append("existing file - import skipped, verifying only")
                break

    # 1. XML
    try:
        info = read_xml_queries(xml)
    except ET.ParseError as e:
        res["notes"] = f"XML could not be parsed: {e}"
        return res
    res.update(xml_queries=info["iterations"], xml_unique=len(info["unique_ids"]),
               xml_no_hits=info["no_hits"])
    if info["iterations"] == 0:
        res["notes"] = "no <Iteration> (query) entries found in XML - is this BLAST XML?"
        return res
    if info["duplicates"]:
        notes.append(f"{info['duplicates']} duplicate query names in XML")

    # 2. FASTA that was the BLAST query
    fasta = None
    if not args.no_fasta:
        fasta = find_fasta(xml, args.fasta_dir, sub)
        if fasta:
            res["fasta_file"] = os.path.basename(fasta)
            try:
                nf = count_fasta(fasta)
                res["fasta_seqs"] = nf
                if nf != info["iterations"]:
                    notes.append(f"FASTA has {nf} sequences but XML has {info['iterations']} queries "
                                 f"(BLAST output incomplete?)")
            except OSError as e:
                notes.append(f"could not read FASTA: {e}")
        else:
            if args.require_fasta and not verify_only:
                notes.append("no matching FASTA found (--require-fasta), not imported")
                res["notes"] = "; ".join(notes)
                return res
            notes.append("no matching FASTA found" + ("" if verify_only else " - importing without it"))

    # 3. TaxIDs of the hit accessions (from the BLAST database), then run blast2rma
    log_file = None
    taxa_file = None
    if not verify_only:
        nrows, unres = ensure_taxa_table(args.acc2taxid, info["hit_accessions"], args.blast_db,
                                         lambda m: print("  " + m, flush=True))
        if nrows > 0:
            taxa_file = args.acc2taxid
        else:
            notes.append("no TaxIDs found for the hit accessions - importing without taxonomy")
        if unres:
            notes.append(f"{unres} hit accession(s) without TaxID in the database")
        cmd = build_blast2rma_cmd(args.blast2rma, xml, fasta, rma_out, args.mode, args.reads,
                                  not args.no_compression, args.taxa_option, taxa_file,
                                  args.import_args)
        log_file = os.path.join(log_dir, logtag + ".blast2rma.log")
        res["_log"] = log_file
        rc, err = run_tool(cmd, log_file, args.timeout)
        if err:
            res["notes"] = err
            return res
        if rc != 0:
            notes.append(f"blast2rma exit code {rc}")
            if os.path.isfile(rma_out):  # never leave a partial file that a rerun would skip
                os.remove(rma_out)
                notes.append("partial .rma6 removed")

    # 4. output exists?
    outs_ok = os.path.isfile(rma_out) and os.path.getsize(rma_out) > 0
    if not outs_ok:
        notes.append(f"output missing/empty: {os.path.basename(rma_out)}")

    # 5. cross-check counts
    expected = info["iterations"]  # every <Iteration> is one query, hit or no hit
    counts = {}
    if log_file and os.path.isfile(log_file):
        lg = parse_log(log_file)
        if lg["first_total_reads"] is not None:
            counts["blast2rma log"] = lg["first_total_reads"]
            res["log_reads"] = lg["first_total_reads"]
        if lg["errors"]:
            notes.append("blast2rma log errors: " + " | ".join(lg["errors"][:2]))
    if args.rma2info and os.path.isfile(rma_out):
        n, err = rma2info_count(args.rma2info, rma_out, args.rma2info_args)
        if n is not None:
            counts["saved file (rma2info)"] = n
            res["saved_file_reads"] = n
        else:
            notes.append(err)

    # 5b. taxonomy summary:  rma2info -i <rma6> -m -c2c Taxonomy -n true -s > <sample>.summary.txt
    if args.summary and os.path.isfile(rma_out) and os.path.getsize(rma_out) > 0:
        if not args.rma2info:
            notes.append("summary skipped: rma2info not found")
        else:
            sfile = os.path.splitext(rma_out)[0] + ".summary.txt"
            err = write_summary(args.rma2info, rma_out, sfile, args.summary_args, args.timeout)
            if err:
                notes.append(err)
            else:
                res["summary_file"] = sfile

    count_ok = bool(counts)
    for src, n in counts.items():
        if n != expected:
            count_ok = False
            notes.append(f"{src}: {n} reads vs {expected} in XML (diff {n - expected:+d})")
    if not counts:
        notes.append("no read count could be obtained - cannot verify")

    # 6. optional per-read check
    read_ok = True
    if args.read_level:
        if not args.rma2info:
            notes.append("--read-level needs rma2info")
            read_ok = False
        elif os.path.isfile(rma_out):
            names, err = rma2info_read_names(args.rma2info, rma_out, args.classification,
                                             args.rma2info_args)
            if names is None:
                notes.append(err)
                read_ok = False
            else:
                missing = sorted(info["unique_ids"] - names)
                res["missing_ids"] = len(missing)
                if missing:
                    read_ok = False
                    mf = os.path.join(log_dir, logtag + ".missing_ids.txt")
                    with open(mf, "w") as fh:
                        fh.write("\n".join(missing) + "\n")
                    notes.append(f"{len(missing)} XML queries not found in the .rma6 "
                                 f"(see {os.path.basename(mf)}; reads with no assignment "
                                 f"may be omitted by rma2info)")

    if outs_ok and count_ok and read_ok:
        res["status"] = "PASS"
    res["notes"] = "; ".join(notes)
    return res


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("folder", help="a BLAST XML file, or a folder containing BLAST XML files "
                                   "(with --recursive also the sub-folders)")
    ap.add_argument("--megan-dir", help="MEGAN Community Edition install folder "
                                        "(contains tools/blast2rma and tools/rma2info)")
    ap.add_argument("--blast2rma", help="path to blast2rma (default: <megan-dir>/tools/blast2rma)")
    ap.add_argument("--rma2info", help="path to rma2info (default: <megan-dir>/tools/rma2info)")
    ap.add_argument("--blast-db", required=True,
                    help="the BLAST database the XML files were made with (e.g. /db/nt): the TaxIDs of the hit "
                         "accessions are read from it (blastdbcmd) into acc2taxid.tsv")
    ap.add_argument("--acc2taxid", help="where to write the Accession<TAB>TaxID table (default: <out-dir>/acc2taxid.tsv)")
    ap.add_argument("--taxa-option", default="-s2t",
                    help="blast2rma option that receives the table (default -s2t; -a2t is the accession-to-taxonomy option)")
    ap.add_argument("--mode", default="BlastX", choices=["BlastN", "BlastX", "BlastP"],
                    help="BLAST flavour of the XML (default BlastX; use BlastN for blastn / nt searches)")
    ap.add_argument("--reads", default="long", choices=["short", "long"],
                    help="type of reads that were BLASTed: long (default; -lg, long-read LCA) "
                         "or short (naive LCA)")
    ap.add_argument("--assign", default="readCount", choices=["readCount", "alignedBases"],
                    help="what MEGAN counts per taxon: number of reads (default) or aligned nucleotides")
    ap.add_argument("--out-dir", help="where to write .rma6 files (default: next to each XML)")
    ap.add_argument("--pattern", default=".xml", help="file extension to pick up (default .xml)")
    ap.add_argument("--recursive", action="store_true", help="also search sub-folders")
    ap.add_argument("--rma-ext", default=".rma6", help="output extension (default .rma6)")
    ap.add_argument("--fasta-dir", help="folder holding the query FASTA files (default: next to each XML)")
    ap.add_argument("--no-fasta", action="store_true", help="do not load FASTA files")
    ap.add_argument("--require-fasta", action="store_true",
                    help="fail an XML if no matching FASTA is found (default: warn and import without it)")
    ap.add_argument("--no-compression", action="store_true",
                    help="turn off \"use compression\" (-c false); default: compression on")
    ap.add_argument("--import-args", default="",
                    help="extra blast2rma options, e.g. \"-ms 50 -me 0.01 -top 10 -supp 0\"")
    ap.add_argument("--rma2info-args", default="", help="extra args for rma2info")
    ap.add_argument("--no-summary", dest="summary", action="store_false",
                    help="do not write <sample>.summary.txt (rma2info taxonomy summary) next to each .rma6")
    ap.add_argument("--summary-args", default="-m -c2c Taxonomy -n true -s",
                    help="arguments for `rma2info -i <rma6> ... > <sample>.summary.txt` (default \"-m -c2c Taxonomy -n true -s\")")
    ap.add_argument("--read-level", action="store_true",
                    help="also verify every individual read name (needs rma2info)")
    ap.add_argument("--classification", default="Taxonomy", help="classification for --read-level (default Taxonomy)")
    ap.add_argument("--force", action="store_true", help="re-import even if an .rma6 already exists")
    ap.add_argument("--verify-existing", action="store_true",
                    help="for XMLs whose .rma6 already exists, skip the import but still run the cross-check")
    ap.add_argument("--timeout", type=int, default=6 * 3600, help="seconds per file (default 21600)")
    args = ap.parse_args()
    READ_PRESETS["long"][-1] = args.assign
    READ_PRESETS["short"][-1] = args.assign

    folder = os.path.abspath(args.folder)
    single_file = os.path.isfile(folder)
    if single_file:
        args.recursive = False
        xml_root = os.path.dirname(folder)
    elif os.path.isdir(folder):
        xml_root = folder
    else:
        sys.exit(f"Not a file or folder: {folder}")

    def find_tool(explicit, name):
        if explicit:
            return explicit if (os.path.isfile(explicit) or shutil.which(explicit)) else None
        if args.megan_dir:
            for cand in (name, name + ".exe", name + ".bat", name + ".sh"):
                f = os.path.join(args.megan_dir, "tools", cand)
                if os.path.isfile(f):
                    return f
        return shutil.which(name)

    args.blast2rma = find_tool(args.blast2rma, "blast2rma")
    if not args.blast2rma:
        sys.exit("blast2rma not found - give --megan-dir <MEGAN install folder> or --blast2rma <path>")
    args.rma2info = find_tool(args.rma2info, "rma2info")
    if not args.rma2info:
        print("WARNING: rma2info not found - saved-file read counts cannot be checked "
              "(give --megan-dir or --rma2info)")
    out_dir = os.path.abspath(args.out_dir) if args.out_dir else None
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)
    args.acc2taxid = os.path.abspath(args.acc2taxid) if args.acc2taxid else os.path.join(out_dir or xml_root, "acc2taxid.tsv")
    log_dir = os.path.join(out_dir or xml_root, "megan_logs")
    os.makedirs(log_dir, exist_ok=True)

    ext = args.pattern.lower()
    files = []
    if single_file:
        files = [folder]
    elif args.recursive:
        for root, dirs, fs in os.walk(folder):
            # do not descend into our own output / log folders
            dirs[:] = [d for d in dirs if os.path.join(root, d) != log_dir
                       and not (out_dir and os.path.join(root, d) == out_dir)]
            files += [os.path.join(root, f) for f in fs if f.lower().endswith(ext)]
    else:
        files = [os.path.join(folder, f) for f in os.listdir(folder) if f.lower().endswith(ext)]
    files.sort()
    if not files:
        sys.exit(f"No *{ext} files found in {folder}")

    print(f"Found {len(files)} XML file(s) in {folder}\nReads: {args.reads}  |  mode: {args.mode}"
          f"  |  output: {out_dir or 'next to each XML'}\n")
    results = []
    for i, xml in enumerate(files, 1):
        print(f"[{i}/{len(files)}] {os.path.relpath(xml, xml_root)} ...", flush=True)
        try:
            sub = os.path.relpath(os.path.dirname(xml), xml_root)
            r = process_one(xml, args, out_dir, log_dir, "" if sub == "." else sub)
        except Exception as e:  # never let one file stop the batch
            r = {"file": os.path.basename(xml), "status": "FAIL", "reads_type": args.reads,
                 "notes": f"unexpected error: {e!r}"}
        results.append(r)
        if r["status"] == "FAIL" and r.get("_log") and os.path.isfile(r["_log"]):
            print(f"    --- last lines of {r['_log']} ---")
            with open(r["_log"], encoding="utf-8", errors="replace") as lf:
                for ln in lf.read().splitlines()[-15:]:
                    print("    | " + ln)
            print("    ---")
        print(f"    {r['status']}  XML={r.get('xml_queries', '')}  log={r.get('log_reads', '')}"
              f"  rma6={r.get('saved_file_reads', '')}  {r.get('notes', '')}", flush=True)

    cols = ["file", "status", "reads_type", "xml_queries", "xml_unique", "xml_no_hits", "fasta_file",
            "fasta_seqs", "log_reads", "saved_file_reads", "missing_ids", "output", "summary_file", "notes"]
    stamp = dt.datetime.now().strftime("%Y%m%d_%H%M%S")
    csv_path = os.path.join(out_dir or xml_root, f"megan_batch_summary_{stamp}.csv")
    with open(csv_path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, restval="", extrasaction="ignore")
        w.writeheader()
        w.writerows(results)

    n_pass = sum(r["status"] == "PASS" for r in results)
    n_skip = sum(r["status"] == "SKIPPED" for r in results)
    failed = [r for r in results if r["status"] == "FAIL"]
    print(f"\n{n_pass} passed, {n_skip} skipped (already imported), {len(failed)} failed "
          f"of {len(results)}. Summary: {csv_path}")
    for r in failed:
        print(f"  FAIL: {r['file']}: {r.get('notes', '')}")
    sys.exit(0 if not failed else 1)


if __name__ == "__main__":
    main()
