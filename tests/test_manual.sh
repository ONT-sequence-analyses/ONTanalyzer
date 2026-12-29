#!/usr/bin/env bash
# Every ONTanalyzer command in the tutorials of docs/ONTanalyzer_Manual.md must be accepted (checked with --dry-run, mock tools).
set -u
HERE="$(cd "$(dirname "$0")" && pwd)"; ROOT="$(dirname "$HERE")"
python3 -I - "$ROOT" <<'PY'
import re, subprocess, os, sys, tempfile, gzip
base = sys.argv[1]
md = open(base + "/docs/ONTanalyzer_Manual.md").read()
part1 = md[md.index("# Part 1"):md.index("# Part 2")]
cmds = []
for b in re.findall(r"```bash\n(.*?)```", part1, flags=re.S):
    b = re.sub(r"\\\n\s*", " ", b)
    for l in b.split("\n"):
        l = re.sub(r"\s+#.*$", "", l).strip()
        if l.startswith("ONTanalyzer "):
            cmds.append(l)
D = tempfile.mkdtemp(prefix="manualtest")
os.chdir(D)
for d in ["pod5/run1", "project/run1/pod5", "project/run2/sub/pod5", "duplex_bams", "results/run1/01_basecalling/duplex",
          "results/run1/02_cleanreads/fastq", "out", "megan/tools", "ntdb", "taxdump", "busco", "fasta", "xmls"]:
    os.makedirs(d, exist_ok=True)
for f in ["pod5/run1/a.pod5", "project/run1/pod5/a.pod5", "project/run2/sub/pod5/b.pod5", "duplex_bams/barcode01.duplex.bam",
          "results/run1/01_basecalling/duplex/barcode01.duplex.bam", "results/run1/02_cleanreads/fastq/barcode01.clean.fastq", "my_settings.conf", "xmls/a.xml"]:
    open(f, "w").close()
open("reads.fastq", "w").write("@r\nACGT\n+\nIIII\n")
open("fasta/BC01.fasta", "w").write(">a\nACGT\n")
open("reads.fasta", "w").write(">a\nACGT\n")
gzip.open("reads.fastq.gz", "wt").write("@r\nACGT\n+\nIIII\n")
for f in ["contaminants.fasta", "phix_and_human.fasta", "mito.fasta", "chloroplast.fasta", "related_genome.fasta"]:
    open(f, "w").write(">a\nACGT\n")
open("c.conf", "w").write("MEGAN_DIR=%s/megan\nBLAST_DB=%s/ntdb\n" % (D, D))
env = dict(os.environ); env["PATH"] = base + "/tests/mock_bin:" + env["PATH"]
bad = n = 0
for c in cmds:
    w = c.split()
    if w[1] in ("check", "report", "workflows", "MakeSyntax") or "--help" in w:
        continue
    full = c.replace("ONTanalyzer", base + "/bin/ONTanalyzer", 1)
    if "--dry-run" not in w: full += " --dry-run"
    if "-c" not in w: full += " -c c.conf"
    full = full.replace("/db/nt", D + "/ntdb").replace("/db/taxdump", D + "/taxdump").replace("/db/busco", D + "/busco")
    r = subprocess.run(full, shell=True, capture_output=True, text=True, env=env, timeout=120)
    n += 1
    if r.returncode != 0 or "unknown option" in r.stdout + r.stderr:
        bad += 1; print("  FAIL  " + c); print("        " + (r.stdout + r.stderr).strip().split("\n")[-1])
print("  manual: %d tutorial commands checked, %d failed" % (n, bad))
sys.exit(1 if bad or n < 20 else 0)
PY
rc=$?
[ $rc = 0 ] && echo "MANUAL TESTS PASSED" || { echo "MANUAL TESTS FAILED"; exit 1; }
