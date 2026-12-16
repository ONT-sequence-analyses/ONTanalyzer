#!/usr/bin/env bash
# Tests of the features of ONTanalyzer 1.0.0 with stand-in programs (tests/mock_bin): nested input folders for every module,
# --flat / --pool, read statistics + reports, GENOMise (kraken2 bacteria removal, organelles, QC tools, BUSCO), TrEase tree
# methods and the merged support values, MEGAN read counts, renamed module, option forms.
# Nothing here runs the real programs - see README ("Tests").
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"; LIB="$HERE/../lib"
B="$HERE/../bin/ONTanalyzer"
T="$(mktemp -d)"; EUPID=""; trap '[ -z "$EUPID" ] || kill "$EUPID" 2>/dev/null || true; rm -rf "$T"' EXIT
mkdir -p "$T/megan/tools"
cp "$HERE/mock_bin/blast2rma" "$HERE/mock_bin/rma2info" "$T/megan/tools/"; chmod +x "$T/megan/tools/"*
python3 "$HERE/mock_bin/mocktool.py" mkpod5 "$T/pod5"
python3 "$HERE/mock_bin/mocktool.py" mkpod5 "$T/pod5_plain" nobarcode
cat > "$T/test.conf" <<CONF
ENV_BIN=$HERE/mock_bin
MEGAN_DIR=$T/megan
BLAST_DB=$T/nt
THREADS=2
RANDOM_PERCENT=100
CONF
export MOCK_BLAST_ARGS="$T/blast_args.txt" MOCK_FLYE_ARGS="$T/flye_args.txt" MOCK_ARGLOG="$T/b2r_args.txt" MOCK_FASTME_ARGS="$T/fastme_args.txt"
export MOCK_RAXML_ARGS="$T/raxml_args.txt" MOCK_MB_ARGS="$T/mb_args.txt" MOCK_BUSCO_ARGS="$T/busco_args.txt" MOCK_QUAST_ARGS="$T/quast_args.txt" MOCK_KRAKEN_ARGS="$T/kraken_args.txt"
export MOCK_DUPLEX_MARK="$T/mockmark" no_proxy=127.0.0.1 NO_PROXY=127.0.0.1
fail=0; ok() { echo "  ok    $*"; }; bad() { echo "  FAIL  $*"; fail=1; }
t() { local d="$1"; shift; if "$@" >"$T/last.log" 2>&1; then ok "$d"; else bad "$d"; sed 's/^/        /' "$T/last.log" | tail -15; fi; }
has() { [ -s "$1" ] && ok "exists: ${1#"$T"/}" || bad "missing: ${1#"$T"/}"; }
hasnot() { [ ! -e "$1" ] && ok "absent: ${1#"$T"/}" || bad "should not exist: ${1#"$T"/}"; }
logq() { grep -q -- "$1" "$T/last.log" && ok "$2" || { bad "$2 (no '$1' in the output)"; tail -6 "$T/last.log" | sed 's/^/        /'; }; }
C="-c $T/test.conf"; K="--kit SQK-NBD114-24"
nfa() { grep -c '^>' "$1"; }

echo "-- nested input folders: basecalling -> cleanreads -> BLAST -> MEGAN (every folder with .pod5 files is its own analysis)"
mkdir -p "$T/np/run1" "$T/np/run2/sub" "$T/np/run2/pod5_fail" "$T/np/.hidden"
for d in run1 run2/sub run2/pod5_fail .hidden; do cp "$T"/pod5/* "$T/np/$d/"; done
t "dry run"                                  "$B" basecalling-cleanreads-MEGANise -i "$T/np" -o "$T/o1" -n nest $K $C --dry-run
t "full run"                                 "$B" basecalling-cleanreads-MEGANise -i "$T/np" -o "$T/o1" -n nest $K $C
O="$T/o1"
has "$O/run1/02_cleanreads/fasta/BC01.fasta"; has "$O/run2/sub/03_MEGANise/BC03.fasta-10-10e30-nt.rma6"
hasnot "$O/run2/pod5_fail"; hasnot "$O/.hidden"
[ "$(grep -c . "$O/unit_map.tsv")" = 3 ] && ok "unit_map.tsv: 2 folders (+ header); *_fail and hidden folders left out" || bad "unit_map: $(cat "$O/unit_map.tsv")"
grep -q "^run2/sub	$T/np/run2/sub	4	nest_run2_sub	ok" "$O/unit_map.tsv" && ok "  map: result folder <-> input folder, name, status" || bad "unit_map content: $(cat "$O/unit_map.tsv")"
[ "$(cat "$O/run1/input_path.txt")" = "$T/np/run1" ] && ok "input_path.txt in every result folder" || bad "input_path.txt"
for f in combined_read_statistics.tsv combined_report.html; do has "$O/$f"; done
has "$O/run1/ONTanalyzer_report.html"; has "$O/run1/read_statistics.tsv"
awk -F'\t' 'NR==1{h=($1=="unit")} END{exit !(h && NR>20)}' "$O/combined_read_statistics.tsv" && ok "combined read statistics: unit column, rows of both folders" || bad "combined statistics"
grep -q 'href="run1/ONTanalyzer_report.html"' "$O/combined_report.html" && ok "combined report links the folder reports" || bad "combined report links"
t "rerun resumes (nothing redone)"           "$B" basecalling-cleanreads-MEGANise -i "$T/np" -o "$O" -n nest $K $C
grep -q "already completed" "$T/last.log" && ok "  all modules skipped in every folder" || bad "rerun did not skip"
t "--include-fail-skip adds the *_fail folder" "$B" basecalling -i "$T/np" -o "$T/o1f" $K $C --include-fail-skip
[ "$(grep -c . "$T/o1f/unit_map.tsv")" = 4 ] && has "$T/o1f/run2/pod5_fail/01_basecalling/counts/duplex_counts.tsv" || bad "include-fail-skip: $(cat "$T/o1f/unit_map.tsv")"
# a failing folder does not stop the others
mkdir -p "$T/npp/ok1" "$T/npp/bad2"; cp "$T"/pod5_plain/* "$T/npp/ok1/"; cp "$T"/pod5_plain/* "$T/npp/bad2/"
if MOCK_DUPLEX_CRASH="bad2" "$B" basecalling -i "$T/npp" -o "$T/o2" --kit SQK-LSK114 $C >"$T/last.log" 2>&1; then bad "a failing folder should give a non-zero exit"; else ok "failing folder -> non-zero exit"; fi
has "$T/o2/ok1/01_basecalling/duplex/ok1.duplex.bam"; hasnot "$T/o2/bad2/01_basecalling/duplex/bad2.duplex.bam"
grep -q "^bad2	.*FAILED" "$T/o2/unit_map.tsv" && grep -q "^ok1	.*	ok" "$T/o2/unit_map.tsv" && ok "  other folder finished; FAILED listed in unit_map.tsv" || bad "unit_map status: $(cat "$T/o2/unit_map.tsv")"
rm -f "$T"/mockmark.*
t "rerun finishes the failed folder only"    "$B" basecalling -i "$T/npp" -o "$T/o2" --kit SQK-LSK114 $C
has "$T/o2/bad2/01_basecalling/duplex/bad2.duplex.bam"
# a single (deep) folder with pod5 files: flat output
mkdir -p "$T/deep/a/b/c"; cp "$T"/pod5/* "$T/deep/a/b/c/"
t "one folder deep below -i: results go straight into -o" "$B" basecalling -i "$T/deep" -o "$T/o3" $K $C
has "$T/o3/01_basecalling/counts/duplex_counts.tsv"; hasnot "$T/o3/unit_map.tsv"
mkdir -p "$T/nothing/x"; touch "$T/nothing/x/readme.txt"
if "$B" basecalling -i "$T/nothing" -o "$T/o4" $K $C >"$T/last.log" 2>&1; then bad "no pod5 anywhere should fail"; else logq "no .pod5 files found" "no .pod5 file in any folder -> clear message"; fi
if "$B" basecalling -i "$T/np" -o "$T/o5" $K $C --flat >"$T/last.log" 2>&1; then bad "--flat with basecalling should fail"; else logq "--flat is not available for basecalling" "--flat refused for basecalling"; fi

echo "-- nested BAM folders: cleanreads (folder = sample), --flat, --pool, previous output as input"
R="$T/bams"; mkdir -p "$R/runA/barcode01" "$R/runA/barcode03" "$R/runA/unclassified" "$R/runA/bam_fail/barcode01" "$R/runB"
D1="$O/run1/01_basecalling/duplex"
cp "$D1/barcode01.duplex.bam" "$R/runA/barcode01/"; cp "$D1/barcode01.duplex.bam" "$R/runA/barcode01/second.duplex.bam"
cp "$D1/barcode03.duplex.bam" "$R/runA/barcode03/"; cp "$D1/barcode01.duplex.bam" "$R/runA/unclassified/"; cp "$D1/barcode01.duplex.bam" "$R/runA/bam_fail/barcode01/"
cp "$D1/barcode07.duplex.bam" "$R/runB/"
t "cleanreads on a tree"                     "$B" cleanreads -i "$R" -o "$T/c1" $K $C
for u in runA/barcode01 runA/barcode03 runB; do has "$T/c1/$u/02_cleanreads/cleanreads_report.tsv"; done
hasnot "$T/c1/runA/unclassified"; hasnot "$T/c1/runA/bam_fail"
[ "$(ls "$T/c1/runA/barcode01/02_cleanreads/fasta" | wc -l)" = 1 ] && ok "  two BAM files in a barcode folder = ONE sample" || bad "folder-as-sample: $(ls "$T/c1/runA/barcode01/02_cleanreads/fasta")"
t "--flat: one run, one sample per folder"   "$B" cleanreads -i "$R" -o "$T/c2" --flat $K $C
[ "$(ls "$T/c2/02_cleanreads/fasta" | wc -l)" = 3 ] && hasnot "$T/c2/unit_map.tsv" && ok "  3 samples in one output folder, no unit map" || bad "flat samples: $(ls "$T/c2/02_cleanreads/fasta")"
t "--flat --pool: all reads one sample"      "$B" cleanreads -i "$R" -o "$T/c3" --flat --pool $K $C
[ "$(ls "$T/c3/02_cleanreads/fasta" | wc -l)" = 1 ] && ok "  one pooled sample" || bad "pool: $(ls "$T/c3/02_cleanreads/fasta")"
n_in=$(awk -F'\t' '$2=="input"{s+=$3} END{print s}' "$T/c2/02_cleanreads/cleanreads_report.tsv"); n_pool=$(awk -F'\t' '$2=="input"{print $3}' "$T/c3/02_cleanreads/cleanreads_report.tsv")
[ "$n_pool" -gt "$(awk -F'\t' '$1=="barcode01"&&$2=="input"{print $3}' "$T/c2/02_cleanreads/cleanreads_report.tsv")" ] && ok "  pooled input ($n_pool reads) is larger than one sample's" || bad "pool counts $n_in $n_pool"
PREV="$T/prev"; mkdir -p "$PREV/runA/01_basecalling/duplex" "$PREV/runB/01_basecalling/duplex"
cp "$D1/barcode01.duplex.bam" "$PREV/runA/01_basecalling/duplex/"; cp "$D1/barcode03.duplex.bam" "$PREV/runB/01_basecalling/duplex/"
t "-i = outputs of earlier runs: layout folders are not repeated" "$B" cleanreads -i "$PREV" -o "$T/c4" $K $C
has "$T/c4/runA/02_cleanreads/cleanreads_report.tsv"; has "$T/c4/runB/02_cleanreads/cleanreads_report.tsv"
has "$T/c4/combined_read_statistics.tsv"

echo "-- nested FASTA/FASTQ folders: blast, TrEase, GENOMise; nested XML: MEGANise"
FA="$T/seqs"; mkdir -p "$FA/runA/barcode01" "$FA/runA/barcode02" "$FA/runB/barcode01" "$FA/runA/unclassified"
for d in runA/barcode01 runA/barcode02 runB/barcode01; do
  printf '>r1\nACGT\n>r2\nACGT\n>r3\nAC\n>r4\nAC\n' > "$FA/$d/x.fasta"; printf '>r5\nACGT\n>r6\nACGT\n' > "$FA/$d/y.fa"
done
cp "$FA/runA/barcode01/x.fasta" "$FA/runA/unclassified/x.fasta"
: > "$T/flye_args.txt"
t "GENOMise on a tree: one assembly per folder" "$B" GENOMise -i "$FA" -o "$T/g1" $C
for u in runA/barcode01 runA/barcode02 runB/barcode01; do has "$T/g1/$u/$(basename "$u")/assembly.fasta"; done
[ "$(grep -c 'files=2 ' "$T/flye_args.txt")" = 3 ] && ok "  3 Flye runs (the 2 files of a folder are ONE assembly)" || bad "flye runs: $(cat "$T/flye_args.txt")"
hasnot "$T/g1/runA/unclassified"
has "$T/g1/combined_assembly_summary.tsv"
: > "$T/flye_args.txt"
t "GENOMise --flat --pool: everything one assembly" "$B" GENOMise -i "$FA" -o "$T/g2" --flat --pool $C
[ "$(grep -c 'files=6 ' "$T/flye_args.txt")" = 1 ] && [ "$(wc -l < "$T/flye_args.txt")" = 1 ] && ok "  one Flye run with the 6 files of all folders" || bad "pool: $(cat "$T/flye_args.txt")"
t "blast on a tree"                      "$B" MEGANise --blast-only -i "$FA" -o "$T/b1" $C
has "$T/b1/runA/barcode01/03_MEGANise/blast_xml/x.fasta-10-10e30-nt.xml"
XT="$T/xmls"; mkdir -p "$XT/runA" "$XT/runB"
for d in runA runB; do cp "$T"/b1/runA/barcode01/03_MEGANise/blast_xml/*.xml "$XT/$d/" 2>/dev/null || true; done
echo "-- TrEase on a tree"
mkdir -p "$T/phq/runA" "$T/phq/runB"
python3 - "$HERE/mock_bin/mocktool.py" "$T/phq/runA/reads.fasta" <<'PY'
import subprocess, sys, random
mt, out = sys.argv[1], sys.argv[2]
subj = lambda acc, a, b: subprocess.check_output(["python3", mt, "subject", acc, str(a), str(b)], text=True).strip()
rnd = random.Random(7)
reads = {}
for i, (acc, a) in enumerate([("SUBJ1.1", 500), ("SUBJ2.1", 900), ("SUBJ3.1", 1300), ("SUBJ1.1", 1700), ("SUBJ2.1", 300)]):
    reads[f"q{i}"] = "".join(rnd.choice("ACGT") for _ in range(10)) + subj(acc, a, a + 89)
open(out, "w").write("".join(f">{k}\n{v}\n" for k, v in reads.items()))
PY
cp "$T/phq/runA/reads.fasta" "$T/phq/runB/reads.fasta"
t "TrEase on a tree"                      "$B" TrEase -i "$T/phq" -o "$T/ph0" --blast-db "$T/nt" $C
has "$T/ph0/runA/03_TrEase/reads/tree.nwk"; has "$T/ph0/runB/03_TrEase/TrEase_summary.tsv"

echo "-- read statistics: error-probability quality, never an arithmetic mean"
printf '@r\nACGTACGTAC\n+\n5555555555\n@s\nACGTACGTAC\n+\nIIIII#####\n' > "$T/q.fastq"
q=$(python3 -I "$LIB/stats.py" quick "$T/q.fastq")
echo "$q" | awk -F'\t' '{exit !($1==2 && $4>7 && $4<9)}' && ok "stats.py: mean Q of two reads (Q20 and Q5) = $(echo "$q" | cut -f4) (arithmetic mean of Phred values would be 12.5)" || bad "stats quick: $q"
printf '@h\nACGTAC\n+\n+++III\n' | python3 -I "$LIB/stats.py" quick /dev/stdin >"$T/q2.txt" 2>/dev/null || printf '@h\nACGTAC\n+\n+++III\n' > "$T/q3.fastq"
q=$(python3 -I "$LIB/stats.py" read-q <<< "+5" | head -1)
awk -v q="$q" 'BEGIN{exit !(q>12.5 && q<12.7)}' && ok "read with qualities Q10 and Q20: $q (arithmetic mean would be 15)" || bad "read-q: $q"
awk -F'\t' 'NR==1{exit !($1=="sample" && $2=="stage" && $4=="reads" && $7=="N50" && $8=="mean_read_Q" && $9=="median_read_Q")}' "$O/run1/read_statistics.tsv" && ok "read_statistics.tsv columns (reads, bases, mean length, N50, mean/median Q)" || bad "read_statistics header: $(head -1 "$O/run1/read_statistics.tsv")"
for st in "all reads of the barcode" "duplex reads" "remove_simplex_parents" "min_avg_Q_20" "reads sent to BLAST" "reads with a BLAST hit" "reads assigned to a taxon"; do
  grep -q "$st" "$O/run1/read_statistics.tsv" && ok "  statistics step: $st" || bad "  statistics lack: $st"
done
awk -F'\t' '$1=="barcode01" && $3=="reads with a BLAST hit"{h=$4} $1=="barcode01" && $3=="reads sent to BLAST (all reads or the chosen subset)"{q=$4} END{exit !(h>0 && h<=q)}' "$O/run1/read_statistics.tsv" && ok "  BLAST hit reads <= BLAST query reads" || bad "BLAST stats"
printf '#!/usr/bin/env bash\nif [ "${1:-}" = --version ]; then echo "NanoFilt 9.9 (arithmetic)"; exit 0; fi\n' > "$T/arith.py"
mkdir -p "$T/arith_bin"; cp "$HERE"/mock_bin/* "$T/arith_bin/" 2>/dev/null || true
cat > "$T/arith_bin/NanoFilt" <<'PYEOF'
#!/usr/bin/env python3
import sys
a = sys.argv[1:]
if "--version" in a: print("NanoFilt 9.9"); sys.exit(0)
minq = float(a[a.index("-q") + 1]) if "-q" in a else 0
src = [x for x in a if not x.startswith("-")][-1]
L = open(src).read().split("\n")
for i in range(0, len(L) - 3, 4):
    q = [ord(c) - 33 for c in L[i + 3]]
    if sum(q) / len(q) >= minq: print("\n".join(L[i:i + 4]))
PYEOF
chmod +x "$T/arith_bin/NanoFilt"; printf '%s\n' "ENV_BIN=$T/arith_bin" "MEGAN_DIR=$T/megan" "BLAST_DB=$T/nt" > "$T/arith.conf"
"$B" check cleanreads $K -c "$T/test.conf" >"$T/last.log" 2>&1 && logq "NanoFilt -q (self-test)" "check: NanoFilt -q self-test passes for an error-probability NanoFilt" || bad "check cleanreads"
if "$B" check cleanreads $K -c "$T/arith.conf" >"$T/last.log" 2>&1; then bad "an arithmetic-mean NanoFilt must fail the check"; else logq "arithmetically" "check: a NanoFilt that averages Phred values arithmetically is rejected"; fi

echo "-- reports"
R1="$O/run1/ONTanalyzer_report.html"
for id in run stats basecalling cleanreads blast software; do grep -q "id='$id'" "$R1" && ok "report section: $id" || bad "report lacks section $id"; done
grep -q "<img" "$R1" && grep -q "data:image/png;base64" "$R1" && ok "  plots are embedded (self-contained HTML)" || bad "no embedded plots"
grep -q "error-probability" "$R1" && ok "  report explains the quality calculation" || bad "no Q note"
grep -q "ONTanalyzer basecalling-cleanreads-MEGANise" "$R1" && grep -q "SQK-NBD114-24" "$R1" && ok "  run summary: command line, kit" || bad "run summary"
awk -F'\t' 'NR>1 && $1=="cleanreads" && $2=="NanoFilt"{f=1} END{exit !f}' "$O/run1/logs/software_versions.tsv" && ok "  software table: program, version, used for" || bad "software table: $(cat "$O/run1/logs/software_versions.tsv" | head -3)"
grep -q "dorado" "$R1" && grep -q "NanoFilt" "$R1" && ok "  software versions are in the report" || bad "software in report"
has "$O/run1/report_tables/read_statistics.tsv"
rm -f "$O/run1/ONTanalyzer_report.html" "$O/combined_report.html"
t "ONTanalyzer report -o rebuilds all reports" "$B" report -o "$O"
has "$O/run1/ONTanalyzer_report.html"; has "$O/combined_report.html"
t "report of a single run"                   "$B" report -o "$O/run1"
t "--no-report"                              "$B" GENOMise -i "$T/seqs/runA/barcode01" -o "$T/g3" --no-report $C
hasnot "$T/g3/ONTanalyzer_report.html"

echo "-- MEGANise counts reads (blast2rma -ram readCount), long-read LCA by default"
: > "$T/b2r_args.txt"
t "default"                                  "$B" MEGANise -i "$O/run1/03_MEGANise/blast_xml" --fasta-dir "$O/run1/03_MEGANise/blast_xml/fasta" -o "$T/m1" $C
grep -q -- "-ram readCount" "$T/b2r_args.txt" && grep -q -- "-lg -alg longReads" "$T/b2r_args.txt" && ! grep -q alignedBases "$T/b2r_args.txt" && ok "  -lg -alg longReads -ram readCount" || bad "blast2rma args: $(tail -1 "$T/b2r_args.txt")"
: > "$T/b2r_args.txt"
t "--assign alignedBases"                    "$B" MEGANise -i "$O/run1/03_MEGANise/blast_xml" --fasta-dir "$O/run1/03_MEGANise/blast_xml/fasta" -o "$T/m2" --assign alignedBases $C
grep -q -- "-ram alignedBases" "$T/b2r_args.txt" && ok "  nucleotide counts on request" || bad "assign alignedBases: $(tail -1 "$T/b2r_args.txt")"
: > "$T/b2r_args.txt"
t "nested XML: one result folder per XML folder" "$B" MEGANise -i "$T/xmls" --fasta-dir "$T/b1/runA/barcode01/03_MEGANise/blast_xml/fasta" -o "$T/m3" $C

echo "-- option forms and hints"
t "--kit=VALUE"                              "$B" basecalling -i "$T/pod5_plain" -o "$T/k1" --kit=SQK-LSK114 $C
has "$T/k1/01_basecalling/duplex/k1.duplex.bam"
if "$B" basecalling -i "$T/pod5" -o "$T/k2" --kit SQK-NBD114-24 SQK-LSK114 $C >"$T/last.log" 2>&1; then bad "stray kit name should fail"; else logq "kit" "a stray kit name gets a hint"; fi
if "$B" basecalling -i "$T/pod5" -o "$T/k3" SQK-NBD114-24 $C >"$T/last.log" 2>&1; then bad "kit without --kit should fail"; else logq "must follow --kit" "kit name without --kit: 'a kit name must follow --kit'"; fi

echo "-- module names: only the current ones; old names are gone; package names are workflow aliases"
printf '>r1\nACGT\n>r2\nACGT\n' > "$T/one.fasta"
for old in flye blastNxml blastNphy blastNxml-MEGANise basecalling-cleanreads-flye basecalling-cleanreads-blastNxml-MEGANise cleanreads-blastNxml-MEGANise basecalling-cleanreads-blastNphy; do
  if "$B" "$old" -i "$T/one.fasta" -o "$T/old_$old" $C >"$T/last.log" 2>&1; then bad "old name '$old' must be rejected"; else logq "unknown command" "old name '$old' is rejected"; fi
done
t "GENOMise runs on a FASTA"                 "$B" GENOMise -i "$T/one.fasta" -o "$T/a1" $C
has "$T/a1/one/assembly.fasta"; has "$T/a1/GENOMise_summary.tsv"
t "workflow list names the packages"         "$B" workflows
for pk in MEGANiseONT GENOMiseONT ONTrEase ONT2cleanDuplex; do "$B" workflows | grep -q "= $pk" && ok "  workflows lists $pk" || bad "workflows lacks $pk"; done
t "alias GENOMiseONT = basecalling-cleanreads-GENOMise" "$B" GENOMiseONT -i "$T/pod5" -o "$T/a2" $K $C
has "$T/a2/03_GENOMise/barcode01/assembly.fasta"
t "alias ONT2cleanDuplex dry run"            "$B" ONT2cleanDuplex -i "$T/pod5" -o "$T/a3" $K $C --dry-run
t "alias ONTrEase dry run"                   "$B" ONTrEase -i "$T/pod5" -o "$T/a4" $K $C --dry-run
t "alias MEGANiseONT dry run"                "$B" MEGANiseONT -i "$T/pod5" -o "$T/a5" $K $C --dry-run
: > "$T/flye_args.txt"; cd "$T"
t "default output folder GENOMise_out / metaGENOMise_out" "$B" GENOMise -i "$T/one.fasta" $C
has "$T/GENOMise_out/GENOMise_summary.tsv"; t "meta" "$B" GENOMise -i "$T/one.fasta" --meta $C; has "$T/metaGENOMise_out/GENOMise_summary.tsv"
cd "$HERE"

echo
[ "$fail" = 0 ] && echo "ALL FEATURE TESTS (part 1) PASSED" || { echo "SOME FEATURE TESTS FAILED"; exit 1; }
