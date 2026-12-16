#!/usr/bin/env bash
# Tests of GENOMise (Kraken2 removal of Bacteria/Archaea, organelle assembly + read removal, organelle references from NCBI or
# files, QC tools, BUSCO) and of the TrEase tree methods (FastME / RAxML-NG / MrBayes, merged support values), with the
# stand-in programs of tests/mock_bin and a local stand-in for NCBI E-utilities. Real programs are not run.
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"; LIB="$HERE/../lib"
B="$HERE/../bin/ONTanalyzer"
T="$(mktemp -d)"; EUPID=""; trap '[ -z "$EUPID" ] || kill "$EUPID" 2>/dev/null || true; rm -rf "$T"' EXIT
mkdir -p "$T/megan/tools"; cp "$HERE/mock_bin/blast2rma" "$HERE/mock_bin/rma2info" "$T/megan/tools/"
printf 'ENV_BIN=%s/mock_bin\nMEGAN_DIR=%s/megan\nBLAST_DB=%s/nt\nTHREADS=2\nRANDOM_PERCENT=100\n' "$HERE" "$T" "$T" > "$T/test.conf"
export no_proxy=127.0.0.1 NO_PROXY=127.0.0.1
fail=0; ok() { echo "  ok    $*"; }; bad() { echo "  FAIL  $*"; fail=1; }
t() { local d="$1"; shift; if "$@" >"$T/last.log" 2>&1; then ok "$d"; else bad "$d"; sed 's/^/        /' "$T/last.log" | tail -15; fi; }
tf() { local d="$1"; shift; if "$@" >"$T/last.log" 2>&1; then bad "$d (should have failed)"; else ok "$d"; fi; }
has() { [ -s "$1" ] && ok "exists: ${1#"$T"/}" || bad "missing: ${1#"$T"/}"; }
hasnot() { [ ! -e "$1" ] && ok "absent: ${1#"$T"/}" || bad "should not exist: ${1#"$T"/}"; }
logq() { grep -q -- "$1" "$T/last.log" && ok "$2" || { bad "$2 (no '$1' in the output)"; tail -6 "$T/last.log" | sed 's/^/        /'; }; }
fileq() { grep -q -e "$1" "$2" && ok "$3" || { bad "$3 (no '$1' in ${2#"$T"/})"; tail -4 "$2" | sed 's/^/        /'; }; }
nofileq() { ! grep -q -- "$1" "$2" 2>/dev/null && ok "$3" || bad "$3 ('$1' found in ${2#"$T"/})"; }
col() { awk -F'\t' -v c="$2" 'NR==1{for(i=1;i<=NF;i++) if($i==c) k=i; next} {print $k}' "$1"; }   # col FILE NAME -> values
C="-c $T/test.conf"

# ---- input: 37 reads of 3 kb: 20 nuclear, 4 bacterial, 2 archaeal, 5 mitochondrial, 4 chloroplast, 2 nuclear copies of organelle DNA (numt)
python3 - "$T/g.fasta" "$T/mito.fa" "$T/chlo.fa" <<'PY'
import sys, random
r = random.Random(1); s = lambda n: "".join(r.choice("ACGT") for _ in range(n))
names = [f"plant{i}" for i in range(20)] + [f"bact{i}" for i in range(4)] + [f"arch{i}" for i in range(2)] + [f"mito{i}" for i in range(5)] + [f"chlo{i}" for i in range(4)] + ["numt1", "numt2"]
open(sys.argv[1], "w").write("".join(f">{n}\n{s(3000)}\n" for n in names))
open(sys.argv[2], "w").write(">mito|ref1 test mitochondrion\n" + "ACGT" * 1500 + "\n")
open(sys.argv[3], "w").write(">chlo|ref1 test chloroplast\n" + "ACGT" * 3000 + "\n")
PY
mkdir -p "$T/kdb/taxonomy"; echo "k2" > "$T/kdb/hash.k2d"
printf '1\t|\t1\t|\tno rank\t|\n131567\t|\t1\t|\tno rank\t|\n2\t|\t131567\t|\tsuperkingdom\t|\n2157\t|\t131567\t|\tsuperkingdom\t|\n562\t|\t2\t|\tspecies\t|\n2173\t|\t2157\t|\tspecies\t|\n9606\t|\t1\t|\tspecies\t|\n' > "$T/kdb/taxonomy/nodes.dmp"
export MOCK_FLYE_READS="$T/flye_reads.txt" MOCK_KRAKEN_ARGS="$T/kraken_args.txt" MOCK_BUSCO_ARGS="$T/busco_args.txt" MOCK_QUAST_ARGS="$T/quast_args.txt" MOCK_INSPECTOR_ARGS="$T/insp_args.txt" MOCK_MINIMAP2_ARGS="$T/mm2_args.txt" MOCK_FLYE_ARGS="$T/flye_args.txt"
S() { col "$1/GENOMise_summary.tsv" "$2" | head -1; }   # S OUTDIR COLUMN

echo "-- GENOMise: remove Bacteria / Archaea reads (Kraken2)"
tf "--exclude-bacteria without --kraken-db fails" "$B" GENOMise -i "$T/g.fasta" -o "$T/k0" $C --exclude-bacteria
logq "kraken-db" "  and says which option is missing"
mkdir -p "$T/kdb_empty/taxonomy"; tf "a database folder without hash.k2d is rejected" "$B" GENOMise -i "$T/g.fasta" -o "$T/k0b" $C --exclude-bacteria --kraken-db "$T/kdb_empty"
mkdir -p "$T/kdb_flat"; echo "k2" > "$T/kdb_flat/hash.k2d"; cp "$T/kdb/taxonomy/nodes.dmp" "$T/kdb_flat/nodes.dmp"
: > "$T/kraken_args.txt"; : > "$T/flye_reads.txt"
t "kraken2 database with nodes.dmp next to hash.k2d (newer prebuilt archives)" "$B" GENOMise -i "$T/g.fasta" -o "$T/k1f" $C --exclude-bacteria --kraken-db "$T/kdb_flat" --skip-busco
[ "$(S "$T/k1f" reads_removed_bacteria_archaea)" = 4 ] && ok "  bacterial reads removed with that database" || bad "flat kraken db: $(S "$T/k1f" reads_removed_bacteria_archaea)"
: > "$T/kraken_args.txt"; : > "$T/flye_reads.txt"
t "--exclude-bacteria"                       "$B" GENOMise -i "$T/g.fasta" -o "$T/k1" $C --exclude-bacteria --kraken-db "$T/kdb" --skip-busco
[ "$(S "$T/k1" reads_removed_bacteria_archaea)" = 4 ] && ok "  4 bacterial reads removed (archaeal reads stay)" || bad "bacteria removed: $(S "$T/k1" reads_removed_bacteria_archaea)"
[ "$(S "$T/k1" reads_used_for_assembly)" = 33 ] && ok "  33 reads assembled" || bad "reads used: $(S "$T/k1" reads_used_for_assembly)"
fileq "--db $T/kdb" "$T/kraken_args.txt" "  kraken2 called with the database"
has "$T/k1/g/kraken/removed_summary.tsv"; has "$T/k1/g/read_flow.tsv"
fileq "after removal of Bacteria" "$T/k1/g/read_flow.tsv" "  read_flow.tsv lists the step"
zcat "$T/k1/g/reads_used_for_assembly.fasta.gz" | grep -q '^>bact' && bad "bacterial read in the assembly input" || ok "  no bacterial read in the reads used for the assembly"
t "--exclude-archaea as well"                "$B" GENOMise -i "$T/g.fasta" -o "$T/k2" $C --exclude-bacteria --exclude-archaea --kraken-db "$T/kdb" --skip-busco
[ "$(S "$T/k2" reads_removed_bacteria_archaea)" = 6 ] && ok "  6 reads removed (4 bacteria + 2 archaea)" || bad "removed: $(S "$T/k2" reads_removed_bacteria_archaea)"
t "--exclude-archaea alone"                  "$B" GENOMise -i "$T/g.fasta" -o "$T/k3" $C --exclude-archaea --kraken-db "$T/kdb" --skip-busco
[ "$(S "$T/k3" reads_removed_bacteria_archaea)" = 2 ] && ok "  2 archaeal reads removed" || bad "removed: $(S "$T/k3" reads_removed_bacteria_archaea)"
hasnot "$T/k1/g/organelles"
MOCK_KRAKEN_FAIL=1 tf "a failing kraken2 fails the sample (not silently ignored)" "$B" GENOMise -i "$T/g.fasta" -o "$T/k4" $C --exclude-bacteria --kraken-db "$T/kdb" --skip-busco
grep -q "FAILED" "$T/k4/GENOMise_summary.tsv" && ok "  FAILED in the summary" || bad "summary: $(cat "$T/k4/GENOMise_summary.tsv" 2>/dev/null)"
t "dry run lists the kraken step and runs nothing" "$B" GENOMise -i "$T/g.fasta" -o "$T/k5" $C --exclude-bacteria --kraken-db "$T/kdb" --dry-run
logq "kraken2" "  dry run mentions kraken2"; hasnot "$T/k5/g"

echo "-- GENOMise: --assemble-organelles with reference files, reads of the organelles removed before the genome assembly"
: > "$T/flye_reads.txt"; : > "$T/flye_args.txt"
t "organelles + comparison with the references" "$B" GENOMise -i "$T/g.fasta" -o "$T/og1" $C --assemble-organelles --ref-mito "$T/mito.fa" --ref-chlo "$T/chlo.fa" --skip-busco --reference "$T/mito.fa"
P="$T/og1/g"
for f in organelle_summary.tsv mitochondrion.fasta chloroplast.fasta organelle_contigs.tsv comparison_mito.tsv comparison_chlo.tsv comparison_mito.png references_used.tsv; do has "$P/organelles/$f"; done
[ "$(S "$T/og1" mito_contigs)" = 1 ] && [ "$(S "$T/og1" chloroplast_contigs)" = 1 ] && ok "  1 mitochondrial + 1 chloroplast contig" || bad "organelle contigs: $(cat "$T/og1/GENOMise_summary.tsv")"
[ "$(S "$T/og1" reads_removed_organelle)" = 9 ] && [ "$(S "$T/og1" reads_used_for_assembly)" = 28 ] && ok "  9 organelle reads removed, 28 left" || bad "reads: $(cat "$T/og1/GENOMise_summary.tsv")"
grep -q "organelles/flye mito=5 chlo=4" "$T/flye_reads.txt" && grep -q "og1/g mito=0 chlo=0 other=28" "$T/flye_reads.txt" && ok "  Flye ran twice: organelle reads first, then the 28 remaining reads (the 2 numt reads stay)" || bad "flye reads: $(cat "$T/flye_reads.txt")"
zcat "$P/reads_used_for_assembly.fasta.gz" | grep -q '^>numt1' && ok "  partly matching (numt) reads stay in the genome data set" || bad "numt read lost"
zcat "$P/reads_used_for_assembly.fasta.gz" | grep -q '^>mito' && bad "mito read in genome assembly input" || ok "  no mitochondrial read in the genome assembly input"
[ "$(grep -c . "$P/organelles/excluded_read_ids.txt")" = 9 ] && ok "  excluded_read_ids.txt lists 9 reads" || bad "excluded ids"
fileq "organelle" "$P/read_flow.tsv" "  organelle step in the read flow"
fileq "-r $T/mito.fa" "$T/quast_args.txt" "  QUAST of the assembly used --reference"
grep -q "\-r $T/mito.fa" "$P/organelles/quast_mito.log" 2>/dev/null || true
has "$P/organelles/quast_mito/report.tsv"
# an organelle summary in the table
awk -F'\t' '$1=="mitochondrial contigs"{exit !($2==1)}' "$P/organelles/organelle_summary.tsv" && ok "  organelle_summary.tsv" || bad "organelle_summary"
t "rerun: finished sample not redone"        "$B" GENOMise -i "$T/g.fasta" -o "$T/og1" $C --assemble-organelles --ref-mito "$T/mito.fa" --ref-chlo "$T/chlo.fa" --skip-busco
logq "already" "  skipped"
# only a mitochondrial reference: only mito reads leave the data set
: > "$T/flye_reads.txt"
t "only --ref-mito"                          "$B" GENOMise -i "$T/g.fasta" -o "$T/og2" $C --assemble-organelles --ref-mito "$T/mito.fa" --skip-busco
[ "$(S "$T/og2" reads_removed_organelle)" = 5 ] && [ "$(S "$T/og2" mito_contigs)" = 1 ] && [ "$(S "$T/og2" chloroplast_contigs)" = 0 ] && ok "  5 mitochondrial reads removed, chloroplast reads stay" || bad "mito only: $(cat "$T/og2/GENOMise_summary.tsv")"
hasnot "$T/og2/g/organelles/comparison_chlo.tsv"
tf "--assemble-organelles without any reference or taxon" "$B" GENOMise -i "$T/g.fasta" -o "$T/og3" $C --assemble-organelles --skip-busco
logq "organelle-taxon" "  message names the options to use"
t "kraken + organelles together"             "$B" GENOMise -i "$T/g.fasta" -o "$T/og4" $C --exclude-bacteria --exclude-archaea --kraken-db "$T/kdb" --assemble-organelles --ref-mito "$T/mito.fa" --ref-chlo "$T/chlo.fa" --skip-busco
[ "$(S "$T/og4" reads_input)" = 37 ] && [ "$(S "$T/og4" reads_removed_bacteria_archaea)" = 6 ] && [ "$(S "$T/og4" reads_removed_organelle)" = 9 ] && [ "$(S "$T/og4" reads_used_for_assembly)" = 22 ] && ok "  37 -> -6 (Bacteria/Archaea) -> -9 (organelles) -> 22 reads assembled" || bad "funnel: $(cat "$T/og4/GENOMise_summary.tsv")"
[ "$(wc -l < "$T/og4/g/read_flow.tsv")" -ge 5 ] && ok "  read_flow.tsv has every step" || bad "read_flow: $(cat "$T/og4/g/read_flow.tsv")"
MOCK_MINIMAP2_FAIL="-x map-ont" t "failing minimap2 bait step: warning, the genome is still assembled from all reads" "$B" GENOMise -i "$T/g.fasta" -o "$T/og5" $C --assemble-organelles --ref-mito "$T/mito.fa" --skip-busco
logq "minimap2 (bait) failed" "  warning names the step"; [ "$(S "$T/og5" reads_removed_organelle)" = 0 ] && [ "$(S "$T/og5" reads_used_for_assembly)" = 37 ] && ok "  no read removed (37 assembled)" || bad "og5: $(cat "$T/og5/GENOMise_summary.tsv")"

echo "-- GENOMise: organelle references from NCBI (--organelle-taxon), with a local stand-in for E-utilities"
PORT=$((20000 + RANDOM % 20000)); python3 "$HERE/mock_bin/mock_eutils.py" "$PORT" >"$T/eutils.log" 2>&1 & EUPID=$!
for i in $(seq 50); do grep -q ready "$T/eutils.log" 2>/dev/null && break; sleep 0.2; done
export ORGANELLE_EUTILS_URL="http://127.0.0.1:$PORT/"
: > "$T/flye_reads.txt"
t "--organelle-taxon NAME"                   "$B" GENOMise -i "$T/g.fasta" -o "$T/ot1" $C --assemble-organelles --organelle-taxon "Mockus plantus" --skip-busco
R="$T/ot1/organelle_references"
has "$R/organelle_references.fasta"; has "$R/references_used.tsv"
[ "$(grep -c '^>' "$R/organelle_references.fasta")" = 3 ] && ok "  2 mitochondrial + 1 plastid reference" || bad "refs: $(grep '^>' "$R/organelle_references.fasta")"
fileq "NC_M1.1" "$R/references_used.tsv" "  accession list"; fileq "genus" "$R/references_used.tsv" "  plastid reference taken one rank up (genus), recorded in the table"
fileq "Mockus" "$T/ot1/logs/GENOMise.log" "  log names the taxon used"
[ "$(S "$T/ot1" reads_removed_organelle)" = 9 ] && ok "  organelle reads removed (9)" || bad "reads: $(cat "$T/ot1/GENOMise_summary.tsv")"
t "--organelle-taxon TaxID, --organelle-max-refs 1" "$B" GENOMise -i "$T/g.fasta" -o "$T/ot2" $C --assemble-organelles --organelle-taxon 111 --organelle-max-refs 1 --skip-busco
[ "$(grep -c '^>' "$T/ot2/organelle_references/organelle_references.fasta")" -le 2 ] && ok "  at most 1 reference per organelle type" || bad "max refs: $(grep '^>' "$T/ot2/organelle_references/organelle_references.fasta")"
t "taxon together with --ref-mito (both are used)" "$B" GENOMise -i "$T/g.fasta" -o "$T/ot3" $C --assemble-organelles --organelle-taxon "Mockus plantus" --ref-mito "$T/mito.fa" --skip-busco
fileq "user" "$T/ot3/g/organelles/references_used.tsv" "  the user's file is in the reference list"; fileq "NC_M1.1" "$T/ot3/g/organelles/references_used.tsv" "  and the NCBI ones"
has "$T/ot3/g/organelles/comparison_mito.tsv"; hasnot "$T/ot3/g/organelles/comparison_chlo.tsv"
t "--organelle-cache is used and reused"     "$B" GENOMise -i "$T/g.fasta" -o "$T/ot4" $C --assemble-organelles --organelle-taxon "Mockus plantus" --organelle-cache "$T/ocache" --skip-busco
has "$T/ocache/organelle_references.fasta"
kill "$EUPID" 2>/dev/null || true; EUPID=""; sleep 0.3
t "second run reads the cache (the server is gone)" "$B" GENOMise -i "$T/g.fasta" -o "$T/ot5" $C --assemble-organelles --organelle-taxon "Mockus plantus" --organelle-cache "$T/ocache" --skip-busco
logq "from the cache" "  says it used the cache"
unset ORGANELLE_EUTILS_URL

echo "-- GENOMise: assembly quality (QUAST, gfastats, Inspector, BUSCO)"
: > "$T/busco_args.txt"; : > "$T/quast_args.txt"; : > "$T/insp_args.txt"
t "default QC, BUSCO auto lineage"           "$B" GENOMise -i "$T/g.fasta" -o "$T/q1" $C
Q="$T/q1/g/qc"
for f in quast/report.tsv gfastats.txt inspector/summary_statistics busco qc_summary.tsv; do [ -e "$Q/$f" ] && ok "exists: ${Q#"$T"/}/$f" || bad "missing: $f"; done
fileq "--auto-lineage" "$T/busco_args.txt" "  BUSCO --auto-lineage when no lineage is given"
nofileq " -l " "$T/busco_args.txt" "  and no -l"
fileq "busco.complete" "$Q/qc_summary.tsv" "  qc_summary.tsv has BUSCO"; fileq "quast.N50" "$Q/qc_summary.tsv" "  and QUAST"; fileq "inspector" "$Q/qc_summary.tsv" "  and Inspector"; fileq "gfastats" "$Q/qc_summary.tsv" "  and gfastats"
: > "$T/busco_args.txt"
t "--busco-lineage and --busco-download-path" "$B" GENOMise -i "$T/g.fasta" -o "$T/q2" $C --busco-lineage fungi_odb10 --busco-download-path "$T/bdl"
fileq "-l fungi_odb10" "$T/busco_args.txt" "  BUSCO -l fungi_odb10"; fileq "--download_path $T/bdl" "$T/busco_args.txt" "  BUSCO download path"
nofileq "--auto-lineage" "$T/busco_args.txt" "  no --auto-lineage"
fileq "fungi_odb10" "$T/q2/g/qc/qc_summary.tsv" "  lineage reported"
: > "$T/busco_args.txt"; : > "$T/quast_args.txt"; : > "$T/insp_args.txt"
t "all QC tools switched off"                "$B" GENOMise -i "$T/g.fasta" -o "$T/q3" $C --skip-quast --skip-gfastats --skip-inspector --skip-busco
for f in quast gfastats.txt inspector busco; do hasnot "$T/q3/g/qc/$f"; done
[ ! -s "$T/busco_args.txt" ] && [ ! -s "$T/quast_args.txt" ] && [ ! -s "$T/insp_args.txt" ] && ok "  the tools were not called" || bad "QC tools called although skipped"
: > "$T/insp_args.txt"
t "--skip-inspector only"                    "$B" GENOMise -i "$T/g.fasta" -o "$T/q4" $C --skip-inspector --skip-busco
[ ! -s "$T/insp_args.txt" ] && has "$T/q4/g/qc/quast/report.tsv" || bad "skip-inspector"
t "a failing BUSCO (e.g. no internet) does not fail the assembly" env MOCK_BUSCO_FAIL=1 "$B" GENOMise -i "$T/g.fasta" -o "$T/q5" $C
has "$T/q5/g/assembly.fasta"; grep -q "ok" "$T/q5/GENOMise_summary.tsv" && ok "  status ok" || bad "status"
logq -i "busco" "  with a warning about BUSCO"
: > "$T/quast_args.txt"
t "--reference gives QUAST a reference"      "$B" GENOMise -i "$T/g.fasta" -o "$T/q6" $C --reference "$T/mito.fa" --skip-busco
fileq "-r $T/mito.fa" "$T/quast_args.txt" "  quast.py -r"

echo "-- TrEase: tree methods"
mkdir -p "$T/phin"
python3 - "$HERE/mock_bin/mocktool.py" "$T/phin/reads.fasta" <<'PY'
import subprocess, sys, random
mt, out = sys.argv[1], sys.argv[2]
subj = lambda acc, a, b: subprocess.check_output(["python3", mt, "subject", acc, str(a), str(b)], text=True).strip()
rnd = random.Random(7); reads = {}
for i, (acc, a) in enumerate([("SUBJ1.1", 500), ("SUBJ2.1", 900), ("SUBJ3.1", 1300), ("SUBJ1.1", 1700), ("SUBJ2.1", 300)]):
    reads[f"q{i}"] = "".join(rnd.choice("ACGT") for _ in range(10)) + subj(acc, a, a + 89)
open(out, "w").write("".join(f">{k}\n{v}\n" for k, v in reads.items()))
PY
PHX="$B TrEase -i $T/phin/reads.fasta --blast-db $T/nt $C"
export MOCK_RAXML_ARGS="$T/rx.txt" MOCK_MB_ARGS="$T/mb.txt" MOCK_FASTME_ARGS="$T/fm.txt"
: > "$T/fm.txt"; : > "$T/rx.txt"
t "default: FastME only"                     $PHX -o "$T/p1"
D="$T/p1/03_TrEase/reads"
has "$D/tree.nwk"; has "$D/trees/fastme/tree.nwk"; has "$D/trees/fastme/tree.png"; hasnot "$D/trees/merged_support"; hasnot "$D/trees/raxml-ng"; hasnot "$D/trees/mrbayes"
[ ! -s "$T/rx.txt" ] && ok "  raxml-ng not called" || bad "raxml-ng called"
fileq "-dT" "$T/fm.txt" "  FastME with -dT = TN93 (default)"; fileq "1000" "$T/fm.txt" "  and 1000 bootstraps"
t "fastme + raxml-ng + mrbayes"              $PHX -o "$T/p2" --tree fastme,raxml-ng,mrbayes
D="$T/p2/03_TrEase/reads"
for m in fastme raxml-ng mrbayes; do has "$D/trees/$m/tree.nwk"; has "$D/trees/$m/tree.png"; has "$D/trees/$m/tree.svg"; done
for f in tree_merged_support.nwk tree_merged_support.png tree_merged_support.svg merged_support.tsv; do has "$D/trees/merged_support/$f"; done
has "$D/trees/mrbayes/convergence.tsv"; has "$D/trees/raxml-ng/raw/raxml.raxml.support"; has "$D/trees/mrbayes/raw/mrbayes.con.tre"
head -1 "$D/trees/merged_support/merged_support.tsv" | grep -q "support_fastme.support_raxml-ng.support_mrbayes" && ok "  merged_support.tsv: one column per method, in the order given" || bad "merged header: $(head -1 "$D/trees/merged_support/merged_support.tsv")"
col "$D/trees/merged_support/merged_support.tsv" merged | grep -Eq '^[0-9X-]{3}/[0-9X-]{3}/[0-9X-]{3}$' && ok "  support written as 3-digit percentages a/b/c: $(col "$D/trees/merged_support/merged_support.tsv" merged | head -1)" || bad "merged format"
grep -Eq '\)[0-9X-]{3}/[0-9X-]{3}/[0-9X-]{3}' "$D/trees/merged_support/tree_merged_support.nwk" && ok "  labels are on the branches of the merged tree" || bad "labels in tree: $(cat "$D/trees/merged_support/tree_merged_support.nwk")"
# the original trees stay as the programs wrote them
grep -q ")91" "$D/trees/raxml-ng/raw/raxml.raxml.support" && grep -q ")91" "$D/trees/raxml-ng/tree.nwk" && ok "  RAxML-NG tree has its own bootstrap values (unchanged, not percentages of the merge)" || bad "raxml tree changed: $(cat "$D/trees/raxml-ng/tree.nwk")"
grep -q "prob=" "$D/trees/mrbayes/raw/mrbayes.con.tre" && ok "  MrBayes consensus tree kept as written" || bad "mrbayes con.tre"
fileq "GTR+I+G" "$T/rx.txt" "  RAxML-NG: GTR+I+G (default)"; fileq "--bs-trees 1000" "$T/rx.txt" "  1000 bootstraps"; fileq "--all" "$T/rx.txt" "  ML search + bootstrap (--all)"
for kw in "nst=6" "rates=equal" "ngen=5000000" "nruns=2" "nchains=4" "samplefreq=1000"; do fileq "$kw" "$T/mb.txt.nex" "  MrBayes block: $kw"; done
grep -Eq 'burninfrac=0?\.3|relburnin=yes' "$T/mb.txt.nex" && ok "  MrBayes: 30 % burn-in" || bad "burnin: $(grep -i burn "$T/mb.txt.nex")"
awk -F'\t' 'NR>1{exit !($0 ~ /0\.004/)}' "$D/trees/mrbayes/convergence.tsv" && ok "  convergence.tsv records ASDSF" || bad "convergence: $(cat "$D/trees/mrbayes/convergence.tsv")"
tail -1 "$T/p2/03_TrEase/TrEase_summary.tsv" | awk -F'\t' '{exit !($(NF-1)=="fastme,raxml-ng,mrbayes" && $NF=="yes")}' && ok "  summary lists methods and merged_support=yes" || bad "summary: $(tail -1 "$T/p2/03_TrEase/TrEase_summary.tsv")"
# the first tree gives the topology; order of the options = order of the values
t "--tree mrbayes,fastme: first = topology"  $PHX -o "$T/p3" --tree mrbayes,fastme
D3="$T/p3/03_TrEase/reads"
head -1 "$D3/trees/merged_support/merged_support.tsv" | grep -q "support_mrbayes.support_fastme" && ok "  column order follows the option" || bad "order: $(head -1 "$D3/trees/merged_support/merged_support.tsv")"
col "$D3/trees/merged_support/merged_support.tsv" merged | grep -Eq '^[0-9X-]{3}/[0-9X-]{3}$' && ok "  two values per clade" || bad "two-method labels"
cmp -s "$D3/tree.nwk" "$D3/trees/mrbayes/tree.nwk" && ok "  tree.nwk of the sample = the first method's tree" || bad "tree.nwk is not the mrbayes tree"
t "--no-merge-support"                       $PHX -o "$T/p4" --tree fastme,raxml-ng --no-merge-support
hasnot "$T/p4/03_TrEase/reads/trees/merged_support"; has "$T/p4/03_TrEase/reads/trees/raxml-ng/tree.nwk"
tail -1 "$T/p4/03_TrEase/TrEase_summary.tsv" | awk -F'\t' '{exit !($NF=="off")}' && ok "  summary: merged_support=off" || bad "summary p4: $(tail -1 "$T/p4/03_TrEase/TrEase_summary.tsv")"
t "single non-default method: raxml-ng only" $PHX -o "$T/p5" --tree raxml-ng
has "$T/p5/03_TrEase/reads/trees/raxml-ng/tree.nwk"; hasnot "$T/p5/03_TrEase/reads/trees/fastme"; hasnot "$T/p5/03_TrEase/reads/trees/merged_support"
has "$T/p5/03_TrEase/reads/tree.nwk"
tf "unknown tree method"                      $PHX -o "$T/p6" --tree fasttree
logq "fastme" "  message lists the methods"
t "a failing RAxML-NG: warning, the other trees and the merge go on" env MOCK_RAXML_FAIL=1 $PHX -o "$T/p7" --tree fastme,raxml-ng,mrbayes
D7="$T/p7/03_TrEase/reads"
logq "raxml-ng" "  warning names raxml-ng"; has "$D7/trees/fastme/tree.nwk"; has "$D7/trees/mrbayes/tree.nwk"; hasnot "$D7/trees/raxml-ng/tree.nwk"
col "$D7/trees/merged_support/merged_support.tsv" merged | grep -Eq '^[0-9X-]{3}/[0-9X-]{3}$' && ok "  merge uses the two trees that worked" || bad "merged after failure: $(cat "$D7/trees/merged_support/merged_support.tsv" 2>/dev/null | head -2)"
t "a failing first method: the topology comes from the next one" env MOCK_RAXML_FAIL=1 $PHX -o "$T/p8" --tree raxml-ng,mrbayes
has "$T/p8/03_TrEase/reads/tree.nwk"
tf "all methods failing fails the sample"     env MOCK_RAXML_FAIL=1 MOCK_MB_FAIL=1 $PHX -o "$T/p9" --tree raxml-ng,mrbayes
t "MrBayes not converged (ASDSF 0.05 > 0.01): warning, tree kept" env MOCK_MB_ASDSF=0.05 $PHX -o "$T/p10" --tree mrbayes
logq -i "converge" "  convergence warning"; has "$T/p10/03_TrEase/reads/trees/mrbayes/tree.nwk"
fileq "0.05" "$T/p10/03_TrEase/reads/trees/mrbayes/convergence.tsv" "  ASDSF in convergence.tsv"
: > "$T/rx.txt"
t "RAxML-NG: too many threads -> retried with fewer" env MOCK_RAXML_NO_THREADS=1 $PHX -o "$T/p11" --tree raxml-ng
has "$T/p11/03_TrEase/reads/trees/raxml-ng/tree.nwk"; [ "$(grep -c . "$T/rx.txt")" -ge 2 ] && ok "  raxml-ng called again with --threads 1" || bad "no retry: $(cat "$T/rx.txt")"
t "--bootstrap, --raxml-model, --mrbayes-ngen, --mrbayes-burnin" $PHX -o "$T/p12" --tree fastme,raxml-ng,mrbayes --bootstrap 50 --raxml-model GTR+G --mrbayes-ngen 200000 --mrbayes-burnin 25
fileq "--bs-trees 50" "$T/rx.txt" "  raxml bootstraps"; fileq "GTR+G" "$T/rx.txt" "  raxml model"; fileq "ngen=200000" "$T/mb.txt.nex" "  mrbayes generations"
grep -Eq 'burninfrac=0?\.25' "$T/mb.txt.nex" && ok "  mrbayes burn-in 25 %" || bad "burnin 25: $(grep -i burn "$T/mb.txt.nex")"

echo "-- merging of support values (XXX = clade not in the tree, --- = clade without a value)"
mkdir -p "$T/mg"
echo '((a:1,b:1)90:1,(c:1,d:1)80:1,(e:1,f:1)70:1);' > "$T/mg/A.nwk"
echo '((a:1,b:1)87:1,(c:1,e:1)44:1,(d:1,f:1)33:1);' > "$T/mg/B.nwk"
echo '((a:1,b:1):1,(c:1,d:1)0.55:1,e:1,f:1);' > "$T/mg/C.nwk"
python3 -I "$LIB/tree_tools.py" merge --tree fastme="$T/mg/A.nwk":1 --tree raxml-ng="$T/mg/B.nwk":1 --tree mrbayes="$T/mg/C.nwk":100 --out-nwk "$T/mg/m.nwk" --out-tsv "$T/mg/m.tsv" >/dev/null
[ "$(cat "$T/mg/m.nwk")" = '((a:1,b:1)090/087/---:1,(c:1,d:1)080/XXX/055:1,(e:1,f:1)070/XXX/XXX:1);' ] && ok "  090/087/---  080/XXX/055  070/XXX/XXX (percent, 3 digits, XXX, ---)" || bad "merge: $(cat "$T/mg/m.nwk")"
echo '(((a,b)100,c)95,(d,e)88,f);' > "$T/mg/D.nwk"; echo '(((b,a)0.99,c)0.5,(e,d)1.0,f);' > "$T/mg/E.nwk"
python3 -I "$LIB/tree_tools.py" merge --tree raxml-ng="$T/mg/D.nwk":1 --tree mrbayes="$T/mg/E.nwk":100 --out-nwk "$T/mg/m2.nwk" --out-tsv "$T/mg/m2.tsv" >/dev/null
grep -q '100/099' "$T/mg/m2.nwk" && grep -q '088/100' "$T/mg/m2.nwk" && ok "  sister order and probabilities x100 handled: 100/099, 088/100" || bad "merge 2: $(cat "$T/mg/m2.nwk")"

echo
[ "$fail" = 0 ] && echo "ALL FEATURE TESTS (part 2) PASSED" || { echo "SOME FEATURE TESTS FAILED"; exit 1; }
