#!/usr/bin/env bash
# Tests of the two ways to remove contaminant reads in GENOMise (ONTanalyzer 1.0.3), with the stand-in programs of tests/mock_bin:
#   --contam-fasta   minimap2 against a contaminant FASTA + seqkit grep -v
#   --contam-taxa    blastn of all reads + MEGAN (blast2rma, rma2info -r2c) + removal of the reads assigned to the taxa or below
# Real programs are not run; the stand-ins decide from the READ NAMES what the 'alignment' / 'MEGAN assignment' is.
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
B="$HERE/../bin/ONTanalyzer"
T="$(mktemp -d)"; EUPID=""; trap '[ -z "$EUPID" ] || kill "$EUPID" 2>/dev/null || true; rm -rf "$T"' EXIT
mkdir -p "$T/megan/tools"; cp "$HERE/mock_bin/blast2rma" "$HERE/mock_bin/rma2info" "$T/megan/tools/"
printf 'ENV_BIN=%s/mock_bin\nMEGAN_DIR=%s/megan\nBLAST_DB=%s/nt\nTHREADS=2\nRANDOM_PERCENT=100\n' "$HERE" "$T" "$T" > "$T/test.conf"
export no_proxy=127.0.0.1 NO_PROXY=127.0.0.1
fail=0; ok() { echo "  ok    $*"; }; bad() { echo "  FAIL  $*"; fail=1; }
t() { local d="$1"; shift; if "$@" >"$T/last.log" 2>&1; then ok "$d"; else bad "$d"; sed 's/^/        /' "$T/last.log" | tail -15; fi; }
tf() { local d="$1"; shift; if "$@" >"$T/last.log" 2>&1; then bad "$d (should have failed)"; else ok "$d"; fi; }
has() { [ -s "$1" ] && ok "exists: ${1#"$T"/}" || bad "missing: ${1#"$T"/}"; }
logq() { grep -q -- "$1" "$T/last.log" && ok "$2" || { bad "$2 (no '$1' in the output)"; tail -6 "$T/last.log" | sed 's/^/        /'; }; }
fileq() { grep -q -e "$1" "$2" && ok "$3" || { bad "$3 (no '$1' in ${2#"$T"/})"; tail -4 "$2" | sed 's/^/        /'; }; }
nofileq() { ! grep -q -- "$1" "$2" 2>/dev/null && ok "$3" || bad "$3 ('$1' found in ${2#"$T"/})"; }
col() { awk -F'\t' -v c="$2" 'NR==1{for(i=1;i<=NF;i++) if($i==c) k=i; next} {print $k}' "$1"; }
S() { col "$1/GENOMise_summary.tsv" "$2" | head -1; }
C="-c $T/test.conf"
export MOCK_MINIMAP2_ARGS="$T/mm_args.txt" MOCK_SEQKIT_ARGS="$T/sk_args.txt" MOCK_FLYE_READS="$T/flye_reads.txt" MOCK_BLAST_ARGS="$T/blast_args.txt"
: > "$T/mm_args.txt"; : > "$T/sk_args.txt"; : > "$T/flye_reads.txt"; : > "$T/blast_args.txt"

# ---- reads: 20 ordinary, 4 cfull, 2 cpart, 2 clow, 2 cmapq, 2 cmulti, 2 cnoc  (34)
python3 - "$T/r.fasta" "$T/contam.fa" <<'PY'
import sys, random
r = random.Random(7); s = lambda n: "".join(r.choice("ACGT") for _ in range(n))
names = [f"plant{i}" for i in range(20)] + [f"{k}{i}" for k, n in (("cfull", 4), ("cpart", 2), ("clow", 2), ("cmapq", 2), ("cmulti", 2), ("cnoc", 2)) for i in range(n)]
open(sys.argv[1], "w").write("".join(f">{n}\n{s(3000)}\n" for n in names))
open(sys.argv[2], "w").write(f">contamA first contaminant\n{s(20000)}\n>contamB second contaminant\n{s(20000)}\n")
PY

echo "-- GENOMise --contam-fasta (minimap2 + seqkit)"
tf "a missing contaminant FASTA is rejected"  "$B" GENOMise -i "$T/r.fasta" -o "$T/f0" $C --contam-fasta "$T/nope.fa"
t "--contam-fasta"                            "$B" GENOMise -i "$T/r.fasta" -o "$T/f1" $C --contam-fasta "$T/contam.fa" --skip-busco
P="$T/f1/r"
[ "$(S "$T/f1" reads_input)" = 34 ] && ok "  34 reads in" || bad "reads_input: $(cat "$T/f1/GENOMise_summary.tsv")"
[ "$(S "$T/f1" reads_removed_contam_fasta)" = 8 ] && ok "  8 reads removed (4 whole + 2 two-part + 2 whole only counted with -c)" || bad "removed: $(cat "$T/f1/GENOMise_summary.tsv")"
[ "$(S "$T/f1" reads_used_for_assembly)" = 26 ] && ok "  26 reads assembled" || bad "reads used: $(S "$T/f1" reads_used_for_assembly)"
fileq "^-x map-ont .*-d .*contaminants.mmi" "$T/mm_args.txt" "  index made with: minimap2 -x map-ont -d contaminants.mmi"; fileq "-x map-ont -t 2 --secondary=no -c" "$T/mm_args.txt" "  mapping: -x map-ont --secondary=no, with -c (identity needs it)"
fileq "^grep -v -f " "$T/sk_args.txt" "  seqkit grep -v -f ids"
for n in cfull0 cfull3 cmulti0 cmulti1 cnoc0; do grep -qx "$n" "$P/contamination/contaminant_read_ids.txt" || bad "  $n not in contaminant_read_ids.txt"; done
for n in cpart0 clow0 cmapq0 plant0; do grep -qx "$n" "$P/contamination/contaminant_read_ids.txt" && bad "  $n wrongly listed" || true; done
[ "$(wc -l < "$P/contamination/contaminant_read_ids.txt")" = 8 ] && ok "  contaminant_read_ids.txt: partly matching / low identity / low MAPQ reads are kept" || bad "ids: $(wc -l < "$P/contamination/contaminant_read_ids.txt")"
zcat "$P/reads_used_for_assembly.fasta.gz" | grep '^>cfull' >/dev/null && bad "contaminant read in the assembly input" || ok "  no contaminant read in the assembly input"
zcat "$P/reads_used_for_assembly.fasta.gz" | grep '^>cpart0' >/dev/null && ok "  a read with only 30 % hits stays" || bad "cpart lost"
fileq "contam-fasta" "$P/read_flow.tsv" "  read_flow.tsv has the step"
has "$P/contamination/contaminant_summary.tsv"; has "$P/contamination/hits.paf"; has "$T/f1/contamination/contaminants.mmi"
awk -F'\t' '$1=="contamA"{exit !($2>=6)}' "$P/contamination/contaminant_summary.tsv" && ok "  per-contaminant table" || bad "summary: $(cat "$P/contamination/contaminant_summary.tsv")"
: > "$T/mm_args.txt"
t "rerun: finished sample and unchanged index are not redone" "$B" GENOMise -i "$T/r.fasta" -o "$T/f1" $C --contam-fasta "$T/contam.fa" --skip-busco
nofileq "-d " "$T/mm_args.txt" "  the minimap2 index was not rebuilt"
: > "$T/mm_args.txt"
t "thresholds: --contam-min-identity 0 (no -c, nothing filtered by identity)" "$B" GENOMise -i "$T/r.fasta" -o "$T/f2" $C --contam-fasta "$T/contam.fa" --contam-min-identity 0 --skip-busco
[ "$(S "$T/f2" reads_removed_contam_fasta)" = 10 ] && ok "  10 removed (the 2 low-identity reads go too)" || bad "removed: $(S "$T/f2" reads_removed_contam_fasta)"
nofileq " -c" "$T/mm_args.txt" "  minimap2 ran without -c"
t "thresholds: --contam-min-mapq 1 --contam-min-fraction 0.25" "$B" GENOMise -i "$T/r.fasta" -o "$T/f3" $C --contam-fasta "$T/contam.fa" --contam-min-mapq 1 --contam-min-fraction 0.25 --skip-busco
[ "$(S "$T/f3" reads_removed_contam_fasta)" = 12 ] && ok "  12 removed (cmapq and cpart now count)" || bad "removed: $(S "$T/f3" reads_removed_contam_fasta)"
tf "--contam-min-fraction 2 is rejected"       "$B" GENOMise -i "$T/r.fasta" -o "$T/f4" $C --contam-fasta "$T/contam.fa" --contam-min-fraction 2 --skip-busco
t "--keep-contam-reads"                        "$B" GENOMise -i "$T/r.fasta" -o "$T/f5" $C --contam-fasta "$T/contam.fa" --keep-contam-reads --skip-busco
has "$T/f5/r/contamination/contaminant_reads.fasta.gz"
[ "$(zcat "$T/f5/r/contamination/contaminant_reads.fasta.gz" | grep -c '^>')" = 8 ] && ok "  8 contaminant reads saved" || bad "saved reads"
MOCK_MINIMAP2_FAIL="--secondary=no" tf "a failing minimap2 fails the sample"  "$B" GENOMise -i "$T/r.fasta" -o "$T/f6" $C --contam-fasta "$T/contam.fa" --skip-busco
grep -q FAILED "$T/f6/GENOMise_summary.tsv" && ok "  FAILED in the summary" || bad "summary: $(cat "$T/f6/GENOMise_summary.tsv" 2>/dev/null)"
MOCK_SEQKIT_FAIL=1 tf "a failing seqkit fails the sample" "$B" GENOMise -i "$T/r.fasta" -o "$T/f7" $C --contam-fasta "$T/contam.fa" --skip-busco
t "dry run"                                    "$B" GENOMise -i "$T/r.fasta" -o "$T/f8" $C --contam-fasta "$T/contam.fa" --dry-run
logq "minimap2 -x map-ont" "  dry run shows the minimap2 command"; logq "seqkit grep -v" "  and the seqkit command"; [ ! -e "$T/f8/r" ] && ok "  nothing was run" || bad "dry run made files"
"$B" check GENOMise $C --contam-fasta "$T/contam.fa" > "$T/last.log" 2>&1 || true
logq "seqkit" "--check lists seqkit"; logq "contam" "  and the contaminant FASTA"

echo "-- GENOMise --contam-taxa (blastn + MEGAN)"
mkdir -p "$T/tax"
printf '1\t|\t1\t|\tno rank\t|\n131567\t|\t1\t|\tno rank\t|\n2\t|\t131567\t|\tsuperkingdom\t|\n2157\t|\t131567\t|\tsuperkingdom\t|\n562\t|\t2\t|\tspecies\t|\n2173\t|\t2157\t|\tspecies\t|\n2759\t|\t131567\t|\tsuperkingdom\t|\n9606\t|\t2759\t|\tspecies\t|\n3702\t|\t2759\t|\tspecies\t|\n' > "$T/tax/nodes.dmp"
printf '1\t|\troot\t|\t\t|\tscientific name\t|\n131567\t|\tcellular organisms\t|\t\t|\tscientific name\t|\n2\t|\tBacteria\t|\t\t|\tscientific name\t|\n2157\t|\tArchaea\t|\t\t|\tscientific name\t|\n562\t|\tEscherichia coli\t|\t\t|\tscientific name\t|\n2173\t|\tMethanobrevibacter smithii\t|\t\t|\tscientific name\t|\n2759\t|\tEukaryota\t|\t\t|\tscientific name\t|\n9606\t|\tHomo sapiens\t|\t\t|\tscientific name\t|\n3702\t|\tArabidopsis thaliana\t|\t\t|\tscientific name\t|\n' > "$T/tax/names.dmp"
python3 - "$T/m.fasta" <<'PY'
import sys, random
r = random.Random(3); s = lambda n: "".join(r.choice("ACGT") for _ in range(n))
names = [f"plant{i}" for i in range(15)] + [f"bact{i}" for i in range(4)] + [f"arch{i}" for i in range(2)] + [f"human{i}" for i in range(3)] + ["anc0", "anc1", "unk0"]
open(sys.argv[1], "w").write("".join(f">{n}\n{s(1500)}\n" for n in names))
PY
touch "$T/nt.nsq" "$T/nt.nin" "$T/nt.nhr"
printf 'ENV_BIN=%s/mock_bin\nMEGAN_DIR=%s/megan\nTHREADS=2\n' "$HERE" "$T" > "$T/nodb.conf"
tf "--contam-taxa needs a BLAST database"      "$B" GENOMise -i "$T/m.fasta" -o "$T/t0" -c "$T/nodb.conf" --contam-taxa Bacteria
logq "blast-db" "  and says which option is missing"
t "--contam-taxa Bacteria (taxonomy dump)"     "$B" GENOMise -i "$T/m.fasta" -o "$T/t1" $C --contam-taxa Bacteria --taxdump "$T/tax" --skip-busco
P="$T/t1/m"
[ "$(S "$T/t1" reads_input)" = 27 ] && ok "  27 reads in" || bad "reads_input: $(cat "$T/t1/GENOMise_summary.tsv")"
[ "$(S "$T/t1" reads_removed_contam_taxa)" = 4 ] && ok "  4 bacterial reads removed (archaea, human, 'cellular organisms' and unassigned reads stay)" || bad "removed: $(cat "$T/t1/GENOMise_summary.tsv")"
[ "$(S "$T/t1" reads_used_for_assembly)" = 23 ] && ok "  23 reads assembled" || bad "reads used: $(S "$T/t1" reads_used_for_assembly)"
zcat "$P/reads_used_for_assembly.fasta.gz" | grep '^>bact' >/dev/null && bad "bacterial read in the assembly input" || ok "  no bacterial read in the assembly input"
zcat "$P/reads_used_for_assembly.fasta.gz" | grep '^>anc0' >/dev/null && zcat "$P/reads_used_for_assembly.fasta.gz" | grep '^>unk0' >/dev/null && ok "  reads assigned above the taxon, or not at all, stay" || bad "anc / unk lost"
fileq "contam-taxa" "$P/read_flow.tsv" "  read_flow.tsv has the step"
has "$P/contamination/taxa/contaminant_read_ids.txt"; has "$P/contamination/taxa/contaminant_taxa.tsv"; has "$P/contamination/taxa/read_to_taxon.tsv"
[ "$(grep -c . "$T/blast_args.txt")" -ge 1 ] && ok "  blastn was run on the reads" || bad "no blastn call"
t "several taxa: names and TaxIDs"             "$B" GENOMise -i "$T/m.fasta" -o "$T/t2" $C --contam-taxa "Bacteria, Archaea,9606" --taxdump "$T/tax" --skip-busco
[ "$(S "$T/t2" reads_removed_contam_taxa)" = 9 ] && ok "  9 removed (4 bacteria + 2 archaea + 3 human)" || bad "removed: $(S "$T/t2" reads_removed_contam_taxa)"
tf "an unknown taxon name is an error"         "$B" GENOMise -i "$T/m.fasta" -o "$T/t3" $C --contam-taxa "Nonexistus" --taxdump "$T/tax" --skip-busco
grep -q FAILED "$T/t3/GENOMise_summary.tsv" && ok "  FAILED in the summary" || bad "summary: $(cat "$T/t3/GENOMise_summary.tsv" 2>/dev/null)"
t "both routes together"                       "$B" GENOMise -i "$T/r.fasta" -o "$T/t4" $C --contam-fasta "$T/contam.fa" --contam-taxa Bacteria --taxdump "$T/tax" --skip-busco
[ "$(S "$T/t4" reads_removed_contam_fasta)" = 8 ] && [ "$(S "$T/t4" reads_removed_contam_taxa)" = 0 ] && [ "$(S "$T/t4" reads_used_for_assembly)" = 26 ] && ok "  fasta first (8), then taxa (0 more), 26 assembled" || bad "both: $(cat "$T/t4/GENOMise_summary.tsv")"
t "read_flow.tsv: the steps in order" "$B" GENOMise -i "$T/r.fasta" -o "$T/t5" $C --contam-fasta "$T/contam.fa" --skip-busco
awk -F'\t' 'NR>1{print $1}' "$T/t5/r/read_flow.tsv" | head -4 | tr '\n' '|' | grep -q "contam-fasta" && ok "  step order in read_flow.tsv" || bad "read_flow: $(cat "$T/t5/r/read_flow.tsv")"

echo "-- megan-filter with NCBI E-utilities (no --taxdump)"
PORT=$((20000 + RANDOM % 20000)); python3 "$HERE/mock_bin/mock_eutils.py" "$PORT" >"$T/eutils.log" 2>&1 & EUPID=$!
for i in $(seq 50); do grep -q ready "$T/eutils.log" 2>/dev/null && break; sleep 0.2; done
export ORGANELLE_EUTILS_URL="http://127.0.0.1:$PORT/"
t "--contam-taxa with Entrez"                  "$B" GENOMise -i "$T/m.fasta" -o "$T/t6" $C --contam-taxa "Bacteria" --skip-busco
[ "$(S "$T/t6" reads_removed_contam_taxa)" = 4 ] && ok "  4 bacterial reads removed (taxonomy from E-utilities)" || bad "removed: $(cat "$T/t6/GENOMise_summary.tsv")"
MOCK_FAIL=1 tf "a failing blast2rma fails the sample" "$B" GENOMise -i "$T/m.fasta" -o "$T/t7" $C --contam-taxa Bacteria --taxdump "$T/tax" --skip-busco
t "dry run"                                    "$B" GENOMise -i "$T/m.fasta" -o "$T/t8" $C --contam-taxa Bacteria --taxdump "$T/tax" --dry-run
logq "blast2rma" "  dry run describes the MEGAN step"

echo; [ "$fail" = 0 ] && echo "ALL CONTAMINATION TESTS PASSED" || { echo "SOME TESTS FAILED"; exit 1; }
