#!/usr/bin/env bash
# Tests of the --help / -h pages: every module and workflow has its own page that lists the options it understands, and only those.
set -u
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"; B="$HERE/../bin/ONTanalyzer"
fail=0; ok() { echo "  ok    $*"; }; bad() { echo "  FAIL  $*"; fail=1; }
H() { "$B" "$@" 2>&1; }
has()   { local t="$1" o="$2"; shift 2; H "$@" | grep -q -- "$o" && ok "$t" || bad "$t ('$o' missing from: ONTanalyzer $*)"; }
hasnot() { local t="$1" o="$2"; shift 2; H "$@" | grep -q -- "$o" && bad "$t ('$o' is in: ONTanalyzer $*)" || ok "$t"; }

echo "-- the main page"
for a in --help -h help; do H $a | grep -q "^MODULES" && ok "ONTanalyzer $a" || bad "ONTanalyzer $a"; done
H | grep -q "^MODULES" && ok "no arguments: the main page" || bad "no arguments"
has "main page: how to get the page of a part" "ONTanalyzer <module|workflow> --help" --help
has "main page: --help-all and the manual" "--help-all | docs/ONTanalyzer_Manual.md" --help
has "main page lists the package names" "= ONT2cleanDuplex" --help
has "main page lists the other packages" "= MEGANiseONT" --help
has "every page points to the manual" "docs/ONTanalyzer_Manual.md" MEGANise --help
H --help-all | grep -qi kraken && bad "kraken in --help-all" || ok "no kraken in --help-all"
[ "$(H --help-all | grep -c '^ONTanalyzer 1\.')" -ge 11 ] && ok "--help-all = main page + 5 modules + 5 workflows" || bad "--help-all: $(H --help-all | grep -c '^ONTanalyzer 1\.') pages"

echo "-- every module and workflow answers --help and -h"
for n in basecalling cleanreads MEGANise TrEase GENOMise basecalling-cleanreads-MEGANise cleanreads-MEGANise basecalling-cleanreads-GENOMise \
         basecalling-cleanreads-TrEase basecalling-cleanreads MEGANiseONT GENOMiseONT ONTrEase ONT2cleanDuplex ont2cleanduplex all meganise; do
  for f in --help -h; do
    out="$(H $n $f)"; rc=$?
    echo "$out" | grep -q "^USAGE" && ok "ONTanalyzer $n $f" || bad "ONTanalyzer $n $f: $(echo "$out" | head -2)"
  done
done
for n in check report workflows; do H $n --help | grep -q "^USAGE" && ok "ONTanalyzer $n --help" || bad "$n --help"; done
H help GENOMise | grep -q "^ASSEMBLY (Flye)" && ok "ONTanalyzer help GENOMise" || bad "help GENOMise"
H GENOMise --help --dry-run | grep -q "^ASSEMBLY (Flye)" && ok "--help wins over other options" || bad "--help after other options"
H workflow MEGANiseONT --help | grep -q "workflow basecalling-cleanreads-MEGANise" && ok "ONTanalyzer workflow NAME --help" || bad "workflow NAME --help"

echo "-- a page lists the options of its part (and only of its part)"
has   "basecalling: --model"              "--model NAME" basecalling --help
has   "basecalling: --kit"                "--kit NAME" basecalling --help
has   "basecalling: --include-unclassified" "--include-unclassified" basecalling --help
hasnot "basecalling: no --min-q"          "--min-q" basecalling --help
hasnot "basecalling: no --blast-db"       "--blast-db" basecalling --help
hasnot "basecalling: no --flat (not available there)" "^  --flat" basecalling --help
hasnot "basecalling: no GENOMise options" "--contam-fasta" basecalling --help
has   "cleanreads: --min-q / --min-len"   "--min-len N" cleanreads --help
has   "cleanreads: --kit"                 "--kit NAME" cleanreads --help
has   "cleanreads: --flat and --pool"     "^  --pool" cleanreads --help
hasnot "cleanreads: no --model"           "--model NAME" cleanreads --help
hasnot "cleanreads: no --tree"            "--tree LIST" cleanreads --help
has   "MEGANise: --blast-db and subsets"  "--random-percent N" MEGANise --help
has   "MEGANise: --blast-only, --assign"  "--assign readCount" MEGANise --help
has   "MEGANise: default 10 %"            "default: a random 10 %" MEGANise --help
hasnot "MEGANise: no --kit"               "--kit NAME" MEGANise --help
hasnot "MEGANise: no --tree"              "--tree LIST" MEGANise --help
has   "TrEase: --tree and the model options" "--mrbayes-ngen N" TrEase --help
has   "TrEase: default all reads"         "default: all reads" TrEase --help
hasnot "TrEase: no --assign"              "--assign" TrEase --help
has   "GENOMise: --contam-fasta"          "--contam-fasta FILE" GENOMise --help
has   "GENOMise: --contam-taxa"           "--contam-taxa LIST" GENOMise --help
has   "GENOMise: --taxdump"               "--taxdump DIR" GENOMise --help
has   "GENOMise: organelles + BUSCO"      "--busco-lineage NAME" GENOMise --help
has   "GENOMise: flye threads"            "--flye-threads N" GENOMise --help
hasnot "GENOMise: no --kit"               "--kit NAME" GENOMise --help
hasnot "GENOMise: no --min-q"             "--min-q" GENOMise --help
echo "-- workflows = the modules of the chain"
has   "ONT2cleanDuplex: basecalling + cleanreads sections" "BASECALLING OPTIONS" ONT2cleanDuplex --help
has   "ONT2cleanDuplex: cleanreads section"  "CLEANREADS OPTIONS" ONT2cleanDuplex --help
has   "ONT2cleanDuplex: --min-q"             "--min-q N" ONT2cleanDuplex --help
has   "ONT2cleanDuplex: --model"             "--model NAME" ONT2cleanDuplex --help
has   "ONT2cleanDuplex: basecalling -> cleanreads" "basecalling -> cleanreads" ONT2cleanDuplex --help
hasnot "ONT2cleanDuplex: no BLAST / MEGAN options" "--blast-db" ONT2cleanDuplex --help
hasnot "ONT2cleanDuplex: no GENOMise options" "--flye-threads" ONT2cleanDuplex --help
has   "MEGANiseONT: all three sections"      "MEGANISE OPTIONS" MEGANiseONT --help
has   "MEGANiseONT: --model, --min-q, --blast-db" "--model NAME" MEGANiseONT --help
hasnot "MEGANiseONT: no GENOMise options"    "--contam-fasta" MEGANiseONT --help
has   "GENOMiseONT: GENOMise section + basecalling" "--assemble-organelles" GENOMiseONT --help
hasnot "GENOMiseONT: no --tree"              "--tree LIST" GENOMiseONT --help
has   "ONTrEase: TrEase options + basecalling" "--bootstrap N" ONTrEase --help
hasnot "ONTrEase: no --contam-taxa"          "--contam-taxa" ONTrEase --help
has   "cleanreads-MEGANise: starts with cleanreads, so --flat is listed" "^  --flat" cleanreads-MEGANise --help
hasnot "cleanreads-MEGANise: no basecalling options" "--model NAME" cleanreads-MEGANise --help
has   "workflow starting with basecalling: --flat explained as not available" "not available when the run starts with basecalling" ONT2cleanDuplex --help

echo "-- every option a page names is accepted by the program (the page does not promise what is not there)"
tmp="$(mktemp -d)"; trap 'rm -rf "$tmp"' EXIT
for n in basecalling cleanreads MEGANise TrEase GENOMise basecalling-cleanreads-MEGANise; do
  H $n --help | grep -oE '^ {2,6}--[A-Za-z0-9-]+' | sed 's/ //g' | sort -u | while read -r o; do
    case "$o" in --help|--flat|--pool) continue;; esac
    # an unknown option makes the program stop with 'unknown option'
    if "$B" $n "$o" 1 2>&1 | grep -q "unknown option: $o"; then echo "  FAIL  $n --help names $o, which the program does not know"; echo 1 > "$tmp/fail"; fi
  done
done
[ -e "$tmp/fail" ] && fail=1 || ok "no unknown option in any page"

echo "-- every option the program accepts is described in --help-all or in the manual"
grep -oE '^    (-[a-z]\|)?--[a-zA-Z0-9-]+(\|--[a-zA-Z0-9-]+)*\)' "$HERE/../bin/ONTanalyzer" | tr -d ' )' | tr '|' '\n' | grep '^--' | sort -u > "$tmp/parser"
H --help-all > "$tmp/all"; miss=""
ALIASES=" --pod5 --bam --fastq --fasta --xml --xml-dir --kit-name --tree-methods "      # accepted, but not listed on the short pages: they must be in the manual
while read -r o; do
  case "$ALIASES" in *" $o "*) grep -q -- "$o" "$HERE/../docs/ONTanalyzer_Manual.md" || miss+=" $o(manual)";; *) grep -q -- "$o" "$tmp/all" || miss+=" $o";; esac
done < "$tmp/parser"
[ -z "$miss" ] && ok "all $(wc -l < "$tmp/parser") options of the parser are in the help" || bad "not in the help:$miss"

echo; [ "$fail" = 0 ] && echo "ALL HELP TESTS PASSED" || { echo "SOME HELP TESTS FAILED"; exit 1; }
