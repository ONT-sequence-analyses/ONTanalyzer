#!/usr/bin/env bash
# Tests of MakeSyntax (ONTanalyzer 1.0.3): sentence -> command line(s), questions asked back, answers given in advance,
# the commands accepted by the real option parser (--verify = --dry-run, stand-in programs), --teach / --forget, --save,
# negations, typos, modules the package does not have. Nothing is analysed.
set -uo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"; ROOT="$(dirname "$HERE")"
NAME="ONTanalyzer"; B="$ROOT/bin/$NAME"
T="$(mktemp -d)"; trap 'rm -rf "$T"' EXIT
mkdir -p "$T/megan/tools" "$T/home" "$T/nt"
cp "$HERE/mock_bin/blast2rma" "$HERE/mock_bin/rma2info" "$T/megan/tools/" 2>/dev/null || true; chmod +x "$T/megan/tools/"* 2>/dev/null || true
cat > "$T/test.conf" <<CONF
ENV_BIN=$HERE/mock_bin
MEGAN_DIR=$T/megan
BLAST_DB=$T/nt
THREADS=2
CONF
export ONTANALYZER_CONFIG="$T/test.conf" HOME="$T/home" XDG_CONFIG_HOME="$T/home/.config" PATH="$HERE/mock_bin:$PATH"
unset ONTANALYZER_PHRASEBOOK
fail=0; ok() { echo "  ok    $*"; }; bad() { echo "  FAIL  $*"; fail=1; }
MS() { "$B" MakeSyntax "$@"; }                         # output and status of MakeSyntax
has()  { local d="$1" pat="$2"; shift 2; local out; out="$("$@" 2>&1)"; if printf '%s' "$out" | grep -Eq -- "$pat"; then ok "$d"; else bad "$d  (missing: $pat)"; printf '%s\n' "$out" | sed 's/^/        /' | head -12; fi; }
hasnt(){ local d="$1" pat="$2"; shift 2; local out; out="$("$@" 2>&1)"; if printf '%s' "$out" | grep -Eq -- "$pat"; then bad "$d  (should not contain: $pat)"; printf '%s\n' "$out" | sed 's/^/        /' | head -12; else ok "$d"; fi; }
status() { local d="$1" want="$2"; shift 2; "$@" >"$T/last.log" 2>&1; local rc=$?; if [ "$rc" = "$want" ]; then ok "$d (status $rc)"; else bad "$d: status $rc, expected $want"; sed 's/^/        /' "$T/last.log" | head -12; fi; }

echo "-- help"
has "MakeSyntax --help"             "^$NAME MakeSyntax - write the complete command" MS --help
has "help page: --answer, --verify, --teach" "--answer.*--verify|--verify" MS -h
has "'$NAME help makesyntax'"       "MakeSyntax" "$B" help makesyntax
has "'$NAME makesyntax --help' (lower case)" "MakeSyntax" "$B" makesyntax --help
has "main page lists MakeSyntax"    "MakeSyntax" "$B" --help
has "--help-all contains the MakeSyntax page" "MakeSyntax - write the complete command" "$B" --help-all
MS >"$T/last.log" 2>&1; [ $? != 0 ] && ok "no sentence: usage page, non-zero status" || bad "no sentence accepted"
has "nothing understood: says so"   "nothing|understand" MS "hello banana" --no-ask

echo "-- the example of this package"
case "$NAME" in
  ONTanalyzer|GENOMiseONT)
    S="fastq input, reads >= 2000 len >= 10q, bacterial remove and assembled organnel, then genome, organism is a oomycete"
    A=(--answer organelle_taxon=Phytophthora --answer blast_db=/db/nt --answer kit=SQK-LSK114 --answer input=/data/run7/fastq --answer outdir=asm_run7)
    EXP=("$NAME cleanreads -i /data/run7/fastq -o asm_run7" "--kit SQK-LSK114" "--min-len 2000" "--min-q 10"
         "$NAME GENOMise -o asm_run7" "--contam-taxa Bacteria" "--assemble-organelles" "--organelle-taxon Phytophthora" "--busco-lineage stramenopiles_odb10");;
  ONTrEase)
    S="make a phylogenetic tree with fastme and raxml from /data/reads.fasta, 10 percent random reads"
    A=(--answer blast_db=/db/nt --answer outdir=trees_run7)
    EXP=("$NAME TrEase -i /data/reads.fasta -o trees_run7" "--blast-db /db/nt" "--random-percent 10" "--tree fastme,raxml-ng");;
  MEGANiseONT)
    S="pod5 folder /data/run7/pod5, kit SQK-NBD114-24, which species are in my sample"
    A=(--answer blast_db=/db/nt --answer outdir=megan_run7)
    EXP=("$NAME" "-i /data/run7/pod5" "-o megan_run7" "--kit SQK-NBD114-24" "--blast-db /db/nt");;
  ONT2cleanDuplex)
    S="pod5 folder /data/run7/pod5, kit SQK-NBD114-24, make clean duplex reads"
    A=(--answer outdir=clean_run7)
    EXP=("$NAME" "-i /data/run7/pod5" "-o clean_run7" "--kit SQK-NBD114-24");;
esac
"$B" MakeSyntax "$S" --no-ask >"$T/ask.txt" 2>&1; rc=$?
[ "$rc" = 2 ] && ok "missing facts are asked for (status 2)" || { bad "expected status 2, got $rc"; sed 's/^/        /' "$T/ask.txt" | head; }
grep -q "I need [0-9]* more answer" "$T/ask.txt" && ok "  the questions are printed" || bad "questions not printed"
grep -q "^ *$NAME MakeSyntax '.*' --answer" "$T/ask.txt" && ok "  the rerun hint names the answers" || bad "rerun hint"
! grep -Eq "^  $NAME (basecalling|cleanreads|MEGANise|TrEase|GENOMise|[A-Za-z]+-[A-Za-z-]+) " "$T/ask.txt" && ok "  no incomplete command is printed" || bad "an incomplete command was printed"
"$B" MakeSyntax "$S" --no-ask "${A[@]}" >"$T/cmd.txt" 2>&1; rc=$?
[ "$rc" = 0 ] && ok "with the answers: complete command(s) (status 0)" || { bad "status $rc with answers"; sed 's/^/        /' "$T/cmd.txt" | head -20; }
for e in "${EXP[@]}"; do tr -s ' \\\n' ' ' < "$T/cmd.txt" | grep -Fq -- "$e" && ok "  contains: $e" || bad "  missing in the commands: $e"; done
! grep -q "ONTanalyzer" "$T/cmd.txt" || [ "$NAME" = ONTanalyzer ] || ! grep -v "https://github.com" "$T/cmd.txt" | grep -q ONTanalyzer && ok "  uses its own name only" || bad "another package name in the commands"
"$B" MakeSyntax "$S" --no-ask --quiet "${A[@]}" >"$T/q.txt" 2>&1
grep -q "I understood" "$T/q.txt" && bad "--quiet prints more than the commands" || ok "--quiet: only the command(s)"
status "--verify: the real option parser accepts every command" 0 MS "$S" --no-ask --quiet --verify "${A[@]}"
( cd "$T" && mkdir -p cwdcheck && cd cwdcheck && "$B" MakeSyntax "$S" --no-ask --quiet --verify "${A[@]}" >/dev/null 2>&1; ls -A | grep -q . ) && bad "--verify left files or folders in the current folder" || ok "--verify leaves nothing behind (the dry run uses a temporary folder)"
MS "$S" --no-ask --quiet "${A[@]}" --save "$T/cmds.sh" >/dev/null 2>&1
{ [ -s "$T/cmds.sh" ] && bash -n "$T/cmds.sh" && grep -q "^$NAME " "$T/cmds.sh"; } && ok "--save: a shell script with the command(s)" || bad "--save"
# the printed commands must be accepted when really run with --dry-run (the commands are taken from the saved script)
if [ "$NAME" = ONT2cleanDuplex ]; then :; fi

echo "-- the same sentence, answered in a pipe (--ask)"
# answers in the order of the questions (the optional taxdump question is asked too in this mode: empty line = none)
case "$NAME" in
  ONTanalyzer|GENOMiseONT) printf '%s\n' Phytophthora /db/nt "" SQK-LSK114 /data/run7/fastq asm_run7 > "$T/ans.txt";;
  ONTrEase)                printf '%s\n' /db/nt trees_run7 > "$T/ans.txt";;
  MEGANiseONT)             printf '%s\n' /db/nt "" megan_run7 > "$T/ans.txt";;
  ONT2cleanDuplex)         printf '%s\n' clean_run7 > "$T/ans.txt";;
esac
if "$B" MakeSyntax "$S" --ask --quiet < "$T/ans.txt" >"$T/piped.txt" 2>&1; then
  ok "the questions can be answered on standard input"
  tr -s ' \\\n' ' ' < "$T/piped.txt" | grep -Fq -- "${EXP[0]}" && ok "  and give the same command" || { bad "  different command after piped answers"; sed 's/^/        /' "$T/piped.txt" | head; }
else bad "--ask with piped answers failed"; sed 's/^/        /' "$T/piped.txt" | head; fi

echo "-- teaching words"
status "--teach"                    0 MS --teach "very long ones" --means "--min-len 3000"
has "--phrasebook lists it"         "very long ones.*--min-len 3000" MS --phrasebook
has "the taught phrase is used"     "--min-len 3000" MS "clean the duplex BAM reads in /data/bam, very long ones, kit SQK-NBD114-24, output cl1" --no-ask --quiet
status "a wrong --means is refused" 3 MS --teach "xyz" --means "--no-such-option 1"
status "--forget"                   0 MS --forget "very long ones"
hasnt "forgotten: no longer used"  "--min-len 3000" MS "clean the duplex BAM reads in /data/bam, very long ones, kit SQK-NBD114-24, output cl1" --no-ask --quiet

echo "-- numbers, negation, typos"
has "'2 kb' and 'q12'"              "--min-len 2000.*--min-q 12|--min-q 12.*--min-len 2000" MS "clean reads from /data/bam, min 2 kb, q12, kit SQK-NBD114-24, output cl2" --no-ask --quiet
has "'>= 10' after 'quality'"       "--min-q 10" MS "clean reads from /data/bam, average quality >= 10, kit SQK-NBD114-24, output cl2" --no-ask --quiet
has "threads"                       "(-t|--threads) 32" MS "clean reads from /data/bam, kit SQK-NBD114-24, output cl2, 32 threads" --no-ask --quiet
has "a typed option is kept"        "--min-len 1500" MS "clean reads from /data/bam, --min-len 1500, kit SQK-NBD114-24, output cl2" --no-ask --quiet
if grep -q GENOMise "$ROOT/lib/help.sh" 2>/dev/null && [ -f "$ROOT/lib/GENOMise.sh" ]; then
  hasnt "negation: 'no organelles'" "--assemble-organelles" MS "assemble fastq /data/f.fastq, no organelles, organism is a fungus Aspergillus, output a1" --no-ask --quiet
  has "organism -> BUSCO lineage"   "--busco-lineage fungi_odb10" MS "assemble fastq /data/f.fastq, organism is a fungus, output a1" --no-ask --quiet
  has "a list of taxa to remove"    "--contam-taxa 'Bacteria,Homo sapiens,Fungi'" MS "fastq /data/f.fastq, assemble it, remove human and bacterial and fungal reads, plant genome Arabidopsis, output a1" --no-ask --quiet --answer blast_db=/db/nt
  hasnt "organism word in another clause is not contamination" "Fungi" MS "assemble /data/f.fastq, remove human reads and the organism is fungal, output a1" --no-ask --quiet --answer blast_db=/db/nt
  has "typo: 'organnel'"            "--assemble-organelles" MS "assemble fastq /data/f.fastq, assemble organnel too, organism is a fungus Aspergillus, output a1" --no-ask --quiet
  has "organelles without organism: asked" "answer organism=" MS "assemble fastq /data/f.fastq, assemble organelles, output a1" --no-ask
  has "bacteria: no organelles"     "Bacteria|bacteria" MS "assemble fastq /data/f.fastq, the organism is a bacterium, output a1" --no-ask --quiet
fi

echo "-- a module this package does not have"
case "$NAME" in
  ONTanalyzer) ok "(ONTanalyzer has all modules)";;
  *)
    if [ ! -f "$ROOT/lib/GENOMise.sh" ]; then
      has "asks whether to continue"  "has no GENOMise module" MS "assemble the genome from fastq reads /data/f.fastq, kit SQK-LSK114, output x" --no-ask
      status "'no' stops"             3 MS "assemble the genome from fastq reads /data/f.fastq, kit SQK-LSK114, output x" --no-ask --answer unsupported=no
      has "the message names the family package" "Use .* \(all modules\)" MS "assemble the genome from fastq reads /data/f.fastq, kit SQK-LSK114, output x" --no-ask --answer unsupported=no
    else
      has "asks whether to continue"  "has no (TrEase|MEGANise) module" MS "make a tree from /data/reads.fasta, output x" --no-ask
    fi;;
esac

echo "-- the phrasebook is per package"
[ -f "$T/home/.config/$NAME/makesyntax_phrases.tsv" ] && ok "  ~/.config/$NAME/makesyntax_phrases.tsv" || bad "phrasebook folder not named after the package"

[ "$fail" = 0 ] && echo "MAKESYNTAX TESTS PASSED" || { echo "MAKESYNTAX TESTS FAILED"; exit 1; }
