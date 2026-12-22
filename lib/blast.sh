#!/usr/bin/env bash
# STEP of the module MEGANise (blast.sh) - FASTA files -> BLAST XML (blastn against a local database, e.g. NT)
#
# in : BLAST_IN   a folder with FASTA files (*.fasta *.fa *.fna), or ONE FASTA file.
#                 FASTQ files (*.fastq *.fq, .gz) are accepted too: they are converted to FASTA first.
#      BLAST_DB   path of the BLAST database (e.g. /db/nt)
#      A random 10 % of the reads is blasted by default (RANDOM_PERCENT=10; set a subset option to change it). One subset can be chosen (see validate_subset in common.sh):
#        BEST_Q_PERCENT (FASTQ input only) | LONGEST_PERCENT | RANDOM_PERCENT (+ SUBSET_SEED)  - FASTA or FASTQ input
# out: $BLAST_DIR/<fasta>-<max_target_seqs>-<evalue>-<db>.xml        e.g. BC01.fasta-10-10e30-nt.xml
#      $BLAST_DIR/fasta/                                              the query FASTA files that were blasted
#                                                                     (links to the input FASTA, or the converted / subset files)
set -euo pipefail
# shellcheck disable=SC1091
. "$(dirname "${BASH_SOURCE[0]}")/common.sh"
set_defaults

: "${BLAST_IN:?BLAST_IN is not set}"
: "${BLAST_DIR:?BLAST_DIR is not set}"
validate_subset

DBNAME="$(basename "${BLAST_DB:-db}")"
EVAL_LABEL="${BLAST_EVALUE//-/}"            # 10e-30 -> 10e30  (same naming as the original)

log "MEGANISE (BLAST step): blastn   (outfmt 5 / XML)"
log "  reads from : $BLAST_IN"
log "  reads used : $(subset_label)"
log "  output     : $BLAST_DIR"
log "  blastn     : db=$BLAST_DB threads=$BLAST_THREADS max_target_seqs=$BLAST_MAX_TARGET_SEQS evalue=$BLAST_EVALUE"

shopt -s nullglob
is_fasta() { case "$1" in *.fasta|*.fa|*.fna) return 0;; esac; return 1; }
is_fastq() { case "$1" in *.fastq|*.fq|*.fastq.gz|*.fq.gz) return 0;; esac; return 1; }
inputs=()
if [ -d "$BLAST_IN" ]; then
  for f in "$BLAST_IN"/*; do [ -f "$f" ] && { is_fasta "$f" || is_fastq "$f"; } && inputs+=("$f"); done
elif [ -f "$BLAST_IN" ]; then
  inputs=( "$BLAST_IN" )
fi

if is_dry; then
  log "(dry run) would blast the FASTA/FASTQ files in $BLAST_IN (${#inputs[@]} present now):"
  for f in "${inputs[@]}"; do log "  $(basename "$f")"; done
  log "  query FASTA = $(subset_label) of each file -> $BLAST_DIR/fasta/"
  log "  blastn -query X.fasta -db $BLAST_DB -outfmt 5 -num_threads $BLAST_THREADS ... -out X.fasta-$BLAST_MAX_TARGET_SEQS-$EVAL_LABEL-$DBNAME.xml"
  exit 0
fi

[ ${#inputs[@]} -gt 0 ] || die "no FASTA (or FASTQ) files in $BLAST_IN - run 'ONTanalyzer cleanreads' first, or give -i <folder or file>"
[ -n "$BLAST_DB" ] || die "BLAST_DB is not set - use --blast-db /path/to/nt (or BLAST_DB in the config file)"
need_tool blastn
mkdir -p "$BLAST_DIR/fasta"

# ---- query FASTA files (all reads, or the chosen subset) ---------------------------------------------
xml_name() { printf '%s/%s-%s-%s-%s.xml' "$BLAST_DIR" "$1" "$BLAST_MAX_TARGET_SEQS" "$EVAL_LABEL" "$DBNAME"; }
fastas=()
for f in "${inputs[@]}"; do
  if is_fasta "$f"; then base="$(basename "$f")"
  else
    base="$(basename "$f")"; base="${base%.gz}"; base="${base%.fastq}"; base="${base%.fq}"
    base="$(fasta_name_of "$(label_of "$base")").fasta"
  fi
  fa="$BLAST_DIR/fasta/$base"; stamp="$BLAST_DIR/fasta/.$base.source"
  want="$(subset_label)|$(readlink -f "$f")"
  if [ -s "$fa" ] && [ "$FORCE" != 1 ] && [ "$(cat "$stamp" 2>/dev/null || true)" = "$want" ]; then
    log "[$base] query FASTA already prepared - keeping"
  else
    rm -f "$fa" "$(xml_name "$base")"            # a changed subset makes an older XML invalid
    if is_fasta "$f" && [ "$(subset_label)" = "all reads" ]; then
      ln -s "$(readlink -f "$f")" "$fa"
    else
      log "[$base] preparing query FASTA: $(subset_label)"
      make_query_fasta "$f" "$fa"
    fi
    printf '%s' "$want" > "$stamp"
  fi
  fastas+=("$fa")
done

# ---- blastn ----------------------------------------------------------------------------------------
xml_complete() { [ -s "$1" ] && tail -c 400 "$1" | grep -q '</BlastOutput>'; }
failed=()
for f in "${fastas[@]}"; do
  base="$(basename "$f")"
  xml="$(xml_name "$base")"
  nseq=$(grep -c '^>' "$f" || true)
  if [ "$nseq" -eq 0 ]; then warn "[$base] contains no sequences - skipping"; continue; fi
  if xml_complete "$xml" && [ "$FORCE" != 1 ]; then
    log "[$base] $(basename "$xml") already complete - skipping BLAST"; continue
  fi
  log "[$base] blastn: $nseq sequences against $DBNAME"
  # shellcheck disable=SC2086
  if blastn -query "$f" -db "$BLAST_DB" -num_threads "$BLAST_THREADS" -outfmt 5 \
        -max_target_seqs "$BLAST_MAX_TARGET_SEQS" -out "$xml.part" -evalue "$BLAST_EVALUE" $BLAST_EXTRA; then
    mv "$xml.part" "$xml"
  else
    warn "[$base] blastn failed"; rm -f "$xml.part"; failed+=("$base")
  fi
done

if [ ${#failed[@]} -gt 0 ]; then
  die "blastn failed for: ${failed[*]} (finished files are kept; rerun to resume)"
fi
log "MEGANISE (BLAST step) finished: $(ls -1 "$BLAST_DIR"/*.xml 2>/dev/null | wc -l | tr -d ' ') BLAST XML file(s) in $BLAST_DIR"
