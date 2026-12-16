#!/usr/bin/env bash
# STEP of the module MEGANise (MEGANise.sh, after blast.sh) - BLAST XML (+ the query FASTA) -> MEGAN .rma6, with a read-count cross-check
#
# in : XML_DIR    ONE BLAST XML file, or a folder with BLAST XML files (nested sub-folders are searched too,
#                 and the sub-folder structure is kept inside the output folder)
#      FASTA_DIR  folder with the query FASTA files (same names as in the XML file names);
#                 if it does not exist the FASTA is looked for next to the XML, then skipped
#      BLAST_DB   the database the XML files were made with: the TaxIDs of the hit accessions are read from it
# out: $MEGAN_OUT/*.rma6, acc2taxid.tsv (Accession<TAB>TaxID, no header; passed to blast2rma as -s2t),
#      megan_batch_summary_*.csv, megan_logs/
# Wraps lib/megan_batch.py (the original load_megan.py).
set -euo pipefail
# shellcheck disable=SC1091
. "$(dirname "${BASH_SOURCE[0]}")/common.sh"
set_defaults

: "${XML_DIR:?XML_DIR is not set}"
: "${MEGAN_OUT:?MEGAN_OUT is not set}"
FASTA_DIR="${FASTA_DIR:-}"

log "MEGANISE: BLAST XML -> .rma6   (mode $MEGAN_BLAST_MODE, reads: $MEGAN_READS, counting: $MEGAN_ASSIGN)"
log "  XML from   : $XML_DIR"
log "  FASTA from : ${FASTA_DIR:-<next to the XML>}"
log "  output     : $MEGAN_OUT"
log "  taxonomy   : TaxIDs of the BLAST hits from ${BLAST_DB:-<BLAST_DB not set>} -> $MEGAN_OUT/acc2taxid.tsv -> blast2rma $MEGAN_TAXA_OPTION"

[ -n "$MEGAN_DIR" ] || die "MEGAN_DIR is not set (folder that contains tools/blast2rma) - set it in the config file"

args=( "$XML_DIR" --megan-dir "$MEGAN_DIR" --mode "$MEGAN_BLAST_MODE" --reads "$MEGAN_READS" --assign "$MEGAN_ASSIGN" --out-dir "$MEGAN_OUT" )
if [ -n "$FASTA_DIR" ] && [ -d "$FASTA_DIR" ]; then
  args+=( --fasta-dir "$FASTA_DIR" )
  # FASTA folder given explicitly / produced by cleanreads -> every XML must have its FASTA
  [ "$FASTA_DIR" = "$XML_DIR" ] || [ "$FASTA_DIR" = "$(dirname "$XML_DIR")" ] || args+=( --require-fasta )
else
  warn "no FASTA folder - XML files will be imported without their FASTA unless a same-named FASTA sits next to them"
fi
[ -n "$BLAST_DB" ] || die "BLAST_DB is not set - MEGANise reads the TaxIDs of the BLAST hits from the BLAST database: use --blast-db /path/to/nt (the database the XML files were made with)"
args+=( --blast-db "$BLAST_DB" "--taxa-option=$MEGAN_TAXA_OPTION" )
if [ -d "$XML_DIR" ] && [ "${NO_SUBDIRS:-0}" != 1 ]; then args+=( --recursive ); fi
[ "$MEGAN_READ_LEVEL" = 1 ] && args+=( --read-level )
if [ "$MEGAN_SUMMARY" = 1 ]; then args+=( "--summary-args=$MEGAN_SUMMARY_ARGS" ); else args+=( --no-summary ); fi
[ "$FORCE" = 1 ] && args+=( --force )
[ -n "$MEGAN_IMPORT_ARGS" ] && args+=( --import-args "$MEGAN_IMPORT_ARGS" )

if is_dry; then
  log "(dry run) would run:"
  log_cmd python3 "$LIB/megan_batch.py" "${args[@]}"
  exit 0
fi

[ -e "$XML_DIR" ] || die "XML file/folder not found: $XML_DIR - run 'ONTanalyzer MEGANise' on FASTA files first (or give -i <folder with BLAST XML>)"
need_tool python3
need_tool blastdbcmd
mkdir -p "$MEGAN_OUT"
log_cmd python3 "$LIB/megan_batch.py" "${args[@]}"
python3 -I "$LIB/megan_batch.py" "${args[@]}"
