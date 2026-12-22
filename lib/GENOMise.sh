#!/usr/bin/env bash
# MODULE GENOMise - genome assembly from long reads
#
#   REMOVAL OF CONTAMINANT READS (two ways, can be combined; they run in this order before everything else):
#   [--contam-fasta FILE]                      minimap2 against your contaminant genomes (FASTA): reads whose hits cover >= 50 % of the read
#                                              (MAPQ >= 20, identity >= 0.85; settings below) are removed (seqkit grep -v)
#   [--contam-taxa "NAME,TAXID,..."]           blastn of every read against BLAST_DB, MEGAN assignment (blast2rma): reads assigned to one of
#                                              these taxa, or to anything below them, are removed
#   [--assemble-organelles]                    bait organelle reads (minimap2) -> Flye (--meta) -> circular? -> organelles/ ->
#                                              reads that match the organelle assembly are removed from the data set
#   Flye assembly of the remaining reads (+ polishing iterations)
#   QUAST, gfastats, Inspector (reads vs assembly) and BUSCO (lineage given, or --auto-lineage)
#
# in : GENOMISE_IN  a FASTA/FASTQ file (.gz ok)                 -> one assembly
#                   a folder with FASTA/FASTQ files             -> ONE assembly of all its files (FLYE_PER_FILE=1: one per file)
#                   NO_SUBDIRS=1 (set by the unit dispatcher)   -> only the files directly in the folder
#                   otherwise a folder with sub-folders         -> one assembly per sub-folder
#                   FLAT=1 + POOL=1                             -> every file of every folder = ONE assembly
# out: $GENOMISE_DIR/<sample>/assembly.fasta (+ assembly_info.txt, flye.log, ...)
#                          /read_flow.tsv          reads / bases / N50 / mean read Q after every read-removing step
#                          /contamination/         --contam-fasta: hits.paf, contaminant_read_ids.txt, contaminant_summary.tsv (+ reads);
#                                                  --contam-taxa: taxa/ (BLAST XML, MEGAN .rma6, contaminant_read_ids.txt, contaminant_taxa.tsv)
#                          /organelles/            organelle contigs (mitochondrion.fasta, chloroplast.fasta), tables, comparisons
#                          /qc/                    quast, gfastats, inspector, busco, qc_summary.tsv
#      $GENOMISE_DIR/GENOMise_summary.tsv
set -euo pipefail
# shellcheck disable=SC1091
. "$(dirname "${BASH_SOURCE[0]}")/common.sh"
set_defaults

: "${GENOMISE_IN:?GENOMISE_IN is not set}"
: "${GENOMISE_DIR:?GENOMISE_DIR is not set}"
LIBDIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
GT=(python3 -I "$LIBDIR/genomise_tools.py")
ST=(python3 -I "$LIBDIR/stats.py")

case "$FLYE_READ_TYPE" in nano-hq|nano-raw|nano-corr|pacbio-raw|pacbio-corr|pacbio-hifi) ;; *) die "FLYE_READ_TYPE must be nano-hq, nano-raw or nano-corr (got '$FLYE_READ_TYPE')";; esac
[[ "$FLYE_ITERATIONS" =~ ^[0-9]+$ ]] || die "FLYE_ITERATIONS must be a whole number (got '$FLYE_ITERATIONS')"
[[ "$FLYE_THREADS" =~ ^[1-9][0-9]*$ ]] || die "flye threads must be a positive whole number (got '$FLYE_THREADS')"
MODE_LABEL="isolate"; [ "$FLYE_META" = 1 ] && MODE_LABEL="metagenome (--meta)"

is_reads() { case "$1" in *.fasta|*.fa|*.fna|*.fastq|*.fq|*.fasta.gz|*.fa.gz|*.fna.gz|*.fastq.gz|*.fq.gz) return 0;; esac; return 1; }
skip_name() { case "$1" in .*|unclassified*|*_fail|*_skip) return 0;; esac; return 1; }
sample_label() {  # file or folder name -> safe sample name
  local b; b="$(basename "$1")"
  b="${b%.gz}"; b="${b%.fasta}"; b="${b%.fa}"; b="${b%.fna}"; b="${b%.fastq}"; b="${b%.fq}"; b="${b%.clean}"; b="${b%.duplex}"
  printf '%s' "${b//[^A-Za-z0-9_-]/_}"
}

# ---- find the samples: SAMPLES (names) and FILES_OF[name] (newline separated) --------------------
declare -A FILES_OF=(); SAMPLES=()
add_sample() {  # add_sample NAME FILE...   (a name that exists already gets _2, _3, ...)
  local base="$1" n="$1" k=2; shift
  while [ -n "${FILES_OF[$n]+x}" ]; do n="${base}_$k"; k=$((k+1)); done
  SAMPLES+=("$n"); FILES_OF[$n]="$(printf '%s\n' "$@")"
}
shopt -s nullglob
if [ -f "$GENOMISE_IN" ]; then
  is_reads "$GENOMISE_IN" || die "GENOMise: not a FASTA/FASTQ file: $GENOMISE_IN"
  add_sample "$(sample_label "$GENOMISE_IN")" "$GENOMISE_IN"
elif [ -d "$GENOMISE_IN" ]; then
  root="${GENOMISE_IN%/}"
  if [ "${FLAT:-0}" = 1 ] && [ "${POOL:-0}" = 1 ]; then      # --flat --pool: everything is one assembly
    allf=()
    while IFS= read -r -d '' f; do allf+=("$f"); done < <(find "$root" \( -name '.*' -o -name '*_fail' -o -name '*_skip' -o -name 'unclassified*' \) -prune -o -type f \( -name '*.fasta' -o -name '*.fa' -o -name '*.fna' -o -name '*.fastq' -o -name '*.fq' -o -name '*.fasta.gz' -o -name '*.fa.gz' -o -name '*.fna.gz' -o -name '*.fastq.gz' -o -name '*.fq.gz' \) -print0 | sort -z)
    if [ ${#allf[@]} -gt 0 ]; then add_sample "$(sample_label "$root")" "${allf[@]}"; fi
  else
    if [ "${NO_SUBDIRS:-0}" = 1 ]; then dfind=(find "$root" -maxdepth 0 -type d -print0); else dfind=(find "$root" -type d -print0); fi
    while IFS= read -r -d '' d; do   # every folder that holds reads files directly
      rel="${d#"$root"}"; rel="${rel#/}"
      skip=0; IFS=/ read -ra parts <<<"$rel"; for pt in "${parts[@]}"; do if [ -n "$pt" ] && skip_name "$pt"; then skip=1; fi; done
      [ "$skip" = 0 ] || continue
      files=(); for f in "$d"/*; do if [ -f "$f" ] && is_reads "$f" && ! skip_name "$(basename "$f")"; then files+=("$f"); fi; done
      [ ${#files[@]} -gt 0 ] || continue
      if [ "$FLYE_PER_FILE" = 1 ]; then
        for f in "${files[@]}"; do
          if [ -z "$rel" ]; then add_sample "$(sample_label "$f")" "$f"; else add_sample "$(sample_label "${rel//\//__}__$(sample_label "$f")")" "$f"; fi
        done
      else
        if [ -z "$rel" ]; then add_sample "$(sample_label "$root")" "${files[@]}"; else add_sample "$(sample_label "${rel//\//__}")" "${files[@]}"; fi
      fi
    done < <("${dfind[@]}" | sort -z)
  fi
else
  is_dry || die "GENOMise: input not found: $GENOMISE_IN"
fi

BUSCO_DESC="auto-lineage"; [ -z "$BUSCO_LINEAGE" ] || BUSCO_DESC="lineage $BUSCO_LINEAGE"
log "GENOMise: assembly + quality control"
log "  reads from : $GENOMISE_IN"
log "  output     : $GENOMISE_DIR"
log "  flye       : $FLYE_READ_TYPE | mode: $MODE_LABEL | threads: $FLYE_THREADS | polishing iterations (-i): $FLYE_ITERATIONS"
log "  samples    : ${#SAMPLES[@]}$([ "$FLYE_PER_FILE" = 1 ] && echo '  (one assembly per file)')"
[ -z "$CONTAM_FASTA" ] || log "  contaminants (fasta): $CONTAM_FASTA | minimap2 hits with MAPQ >= $CONTAM_MIN_MAPQ and identity >= $CONTAM_MIN_IDENTITY; a read is removed if they cover >= $CONTAM_MIN_FRACTION of it"
[ -z "$CONTAM_TAXA" ] || log "  contaminants (taxa) : $CONTAM_TAXA | blastn against $(basename "${BLAST_DB:-<BLAST_DB not set>}") -> MEGAN; reads assigned to these taxa or below are removed"
[ "$ASSEMBLE_ORGANELLES" = 1 ] && log "  organelles : assemble first, then remove their reads (taxon: ${ORGANELLE_TAXON:-none} | ref-mito: ${REF_MITO:-none} | ref-chlo: ${REF_CHLO:-none})"
log "  QC         : quast=$GENOMISE_QUAST gfastats=$GENOMISE_GFASTATS inspector=$GENOMISE_INSPECTOR busco=$GENOMISE_BUSCO ($BUSCO_DESC)"

build_cmd() {  # build_cmd OUT META(0|1) EXTRA FILE...  -> array CMD
  local out="$1" meta="$2" extra="$3"; shift 3
  CMD=(flye "--$FLYE_READ_TYPE" "$@" --out-dir "$out" --threads "$FLYE_THREADS" -i "$FLYE_ITERATIONS")
  [ "$meta" = 1 ] && CMD+=(--meta)
  # shellcheck disable=SC2206
  [ -n "$extra" ] && CMD+=($extra)
  return 0
}

if is_dry; then
  if [ ${#SAMPLES[@]} -eq 0 ]; then log "(dry run) no FASTA/FASTQ files in $GENOMISE_IN yet (they are produced by the previous module)"; fi
  for s in "${SAMPLES[@]}"; do
    mapfile -t fl <<<"${FILES_OF[$s]}"
    log "(dry run) [$s] ${#fl[@]} read file(s)"
    if [ -n "$CONTAM_FASTA" ]; then
      log "(dry run) [$s] minimap2 -x map-ont --secondary=no$(awk -v x="$CONTAM_MIN_IDENTITY" 'BEGIN{exit !(x>0)}' && echo ' -c') contaminants.mmi reads > hits.paf   (index: minimap2 -d contaminants.mmi $CONTAM_FASTA)"
      log "(dry run) [$s] awk: MAPQ >= $CONTAM_MIN_MAPQ, matches/length >= $CONTAM_MIN_IDENTITY, summed hit length / read length >= $CONTAM_MIN_FRACTION -> contaminant_read_ids.txt;  seqkit grep -v -f contaminant_read_ids.txt reads"
    fi
    if [ -n "$CONTAM_TAXA" ]; then log "(dry run) [$s] blastn -db $(basename "${BLAST_DB:-<BLAST_DB>}") (all reads) -> blast2rma (MEGAN) -> rma2info -r2c Taxonomy; remove the reads assigned to: $CONTAM_TAXA (or below)"; fi
    if [ "$ASSEMBLE_ORGANELLES" = 1 ]; then
      log "(dry run) [$s] minimap2 bait against organelle references; flye ... --meta (organelles); minimap2 reads -> organelle contigs; remove matching reads"
    fi
    build_cmd "$GENOMISE_DIR/$s" "$FLYE_META" "$FLYE_EXTRA" "${fl[@]}"; log "(dry run) [$s] $(printf '%q ' "${CMD[@]}")"
    [ "$GENOMISE_QUAST" != 1 ] || log "(dry run) [$s] quast.py assembly.fasta -o qc/quast${QUAST_REFERENCE:+ -r $QUAST_REFERENCE}"
    [ "$GENOMISE_GFASTATS" != 1 ] || log "(dry run) [$s] gfastats assembly.fasta"
    [ "$GENOMISE_INSPECTOR" != 1 ] || log "(dry run) [$s] inspector.py -c assembly.fasta -r reads --datatype nanopore"
    [ "$GENOMISE_BUSCO" != 1 ] || log "(dry run) [$s] busco -m genome -i assembly.fasta $([ -n "$BUSCO_LINEAGE" ] && echo "-l $BUSCO_LINEAGE" || echo '--auto-lineage')"
  done
  [ ${#SAMPLES[@]} -gt 0 ] || log "(dry run) would run: flye --$FLYE_READ_TYPE <reads> --out-dir $GENOMISE_DIR/<sample> --threads $FLYE_THREADS -i $FLYE_ITERATIONS$([ "$FLYE_META" = 1 ] && echo ' --meta') + QC"
  exit 0
fi

[ ${#SAMPLES[@]} -gt 0 ] || die "no FASTA/FASTQ files found in $GENOMISE_IN"
need_tool flye
if [ -n "$CONTAM_FASTA" ] || [ "$ASSEMBLE_ORGANELLES" = 1 ]; then need_tool minimap2; fi
if [ -n "$CONTAM_FASTA" ]; then
  need_tool seqkit
  [ -s "$CONTAM_FASTA" ] || die "--contam-fasta file not found or empty: $CONTAM_FASTA"
  [[ "$CONTAM_MIN_MAPQ" =~ ^[0-9]+$ ]] || die "--contam-min-mapq must be a whole number >= 0 (got '$CONTAM_MIN_MAPQ')"
  for _v in CONTAM_MIN_IDENTITY CONTAM_MIN_FRACTION; do
    [[ "${!_v}" =~ ^[0-9]*[.]?[0-9]+$ ]] && awk -v x="${!_v}" 'BEGIN{exit !(x>=0 && x<=1)}' || die "$_v must be a number between 0 and 1 (got '${!_v}')"
  done
  awk -v x="$CONTAM_MIN_FRACTION" 'BEGIN{exit !(x>0)}' || die "--contam-min-fraction must be > 0 (0 would remove every read that has any hit... and every read without one)"
fi
if [ -n "$CONTAM_TAXA" ]; then
  need_tool blastn; need_tool blastdbcmd; need_tool python3
  [ -n "$BLAST_DB" ] || die "--contam-taxa needs the BLAST database that contains the taxa (nt): --blast-db /path/to/nt"
  [ -n "$MEGAN_DIR" ] || die "--contam-taxa needs MEGAN: set MEGAN_DIR in the config file (folder that contains tools/blast2rma)"
  for _t in blast2rma rma2info; do [ -x "$MEGAN_DIR/tools/$_t" ] || die "$MEGAN_DIR/tools/$_t not found or not executable (MEGAN_DIR)"; done
  [ -z "$CONTAM_TAXDUMP" ] || [ -s "$CONTAM_TAXDUMP/nodes.dmp" ] || die "--taxdump: $CONTAM_TAXDUMP/nodes.dmp not found (folder of NCBI's taxdump.tar.gz)"
fi
[ -z "$REF_MITO" ] || [ -s "$REF_MITO" ] || die "--ref-mito file not found: $REF_MITO"
[ -z "$REF_CHLO" ] || [ -s "$REF_CHLO" ] || die "--ref-chlo file not found: $REF_CHLO"
mkdir -p "$GENOMISE_DIR"
GENOMISE_DIR="$(cd "$GENOMISE_DIR" && pwd)"

# ---- organelle references: NCBI (taxon) + user files, one FASTA with mito| / chlo| name prefixes --------
ORG_REFS=""; ORG_REF_NOTE=""
prepare_organelle_refs() {
  local cache="${ORGANELLE_CACHE:-$GENOMISE_DIR/organelle_references}" tag t n info used tname f
  mkdir -p "$cache"; cache="$(cd "$cache" && pwd)"
  ORG_REFS="$cache/organelle_references.fasta"
  : > "$ORG_REFS.tmp"
  : > "$cache/references_used.tsv"
  printf 'type\tsource\taccession_or_file\tdescription\n' > "$cache/references_used.tsv"
  if [ -n "$ORGANELLE_TAXON" ]; then
    tag="${ORGANELLE_TAXON//[^A-Za-z0-9_-]/_}"
    for t in mito chlo; do
      tname=mitochondrial; [ "$t" = chlo ] && tname=plastid
      f="$cache/${tag}_${t}_max${ORGANELLE_MAX_REFS}.fasta"
      fromcache=" (from the cache)"
      if [ ! -s "$f" ] && [ ! -e "$f.none" ]; then
        fromcache=""
        log "  fetching RefSeq $tname genomes of '$ORGANELLE_TAXON' from NCBI (max $ORGANELLE_MAX_REFS)"
        if info="$("${GT[@]}" ncbi-fetch --taxon "$ORGANELLE_TAXON" --type "$t" --max "$ORGANELLE_MAX_REFS" --out "$f.part")"; then
          if [ "$info" = NONE ]; then : > "$f.none"; rm -f "$f.part"; else mv "$f.part" "$f"; mv "$f.part.json" "$f.json" 2>/dev/null || true; fi
        else
          die "could not download the organelle references (see the message above)"
        fi
      fi
      if [ -s "$f" ]; then
        n="$(grep -c '^>' "$f" || true)"
        used="$(python3 -I -c 'import json,sys; m=json.load(open(sys.argv[1])); print("%s, %s, taxid %s" % (m["used_name"], m["used_rank"], m["used_taxid"]))' "$f.json" 2>/dev/null || true)"
        log "  $t references from NCBI$fromcache: $n${used:+  (taxon used: $used)}"
        cat "$f" >> "$ORG_REFS.tmp"
        grep '^>' "$f" | sed -e "s/^>//" | awk -v t="$t" -v u="$used" '{a=$1; sub(/^[^|]*\|/,"",a); d=$0; sub(/^[^ ]* /,"",d); printf "%s\tNCBI RefSeq%s\t%s\t%s\n", t, (u!="" ? " (taxon: " u ")" : ""), a, d}' >> "$cache/references_used.tsv"
      else
        log "  no RefSeq $tname genome found for '$ORGANELLE_TAXON' (nor for its higher ranks) - continuing without"
        ORG_REF_NOTE="${ORG_REF_NOTE}no NCBI $t reference for $ORGANELLE_TAXON; "
      fi
    done
  fi
  for t in mito chlo; do
    f="$REF_MITO"; [ "$t" = chlo ] && f="$REF_CHLO"
    [ -n "$f" ] || continue
    awk -v t="$t" '/^>/{print ">" t "|" substr($0,2); next} {print}' "$f" >> "$ORG_REFS.tmp"
    grep '^>' "$f" | sed 's/^>//' | awk -v t="$t" -v f="$f" '{printf "%s\tuser file\t%s\t%s\n", t, $1, f}' >> "$cache/references_used.tsv"
  done
  if [ ! -s "$ORG_REFS.tmp" ]; then rm -f "$ORG_REFS.tmp"; ORG_REFS=""; warn "no organelle references available - organelle assembly is skipped"; return 0; fi
  mv "$ORG_REFS.tmp" "$ORG_REFS"
  ORG_REF_LIST="$cache/references_used.tsv"
}
ORG_REF_LIST=""
if [ "$ASSEMBLE_ORGANELLES" = 1 ]; then prepare_organelle_refs; fi

SUMMARY="$GENOMISE_DIR/GENOMise_summary.tsv"
printf 'sample\tstatus\tinput_files\treads_input\treads_removed_contam_fasta\treads_removed_contam_taxa\treads_removed_organelle\treads_used_for_assembly\tcontigs\ttotal_length\tlargest_contig\tN50\tcircular_contigs\tmito_contigs\tchloroplast_contigs\n' > "$SUMMARY.tmp"

stats_of() {  # stats_of assembly_info.txt -> contigs total largest N50 circular
  awk -F'\t' '!/^#/ && NF>=4 {n++; l[n]=$2; t+=$2; if($2>m)m=$2; if($4=="Y")c++}
    END{ if(!n){print "0\t0\t0\t0\t0"; exit}
         for(i=1;i<=n;i++)for(j=i+1;j<=n;j++)if(l[j]>l[i]){x=l[i];l[i]=l[j];l[j]=x}
         for(i=1;i<=n;i++){a+=l[i]; if(a*2>=t){n50=l[i];break}}
         printf "%d\t%d\t%d\t%d\t%d\n", n, t, m, n50, c }' "$1"
}

flow_step() {  # flow_step OUT STEP FILE...   appends  step reads bases N50 meanQ medianQ  to OUT/read_flow.tsv
  local out="$1" step="$2" r b n5 mq md; shift 2
  read -r r b n5 mq md < <("${ST[@]}" quick "$@")
  printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$step" "$r" "$b" "$n5" "$mq" "$md" >> "$out/read_flow.tsv"
  FLOW_LAST_READS="$r"
}

merge_reads() {  # merge_reads OUT.ext FILE...   (gz or plain, one format)
  local out="$1"; shift
  gzip -cdf -- "$@" > "$out"
}

run_qc() {  # run_qc OUT READS...
  local out="$1" asm="$1/assembly.fasta" qc="$1/qc" rc=0; shift
  mkdir -p "$qc"
  if [ "$GENOMISE_QUAST" = 1 ]; then
    if command -v quast.py >/dev/null 2>&1; then
      local q=(quast.py "$asm" -o "$qc/quast" -t "$FLYE_THREADS")
      [ -z "$QUAST_REFERENCE" ] || q+=(-r "$QUAST_REFERENCE")
      # shellcheck disable=SC2206
      [ -z "$QUAST_EXTRA" ] || q+=($QUAST_EXTRA)
      "${q[@]}" > "$qc/quast.log" 2>&1 || { warn "QUAST failed (see $qc/quast.log)"; rc=1; }
    else warn "quast.py not found - QUAST skipped (./install.sh --quast-path ... or --skip-quast)"; fi
  fi
  if [ "$GENOMISE_GFASTATS" = 1 ]; then
    if command -v gfastats >/dev/null 2>&1; then
      gfastats "$asm" > "$qc/gfastats.txt" 2> "$qc/gfastats.log" || { warn "gfastats failed (see $qc/gfastats.log)"; rc=1; }
    else warn "gfastats not found - skipped (--skip-gfastats to silence)"; fi
  fi
  if [ "$GENOMISE_INSPECTOR" = 1 ]; then
    if command -v inspector.py >/dev/null 2>&1; then
      local dt=nanopore; case "$FLYE_READ_TYPE" in pacbio-raw) dt=pacbio-raw;; pacbio-corr) dt=pacbio-corr;; pacbio-hifi) dt=pacbio-hifi;; esac
      local i=(inspector.py -c "$asm" -r "$@" -o "$qc/inspector" --datatype "$dt" -t "$FLYE_THREADS")
      # shellcheck disable=SC2206
      [ -z "$INSPECTOR_EXTRA" ] || i+=($INSPECTOR_EXTRA)
      "${i[@]}" > "$qc/inspector.log" 2>&1 || { warn "Inspector failed (see $qc/inspector.log)"; rc=1; }
    else warn "inspector.py not found - Inspector skipped (--skip-inspector to silence)"; fi
  fi
  if [ "$GENOMISE_BUSCO" = 1 ]; then
    local bpath="$PATH"; [ -z "${BUSCO_ENV_BIN:-}" ] || bpath="$BUSCO_ENV_BIN:$PATH"
    if PATH="$bpath" command -v busco >/dev/null 2>&1; then
      local b=(busco -i "$asm" -m genome -o busco --out_path "$qc" -c "$FLYE_THREADS" -f)
      if [ -n "$BUSCO_LINEAGE" ]; then b+=(-l "$BUSCO_LINEAGE"); else b+=(--auto-lineage); fi
      [ -z "$BUSCO_DOWNLOAD_PATH" ] || b+=(--download_path "$BUSCO_DOWNLOAD_PATH")
      # shellcheck disable=SC2206
      [ -z "$BUSCO_EXTRA" ] || b+=($BUSCO_EXTRA)
      PATH="$bpath" "${b[@]}" > "$qc/busco.log" 2>&1 || { warn "BUSCO failed (needs internet for the lineage dataset at first use; see $qc/busco.log)"; rc=1; }
    else warn "busco not found - BUSCO skipped (--skip-busco to silence)"; fi
  fi
  "${GT[@]}" qc-summary --dir "$qc" --out "$qc/qc_summary.tsv" >/dev/null || true
  return 0
}

# ---- organelles of one sample: bait -> assemble -> classify -> compare; sets ORG_EXCL_IDS ------------
organelle_assembly() {  # organelle_assembly OUT READS
  local out="$1" reads="$2" od="$1/organelles" n paf nb mito chlo oth ext
  ORG_EXCL_IDS=""; ORG_MITO_N=0; ORG_CHLO_N=0
  mkdir -p "$od"; cp -f "$ORG_REF_LIST" "$od/references_used.tsv"
  ext="${reads##*.}"
  [ "$ext" = fastq ] || ext=fasta
  log "[$S] organelles: baiting reads with minimap2 against $(grep -c '^>' "$ORG_REFS") reference genome(s)"
  minimap2 -x map-ont -t "$FLYE_THREADS" "$ORG_REFS" "$reads" > "$od/bait.paf" 2> "$od/minimap2_bait.log" || { warn "[$S] minimap2 (bait) failed - organelles skipped (see $od/minimap2_bait.log)"; return 0; }
  nb="$("${GT[@]}" bait-reads --paf "$od/bait.paf" --min-frac "$ORGANELLE_BAIT_MIN_FRAC" --min-aln "$ORGANELLE_BAIT_MIN_ALN" --out-ids "$od/bait_read_ids.txt" --out-types "$od/bait_reads.tsv")"
  if [ "$nb" -eq 0 ]; then warn "[$S] no reads matched the organelle references - no organelle assembly"; printf 'organelle reads\t0\n' > "$od/organelle_summary.tsv"; return 0; fi
  "${GT[@]}" extract-reads --in "$reads" --ids "$od/bait_read_ids.txt" --out "$od/organelle_reads.$ext" >/dev/null
  flow_step "$out" "organelle_bait_reads (subset, not removed yet)" "$od/organelle_reads.$ext"
  log "[$S] organelles: $nb bait reads -> Flye${ORGANELLE_FLYE_EXTRA:+ ($ORGANELLE_FLYE_EXTRA)}"
  local fo="$od/flye"
  if [ -s "$fo/assembly.fasta" ] && [ "$FORCE" != 1 ]; then log "[$S] organelle assembly already present"
  else
    rm -rf "$fo"
    build_cmd "$fo" 0 "$ORGANELLE_FLYE_EXTRA" "$od/organelle_reads.$ext"
    if ! "${CMD[@]}" > "$od/flye_organelles.log" 2>&1 || [ ! -s "$fo/assembly.fasta" ]; then
      warn "[$S] organelle assembly with Flye failed (too few reads? see $od/flye_organelles.log) - continuing with the nuclear assembly of all reads"
      printf 'organelle bait reads\t%s\norganelle assembly\tFAILED\n' "$nb" > "$od/organelle_summary.tsv"; return 0
    fi
  fi
  paf="$od/contigs_vs_references.paf"
  minimap2 -c -x asm20 -t "$FLYE_THREADS" "$ORG_REFS" "$fo/assembly.fasta" > "$paf" 2> "$od/minimap2_classify.log" || warn "[$S] minimap2 (contig classification) failed"
  read -r mito chlo oth < <("${GT[@]}" classify-contigs --paf "$paf" --assembly "$fo/assembly.fasta" --assembly-info "$fo/assembly_info.txt" --outdir "$od")
  ORG_MITO_N="$mito"; ORG_CHLO_N="$chlo"
  log "[$S] organelles: $mito mitochondrial, $chlo chloroplast/plastid contig(s), $oth other"
  [ "$chlo" -gt 0 ] || [ -z "$REF_CHLO$ORGANELLE_TAXON" ] || log "[$S] organelles: no plastid contig was assembled (no plastid reads, or no plastid reference for this taxon)"
  # compare with the references the user gave
  local t refvar fa
  for t in mito chlo; do
    refvar="$REF_MITO"; fa="$od/mitochondrion.fasta"
    if [ "$t" = chlo ]; then refvar="$REF_CHLO"; fa="$od/chloroplast.fasta"; fi
    [ -n "$refvar" ] || continue
    if [ ! -s "$fa" ]; then log "[$S] comparison with --ref-$t skipped: no $t contig was assembled"; continue; fi
    minimap2 -c -x asm20 -t "$FLYE_THREADS" "$refvar" "$fa" > "$od/compare_$t.paf" 2> "$od/minimap2_compare_$t.log" || true
    "${GT[@]}" compare --paf "$od/compare_$t.paf" --ref "$refvar" --asm "$fa" --out-tsv "$od/comparison_$t.tsv" --out-png "$od/comparison_$t.png" --title "$t assembly vs $(basename "$refvar")" >/dev/null || warn "[$S] comparison with --ref-$t failed"
    if [ "$GENOMISE_QUAST" = 1 ] && command -v quast.py >/dev/null 2>&1; then
      quast.py "$fa" -r "$refvar" -o "$od/quast_$t" -t "$FLYE_THREADS" --min-contig 0 > "$od/quast_$t.log" 2>&1 || warn "[$S] QUAST (organelle $t vs reference) failed"
    fi
  done
  # reads that belong to the organelle assembly: map ALL reads to the mito + plastid contigs
  if [ "$mito" -eq 0 ] && [ "$chlo" -eq 0 ]; then log "[$S] no organelle contig - no reads removed"; return 0; fi
  : > "$od/organelle_contigs_for_exclusion.fasta"
  [ ! -s "$od/mitochondrion.fasta" ] || cat "$od/mitochondrion.fasta" >> "$od/organelle_contigs_for_exclusion.fasta"
  [ ! -s "$od/chloroplast.fasta" ] || cat "$od/chloroplast.fasta" >> "$od/organelle_contigs_for_exclusion.fasta"
  minimap2 -c -x map-ont -t "$FLYE_THREADS" "$od/organelle_contigs_for_exclusion.fasta" "$reads" > "$od/reads_vs_organelles.paf" 2> "$od/minimap2_exclude.log" || { warn "[$S] minimap2 (read exclusion) failed - no reads removed"; return 0; }
  n="$("${GT[@]}" exclude-reads --paf "$od/reads_vs_organelles.paf" --min-frac "$ORGANELLE_EXCLUDE_MIN_FRAC" --min-ident "$ORGANELLE_EXCLUDE_MIN_IDENT" --out-ids "$od/excluded_read_ids.txt")"
  log "[$S] organelles: $n reads removed (>= $ORGANELLE_EXCLUDE_MIN_FRAC of the read aligned, identity >= $ORGANELLE_EXCLUDE_MIN_IDENT); partly matching reads (nuclear copies) stay"
  ORG_EXCL_IDS="$od/excluded_read_ids.txt"
  {
    printf 'item\tvalue\n'
    printf 'bait reads\t%s\n' "$nb"
    printf 'mitochondrial contigs\t%s\nchloroplast contigs\t%s\nother contigs\t%s\n' "$mito" "$chlo" "$oth"
    printf 'reads removed from the data set\t%s\n' "$n"
    [ -z "$ORG_REF_NOTE" ] || printf 'notes\t%s\n' "$ORG_REF_NOTE"
  } > "$od/organelle_summary.tsv"
}

# ---- contaminant FASTA (--contam-fasta): the index is made once, every sample is mapped to it ---------------
CONTAM_MMI=""
prepare_contam_index() {
  local d="$GENOMISE_DIR/contamination" want
  mkdir -p "$d"; CONTAM_MMI="$d/contaminants.mmi"
  want="$(readlink -f "$CONTAM_FASTA")|$(stat -c '%s|%Y' "$CONTAM_FASTA")"
  if [ -s "$CONTAM_MMI" ] && [ "$(cat "$CONTAM_MMI.source" 2>/dev/null || true)" = "$want" ] && [ "$FORCE" != 1 ]; then
    log "  contaminants: minimap2 index of $(basename "$CONTAM_FASTA") already present - keeping"
  else
    log "  contaminants: minimap2 -x map-ont -d contaminants.mmi $(basename "$CONTAM_FASTA")"
    minimap2 -x map-ont -t "$FLYE_THREADS" -d "$CONTAM_MMI.part" "$CONTAM_FASTA" 2> "$d/minimap2_index.log" \
      || die "minimap2 could not index $CONTAM_FASTA (see $d/minimap2_index.log)"
    mv -f "$CONTAM_MMI.part" "$CONTAM_MMI"; printf '%s' "$want" > "$CONTAM_MMI.source"
  fi
}

# remove_contam_fasta SAMPLE OUT READS_IN READS_OUT
#   -> sets CF_N (reads removed). READS_OUT is written only when CF_N > 0. Returns 1 when minimap2 / seqkit fail.
remove_contam_fasta() {
  local S="$1" out="$2" in="$3" res="$4" cd hits ids m ext
  cd="$out/contamination"; hits="$cd/hits.paf"; ids="$cd/contaminant_read_ids.txt"; ext="${in##*.}"
  mkdir -p "$cd"; CF_N=0
  m=(minimap2 -x map-ont -t "$FLYE_THREADS" --secondary=no)
  awk -v x="$CONTAM_MIN_IDENTITY" 'BEGIN{exit !(x>0)}' && m+=(-c)          # matches / alignment length is only exact with base-level alignments (-c)
  log "[$S] contaminants: ${m[*]} contaminants.mmi <reads> > hits.paf"
  "${m[@]}" "$CONTAM_MMI" "$in" > "$hits" 2> "$cd/minimap2.log" || { warn "[$S] minimap2 failed (see $cd/minimap2.log)"; return 1; }
  : > "$ids"; printf 'contaminant_sequence\treads\n' > "$cd/contaminant_summary.tsv"
  # PAF: 1 read, 2 read length, 3-4 aligned part of the read, 6 contaminant sequence, 10 matches, 11 alignment length, 12 MAPQ
  awk -v q="$CONTAM_MIN_MAPQ" -v id="$CONTAM_MIN_IDENTITY" -v f="$CONTAM_MIN_FRACTION" -v ids="$ids" -v tab="$cd/contaminant_summary.tsv" '
    $12>=q && ($11>0 ? $10/$11 : 0)>=id { a[$1]+=($4-$3); L[$1]=$2; if (($4-$3)>b[$1]) { b[$1]=$4-$3; t[$1]=$6 } }
    END { for (r in a) if (a[r]/L[r]>=f) { print r >> ids; n[t[r]]++ }
          for (x in n) print x "\t" n[x] >> tab }' "$hits"
  sort -u -o "$ids" "$ids"
  CF_N="$(wc -l < "$ids" | tr -d ' ')"
  [ "$CF_N" -gt 0 ] || { log "[$S] contaminants: no read matches the contaminant FASTA"; return 0; }
  if [ "$KEEP_CONTAM_READS" = 1 ]; then
    seqkit grep -f "$ids" "$in" | gzip > "$cd/contaminant_reads.$ext.gz" || { warn "[$S] seqkit failed while saving the contaminant reads"; return 1; }
  fi
  seqkit grep -v -f "$ids" "$in" > "$res.part" 2> "$cd/seqkit.log" && mv -f "$res.part" "$res" || { warn "[$S] seqkit grep failed (see $cd/seqkit.log)"; rm -f "$res.part"; return 1; }
}

# remove_contam_taxa SAMPLE OUT READS_IN READS_OUT
#   blastn of ALL reads -> MEGAN (blast2rma) -> read -> taxon (rma2info -r2c) -> reads under the contaminant taxa are removed
#   -> sets CT_N. Returns 1 when a step fails.
remove_contam_taxa() {
  local S="$1" out="$2" in="$3" res="$4" cd rma r2c ids
  cd="$out/contamination/taxa"; ids="$cd/contaminant_read_ids.txt"; r2c="$cd/read_to_taxon.tsv"
  mkdir -p "$cd"; CT_N=0
  log "[$S] contaminant taxa: blastn of all reads against $(basename "$BLAST_DB") (this is the slow part), then MEGAN"
  if ! { ( export BLAST_IN="$in" BLAST_DIR="$cd/blast" BEST_Q_PERCENT=100 LONGEST_PERCENT=100 RANDOM_PERCENT=100; bash "$LIBDIR/blast.sh" ) 2>&1 | tee -a "$cd/blast.log"; }; then
    warn "[$S] blastn failed (see $cd/blast.log; finished files are kept, rerun to resume)"; return 1
  fi
  if ! { ( export XML_DIR="$cd/blast" FASTA_DIR="$cd/blast/fasta" MEGAN_OUT="$cd/megan" NO_SUBDIRS=1 MEGAN_SUMMARY=0; bash "$LIBDIR/MEGANise.sh" ) 2>&1 | tee -a "$cd/megan.log"; }; then
    warn "[$S] MEGAN (blast2rma) failed (see $cd/megan.log)"; return 1
  fi
  rma="$(ls -1 "$cd"/megan/*.rma6 2>/dev/null | head -1 || true)"
  [ -n "$rma" ] || { warn "[$S] no .rma6 file was made (see $cd/megan.log)"; return 1; }
  "$MEGAN_DIR/tools/rma2info" -i "$rma" -o "$r2c" -r2c Taxonomy > "$cd/rma2info.log" 2>&1 || { warn "[$S] rma2info failed (see $cd/rma2info.log)"; return 1; }
  [ -s "$r2c" ] || { warn "[$S] rma2info gave no read assignments (see $cd/rma2info.log)"; return 1; }
  CT_N="$("${GT[@]}" megan-filter --r2c "$r2c" --taxa "$CONTAM_TAXA" ${CONTAM_TAXDUMP:+--taxdump "$CONTAM_TAXDUMP"} --out-ids "$ids" --stats "$cd/contaminant_taxa.tsv")" \
    || { warn "[$S] could not decide which reads belong to the contaminant taxa"; return 1; }
  [ "$CT_N" -gt 0 ] || { log "[$S] contaminant taxa: no read was assigned to them"; return 0; }
  "${GT[@]}" extract-reads --in "$in" --ids "$ids" --out "$res" --invert >/dev/null || { warn "[$S] removing the reads failed"; return 1; }
}

if [ -n "$CONTAM_FASTA" ]; then prepare_contam_index; fi

failed=0
for S in "${SAMPLES[@]}"; do
  out="$GENOMISE_DIR/$S"
  mapfile -t fl <<<"${FILES_OF[$S]}"
  mkdir -p "$out"
  r_in="-"; r_cf=0; r_ct=0; r_org=0; r_used="-"; mito_n=0; chlo_n=0
  if [ -s "$out/assembly.fasta" ] && [ "$FORCE" != 1 ] && [ -s "$out/read_flow.tsv" ]; then
    log "[$S] assembly already present - skipping"; status=skipped_existing
  else
    [ "$FORCE" != 1 ] || rm -rf "$out"
    mkdir -p "$out"
    printf 'step\treads\tbases\tN50\tmean_read_Q\tmedian_read_Q\n' > "$out/read_flow.tsv"
    # -- the reads of this sample as one file (only when a step has to change the reads) --
    cur=("${fl[@]}")
    flow_step "$out" "input to GENOMise" "${cur[@]}"
    r_in="$FLOW_LAST_READS"
    need_work=0
    { [ -n "$CONTAM_FASTA" ] || [ -n "$CONTAM_TAXA" ] || [ "$ASSEMBLE_ORGANELLES" = 1 ]; } && need_work=1
    if [ "$need_work" = 1 ]; then
      first="$(gzip -cdf -- "${cur[0]}" 2>/dev/null | head -c1 || true)"
      ext=fastq; [ "$first" = ">" ] && ext=fasta
      merge_reads "$out/reads.all.$ext" "${cur[@]}"
      cur=("$out/reads.all.$ext")
    fi
    # -- 0a. contaminant FASTA (minimap2): remove reads that map to the contaminant genomes --
    if [ -n "$CONTAM_FASTA" ]; then
      if remove_contam_fasta "$S" "$out" "${cur[0]}" "$out/reads.nocontam.$ext"; then
        if [ "$CF_N" -gt 0 ]; then rm -f "${cur[0]}"; cur=("$out/reads.nocontam.$ext"); fi
        cf_before="$FLOW_LAST_READS"
        flow_step "$out" "after removal of contaminant reads (--contam-fasta)" "${cur[0]}"
        [ "$FLOW_LAST_READS" = "$((cf_before - CF_N))" ] || warn "[$S] contaminants (fasta): $CF_N read IDs were listed but $((cf_before - FLOW_LAST_READS)) reads were removed - check $out/contamination/"
        r_cf="$CF_N"; log "[$S] contaminants (fasta): $r_cf reads removed, $FLOW_LAST_READS kept"
      else
        printf '%s\tFAILED\t%d\t%s\t-\t-\t-\t-\t-\t-\t-\t-\t-\t-\t-\n' "$S" "${#fl[@]}" "$r_in" >> "$SUMMARY.tmp"; failed=1; continue
      fi
    fi
    # -- 0b. contaminant taxa (blastn + MEGAN): remove reads assigned to the taxa or below --
    if [ -n "$CONTAM_TAXA" ]; then
      if remove_contam_taxa "$S" "$out" "${cur[0]}" "$out/reads.notaxa.$ext"; then
        if [ "$CT_N" -gt 0 ]; then rm -f "${cur[0]}"; cur=("$out/reads.notaxa.$ext"); fi
        ct_before="$FLOW_LAST_READS"
        flow_step "$out" "after removal of contaminant reads (--contam-taxa)" "${cur[0]}"
        [ "$FLOW_LAST_READS" = "$((ct_before - CT_N))" ] || warn "[$S] contaminants (taxa): $CT_N reads were to be removed but $((ct_before - FLOW_LAST_READS)) were - check $out/contamination/taxa/"
        r_ct="$CT_N"; log "[$S] contaminants (taxa): $r_ct reads removed, $FLOW_LAST_READS kept"
      else
        printf '%s\tFAILED\t%d\t%s\t-\t-\t-\t-\t-\t-\t-\t-\t-\t-\t-\n' "$S" "${#fl[@]}" "$r_in" >> "$SUMMARY.tmp"; failed=1; continue
      fi
    fi
    # -- 1. organelles first --
    if [ "$ASSEMBLE_ORGANELLES" = 1 ]; then
      if [ -n "$ORG_REFS" ]; then
        before="$FLOW_LAST_READS"
        organelle_assembly "$out" "${cur[0]}"
        mito_n="$ORG_MITO_N"; chlo_n="$ORG_CHLO_N"
        if [ -n "$ORG_EXCL_IDS" ] && [ -s "$ORG_EXCL_IDS" ]; then
          "${GT[@]}" extract-reads --in "${cur[0]}" --ids "$ORG_EXCL_IDS" --out "$out/reads.nonorg.$ext" --invert >/dev/null
          rm -f "${cur[0]}"; cur=("$out/reads.nonorg.$ext")
          flow_step "$out" "after removal of organelle reads" "${cur[0]}"
          r_org=$((before - FLOW_LAST_READS))
        fi
      else
        warn "[$S] no organelle references - organelle assembly skipped"
      fi
    fi
    # -- 3. the genome assembly --
    if [ "$need_work" = 1 ]; then
      [ -s "${cur[0]}" ] || { warn "[$S] no reads left for the assembly"; status=FAILED; failed=1; printf '%s\t%s\t%d\t%s\t%s\t%s\t%s\t0\t-\t-\t-\t-\t-\t%s\t%s\n' "$S" "$status" "${#fl[@]}" "$r_in" "$r_cf" "$r_ct" "$r_org" "$mito_n" "$chlo_n" >> "$SUMMARY.tmp"; continue; }
      gzip -f "${cur[0]}"; mv -f "${cur[0]}.gz" "$out/reads_used_for_assembly.$ext.gz"; cur=("$out/reads_used_for_assembly.$ext.gz")
    fi
    flow_step "$out" "reads used for the assembly" "${cur[@]}"
    r_used="$FLOW_LAST_READS"
    extra=(); [ -s "$out/params.json" ] && { extra=(--resume); log "[$S] unfinished Flye run found - resuming it"; }
    log "[$S] $r_used reads from ${#fl[@]} input file(s); running Flye"
    build_cmd "$out" "$FLYE_META" "$FLYE_EXTRA" "${cur[@]}"; CMD+=("${extra[@]+"${extra[@]}"}")
    if "${CMD[@]}" && [ -s "$out/assembly.fasta" ]; then
      status=ok
      # coverage of the reads that were used (for the report)
      run_qc "$out" "${cur[@]}"
    else
      warn "[$S] Flye failed (too few / too short reads? see $out/flye.log) - continuing with the next sample"; status=FAILED; failed=1
    fi
    # organelle contig counts if the step ran (kept for the summary)
    if [ -s "$out/organelles/organelle_contigs.tsv" ]; then
      mito_n="$(awk -F'\t' 'NR>1&&$2=="mito"{n++} END{print n+0}' "$out/organelles/organelle_contigs.tsv")"
      chlo_n="$(awk -F'\t' 'NR>1&&$2=="chlo"{n++} END{print n+0}' "$out/organelles/organelle_contigs.tsv")"
    fi
  fi
  if [ -s "$out/read_flow.tsv" ]; then
    r_in="$(awk -F'\t' 'NR==2{print $2}' "$out/read_flow.tsv")"
    r_used="$(awk -F'\t' '$1=="reads used for the assembly"{print $2}' "$out/read_flow.tsv")"; r_used="${r_used:--}"
    # reads removed by a step = reads before it - reads after it (the row above, ignoring the organelle bait rows)
    rf() { awk -F'\t' -v pat="$1" 'NR>1 { if ($1 ~ pat) print p-$2; if ($1 !~ /organelle_bait/) p=$2 }' "$out/read_flow.tsv"; }
    r_cf="$(rf 'contam-fasta')"; r_cf="${r_cf:-0}"
    r_ct="$(rf 'contam-taxa')"; r_ct="${r_ct:-0}"
    r_org="$(rf 'after removal of organelle reads')"; r_org="${r_org:-0}"
  fi
  if [ -s "$out/organelles/organelle_contigs.tsv" ]; then
    mito_n="$(awk -F'\t' 'NR>1&&$2=="mito"{n++} END{print n+0}' "$out/organelles/organelle_contigs.tsv")"
    chlo_n="$(awk -F'\t' 'NR>1&&$2=="chlo"{n++} END{print n+0}' "$out/organelles/organelle_contigs.tsv")"
  fi
  if [ -s "$out/assembly_info.txt" ]; then st="$(stats_of "$out/assembly_info.txt")"; else st=$'-\t-\t-\t-\t-'; fi
  printf '%s\t%s\t%d\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$S" "$status" "${#fl[@]}" "$r_in" "$r_cf" "$r_ct" "$r_org" "$r_used" "$st" "$mito_n" "$chlo_n" >> "$SUMMARY.tmp"
  [ "$status" = FAILED ] || log "[$S] $status: $(printf '%s' "$st" | awk -F'\t' '{printf "%s contigs, %s bp, N50 %s, %s circular", $1,$2,$4,$5}')"
done
mv "$SUMMARY.tmp" "$SUMMARY"
log "GENOMise done: $SUMMARY"
[ "$failed" = 0 ] || die "GENOMise failed for at least one sample (see above); the others were assembled"
