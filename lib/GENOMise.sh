#!/usr/bin/env bash
# MODULE GENOMise - genome assembly from long reads
#
#   [--exclude-bacteria / --exclude-archaea]   kraken2 on all reads, reads classified under Bacteria / Archaea are removed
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
#                          /kraken/                kraken2 output, report, removed read IDs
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
{ [ "$EXCLUDE_BACTERIA" = 1 ] || [ "$EXCLUDE_ARCHAEA" = 1 ]; } && log "  kraken2    : remove reads classified as$([ "$EXCLUDE_BACTERIA" = 1 ] && echo ' Bacteria')$([ "$EXCLUDE_ARCHAEA" = 1 ] && echo ' Archaea') (database: $KRAKEN_DB)"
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
    if [ "$EXCLUDE_BACTERIA" = 1 ] || [ "$EXCLUDE_ARCHAEA" = 1 ]; then log "(dry run) [$s] kraken2 --db $KRAKEN_DB ... ; remove reads classified under$([ "$EXCLUDE_BACTERIA" = 1 ] && echo ' Bacteria')$([ "$EXCLUDE_ARCHAEA" = 1 ] && echo ' Archaea')"; fi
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
if [ "$EXCLUDE_BACTERIA" = 1 ] || [ "$EXCLUDE_ARCHAEA" = 1 ]; then
  need_tool kraken2
  [ -d "$KRAKEN_DB" ] || die "kraken2 database not found: $KRAKEN_DB"
  KRAKEN_NODES="$(kraken_nodes "$KRAKEN_DB")"
  [ -n "$KRAKEN_NODES" ] || die "nodes.dmp not found in $KRAKEN_DB (neither taxonomy/nodes.dmp nor nodes.dmp) - it is needed to find everything below Bacteria. Add it: kraken2-build --download-taxonomy --db $KRAKEN_DB   (see the README, section Kraken2 database)"
fi
[ "$ASSEMBLE_ORGANELLES" != 1 ] || need_tool minimap2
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
printf 'sample\tstatus\tinput_files\treads_input\treads_removed_bacteria_archaea\treads_removed_organelle\treads_used_for_assembly\tcontigs\ttotal_length\tlargest_contig\tN50\tcircular_contigs\tmito_contigs\tchloroplast_contigs\n' > "$SUMMARY.tmp"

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

failed=0
for S in "${SAMPLES[@]}"; do
  out="$GENOMISE_DIR/$S"
  mapfile -t fl <<<"${FILES_OF[$S]}"
  mkdir -p "$out"
  r_in="-"; r_bact=0; r_org=0; r_used="-"; mito_n=0; chlo_n=0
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
    { [ "$EXCLUDE_BACTERIA" = 1 ] || [ "$EXCLUDE_ARCHAEA" = 1 ] || [ "$ASSEMBLE_ORGANELLES" = 1 ]; } && need_work=1
    if [ "$need_work" = 1 ]; then
      first="$(gzip -cdf -- "${cur[0]}" 2>/dev/null | head -c1 || true)"
      ext=fastq; [ "$first" = ">" ] && ext=fasta
      merge_reads "$out/reads.all.$ext" "${cur[@]}"
      cur=("$out/reads.all.$ext")
    fi
    # -- 1. kraken2: remove bacteria / archaea --
    if [ "$EXCLUDE_BACTERIA" = 1 ] || [ "$EXCLUDE_ARCHAEA" = 1 ]; then
      kd="$out/kraken"; mkdir -p "$kd"
      taxa=""; [ "$EXCLUDE_BACTERIA" != 1 ] || taxa="2"; [ "$EXCLUDE_ARCHAEA" != 1 ] || taxa="${taxa:+$taxa,}2157"
      log "[$S] kraken2: classifying ${r_in} reads"
      k=(kraken2 --db "$KRAKEN_DB" --threads "$FLYE_THREADS" --output "$kd/kraken2_output.txt" --report "$kd/kraken2_report.txt")
      # shellcheck disable=SC2206
      [ -z "$KRAKEN_EXTRA" ] || k+=($KRAKEN_EXTRA)
      if "${k[@]}" "${cur[0]}" > "$kd/kraken2.log" 2>&1; then
        "${GT[@]}" kraken-filter --kraken "$kd/kraken2_output.txt" --nodes "$KRAKEN_NODES" --taxa "$taxa" \
          --in "${cur[0]}" --out "$out/reads.nobact.$ext" --removed "$kd/removed_read_ids.txt" --stats "$kd/removed_summary.tsv" >/dev/null
        rm -f "${cur[0]}"; cur=("$out/reads.nobact.$ext")
        flow_step "$out" "after removal of Bacteria/Archaea (kraken2)" "${cur[0]}"
        r_bact=$((r_in - FLOW_LAST_READS))
        log "[$S] kraken2: $r_bact reads removed, $FLOW_LAST_READS kept"
      else
        warn "[$S] kraken2 failed (see $kd/kraken2.log) - the sample is skipped"
        printf '%s\tFAILED\t%d\t%s\t-\t-\t-\t-\t-\t-\t-\t-\t-\t-\n' "$S" "${#fl[@]}" "$r_in" >> "$SUMMARY.tmp"; failed=1; continue
      fi
    fi
    # -- 2. organelles first --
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
      [ -s "${cur[0]}" ] || { warn "[$S] no reads left for the assembly"; status=FAILED; failed=1; printf '%s\t%s\t%d\t%s\t%s\t%s\t0\t-\t-\t-\t-\t-\t%s\t%s\n' "$S" "$status" "${#fl[@]}" "$r_in" "$r_bact" "$r_org" "$mito_n" "$chlo_n" >> "$SUMMARY.tmp"; continue; }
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
    r_bact="$(awk -F'\t' -v i="$r_in" '/after removal of Bacteria/{print i-$2}' "$out/read_flow.tsv")"; r_bact="${r_bact:-0}"
    r_org="$(awk -F'\t' '/after removal of organelle reads/{print p-$2} {if($0 !~ /organelle_bait/) p=$2}' "$out/read_flow.tsv")"; r_org="${r_org:-0}"
  fi
  if [ -s "$out/organelles/organelle_contigs.tsv" ]; then
    mito_n="$(awk -F'\t' 'NR>1&&$2=="mito"{n++} END{print n+0}' "$out/organelles/organelle_contigs.tsv")"
    chlo_n="$(awk -F'\t' 'NR>1&&$2=="chlo"{n++} END{print n+0}' "$out/organelles/organelle_contigs.tsv")"
  fi
  if [ -s "$out/assembly_info.txt" ]; then st="$(stats_of "$out/assembly_info.txt")"; else st=$'-\t-\t-\t-\t-'; fi
  printf '%s\t%s\t%d\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$S" "$status" "${#fl[@]}" "$r_in" "$r_bact" "$r_org" "$r_used" "$st" "$mito_n" "$chlo_n" >> "$SUMMARY.tmp"
  [ "$status" = FAILED ] || log "[$S] $status: $(printf '%s' "$st" | awk -F'\t' '{printf "%s contigs, %s bp, N50 %s, %s circular", $1,$2,$4,$5}')"
done
mv "$SUMMARY.tmp" "$SUMMARY"
log "GENOMise done: $SUMMARY"
[ "$failed" = 0 ] || die "GENOMise failed for at least one sample (see above); the others were assembled"
