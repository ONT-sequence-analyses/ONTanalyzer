#!/usr/bin/env bash
# MODULE TrEase - BLAST the reads, fetch their best database hit, align everything and build a tree
#
# in : PHY_IN    a FASTA/FASTQ file, or a folder of them (every file = one analysis)
#      BLAST_DB  BLAST database (NT or any other nucleotide database)
#      reads used: all by default, or ONE subset: BEST_Q_PERCENT (FASTQ only) | LONGEST_PERCENT | RANDOM_PERCENT
# out: $PHY_DIR/<sample>/
#        queries.fasta            the reads that were used
#        blast_hits.tsv           blastn table (outfmt 6)
#        best_hits.tsv            best hit per query = highest bitscore, with the subject region to extract
#        hits_table.tsv           query -> hit table (strand, positions, extracted range, title ...)
#        intermediate_dataset.fasta   ALL queries + all extracted hit sequences (oriented like their query)
#        nonredundant.fasta       identical and contained sequences removed (cd-hit-est -c 1.0, both strands)
#        dedup_clusters.tsv       which sequences were merged into which representative
#        aligned.fasta            MAFFT alignment of nonredundant.fasta
#        aligned_clean.fasta      the MSA cropped to the first query sequence (columns outside its start/end removed), then without
#                                 sequences that have more than PHY_MAX_GAP_PERCENT (80) % gaps  -> the tree is built from this
#        cleaning_report.tsv      columns / nucleotides cropped at each end, number of sequences dropped;  dropped_sequences.tsv lists them
#        trees/<method>/          one folder per method (fastme, raxml-ng, mrbayes): tree.nwk (original read names; supports exactly as the
#                                 program gave them: FastME / RAxML-NG bootstrap in percent, MrBayes posterior probability 0-1), tree.png/svg,
#                                 raw/ = the files the program wrote (MrBayes: convergence.tsv with the average standard deviation of split frequencies)
#        trees/merged_support/    only with > 1 method (and without --no-merge-support): tree_merged_support.nwk/png/svg = topology and branch lengths of
#                                 the FIRST tree with the supports of all methods as percent, in option order: 100/087/034
#                                 (XXX = clade not in that method's tree, --- = clade present without value);  merged_support.tsv
#        tree.nwk, tree.png, tree.svg   copy of the tree of the first method
#        aligned.phy, phylip_names.tsv  what the programs read: PHYLIP with short names (s000001 ...) and the short -> original name table
#      $PHY_DIR/TrEase_summary.tsv
# Hit region: whole query projected onto the subject (aligned part + unaligned query ends) plus PHY_FLANK_PERCENT %
# of the query length on each side, clipped to the subject; fetched with blastdbcmd and reverse-complemented when the
# hit is on the minus strand.   Query 10-30 of 30 on subject 203-223, 5 %  ->  192-224.
set -euo pipefail
# shellcheck disable=SC1091
. "$(dirname "${BASH_SOURCE[0]}")/common.sh"
set_defaults

: "${PHY_IN:?PHY_IN is not set}"
: "${PHY_DIR:?PHY_DIR is not set}"
validate_subset
PY=(python3 -I)
TREE_METHODS=(); IFS=',' read -ra TREE_METHODS <<< "${PHY_TREE_METHODS// /}"

log "TREASE: blastn -> best hit -> extract -> dedupe -> MAFFT -> crop/clean MSA -> tree(s): ${PHY_TREE_METHODS}"
log "  reads from : $PHY_IN"
log "  reads used : $(subset_label)"
log "  output     : $PHY_DIR"
log "  database   : ${BLAST_DB:-<not set>} | flank ${PHY_FLANK_PERCENT} % of the query length on each side | blast threads $BLAST_THREADS, other tools $THREADS"

shopt -s nullglob
is_reads() { case "$1" in *.fasta|*.fa|*.fna|*.fastq|*.fq|*.fastq.gz|*.fq.gz|*.fasta.gz|*.fa.gz) return 0;; esac; return 1; }
inputs=()
if [ -d "$PHY_IN" ]; then
  for f in "$PHY_IN"/*; do [ -f "$f" ] && is_reads "$f" && inputs+=("$f"); done
elif [ -f "$PHY_IN" ]; then inputs=( "$PHY_IN" ); fi

sample_of() {
  local b; b="$(basename "$1")"
  b="${b%.gz}"; b="${b%.fasta}"; b="${b%.fa}"; b="${b%.fna}"; b="${b%.fastq}"; b="${b%.fq}"; b="${b%.clean}"
  fasta_name_of "$(label_of "$b")"
}

if is_dry; then
  log "(dry run) ${#inputs[@]} file(s) present now:"
  for f in "${inputs[@]}"; do log "  $(basename "$f") -> $PHY_DIR/$(sample_of "$f")/"; done
  log "  per file: blastn -outfmt 6 (max_hsps 1) | best bitscore per query | blastdbcmd -entry_batch | cd-hit-est -c 1.0 | mafft --auto --adjustdirection | crop MSA to the first query + drop sequences with > $PHY_MAX_GAP_PERCENT % gaps | tree(s): $PHY_TREE_METHODS$([ "$PHY_MERGE_SUPPORT" = 1 ] && [[ "$PHY_TREE_METHODS" == *,* ]] && echo " + merged support values on the topology of the first") | draw tree(s)"
  exit 0
fi

[ ${#inputs[@]} -gt 0 ] || die "no FASTA/FASTQ files in $PHY_IN - run 'ONTanalyzer cleanreads' first, or give -i <folder or file>"
[ -n "$BLAST_DB" ] || die "BLAST_DB is not set - use --blast-db /path/to/nt (or BLAST_DB in the config file)"
for t in blastn blastdbcmd cd-hit-est mafft python3; do need_tool "$t"; done
for t in "${TREE_METHODS[@]}"; do
  case "$t" in fastme) need_tool fastme;; raxml-ng) need_tool raxml-ng;; mrbayes) need_tool mb;; *) die "unknown tree method '$t' (fastme, raxml-ng, mrbayes)";; esac
done
python3 -c 'import matplotlib' 2>/dev/null || die "python3 matplotlib is missing (needed for the tree picture): conda install -c conda-forge matplotlib"
mkdir -p "$PHY_DIR"

SUMMARY="$PHY_DIR/TrEase_summary.tsv"; : > "$SUMMARY.tmp"
printf 'sample\tqueries\tqueries_with_hit\tunique_hit_sequences\tintermediate_sequences\tnonredundant_sequences\talignment_length\tcropped_left\tcropped_right\tsequences_dropped\treads_dropped\tsequences_in_tree\ttree\ttree_methods\tmerged_support\n' > "$SUMMARY.tmp"
done_file() { [ -s "$1" ] && [ "$FORCE" != 1 ]; }
failed=()

[ ${#TREE_METHODS[@]} -gt 0 ] || TREE_METHODS=(fastme)
method_title() { case "$1" in fastme) echo FastME;; raxml-ng) echo RAxML-NG;; mrbayes) echo MrBayes;; *) echo "$1";; esac; }
tree_done() { [ -s "$1/tree.nwk" ] && [ -s "$1/tree.png" ] && [ "$FORCE" != 1 ] && [ "$1/tree.nwk" -nt "$2" ]; }

# one tree per method in $d/trees/<method>/ : tree.nwk (original read names), tree.png/svg, raw/ = the files the program wrote
build_tree() {  # build_tree METHOD SAMPLE DIR   (0 = tree written)
  local m="$1" s="$2" d="$3" md="$3/trees/$1"
  mkdir -p "$md/raw"
  if tree_done "$md" "$d/aligned_clean.fasta"; then log "[$s] $m tree already present"; return 0; fi
  case "$m" in
    fastme)   tree_fastme "$s" "$d" "$md";;
    raxml-ng) tree_raxml "$s" "$d" "$md";;
    mrbayes)  tree_mrbayes "$s" "$d" "$md";;
  esac
}

tree_fastme() {
  local s="$1" d="$2" md="$3" bsarg=() nfix smode snum smax raw="$3/raw"
  log "[$s] FastME tree"
  # FastME on the DNA alignment: -d$PHY_FASTME_MODEL is REQUIRED (without it FastME takes the file for a distance matrix);
  # bootstrap: -b <replicates> (0 = none), seed -z so that a rerun gives the same supports; short names (s000001 ...) from aligned.phy
  if [ "$PHY_BOOTSTRAP" -gt 0 ] 2>/dev/null; then bsarg=( -b "$PHY_BOOTSTRAP" -z "$PHY_FASTME_SEED" ); log "[$s] FastME: model -d$PHY_FASTME_MODEL, $PHY_BOOTSTRAP bootstrap replicates"; fi
  # shellcheck disable=SC2086
  fastme -i "$d/aligned.phy" -o "$raw/fastme_tree.nwk" -d"$PHY_FASTME_MODEL" "${bsarg[@]+"${bsarg[@]}"}" -T "$THREADS" $PHY_FASTME_EXTRA >"$raw/fastme.log" 2>&1 \
    || { log "[$s] fastme with -T $THREADS failed, trying a single thread"
         fastme -i "$d/aligned.phy" -o "$raw/fastme_tree.nwk" -d"$PHY_FASTME_MODEL" "${bsarg[@]+"${bsarg[@]}"}" $PHY_FASTME_EXTRA >"$raw/fastme.log" 2>&1 \
           || { tail -8 "$raw/fastme.log" >&2; warn "[$s] fastme failed (input: $d/aligned.phy, names: $d/phylip_names.tsv)"; return 1; }; }
  [ -s "$raw/fastme_tree.nwk" ] || { tail -8 "$raw/fastme.log" >&2; warn "[$s] fastme wrote no tree"; return 1; }
  # negative branch lengths and 0.000000 -> 0.000001
  nfix=$("${PY[@]}" "$LIB/phy_tools.py" fix-lengths --in "$raw/fastme_tree.nwk" --out "$md/.tree.fixed")
  [ "$nfix" = 0 ] || log "[$s] $nfix branch length(s) <= 0 set to 0.000001"
  # bootstrap counts -> percent
  if [ "$PHY_BOOTSTRAP" -gt 0 ] 2>/dev/null; then
    read -r smode snum smax < <("${PY[@]}" "$LIB/phy_tools.py" supports --in "$md/.tree.fixed" --out "$md/.tree.sup" --replicates "$PHY_BOOTSTRAP") \
      || { warn "[$s] could not convert the bootstrap values"; return 1; }
    case "$smode" in
      converted) log "[$s] bootstrap: $snum inner-node values converted from counts (of $PHY_BOOTSTRAP) to percent"; mv "$md/.tree.sup" "$md/.tree.fixed";;
      kept)      warn "[$s] bootstrap values are at most $smax with $PHY_BOOTSTRAP replicates - they look like percentages already, left unchanged"; mv "$md/.tree.sup" "$md/.tree.fixed";;
      *)         warn "[$s] no bootstrap values found in the FastME tree (see $raw/fastme.log)"; rm -f "$md/.tree.sup";;
    esac
  fi
  "${PY[@]}" "$LIB/phy_tools.py" restore --in "$md/.tree.fixed" --out "$md/tree.nwk" --map "$d/phylip_names.tsv"
  "${PY[@]}" "$LIB/draw_tree.py" "$md/tree.nwk" "$md/tree" --title "$s - FastME tree (Q_ = reads, H_ = database hits)" --xlabel "substitutions / site (FastME, -d$PHY_FASTME_MODEL)" >/dev/null
  rm -f "$md/.tree.fixed" "$d/aligned_fastme_stat.txt" "$d/aligned.phy_fastme_stat.txt"
}

tree_raxml() {
  local s="$1" d="$2" md="$3" raw="$3/raw" nb="${RAXML_BOOTSTRAP:-$PHY_BOOTSTRAP}" mode sup thr
  [[ "$nb" =~ ^[0-9]+$ ]] || nb="$PHY_BOOTSTRAP"
  if [ "$nb" -gt 0 ]; then mode=(--all --bs-trees "$nb"); sup="$raw/raxml.raxml.support"; else mode=(--search); sup="$raw/raxml.raxml.bestTree"; fi
  log "[$s] RAxML-NG tree: model $RAXML_MODEL, $( [ "$nb" -gt 0 ] && echo "$nb bootstrap replicates" || echo 'no bootstrap')"
  for thr in "$THREADS" 1; do
    # shellcheck disable=SC2086
    if raxml-ng "${mode[@]}" --msa "$d/aligned.phy" --model "$RAXML_MODEL" --prefix "$raw/raxml" --seed "$RAXML_SEED" --threads "$thr" --redo $RAXML_EXTRA >"$raw/raxml-ng.log" 2>&1 && [ -s "$sup" ]; then break; fi
    if [ "$thr" = 1 ]; then tail -8 "$raw/raxml-ng.log" >&2; warn "[$s] raxml-ng failed (see $raw/raxml-ng.log)"; return 1; fi
    log "[$s] raxml-ng with --threads $thr failed, trying a single thread"
  done
  "${PY[@]}" "$LIB/phy_tools.py" restore --in "$sup" --out "$md/tree.nwk" --map "$d/phylip_names.tsv"
  "${PY[@]}" "$LIB/draw_tree.py" "$md/tree.nwk" "$md/tree" --title "$s - RAxML-NG tree, $RAXML_MODEL (Q_ = reads, H_ = database hits)" --xlabel "substitutions / site (RAxML-NG)" >/dev/null
}

tree_mrbayes() {
  local s="$1" d="$2" md="$3" raw="$3/raw" asd npp
  log "[$s] MrBayes tree: GTR (nst=$MRBAYES_NST, rates=$MRBAYES_RATES), $MRBAYES_NGEN generations, burn-in $MRBAYES_BURNIN, $MRBAYES_NRUNS runs x $MRBAYES_NCHAINS chains"
  "${PY[@]}" "$LIB/tree_tools.py" to-nexus --in "$d/aligned_clean.fasta" --map "$d/phylip_names.tsv" --out "$raw/mrbayes.nex" \
      --ngen "$MRBAYES_NGEN" --burnin "$MRBAYES_BURNIN" --nruns "$MRBAYES_NRUNS" --nchains "$MRBAYES_NCHAINS" \
      --samplefreq "$MRBAYES_SAMPLEFREQ" --seed "$MRBAYES_SEED" --nst "$MRBAYES_NST" --rates "$MRBAYES_RATES" >/dev/null || { warn "[$s] could not write the MrBayes input"; return 1; }
  # shellcheck disable=SC2086
  ( cd "$raw" && mb $MRBAYES_EXTRA mrbayes.nex < /dev/null > mrbayes.log 2>&1 ) || { tail -8 "$raw/mrbayes.log" >&2; warn "[$s] mb failed (see $raw/mrbayes.log)"; return 1; }
  [ -s "$raw/mrbayes.con.tre" ] || { tail -8 "$raw/mrbayes.log" >&2; warn "[$s] MrBayes wrote no consensus tree"; return 1; }
  npp="$("${PY[@]}" "$LIB/tree_tools.py" mb-to-newick --in "$raw/mrbayes.con.tre" --out "$md/tree.nwk" --map "$d/phylip_names.tsv")" || { warn "[$s] could not read the MrBayes consensus tree"; return 1; }
  asd="$("${PY[@]}" "$LIB/tree_tools.py" asdsf --log "$raw/mrbayes.log")"
  printf 'average_standard_deviation_of_split_frequencies\t%s\n' "$asd" > "$md/convergence.tsv"
  if [ "$asd" = NA ]; then warn "[$s] MrBayes: no 'average standard deviation of split frequencies' found in $raw/mrbayes.log - convergence not checked"
  elif awk -v a="$asd" 'BEGIN{exit !(a>0.01)}'; then warn "[$s] MrBayes may not have converged: average standard deviation of split frequencies = $asd (> 0.01) - run more generations (--mrbayes-ngen)"
  else log "[$s] MrBayes: average standard deviation of split frequencies = $asd (converged, <= 0.01)"; fi
  "${PY[@]}" "$LIB/draw_tree.py" "$md/tree.nwk" "$md/tree" --title "$s - MrBayes consensus tree, GTR (posterior probability on the nodes; Q_ = reads, H_ = database hits)" --xlabel "expected substitutions / site (MrBayes)" >/dev/null
}

# support values of all methods on the topology of the first tree: 100/087/034, XXX = clade not in that tree, --- = clade without value
merge_trees() {  # merge_trees SAMPLE DIR METHOD...   (METHOD... = the methods that worked, in the order given)
  local s="$1" d="$2" m sc title="" args=() mdir="$2/trees/merged_support"; shift 2
  mkdir -p "$mdir"
  for m in "$@"; do
    case "$m" in mrbayes) sc=100;; *) sc=1;; esac          # MrBayes: posterior probability 0-1 -> percent; FastME / RAxML-NG are percent already
    args+=(--tree "$m=$d/trees/$m/tree.nwk:$sc"); title="${title:+$title / }$(method_title "$m")"
  done
  "${PY[@]}" "$LIB/tree_tools.py" merge "${args[@]}" --out-nwk "$mdir/tree_merged_support.nwk" --out-tsv "$mdir/merged_support.tsv" >/dev/null || return 1
  "${PY[@]}" "$LIB/draw_tree.py" "$mdir/tree_merged_support.nwk" "$mdir/tree_merged_support" --title "$s - merged support on the topology of the $(method_title "$1") tree" \
      --xlabel "branch lengths of the $(method_title "$1") tree" --note "support (%), in this order: $title   XXX = clade not in that tree, --- = no value" >/dev/null || true
  log "[$s] merged support values ($title): $mdir/tree_merged_support.nwk"
}

run_sample() {
  local f="$1" s d nq nh nu ninter nnr alen tree=no st cl=NA cr=NA nd=NA nrd=NA ntree=NA trees_done=- merged=NA built first_ok m e
  s="$(sample_of "$f")"; d="$PHY_DIR/$s"; mkdir -p "$d"
  log "[$s] ---- $(basename "$f")"

  # 1. reads
  local want="$(subset_label)|$(readlink -f "$f")"
  if done_file "$d/queries.fasta" && [ "$(cat "$d/.source" 2>/dev/null || true)" = "$want" ]; then log "[$s] reads already prepared"
  else
    rm -f "$d"/blast_hits.tsv "$d"/best_hits.tsv "$d"/hits_table.tsv "$d"/intermediate_dataset.fasta "$d"/nonredundant.fasta* \
          "$d"/aligned.fasta "$d"/tree.* "$d"/.fetched.fasta; rm -rf "$d/trees"
    log "[$s] preparing reads: $(subset_label)"
    make_query_fasta "$f" "$d/queries.fasta"; printf '%s' "$want" > "$d/.source"
  fi
  nq=$(grep -c '^>' "$d/queries.fasta" || true)
  [ "$nq" -gt 0 ] || { warn "[$s] no reads - skipping"; return 0; }

  # 2. blastn
  if done_file "$d/blast_hits.tsv"; then log "[$s] blast table already present"
  else
    log "[$s] blastn: $nq reads against $(basename "$BLAST_DB")"
    # shellcheck disable=SC2086
    blastn -query "$d/queries.fasta" -db "$BLAST_DB" -num_threads "$BLAST_THREADS" \
      -outfmt "6 qseqid sseqid qstart qend sstart send qlen slen bitscore evalue length pident" \
      -max_target_seqs "$BLAST_MAX_TARGET_SEQS" -max_hsps 1 -evalue "$BLAST_EVALUE" $BLAST_EXTRA -out "$d/blast_hits.tsv.part" \
      && mv "$d/blast_hits.tsv.part" "$d/blast_hits.tsv" || { rm -f "$d/blast_hits.tsv.part"; die "[$s] blastn failed"; }
  fi

  # 3. best hit per query + region to extract
  "${PY[@]}" "$LIB/phy_tools.py" ranges --blast "$d/blast_hits.tsv" --flank "$PHY_FLANK_PERCENT" \
      --best-out "$d/best_hits.tsv" --batch "$d/.fetch_batch.txt" >"$d/.ranges.out"
  read -r nh nu < "$d/.ranges.out"
  log "[$s] $nh of $nq reads have a hit; $nu distinct subject regions to fetch"

  # 4. fetch the regions
  if [ "$nu" -gt 0 ]; then
    if ! done_file "$d/.fetched.fasta"; then
      blastdbcmd -db "$BLAST_DB" -entry_batch "$d/.fetch_batch.txt" -outfmt %f > "$d/.fetched.fasta.part" \
        || warn "[$s] blastdbcmd reported errors for some entries (the others are used)"
      mv "$d/.fetched.fasta.part" "$d/.fetched.fasta"
    fi
  else : > "$d/.fetched.fasta"; fi

  # 5. intermediate dataset: all queries + all extracted hit sequences
  "${PY[@]}" "$LIB/phy_tools.py" assemble --queries "$d/queries.fasta" --best "$d/best_hits.tsv" --fetched "$d/.fetched.fasta" \
      --out-fasta "$d/intermediate_dataset.fasta" --table "$d/hits_table.tsv" >"$d/.assemble.out"
  local nfail; read -r _ _ nu nfail < "$d/.assemble.out"
  [ "$nfail" = 0 ] || warn "[$s] $nfail hit region(s) could not be fetched from the database - those queries are kept without their hit"
  ninter=$(grep -c '^>' "$d/intermediate_dataset.fasta" || true)
  log "[$s] intermediate dataset: $nq queries + $nu hit sequences = $ninter sequences"

  # 6. remove identical and contained sequences (both strands)
  if done_file "$d/nonredundant.fasta"; then log "[$s] non-redundant set already present"
  else
    log "[$s] removing redundant and contained sequences (cd-hit-est -c 1.0)"
    cd-hit-est -i "$d/intermediate_dataset.fasta" -o "$d/nonredundant.fasta" -c 1.0 -n 11 -r 1 -d 0 -M 0 -T "$THREADS" >"$d/.cdhit.log" 2>&1 \
      || { cat "$d/.cdhit.log" >&2; die "[$s] cd-hit-est failed"; }
    "${PY[@]}" "$LIB/phy_tools.py" clusters --clstr "$d/nonredundant.fasta.clstr" --out "$d/dedup_clusters.tsv" >/dev/null
  fi
  nnr=$(grep -c '^>' "$d/nonredundant.fasta" || true)
  log "[$s] $ninter -> $nnr sequences"
  [ "$nnr" -le "$PHY_MAX_SEQS_WARN" ] || warn "[$s] $nnr sequences go into MAFFT/FastME - this can take very long; consider --longest-percent or --random-percent"

  # 7. alignment
  alen=0
  if [ "$nnr" -lt 2 ]; then warn "[$s] fewer than 2 sequences - no alignment / tree"
  else
    if done_file "$d/aligned.fasta"; then log "[$s] alignment already present"
    else
      log "[$s] MAFFT alignment ($nnr sequences)"
      # shellcheck disable=SC2086
      mafft --auto --adjustdirection --thread "$THREADS" $PHY_MAFFT_EXTRA "$d/nonredundant.fasta" > "$d/.aligned.raw" 2>"$d/.mafft.log" \
        || { tail -5 "$d/.mafft.log" >&2; die "[$s] mafft failed"; }
      "${PY[@]}" "$LIB/phy_tools.py" clean-aln --in "$d/.aligned.raw" --out "$d/aligned.fasta" --reversed "$d/reversed_by_mafft.txt" >/dev/null
      rm -f "$d/.aligned.raw"
    fi
    alen=$(awk '/^>/{n++; next} n==1{l+=length($0)} END{print l+0}' "$d/aligned.fasta")

    # 7b. clean the MSA: crop to the first query sequence, drop sequences with > PHY_MAX_GAP_PERCENT % gaps
    if done_file "$d/aligned_clean.fasta" && [ "$d/aligned_clean.fasta" -nt "$d/aligned.fasta" ] && [ -s "$d/cleaning_report.tsv" ]; then
      log "[$s] cleaned alignment already present"
    else
      read -r cref cfirst cl cr cntl cntr cn0 cnd cdq cdh cn1 clen < <("${PY[@]}" "$LIB/phy_tools.py" crop-clean --in "$d/aligned.fasta" \
          --order "$d/intermediate_dataset.fasta" --out "$d/aligned_clean.fasta" --report "$d/cleaning_report.tsv" \
          --dropped "$d/dropped_sequences.tsv" --max-gap "$PHY_MAX_GAP_PERCENT") || die "[$s] cleaning the alignment failed"
      log "[$s] MSA cropped to the first query ($cref): $cl column(s) removed on the left, $cr on the right ($cntl + $cntr nucleotides in total, all sequences); alignment $alen -> $clen columns"
      [ "$cfirst" = yes ] || warn "[$s] the first query was merged with another sequence by the redundancy step - the first query that is in the alignment ($cref) was used"
      log "[$s] sequences with > $PHY_MAX_GAP_PERCENT % gaps removed: $cnd of $cn0 ($cdq reads, $cdh database hits); $cn1 left"
    fi
    cl=$(awk -F'\t' '$1=="columns_cropped_left"{print $2}' "$d/cleaning_report.tsv"); cr=$(awk -F'\t' '$1=="columns_cropped_right"{print $2}' "$d/cleaning_report.tsv")
    nd=$(awk -F'\t' '$1=="sequences_dropped"{print $2}' "$d/cleaning_report.tsv"); nrd=$(awk -F'\t' '$1=="reads_dropped_Q"{print $2}' "$d/cleaning_report.tsv")
    ntree=$(grep -c '^>' "$d/aligned_clean.fasta" || true)

    # 8. trees (from the cleaned MSA): every method in $d/trees/<method>/, the FIRST method gives the topology
    if [ "$ntree" -lt 4 ]; then warn "[$s] a tree needs at least 4 sequences (the cleaned alignment has $ntree) - alignment only"
    else
      built=(); first_ok=""
      "${PY[@]}" "$LIB/phy_tools.py" to-phylip --in "$d/aligned_clean.fasta" --out "$d/aligned.phy" --map "$d/phylip_names.tsv"
      for m in "${TREE_METHODS[@]}"; do
        if build_tree "$m" "$s" "$d"; then
          built+=("$m"); [ -n "$first_ok" ] || first_ok="$m"
        else
          warn "[$s] $m tree failed - continuing with the other method(s)"
        fi
      done
      [ ${#built[@]} -gt 0 ] || { warn "[$s] no tree could be built with any of the methods ($PHY_TREE_METHODS)"; TREE_FAILED=1; }
      if [ ${#built[@]} -gt 0 ]; then
        tree=yes
        [ "$first_ok" = "${TREE_METHODS[0]}" ] || warn "[$s] the first method (${TREE_METHODS[0]}) failed - the topology of the merged tree comes from $first_ok"
        # tree.nwk / tree.png / tree.svg = the tree of the first method that worked
        for e in nwk png svg; do [ ! -s "$d/trees/$first_ok/tree.$e" ] || cp -f "$d/trees/$first_ok/tree.$e" "$d/tree.$e"; done
        trees_done="$(IFS=,; echo "${built[*]}")"
        if [ ${#built[@]} -gt 1 ] && [ "$PHY_MERGE_SUPPORT" = 1 ]; then
          merge_trees "$s" "$d" "${built[@]}" && merged=yes || { warn "[$s] merging the support values failed"; merged=failed; }
        elif [ ${#built[@]} -gt 1 ]; then merged=off; fi
      fi
    fi
  fi
  printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$s" "$nq" "$nh" "$nu" "$ninter" "$nnr" "$alen" "$cl" "$cr" "$nd" "$nrd" "$ntree" "$tree" "$trees_done" "$merged" >> "$SUMMARY.tmp"
  log "[$s] done: $d"
}

for f in "${inputs[@]}"; do run_sample "$f"; done
mv "$SUMMARY.tmp" "$SUMMARY"
log "TREASE finished: $SUMMARY"
[ "${TREE_FAILED:-0}" = 0 ] || die "no tree could be built for at least one sample (see the warnings above and the logs in trees/<method>/raw/)"
