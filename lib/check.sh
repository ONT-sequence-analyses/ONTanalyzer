#!/usr/bin/env bash
# `ONTanalyzer check`: verify tools, GPU, databases for the requested modules.
# Usage (sourced): run_checks "basecalling cleanreads blast MEGANise"   -> returns 1 if any REQUIRED item is missing.

_CHK_FAIL=0
_ok()   { printf '  [ ok ]  %-26s %s\n' "$1" "${2:-}"; }
_bad()  { printf '  [FAIL]  %-26s %s\n' "$1" "${2:-}"; _CHK_FAIL=1; }
_warn() { printf '  [warn]  %-26s %s\n' "$1" "${2:-}"; }

_tool() {  # _tool <name> <version-cmd...>
  local name="$1"; shift
  local path; path="$(command -v "$name" 2>/dev/null || true)"
  if [ -z "$path" ]; then _bad "$name" "not found - $(tool_hint "$(basename "$name")")"; return; fi
  case "$path" in "${ONT_SHIM_DIR:-/nonexistent}"/*) path="$(readlink "$path")";; esac   # an explicit *_BIN from the config: show the real file
  local v=""; [ $# -gt 0 ] && v="$("$@" 2>&1 | head -1 | tr -d '\r')" || true
  _ok "$name" "$v  ($path)"
}

run_checks() {
  local steps=" $1 " s
  _CHK_FAIL=0
  echo "Config file : ${CONFIG_USED:-<none - using built-in defaults>}"
  echo

  if [[ "$steps" == *" basecalling "* ]]; then
    echo "basecalling"
    _tool "$DORADO_BIN" "$DORADO_BIN" --version
    if command -v nvidia-smi >/dev/null 2>&1 && nvidia-smi -L >/dev/null 2>&1; then
      _ok "NVIDIA GPU" "$(nvidia-smi -L | head -1)"
    else
      _bad "NVIDIA GPU" "nvidia-smi found no GPU (dorado basecaller / duplex needs one)"
    fi
    _tool samtools samtools --version
    if [ "${MULTIPLEXED,,}" = no ]; then _ok "$POD5_BIN" "(not needed: kit is not multiplexed)"
    else _tool "$POD5_BIN" "$POD5_BIN" --version; fi
    [ -n "$KIT_NAME" ] && _ok "kit" "$KIT_NAME (multiplexed: ${MULTIPLEXED})" || _bad "kit" "not set (use --kit SQK-NBD114-24 or KIT_NAME in the config)"
    echo
  fi

  if [[ "$steps" == *" cleanreads "* ]]; then
    echo "cleanreads"
    _tool "$DORADO_BIN" "$DORADO_BIN" --version
    [ -n "$KIT_NAME" ] && _ok "kit" "$KIT_NAME (dorado demux --kit-name / dorado trim --sequencing-kit)" || _bad "kit" "not set (use --kit SQK-NBD114-24 or KIT_NAME in the config)"
    if command -v samtools >/dev/null 2>&1; then _ok samtools "(BAM input)"
    else _warn samtools "not found - only needed when the input is BAM (not for FASTQ input)"; fi
    if [ "$USE_PORECHOP" = 1 ]; then
      if command -v porechop >/dev/null 2>&1 && ! porechop --version >/dev/null 2>&1; then
        _bad "porechop" "installed but does not start - run ./install.sh --skip-env --skip-dorado --skip-megan (builds Porechop 0.2.4 into tools/)"
      else _tool porechop porechop --version; fi
    fi
    _tool NanoFilt NanoFilt --version
    # the read quality must be the error-probability mean: a read half Q40 / half Q2 has an arithmetic mean of 21 but a real mean of Q5.
    # With -q 15 only the 'good' read (all Q20) may pass.
    local _nf; _nf="$(mktemp -d)"
    printf '@good\nACGTACGTAC\n+\n5555555555\n@halfbad\nACGTACGTAC\n+\nIIIII#####\n' > "$_nf/q.fastq"
    if [ "$(NanoFilt -q 15 "$_nf/q.fastq" 2>/dev/null | awk 'NR%4==1' | tr -d '\n')" = "@good" ]; then
      _ok "NanoFilt -q (self-test)" "average read quality is error-probability based (not an arithmetic mean of Phred values)"
    else _bad "NanoFilt -q (self-test)" "a read with Q40/Q2 halves passed -q 15 - this NanoFilt seems to average Phred values arithmetically"; fi
    rm -rf "$_nf"
    echo
  fi

  if [[ "$steps" == *" blast "* ]]; then
    echo "MEGANise (BLAST search)"
    _tool blastn blastn -version
    if [ -z "$BLAST_DB" ]; then
      _bad "BLAST_DB" "not set (use --blast-db /path/to/nt or BLAST_DB in the config)"
    elif command -v blastdbcmd >/dev/null 2>&1 && blastdbcmd -db "$BLAST_DB" -info >/dev/null 2>&1; then
      _ok "BLAST database" "$BLAST_DB"
    else
      _bad "BLAST database" "cannot open '$BLAST_DB' (check path / BLASTDB, run: update_blastdb.pl --decompress nt)"
    fi
    echo
  fi

  if [[ "$steps" == *" blast "* || "$steps" == *" TrEase "* ]]; then
    if awk -v x="$BEST_Q_PERCENT" 'BEGIN{exit !(x<100)}'; then
      echo "read subset (best Q)"
      _tool perl perl -e 'print "perl $^V\n"'
      if perl -Mthreads -Mthreads::shared -e1 2>/dev/null; then _ok "perl threads" "supported (select_high_quality_ont_reads.pl)"
      else _bad "perl threads" "this perl has no threads support (select_high_quality_ont_reads.pl needs it)"; fi
      echo
    fi
  fi

  if [[ "$steps" == *" TrEase "* ]]; then
    echo "TrEase"
    _tool blastn blastn -version
    _tool blastdbcmd blastdbcmd -version
    if [ -z "$BLAST_DB" ]; then _bad "BLAST_DB" "not set (use --blast-db /path/to/nt or BLAST_DB in the config)"
    elif command -v blastdbcmd >/dev/null 2>&1 && blastdbcmd -db "$BLAST_DB" -info >/dev/null 2>&1; then _ok "BLAST database" "$BLAST_DB"
    else _bad "BLAST database" "cannot open '$BLAST_DB'"; fi
    _tool cd-hit-est cd-hit-est -h
    _tool mafft mafft --version
    local _m
    for _m in ${PHY_TREE_METHODS//,/ }; do
      case "$_m" in
        fastme)   _tool fastme fastme --version;;
        raxml-ng) _tool raxml-ng raxml-ng --version;;
        mrbayes)  _tool mb bash -c 'echo "quit;" | mb 2>&1 | grep -i -m1 "MrBayes v" || echo mb';;
      esac
    done
    if [ "$PHY_MERGE_SUPPORT" = 1 ] && [[ "$PHY_TREE_METHODS" == *,* ]]; then _ok "merged support" "support of $PHY_TREE_METHODS on the topology of the first tree (--no-merge-support to switch off)"; fi
    if python3 -c 'import matplotlib' 2>/dev/null; then _ok "python3 matplotlib" "(tree picture)"; else _bad "python3 matplotlib" "missing (conda install -c conda-forge matplotlib)"; fi
    echo
  fi

  if [[ "$steps" == *" MEGANise "* ]]; then
    echo "MEGANise"
    _tool python3 python3 --version
    if [ -z "$MEGAN_DIR" ]; then
      _bad "MEGAN_DIR" "not set (config: MEGAN_DIR=/path/to/megan)"
    else
      for s in blast2rma rma2info; do
        if [ -x "$MEGAN_DIR/tools/$s" ]; then _ok "$s" "$MEGAN_DIR/tools/$s"
        else _bad "$s" "not found/executable in $MEGAN_DIR/tools"; fi
      done
    fi
    # taxonomy: TaxIDs are read from the BLAST database (no MEGAN mapping db)
    _tool blastdbcmd blastdbcmd -version
    if [ -z "$BLAST_DB" ]; then _bad "BLAST_DB" "not set (use --blast-db /path/to/nt): MEGANise reads the TaxIDs from it"
    elif command -v blastdbcmd >/dev/null 2>&1 && blastdbcmd -db "$BLAST_DB" -info >/dev/null 2>&1; then _ok "BLAST database" "$BLAST_DB (TaxIDs for acc2taxid.tsv)"
    else _bad "BLAST database" "cannot open '$BLAST_DB'"; fi
    echo
  fi

  if [[ "$steps" == *" GENOMise "* ]]; then
    echo "GENOMise"
    _tool flye flye --version
    _ok "settings" "$FLYE_READ_TYPE, threads $FLYE_THREADS, polishing iterations $FLYE_ITERATIONS, meta=$([ "$FLYE_META" = 1 ] && echo on || echo off)"
    if [ -n "$CONTAM_TAXA" ]; then
      _tool blastn blastn -version
      _tool blastdbcmd blastdbcmd -version
      if [ -z "$MEGAN_DIR" ]; then _bad "MEGAN_DIR" "not set (config: MEGAN_DIR=/path/to/megan) - needed by --contam-taxa"
      else
        for s in blast2rma rma2info; do
          if [ -x "$MEGAN_DIR/tools/$s" ]; then _ok "$s" "$MEGAN_DIR/tools/$s"; else _bad "$s" "not found/executable in $MEGAN_DIR/tools"; fi
        done
      fi
      if [ -z "$BLAST_DB" ]; then _bad "BLAST_DB" "not set (use --blast-db /path/to/nt) - needed by --contam-taxa"
      elif command -v blastdbcmd >/dev/null 2>&1 && blastdbcmd -db "$BLAST_DB" -info >/dev/null 2>&1; then _ok "BLAST database" "$BLAST_DB"
      else _bad "BLAST database" "cannot open '$BLAST_DB'"; fi
      if [ -n "$CONTAM_TAXDUMP" ]; then
        if [ -s "$CONTAM_TAXDUMP/nodes.dmp" ]; then _ok "taxonomy" "$CONTAM_TAXDUMP (nodes.dmp$([ -s "$CONTAM_TAXDUMP/names.dmp" ] && echo ', names.dmp'))"
        else _bad "taxonomy" "$CONTAM_TAXDUMP/nodes.dmp not found (--taxdump: folder of NCBI's taxdump.tar.gz)"; fi
      else _warn "taxonomy" "no --taxdump: taxon names and lineages are asked from NCBI online (needs internet; --taxdump DIR avoids it)"; fi
      _ok "--contam-taxa" "$CONTAM_TAXA (BLAST of all reads: slow on large data sets)"
    fi
    if [ -n "$CONTAM_FASTA" ]; then
      _tool minimap2 minimap2 --version
      _tool seqkit seqkit version
      if [ -s "$CONTAM_FASTA" ]; then _ok "--contam-fasta" "$CONTAM_FASTA (hits: MAPQ >= $CONTAM_MIN_MAPQ, identity >= $CONTAM_MIN_IDENTITY; read removed if >= $CONTAM_MIN_FRACTION of it is covered)"
      else _bad "--contam-fasta" "file not found or empty: $CONTAM_FASTA"; fi
    fi
    if [ "$ASSEMBLE_ORGANELLES" = 1 ]; then
      [ -n "$CONTAM_FASTA" ] || _tool minimap2 minimap2 --version
      if [ -n "$ORGANELLE_TAXON" ]; then
        if command -v python3 >/dev/null 2>&1; then _ok "NCBI (organelle references)" "taxon '$ORGANELLE_TAXON' is downloaded from NCBI at the first run (needs internet; cached in ${ORGANELLE_CACHE:-<output>/organelle_references})"; fi
      fi
      [ -z "$REF_MITO" ] || { [ -s "$REF_MITO" ] && _ok "--ref-mito" "$REF_MITO" || _bad "--ref-mito" "file not found: $REF_MITO"; }
      [ -z "$REF_CHLO" ] || { [ -s "$REF_CHLO" ] && _ok "--ref-chlo" "$REF_CHLO" || _bad "--ref-chlo" "file not found: $REF_CHLO"; }
    fi
    if [ "$GENOMISE_QUAST" = 1 ]; then
      if command -v quast.py >/dev/null 2>&1; then _tool quast.py quast.py --version; else _warn quast.py "not found - QUAST is skipped (--skip-quast to silence; ./install.sh installs it)"; fi
    fi
    if [ "$GENOMISE_GFASTATS" = 1 ]; then
      if command -v gfastats >/dev/null 2>&1; then _tool gfastats gfastats --version; else _warn gfastats "not found - skipped (--skip-gfastats to silence)"; fi
    fi
    if [ "$GENOMISE_INSPECTOR" = 1 ]; then
      if command -v inspector.py >/dev/null 2>&1; then _tool inspector.py inspector.py --version; else _warn inspector.py "not found - Inspector is skipped (--skip-inspector to silence)"; fi
    fi
    if [ "$GENOMISE_BUSCO" = 1 ]; then
      local _bp="$PATH"; [ -z "${BUSCO_ENV_BIN:-}" ] || _bp="$BUSCO_ENV_BIN:$PATH"
      if PATH="$_bp" command -v busco >/dev/null 2>&1; then PATH="$_bp" _tool busco busco --version
        _ok "BUSCO lineage" "$([ -n "$BUSCO_LINEAGE" ] && echo "$BUSCO_LINEAGE" || echo 'auto-lineage (--busco-lineage NAME to choose a dataset)') - datasets are downloaded at first use (internet)"
      else _warn busco "not found - BUSCO is skipped (--skip-busco to silence)"; fi
    fi
    echo
  fi

  if [ "$_CHK_FAIL" = 1 ]; then echo "Some required items are missing (see [FAIL] above)."; return 1; fi
  echo "All required items found."
}
