#!/usr/bin/env bash
# Shared helpers for ONTanalyzer. Sourced by bin/ONTanalyzer and by the module scripts.

ONTANALYZER_HOME="${ONTANALYZER_HOME:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"
LIB="$ONTANALYZER_HOME/lib"

_ts()  { date '+%Y-%m-%d %H:%M:%S'; }
log()  { printf '[%s] %s\n' "$(_ts)" "$*" >&2; }
warn() { printf '[%s] WARNING: %s\n' "$(_ts)" "$*" >&2; }
die()  { printf '[%s] ERROR: %s\n' "$(_ts)" "$*" >&2; exit 1; }

is_dry() { [ "${DRY_RUN:-0}" = 1 ]; }

# print a command the way a shell would need it typed
log_cmd() { local s="" a; for a in "$@"; do s+=" $(printf '%q' "$a")"; done; log "\$${s}"; }

# run a command, honouring --dry-run
run() { log_cmd "$@"; is_dry && return 0; "$@"; }

# Tools that can be given as an explicit executable (VAR=/path/to/exe in the config file, written by install.sh).
# An explicit path beats everything else on PATH. Format: VAR:command
TOOL_VARS="SAMTOOLS_BIN:samtools NANOFILT_BIN:NanoFilt BLASTN_BIN:blastn BLASTDBCMD_BIN:blastdbcmd UPDATE_BLASTDB_BIN:update_blastdb.pl FLYE_BIN:flye MAFFT_BIN:mafft FASTME_BIN:fastme CDHIT_BIN:cd-hit-est PORECHOP_BIN:porechop RAXMLNG_BIN:raxml-ng MRBAYES_BIN:mb MINIMAP2_BIN:minimap2 QUAST_BIN:quast.py GFASTATS_BIN:gfastats INSPECTOR_BIN:inspector.py BUSCO_BIN:busco SEQKIT_BIN:seqkit"

# config variable that sets the executable of a command ("" if there is none)
tool_var() { local p; for p in $TOOL_VARS; do [ "${p#*:}" = "$1" ] && { printf '%s' "${p%%:*}"; return 0; }; done; case "$1" in pod5) printf POD5_BIN;; dorado) printf DORADO_BIN;; esac; }

tool_hint() {  # how to fix a missing tool
  local v; v="$(tool_var "$1")"
  printf 'run ./install.sh (it downloads and installs it)'
  [ -n "$v" ] && printf ', or point to an existing one: %s=/path/to/%s in config/ONTanalyzer.conf' "$v" "$1"
}

need_tool() {
  command -v "$1" >/dev/null 2>&1 || die "required tool not found: $1  -  $(tool_hint "$(basename "$1")")  (ONTanalyzer check shows what is missing)"
}

# ---- configuration ------------------------------------------------------------
# precedence: built-in defaults < config file < command-line (--set / flags)
load_config() {
  local c
  CONFIG_USED=""
  for c in "${CONFIG:-}" "${ONTANALYZER_CONFIG:-}" "./ONTanalyzer.conf" \
           "$HOME/.config/ONTanalyzer/ONTanalyzer.conf" "$ONTANALYZER_HOME/config/ONTanalyzer.conf"; do
    if [ -n "$c" ] && [ -f "$c" ]; then
      # shellcheck disable=SC1090
      . "$c"
      CONFIG_USED="$c"
      return 0
    fi
  done
  return 0
}

set_defaults() {
  # --- flye threads: --flye-threads / FLYE_THREADS, else the user's -t / THREADS, else 12 (decided BEFORE THREADS gets its default)
  : "${FLYE_THREADS:=${THREADS:-12}}"
  # --- general
  : "${THREADS:=$(nproc 2>/dev/null || echo 4)}"
  : "${FORCE:=0}"
  # --- basecalling
  : "${DORADO_BIN:=dorado}"
  : "${POD5_BIN:=pod5}"
  : "${DORADO_MODEL:=sup}"
  : "${DORADO_EXTRA:=}"                 # extra options for dorado basecaller / duplex
  : "${DORADO_DUPLEX_EXTRA:=}"          # extra options for dorado duplex only
  : "${DORADO_DUPLEX_RETRY_EXTRA=--batchsize 64}"   # if dorado duplex crashes (e.g. segmentation fault) it is run once more with these options added; empty = no retry
  : "${DORADO_DEMUX_EXTRA:=}"           # extra options for dorado demux
  : "${KIT_NAME:=}"                     # sequencing / barcoding kit of the run (e.g. SQK-NBD114-24)
  : "${MULTIPLEXED:=auto}"              # yes | no | auto (decided from the kit name)
  : "${INCLUDE_UNCLASSIFIED:=0}"        # also run duplex on the unclassified reads
  : "${INCLUDE_FAIL_SKIP:=0}"           # nested input folders: also analyse folders called *_fail / *_skip (MinKNOW)
  : "${FLAT:=0}"                        # 1 = nested input folders are NOT split into separate analyses (cleanreads and later modules)
  : "${POOL:=0}"                        # 1 = merge the reads of the files (with --flat: of all folders) into ONE sample
  : "${KEEP_INTERMEDIATE:=0}"           # keep simplex calls, demux BAMs and pod5 subsets
  # --- cleanreads (values from the original pipeline)
  : "${USE_PORECHOP:=1}"
  : "${MIN_Q:=20}"                      # minimum average read Q   (NanoFilt -q)
  : "${MIN_LEN:=1000}"                  # minimum read length      (NanoFilt -l)
  : "${MIN_GC:=0.01}"                   # GC filter                (NanoFilt --minGC / --maxGC)
  : "${MAX_GC:=0.99}"
  : "${CLEAN_POOL:=0}"
  # --- which reads go to BLAST: at most ONE of the three may be below 100.
  #     Defaults when none of them is given (option, config or environment): MEGANise = a random 10 % of the reads, TrEase = ALL reads
  #     (the 10 % is applied by bin/ONTanalyzer, see apply_subset_default). Giving any of the three, even =100, switches the default off.
  if [ -z "${SUBSET_GIVEN:-}" ]; then
    if [ -n "${BEST_Q_PERCENT:-}${LONGEST_PERCENT:-}${RANDOM_PERCENT:-}" ]; then SUBSET_GIVEN=1; else SUBSET_GIVEN=0; fi
    export SUBSET_GIVEN
  fi
  : "${BEST_Q_PERCENT:=100}"            # best x % by mean read quality (FASTQ input only)
  : "${LONGEST_PERCENT:=100}"           # longest x % of the reads        (FASTA or FASTQ)
  : "${RANDOM_PERCENT:=100}"            # random x % of the reads         (FASTA or FASTQ)
  : "${SUBSET_SEED:=1}"                 # seed of the random subset
  # --- blast
  : "${BLAST_DB:=}"
  : "${BLAST_THREADS:=4}"
  : "${BLAST_MAX_TARGET_SEQS:=10}"
  : "${BLAST_EVALUE:=10e-30}"
  : "${BLAST_EXTRA:=}"
  # --- MEGANise
  : "${MEGAN_DIR:=}"
  : "${MEGAN_BLAST_MODE:=BlastN}"
  : "${MEGAN_READS:=long}"            # long (default: long-read LCA) | short (naive LCA)
  : "${MEGAN_ASSIGN:=readCount}"      # what MEGAN counts per taxon: readCount = NUMBER OF READS (default) | alignedBases = nucleotides
  : "${MEGAN_READ_LEVEL:=0}"
  : "${MEGAN_SUMMARY:=1}"             # 1 = rma2info taxonomy summary per .rma6 (<sample>.summary.txt)
  : "${MEGAN_SUMMARY_ARGS:=-m -c2c Taxonomy -n true -s}"
  : "${MEGAN_TAXA_OPTION:=-s2t}"       # blast2rma option that receives acc2taxid.tsv (-a2t is its accession-to-taxonomy option)
  : "${MEGAN_IMPORT_ARGS:=}"
  # --- TrEase
  : "${PHY_FLANK_PERCENT:=5}"           # subject sequence kept on each side of the aligned region, % of the query length
  : "${PHY_MAFFT_EXTRA:=}"              # extra mafft options (default: --auto --adjustdirection)
  : "${PHY_FASTME_MODEL:=T}"            # FastME DNA model (-d): T = TN93 (default), 4 = F84, K = K2P, J = JC69, p = p-distance, L = LogDet
  : "${PHY_MAX_GAP_PERCENT:=80}"        # sequences with MORE than this % gaps in the cropped MSA are removed
  : "${PHY_BOOTSTRAP:=1000}"            # bootstrap replicates (fastme -b); 0 = no bootstrap. Shown as percent on the tree
  : "${PHY_FASTME_SEED:=1}"              # seed for the bootstrap (fastme -z)
  : "${PHY_FASTME_EXTRA:=}"             # extra FastME options
  : "${PHY_MAX_SEQS_WARN:=3000}"        # warn when more sequences than this go into the alignment
  : "${PHY_TREE_METHODS:=fastme}"       # comma list, in priority order: fastme, raxml-ng, mrbayes. The FIRST tree gives the topology of the merged-support tree
  : "${PHY_MERGE_SUPPORT:=1}"           # more than one method: write the support values of all methods onto the first tree (percent, 100/087/034; XXX = clade absent, --- = no value)
  : "${RAXML_MODEL:=GTR+I+G}"           # raxml-ng --model
  : "${RAXML_BOOTSTRAP:=}"              # bootstrap replicates (default: PHY_BOOTSTRAP = 1000)
  : "${RAXML_SEED:=1}"
  : "${RAXML_EXTRA:=}"
  : "${MRBAYES_NST:=6}"                 # GTR = nst=6
  : "${MRBAYES_RATES:=equal}"           # equal | gamma | invgamma | propinv   (default: plain GTR)
  : "${MRBAYES_NGEN:=5000000}"          # generations
  : "${MRBAYES_BURNIN:=0.30}"           # burn-in: a fraction (0.30) or a percentage (30)
  : "${MRBAYES_NRUNS:=2}"
  : "${MRBAYES_NCHAINS:=4}"
  : "${MRBAYES_SAMPLEFREQ:=1000}"
  : "${MRBAYES_SEED:=1}"
  : "${MRBAYES_EXTRA:=}"                # extra MrBayes commands (separated by ';'), run before mcmc
  export PHY_TREE_METHODS PHY_MERGE_SUPPORT RAXML_MODEL RAXML_BOOTSTRAP RAXML_SEED RAXML_EXTRA MRBAYES_NST MRBAYES_RATES MRBAYES_NGEN MRBAYES_BURNIN MRBAYES_NRUNS MRBAYES_NCHAINS MRBAYES_SAMPLEFREQ MRBAYES_SEED MRBAYES_EXTRA
  export PHY_FLANK_PERCENT PHY_MAFFT_EXTRA PHY_FASTME_MODEL PHY_MAX_GAP_PERCENT PHY_BOOTSTRAP PHY_FASTME_SEED PHY_FASTME_EXTRA PHY_MAX_SEQS_WARN BEST_Q_PERCENT LONGEST_PERCENT RANDOM_PERCENT SUBSET_SEED
  # --- GENOMise (assembly with Flye; the FLYE_* names are kept)
  : "${FLYE_ITERATIONS:=3}"             # polishing iterations after assembly (flye -i)
  : "${FLYE_META:=0}"                   # 1 = metagenome mode (flye --meta)
  : "${FLYE_READ_TYPE:=nano-hq}"        # nano-hq | nano-raw | nano-corr   (duplex / Q20+ reads -> nano-hq)
  : "${FLYE_EXTRA:=}"                   # any extra flye options
  : "${FLYE_PER_FILE:=0}"               # 1 = every file of a folder is its own assembly (default: files of one folder are pooled)
  : "${FLYE_CLEAN_INPUT:=fastq}"        # what flye reads after cleanreads: fastq (all clean reads) | fasta (the BLAST subset)
  : "${CONTAM_FASTA:=}"                 # FASTA of contaminant genomes: reads that map to it (minimap2) are removed before assembling
  : "${CONTAM_TAXA:=}"                  # contaminant taxa (names or TaxIDs, comma separated): blastn + MEGAN; reads assigned to them (or below) are removed
  : "${CONTAM_TAXDUMP:=}"               # folder with NCBI nodes.dmp / names.dmp (otherwise the taxonomy is asked from NCBI online)
  : "${CONTAM_MIN_MAPQ:=20}"            # a minimap2 hit counts if its mapping quality is >= this
  : "${CONTAM_MIN_IDENTITY:=0.85}"      # ... and its identity (matches / alignment length) >= this (0 = no identity filter; then minimap2 runs without -c, faster)
  : "${CONTAM_MIN_FRACTION:=0.5}"       # a read is removed if the hits cover >= this fraction of its length
  : "${KEEP_CONTAM_READS:=0}"           # 1 = also write the removed reads (contamination/contaminant_reads.fastq.gz)
  : "${ASSEMBLE_ORGANELLES:=0}"         # 1 = assemble mitochondria / plastids first, then assemble the nuclear genome from the other reads
  : "${ORGANELLE_TAXON:=}"              # NCBI taxon (name or TaxID): the RefSeq organelle genomes of this taxon are downloaded as references
  : "${REF_MITO:=}"                     # your own mitochondrial reference FASTA
  : "${REF_CHLO:=}"                     # your own chloroplast / plastid reference FASTA
  : "${ORGANELLE_MAX_REFS:=20}"         # most organelle genomes downloaded per type
  : "${ORGANELLE_CACHE:=}"              # where downloaded organelle references are kept (default: <output>/organelle_references)
  : "${ORGANELLE_BAIT_MIN_FRAC:=0.5}"   # a read is bait when at least this fraction of it aligns to an organelle reference
  : "${ORGANELLE_BAIT_MIN_ALN:=1000}"   # ... and at least this many bases align
  : "${ORGANELLE_EXCLUDE_MIN_FRAC:=0.9}"   # reads are removed from the nuclear assembly when this fraction aligns to the assembled organelles ...
  : "${ORGANELLE_EXCLUDE_MIN_IDENT:=0.9}"  # ... with at least this identity (reads with only partial matches, e.g. NUMTs/NUPTs, stay)
  : "${ORGANELLE_FLYE_EXTRA:=--meta}"   # extra flye options for the organelle assembly (uneven coverage -> --meta)
  : "${GENOMISE_QUAST:=1}"
  : "${GENOMISE_GFASTATS:=1}"
  : "${GENOMISE_INSPECTOR:=1}"          # --skip-inspector switches it off
  : "${GENOMISE_BUSCO:=1}"
  : "${BUSCO_LINEAGE:=}"                # a BUSCO dataset name (e.g. fungi_odb10); empty = BUSCO --auto-lineage
  : "${BUSCO_DOWNLOAD_PATH:=}"          # where BUSCO keeps its lineage datasets (downloaded at first use)
  : "${BUSCO_ENV_BIN:=}"                # bin folder of the conda env that holds BUSCO (written by install.sh)
  : "${BUSCO_EXTRA:=}"
  : "${QUAST_REFERENCE:=}"
  : "${QUAST_EXTRA:=}"
  : "${INSPECTOR_EXTRA:=}"
  export FLYE_THREADS FLYE_ITERATIONS FLYE_META FLYE_READ_TYPE FLYE_EXTRA FLYE_PER_FILE FLYE_CLEAN_INPUT \
         CONTAM_FASTA CONTAM_TAXA CONTAM_TAXDUMP CONTAM_MIN_MAPQ CONTAM_MIN_IDENTITY CONTAM_MIN_FRACTION KEEP_CONTAM_READS \
         ASSEMBLE_ORGANELLES ORGANELLE_TAXON REF_MITO REF_CHLO ORGANELLE_MAX_REFS ORGANELLE_CACHE \
         ORGANELLE_BAIT_MIN_FRAC ORGANELLE_BAIT_MIN_ALN ORGANELLE_EXCLUDE_MIN_FRAC ORGANELLE_EXCLUDE_MIN_IDENT ORGANELLE_FLYE_EXTRA \
         GENOMISE_QUAST GENOMISE_GFASTATS GENOMISE_INSPECTOR GENOMISE_BUSCO BUSCO_LINEAGE BUSCO_DOWNLOAD_PATH BUSCO_ENV_BIN BUSCO_EXTRA QUAST_REFERENCE QUAST_EXTRA INSPECTOR_EXTRA
  export THREADS FORCE DORADO_BIN POD5_BIN DORADO_MODEL DORADO_EXTRA DORADO_DUPLEX_EXTRA DORADO_DUPLEX_RETRY_EXTRA DORADO_DEMUX_EXTRA KIT_NAME MULTIPLEXED \
         INCLUDE_UNCLASSIFIED INCLUDE_FAIL_SKIP FLAT POOL KEEP_INTERMEDIATE USE_PORECHOP MIN_Q MIN_LEN MIN_GC MAX_GC CLEAN_POOL \
         BLAST_DB BLAST_THREADS BLAST_MAX_TARGET_SEQS BLAST_EVALUE BLAST_EXTRA MEGAN_DIR \
         MEGAN_BLAST_MODE MEGAN_READS MEGAN_ASSIGN MEGAN_READ_LEVEL MEGAN_SUMMARY MEGAN_SUMMARY_ARGS MEGAN_TAXA_OPTION MEGAN_IMPORT_ARGS
}

# put the installer-managed tools first on PATH (set by install.sh in the config file)
setup_path() {
  [ -n "${ENV_BIN:-}" ]    && [ -d "$ENV_BIN" ]       && PATH="$ENV_BIN:$PATH"
  [ -n "${DORADO_DIR:-}" ] && [ -d "$DORADO_DIR/bin" ] && PATH="$DORADO_DIR/bin:$PATH"
  # every tool the installer unpacked into <bundle>/tools/<name>/ (bin/ folder, or the folder itself)
  local t
  for t in "$ONTANALYZER_HOME"/tools/*/; do
    [ -d "$t" ] || continue
    if [ -d "${t}bin" ]; then PATH="${t}bin:$PATH"; else PATH="${t%/}:$PATH"; fi
  done
  # explicit executables from the config (SAMTOOLS_BIN, MAFFT_BIN, ...): a private folder of links that comes FIRST on PATH,
  # so exactly the chosen program is used and nothing else from its folder (e.g. /usr/bin) shadows the conda env
  local pair var cmd val
  for pair in $TOOL_VARS; do
    var="${pair%%:*}"; cmd="${pair#*:}"; val="${!var:-}"
    [ -n "$val" ] || continue
    case "$val" in */*) ;; *) continue;; esac          # a bare command name is looked up in PATH as usual
    if [ ! -x "$val" ]; then warn "$var=$val is not an executable file - ignored (PATH is searched for $cmd instead)"; continue; fi
    if [ -z "${ONT_SHIM_DIR:-}" ]; then
      ONT_SHIM_DIR="$(mktemp -d "${TMPDIR:-/tmp}/ONTanalyzer_bin.XXXXXX")" || { warn "cannot create a temporary folder - $var ignored"; continue; }
      trap 'rm -rf "$ONT_SHIM_DIR"' EXIT
    fi
    ln -sf "$val" "$ONT_SHIM_DIR/$cmd"
  done
  [ -z "${ONT_SHIM_DIR:-}" ] || PATH="$ONT_SHIM_DIR:$PATH"
  export PATH
}

# ---- sample naming helpers (used by cleanreads) -------------------------------------
# label_of FILE      SQK-NBD114-24_barcode01.bam -> SQK-NBD114-24_barcode01   (unsafe characters -> _)
label_of() {
  local b; b="$(basename "$1")"
  b="${b%.gz}"; b="${b%.bam}"; b="${b%.fastq}"; b="${b%.fq}"; b="${b%.duplex}"
  printf '%s' "${b//[^A-Za-z0-9_-]/_}"
}
# fasta_name_of LABEL   ...barcode03 -> BC03 ; anything else keeps its label
fasta_name_of() {
  local l="$1" n
  n="$(printf '%s\n' "$l" | sed -n 's/.*barcode\([0-9][0-9]*\).*/\1/p' | head -1)"
  if [ -n "$n" ]; then printf 'BC%s' "$n"; else printf '%s' "$l"; fi
}

# ---- kits ---------------------------------------------------------------------------
# kit_multiplexed KIT   prints yes | no | unknown
kit_multiplexed() {
  local k="${1^^}"
  case "$k" in
    *NBD*|*RBK*|*RAB*|*16S*|*PCB*|*MAB*|*PBK*|*PBC*|*LWB*|*RLB*|*RPB*|*BCS*) echo yes;;
    *LSK*|*RAD*|*ULK*|*DCS*|*PCS*|*RNA*|*APK*|*LRK*|*CS9*) echo no;;
    *) echo unknown;;
  esac
}

# ---- demultiplexing output -----------------------------------------------------------
# Newer Dorado versions write demultiplexed reads into a nested tree derived from the run information
# (experiment/sample/run/bam_pass/barcodeNN/...). flatten_demux_tree RAW OUT moves every BAM/FASTQ into
# OUT/<barcode>/ (one folder per barcode, directly under OUT) and removes RAW. Old flat output gives the same.
flatten_demux_tree() {
  local raw="$1" out="$2" f base parent name dest n moved=0
  mkdir -p "$out"
  while IFS= read -r -d '' f; do
    base="$(basename "$f")"; parent="$(basename "$(dirname "$f")")"
    case "$parent" in
      "$(basename "$raw")"|bam_pass|bam_fail|bam_skip|bam|fastq_pass|fastq_fail|fastq|pass|fail) name="";;
      *) name="$parent";;
    esac
    if [ -z "$name" ]; then
      case "$base" in
        unclassified*) name=unclassified;;
        *) name="$(printf '%s' "$base" | sed -n 's/.*\(barcode[0-9][0-9]*\).*/\1/p' | head -1)"
           [ -n "$name" ] || name="${base%%.*}";;
      esac
    fi
    name="${name//[^A-Za-z0-9_-]/_}"
    mkdir -p "$out/$name"
    dest="$out/$name/$base"; n=1
    while [ -e "$dest" ]; do dest="$out/$name/${base%%.*}.$n.${base#*.}"; n=$((n + 1)); done
    mv "$f" "$dest"; moved=$((moved + 1))
  done < <(find "$raw" -type f \( -name '*.bam' -o -name '*.fastq' -o -name '*.fastq.gz' -o -name '*.fq' -o -name '*.fq.gz' \) -print0 | sort -z)
  rm -rf "$raw"
  [ "$moved" -gt 0 ]
}

# ---- which reads go to BLAST --------------------------------------------------------------------------------------
# validate_subset  -> dies unless at most one of BEST_Q_PERCENT / LONGEST_PERCENT / RANDOM_PERCENT is below 100
validate_subset() {
  local n=0 v
  for v in BEST_Q_PERCENT LONGEST_PERCENT RANDOM_PERCENT; do
    [[ "${!v}" =~ ^[0-9]+([.][0-9]+)?$ ]] || die "$v must be a number between 0 and 100 (got '${!v}')"
    awk -v x="${!v}" 'BEGIN{exit !(x>0 && x<=100)}' || die "$v must be > 0 and <= 100 (got '${!v}')"
    awk -v x="${!v}" 'BEGIN{exit !(x<100)}' && n=$((n+1))
  done
  [ "$n" -le 1 ] || die "choose only ONE subset: --bestQ-percent, --longest-percent or --random-percent (more than one is below 100)"
  return 0
}
# subset_label  -> "all reads" | "best 20 % (quality)" | ...
subset_label() {
  if awk -v x="$BEST_Q_PERCENT" 'BEGIN{exit !(x<100)}'; then echo "best $BEST_Q_PERCENT % by quality"
  elif awk -v x="$LONGEST_PERCENT" 'BEGIN{exit !(x<100)}'; then echo "longest $LONGEST_PERCENT %"
  elif awk -v x="$RANDOM_PERCENT" 'BEGIN{exit !(x<100)}'; then echo "random $RANDOM_PERCENT % (seed $SUBSET_SEED)"
  else echo "all reads"; fi
}
# make_query_fasta IN OUT   FASTA/FASTQ (.gz ok) -> FASTA with all reads or the chosen subset
make_query_fasta() {
  local in="$1" out="$2" mode=all pct=100 isfq=0 tmp
  case "$in" in *.fastq|*.fq|*.fastq.gz|*.fq.gz) isfq=1;; esac
  if awk -v x="$BEST_Q_PERCENT" 'BEGIN{exit !(x<100)}'; then
    [ "$isfq" = 1 ] || die "$(basename "$in"): the best-quality subset needs FASTQ input (a FASTA file has no quality values); use --longest-percent / --random-percent, or give the clean FASTQ"
    need_tool perl
    perl -Mthreads -Mthreads::shared -e1 2>/dev/null || die "your perl was built without threads support (needed by select_high_quality_ont_reads.pl)"
    tmp="$in"
    case "$in" in *.gz) tmp="$out.fastq.tmp"; gzip -dc "$in" > "$tmp";; esac
    perl "$LIB/select_high_quality_ont_reads.pl" --input "$tmp" --output "$out.part" --percent "$BEST_Q_PERCENT" --format fasta --threads "$THREADS"
    [ "$tmp" = "$in" ] || rm -f "$tmp"
    mv "$out.part" "$out"; return 0
  elif awk -v x="$LONGEST_PERCENT" 'BEGIN{exit !(x<100)}'; then mode=longest; pct="$LONGEST_PERCENT"
  elif awk -v x="$RANDOM_PERCENT" 'BEGIN{exit !(x<100)}'; then mode=random; pct="$RANDOM_PERCENT"; fi
  need_tool python3
  python3 -I "$LIB/subset_reads.py" --in "$in" --out "$out.part" --mode "$mode" --percent "$pct" --seed "$SUBSET_SEED" >/dev/null
  mv "$out.part" "$out"
}

# ---- nested input folders ------------------------------------------------------------------------------------------
# A "unit" is a folder (at any depth below the input folder) that directly holds the input files of a module.
# find_units ROOT KIND prints the units, sorted.  KIND: pod5 | reads (BAM/FASTQ, cleanreads) | seqs (FASTA/FASTQ) | xml
# MinKNOW's *_fail / *_skip folders and hidden folders are left out (INCLUDE_FAIL_SKIP=1 keeps the first two); for BAM/FASTQ
# input folders called unclassified* are left out too. A folder named in UNIT_EXCLUDE (e.g. the output folder) is skipped.
unit_has_files() {  # unit_has_files DIR KIND
  local d="$1" k="$2"
  case "$k" in
    pod5)  [ -n "$(find "$d" -maxdepth 1 -type f -name '*.pod5' -print -quit)" ];;
    reads) [ -n "$(find "$d" -maxdepth 1 -type f \( -name '*.bam' -o -name '*.fastq' -o -name '*.fq' -o -name '*.fastq.gz' -o -name '*.fq.gz' \) ! -name 'unclassified*' ! -name 'exExSimplex_*' -print -quit)" ];;
    seqs)  [ -n "$(find "$d" -maxdepth 1 -type f \( -name '*.fasta' -o -name '*.fa' -o -name '*.fna' -o -name '*.fastq' -o -name '*.fq' -o -name '*.fasta.gz' -o -name '*.fa.gz' -o -name '*.fna.gz' -o -name '*.fastq.gz' -o -name '*.fq.gz' \) -print -quit)" ];;
    xml)   [ -n "$(find "$d" -maxdepth 1 -type f -name '*.xml' -print -quit)" ];;
    *) return 1;;
  esac
}
find_units() {  # find_units ROOT KIND
  local root="$1" kind="$2" d
  local -a prune=( -name '.*' )
  [ "${INCLUDE_FAIL_SKIP:-0}" = 1 ] || prune+=( -o -name '*_fail' -o -name '*_skip' )
  case "$kind" in reads|seqs) prune+=( -o -name 'unclassified*' );; esac
  { printf '%s\n' "$root"
    find "$root" -mindepth 1 \( "${prune[@]}" \) -prune -o -type d -print; } | LC_ALL=C sort | while IFS= read -r d; do
      if [ -n "${UNIT_EXCLUDE:-}" ]; then case "$d/" in "$UNIT_EXCLUDE"/*) continue;; esac; fi
      unit_has_files "$d" "$kind" && printf '%s\n' "$d"
    done
  return 0
}
# unit_rel_clean REL   drop the folders ONTanalyzer itself created in an earlier run (…/01_basecalling/duplex, …/02_cleanreads/fastq)
# so that the result path mirrors the original run layout.   runA/s1/01_basecalling/duplex -> runA/s1
unit_rel_clean() {
  local r="$1"
  r="$(printf '%s' "$r" | sed -E 's#(^|/)(01_basecalling/duplex|02_cleanreads/(fastq|fasta)|03_MEGANise/blast_xml(/fasta)?|03_MEGANise|03_GENOMise)$##')"
  printf '%s' "$r"
}
# every reads file below a folder (any depth), skipping the usual excluded folders/files: used by --pool with --flat
list_reads_recursive() {
  local root="$1"
  find "$root" \( -name '.*' -o -name '*_fail' -o -name '*_skip' -o -name 'unclassified*' -o -name 'exExSimplex_*' \) -prune -o -type f \
       \( -name '*.fasta' -o -name '*.fa' -o -name '*.fna' -o -name '*.fastq' -o -name '*.fq' -o -name '*.fasta.gz' -o -name '*.fa.gz' -o -name '*.fna.gz' -o -name '*.fastq.gz' -o -name '*.fq.gz' \) -print | LC_ALL=C sort
}

# ---- run information and software versions (for the report) ---------------------------------------------------------
# write_run_info CHAIN WORKFLOW   -> $LOGDIR/run_info.tsv   (part <TAB> key <TAB> value)
write_run_info() {
  local chain="$1" wf="$2" out="${LOGDIR:-$OUTDIR/logs}/run_info.tsv" k m
  mkdir -p "$(dirname "$out")"
  # the built-in default of every key (4th column), to show which settings were changed
  local -A _RI_DEF=(); local _line _k _v _all="KIT_NAME MULTIPLEXED DORADO_MODEL INCLUDE_UNCLASSIFIED KEEP_INTERMEDIATE DORADO_EXTRA DORADO_DUPLEX_EXTRA DORADO_DUPLEX_RETRY_EXTRA DORADO_DEMUX_EXTRA USE_PORECHOP MIN_Q MIN_LEN MIN_GC MAX_GC CLEAN_POOL BLAST_DB BLAST_THREADS BLAST_MAX_TARGET_SEQS BLAST_EVALUE BLAST_EXTRA BEST_Q_PERCENT LONGEST_PERCENT RANDOM_PERCENT SUBSET_SEED MEGAN_DIR MEGAN_BLAST_MODE MEGAN_READS MEGAN_ASSIGN MEGAN_TAXA_OPTION MEGAN_READ_LEVEL MEGAN_SUMMARY MEGAN_SUMMARY_ARGS MEGAN_IMPORT_ARGS PHY_FLANK_PERCENT PHY_MAX_GAP_PERCENT PHY_TREE_METHODS PHY_MERGE_SUPPORT PHY_BOOTSTRAP PHY_FASTME_MODEL RAXML_MODEL RAXML_BOOTSTRAP MRBAYES_NST MRBAYES_RATES MRBAYES_NGEN MRBAYES_BURNIN MRBAYES_NRUNS MRBAYES_NCHAINS MRBAYES_SAMPLEFREQ FLYE_READ_TYPE FLYE_ITERATIONS FLYE_META FLYE_THREADS FLYE_PER_FILE FLYE_EXTRA CONTAM_FASTA CONTAM_TAXA CONTAM_TAXDUMP CONTAM_MIN_MAPQ CONTAM_MIN_IDENTITY CONTAM_MIN_FRACTION KEEP_CONTAM_READS ASSEMBLE_ORGANELLES ORGANELLE_TAXON REF_MITO REF_CHLO ORGANELLE_MAX_REFS ORGANELLE_BAIT_MIN_FRAC ORGANELLE_BAIT_MIN_ALN ORGANELLE_EXCLUDE_MIN_FRAC ORGANELLE_EXCLUDE_MIN_IDENT GENOMISE_QUAST GENOMISE_GFASTATS GENOMISE_INSPECTOR GENOMISE_BUSCO BUSCO_LINEAGE QUAST_REFERENCE"
  while IFS=$'\t' read -r _k _v; do [ -z "$_k" ] || _RI_DEF[$_k]="$_v"; done < <(
    env -i PATH="$PATH" HOME="${HOME:-/tmp}" bash -c '. "$1"; set_defaults; for k in $2; do printf "%s\t%s\n" "$k" "${!k:-}"; done' _ "${BASH_SOURCE[0]}" "$_all" 2>/dev/null || true)
  {
    printf 'general\tONTanalyzer\t%s\n' "${VERSION:-?}"
    printf 'general\tdate\t%s\n' "$(date '+%Y-%m-%d %H:%M:%S %z')"
    printf 'general\tworkflow\t%s\n' "$wf"
    printf 'general\tmodules\t%s\n' "$chain"
    printf 'general\tcommand\tONTanalyzer %s\n' "${ORIG_CMDLINE:-}"
    printf 'general\tinput\t%s\n' "${INPUT:-<output of the previous module>}"
    printf 'general\toutput\t%s\n' "$OUTDIR"
    printf 'general\trun_name\t%s\n' "${NAME:-}"
    printf 'general\tconfig\t%s\n' "${CONFIG_USED:-none}"
    printf 'general\thost\t%s\n' "$(hostname 2>/dev/null || echo unknown)"
    printf 'general\tthreads\t%s\n' "${THREADS:-}"
    for m in $chain; do
      local keys=""
      case "$m" in
        basecalling) keys="KIT_NAME MULTIPLEXED DORADO_MODEL INCLUDE_UNCLASSIFIED KEEP_INTERMEDIATE DORADO_EXTRA DORADO_DUPLEX_EXTRA DORADO_DUPLEX_RETRY_EXTRA DORADO_DEMUX_EXTRA";;
        cleanreads)  keys="KIT_NAME MULTIPLEXED USE_PORECHOP MIN_Q MIN_LEN MIN_GC MAX_GC CLEAN_POOL";;
        blast)   keys="BLAST_DB BLAST_THREADS BLAST_MAX_TARGET_SEQS BLAST_EVALUE BLAST_EXTRA BEST_Q_PERCENT LONGEST_PERCENT RANDOM_PERCENT SUBSET_SEED";;
        MEGANise)    keys="MEGAN_DIR MEGAN_BLAST_MODE MEGAN_READS MEGAN_ASSIGN MEGAN_TAXA_OPTION MEGAN_READ_LEVEL MEGAN_SUMMARY MEGAN_SUMMARY_ARGS MEGAN_IMPORT_ARGS";;
        TrEase)   keys="BLAST_DB BEST_Q_PERCENT LONGEST_PERCENT RANDOM_PERCENT SUBSET_SEED PHY_FLANK_PERCENT PHY_MAX_GAP_PERCENT PHY_TREE_METHODS PHY_MERGE_SUPPORT PHY_BOOTSTRAP PHY_FASTME_MODEL RAXML_MODEL RAXML_BOOTSTRAP MRBAYES_NST MRBAYES_RATES MRBAYES_NGEN MRBAYES_BURNIN MRBAYES_NRUNS MRBAYES_NCHAINS MRBAYES_SAMPLEFREQ";;
        GENOMise)    keys="FLYE_READ_TYPE FLYE_ITERATIONS FLYE_META FLYE_THREADS FLYE_PER_FILE FLYE_EXTRA CONTAM_FASTA CONTAM_TAXA CONTAM_TAXDUMP CONTAM_MIN_MAPQ CONTAM_MIN_IDENTITY CONTAM_MIN_FRACTION KEEP_CONTAM_READS ASSEMBLE_ORGANELLES ORGANELLE_TAXON REF_MITO REF_CHLO ORGANELLE_MAX_REFS ORGANELLE_BAIT_MIN_FRAC ORGANELLE_BAIT_MIN_ALN ORGANELLE_EXCLUDE_MIN_FRAC ORGANELLE_EXCLUDE_MIN_IDENT GENOMISE_QUAST GENOMISE_GFASTATS GENOMISE_INSPECTOR GENOMISE_BUSCO BUSCO_LINEAGE QUAST_REFERENCE";;
      esac
      for k in $keys; do printf '%s\t%s\t%s\t%s\n' "${m//blast/MEGANise}" "$k" "${!k:-}" "${_RI_DEF[$k]-}"; done
    done
  } > "$out"
}

# the first useful line of a program's version output
_ver() {
  local v
  v="$( { timeout 30 "$@" 2>&1 || true; } | tr -d '\r' | grep -v '^[[:space:]]*$' | head -1 | cut -c1-90)"
  printf '%s' "${v:-unknown}"
}
_ver_grep() {  # _ver_grep PATTERN cmd...  -> first line matching PATTERN (case-insensitive)
  local pat="$1" v; shift
  v="$( { timeout 30 "$@" 2>&1 </dev/null || true; } | tr -d '\r' | grep -i -m1 -- "$pat" | cut -c1-90)"
  printf '%s' "${v:-unknown}"
}
# write_versions CHAIN   -> TSV on stdout: analysis_part, program, version, path, used_for
write_versions() {
  local chain=" $1 " p
  _row() {  # _row part program used_for versioncmd...
    local part="$1" prog="$2" used="$3" path v; shift 3
    path="$(command -v "$prog" 2>/dev/null || true)"
    case "$path" in "${ONT_SHIM_DIR:-/nonexistent}"/*) path="$(readlink "$path")";; esac
    [ -n "$path" ] || { printf '%s\t%s\tnot found\t-\t%s\n' "$part" "$prog" "$used"; return 0; }
    v="$("$@")"
    printf '%s\t%s\t%s\t%s\t%s\n' "$part" "$prog" "$v" "$path" "$used"
  }
  printf 'analysis_part\tprogram\tversion\tpath\tused_for\n'
  if [[ "$chain" == *" basecalling "* ]]; then
    _row basecalling "$DORADO_BIN" "basecalling, demultiplexing, duplex calling" _ver "$DORADO_BIN" --version
    _row basecalling samtools "BAM handling, read-ID lists" _ver samtools --version
    [ "${MULTIPLEXED,,}" = no ] || _row basecalling "$POD5_BIN" "pod5 subset per barcode" _ver "$POD5_BIN" --version
  fi
  if [[ "$chain" == *" cleanreads "* ]]; then
    _row cleanreads "$DORADO_BIN" "adapter / barcode trimming (demux, trim)" _ver "$DORADO_BIN" --version
    _row cleanreads samtools "BAM handling, removal of simplex parents" _ver samtools --version
    [ "$USE_PORECHOP" != 1 ] || _row cleanreads porechop "adapter clean-up" _ver porechop --version
    _row cleanreads NanoFilt "filtering by read Q, length and GC" _ver NanoFilt --version
  fi
  if [[ "$chain" == *" blast "* ]]; then _row MEGANise blastn "BLAST search of the reads (XML)" _ver blastn -version; fi
  if [[ "$chain" == *" MEGANise "* ]]; then
    _row MEGANise blastdbcmd "TaxIDs of the BLAST hits (acc2taxid.tsv)" _ver blastdbcmd -version
    if [ -n "${MEGAN_DIR:-}" ] && [ -x "$MEGAN_DIR/tools/blast2rma" ]; then
      printf 'MEGANise\tblast2rma (MEGAN)\t%s\t%s\t%s\n' "$(_ver "$MEGAN_DIR/tools/blast2rma" --version)" "$MEGAN_DIR/tools/blast2rma" "BLAST XML -> .rma6"
      printf 'MEGANise\trma2info (MEGAN)\t%s\t%s\t%s\n' "$(_ver "$MEGAN_DIR/tools/rma2info" --version)" "$MEGAN_DIR/tools/rma2info" "taxonomy summary of the .rma6 files"
    else printf 'MEGANise\tblast2rma (MEGAN)\tnot found\t-\tBLAST XML -> .rma6\n'; fi
  fi
  if [[ "$chain" == *" TrEase "* ]]; then
    _row TrEase blastn "best BLAST hit of every read" _ver blastn -version
    _row TrEase blastdbcmd "extraction of the hit regions" _ver blastdbcmd -version
    _row TrEase cd-hit-est "removal of identical / contained sequences" _ver_grep version cd-hit-est -h
    _row TrEase mafft "multiple sequence alignment" _ver mafft --version
    for p in ${PHY_TREE_METHODS//,/ }; do
      case "$p" in
        fastme)   _row TrEase fastme "tree: distance (minimum evolution), bootstrap" _ver fastme --version;;
        raxml-ng) _row TrEase raxml-ng "tree: maximum likelihood, bootstrap" _ver_grep 'RAxML-NG v' raxml-ng --version;;
        mrbayes)  _row TrEase mb "tree: Bayesian (MrBayes)" _ver_grep 'MrBayes v' bash -c 'echo "quit;" | mb';;
      esac
    done
  fi
  if [[ "$chain" == *" GENOMise "* ]]; then
    _row GENOMise flye "genome assembly and polishing" _ver flye --version
    if [ -n "${CONTAM_TAXA:-}" ]; then
      _row GENOMise blastn "contaminant taxa: BLAST of every read" _ver blastn -version
      _row GENOMise blastdbcmd "contaminant taxa: TaxIDs of the BLAST hits" _ver blastdbcmd -version
      if [ -n "${MEGAN_DIR:-}" ] && [ -x "$MEGAN_DIR/tools/blast2rma" ]; then
        printf 'GENOMise\tblast2rma (MEGAN)\t%s\t%s\t%s\n' "$(_ver "$MEGAN_DIR/tools/blast2rma" --version)" "$MEGAN_DIR/tools/blast2rma" "contaminant taxa: BLAST XML -> .rma6"
        printf 'GENOMise\trma2info (MEGAN)\t%s\t%s\t%s\n' "$(_ver "$MEGAN_DIR/tools/rma2info" --version)" "$MEGAN_DIR/tools/rma2info" "contaminant taxa: read -> taxon"
      else printf 'GENOMise\tblast2rma (MEGAN)\tnot found\t-\tcontaminant taxa: BLAST XML -> .rma6\n'; fi
    fi
    if [ -n "${CONTAM_FASTA:-}" ]; then _row GENOMise seqkit "contaminant read removal (removing the read IDs)" _ver seqkit version; fi
    if [ -n "${CONTAM_FASTA:-}" ] || [ "${ASSEMBLE_ORGANELLES:-0}" = 1 ]; then _row GENOMise minimap2 "$([ -n "${CONTAM_FASTA:-}" ] && echo 'contaminant read removal (--contam-fasta)')$([ -n "${CONTAM_FASTA:-}" ] && [ "${ASSEMBLE_ORGANELLES:-0}" = 1 ] && echo '; ')$([ "${ASSEMBLE_ORGANELLES:-0}" = 1 ] && echo 'organelle read baiting, read exclusion, comparison with references')" _ver minimap2 --version; fi
    [ "${GENOMISE_QUAST:-1}" != 1 ] || _row GENOMise quast.py "assembly statistics" _ver quast.py --version
    [ "${GENOMISE_GFASTATS:-1}" != 1 ] || _row GENOMise gfastats "assembly contiguity statistics" _ver gfastats --version
    [ "${GENOMISE_INSPECTOR:-1}" != 1 ] || _row GENOMise inspector.py "reference-free assembly error evaluation with reads" _ver inspector.py --version
    if [ "${GENOMISE_BUSCO:-1}" = 1 ]; then
      ( [ -z "${BUSCO_ENV_BIN:-}" ] || PATH="$BUSCO_ENV_BIN:$PATH"; _row GENOMise busco "gene-set completeness" _ver busco --version )
    fi
  fi
  _row report python3 "statistics and report" _ver python3 --version
  printf 'report\tmatplotlib\t%s\t-\tplots\n' "$(python3 -c 'import matplotlib; print("matplotlib", matplotlib.__version__)' 2>/dev/null || echo "not found")"
}
