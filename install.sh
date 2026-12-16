#!/usr/bin/env bash
# ONTanalyzer installer - no root needed.
# For EVERY program the pipelines use (samtools, NanoFilt, BLAST+, Flye, MAFFT, FastME, CD-HIT, RAxML-NG, MrBayes, pod5, minimap2, Kraken2,
# QUAST, gfastats, Inspector, BUSCO, Dorado, Porechop, MEGAN):
#   1. you give the path of an existing executable (--samtools-path, --mafft-path, ... see --help)  -> it is used, nothing is installed
#   2. otherwise it is downloaded and installed here (conda env in tools/env for most; BUSCO in its own env tools/env_busco; tools/<name>/ for the rest)
#   3. the path that ends up being used is written to config/ONTanalyzer.conf (SAMTOOLS_BIN=..., MAFFT_BIN=..., ...)
# Also:
#   * optionally downloads the NCBI NT BLAST database (MEGAN needs no mapping db: TaxIDs come from the BLAST database)
#   * ONTanalyzer adds the conda env, Dorado's bin/ and every configured executable to PATH at run time - nothing to export by hand
set -euo pipefail

HERE="$(cd "$(dirname "$(readlink -f "${BASH_SOURCE[0]}")")" && pwd)"
PREFIX="$HERE/tools"
ENV_NAME=""
DORADO_VERSION="2.1.1"
MEGAN_VERSION="6.25.10"
PORECHOP_VERSION="0.2.4"
# versions used when a tool has to be downloaded and built here (conda normally provides them; see "other tools" below)
BLAST_VERSION="2.16.0" SAMTOOLS_VERSION="1.21" FLYE_VERSION="2.9.5" MAFFT_VERSION="7.525" FASTME_VERSION="2.1.6.4" CDHIT_VERSION="4.8.1"
MINIMAP2_VERSION="2.28" RAXMLNG_VERSION="1.2.2" MRBAYES_VERSION="3.2.7a" KRAKEN2_VERSION="2.1.3"
TOOL_KEYS=(samtools nanofilt blast flye mafft fastme cdhit pod5 minimap2 raxmlng mrbayes kraken2 quast gfastats inspector)
declare -A UPATH=() TPATH=() SKIP=()     # UPATH: executable given by the user   TPATH: executable that will be used (-> config file)
DO_ENV=1 DO_PORECHOP=1 DO_DORADO=1 DO_MEGAN=1 DO_BUSCO=1 USER_BUSCO="" NT_DIR="" LINK_BIN="" DRY=0 INSTALL_MINIFORGE=0
USER_DORADO="" USER_MEGAN="" USER_PORECHOP="" PORECHOP_TARBALL=""
CONF_WRITTEN=0 PROBLEMS=()

DORADO_URL_BASE="https://cdn.oxfordnanoportal.com/software/analysis"
MEGAN_URL_BASE="https://software-ab.cs.uni-tuebingen.de/download/megan6"
MINIFORGE_URL="https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh"

usage() { cat <<EOF
Usage: ./install.sh [options]

Every program is either one you already have (give its path) or it is downloaded and installed here.

Use an existing program (no install; the path goes into config/ONTanalyzer.conf):
  --samtools-path FILE    samtools                --nanofilt-path FILE   NanoFilt
  --blast-path FILE|DIR   blastn, or the folder holding blastn + blastdbcmd (+ update_blastdb.pl)
  --flye-path FILE        flye                    --mafft-path FILE      mafft
  --fastme-path FILE      fastme                  --cdhit-path FILE      cd-hit-est
  --pod5-path FILE        pod5                    --dorado-path FILE     dorado
  --porechop-path FILE    porechop                --megan-dir DIR        MEGAN folder (the one containing tools/blast2rma)
  --minimap2-path FILE    minimap2 (GENOMise)     --kraken2-path FILE    kraken2 (GENOMise --exclude-bacteria)
  --quast-path FILE       quast.py                --gfastats-path FILE   gfastats
  --inspector-path FILE   inspector.py            --busco-path FILE      busco (otherwise it gets its own conda env <prefix>/env_busco)
  --raxml-ng-path FILE    raxml-ng (TrEase)    --mrbayes-path FILE    mb (MrBayes, TrEase)
  --skip-tool NAME        do not install NAME at all (samtools nanofilt blast flye mafft fastme cdhit pod5 minimap2 raxmlng mrbayes
                          kraken2 quast gfastats inspector busco dorado porechop megan; repeatable)

Where things go:
  --prefix DIR            where downloaded tools are placed        (default: $PREFIX)
  --env-name NAME         use a NAMED conda environment instead of <prefix>/env
  --install-miniforge     install Miniforge (conda) into <prefix>/miniforge3 if no conda/mamba is found (or the conda found is too old)
  --skip-env              no conda at all: tools found in PATH are used, the rest is downloaded and built directly into <prefix>
  --link-bin DIR          symlink 'ONTanalyzer' into DIR (e.g. ~/.local/bin)
  --with-nt DIR           also download the NCBI NT BLAST database into DIR   (very large: >300 GB)

Versions (used when a tool is downloaded):
  --dorado-version X.Y.Z   (default: $DORADO_VERSION)       --megan-version X.Y.Z   (default: $MEGAN_VERSION)
  --porechop-version X.Y.Z (default: $PORECHOP_VERSION)      --porechop-tarball FILE  (offline: Porechop source saved from GitHub)
  --blast-version $BLAST_VERSION  --samtools-version $SAMTOOLS_VERSION  --flye-version $FLYE_VERSION  --mafft-version $MAFFT_VERSION
  --fastme-version $FASTME_VERSION  --cdhit-version $CDHIT_VERSION  --minimap2-version $MINIMAP2_VERSION  --raxml-ng-version $RAXMLNG_VERSION
  --mrbayes-version $MRBAYES_VERSION  --kraken2-version $KRAKEN2_VERSION     (only used for tools that conda cannot provide)

  --skip-dorado | --skip-megan | --skip-pod5 | --skip-porechop | --skip-busco     (same as --skip-tool NAME)
  Kraken2 databases and BUSCO datasets are NOT installed here: a Kraken2 database is chosen per run (--kraken-db), BUSCO downloads its
  lineage dataset at first use (--busco-lineage / --busco-download-path). The NT database: --with-nt.
  --dry-run               show what would be done
  -h, --help
EOF
}

while [ $# -gt 0 ]; do
  case "$1" in
    --prefix) PREFIX="$(readlink -m "${2:?}")"; shift 2;;
    --env-name) ENV_NAME="${2:?}"; shift 2;;
    --dorado-version) DORADO_VERSION="${2:?}"; shift 2;;
    --megan-version) MEGAN_VERSION="${2:?}"; shift 2;;
    --install-miniforge) INSTALL_MINIFORGE=1; shift;;
    --with-mapping) warn "--with-mapping is obsolete: MEGAN no longer needs a mapping db (TaxIDs are read from the BLAST database)"; shift;;
    --mapping-url|--mapping-db) warn "$1 is obsolete and ignored: MEGAN no longer needs a mapping db"; shift 2;;
    --samtools-path) UPATH[samtools]="$(readlink -m "${2:?}")"; shift 2;;
    --nanofilt-path) UPATH[nanofilt]="$(readlink -m "${2:?}")"; shift 2;;
    --blast-path)    UPATH[blast]="$(readlink -m "${2:?}")"; shift 2;;
    --flye-path)     UPATH[flye]="$(readlink -m "${2:?}")"; shift 2;;
    --mafft-path)    UPATH[mafft]="$(readlink -m "${2:?}")"; shift 2;;
    --fastme-path)   UPATH[fastme]="$(readlink -m "${2:?}")"; shift 2;;
    --cdhit-path)    UPATH[cdhit]="$(readlink -m "${2:?}")"; shift 2;;
    --pod5-path)     UPATH[pod5]="$(readlink -m "${2:?}")"; shift 2;;
    --blast-version) BLAST_VERSION="${2:?}"; shift 2;;
    --samtools-version) SAMTOOLS_VERSION="${2:?}"; shift 2;;
    --flye-version)  FLYE_VERSION="${2:?}"; shift 2;;
    --mafft-version) MAFFT_VERSION="${2:?}"; shift 2;;
    --fastme-version) FASTME_VERSION="${2:?}"; shift 2;;
    --cdhit-version) CDHIT_VERSION="${2:?}"; shift 2;;
    --minimap2-version) MINIMAP2_VERSION="${2:?}"; shift 2;;
    --raxml-ng-version) RAXMLNG_VERSION="${2:?}"; shift 2;;
    --mrbayes-version) MRBAYES_VERSION="${2:?}"; shift 2;;
    --kraken2-version) KRAKEN2_VERSION="${2:?}"; shift 2;;
    --minimap2-path) UPATH[minimap2]="$(readlink -m "${2:?}")"; shift 2;;
    --kraken2-path)  UPATH[kraken2]="$(readlink -m "${2:?}")"; shift 2;;
    --quast-path)    UPATH[quast]="$(readlink -m "${2:?}")"; shift 2;;
    --gfastats-path) UPATH[gfastats]="$(readlink -m "${2:?}")"; shift 2;;
    --inspector-path) UPATH[inspector]="$(readlink -m "${2:?}")"; shift 2;;
    --raxml-ng-path) UPATH[raxmlng]="$(readlink -m "${2:?}")"; shift 2;;
    --mrbayes-path)  UPATH[mrbayes]="$(readlink -m "${2:?}")"; shift 2;;
    --busco-path)    USER_BUSCO="$(readlink -m "${2:?}")"; DO_BUSCO=0; shift 2;;
    --skip-busco)    DO_BUSCO=0; shift;;
    --skip-tool)
      case "${2:?}" in
        samtools|nanofilt|blast|flye|mafft|fastme|cdhit|pod5|minimap2|raxmlng|mrbayes|kraken2|quast|gfastats|inspector) SKIP["$2"]=1;;
        raxml-ng) SKIP[raxmlng]=1;;
        busco) DO_BUSCO=0;; dorado) DO_DORADO=0;; megan) DO_MEGAN=0;; porechop) DO_PORECHOP=0;;
        *) echo "--skip-tool: unknown tool '$2' (samtools nanofilt blast flye mafft fastme cdhit pod5 minimap2 raxmlng mrbayes kraken2 quast gfastats inspector busco dorado porechop megan)" >&2; exit 1;;
      esac; shift 2;;
    --dorado-path) USER_DORADO="$(readlink -m "${2:?}")"; DO_DORADO=0; shift 2;;
    --porechop-version) PORECHOP_VERSION="${2:?}"; shift 2;;
    --porechop-tarball) PORECHOP_TARBALL="$(readlink -m "${2:?}")"; shift 2;;
    --porechop-path) USER_PORECHOP="$(readlink -m "${2:?}")"; DO_PORECHOP=0; shift 2;;
    --skip-porechop) DO_PORECHOP=0; shift;;
    --megan-dir) USER_MEGAN="$(readlink -m "${2:?}")"; DO_MEGAN=0; shift 2;;
    --with-nt) NT_DIR="$(readlink -m "${2:?}")"; shift 2;;
    --link-bin) LINK_BIN="${2:?}"; shift 2;;
    --skip-env) DO_ENV=0; shift;;
    --skip-dorado) DO_DORADO=0; shift;;
    --skip-pod5) SKIP[pod5]=1; shift;;
    --skip-megan) DO_MEGAN=0; shift;;
    --dry-run) DRY=1; shift;;
    -h|--help) usage; exit 0;;
    *) echo "unknown option: $1" >&2; usage; exit 1;;
  esac
done

say()  { printf '\n\033[1m== %s\033[0m\n' "$*"; }
info() { printf '   %s\n' "$*"; }
warn() { printf '   WARNING: %s\n' "$*" >&2; }
die()  { printf 'ERROR: %s\n' "$*" >&2; exit 1; }
do_it() { if [ "$DRY" = 1 ]; then printf '   (dry run) %s\n' "$*"; else "$@"; fi; }

fetch() {  # fetch URL DEST   (dies on failure - for things that are required)
  local url="$1" dest="$2"
  if command -v curl >/dev/null 2>&1; then do_it curl -fL --retry 3 -o "$dest" "$url"
  elif command -v wget >/dev/null 2>&1; then do_it wget -O "$dest" "$url"
  else die "need curl or wget to download $url"; fi
}
try_fetch() {  # try_fetch URL DEST   (returns non-zero on failure, resumes partial downloads)
  local url="$1" dest="$2"
  if [ "$DRY" = 1 ]; then printf '   (dry run) download %s\n' "$url"; return 0; fi
  if command -v curl >/dev/null 2>&1; then curl -fL --retry 3 -C - -o "$dest" "$url"
  elif command -v wget >/dev/null 2>&1; then wget -c -O "$dest" "$url"
  else return 1; fi
}
problem() { warn "$*"; PROBLEMS+=("$*"); }

ENV_PREFIX=""
BUSCO_ENV_PREFIX=""
DORADO_DIR=""
MEGAN_DIR=""
PORECHOP_DIR=""
BLAST_DB=""

# ------------------------------------------------------------------ config file writer
write_config() {
  [ "$CONF_WRITTEN" = 0 ] || return 0
  CONF_WRITTEN=1
  # find an existing dorado / MEGAN when the installer did not download one
  DORADO_BIN_PATH=""
  if [ -n "$DORADO_DIR" ] && [ -x "$DORADO_DIR/bin/dorado" ]; then DORADO_BIN_PATH="$DORADO_DIR/bin/dorado"
  elif [ -n "$USER_DORADO" ]; then DORADO_BIN_PATH="$USER_DORADO"
  elif command -v dorado >/dev/null 2>&1; then DORADO_BIN_PATH="$(command -v dorado)"; fi
  PORECHOP_BIN_PATH=""
  if [ -n "$PORECHOP_DIR" ] && [ -x "$PORECHOP_DIR/bin/porechop" ]; then PORECHOP_BIN_PATH="$PORECHOP_DIR/bin/porechop"
  elif [ -n "$USER_PORECHOP" ]; then PORECHOP_BIN_PATH="$USER_PORECHOP"; fi
  MEGAN_HOME_FOUND=""
  if [ -n "$MEGAN_DIR" ] && [ -x "$MEGAN_DIR/tools/blast2rma" ]; then MEGAN_HOME_FOUND="$MEGAN_DIR"
  elif [ -n "$USER_MEGAN" ]; then MEGAN_HOME_FOUND="$USER_MEGAN"
  else
    for c in "$(command -v blast2rma 2>/dev/null | xargs -r dirname | xargs -r dirname)" "$HOME/megan" "$HOME/MEGAN" "/opt/megan" "/opt/MEGAN" ; do
      [ -n "$c" ] && [ -x "$c/tools/blast2rma" ] && { MEGAN_HOME_FOUND="$c"; break; }
    done
  fi
  local CONF="$HERE/config/ONTanalyzer.conf"
  local BEGIN="# >>> install.sh managed block (re-written on every install) >>>"
  local END="# <<< install.sh managed block <<<"
  local block="$BEGIN"$'\n'
  [ -n "$ENV_PREFIX" ]        && block+="ENV_BIN=$ENV_PREFIX/bin"$'\n'
  # one line per tool: the executable that will be used (yours, the conda env's, or the one installed here)
  local k v bdir
  for k in "${TOOL_KEYS[@]}"; do
    v="${TPATH[$k]:-}"; [ -n "$v" ] || continue
    case "$k" in
      samtools) block+="SAMTOOLS_BIN=$v"$'\n';;
      nanofilt) block+="NANOFILT_BIN=$v"$'\n';;
      blast)    bdir="$(dirname "$v")"; block+="BLASTN_BIN=$v"$'\n'
                [ -x "$bdir/blastdbcmd" ] && block+="BLASTDBCMD_BIN=$bdir/blastdbcmd"$'\n'
                [ -x "$bdir/update_blastdb.pl" ] && block+="UPDATE_BLASTDB_BIN=$bdir/update_blastdb.pl"$'\n';;
      flye)     block+="FLYE_BIN=$v"$'\n';;
      mafft)    block+="MAFFT_BIN=$v"$'\n';;
      fastme)   block+="FASTME_BIN=$v"$'\n';;
      cdhit)    block+="CDHIT_BIN=$v"$'\n';;
      pod5)     block+="POD5_BIN=$v"$'\n';;
      minimap2) block+="MINIMAP2_BIN=$v"$'\n';;
      raxmlng)  block+="RAXMLNG_BIN=$v"$'\n';;
      mrbayes)  block+="MRBAYES_BIN=$v"$'\n';;
      kraken2)  block+="KRAKEN2_BIN=$v"$'\n';;
      quast)    block+="QUAST_BIN=$v"$'\n';;
      gfastats) block+="GFASTATS_BIN=$v"$'\n';;
      inspector) block+="INSPECTOR_BIN=$v"$'\n';;
    esac
  done
  # BUSCO: its own conda environment (BUSCO's dependencies conflict with the rest) or the executable you gave
  if [ -n "$BUSCO_ENV_PREFIX" ] && [ -x "$BUSCO_ENV_PREFIX/bin/busco" ]; then block+="BUSCO_ENV_BIN=$BUSCO_ENV_PREFIX/bin"$'\n'
  elif [ -n "$USER_BUSCO" ]; then block+="BUSCO_BIN=$USER_BUSCO"$'\n'; fi
  [ -n "$DORADO_BIN_PATH" ]   && block+="DORADO_BIN=$DORADO_BIN_PATH"$'\n'
  [ -n "$PORECHOP_BIN_PATH" ] && block+="PORECHOP_BIN=$PORECHOP_BIN_PATH"$'\n'
  [ -n "$MEGAN_HOME_FOUND" ]  && block+="MEGAN_DIR=$MEGAN_HOME_FOUND"$'\n'
  [ -n "$BLAST_DB" ]          && block+="BLAST_DB=$BLAST_DB"$'\n'
  block+="$END"
  say "Writing config/ONTanalyzer.conf"
  if [ "$DRY" = 1 ]; then
    info "(dry run) would write this block to $CONF:"; printf '%s\n' "$block" | sed 's/^/      /'; return 0
  fi
  mkdir -p "$HERE/config"
  if [ -f "$CONF" ]; then
    # keep the user's own settings, replace only the managed block
    awk -v b="$BEGIN" -v e="$END" '$0==b{skip=1} !skip{print} $0==e{skip=0}' "$CONF" > "$CONF.tmp"
    { printf '%s\n' "$block"; cat "$CONF.tmp"; } > "$CONF"; rm -f "$CONF.tmp"
  else
    { printf '%s\n\n' "$block"; cat "$HERE/config/ONTanalyzer.conf.example"; } > "$CONF"
  fi
  info "wrote $CONF"
  for k in "${TOOL_KEYS[@]}"; do
    [ -n "${SKIP[$k]:-}" ] && continue
    [ -n "${TPATH[$k]:-}" ] && info "  $(printf '%-9s' "$k"): ${TPATH[$k]}" || info "  $(printf '%-9s' "$k"): NOT installed - rerun ./install.sh, or set its *_BIN in the config (see README)"
  done
  if [ -n "$BUSCO_ENV_PREFIX" ] && [ -x "$BUSCO_ENV_PREFIX/bin/busco" ]; then info "  busco    : $BUSCO_ENV_PREFIX/bin/busco (own conda environment)"
  elif [ -n "$USER_BUSCO" ]; then info "  busco    : $USER_BUSCO"
  elif [ "$DO_BUSCO" = 1 ]; then info "  busco    : NOT installed - rerun ./install.sh (needs conda), or give --busco-path"; fi
  [ -n "$DORADO_BIN_PATH" ]  && info "  dorado : $DORADO_BIN_PATH" || info "  dorado : not found - set DORADO_BIN=/path/to/dorado in the config"
  [ -n "$PORECHOP_BIN_PATH" ] && info "  porechop: $PORECHOP_BIN_PATH" || info "  porechop: not installed here - cleanreads will use any 'porechop' in PATH (or set PORECHOP_BIN / USE_PORECHOP=0)"
  [ -n "$MEGAN_HOME_FOUND" ] && info "  MEGAN  : $MEGAN_HOME_FOUND (blast2rma: $MEGAN_HOME_FOUND/tools/blast2rma)" || info "  MEGAN  : not found - set MEGAN_DIR=/path/to/megan in the config"
}
# whatever happens later (a failed download, an error), the config file gets written
trap 'write_config || true' EXIT


say "Pre-flight checks"
[ "$(uname -s)" = Linux ] || die "this installer is for Linux only"
ARCH="$(uname -m)"
[ "$ARCH" = x86_64 ] || warn "architecture is $ARCH - the Dorado/MEGAN downloads below are for x86_64; use --skip-dorado/--skip-megan and install matching builds yourself"
command -v tar >/dev/null || die "tar not found"
if command -v nvidia-smi >/dev/null 2>&1 && nvidia-smi -L >/dev/null 2>&1; then info "NVIDIA GPU: $(nvidia-smi -L | head -1)"
else warn "no NVIDIA GPU / driver detected - basecalling (module basecalling) needs one; the other modules do not"; fi
perl -Mthreads -Mthreads::shared -e1 2>/dev/null && info "perl with threads support: ok" \
  || warn "your perl has no threads support - module cleanreads (read selection) needs it (Debian/Ubuntu/RHEL perl normally has it)"
mkdir -p "$PREFIX"
# a small record of what was installed, used by ./uninstall.sh
INSTALL_RECORD="$PREFIX/.ONTanalyzer_install"
record() { if [ "$DRY" = 0 ]; then grep -qxF "$1" "$INSTALL_RECORD" 2>/dev/null || echo "$1" >> "$INSTALL_RECORD"; fi; return 0; }
record "bundle=$HERE"
[ -z "$ENV_NAME" ] || { record "env_name=$ENV_NAME"; record "env_name=${ENV_NAME}_busco"; }
info "tools will be placed in: $PREFIX"

# ------------------------------------------------------------------ helpers for the tools
tool_cmd() { case "$1" in samtools) echo samtools;; nanofilt) echo NanoFilt;; blast) echo blastn;; flye) echo flye;; mafft) echo mafft;;
                          fastme) echo fastme;; cdhit) echo cd-hit-est;; pod5) echo pod5;; minimap2) echo minimap2;; raxmlng) echo raxml-ng;;
                          mrbayes) echo mb;; kraken2) echo kraken2;; quast) echo quast.py;; gfastats) echo gfastats;; inspector) echo inspector.py;; esac; }
want() { [ -z "${UPATH[$1]:-}" ] && [ -z "${SKIP[$1]:-}" ]; }   # does this tool still have to be installed?

# check the executables the user gave
for k in "${TOOL_KEYS[@]}"; do
  [ -n "${UPATH[$k]:-}" ] || continue
  if [ "$k" = blast ]; then
    if [ -d "${UPATH[$k]}" ]; then UPATH[$k]="${UPATH[$k]}/blastn"; fi
    [ -x "${UPATH[$k]}" ] || die "--blast-path: no executable blastn at ${UPATH[$k]}"
    [ -x "$(dirname "${UPATH[$k]}")/blastdbcmd" ] || die "--blast-path: blastdbcmd not found next to ${UPATH[$k]} (give the folder that holds blastn and blastdbcmd)"
  else
    [ -f "${UPATH[$k]}" ] && [ -x "${UPATH[$k]}" ] || die "--$k-path: not an executable file: ${UPATH[$k]}"
  fi
done

# ------------------------------------------------------------------ conda env
ENV_PREFIX=""
CONDA=""
if [ "$DO_ENV" = 1 ]; then
  say "Conda environment (python + matplotlib, and every tool below that you did not give a path for)"
  for c in mamba micromamba conda; do command -v "$c" >/dev/null 2>&1 && { CONDA="$(command -v "$c")"; break; }; done
  if [ -z "$CONDA" ] && [ -x "$PREFIX/miniforge3/bin/conda" ]; then CONDA="$PREFIX/miniforge3/bin/conda"; fi
  if [ -z "$CONDA" ]; then
    if [ "$INSTALL_MINIFORGE" = 1 ]; then
      info "no conda/mamba found - installing Miniforge into $PREFIX/miniforge3"
      fetch "$MINIFORGE_URL" "$PREFIX/miniforge.sh"
      do_it bash "$PREFIX/miniforge.sh" -b -p "$PREFIX/miniforge3"
      CONDA="$PREFIX/miniforge3/bin/conda"
    else
      problem "conda/mamba not found - skipping the conda step; the tools are downloaded and built directly instead (slower, needs make + g++). To use conda: install Miniforge (https://github.com/conda-forge/miniforge) or rerun with --install-miniforge"
    fi
  fi
fi
if [ "$DO_ENV" = 1 ] && [ -n "$CONDA" ]; then
  info "using: $CONDA"
  # The classic conda solver can sit on "Solving environment" for HOURS with bioconda + conda-forge.
  # mamba/micromamba and conda >= 23.10 use the fast libmamba solver; older conda only if the plugin is there.
  SOLVER_ARGS=()
  if [ "$DRY" = 0 ]; then
    case "$(basename "$CONDA")" in
      mamba|micromamba) : ;;
      *)
        cver="$("$CONDA" --version 2>/dev/null | awk '{print $2}' || true)"
        if [ -n "$cver" ] && [ "$(printf '%s\n23.10.0\n' "$cver" | sort -V | head -1)" = "23.10.0" ]; then
          info "conda $cver: libmamba solver (default)"
        else
          chelp="$("$CONDA" env create --help 2>&1 || true)"; clist="$("$CONDA" list -n base 2>/dev/null || true)"
          if printf '%s\n' "$chelp" | grep -q -- '--solver' && printf '%s\n' "$clist" | grep -q '^conda-libmamba-solver'; then
            SOLVER_ARGS=(--solver libmamba); info "conda ${cver:-?}: using --solver libmamba"
          elif [ "$INSTALL_MINIFORGE" = 1 ]; then
            # the person's conda is old (classic solver) - use a private Miniforge (fast solver) and leave theirs alone
            if [ ! -x "$PREFIX/miniforge3/bin/conda" ]; then
              info "conda ${cver:-?} has the slow classic solver - installing a private Miniforge into $PREFIX/miniforge3 instead (your conda is not touched)"
              fetch "$MINIFORGE_URL" "$PREFIX/miniforge.sh"
              bash "$PREFIX/miniforge.sh" -b -p "$PREFIX/miniforge3" || die "Miniforge install failed - see the messages above"
            fi
            CONDA="$PREFIX/miniforge3/bin/conda"; info "using: $CONDA"
          else
            warn "conda ${cver:-?} has the slow classic solver: 'Solving environment' can take hours. Press Ctrl-C and rerun with --install-miniforge (private conda in tools/), or install mamba / conda-libmamba-solver / update conda (>= 23.10)."
          fi
        fi;;
    esac
  fi
  export CONDA_CHANNEL_PRIORITY=strict      # faster, and avoids mixing conda-forge / bioconda builds

  # the environment holds python + matplotlib and only the tools you did not supply yourself
  conda_pkgs=("python >=3.8" "matplotlib" "pip" "curl")
  want samtools && conda_pkgs+=("samtools >=1.17")
  want nanofilt && conda_pkgs+=("nanofilt")
  want blast    && conda_pkgs+=("blast >=2.14")
  want flye     && conda_pkgs+=("flye >=2.9")
  want mafft    && conda_pkgs+=("mafft")
  want fastme   && conda_pkgs+=("fastme")
  want cdhit    && conda_pkgs+=("cd-hit")
  want minimap2 && conda_pkgs+=("minimap2")
  want raxmlng  && conda_pkgs+=("raxml-ng")
  want mrbayes  && conda_pkgs+=("mrbayes")
  want kraken2  && conda_pkgs+=("kraken2")
  want quast    && conda_pkgs+=("quast")
  want gfastats && conda_pkgs+=("gfastats")
  want inspector && conda_pkgs+=("inspector")
  ENVFILE="$PREFIX/environment.generated.yml"
  if [ "$DRY" = 0 ]; then
    { echo "name: ${ENV_NAME:-ONTanalyzer}"; echo "channels:"; echo "  - conda-forge"; echo "  - bioconda"; echo "  - nodefaults"; echo "dependencies:"
      for p in "${conda_pkgs[@]}"; do echo "  - $p"; done; } > "$ENVFILE"
  fi
  info "packages: ${conda_pkgs[*]}"
  info "creating/updating the conda environment (solving takes a few minutes with a fast solver) ..."
  if [ -n "$ENV_NAME" ]; then ENV_ARGS=(-n "$ENV_NAME"); ENV_DIR=""; else ENV_DIR="$PREFIX/env"; ENV_ARGS=(-p "$ENV_DIR"); fi
  exists=0
  if [ -n "$ENV_DIR" ]; then
    if [ -x "$ENV_DIR/bin/python" ]; then exists=1; fi
  elif "$CONDA" env list 2>/dev/null | awk '{print $1}' | grep -qx "$ENV_NAME"; then exists=1; fi
  if [ "$exists" = 1 ]; then
    info "environment exists - updating"
    do_it "$CONDA" env update -y ${SOLVER_ARGS[@]+"${SOLVER_ARGS[@]}"} "${ENV_ARGS[@]}" -f "$ENVFILE" --prune \
      || problem "conda environment update failed (see above) - tools are taken from it where they exist, the rest is installed directly"
  else
    do_it "$CONDA" env create -y ${SOLVER_ARGS[@]+"${SOLVER_ARGS[@]}"} "${ENV_ARGS[@]}" -f "$ENVFILE" \
      || problem "conda environment creation failed (see above) - the tools are downloaded and installed directly instead"
  fi
  if [ "$DRY" = 0 ]; then
    if [ -n "$ENV_DIR" ]; then ENV_PREFIX="$ENV_DIR"
    else ENV_PREFIX="$("$CONDA" run -n "$ENV_NAME" bash -c 'echo "$CONDA_PREFIX"' 2>/dev/null | tail -1 || true)"; fi
    if [ -d "$ENV_PREFIX/bin" ] && [ -x "$ENV_PREFIX/bin/python" ]; then info "environment: $ENV_PREFIX"; else ENV_PREFIX=""; fi
  fi

  # BUSCO gets an environment of its own: its dependencies (python, augustus, hmmer, ...) often conflict with the tools above
  if [ "$DO_BUSCO" = 1 ]; then
    say "BUSCO (own conda environment)"
    BENVFILE="$PREFIX/environment.busco.generated.yml"
    if [ "$DRY" = 0 ]; then { echo "name: ${ENV_NAME:+${ENV_NAME}_}busco"; echo "channels:"; echo "  - conda-forge"; echo "  - bioconda"; echo "  - nodefaults"; echo "dependencies:"; echo "  - busco"; } > "$BENVFILE"; fi
    if [ -n "$ENV_NAME" ]; then BENV_ARGS=(-n "${ENV_NAME}_busco"); BENV_DIR=""; else BENV_DIR="$PREFIX/env_busco"; BENV_ARGS=(-p "$BENV_DIR"); fi
    bexists=0
    if [ -n "$BENV_DIR" ]; then [ -x "$BENV_DIR/bin/busco" ] && bexists=1
    elif "$CONDA" env list 2>/dev/null | awk '{print $1}' | grep -qx "${ENV_NAME}_busco"; then bexists=1; fi
    if [ "$bexists" = 1 ]; then info "BUSCO environment exists - updating"; bcmd=update; else info "creating the BUSCO environment (the BUSCO lineage datasets are downloaded by BUSCO at first use)"; bcmd=create; fi
    if do_it "$CONDA" env "$bcmd" -y ${SOLVER_ARGS[@]+"${SOLVER_ARGS[@]}"} "${BENV_ARGS[@]}" -f "$BENVFILE"; then
      if [ "$DRY" = 0 ]; then
        if [ -n "$BENV_DIR" ]; then BUSCO_ENV_PREFIX="$BENV_DIR"
        else BUSCO_ENV_PREFIX="$("$CONDA" run -n "${ENV_NAME}_busco" bash -c 'echo "$CONDA_PREFIX"' 2>/dev/null | tail -1 || true)"; fi
        [ -x "$BUSCO_ENV_PREFIX/bin/busco" ] && info "busco: $BUSCO_ENV_PREFIX/bin/busco" || { BUSCO_ENV_PREFIX=""; problem "BUSCO environment was created but has no 'busco' - rerun ./install.sh or give --busco-path"; }
      fi
    else problem "BUSCO environment could not be created (see above) - GENOMise runs without BUSCO (--skip-busco), or give --busco-path /path/to/busco"; fi
  fi
else
  if [ "$DO_BUSCO" = 1 ]; then problem "BUSCO needs conda (its dependencies are installed with it) - rerun with --install-miniforge, or give --busco-path /path/to/busco, or use GENOMise --skip-busco"; fi
fi

# ------------------------------------------------------------------ the other tools: yours, from conda, or downloaded
# order for every tool: 1. the executable you gave (--<tool>-path)   2. the conda environment above
#                       3. already in PATH (only with --skip-env)    4. downloaded and built / unpacked into <prefix> (best effort)
need_cc() {  # need_cc NAME : make + a C/C++ compiler
  command -v make >/dev/null 2>&1 && command -v g++ >/dev/null 2>&1 && command -v gcc >/dev/null 2>&1 && return 0
  problem "$1 has to be built from source and needs make + gcc/g++ (apt install build-essential / yum groupinstall 'Development Tools'). Or install $1 yourself and give --$2-path"
  return 1
}
unpack() { mkdir -p "$2" && tar -xf "$1" -C "$2" --strip-components=1; }   # unpack TARBALL DIR
py_for_pip() {   # a python that pip can install into: the conda env's, else a private venv in <prefix>/pyenv
  if [ -n "$ENV_PREFIX" ] && [ -x "$ENV_PREFIX/bin/python" ]; then echo "$ENV_PREFIX/bin/python"; return 0; fi
  if [ ! -x "$PREFIX/pyenv/bin/python" ]; then python3 -m venv "$PREFIX/pyenv" >&2 || return 1; fi
  echo "$PREFIX/pyenv/bin/python"
}
fb_pip() {       # fb_pip KEY PIP-PACKAGE COMMAND
  local py; py="$(py_for_pip)" || { problem "$3: python3 with venv/pip is needed to install it - install python3-venv, or give --$1-path"; return 1; }
  if "$py" -m pip install --upgrade "$2" >&2 && [ -x "$(dirname "$py")/$3" ]; then TPATH[$1]="$(dirname "$py")/$3"
  else problem "$3: 'pip install $2' failed (see above) - give --$1-path /path/to/$3"; return 1; fi
}
fb_pod5()     { fb_pip pod5 pod5 pod5; }
fb_nanofilt() { fb_pip nanofilt NanoFilt NanoFilt; }
fb_quast()    { fb_pip quast quast quast.py; }
fb_gfastats() { problem "gfastats: not available from conda here and no download rule - conda install -c bioconda gfastats, or give --gfastats-path (GENOMise runs without it: --skip-gfastats)"; return 1; }
fb_inspector() { problem "inspector.py: not available from conda here - conda install -c bioconda inspector (https://github.com/ChongLab/Inspector), or give --inspector-path (GENOMise: --skip-inspector)"; return 1; }
fb_minimap2() {  # precompiled binary from the minimap2 release page
  local d="$PREFIX/minimap2-$MINIMAP2_VERSION" tb="$PREFIX/minimap2-$MINIMAP2_VERSION.tar.bz2"
  if [ ! -x "$d/minimap2" ]; then
    [ "$ARCH" = x86_64 ] || { problem "minimap2: the download is for x86_64 only - give --minimap2-path"; return 1; }
    try_fetch "https://github.com/lh3/minimap2/releases/download/v$MINIMAP2_VERSION/minimap2-${MINIMAP2_VERSION}_x64-linux.tar.bz2" "$tb" \
      || { problem "minimap2 download failed - check --minimap2-version or give --minimap2-path"; return 1; }
    rm -rf "$d"; unpack "$tb" "$d" || { problem "minimap2 unpack failed - give --minimap2-path"; return 1; }; rm -f "$tb"
  fi
  TPATH[minimap2]="$d/minimap2"
}
fb_raxmlng() {   # precompiled binary from the RAxML-NG release page
  local d="$PREFIX/raxml-ng-$RAXMLNG_VERSION" zp="$PREFIX/raxml-ng-$RAXMLNG_VERSION.zip"
  if [ ! -x "$d/raxml-ng" ]; then
    [ "$ARCH" = x86_64 ] || { problem "raxml-ng: the download is for x86_64 only - give --raxml-ng-path"; return 1; }
    try_fetch "https://github.com/amkozlov/raxml-ng/releases/download/$RAXMLNG_VERSION/raxml-ng_v${RAXMLNG_VERSION}_linux_x86_64.zip" "$zp" \
      || { problem "RAxML-NG download failed - check --raxml-ng-version or give --raxml-ng-path"; return 1; }
    rm -rf "$d"; mkdir -p "$d"
    python3 -m zipfile -e "$zp" "$d" >/dev/null 2>&1 || { problem "RAxML-NG unzip failed - give --raxml-ng-path"; return 1; }
    chmod +x "$d/raxml-ng" 2>/dev/null || true; rm -f "$zp"
  fi
  [ -x "$d/raxml-ng" ] || { problem "RAxML-NG: no raxml-ng in the downloaded archive - give --raxml-ng-path"; return 1; }
  TPATH[raxmlng]="$d/raxml-ng"
}
fb_mrbayes() {   # built from source (without BEAGLE / MPI)
  local d="$PREFIX/mrbayes-$MRBAYES_VERSION" tb="$PREFIX/mrbayes-$MRBAYES_VERSION.tar.gz" src
  if [ ! -x "$d/bin/mb" ]; then
    need_cc MrBayes mrbayes || return 1
    try_fetch "https://github.com/NBISweden/MrBayes/archive/refs/tags/v$MRBAYES_VERSION.tar.gz" "$tb" \
      || { problem "MrBayes download failed - check --mrbayes-version or give --mrbayes-path"; return 1; }
    src="$d.src"; rm -rf "$src" "$d"; unpack "$tb" "$src" || { problem "MrBayes unpack failed"; return 1; }
    if ( cd "$src/src" && { [ -x ./configure ] || autoconf; } && ./configure --with-beagle=no --enable-mpi=no --prefix="$d" && make -j"$(nproc 2>/dev/null || echo 2)" ) >"$PREFIX/build_mrbayes.log" 2>&1 \
       && mkdir -p "$d/bin" && cp "$src/src/mb" "$d/bin/mb"; then rm -rf "$src" "$tb"
    else tail -5 "$PREFIX/build_mrbayes.log" >&2; problem "MrBayes build failed (log: $PREFIX/build_mrbayes.log; needs autoconf, make, g++) - install it with conda (bioconda mrbayes) or give --mrbayes-path"; return 1; fi
  fi
  TPATH[mrbayes]="$d/bin/mb"
}
fb_kraken2() {   # built from source with Kraken2's own install script
  local d="$PREFIX/kraken2-$KRAKEN2_VERSION" tb="$PREFIX/kraken2-$KRAKEN2_VERSION.tar.gz" src
  if [ ! -x "$d/bin/kraken2" ]; then
    need_cc Kraken2 kraken2 || return 1
    try_fetch "https://github.com/DerrickWood/kraken2/archive/refs/tags/v$KRAKEN2_VERSION.tar.gz" "$tb" \
      || { problem "Kraken2 download failed - check --kraken2-version or give --kraken2-path"; return 1; }
    src="$d.src"; rm -rf "$src" "$d"; unpack "$tb" "$src" || { problem "Kraken2 unpack failed"; return 1; }
    if ( cd "$src" && ./install_kraken2.sh "$d/bin" ) >"$PREFIX/build_kraken2.log" 2>&1; then rm -rf "$src" "$tb"
    else tail -5 "$PREFIX/build_kraken2.log" >&2; problem "Kraken2 build failed (log: $PREFIX/build_kraken2.log) - install it with conda (bioconda kraken2) or give --kraken2-path"; return 1; fi
  fi
  TPATH[kraken2]="$d/bin/kraken2"
}
fb_blast() {     # precompiled binaries from NCBI
  local d="$PREFIX/ncbi-blast-$BLAST_VERSION" tb="$PREFIX/ncbi-blast-$BLAST_VERSION.tar.gz"
  if [ ! -x "$d/bin/blastn" ]; then
    [ "$ARCH" = x86_64 ] || { problem "BLAST+: the download is for x86_64 only - give --blast-path"; return 1; }
    try_fetch "https://ftp.ncbi.nlm.nih.gov/blast/executables/blast+/$BLAST_VERSION/ncbi-blast-$BLAST_VERSION+-x64-linux.tar.gz" "$tb" \
      || { problem "BLAST+ download failed - check --blast-version (https://ftp.ncbi.nlm.nih.gov/blast/executables/blast+/) or give --blast-path"; return 1; }
    rm -rf "$d"; unpack "$tb" "$d" || { problem "BLAST+ unpack failed - give --blast-path"; return 1; }; rm -f "$tb"
  fi
  TPATH[blast]="$d/bin/blastn"
}
fb_samtools() {
  local d="$PREFIX/samtools-$SAMTOOLS_VERSION" tb="$PREFIX/samtools-$SAMTOOLS_VERSION.tar.bz2" src
  if [ ! -x "$d/bin/samtools" ]; then
    need_cc samtools samtools || return 1
    try_fetch "https://github.com/samtools/samtools/releases/download/$SAMTOOLS_VERSION/samtools-$SAMTOOLS_VERSION.tar.bz2" "$tb" \
      || { problem "samtools download failed - give --samtools-path"; return 1; }
    src="$d.src"; rm -rf "$src" "$d"; unpack "$tb" "$src" || { problem "samtools unpack failed"; return 1; }
    if ( cd "$src" && { ./configure --prefix="$d" --without-curses || ./configure --prefix="$d" --without-curses --disable-bz2 --disable-lzma; } \
         && make -j"$(nproc 2>/dev/null || echo 2)" && make install ) >"$PREFIX/build_samtools.log" 2>&1; then rm -rf "$src" "$tb"
    else tail -5 "$PREFIX/build_samtools.log" >&2; problem "samtools build failed (log: $PREFIX/build_samtools.log; it needs the zlib development files: apt install zlib1g-dev / yum install zlib-devel) - or give --samtools-path"; return 1; fi
  fi
  TPATH[samtools]="$d/bin/samtools"
}
fb_cdhit() {
  local d="$PREFIX/cd-hit-$CDHIT_VERSION" tb="$PREFIX/cd-hit-$CDHIT_VERSION.tar.gz" src got=0 u
  if [ ! -x "$d/bin/cd-hit-est" ]; then
    need_cc CD-HIT cdhit || return 1
    for u in "https://github.com/weizhongli/cdhit/releases/download/V$CDHIT_VERSION/cd-hit-v$CDHIT_VERSION-2019-0228.tar.gz" \
             "https://github.com/weizhongli/cdhit/archive/refs/tags/V$CDHIT_VERSION.tar.gz"; do
      try_fetch "$u" "$tb" && { got=1; break; }
    done
    [ "$got" = 1 ] || { problem "CD-HIT download failed - give --cdhit-path"; return 1; }
    src="$d.src"; rm -rf "$src" "$d"; unpack "$tb" "$src" || { problem "CD-HIT unpack failed"; return 1; }
    if ( cd "$src" && make ) >"$PREFIX/build_cd-hit.log" 2>&1 && mkdir -p "$d/bin" && cp "$src/cd-hit-est" "$src/cd-hit" "$d/bin/"; then rm -rf "$src" "$tb"
    else tail -5 "$PREFIX/build_cd-hit.log" >&2; problem "CD-HIT build failed (log: $PREFIX/build_cd-hit.log) - give --cdhit-path"; return 1; fi
  fi
  TPATH[cdhit]="$d/bin/cd-hit-est"
}
fb_mafft() {
  local d="$PREFIX/mafft-$MAFFT_VERSION" tb="$PREFIX/mafft-$MAFFT_VERSION.tgz" src
  if [ ! -x "$d/bin/mafft" ]; then
    need_cc MAFFT mafft || return 1
    try_fetch "https://mafft.cbrc.jp/alignment/software/mafft-$MAFFT_VERSION-without-extensions-src.tgz" "$tb" \
      || { problem "MAFFT download failed - check --mafft-version (https://mafft.cbrc.jp/alignment/software/source.html) or give --mafft-path"; return 1; }
    src="$d.src"; rm -rf "$src" "$d"; unpack "$tb" "$src" || { problem "MAFFT unpack failed"; return 1; }
    if ( cd "$src/core" && make clean && make PREFIX="$d" && make PREFIX="$d" install ) >"$PREFIX/build_mafft.log" 2>&1; then rm -rf "$src" "$tb"
    else tail -5 "$PREFIX/build_mafft.log" >&2; problem "MAFFT build failed (log: $PREFIX/build_mafft.log) - give --mafft-path"; return 1; fi
  fi
  TPATH[mafft]="$d/bin/mafft"
}
fb_fastme() {    # best effort: FastME moved to GitLab; if this fails use conda (bioconda) or --fastme-path
  local d="$PREFIX/fastme-$FASTME_VERSION" tb="$PREFIX/fastme-$FASTME_VERSION.tar.gz" src got=0 u
  if [ ! -x "$d/bin/fastme" ]; then
    need_cc FastME fastme || return 1
    for u in "https://gite.lirmm.fr/atgc/FastME/-/archive/v$FASTME_VERSION/FastME-v$FASTME_VERSION.tar.gz" \
             "https://gite.lirmm.fr/atgc/FastME/-/archive/$FASTME_VERSION/FastME-$FASTME_VERSION.tar.gz" \
             "http://www.atgc-montpellier.fr/download/sources/fastme/fastme-$FASTME_VERSION.tar.gz"; do
      try_fetch "$u" "$tb" && { got=1; break; }
    done
    [ "$got" = 1 ] || { problem "FastME download failed - get it from http://www.atgc-montpellier.fr/fastme/ (or: conda install -c bioconda fastme) and give --fastme-path"; return 1; }
    src="$d.src"; rm -rf "$src" "$d"; unpack "$tb" "$src" || { problem "FastME unpack failed"; return 1; }
    if ( cd "$src" && { [ -x ./configure ] || autoreconf -fi; } && ./configure --prefix="$d" && make && make install ) >"$PREFIX/build_fastme.log" 2>&1; then rm -rf "$src" "$tb"
    else tail -5 "$PREFIX/build_fastme.log" >&2; problem "FastME build failed (log: $PREFIX/build_fastme.log) - install it with conda (bioconda) or give --fastme-path"; return 1; fi
  fi
  TPATH[fastme]="$d/bin/fastme"
}
fb_flye() {      # built in place (make) and started through a small launcher, like Porechop
  local d="$PREFIX/Flye-$FLYE_VERSION" tb="$PREFIX/Flye-$FLYE_VERSION.tar.gz"
  if [ ! -x "$d/.launcher/flye" ]; then
    need_cc Flye flye || return 1
    command -v python3 >/dev/null 2>&1 || { problem "Flye needs python3 - give --flye-path"; return 1; }
    try_fetch "https://github.com/mikolmogorov/Flye/archive/refs/tags/$FLYE_VERSION.tar.gz" "$tb" \
      || { problem "Flye download failed - check --flye-version or give --flye-path"; return 1; }
    rm -rf "$d"; unpack "$tb" "$d" || { problem "Flye unpack failed"; return 1; }
    if ( cd "$d" && make -j"$(nproc 2>/dev/null || echo 2)" ) >"$PREFIX/build_flye.log" 2>&1; then
      mkdir -p "$d/.launcher"
      printf '#!/usr/bin/env bash\nexec "${FLYE_PYTHON:-python3}" "%s/bin/flye" "$@"\n' "$d" > "$d/.launcher/flye"; chmod +x "$d/.launcher/flye"
      rm -f "$tb"
    else tail -5 "$PREFIX/build_flye.log" >&2; problem "Flye build failed (log: $PREFIX/build_flye.log; it needs python3, make, g++ and zlib-dev) - or give --flye-path"; return 1; fi
  fi
  if ! "$d/.launcher/flye" --version >/dev/null 2>&1; then problem "Flye was built but does not start ($d/.launcher/flye --version) - give --flye-path"; return 1; fi
  TPATH[flye]="$d/.launcher/flye"
}

resolve_tool() {  # resolve_tool KEY  ->  TPATH[KEY]
  local k="$1" c; c="$(tool_cmd "$k")"
  if [ -n "${SKIP[$k]:-}" ]; then info "$c: skipped (--skip-tool $k)"; return 0; fi
  if [ -n "${UPATH[$k]:-}" ]; then TPATH[$k]="${UPATH[$k]}"; info "$c: your executable ${UPATH[$k]}"; return 0; fi
  if [ -n "$ENV_PREFIX" ] && [ -x "$ENV_PREFIX/bin/$c" ]; then TPATH[$k]="$ENV_PREFIX/bin/$c"; info "$c: $ENV_PREFIX/bin/$c (conda environment)"; return 0; fi
  if [ "$DO_ENV" = 0 ] && command -v "$c" >/dev/null 2>&1; then TPATH[$k]="$(command -v "$c")"; info "$c: found in PATH: ${TPATH[$k]}"; return 0; fi
  if [ "$DRY" = 1 ]; then info "(dry run) $c would be installed (conda environment, else downloaded into $PREFIX)"; return 0; fi
  info "$c: not provided by conda - downloading and installing it into $PREFIX"
  "fb_$k" || true
  [ -z "${TPATH[$k]:-}" ] || info "$c: ${TPATH[$k]}"
}

say "Tools: samtools, NanoFilt, BLAST+, Flye, MAFFT, FastME, CD-HIT, pod5, minimap2, RAxML-NG, MrBayes, Kraken2, QUAST, gfastats, Inspector"
for k in "${TOOL_KEYS[@]}"; do resolve_tool "$k"; done

# ------------------------------------------------------------------ Dorado
DORADO_DIR=""
if [ "$DO_DORADO" = 1 ]; then
  say "Dorado $DORADO_VERSION (Oxford Nanopore Technologies)"
  info "Dorado is distributed by Oxford Nanopore under the ONT Public License; it is downloaded from the official ONT site, not bundled."
  D="dorado-${DORADO_VERSION}-linux-x64"
  if [ -x "$PREFIX/$D/bin/dorado" ]; then info "already installed: $PREFIX/$D"
  else
    if try_fetch "$DORADO_URL_BASE/$D.tar.gz" "$PREFIX/$D.tar.gz" && { [ "$DRY" = 1 ] || tar -xzf "$PREFIX/$D.tar.gz" -C "$PREFIX"; }; then
      rm -f "$PREFIX/$D.tar.gz"
    else
      problem "Dorado download/extract failed - continuing. Install dorado yourself and set DORADO_BIN in the config (or rerun with --dorado-path /path/to/dorado)."
    fi
  fi
  DORADO_DIR="$PREFIX/$D"
  [ "$DRY" = 1 ] || [ -x "$DORADO_DIR/bin/dorado" ] || { DORADO_DIR=""; problem "dorado not found after install - check --dorado-version (releases: https://github.com/nanoporetech/dorado/releases)"; }
fi

# ------------------------------------------------------------------ Porechop (downloaded and built here, NOT from conda)
PORECHOP_DIR=""
if [ "$DO_PORECHOP" = 1 ]; then
  say "Porechop $PORECHOP_VERSION (rrwick/Porechop, built from source into $PREFIX)"
  D="Porechop-$PORECHOP_VERSION"; PD="$PREFIX/$D"
  if [ -x "$PD/bin/porechop" ] && "$PD/bin/porechop" --version >/dev/null 2>&1; then info "already installed: $PD"
  else
    mkdir -p "$PREFIX"
    tb="$PREFIX/$D.tar.gz"; got=0
    if [ -n "$PORECHOP_TARBALL" ]; then [ -s "$PORECHOP_TARBALL" ] && { tb="$PORECHOP_TARBALL"; got=1; } || problem "--porechop-tarball $PORECHOP_TARBALL not found"
    else
      for u in "https://github.com/rrwick/Porechop/archive/refs/tags/v$PORECHOP_VERSION.tar.gz" "https://github.com/rrwick/Porechop/archive/v$PORECHOP_VERSION.tar.gz"; do
        if try_fetch "$u" "$tb"; then got=1; break; fi
      done
      [ "$got" = 1 ] || problem "Porechop download failed - continuing. Save https://github.com/rrwick/Porechop/releases/tag/v$PORECHOP_VERSION (source code .tar.gz) and rerun with --porechop-tarball FILE --skip-env --skip-dorado --skip-megan"
    fi
    if [ "$got" = 1 ]; then
      if [ "$DRY" = 1 ]; then info "(dry run) unpack, make, create $PD/bin/porechop"
      elif ! command -v g++ >/dev/null 2>&1; then
        problem "Porechop needs a C++ compiler (g++ >= 4.9.1) to build and none was found. Install one (e.g. apt install g++ / yum install gcc-c++ / conda install -c conda-forge gxx_linux-64), then rerun with --skip-env --skip-dorado --skip-megan"
      else
        rm -rf "$PD"; mkdir -p "$PD"
        if tar -xzf "$tb" -C "$PD" --strip-components=1 && ( cd "$PD" && make ); then
          mkdir -p "$PD/bin"
          # a launcher that runs Porechop straight from its folder (no pip / setuptools / pkg_resources involved)
          printf '#!/usr/bin/env bash\nexec "${PORECHOP_PYTHON:-python3}" "%s/porechop-runner.py" "$@"\n' "$PD" > "$PD/bin/porechop"
          chmod +x "$PD/bin/porechop"
        else problem "Porechop unpack/build failed - see the messages above. You need g++ with C++14 support; or rerun with --porechop-path /path/to/porechop"; fi
      fi
      [ "$tb" != "$PREFIX/$D.tar.gz" ] || rm -f "$tb"
    fi
  fi
  PORECHOP_DIR="$PD"
  if [ "$DRY" = 1 ]; then :
  elif [ -x "$PD/bin/porechop" ] && PATH="${ENV_PREFIX:+$ENV_PREFIX/bin:}$PATH" "$PD/bin/porechop" --version >/dev/null 2>&1; then info "porechop works: $PD/bin/porechop"
  else PORECHOP_DIR=""; problem "porechop is not usable (see above). cleanreads can run without it:  --set USE_PORECHOP=0   (or fix and rerun ./install.sh --skip-env --skip-dorado --skip-megan)"; fi
fi

# ------------------------------------------------------------------ MEGAN
MEGAN_DIR=""
if [ "$DO_MEGAN" = 1 ]; then
  say "MEGAN Community Edition $MEGAN_VERSION"
  MEGAN_DIR="$PREFIX/megan"
  if [ -x "$MEGAN_DIR/tools/blast2rma" ]; then info "already installed: $MEGAN_DIR"
  else
    I="MEGAN_Community_unix_${MEGAN_VERSION//./_}.sh"
    if try_fetch "$MEGAN_URL_BASE/$I" "$PREFIX/$I"; then
      [ "$DRY" = 1 ] || chmod +x "$PREFIX/$I"
      info "running the MEGAN installer unattended"
      if [ "$DRY" = 1 ]; then info "(dry run) sh $PREFIX/$I -q -dir $MEGAN_DIR"
      elif ! sh "$PREFIX/$I" -q -dir "$MEGAN_DIR"; then
        problem "unattended MEGAN install failed. Run it by hand:  sh $PREFIX/$I -c   and choose the folder: $MEGAN_DIR"
      fi
    else
      problem "MEGAN download failed - continuing. Install MEGAN yourself and set MEGAN_DIR in the config (or rerun with --megan-dir /path/to/megan)."
    fi
  fi
  [ "$DRY" = 1 ] || [ -x "$MEGAN_DIR/tools/blast2rma" ] || { problem "$MEGAN_DIR/tools/blast2rma not found yet - fix this before running megan"; MEGAN_DIR=""; }
fi

# ------------------------------------------------------------------ NT
BLAST_DB=""
if [ -n "$NT_DIR" ]; then
  say "NCBI NT database -> $NT_DIR   (this is huge and takes hours)"
  UPD=""; [ -z "${TPATH[blast]:-}" ] || UPD="$(dirname "${TPATH[blast]}")/update_blastdb.pl"
  [ -x "$UPD" ] || UPD="$(command -v update_blastdb.pl 2>/dev/null || true)"
  [ -n "$UPD" ] || [ "$DRY" = 1 ] || die "--with-nt needs update_blastdb.pl (part of BLAST+; none was installed or found)"
  mkdir -p "$NT_DIR"
  if ( cd "$NT_DIR" && PATH="$(dirname "${TPATH[blast]:-/usr/bin/x}"):$PATH" do_it "${UPD:-update_blastdb.pl}" --decompress --num_threads 8 nt ); then
    BLAST_DB="$NT_DIR/nt"
  else
    problem "NT download did not finish - continuing. Rerun with --with-nt $NT_DIR to resume, or set BLAST_DB in the config."
    BLAST_DB="$NT_DIR/nt"
  fi
fi

if [ -n "$LINK_BIN" ]; then
  mkdir -p "$LINK_BIN"; do_it ln -sf "$HERE/bin/ONTanalyzer" "$LINK_BIN/ONTanalyzer"
  record "link_bin=$LINK_BIN/ONTanalyzer"
  info "linked: $LINK_BIN/ONTanalyzer  (make sure $LINK_BIN is in your PATH)"
fi

write_config
if [ ${#PROBLEMS[@]} -gt 0 ]; then
  say "Installed, but with ${#PROBLEMS[@]} problem(s) to fix"
  for p in "${PROBLEMS[@]}"; do info "- $p"; done
else
  say "Done"
fi
say "Next steps"
CONF="$HERE/config/ONTanalyzer.conf"
info "1. Edit $CONF and set:"
[ -n "$BLAST_DB" ]   || info "     BLAST_DB=/path/to/nt                      (local NCBI NT; or rerun with --with-nt DIR)"
info "     (KIT_NAME can also be given per run with --kit; MIN_Q, MIN_LEN, BLAST_THREADS ... are optional)"
info "2. Check the installation:   $HERE/bin/ONTanalyzer check"
info "3. Run:                      $HERE/bin/ONTanalyzer basecalling-cleanreads-MEGANise -i /path/to/pod5 -o /path/to/results --kit SQK-NBD114-24 --blast-db /path/to/nt"
info "   GENOMise (assembly): --exclude-bacteria needs a Kraken2 database (--kraken-db DIR); --assemble-organelles needs --organelle-taxon NAME and/or --ref-mito / --ref-chlo;"
info "                        BUSCO downloads its lineage dataset on first use (--busco-lineage fungi_odb10, or auto-lineage)."
if [ "$DRY" = 0 ]; then "$HERE/bin/ONTanalyzer" check || true; fi
