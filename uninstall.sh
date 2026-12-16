#!/usr/bin/env bash
# ONTanalyzer uninstaller - removes what ./install.sh put on your computer. No root needed.
#
# REMOVES   everything install.sh created in the install folder (default: tools/):
#             env/ (conda env), env_busco/ (BUSCO's conda env), miniforge3/ (private Miniforge), pyenv/, dorado-*/, Porechop-*/,
#             samtools-*/, ncbi-blast-*/, megan/, and the programs that were downloaded/built there when conda could not provide them
#             (Flye-*, mafft-*, fastme-*, cd-hit-*, minimap2-*, raxml-ng-*, mrbayes-*, kraken2-*), downloaded archives, build logs,
#             environment.generated.yml, environment.busco.generated.yml
#           the NAMED conda environments, if you installed with --env-name NAME (NAME and NAME_busco)
#           the 'ONTanalyzer' link made by --link-bin (only if it really points to this package)
#           config/ONTanalyzer.conf   (use --keep-config to keep your settings)
# KEEPS     a BLAST database downloaded with --with-nt DIR (it is huge: delete that folder yourself if you want it gone),
#           Kraken2 databases and BUSCO datasets (they are never installed here), programs you pointed to with --<tool>-path,
#           your results (including downloaded organelle references inside them), and this package folder itself
#           (delete it yourself with `rm -rf <this folder>` as the last step)
set -uo pipefail

HERE="$(cd "$(dirname "$(readlink -f "${BASH_SOURCE[0]}")")" && pwd)"
PREFIX="$HERE/tools"; ENV_NAME=""; LINK=""; KEEP_CONFIG=0; YES=0; DRY=0; LINK_DIR=""

usage() { cat <<EOT
Usage: ./uninstall.sh [options]

  --dry-run          only list what would be removed
  --yes              do not ask for confirmation
  --keep-config      keep config/ONTanalyzer.conf
  --prefix DIR       the folder given to install.sh with --prefix   (default: $PREFIX)
  --env-name NAME    named conda environment given to install.sh with --env-name   (recorded automatically; NAME_busco is removed too)
  --link-bin DIR     folder given to install.sh with --link-bin                      (recorded automatically)
  -h, --help
EOT
}
while [ $# -gt 0 ]; do
  case "$1" in
    --dry-run) DRY=1; shift;; --yes|-y) YES=1; shift;; --keep-config) KEEP_CONFIG=1; shift;;
    --prefix) PREFIX="$(readlink -m "${2:?}")"; shift 2;;
    --env-name) ENV_NAME="${2:?}"; shift 2;;
    --link-bin) LINK_DIR="${2:?}"; shift 2;;
    -h|--help) usage; exit 0;;
    *) echo "unknown option: $1" >&2; usage >&2; exit 1;;
  esac
done

case "$PREFIX" in ""|/|"$HOME"|"$HOME"/) echo "refusing to work on '$PREFIX'" >&2; exit 1;; esac

# what install.sh recorded
REC="$PREFIX/.ONTanalyzer_install"
ENV_NAMES=()
[ -z "$ENV_NAME" ] || ENV_NAMES+=("$ENV_NAME" "${ENV_NAME}_busco")
if [ -f "$REC" ]; then
  while IFS= read -r e; do
    [ -n "$e" ] || continue
    case " ${ENV_NAMES[*]:-} " in *" $e "*) ;; *) ENV_NAMES+=("$e");; esac
  done < <(sed -n 's/^env_name=//p' "$REC")
  [ -n "$LINK" ] || LINK="$(sed -n 's/^link_bin=//p' "$REC" | tail -1)"
fi
[ -z "$LINK_DIR" ] || LINK="$LINK_DIR/ONTanalyzer"

# only the items install.sh creates - the folder may be shared with other things
ITEMS=()
shopt -s nullglob
for x in "$PREFIX"/env "$PREFIX"/env_busco "$PREFIX"/miniforge3 "$PREFIX"/miniforge.sh "$PREFIX"/pyenv "$PREFIX"/dorado-* "$PREFIX"/Porechop-* \
         "$PREFIX"/samtools-* "$PREFIX"/ncbi-blast-* "$PREFIX"/megan "$PREFIX"/MEGAN_Community_unix_*.sh \
         "$PREFIX"/Flye-* "$PREFIX"/mafft-* "$PREFIX"/fastme-* "$PREFIX"/cd-hit-* "$PREFIX"/minimap2-* "$PREFIX"/raxml-ng-* "$PREFIX"/mrbayes-* "$PREFIX"/kraken2-* \
         "$PREFIX"/build_*.log "$PREFIX"/environment.generated.yml "$PREFIX"/environment.busco.generated.yml "$REC"; do
  [ -e "$x" ] && ITEMS+=("$x")
done
shopt -u nullglob
CONF="$HERE/config/ONTanalyzer.conf"

# a conda able to remove a named environment
CONDA=""
if [ "${#ENV_NAMES[@]}" -gt 0 ]; then
  for c in mamba micromamba conda; do command -v "$c" >/dev/null 2>&1 && { CONDA="$(command -v "$c")"; break; }; done
  [ -n "$CONDA" ] || { [ -x "$PREFIX/miniforge3/bin/conda" ] && CONDA="$PREFIX/miniforge3/bin/conda"; }
fi
LINK_OK=0
[ -n "$LINK" ] && [ -L "$LINK" ] && [ "$(readlink -f "$LINK")" = "$(readlink -f "$HERE/bin/ONTanalyzer")" ] && LINK_OK=1

echo "ONTanalyzer uninstall"
echo "  package folder : $HERE   (not removed)"
echo "  install folder : $PREFIX"
echo
echo "Will remove:"
n=0
for x in "${ITEMS[@]+"${ITEMS[@]}"}"; do printf '  %-10s %s\n' "$(du -sh "$x" 2>/dev/null | cut -f1)" "$x"; n=$((n+1)); done
for e in "${ENV_NAMES[@]+"${ENV_NAMES[@]}"}"; do echo "  conda env  $e  (conda env remove -n $e${CONDA:+, using $CONDA})"; n=$((n+1)); done
[ "$LINK_OK" = 1 ] && { echo "  link       $LINK"; n=$((n+1)); }
[ "$KEEP_CONFIG" = 0 ] && [ -f "$CONF" ] && { echo "  config     $CONF"; n=$((n+1)); }
[ -n "$LINK" ] && [ "$LINK_OK" = 0 ] && echo "  (the link $LINK is missing or does not point to this package - left alone)"
[ "$n" -gt 0 ] || { echo "  nothing to remove."; exit 0; }
echo
echo "Not touched: programs you gave with --<tool>-path, a BLAST database from --with-nt, Kraken2 databases, BUSCO datasets, your result folders, this package folder."

[ "$DRY" = 0 ] || { echo; echo "(dry run - nothing was removed)"; exit 0; }
if [ "$YES" = 0 ]; then
  if [ -t 0 ]; then printf '\nRemove all of the above? [y/N] '; read -r a || a=""; case "${a,,}" in y|yes) ;; *) echo "cancelled."; exit 1;; esac
  else echo; echo "not a terminal - nothing removed. Rerun with --yes to confirm."; exit 1; fi
fi

rc=0
for e in "${ENV_NAMES[@]+"${ENV_NAMES[@]}"}"; do
  if [ -n "$CONDA" ]; then
    # an environment that was never created (e.g. NAME_busco after a failed solve) is not an error
    if "$CONDA" env list 2>/dev/null | awk '{print $1}' | grep -qx "$e"; then
      "$CONDA" env remove -n "$e" -y || { echo "could not remove conda env $e - remove it yourself: conda env remove -n $e" >&2; rc=1; }
    else echo "conda env $e does not exist - nothing to remove"; fi
  else echo "no conda found to remove the env '$e' - remove it yourself: conda env remove -n $e" >&2; rc=1; fi
done
for x in "${ITEMS[@]+"${ITEMS[@]}"}"; do rm -rf "$x" || rc=1; done
rmdir "$PREFIX" 2>/dev/null || true                    # only if now empty
[ "$LINK_OK" = 1 ] && rm -f "$LINK"
[ "$KEEP_CONFIG" = 0 ] && rm -f "$CONF"

echo
if [ "$rc" = 0 ]; then echo "Removed."; else echo "Removed, with the problems above."; fi
echo "To delete the package itself:  rm -rf '$HERE'"
echo "Not removed (shared caches): conda/pip package caches - 'conda clean --all' frees them; dorado models downloaded with 'dorado download' stay where you saved them."
exit "$rc"
