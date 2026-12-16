#!/usr/bin/env bash
# Tests of install.sh with a stand-in conda (mamba) and stand-in tools: no network, nothing is downloaded or built.
# Checks the choice "your executable / conda / skip", the config file, the BUSCO environment of its own, the install record and --dry-run.
set -u
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"; SRC="$HERE/.."
T=$(mktemp -d); trap '[ -n "${KEEP:-}" ] || rm -rf "$T"' EXIT
mkdir -p "$T/bin" "$T/own"
for t in mafft samtools minimap2 mb; do printf '#!/usr/bin/env bash\necho "%s own 1.0"\n' $t > "$T/own/$t"; chmod +x "$T/own/$t"; done
mkdir -p "$T/ownblast"; for t in blastn blastdbcmd update_blastdb.pl; do printf '#!/usr/bin/env bash\necho %s\n' $t > "$T/ownblast/$t"; chmod +x "$T/ownblast/$t"; done
cat > "$T/bin/mamba" <<STUB
#!/usr/bin/env bash
echo "mamba \$*" >> $T/calls.log
if [ "\$1" = env ] && { [ "\$2" = create ] || [ "\$2" = update ]; }; then
  [ -n "\${STUB_FAIL:-}" ] && { echo "stub: solver failed" >&2; exit 1; }
  [ -n "\${STUB_FAIL_BUSCO:-}" ] && grep -q busco "\${@: -1}" && { echo "stub: busco solver failed" >&2; exit 1; }
  while [ \$# -gt 0 ]; do case "\$1" in -p) d="\$2";; -n) d="$T/named_\$2";; -f) y="\$2";; esac; shift; done
  mkdir -p "\$d/bin"; cp "\$y" "$T/yaml.\$(basename "\$d")"
  printf '#!/usr/bin/env bash\nif [ "\$1" = -m ] && [ "\$2" = pip ]; then touch "\$(dirname "\$0")/pod5"; chmod +x "\$(dirname "\$0")/pod5"; fi\n' > "\$d/bin/python"; chmod +x "\$d/bin/python"
  for pkg in \$(grep -oE '^  - [A-Za-z0-9_.-]+' "\$y" | awk '{print \$2}'); do
    case "\$pkg" in python) continue;; blast) names="blastn blastdbcmd update_blastdb.pl";; nanofilt) names=NanoFilt;; cd-hit) names=cd-hit-est;;
      raxml-ng) names=raxml-ng;; mrbayes) names=mb;; quast) names=quast.py;; inspector) names=inspector.py;; *) names="\$pkg";; esac
    for n in \$names; do printf '#!/usr/bin/env bash\necho "\$n from conda"\n' > "\$d/bin/\$n"; chmod +x "\$d/bin/\$n"; done
  done
fi
exit 0
STUB
chmod +x "$T/bin/mamba"
for t in curl wget; do printf '#!/usr/bin/env bash\necho "%s $*" >> %s/downloads.log\nexit 22\n' $t "$T" > "$T/bin/$t"; chmod +x "$T/bin/$t"; done   # no real downloads
fail=0
ck() { if eval "$2"; then echo "  ok    $1"; else echo "  FAIL  $1"; fail=$((fail+1)); fi; }
run() {  # run NAME args...  (a fresh copy of the package so the real config is not touched)
  local n="$1"; shift; rm -rf "$T/b$n"; cp -r "$SRC" "$T/b$n"; rm -rf "$T/b$n/tools" "$T/b$n/config/ONTanalyzer.conf"
  : > "$T/calls.log"
  ( cd "$T/b$n" && PATH="$T/bin:/usr/bin:/bin" ./install.sh --prefix "$T/b$n/tools" --skip-tool dorado --skip-tool megan --skip-tool porechop "$@" > "$T/out$n.txt" 2>&1 ); echo "rc=$?" >> "$T/out$n.txt"
}

echo "A: conda ok; mafft, samtools, blast, minimap2 and mb given by the user"
run A --mafft-path "$T/own/mafft" --samtools-path "$T/own/samtools" --blast-path "$T/ownblast" --minimap2-path "$T/own/minimap2" --mrbayes-path "$T/own/mb"
CONF="$T/bA/config/ONTanalyzer.conf"; Y="$T/yaml.env"
ck "rc 0" 'grep -q "rc=0" $T/outA.txt'
ck "env yaml has no mafft/samtools/blast/minimap2/mrbayes" '! grep -qE "mafft|samtools|blast|minimap2|mrbayes" $Y'
ck "env yaml has flye fastme cd-hit nanofilt raxml-ng kraken2 quast gfastats inspector" 'for p in flye fastme cd-hit nanofilt raxml-ng kraken2 quast gfastats inspector; do grep -q "$p" $Y || exit 1; done'
ck "BUSCO is NOT in the main environment" '! grep -q busco $Y'
ck "BUSCO has its own environment (env_busco)" 'grep -q busco $T/yaml.env_busco && [ -x $T/bA/tools/env_busco/bin/busco ]'
ck "conf BUSCO_ENV_BIN" 'grep -qx "BUSCO_ENV_BIN=$T/bA/tools/env_busco/bin" $CONF'
ck "conf MAFFT_BIN / SAMTOOLS_BIN / MINIMAP2_BIN / MRBAYES_BIN = own" 'grep -qx "MAFFT_BIN=$T/own/mafft" $CONF && grep -qx "SAMTOOLS_BIN=$T/own/samtools" $CONF && grep -qx "MINIMAP2_BIN=$T/own/minimap2" $CONF && grep -qx "MRBAYES_BIN=$T/own/mb" $CONF'
ck "conf BLASTN/BLASTDBCMD/UPDATE_BLASTDB own" 'grep -qx "BLASTN_BIN=$T/ownblast/blastn" $CONF && grep -qx "BLASTDBCMD_BIN=$T/ownblast/blastdbcmd" $CONF && grep -qx "UPDATE_BLASTDB_BIN=$T/ownblast/update_blastdb.pl" $CONF'
for v in "FASTME_BIN:fastme" "CDHIT_BIN:cd-hit-est" "FLYE_BIN:flye" "NANOFILT_BIN:NanoFilt" "RAXMLNG_BIN:raxml-ng" "KRAKEN2_BIN:kraken2" "QUAST_BIN:quast.py" "GFASTATS_BIN:gfastats" "INSPECTOR_BIN:inspector.py"; do
  ck "conf ${v%%:*} from the environment" 'grep -qx "${v%%:*}=$T/bA/tools/env/bin/${v#*:}" $CONF'
done
ck "conf POD5_BIN (pip into env)" 'grep -qx "POD5_BIN=$T/bA/tools/env/bin/pod5" $CONF'
ck "conf ENV_BIN"               'grep -qx "ENV_BIN=$T/bA/tools/env/bin" $CONF'
ck "the config is still complete (example settings follow the managed block)" 'grep -q "MEGAN_ASSIGN" $CONF && grep -q "PHY_TREE_METHODS" $CONF'
ck "install record exists with the package folder" 'grep -qx "bundle=$T/bA" $T/bA/tools/.ONTanalyzer_install'
ck "BUSCO / Kraken2 databases are not downloaded (hint printed)" 'grep -q "kraken-db" $T/outA.txt && grep -qi "busco" $T/outA.txt'

echo "B: conda solve fails -> no crash, config written, problems listed"
STUB_FAIL=1 run B --skip-tool blast --skip-tool flye --skip-tool mafft --skip-tool fastme --skip-tool cdhit --skip-tool nanofilt --skip-tool pod5 --skip-tool samtools --skip-tool minimap2 --skip-tool raxmlng --skip-tool mrbayes --skip-tool kraken2 --skip-tool quast --skip-tool gfastats --skip-tool inspector
ck "rc 0" 'grep -q "rc=0" $T/outB.txt'
ck "conda failure reported as a problem" 'grep -q "conda environment creation failed" $T/outB.txt'
ck "BUSCO failure reported as a problem" 'grep -q "BUSCO environment could not be created" $T/outB.txt'
ck "config written anyway" '[ -f $T/bB/config/ONTanalyzer.conf ]'

echo "B2: only the BUSCO environment fails"
STUB_FAIL_BUSCO=1 run B2 --skip-tool pod5
ck "rc 0, the main environment is there" 'grep -q "rc=0" $T/outB2.txt && [ -x $T/bB2/tools/env/bin/flye ]'
ck "no BUSCO_ENV_BIN in the config; problem listed" '! grep -q "^BUSCO_ENV_BIN" $T/bB2/config/ONTanalyzer.conf && grep -q "BUSCO environment could not be created" $T/outB2.txt'

echo "C: --skip-tool for everything: nothing to install"
run C --skip-env --skip-busco --skip-tool blast --skip-tool flye --skip-tool mafft --skip-tool fastme --skip-tool cdhit --skip-tool nanofilt --skip-tool pod5 --skip-tool samtools --skip-tool minimap2 --skip-tool raxml-ng --skip-tool mrbayes --skip-tool kraken2 --skip-tool quast --skip-tool gfastats --skip-tool inspector
ck "rc 0" 'grep -q "rc=0" $T/outC.txt'
ck "no *_BIN lines" '! grep -qE "^[A-Z0-9]+_BIN=" $T/bC/config/ONTanalyzer.conf'

echo "C2: without conda, BUSCO is a clear problem; --busco-path is accepted"
run C2 --skip-env --skip-tool blast --skip-tool flye --skip-tool mafft --skip-tool fastme --skip-tool cdhit --skip-tool nanofilt --skip-tool pod5 --skip-tool samtools --skip-tool minimap2 --skip-tool raxml-ng --skip-tool mrbayes --skip-tool kraken2 --skip-tool quast --skip-tool gfastats --skip-tool inspector
ck "BUSCO needs conda: message" 'grep -q "BUSCO needs conda" $T/outC2.txt'
printf '#!/usr/bin/env bash\necho busco own\n' > "$T/own/busco"; chmod +x "$T/own/busco"
run C3 --skip-env --skip-tool blast --skip-tool flye --skip-tool mafft --skip-tool fastme --skip-tool cdhit --skip-tool nanofilt --skip-tool pod5 --skip-tool samtools --skip-tool minimap2 --skip-tool raxml-ng --skip-tool mrbayes --skip-tool kraken2 --skip-tool quast --skip-tool gfastats --skip-tool inspector --busco-path "$T/own/busco"
ck "conf BUSCO_BIN = own" 'grep -qx "BUSCO_BIN=$T/own/busco" $T/bC3/config/ONTanalyzer.conf'

echo "D: bad paths"
run D --mafft-path "$T/own/nonexistent"
ck "stops with a clear message" 'grep -q "mafft-path: not an executable" $T/outD.txt'
run D2 --blast-path "$T/own"
ck "blast folder without blastn rejected" 'grep -q "no executable blastn" $T/outD2.txt'
run D3 --raxml-ng-path "$T/own/nonexistent"
ck "raxml-ng path checked" 'grep -q "not an executable" $T/outD3.txt'

echo "E: dry run writes nothing"
run E --dry-run
ck "rc 0; no env, no yaml, no record" 'grep -q "rc=0" $T/outE.txt && [ ! -e $T/bE/tools/env ] && [ ! -e $T/bE/tools/environment.generated.yml ] && [ ! -e $T/bE/tools/.ONTanalyzer_install ]'

echo "F: unknown --skip-tool; tool names accepted"
run F --skip-tool nosuch
ck "rejected" 'grep -q "unknown tool" $T/outF.txt'
run F2 --skip-tool raxml-ng --skip-tool busco --skip-tool inspector --skip-tool gfastats --skip-tool quast --skip-tool kraken2 --skip-tool minimap2 --skip-tool mrbayes
ck "the new tool names are accepted" 'grep -q "rc=0" $T/outF2.txt && [ ! -e $T/bF2/tools/env_busco ] && ! grep -qE "raxml|mrbayes|kraken2|quast|inspector" $T/yaml.env'

echo "G: named environments (--env-name) and --link-bin are recorded"
run G --env-name myenv --link-bin "$T/linkdir" --skip-tool pod5
ck "named env + BUSCO env created by name" 'grep -q "env create" $T/calls.log && grep -q -- "-n myenv " $T/calls.log && grep -q -- "-n myenv_busco" $T/calls.log'
ck "record has both env names and the link" 'R=$T/bG/tools/.ONTanalyzer_install; grep -qx "env_name=myenv" $R && grep -qx "env_name=myenv_busco" $R && grep -qx "link_bin=$T/linkdir/ONTanalyzer" $R'
ck "link made" '[ -L $T/linkdir/ONTanalyzer ]'

echo; [ "$fail" = 0 ] && echo "ALL INSTALLER TESTS PASSED" || { echo "$fail INSTALLER TESTS FAILED"; exit 1; }
