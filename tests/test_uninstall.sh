#!/usr/bin/env bash
# install.sh + uninstall.sh with a stand-in conda (no network, no real tools): checks what is removed and what is kept
set -u
SRC="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"; T=$(mktemp -d); trap 'rm -rf "$T"' EXIT
mkdir -p "$T/bin" "$T/own" "$T/linkdir" "$T/shared"
for t in dorado porechop busco; do printf '#!/usr/bin/env bash\necho x\n' > "$T/own/$t"; chmod +x "$T/own/$t"; done
cat > "$T/bin/mamba" <<EOS
#!/usr/bin/env bash
echo "mamba \$*" >> $T/calls.log
if [ "\$1" = env ] && [ "\$2" = list ]; then echo "# conda environments:"; cat $T/envs 2>/dev/null; exit 0; fi
if [ "\$1" = env ] && { [ "\$2" = create ] || [ "\$2" = update ]; }; then
  while [ \$# -gt 0 ]; do case "\$1" in -p) d="\$2";; -n) d="$T/named_\$2"; echo "\$2  $T/named_\$2" >> $T/envs;; esac; shift; done
  [ -n "\${d:-}" ] && { mkdir -p "\$d/bin"; printf '#!/usr/bin/env bash\nexit 0\n' > "\$d/bin/python"; chmod +x "\$d/bin/python"; }
fi
exit 0
EOS
chmod +x "$T/bin/mamba"
for t in curl wget; do printf '#!/usr/bin/env bash\nexit 22\n' > "$T/bin/$t"; chmod +x "$T/bin/$t"; done   # no real downloads
fail=0; ck() { if eval "$2"; then echo "  ok    $1"; else echo "  FAIL  $1"; fail=$((fail+1)); fi; }
rm -rf "$T/b"; cp -r "$SRC" "$T/b"; rm -rf "$T/b/tools" "$T/b/config/ONTanalyzer.conf"
# shared install folder with a foreign file in it
mkdir -p "$T/shared/mytool"; echo keep > "$T/shared/mytool/f"
( cd "$T/b" && PATH="$T/bin:/usr/bin:/bin" ./install.sh --prefix "$T/shared" --env-name ont_test --dorado-path "$T/own/dorado" --porechop-path "$T/own/porechop" --skip-tool samtools --skip-tool nanofilt --skip-tool pod5 --skip-tool blast --skip-tool megan --skip-tool flye --skip-tool mafft --skip-tool fastme --skip-tool cdhit --skip-tool minimap2 --skip-tool raxmlng --skip-tool mrbayes --skip-tool kraken2 --skip-tool quast --skip-tool gfastats --skip-tool inspector --link-bin "$T/linkdir" >/dev/null 2>&1 )
mkdir -p "$T/shared/dorado-9.9-linux-x64/bin" "$T/shared/Porechop-0.2.4" "$T/shared/samtools-1.21" "$T/shared/ncbi-blast-2.16.0+/bin" "$T/shared/megan/tools" \
         "$T/shared/env_busco/bin" "$T/shared/minimap2-2.28" "$T/shared/raxml-ng-1.2.2" "$T/shared/mrbayes-3.2.7a" "$T/shared/kraken2-2.1.3" "$T/shared/Flye-2.9.5" "$T/shared/mafft-7.525"
echo keepdb > "$T/shared/mytool/db"; : > "$T/shared/build_samtools.log"; : > "$T/shared/build_mrbayes.log"; : > "$T/shared/environment.busco.generated.yml"
ck "record file written (both named environments, the link)" 'R=$T/shared/.ONTanalyzer_install; grep -qx "env_name=ont_test" $R && grep -qx "env_name=ont_test_busco" $R && grep -q "^link_bin=$T/linkdir/ONTanalyzer" $R'
ck "link made, config written" '[ -L $T/linkdir/ONTanalyzer ] && [ -f $T/b/config/ONTanalyzer.conf ]'
( cd "$T/b" && ./uninstall.sh --prefix "$T/shared" --dry-run > "$T/dry.txt" 2>&1 )
ck "dry run lists items and removes nothing" 'grep -q dorado-9.9 $T/dry.txt && grep -q "conda env  ont_test " $T/dry.txt && grep -q "conda env  ont_test_busco" $T/dry.txt && grep -q env_busco $T/dry.txt && [ -d $T/shared/dorado-9.9-linux-x64 ] && [ -L $T/linkdir/ONTanalyzer ]'
( cd "$T/b" && PATH="$T/bin:/usr/bin:/bin" ./uninstall.sh --prefix "$T/shared" < /dev/null > "$T/nt.txt" 2>&1 )
ck "non-interactive without --yes removes nothing" '[ -d $T/shared/dorado-9.9-linux-x64 ]'
: > "$T/calls.log"
( cd "$T/b" && PATH="$T/bin:/usr/bin:/bin" ./uninstall.sh --prefix "$T/shared" --yes > "$T/un.txt" 2>&1 ); echo "rc=$?" >> "$T/un.txt"
ck "rc 0" 'grep -q "rc=0" $T/un.txt'
ck "installer folders removed" 'for d in dorado-9.9-linux-x64 Porechop-0.2.4 samtools-1.21 "ncbi-blast-2.16.0+" megan env_busco minimap2-2.28 raxml-ng-1.2.2 mrbayes-3.2.7a kraken2-2.1.3 Flye-2.9.5 mafft-7.525 build_samtools.log build_mrbayes.log environment.busco.generated.yml .ONTanalyzer_install; do [ ! -e "$T/shared/$d" ] || { echo "still there: $d"; exit 1; }; done'
ck "foreign file in the shared folder untouched" '[ -f $T/shared/mytool/f ] && [ -f $T/shared/mytool/db ]'
ck "both named envs removed" 'grep -q "env remove -n ont_test -y" $T/calls.log && grep -q "env remove -n ont_test_busco -y" $T/calls.log'
ck "link and config removed" '[ ! -e $T/linkdir/ONTanalyzer ] && [ ! -e $T/b/config/ONTanalyzer.conf ]'
ck "user-given executables untouched" '[ -x $T/own/dorado ] && [ -x $T/own/porechop ] && [ -x $T/own/busco ]'
ck "package folder still there" '[ -x $T/b/bin/ONTanalyzer ]'
# default prefix, empty tools dir removed, keep-config, foreign link left alone, env that was never created
( cd "$T/b" && PATH="$T/bin:/usr/bin:/bin" ./install.sh --skip-tool samtools --skip-tool nanofilt --skip-tool pod5 --skip-tool blast --skip-tool megan --dorado-path "$T/own/dorado" --porechop-path "$T/own/porechop" --busco-path "$T/own/busco" >/dev/null 2>&1 )
mkdir -p "$T/b/tools/env/bin"; ln -sf /bin/ls "$T/linkdir/ONTanalyzer"
( cd "$T/b" && ./uninstall.sh --yes --keep-config --link-bin "$T/linkdir" > "$T/un2.txt" 2>&1 )
ck "default prefix: tools/ removed; --keep-config keeps the config" '[ ! -d $T/b/tools ] && [ -f $T/b/config/ONTanalyzer.conf ]'
ck "a link that points elsewhere is left alone" '[ -L $T/linkdir/ONTanalyzer ] && grep -q "left alone" $T/un2.txt'
( cd "$T/b" && PATH="$T/bin:/usr/bin:/bin" ./install.sh --prefix "$T/shared2" --env-name x1 --skip-tool samtools --skip-tool nanofilt --skip-tool pod5 --skip-tool blast --skip-tool megan --skip-tool dorado --skip-tool porechop >/dev/null 2>&1 )
: > "$T/envs"; : > "$T/calls.log"
( cd "$T/b" && PATH="$T/bin:/usr/bin:/bin" ./uninstall.sh --prefix "$T/shared2" --yes > "$T/un3.txt" 2>&1 ); rc=$?
ck "an environment that does not exist is not an error" '[ $rc = 0 ] && grep -q "does not exist" $T/un3.txt && ! grep -q "env remove" $T/calls.log'
( cd "$T/b" && ./uninstall.sh --prefix / --yes >/dev/null 2>&1 ); rc=$?; ck "refuses /" '[ $rc != 0 ]'
echo; [ "$fail" = 0 ] && echo "UNINSTALL TESTS PASSED" || { echo "$fail UNINSTALL TESTS FAILED"; exit 1; }
