#!/usr/bin/env bash
# help.sh - the --help / -h texts of ONTanalyzer (sourced by bin/ONTanalyzer)
#
#   ONTanalyzer --help                         the whole program: modules, workflows, options that every part understands
#   ONTanalyzer --help-all                     everything: the main page followed by the page of every module and workflow
#   ONTanalyzer <module> --help                basecalling | cleanreads | MEGANise | TrEase | GENOMise
#   ONTanalyzer <workflow> --help              basecalling-cleanreads-MEGANise, cleanreads-MEGANise, basecalling-cleanreads-GENOMise,
#                                              basecalling-cleanreads-TrEase, basecalling-cleanreads
#   ONTanalyzer <package name> --help          MEGANiseONT, GENOMiseONT, ONTrEase, ONT2cleanDuplex (= the workflows above)
#   ONTanalyzer check|report|workflows --help
#
# A page lists ONLY what belongs to it: the options every part understands (-i -o -n -c -t ...), the options of the modules
# in that part (a workflow = the options of its modules, one section per module), and nothing else.

# ---- small helpers ------------------------------------------------------------------------------------------------
_first_of() { set -- $1; case "$1" in blast) printf MEGANise;; *) printf '%s' "$1";; esac; }                       # first word of a chain
_in_chain() { case " $1 " in *" $2 "*) return 0;; esac; return 1; }  # _in_chain "a b c" b

# the module sections that belong to a chain (blast + MEGANise = one section MEGANise)
_sections() {
  local m out=""
  for m in $1; do
    case "$m" in blast) m=MEGANise;; esac
    case " $out " in *" $m "*) ;; *) out+="${out:+ }$m";; esac
  done
  printf '%s' "$out"
}

# ---- what a module does (one paragraph each) ----------------------------------------------------------------------
_about() {
  case "$1" in
    basecalling) cat <<'EOF'
  pod5 folder -> duplex BAM per barcode (or for the whole run) + duplex count table
    multiplexing kit : dorado basecaller --kit-name -> dorado demux -> pod5 subset per barcode -> dorado duplex
    other kits       : dorado duplex on the whole run
EOF
    ;;
    cleanreads) cat <<'EOF'
  duplex BAM/FASTQ -> clean FASTQ + FASTA + a report of the reads left after every step
    remove simplex reads that contributed to duplex reads -> dorado demux again (multiplexed) or dorado trim --no-trim-primers
    (not multiplexed) -> porechop -> NanoFilt (average Q, length, GC) -> rename the reads
EOF
    ;;
    MEGANise) cat <<'EOF'
  FASTA/FASTQ -> blastn against a local database (e.g. NT) -> BLAST XML -> .rma6 files for MEGAN (number of reads per taxon,
  long-read LCA) with a read-count check. BLAST XML files you already have as input: the BLAST search is skipped and only the
  MEGAN import runs. --blast-only stops after the BLAST XML.
EOF
    ;;
    TrEase) cat <<'EOF'
  FASTA/FASTQ -> best BLAST hit of every read -> hit regions extracted (oriented, +5 % flanks) -> all queries + hits ->
  redundancy removed -> MAFFT alignment -> tree(s): FastME (default), RAxML-NG, MrBayes. With more than one method the support
  values of all trees are written onto the first tree.
EOF
    ;;
    GENOMise) cat <<'EOF'
  FASTA/FASTQ -> removal of contaminant reads (optional) -> organelle assembly (optional) -> genome assembly with Flye
  (+ polishing) -> assembly quality reports (QUAST, gfastats, Inspector, BUSCO)
EOF
    ;;
  esac
}

# ---- -i / -o -------------------------------------------------------------------------------------------------------
_opt_input() {   # $1 = first module of the chain
  local al
  case "$1" in basecalling) al="--pod5";; cleanreads) al="--bam --fastq";; MEGANise) al="--fasta --fastq --xml --xml-dir";; *) al="--fasta --fastq";; esac
  printf '  -i, --input PATH      input of the first module (%s)   (also: %s)\n' "$1" "$al"
  case "$1" in
    basecalling) cat <<'EOF'
                          a pod5 folder, or a parent folder: every folder (any depth) that holds .pod5 files is analysed on its own
EOF
    ;;
    cleanreads) cat <<'EOF'
                          one BAM/FASTQ file (= 1 sample); or a folder with BAM/FASTQ files (1 sample per file; a nested folder
                          with files = 1 sample). unclassified*, *_fail and *_skip are left out
EOF
    ;;
    MEGANise) cat <<'EOF'
                          one FASTA/FASTQ file, or a folder of them (FASTQ is converted to FASTA);
                          or BLAST XML file(s) = import only (then --fasta-dir: the FASTA the XML was made from)
EOF
    ;;
    TrEase) cat <<'EOF'
                          one FASTA/FASTQ file, or a folder of them (one tree per file)
EOF
    ;;
    GENOMise) cat <<'EOF'
                          one FASTA/FASTQ file; or a folder of them (assembled together, or one by one with --flye-per-file)
EOF
    ;;
  esac
  [ "$1" = basecalling ] || echo "                        Without -i a module takes the output of the previous module from -o OUTDIR (see: ONTanalyzer --help)."
}
_opt_output() {  # $1 = chain
  local m dirs=""
  for m in $1; do
    case "$m" in
      basecalling) dirs+=" 01_basecalling";; cleanreads) dirs+=" 02_cleanreads";; blast) dirs+=" 03_MEGANise/blast_xml";;
      MEGANise) dirs+=" 03_MEGANise";; GENOMise) dirs+=" 03_GENOMise";; TrEase) dirs+=" 03_TrEase";;
    esac
  done
  if [ "$1" = GENOMise ]; then
    echo "  -o, --outdir DIR      output folder: the assemblies are written directly into it (<outdir>/<sample>/); in a chain they go to"
    echo "                        <outdir>/03_GENOMise. Without -o: ./GENOMise_out (./metaGENOMise_out with --meta)"
  else
    echo "  -o, --outdir DIR      output folder; creates in it:${dirs} logs"
  fi
}
_opt_common() {  # $1 = chain
  _opt_input "$(_first_of "$1")"
  _opt_output "$1"
  cat <<'EOF'
  -n, --name NAME       run name used in file names (default: name of the output folder; nested folders: NAME_<folder path>)
  -c, --config FILE     config file (default: ./ONTanalyzer.conf, ~/.config/ONTanalyzer/ONTanalyzer.conf, <bundle>/config/ONTanalyzer.conf)
  -t, --threads N       threads (default: all cores)
EOF
}
_opt_general() {
  cat <<'EOF'
  --set KEY=VALUE       override any config setting for this run (one KEY=VALUE per --set), e.g. --set MEGAN_READS=short
  --no-report           do not write the HTML report at the end
  --force               redo work even if outputs already exist
  --dry-run             show what would be run, change nothing
  -h, --help            this page            (--option=value is accepted everywhere)
EOF
}

# ---- nested folders ------------------------------------------------------------------------------------------------
_opt_nested() {  # $1 = chain
  local first; first="$(_first_of "$1")"
  if [ "$first" = basecalling ]; then
    cat <<'EOF'
  --include-fail-skip   also analyse folders called *_fail / *_skip (left out by default, like hidden folders)
  (--flat and --pool are not available when the run starts with basecalling: every folder that holds .pod5 files is analysed
   on its own. They work from cleanreads on, e.g. ONTanalyzer cleanreads --help)
EOF
  else
    cat <<'EOF'
  --flat                no splitting of a nested input folder: ONE run, results together in OUTDIR (a folder with sub-folders =
                        one sample per sub-folder; GENOMise: one assembly per sub-folder)
EOF
    if _in_chain "$1" cleanreads || _in_chain "$1" GENOMise; then
      echo "  --pool                merge the reads of the files into ONE sample (with --flat: the reads of all folders)"
    fi
    echo "  --include-fail-skip   also analyse folders called *_fail / *_skip (left out by default, like hidden folders)"
  fi
}
_nested_text() {  # $1 = first module
  if [ "$1" = basecalling ]; then
    cat <<'EOF'
  Give a folder with sub-folders and EVERY folder (any depth) that directly holds .pod5 files is analysed on its own. Its results
  go to OUTDIR/<path below -i>/; every result folder holds input_path.txt and OUTDIR/unit_map.tsv lists input folder -> result
  folder -> status. A failing folder does not stop the others (exit status 1); rerun to resume. OUTDIR also gets
  combined_read_statistics.tsv and combined_report.html over all folders.
EOF
  else
    cat <<'EOF'
  Give a folder with sub-folders and EVERY folder (any depth) that directly holds the input files is analysed on its own. Its
  results go to OUTDIR/<path below -i>/; every result folder holds input_path.txt and OUTDIR/unit_map.tsv lists input folder ->
  result folder -> status. A failing folder does not stop the others (exit status 1); rerun to resume. OUTDIR also gets
  combined_read_statistics.tsv and combined_report.html over all folders. --flat gives the old behaviour (one run).
EOF
  fi
}

# ---- options of the modules ---------------------------------------------------------------------------------------
_opt_kit() {
  cat <<'EOF'
  --kit NAME            sequencing kit, e.g. SQK-NBD114-24 (or KIT_NAME in the config). Required: it decides whether the run is
                        multiplexed (barcoded)
  --multiplexed yes|no  override the kit lookup. A kit that is not in the built-in list makes ONTanalyzer ask.
EOF
}
_opt_basecalling() {
  cat <<'EOF'
  --model NAME          dorado model: sup (default), hac, fast, or a path to a model
  --keep-intermediate   keep the simplex calls, demux BAMs and pod5 subsets
  --include-unclassified  also run duplex on the unclassified reads
  More (config file or --set KEY=VALUE): DORADO_EXTRA, DORADO_DUPLEX_EXTRA, DORADO_DEMUX_EXTRA = extra dorado options
EOF
}
_opt_cleanreads() {
  cat <<'EOF'
  --min-q N             minimum average read Q (default 20)       Q of a read = error-probability based, never an arithmetic mean
  --min-len N           minimum read length (default 1000)
  More (config file or --set KEY=VALUE): USE_PORECHOP=0 (skip porechop), MIN_GC, MAX_GC (default 0.01 / 0.99)
EOF
}
_opt_blastdb() {  # $1 = chain
  echo "  --blast-db PATH       BLAST database, e.g. /db/nt                      (required)"
  echo "  --blast-threads N     blastn threads (default 4)"
}
_opt_subset() {  # $1 = chain
  cat <<'EOF'
  Which reads are blasted. Use at most ONE of:
    --bestQ-percent N     the best N % by mean read quality   (FASTQ input only)
    --longest-percent N   the longest N % of the reads        (FASTA or FASTQ)
    --random-percent N    a random N % of the reads           (FASTA or FASTQ)       --seed N  (default 1)
EOF
  if _in_chain "$1" MEGANise; then echo "    Default without any of them: a random 10 % of the reads."
  else echo "    Default without any of them: all reads."; fi
}
_opt_meganise() {
  cat <<'EOF'
  --blast-only          stop after the BLAST XML files (no MEGAN import)
  --assign readCount|alignedBases   what MEGAN counts per taxon (default readCount = number of reads)
  --fasta-dir DIR       folder with the query FASTA files (default: the FASTA made by cleanreads / the BLAST step);
                        needed when the input is BLAST XML
  MEGAN itself: MEGAN_DIR in the config file (the folder with tools/blast2rma); more via --set, e.g. MEGAN_READS=short
EOF
}
_opt_trease() {
  cat <<'EOF'
  --tree LIST           (alias --tree-methods) fastme (default), raxml-ng, mrbayes - comma list, e.g. fastme,raxml-ng,mrbayes. The FIRST gives the topology
                        of the merged-support tree; the trees stay as the programs wrote them
  --no-merge-support    do not write the merged-support tree (default: written when more than one method is used)
  --bootstrap N         FastME / RAxML-NG bootstrap replicates (default 1000; 0 = none)
  --fastme-model T|4|K|J|p|L   FastME distance model (default T = TN93)
  --raxml-model M       RAxML-NG model (default GTR+I+G)
  --mrbayes-ngen N      MrBayes generations (default 5000000)          --mrbayes-burnin F   (default 0.30; 30 = percent also works)
  --max-gap-percent N   after cropping the MSA to the first query, remove sequences with more than N % gaps (default 80)
  --flank-percent N     subject sequence kept on each side of the hit, % of query length (default 5)
EOF
}
_opt_genomise_flye() {
  cat <<'EOF'
  Assembly (Flye):
    --flye-reads nano-hq (default) | nano-raw | nano-corr          --flye-iterations N   polishing iterations (default 3)
    --meta                metagenome mode of Flye (default off)    --flye-threads N      (default: -t if given, else 12)
    --flye-per-file       every file of a folder is assembled on its own instead of all together
    Extra Flye options: --set FLYE_EXTRA="--genome-size 100m --asm-coverage 40"       (-t / --flye-threads also drive minimap2,
    QUAST, Inspector and BUSCO)
EOF
}
_opt_genomise_contam() {
  cat <<'EOF'
  Removal of contaminant reads before the assembly (two ways, they can be combined; order: FASTA, taxa, organelles):
    --contam-fasta FILE   FASTA with the contaminant genomes: minimap2 -x map-ont, a read is removed if the hits (MAPQ and identity
                          as below) cover >= 50 % of it. Needs minimap2 and seqkit. The IDs of the removed reads and a table per
                          contaminant sequence are written to <sample>/contamination/
      --contam-min-mapq N       minimum mapping quality of a hit (default 20)
      --contam-min-identity F   minimum identity = matches / alignment length (default 0.85; 0 = no identity filter, then minimap2
                                runs without -c, which is faster)
      --contam-min-fraction F   fraction of the read that the hits must cover (default 0.5)
      --keep-contam-reads       also save the removed reads (<sample>/contamination/contaminant_reads.<fastq|fasta>.gz)
    --contam-taxa LIST    contaminant taxa, names or TaxIDs separated by commas, e.g. "Bacteria,Homo sapiens,9606": blastn of EVERY
                          read against --blast-db (slow!), MEGAN assignment (long-read LCA); reads assigned to one of the taxa or to
                          anything below them are removed (reads MEGAN assigns higher up, e.g. 'cellular organisms', stay).
                          Needs --blast-db, MEGAN_DIR (config) and the NCBI taxonomy: online (Entrez) or --taxdump DIR
      --taxdump DIR             NCBI taxonomy dump (unpacked taxdump.tar.gz: nodes.dmp, names.dmp): no internet needed
      --blast-db PATH, --blast-threads N   the BLAST database and blastn threads used by --contam-taxa
EOF
}
_opt_genomise_organelles() {
  cat <<'EOF'
  Organelles first (mitochondrion / plastid):
    --assemble-organelles    assemble the organelles first (sub-folder organelles/), remove their reads, assemble the rest.
                             Needs references: --organelle-taxon and/or --ref-mito / --ref-chlo
    --organelle-taxon X      NCBI taxon (name or TaxID): download the RefSeq organelle genomes of that taxon as references
    --ref-mito FILE / --ref-chlo FILE   your own mitochondrial / chloroplast reference (can be combined with --organelle-taxon);
                             the assembled organelle is compared with it afterwards
    --organelle-max-refs N   most references downloaded per organelle type (default 20)
    --organelle-cache DIR    where the downloaded references are kept (default: <output>/organelle_references)
EOF
}
_opt_genomise_qc() {
  cat <<'EOF'
  Assembly quality (QUAST, gfastats, Inspector, BUSCO):
    --busco-lineage NAME     BUSCO dataset, the full name, e.g. fungi_odb10 or stramenopiles_odb10; without it BUSCO runs --auto-lineage
    --busco-download-path DIR   where BUSCO keeps its datasets          --reference FILE    reference for QUAST
    --skip-quast  --skip-gfastats  --skip-inspector  --skip-busco
EOF
}

# ---- one page: HELP_PAGE TITLE ALIASES CHAIN ------------------------------------------------------------------------
# $1 title, $2 alias text, $3 chain (modules, in order), $4 the name to type
_page() {
  local title="$1" aka="$2" chain="$3" first secs s n=0
  first="$(_first_of "$chain")"; secs="$(_sections "$chain")"; for s in $secs; do n=$((n + 1)); done
  echo "ONTanalyzer $VERSION - $title"
  [ -z "$aka" ] || echo "$aka"
  echo
  echo "USAGE"
  echo "  ONTanalyzer ${4:-$title} -i INPUT -o OUTDIR [options]"
  echo "  ONTanalyzer ${4:-$title} --help"
  echo
  echo "WHAT IT DOES"
  if [ "$n" -gt 1 ]; then
    echo "  the modules run one after the other, the output of one is the input of the next:  $(echo "$secs" | sed 's/ / -> /g')"
  fi
  for s in $secs; do
    [ "$n" -gt 1 ] && echo "  [$s]"
    _about "$s"
  done
  echo
  echo "GENERAL OPTIONS (every module and workflow understands them)"
  _opt_common "$chain"
  _opt_general
  echo
  echo "NESTED INPUT FOLDERS"
  _nested_text "$first"
  _opt_nested "$chain"
  echo
  local k=0
  for s in $secs; do
    k=$((k + 1))
    case "$s" in
      basecalling) echo "BASECALLING OPTIONS"; _opt_kit; _opt_basecalling;;
      cleanreads)
        if [ "$n" -gt 1 ] && _in_chain "$secs" basecalling; then echo "CLEANREADS OPTIONS (the kit options above apply here as well)"
        else echo "CLEANREADS OPTIONS"; _opt_kit; fi
        _opt_cleanreads;;
      MEGANise) echo "MEGANISE OPTIONS"; _opt_blastdb "$chain"; _opt_subset "$chain"; _opt_meganise;;
      TrEase) echo "TREASE OPTIONS"; _opt_blastdb "$chain"; _opt_subset "$chain"; _opt_trease;;
      GENOMise) echo "GENOMISE OPTIONS"; _opt_genomise_flye; _opt_genomise_contam; _opt_genomise_organelles; _opt_genomise_qc;;
    esac
    echo
  done
}

_examples() {  # $1 = topic
  echo "EXAMPLES"
  case "$1" in
    basecalling) cat <<'EOF'
  ONTanalyzer basecalling -i /data/run1/pod5 -o /data/results/run1 --kit SQK-NBD114-24
  ONTanalyzer basecalling -i /data/run1/pod5 -o /data/results/run1 --kit SQK-LSK114 --model hac
EOF
    ;;
    cleanreads) cat <<'EOF'
  ONTanalyzer cleanreads -i /data/run1/duplex_bams -o /data/results/run1 --kit SQK-NBD114-24
  ONTanalyzer cleanreads -i /data/run1/duplex_bams -o /data/results/run1 --kit SQK-NBD114-24 --min-q 18 --min-len 500
EOF
    ;;
    MEGANise) cat <<'EOF'
  ONTanalyzer MEGANise -i /data/fasta -o /data/results/run1 --blast-db /db/nt --blast-threads 8
  ONTanalyzer MEGANise -i /data/xmls --fasta-dir /data/fasta -o /data/results/run1      (BLAST XML already there: import only)
EOF
    ;;
    TrEase) cat <<'EOF'
  ONTanalyzer TrEase -i /data/fasta -o /data/results/run1 --blast-db /db/nt --random-percent 10 --tree fastme,raxml-ng,mrbayes
EOF
    ;;
    GENOMise) cat <<'EOF'
  ONTanalyzer GENOMise -i clean.fastq.gz -o asm --busco-lineage fungi_odb10
  ONTanalyzer GENOMise -i clean.fastq.gz -o asm --contam-fasta bacteria_and_human.fasta --assemble-organelles --organelle-taxon Viridiplantae
  ONTanalyzer GENOMise -i clean.fastq.gz -o asm --contam-taxa "Bacteria,Homo sapiens" --blast-db /db/nt --taxdump /db/taxdump
  ONTanalyzer GENOMise -i clean.fastq.gz -o asm --flye-threads 64 --set FLYE_EXTRA="--genome-size 100m --asm-coverage 40"
EOF
    ;;
    "$W_FULL") cat <<'EOF'
  ONTanalyzer basecalling-cleanreads-MEGANise -i /data/run1/pod5 -o /data/results/run1 --kit SQK-NBD114-24 --blast-db /db/nt
  ONTanalyzer basecalling-cleanreads-MEGANise -i /data/project -o /data/results --kit SQK-NBD114-24 --blast-db /db/nt   (many pod5 folders)
EOF
    ;;
    "$W_CLEAN") cat <<'EOF'
  ONTanalyzer cleanreads-MEGANise -i /data/run1/duplex_bams -o /data/results/run1 --kit SQK-NBD114-24 --blast-db /db/nt
EOF
    ;;
    "$W_ASM") cat <<'EOF'
  ONTanalyzer basecalling-cleanreads-GENOMise -i /data/run1/pod5 -o /data/results/run1 --kit SQK-NBD114-24 --busco-lineage fungi_odb10
EOF
    ;;
    "$W_PHY") cat <<'EOF'
  ONTanalyzer basecalling-cleanreads-TrEase -i /data/run1/pod5 -o /data/results/run1 --kit SQK-NBD114-24 --blast-db /db/nt --tree fastme,raxml-ng
EOF
    ;;
    "$W_BC") cat <<'EOF'
  ONTanalyzer basecalling-cleanreads -i /data/run1/pod5 -o /data/results/run1 --kit SQK-NBD114-24
EOF
    ;;
  esac
}

# ---- the pages -----------------------------------------------------------------------------------------------------
help_main() {
  local WF_TABLE
  WF_TABLE="$(printf '    %-34s %-42s %s\n' \
    "$W_FULL" "pod5 folder -> ... -> .rma6" "= MEGANiseONT  ('all' is also an alias)" \
    "$W_CLEAN" "duplex BAM/FASTQ -> ... -> .rma6" "" \
    "$W_ASM" "pod5 folder -> ... -> assemblies" "= GENOMiseONT" \
    "$W_PHY" "pod5 folder -> ... -> alignment + trees" "= ONTrEase" \
    "$W_BC" "pod5 folder -> duplex BAMs -> clean reads" "= ONT2cleanDuplex")"
  cat <<EOF
ONTanalyzer $VERSION - nanopore pod5 data -> BLAST -> MEGAN, assemblies and trees; five modules that run alone or chained

USAGE
  ONTanalyzer <module|workflow> -i INPUT -o OUTDIR [options]
  ONTanalyzer <module|workflow> --help        the options of that part only (see below)

MODULES (each can be run on its own)
  basecalling   pod5 folder -> duplex BAM per barcode (or for the whole run) + duplex count table
  cleanreads    duplex BAM/FASTQ -> clean FASTQ + FASTA + report of the reads left after every step
  MEGANise      FASTA/FASTQ -> blastn against a local database -> BLAST XML -> .rma6 files for MEGAN (reads per taxon)
  TrEase        FASTA/FASTQ -> best BLAST hit of every read -> alignment -> trees (FastME, RAxML-NG, MrBayes)
  GENOMise      FASTA/FASTQ -> removal of contaminant reads (minimap2 / BLAST + MEGAN) -> organelles -> Flye assembly -> QC

WORKFLOWS (modules chained; the output of one is the input of the next) and the stand-alone packages with the same pipeline
$WF_TABLE
  The package names work as workflow names too:  ONTanalyzer MEGANiseONT -i pod5 -o out --kit ...
  (the stand-alone packages are at https://github.com/ONT-sequence-analyses)
  Run one as:  ONTanalyzer <workflow> -i INPUT -o OUTDIR ...        (-i = input of the FIRST module)
  Other combinations: run the modules one after the other with the same -o (a module without -i reads the previous module's output).

HELP FOR ONE PART  (lists only the options that part understands, plus the options every part understands)
  ONTanalyzer basecalling --help             ONTanalyzer $W_FULL --help
  ONTanalyzer cleanreads --help              ONTanalyzer $W_CLEAN --help
  ONTanalyzer MEGANise --help                ONTanalyzer $W_ASM --help
  ONTanalyzer TrEase --help                  ONTanalyzer $W_PHY --help
  ONTanalyzer GENOMise --help                ONTanalyzer $W_BC --help
  (the package names work too: ONTanalyzer ONT2cleanDuplex --help, MEGANiseONT, GENOMiseONT, ONTrEase)
  ONTanalyzer --help-all                     every page one after the other

OTHER COMMANDS
  check [module|workflow]   verify tools, GPU, databases    (default: everything)
  report -o OUTDIR          rebuild the HTML report(s) of a finished run   (a report is written automatically at the end of every run)
  workflows                 list the workflows
  version

OPTIONS EVERY MODULE AND WORKFLOW UNDERSTANDS
  -i, --input PATH      input of the first module (what it must be: see the page of the module)
  -o, --outdir DIR      output folder
  -n, --name NAME       run name used in file names (default: name of the output folder)
  -c, --config FILE     config file (default: ./ONTanalyzer.conf, ~/.config/ONTanalyzer/ONTanalyzer.conf, <bundle>/config/ONTanalyzer.conf)
  -t, --threads N       threads (default: all cores)
  --set KEY=VALUE       override any config setting for this run
  --no-report | --force | --dry-run
  -h, --help            help (this page, or the page of the module / workflow it follows)     --option=value is accepted everywhere

EXAMPLES
  ONTanalyzer check
  ONTanalyzer $W_FULL -i /data/run1/pod5 -o /data/results/run1 --kit SQK-NBD114-24 --blast-db /db/nt
  ONTanalyzer cleanreads -i /data/run1/duplex_bams -o /data/results/run1 --kit SQK-NBD114-24
  ONTanalyzer MEGANise -i /data/fasta -o /data/results/run1 --blast-db /db/nt
  ONTanalyzer GENOMise -i /data/clean_reads.fastq -o /data/asm --contam-fasta contaminants.fasta --assemble-organelles --organelle-taxon Viridiplantae
  ONTanalyzer report -o /data/results/run1
EOF
}

help_check() {
  cat <<EOF
ONTanalyzer $VERSION - check

USAGE
  ONTanalyzer check [module|workflow] [options that name databases or optional features]

WHAT IT DOES
  Verifies the programs, the GPU (for dorado), the databases and the config for a module or workflow (default: everything) and
  prints one line per item. Nothing is run and nothing is written.

OPTIONS
  [module|workflow]     basecalling | cleanreads | MEGANise | TrEase | GENOMise, or a workflow / package name
  -c, --config FILE     config file to check (default: ./ONTanalyzer.conf, ~/.config/ONTanalyzer/ONTanalyzer.conf, <bundle>/config/)
  --blast-db PATH       BLAST database to check (MEGANise, TrEase, GENOMise --contam-taxa)
  --kit NAME            sequencing kit to check
  the options that switch on optional tools are understood as well, so that their programs are checked:
  --contam-fasta FILE, --contam-taxa LIST, --taxdump DIR, --assemble-organelles ... (see: ONTanalyzer GENOMise --help)
  -h, --help            this page

EXAMPLES
  ONTanalyzer check
  ONTanalyzer check GENOMise --contam-fasta contaminants.fasta
  ONTanalyzer check MEGANiseONT --blast-db /db/nt
EOF
}

help_report() {
  cat <<EOF
ONTanalyzer $VERSION - report

USAGE
  ONTanalyzer report -o OUTDIR

WHAT IT DOES
  Rebuilds the HTML report(s) of a finished run from the files in OUTDIR (a report is written automatically at the end of every
  run; use this after you changed something by hand, or when a run was stopped).

OPTIONS
  -o, --outdir DIR      the output folder of the run (required for the BLAST search)
  -h, --help            this page

EXAMPLE
  ONTanalyzer report -o /data/results/run1
EOF
}

help_workflows() {
  cat <<EOF
ONTanalyzer $VERSION - workflows

USAGE
  ONTanalyzer workflows            list the workflows and the package names that are aliases of them
  ONTanalyzer <workflow> --help    the options of one workflow

WORKFLOWS
  $W_FULL   = MEGANiseONT (also: all)
  $W_CLEAN
  $W_ASM   = GENOMiseONT
  $W_PHY   = ONTrEase
  $W_BC   = ONT2cleanDuplex
EOF
}

# help_topic NAME  (canonical module / workflow name, or main|check|report|workflows)
help_topic() {
  case "$1" in
    basecalling|cleanreads|MEGANise|TrEase|GENOMise)
      local ch="$1"; [ "$1" != MEGANise ] || ch="blast MEGANise"
      _page "$1" "" "$ch" "$1"; _examples "$1";;
    "$W_FULL")  _page "workflow $W_FULL" "(= the stand-alone package MEGANiseONT; alias: all)" "$(workflow_chain "$W_FULL")" "$W_FULL"; _examples "$W_FULL";;
    "$W_CLEAN") _page "workflow $W_CLEAN" "" "$(workflow_chain "$W_CLEAN")" "$W_CLEAN"; _examples "$W_CLEAN";;
    "$W_ASM")   _page "workflow $W_ASM" "(= the stand-alone package GENOMiseONT)" "$(workflow_chain "$W_ASM")" "$W_ASM"; _examples "$W_ASM";;
    "$W_PHY")   _page "workflow $W_PHY" "(= the stand-alone package ONTrEase)" "$(workflow_chain "$W_PHY")" "$W_PHY"; _examples "$W_PHY";;
    "$W_BC")    _page "workflow $W_BC" "(= the stand-alone package ONT2cleanDuplex)" "$(workflow_chain "$W_BC")" "$W_BC"; _examples "$W_BC";;
    check) help_check;;
    report) help_report;;
    workflows|workflow) help_workflows;;
    *) help_main;;
  esac
}

help_all() {
  local t
  help_main
  for t in basecalling cleanreads MEGANise TrEase GENOMise "$W_FULL" "$W_CLEAN" "$W_ASM" "$W_PHY" "$W_BC"; do
    printf '\n%s\n\n' "================================================================================================"
    help_topic "$t"
  done
}
