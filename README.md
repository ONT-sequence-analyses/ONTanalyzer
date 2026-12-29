# ONTanalyzer

Nanopore **pod5 → duplex reads → clean reads**, and from the clean reads **BLAST → MEGAN** (taxonomic classification of reads), **genome assembly** (GENOMise) or **phylogenetic placement of individual reads** (TrEase) — five modules. Each module runs on its own; five ready-made workflows chain them. **Nested input folders** are handled everywhere: every folder that holds the input files is analysed on its own, and a report with statistics, plots, result paths and the software used is written for every run.

Repository: <https://github.com/ONT-sequence-analyses/ONTanalyzer> · **Version 1.0.3** — shorter `--help` pages and a manual with tutorials (`docs/ONTanalyzer_Manual.md`); GENOMise can remove contaminant reads by a contaminant FASTA (minimap2) or by taxa (BLAST + MEGAN), see "Removing contaminant reads"

```bash
git clone https://github.com/ONT-sequence-analyses/ONTanalyzer.git && cd ONTanalyzer
./install.sh --install-miniforge --link-bin ~/.local/bin          # installs every program listed below
ONTanalyzer basecalling-cleanreads-MEGANise -i /path/to/pod5 -o /path/to/results --kit SQK-NBD114-24 --blast-db /path/to/nt
./uninstall.sh                                                    # removes it all again
```

## Help
```bash
ONTanalyzer --help                              # the whole program: modules, workflows, options every part understands
ONTanalyzer basecalling --help                  # one module: only the options of basecalling (+ the general ones)
ONTanalyzer cleanreads --help                   # modules: basecalling | cleanreads | MEGANise | TrEase | GENOMise
ONTanalyzer basecalling-cleanreads --help       # a workflow: one section per module of the chain
ONTanalyzer ONT2cleanDuplex --help              # the package names work as workflow names (MEGANiseONT, GENOMiseONT, ONTrEase)
ONTanalyzer --help-all                          # every page, one after the other
```
`-h` works in place of `--help`; `ONTanalyzer check --help`, `report --help` and `workflows --help` describe the other commands. The aliases `--pod5`, `--bam`, `--fastq`, `--fasta`, `--xml`, `--xml-dir` (for `-i`), `--kit-name` (for `--kit`) and `--tree-methods` (for `--tree`) are accepted but not listed on the pages.

**Manual with tutorials:** [`docs/ONTanalyzer_Manual.md`](docs/ONTanalyzer_Manual.md) — step-by-step tutorials for every module and workflow (whole pipelines, nested folders, BLAST + MEGAN, read placement on trees, assembly, contaminant removal, organelles, quality control, BLAST database, config and resume), a reference of all settings, and the complete detailed text of every help page.

## Which package do you need? ONTanalyzer and the stand-alone packages

**ONTanalyzer is the multi-purpose package.** It deals with several kinds of analyses of nanopore data: **taxonomic classification of reads** (BLAST → MEGAN), **phylogenetic placement of individual reads** (best BLAST hit → alignment → trees), and **assembly of the dataset** (contamination removal + Flye (genome and organelle) + quality reports) — with **basecalling and read cleaning at the base of all of them**. It is the right choice when you need several of these analyses, or want to switch between them without installing anything else.

If you are interested in **one** specific analysis only, use the matching stand-alone package instead. Each one is a separate repository in <https://github.com/ONT-sequence-analyses>, and each is the same pipeline as one ONTanalyzer workflow — the package name also works as a workflow name in ONTanalyzer:

| package | = ONTanalyzer workflow | what it does | repository |
|---|---|---|---|
| **ONTanalyzer** | all of them | the analyses described here, one install | <https://github.com/ONT-sequence-analyses/ONTanalyzer> |
| **MEGANiseONT** | `basecalling-cleanreads-MEGANise` | pod5 → clean reads → BLAST → MEGAN (`.rma6`, reads per taxon) | <https://github.com/ONT-sequence-analyses/MEGANiseONT> |
| **GENOMiseONT** | `basecalling-cleanreads-GENOMise` | pod5 → clean reads → genome assembly + QUAST / gfastats / Inspector / BUSCO | <https://github.com/ONT-sequence-analyses/GENOMiseONT> |
| **ONTrEase** | `basecalling-cleanreads-TrEase` | pod5 → clean reads → best BLAST hit per read → alignment → trees (placement of individual reads) | <https://github.com/ONT-sequence-analyses/ONTrEase> |
| **ONT2cleanDuplex** | `basecalling-cleanreads` | pod5 → duplex reads → clean reads | <https://github.com/ONT-sequence-analyses/ONT2cleanDuplex> |

The stand-alone packages carry only the programs of their own pipeline, so they are smaller to install. The read-subset defaults are the same everywhere: MEGANise blasts a random 10 % of the reads, TrEase uses all reads.

## Software needed (all of it is installed by `./install.sh`, or you point to your own copy)
| program | needed by | `install.sh` installs it from | use your own copy |
|---|---|---|---|
| **Dorado** (2.1.1) — `dorado` | basecalling, cleanreads | ONT download site → `tools/dorado-…/` | `--dorado-path FILE` · `DORADO_BIN` |
| **pod5** — `pod5` | basecalling (barcoded kits) | pip → conda env | `--pod5-path FILE` · `POD5_BIN` |
| **samtools** ≥ 1.17 | basecalling, cleanreads | conda; else built from source (`tools/samtools-…/`) | `--samtools-path FILE` · `SAMTOOLS_BIN` |
| **Porechop** 0.2.4 — `porechop` | cleanreads | GitHub source, built → `tools/Porechop-…/` | `--porechop-path FILE` · `PORECHOP_BIN` |
| **NanoFilt** | cleanreads | conda; else pip | `--nanofilt-path FILE` · `NANOFILT_BIN` |
| **BLAST+** ≥ 2.14 — `blastn`, `blastdbcmd`, `update_blastdb.pl` | MEGANise, TrEase | conda; else NCBI binaries (`tools/ncbi-blast-…/`) | `--blast-path FILE-or-DIR` · `BLASTN_BIN`, `BLASTDBCMD_BIN`, `UPDATE_BLASTDB_BIN` |
| **MEGAN Community Edition** (6.25.10) — `blast2rma`, `rma2info` | MEGANise | MEGAN download site → `tools/megan/` | `--megan-dir DIR` · `MEGAN_DIR` |
| **Flye** ≥ 2.9 | GENOMise | conda; else GitHub source, built (`tools/Flye-…/`) | `--flye-path FILE` · `FLYE_BIN` |
| **minimap2** | GENOMise (`--assemble-organelles`, `--contam-fasta`) | conda; else release binary (`tools/minimap2-…/`) | `--minimap2-path FILE` · `MINIMAP2_BIN` |
| **seqkit** | GENOMise (`--contam-fasta`) | conda | `--seqkit-path FILE` · `SEQKIT_BIN` |
| **QUAST** — `quast.py` | GENOMise | conda; else pip | `--quast-path FILE` · `QUAST_BIN` |
| **gfastats** | GENOMise | conda | `--gfastats-path FILE` · `GFASTATS_BIN` |
| **Inspector** — `inspector.py` | GENOMise (on by default, `--skip-inspector`) | conda (bioconda) | `--inspector-path FILE` · `INSPECTOR_BIN` |
| **BUSCO** | GENOMise (`--skip-busco`) | conda, **in its own environment** `tools/env_busco` (its lineage datasets are downloaded by BUSCO at first use) | `--busco-path FILE` · `BUSCO_BIN` (env: `BUSCO_ENV_BIN`) |
| **MAFFT** — `mafft` | TrEase | conda; else source build (`tools/mafft-…/`) | `--mafft-path FILE` · `MAFFT_BIN` |
| **FastME** — `fastme` | TrEase (default tree) | conda; else source build (best effort) | `--fastme-path FILE` · `FASTME_BIN` |
| **RAxML-NG** — `raxml-ng` | TrEase (`--tree raxml-ng`) | conda; else release binary (`tools/raxml-ng-…/`) | `--raxml-ng-path FILE` · `RAXMLNG_BIN` |
| **MrBayes** — `mb` | TrEase (`--tree mrbayes`) | conda; else source build (`tools/mrbayes-…/`) | `--mrbayes-path FILE` · `MRBAYES_BIN` |
| **CD-HIT** — `cd-hit-est` | TrEase | conda; else GitHub source, built (`tools/cd-hit-…/`) | `--cdhit-path FILE` · `CDHIT_BIN` |
| **Python** ≥ 3.8 + **matplotlib** | reports, tree pictures, helper scripts | conda env (`tools/env`) | any `python3` with matplotlib in PATH |
| **perl** with threads | cleanreads (read selection) | not installed — comes with Linux | — |
| **BLAST database** (e.g. NCBI NT) | MEGANise, TrEase | only with `--with-nt DIR` (> 300 GB) | `--blast-db` · `BLAST_DB` |
| **NVIDIA GPU + driver** | basecalling | not installable by a user | — |

For every program the rule is the same: a path you give (`--<tool>-path`, or `<TOOL>_BIN=` in the config) is used and nothing is installed for it; otherwise `install.sh` installs it and writes the path it used into `config/ONTanalyzer.conf`. A path in the config always beats the same program found in `PATH`. `ONTanalyzer check` lists what is found and where. NCBI RefSeq organelle genomes (`--organelle-taxon`) are fetched from NCBI Entrez at run time (internet needed for that step only).

## Modules

| module | input → output | what it does |
|---|---|---|
| `basecalling` | pod5 folder (nested folders ok) → `01_basecalling/duplex/*.duplex.bam`, `counts/duplex_counts.tsv` | **Multiplexing kit:** `dorado basecaller --kit-name` → `dorado demux --no-classify` → per barcode: read IDs → `pod5 subset` → `dorado duplex`. **Other kits:** `dorado duplex` on the whole run. Then a table of how many duplex reads were made. Simplex calls, demux BAMs and pod5 subsets are deleted at the end (`--keep-intermediate` keeps them). |
| `cleanreads` | duplex BAM/FASTQ → `02_cleanreads/` | remove simplex reads that contributed to duplex reads (`dx:i:-1`) → trim adapters/barcodes (multiplexed: `dorado demux --kit-name` again per barcode; otherwise `dorado trim --sequencing-kit --no-trim-primers`; primers are never trimmed) → porechop → min. average Q (`--min-q`, 20) → min. length (`--min-len`, 1000) → GC → rename reads → FASTQ + FASTA + a table of reads, bases, mean length, N50 and mean/median Q left after each step |
| `MEGANise` | FASTA/FASTQ → `03_MEGANise/blast_xml/*.xml` + `03_MEGANise/*.rma6` | **BLAST + MEGAN in one module.** `blastn -outfmt 5` against your local database (`--blast-threads`, default 4; `--blast-db`), then `blast2rma` for MEGAN with **long-read LCA** (`-lg -alg longReads`) and the **number of reads** per taxon (`-ram readCount`; `--assign alignedBases` counts nucleotides instead), a TaxID table made from the BLAST database (no MEGAN mapping file), a taxonomy summary per sample and a read-count check. **A random 10 % of the reads is blasted by default** (`--random-percent`, seed `--seed`); choose another subset with `--bestQ-percent` (FASTQ only), `--longest-percent` or `--random-percent`, e.g. `--random-percent 100` for all reads. If the input already is **BLAST XML**, the BLAST search is skipped and only the MEGAN import runs; `--blast-only` stops after the XML files. |
| `TrEase` | FASTA/FASTQ → `03_TrEase/<sample>/` | best BLAST hit of every read → hit region cut out (+5 % flanks, reverse-complemented when on the minus strand) → reads + hit sequences → redundancy removed → MAFFT → MSA cleaning → **trees: FastME (default), RAxML-NG, MrBayes — one or several** → picture(s); with several methods the support values of all trees are written onto the first tree (see below). **All reads are used by default**; `--bestQ-percent`, `--longest-percent` or `--random-percent` choose a subset |
| `GENOMise` | FASTA/FASTQ → `<sample>/assembly.fasta` | optional removal of contaminant reads (minimap2 against a FASTA, or BLAST + MEGAN by taxon) → optional **organelle assembly first** → **Flye** with 3 polishing iterations → **QUAST, gfastats, Inspector, BUSCO** (see below) |

## Workflows

| workflow | starts from | stand-alone package |
|---|---|---|
| `basecalling-cleanreads-MEGANise` | pod5 folder | **MEGANiseONT** |
| `cleanreads-MEGANise` | duplex BAM/FASTQ | — |
| `basecalling-cleanreads-GENOMise` | pod5 folder — one assembly per barcode | **GENOMiseONT** |
| `basecalling-cleanreads-TrEase` | pod5 folder — one alignment + tree set per barcode | **ONTrEase** |
| `basecalling-cleanreads` | pod5 folder — stops after the clean reads | **ONT2cleanDuplex** |

Other chains of modules: run the modules one after the other with the same `-o` (a module without `-i` reads the previous module's output). The package names are accepted as workflow names: `ONTanalyzer MEGANiseONT -i pod5 -o out --kit …`. For a FASTA/FASTQ or BLAST-XML start, use the module itself: `ONTanalyzer MEGANise -i reads/ -o out --blast-db /db/nt`.

`ONTanalyzer <workflow> -i INPUT -o OUTDIR ...` — `-i` is the input of the **first** module, later modules read the previous module's output automatically. `ONTanalyzer workflows` lists them; `ONTanalyzer check [module|workflow]` verifies tools, GPU and databases. Every option can be written `--option value` or `--option=value`.

## Nested input folders (`--flat`, `--pool`)
A **unit** is any folder, at any depth, that directly holds the input files of the first module (`.pod5`; BAM/FASTQ; FASTA/FASTQ; `*.xml`).

* **Every unit is analysed on its own** and its results go to `OUTDIR/<path below -i>/` — so `-i project` with `project/run1/pod5` and `project/run2/sub/pod5` gives `OUTDIR/run1/…` and `OUTDIR/run2/sub/…`. Every result folder holds `input_path.txt` (where the data came from); `OUTDIR/unit_map.tsv` lists result folder, input folder, number of input files, run name and status; `combined_read_statistics.tsv` and `combined_report.html` cover all units. A `barcodeNN` folder is one sample.
* Folders called `*_fail`, `*_skip`, hidden folders (and `unclassified*` for reads) are skipped; `--include-fail-skip` includes `*_fail` / `*_skip`.
* A failing unit does **not** stop the others; the exit status is 1 if any unit failed, and the same command resumes where it stopped. A single folder (even deep below `-i`) gives flat output in `OUTDIR` as usual. The folders ONTanalyzer itself made in an earlier run (`01_basecalling/duplex`, `02_cleanreads/fastq`, …) are not repeated in the new paths, so the output of an earlier run can be used as `-i`.
* `-n NAME` is the run name; with nested folders each unit is called `NAME_<path with _>`.
* **`--flat`** (from `cleanreads` on; **not** for `basecalling`) = no splitting: ONE run, the old behaviour — a folder with sub-folders = one sample per sub-folder (GENOMise: one assembly per sub-folder), all results together in `OUTDIR`.
* **`--pool`** merges the reads into ONE sample; **`--flat --pool`** merges the reads of all folders into one sample (one assembly, one tree analysis, …).

## Read statistics (error-probability quality)
The quality of a read is the **error-probability based** one: `Q = −10·log10( mean( 10^(−q/10) ) )` over the bases of the read; an arithmetic mean of Phred values is never used (a read with Q10 and Q20 bases is Q 12.6, not 15). The mean Q of a set of reads is calculated the same way over the reads (so poor reads weigh in, as they should). `cleanreads` filters with NanoFilt, whose `-q` check is also error-probability based — `ONTanalyzer check cleanreads` verifies this on your installed NanoFilt with a two-read test.

For every unit a **read-statistics funnel** is written (`read_statistics.tsv`): reads, bases, mean read length, N50, mean and median read Q after every step of every module that ran (all reads of the barcode → duplex reads → cleanreads steps → reads sent to BLAST → reads with a BLAST hit → reads assigned to a taxon; GENOMise: input → after removal of contaminant reads (FASTA, taxa) → after organelle removal → reads used for the assembly). Nested runs add `combined_read_statistics.tsv`.

## Report
At the end of every run (and with `ONTanalyzer report -o OUTDIR` for a finished one; `--no-report` switches it off) a **detailed report** is written: `ONTanalyzer_report.html` (one self-contained file with the plots embedded) plus `report_tables/*.tsv` and `report_plots/*.png`. Sections depend on the modules that ran:

* run summary: command line, version, input/output paths, the **settings that differ from the defaults**, date, host, threads
* read statistics (the funnel above, with plots)
* basecalling: reads, duplex/simplex counts per barcode
* cleanreads: reads and bases after each step, histograms of read length and quality
* BLAST / MEGAN: reads blasted and hit, reads assigned per taxon, top taxa
* GENOMise: reads removed per step, assembly statistics (contigs, length, N50, circular), organelle assemblies and their comparison with your references, QUAST / gfastats / Inspector / BUSCO values
* TrEase: sequences used and dropped, alignment, which trees were built, the tree pictures, MrBayes convergence
* **software used for which part of the analysis, with versions** (`logs/software_versions.tsv`)
* paths of all result files

Nested runs get one report per unit plus `combined_report.html` with links.

## GENOMise
`ONTanalyzer GENOMise -i reads.fastq -o OUT [options]` (input: one FASTA/FASTQ file, or a folder; see "Nested input folders"). Per sample, in `OUT/<sample>/` (inside a workflow in `OUTDIR/03_GENOMise/<sample>/`):

| file | content |
|---|---|
| `assembly.fasta`, `assembly_info.txt`, `flye.log` | the Flye assembly (3 polishing iterations; `--meta` for metagenomes, off by default; read type `nano-hq`, `--flye-reads nano-raw` for older data; threads `--flye-threads`, else `-t`, else 12) |
| `reads_used_for_assembly.<ext>.gz`, `read_flow.tsv` | the reads that really went into Flye, and how many reads/bases/N50/Q were left after each removal step |
| `contamination/` | with `--contam-fasta` (`hits.paf`, `contaminant_read_ids.txt`, `contaminant_summary.tsv`) and `--contam-taxa` (`taxa/`: BLAST XML, MEGAN `.rma6`, `read_to_taxon.tsv`, `contaminant_read_ids.txt`, `contaminant_taxa.tsv`) |
| `organelles/` | with `--assemble-organelles` |
| `qc/` | QUAST, gfastats, Inspector, BUSCO and `qc_summary.tsv` |
| `OUT/GENOMise_summary.tsv` | per sample: status, reads in / removed (contaminant FASTA, contaminant taxa, organelles) / used, contigs, total length, largest contig, N50, circular contigs, mitochondrial and chloroplast contigs |

* **Removing contaminant reads** (two ways, they can be combined; both run before everything else, in this order: contaminant FASTA, contaminant taxa, organelles). Every step is a row in `read_flow.tsv` and a column in `GENOMise_summary.tsv`.

  **(1) You give the contaminant genomes: `--contam-fasta contaminants.fasta`** (minimap2 + seqkit). Per run the FASTA is indexed once (`minimap2 -x map-ont -d contaminants.mmi`), then every sample is mapped (`minimap2 -x map-ont -t N --secondary=no -c contaminants.mmi reads > hits.paf`). A read is removed when its hits with **mapping quality ≥ 20** and **identity ≥ 0.85** (matches / alignment length) cover **≥ 50 % of the read** (hits on different contaminant sequences add up, overlaps are not merged); `seqkit grep -v -f contaminant_read_ids.txt` then writes the other reads. Thresholds: `--contam-min-mapq N`, `--contam-min-identity F` (0 = no identity filter, then minimap2 runs without `-c`, which is faster), `--contam-min-fraction F`; `--keep-contam-reads` also saves the removed reads. Identity needs base-level alignment, so `-c` is added (without it PAF columns 10/11 are only anchor counts). Needs minimap2 and seqkit.

  **(2) You give contaminant taxa: `--contam-taxa "Bacteria,Homo sapiens,9606"`** (BLAST + MEGAN). All reads of the sample are searched with blastn against `--blast-db` (the same settings as MEGANise: the BLAST step of MEGANise, but **every** read, whatever `RANDOM_PERCENT` says), imported into MEGAN (`blast2rma`, long-read LCA), the read → taxon assignment is exported (`rma2info -r2c Taxonomy`), and reads **assigned to one of your taxa or to anything below it** are removed. Reads that MEGAN assigns higher up (e.g. "cellular organisms") or not at all stay. Taxa are names or TaxIDs, separated by commas. The taxonomy is asked from NCBI over the internet (E-utilities) unless you give `--taxdump DIR` (unpacked `taxdump.tar.gz` with `nodes.dmp`, `names.dmp`; <https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump.tar.gz>). Needs `--blast-db`, `MEGAN_DIR`, blastn, blastdbcmd. **This is slow on a large data set (a BLAST search of all reads against NT)**; for a few known contaminant genomes `--contam-fasta` is much faster. The BLAST database must contain the taxa you want to remove, and MEGAN decides by the best hits — it is not a BLAST restricted to the given taxa.

* **Organelles first (`--assemble-organelles`):** (1) reads that align (≥ 50 % of the read, ≥ 1 kb; `ORGANELLE_BAIT_*`) to the organelle references are picked with minimap2; (2) they are assembled with `flye --meta`; (3) contigs are classified as mitochondrial or plastid, their circularity is reported, and `organelles/mitochondrion.fasta`, `chloroplast.fasta` and `organelle_summary.tsv` are written; (4) every read that aligns to the assembled organelles with **≥ 90 % of its length at ≥ 90 % identity** is taken out of the data set — reads that match only partly (nuclear copies of organelle DNA: NUMTs/NUPTs) stay; (5) the main Flye assembly uses the remaining reads. The references: **`--organelle-taxon NAME|TaxID`** downloads the complete **RefSeq** mitochondrial and plastid genomes of that taxon from NCBI (if the taxon has none, the next higher rank up to phylum is used, and the log and `references_used.tsv` say which one; at most `--organelle-max-refs`, default 20 per type; kept in `--organelle-cache`, default `OUT/organelle_references`, and reused on later runs), **`--ref-mito FILE`** and **`--ref-chlo FILE`** are your own. All three can be combined. When you give `--ref-mito` / `--ref-chlo`, the assembled organelle is **compared with that reference** afterwards (QUAST in reference mode, a minimap2 alignment summary and a dot plot in `organelles/`).
* **Assembly quality:** QUAST (`--reference FILE` adds a reference), gfastats, **Inspector** (reference-free long-read assembly evaluation; on by default, `--skip-inspector`), `--skip-quast`, `--skip-gfastats`. **BUSCO:** `--busco-lineage fungi_odb10` (any dataset name), otherwise BUSCO's `--auto-lineage`; `--busco-download-path DIR` keeps its datasets; `--skip-busco`. A failing QC tool (e.g. BUSCO without internet) is a warning, not a failed assembly. Merqury is not included.

## TrEase in detail
`ONTanalyzer TrEase -i reads.fasta -o OUT --blast-db /db/nt` (a folder of FASTA/FASTQ files gives one analysis per file; nested folders see above; after `cleanreads` no `-i` is needed). Per sample, in `OUT/03_TrEase/<sample>/`:

| file | content |
|---|---|
| `blast_hits.tsv`, `best_hits.tsv` | blastn table (`-max_hsps 1`); best hit per read = highest bitscore, with the region to extract |
| `hits_table.tsv` | per read: subject, title, strand, query/subject positions, bitscore, extracted range and length, name of the hit sequence (`no_hit` / `fetch_failed` are listed too) |
| `intermediate_dataset.fasta` | **all reads (`Q_…`) + all extracted hit sequences (`H_<accession>_<from>-<to>_<fwd|rev>`)**; `rev` = was reverse-complemented to match its read |
| `nonredundant.fasta`, `dedup_clusters.tsv` | identical, contained and reverse-complement copies removed; the table says what went into which representative |
| `aligned.fasta`, `reversed_by_mafft.txt` | MAFFT (`--auto --adjustdirection`) alignment; reads that MAFFT flipped are listed |
| `aligned_clean.fasta`, `cleaning_report.tsv`, `dropped_sequences.tsv` | the MSA after cleaning (below); **the trees are built from this** |
| `aligned.phy`, `phylip_names.tsv` | what the tree programs read: PHYLIP with short names (`s000001` …) and the short → original name table |
| `trees/<method>/` | `tree.nwk`, `tree.png`, `tree.svg` and `raw/` (the programs' own files) for `fastme`, `raxml-ng`, `mrbayes` (+ `convergence.tsv`) — **as the programs produced them** |
| `trees/merged_support/` | only with more than one method: `tree_merged_support.nwk/.png/.svg` and `merged_support.tsv` |
| `tree.nwk`, `tree.png`, `tree.svg` | copy of the tree of the first method that worked |

The region rule: the unaligned ends of the query are projected onto the subject, then `--flank-percent` (default 5) of the query length is added on each side, clipped to the subject. A tree needs at least 4 distinct sequences; with thousands of reads the alignment and trees get slow — use `--longest-percent` / `--random-percent`.

### MSA cleaning
1. **Crop:** the reference is the **first query sequence**; all columns left of its first and right of its last nucleotide are removed from every sequence.
2. **Remove gappy sequences:** every sequence with **more than 80 %** gaps in the cropped MSA is dropped (`--max-gap-percent N`; the reference is never dropped).
3. Reported in the log, `cleaning_report.tsv` and `TrEase_summary.tsv`; `aligned.fasta` stays the full MAFFT alignment.

### Tree methods (`--tree fastme,raxml-ng,mrbayes`)
`--tree` takes one or more methods; **the order is the priority**, the first gives the topology of the merged-support tree. Default `fastme`.

| method | default settings |
|---|---|
| **FastME** | TN93 (`-dT`; `--fastme-model`), **1000 bootstrap replicates** (`--bootstrap`), shown as percent; branch lengths ≤ 0 become 0.000001 |
| **RAxML-NG** | `--all`: ML search + **1000 bootstrap** replicates, model **GTR+I+G** (`--raxml-model`); retried with one thread when it rejects the thread count |
| **MrBayes** | **GTR** (`nst=6`, `rates=equal`), **5 000 000 generations** (`--mrbayes-ngen`), **30 % burn-in** (`--mrbayes-burnin`; `0.30` or `30`), 2 runs × 4 chains, sampling every 1000 generations. The average standard deviation of split frequencies (ASDSF) is written to `convergence.tsv`; **above 0.01 a warning** says the runs have not converged. |

A method that fails is reported and skipped; the others go on (if the first fails, the topology comes from the next one). If **no** method gives a tree, the run ends with an error.

**Merged support values** (more than one method; on by default, `--no-merge-support` switches them off): onto the topology (and branch lengths) of the **first** tree, the support of the same clade in every method is written in the order of the options, all as **percentages with three digits**, separated by `/` — with `--tree fastme,raxml-ng,mrbayes`: `100/087/034`, `045/XXX/---`. `XXX` = this clade is not in that method's tree, `---` = the clade is there but has no value. MrBayes posterior probabilities are multiplied by 100. Clades are compared as unrooted splits on the taxa the trees share. The original trees are not changed. `merged_support.tsv` lists every clade with its taxa and each method's value; `tree_merged_support.png` has a legend.

## Databases: where to download them and how ONTanalyzer finds them

ONTanalyzer installs programs, **not** databases (they are very large). You download them once, and then tell ONTanalyzer the path — either with an option on every run or once in `config/ONTanalyzer.conf` (a copy of `config/ONTanalyzer.conf.example`). `ONTanalyzer check` tells you whether the databases are found and usable.

### BLAST database (for `MEGANise`, `TrEase` and `GENOMise --contam-taxa`) — NCBI NT

* **Where from:** the pre-formatted databases are on the NCBI FTP site, <https://ftp.ncbi.nlm.nih.gov/blast/db/>. The download tool `update_blastdb.pl` is part of BLAST+, which `install.sh` installs (it is in `tools/` or in the conda environment).
* **Download** into a folder of your choice (NT is > 300 GB; the download is resumable by running the same command again):
  ```bash
  mkdir -p /data/blastdb && cd /data/blastdb
  update_blastdb.pl --decompress nt          # the full NT.   Smaller alternative: core_nt (NT without most eukaryotic chromosomes)
  update_blastdb.pl --decompress taxdb       # optional: scientific names for BLAST tools
  ```
  or let the installer do it: `./install.sh --with-nt /data/blastdb`. The folder then holds many files `nt.000.nhr`, `nt.000.nin`, … (or `nt.00.*` in older numbering) plus `nt.nal`/`nt.nin` etc. Nothing has to be merged or renamed — BLAST uses the volumes together.
* **Tell ONTanalyzer where it is:** give the path **with the database name but without any extension** — `/data/blastdb/nt` (not the folder alone, not `nt.000.nhr`):
  ```bash
  ONTanalyzer MEGANise -i reads/ -o out --blast-db /data/blastdb/nt          # per run
  ```
  or once in the config: `BLAST_DB=/data/blastdb/nt`. `ONTanalyzer check MEGANise` runs `blastdbcmd -info` on it. The same database is used by MEGANise to look up the TaxIDs of the hits (`blastdbcmd`), so the XML files must have been made with it.
* `core_nt` works the same way (`--blast-db /data/blastdb/core_nt`). Your own database made with `makeblastdb -parse_seqids -taxid_map …` also works if it carries TaxIDs.

### Other downloads
* **BUSCO lineage datasets** are downloaded by BUSCO itself at first use (`--busco-lineage fungi_odb10`; `--busco-download-path DIR` chooses where they are kept, which also allows offline reuse).
* **Organelle references** for `--assemble-organelles --organelle-taxon …` are fetched from NCBI at run time and cached (`--organelle-cache`); you can give your own with `--ref-mito` / `--ref-chlo`.

## MakeSyntax: write the command from a sentence
```bash
ONTanalyzer MakeSyntax "fastq input, reads >= 2000 len >= 10q, bacterial remove and assembled organnel, then genome, organism is a oomycete"
```
prints the complete command line(s) for what the sentence says. Whatever is missing (organism, paths, kit, BLAST database …) is **asked for** instead of left out; in a script
(`--no-ask`) the open questions are printed together with the `--answer KEY=VALUE` options that answer them. It works offline (a dictionary of the words people use
for the options, tolerant to typos, plus a reader of numbers such as `2 kb`, `q10`, `>= 10`, `10 percent`), it never runs anything, and every command is made only
of options of this package. `--verify` tests the printed commands with `--dry-run`; `--teach "PHRASE" --means "--option value"` adds your own words.
Tutorial and a worked example: `docs/ONTanalyzer_Manual.md`; `ONTanalyzer MakeSyntax --help`.
Not tested here: the BUSCO lineage names it suggests from the organism and the organelle fallback taxa (written from memory; check them with `busco --list-datasets`).

## Requirements
* Linux x86_64, no root. **NVIDIA GPU + driver** for `basecalling`; other modules need none.
* perl with threads (normal on Debian/Ubuntu/RHEL); conda/mamba is used when present (`--install-miniforge` sets it up), without conda the tools are built directly and `make` + `g++` are needed (BUSCO needs conda)
* Internet during install, for Dorado's first model download, BUSCO's lineage datasets and `--organelle-taxon`
* A local BLAST database (e.g. NCBI NT; also needed by `GENOMise --contam-taxa`); MEGANise reads the TaxIDs of the hits from it, no MEGAN mapping db is needed.

## Install
```bash
tar xzf ONTanalyzer-1.0.3.tar.gz && cd ONTanalyzer      # or: git clone https://github.com/ONT-sequence-analyses/ONTanalyzer.git
./install.sh --install-miniforge --link-bin ~/.local/bin
```
For **every** program in the table at the top, `install.sh` first uses the executable you name (`--samtools-path`, `--mafft-path`, `--blast-path`, `--minimap2-path`, `--busco-path`, … — nothing is downloaded for it); everything else is installed: one conda environment in `tools/env` (python, matplotlib and every conda tool you did not name — a single solve), BUSCO in a second one (`tools/env_busco`), **pod5** with pip, **Dorado** and **MEGAN CE** from their official sites, **Porechop 0.2.4** from GitHub (built from source; needs `g++`). If conda is missing, fails, or does not provide a tool, that tool is downloaded and built/unpacked into `tools/<name>/` where a rule exists (samtools, CD-HIT, MAFFT, FastME, Flye, MrBayes from source — needs `make` and `g++` —, BLAST+, minimap2 and RAxML-NG as precompiled binaries, QUAST with pip; gfastats and Inspector need conda or `--gfastats-path` / `--inspector-path`). The path of **every** tool that ends up being used is written into `config/ONTanalyzer.conf` (`SAMTOOLS_BIN=…`, `MAFFT_BIN=…`, `BUSCO_ENV_BIN=…` …), then `ONTanalyzer check` runs. ONTanalyzer puts the configured executables on `PATH` itself. Download failures do not stop the installer; it lists them at the end, and the config is written even if the installer is interrupted. Examples:
```bash
./install.sh --install-miniforge                                   # install everything
./install.sh --mafft-path /opt/mafft/bin/mafft --blast-path /opt/ncbi-blast/bin --skip-tool flye   # use these two, no Flye
./install.sh --skip-env --skip-busco --dorado-path /opt/dorado/bin/dorado   # no conda: PATH tools are used, the rest is built into tools/
./install.sh --dry-run                                             # show the plan, write nothing
```
The conda step uses the fast libmamba solver (mamba/micromamba, conda ≥ 23.10, or conda-libmamba-solver); with an older conda that only has the classic solver, `--install-miniforge` makes the installer use a private Miniforge in `tools/` instead. Options: `--prefix`, `--env-name NAME` (named conda envs `NAME` and `NAME_busco` instead of `tools/env`, `tools/env_busco`), `--skip-env`, `--skip-tool NAME` (samtools nanofilt blast flye mafft fastme cdhit pod5 minimap2 raxmlng mrbayes quast gfastats inspector busco dorado porechop megan), `--<tool>-path`, `--<tool>-version`, `--porechop-tarball FILE` (offline), `--megan-dir DIR`, `--with-nt DIR`, `--link-bin DIR`, `--dry-run`. `environment.yml` / `environment.busco.yml` list the conda packages for a manual install.

## Uninstall
```bash
./uninstall.sh --dry-run     # list what would be removed
./uninstall.sh               # asks, then removes tools/ (what install.sh created), the named conda envs (NAME, NAME_busco), the --link-bin link and config/ONTanalyzer.conf
./uninstall.sh --keep-config --yes
```
Kept: programs you pointed to with `--<tool>-path`, an NT database made with `--with-nt`, BUSCO datasets, your result folders and the package folder itself (`rm -rf` it as the last step). `install.sh` records what it did in `tools/.ONTanalyzer_install`.

## Kits: multiplexed or not
`--kit NAME` (or `KIT_NAME` in the config) is required for `basecalling` and `cleanreads`. ONTanalyzer knows the common kits: barcoded (`NBD`, `RBK`, `RAB`, `16S`, `PCB`, `MAB`, `PBK`, `PBC`, `LWB`, `RLB`, `RPB`, `BCS` in the name) and non-barcoded (`LSK`, `RAD`, `ULK`, `DCS`, `PCS`, `RNA`, `APK`, `LRK`, `CS9`). For any other kit it **asks whether it is barcoded**; in a non-interactive run pass `--multiplexed yes|no`. A kit name written after another option (`--kit SQK-NBD114-24 SQK-LSK114`) or without `--kit` gets a hint.

## Input shapes for `cleanreads`
| input | what is cleaned |
|---|---|
| one `.bam` / `.fastq` / `.fq` (`.gz` ok) | that file, one sample |
| folder with read files | all files of the folder = one sample (e.g. `barcode01/`); loose files in `-i` itself: one sample per file (`--pool`: one sample) |
| folder with sub-folders (any depth) | one analysis per folder, see "Nested input folders" (`--flat`: one sample per folder in one run) |

`unclassified*`, `*_fail`, `*_skip` and hidden names are skipped. Directly after `basecalling`, each barcode is cleaned on its own (unclassified is never part of it). A label containing `barcodeNN` gives the FASTA name `BCNN`.

## Output layout
```
OUTDIR/
  01_basecalling/  duplex/<barcodeNN|NAME>.duplex.bam   counts/duplex_counts.tsv
  02_cleanreads/   fastq/*.clean.fastq   fasta/BCnn.fasta (all clean reads)   cleanreads_report.tsv/.html   sample_map.tsv   skipped_samples.txt
  03_MEGANise/blast_xml/    BC01.fasta-10-10e30-nt.xml ...   (fasta/ when FASTQ was converted)
  03_MEGANise/     *.rma6   *.summary.txt   acc2taxid.tsv   megan_batch_summary_*.csv   megan_logs/
  03_GENOMise/     <sample>/assembly.fasta ... contamination/ organelles/ qc/   GENOMise_summary.tsv
  03_TrEase/    <sample>/ (see above)   TrEase_summary.tsv
  logs/            run_info.tsv   software_versions.tsv   <module>.log
  read_statistics.tsv   ONTanalyzer_report.html   report_tables/   report_plots/
  (nested input:)  <unit path>/ with the same layout for every unit,   unit_map.tsv   combined_read_statistics.tsv   combined_report.html
```

## Resume
Finished work is skipped on rerun (duplex BAMs, cleaned samples, complete BLAST XML, existing `.rma6`, finished assemblies; an interrupted Flye run is resumed); a workflow skips completed modules (`.done_<module>`); with nested folders only the unfinished units are run. `--force` redoes everything; `--dry-run` shows the plan.

## If dorado duplex crashes (segmentation fault)
`basecalling` writes dorado's own messages for every barcode to `01_basecalling/logs/dorado_duplex_<barcode>.log` and reports the exit code (139 = segmentation fault, 137 = killed, often out of memory). A crash is retried once with `DORADO_DUPLEX_RETRY_EXTRA` (default `--batchsize 64`; set it empty for no retry). A barcode that still fails does not stop the others: they are finished, the failed barcode is named, its pod5 subset and the demux BAMs are kept, and the run ends with an error. Rerun the same command after fixing the cause: finished barcodes are skipped. `DORADO_DUPLEX_EXTRA` (e.g. `--device cuda:0`) adds options to `dorado duplex` only.

## Important notes
* **Which reads are blasted — the default differs by module.** `MEGANise` blasts a **random 10 %** of the reads (seed `--seed`, default 1); `TrEase` uses **all** reads. In both you can choose ONE subset: `--bestQ-percent N` (best N % by error-probability quality, FASTQ only), `--longest-percent N` or `--random-percent N`. Giving any of them — also `--random-percent 100` — replaces the default, so `ONTanalyzer MEGANise ... --random-percent 100` blasts all reads and `ONTanalyzer TrEase ... --random-percent 10` uses 10 %. The same can be set in the config (`RANDOM_PERCENT`, `LONGEST_PERCENT`, `BEST_Q_PERCENT`). The MEGAN count check always compares against the FASTA that was really blasted.
* Removal of duplex-parent simplex reads needs the `dx` tag, which BAM carries. FASTQ input without `dx` in the headers cannot be filtered this way (a warning is printed).
* **MEGAN taxonomy without a mapping db:** `MEGANise` reads the accessions of all hits in the BLAST XML, asks the BLAST database for their TaxIDs (`blastdbcmd`), writes `03_MEGANise/acc2taxid.tsv` and calls blast2rma with `-s2t acc2taxid.tsv` (`--set MEGAN_TAXA_OPTION=-a2t` if your MEGAN version needs the accession option). `--blast-db` is required for `MEGANise`. `MEGAN_READS=short` selects short-read naive LCA.
* After each import `MEGANise` runs `rma2info -i <sample>.rma6 -m -c2c Taxonomy -n true -s > <sample>.summary.txt` (`--set MEGAN_SUMMARY=0` switches it off).
* Config search order: `-c FILE`, `$ONTANALYZER_CONFIG`, `./ONTanalyzer.conf`, `~/.config/ONTanalyzer/ONTanalyzer.conf`, `<bundle>/config/ONTanalyzer.conf`. Any setting: `--set KEY=VALUE`; `config/ONTanalyzer.conf.example` lists them all.

## Tests
```bash
bash tests/run_tests.sh          # modules, workflows, resume, tool paths
bash tests/test_features.sh      # nested folders, --flat/--pool, read statistics, reports, MEGAN counts, workflow aliases and removed old names
bash tests/test_features2.sh     # GENOMise (organelles, NCBI references, QC, BUSCO), tree methods, merged support
bash tests/test_help.sh          # --help pages of every module and workflow
bash tests/test_manual.sh        # every ONTanalyzer command in the tutorials of docs/ONTanalyzer_Manual.md is accepted (--dry-run)
bash tests/test_makesyntax.sh     # MakeSyntax: sentences -> commands, questions, --verify through the real parser, --teach
bash tests/test_contam.sh        # GENOMise contaminant removal: --contam-fasta (minimap2 + seqkit) and --contam-taxa (BLAST + MEGAN)
bash tests/test_installer.sh     # install.sh with a stand-in conda
bash tests/test_uninstall.sh     # install.sh + uninstall.sh
```
No GPU, network or real tools needed.

## Changes
**1.0.3** — new command `ONTanalyzer MakeSyntax "sentence"`: writes the complete command line(s) from a sentence and asks for what is missing (offline, nothing is run; `--answer`, `--no-ask`, `--verify`, `--save`, `--teach`). No change of analysis behaviour.
**1.0.2** — the `--help` pages are shorter (one line per option; the long explanations moved to the manual) and every page points to `docs/ONTanalyzer_Manual.md`, which has tutorials for all modules and workflows, a reference and the complete help text. No change of analysis behaviour. README: the read-statistics and `GENOMise_summary.tsv` descriptions no longer mention the removed Bacteria/Archaea step.
**1.0.1** — GENOMise: removal of contaminant reads by `--contam-fasta` (minimap2 + seqkit; `--contam-min-mapq`, `--contam-min-identity`, `--contam-min-fraction`, `--keep-contam-reads`) or by `--contam-taxa` (BLAST of all reads + MEGAN assignment; `--taxdump`); two new columns in `GENOMise_summary.tsv`; seqkit is installed by `install.sh`. `--help` / `-h` for the whole program and for every module and workflow (`ONTanalyzer basecalling --help`, `ONTanalyzer basecalling-cleanreads --help`, `ONTanalyzer ONT2cleanDuplex --help`, …): a page lists only the options of that part, plus the options every part understands; `ONTanalyzer --help-all` prints every page. **Kraken2 is removed completely** (`--exclude-bacteria`, `--exclude-archaea`, `--kraken-db`, the installer step, the config keys and the `kraken/` result folder; `GENOMise_summary.tsv` has no `reads_removed_bacteria_archaea` column any more): use `--contam-taxa Bacteria,Archaea` (BLAST + MEGAN) or `--contam-fasta` instead.
**1.0.0** — first public release.
