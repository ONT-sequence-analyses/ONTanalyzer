# ONTanalyzer — Manual

**Version 1.0.3** · nanopore **pod5 → duplex reads → clean reads → BLAST + MEGAN, read placement on trees, genome assembly**

This manual has three parts.

* **Part 1 — Tutorials.** Step-by-step recipes for the analyses you can do with the package. Every command in it is a command that `ONTanalyzer` accepts (they are checked with `--dry-run` for every release).
* **Part 2 — Reference.** Modules and workflows, input and output layout, databases, every setting of the config file.
* **Part 3 — Complete option reference.** The full, detailed text of every help page. The built-in `--help` pages are short; whatever they leave out is here.

In all examples `reads.fasta`, `pod5/`, `/db/nt` … are placeholders for your own files or folders.

---

# Part 1 — Tutorials

## Contents
1. First steps: check the installation
2. The whole pipeline: choose a workflow
3. Several runs or sub-folders in one command
4. Only basecalling and clean reads (no further analysis)
5. Clean reads from duplex BAMs you already have
6. BLAST + MEGAN from reads: `MEGANise`
7. MEGAN from BLAST XML you already have
8. Placing reads on a tree: `TrEase`
9. TrEase: tree methods, support values, alignment cleaning
10. Assembly from reads you already have
11. Threads and extra Flye options
12. Metagenome assembly
13. Removing contaminant reads with a contaminant FASTA (minimap2)
14. Removing contaminant reads by taxon (BLAST + MEGAN)
15. Assembling mitochondria and plastids first
16. Assembly quality control: BUSCO, QUAST, reference
17. Getting a BLAST database
18. Config file, `--set`, resume, `--force`, `--dry-run`
19. Reading the results and rebuilding the report
20. When something goes wrong
21. Writing the command from a sentence: `MakeSyntax`

---

## 1. First steps: check the installation

```bash
ONTanalyzer --help                # what the program does and which options exist
ONTanalyzer check                 # verify every program, the GPU, the databases
ONTanalyzer check GENOMise        # only what the assembly module needs (also: basecalling, cleanreads, MEGANise, TrEase, or a workflow)
ONTanalyzer check MEGANise --blast-db /db/nt     # what the BLAST + MEGAN module needs, incl. the database
ONTanalyzer check GENOMise --contam-taxa Bacteria     # ... incl. BLAST, MEGAN and the BLAST database
```

`check` lists every program with its path and version and says what is missing. Fix the missing ones with `./install.sh` (see the README), or give a path: `./install.sh --flye-path /opt/flye/bin/flye`.

Nothing is run by `check` except version queries. To see what a real command *would* do without running it, add `--dry-run` to it (tutorial 18).

---

## 2. The whole pipeline: choose a workflow

A workflow chains modules; `-i` is the input of the **first** one. Every workflow starts with `basecalling` (pod5 folder) except `cleanreads-MEGANise` (duplex BAM/FASTQ).

| you want | workflow (= stand-alone package) | result |
|---|---|---|
| reads per taxon in MEGAN | `basecalling-cleanreads-MEGANise` (= MEGANiseONT, alias `all`) | `03_MEGANise/*.rma6` |
| the same, from duplex BAMs | `cleanreads-MEGANise` | `03_MEGANise/*.rma6` |
| a genome assembly per barcode | `basecalling-cleanreads-GENOMise` (= GENOMiseONT) | `03_GENOMise/<barcode>/assembly.fasta` |
| individual reads placed on a tree | `basecalling-cleanreads-TrEase` (= ONTrEase) | `03_TrEase/<barcode>/trees/…` |
| only clean reads | `basecalling-cleanreads` (= ONT2cleanDuplex) | `02_cleanreads/fastq/*.clean.fastq` |

```bash
# multiplexed run (barcoded kit), taxonomic classification:
ONTanalyzer basecalling-cleanreads-MEGANise -i pod5 -o results/run1 --kit SQK-NBD114-24 --blast-db /db/nt

# the same pipeline, assembly instead of BLAST:
ONTanalyzer basecalling-cleanreads-GENOMise -i pod5 -o results/run1 --kit SQK-NBD114-24 --busco-lineage fungi_odb10

# one sample, no barcodes (ligation kit):
ONTanalyzer basecalling-cleanreads-GENOMise -i pod5 -o results/sample1 --kit SQK-LSK114 --busco-lineage stramenopiles_odb10

# placement of the reads of every barcode on trees:
ONTanalyzer basecalling-cleanreads-TrEase -i pod5 -o results/run1 --kit SQK-NBD114-24 --blast-db /db/nt --tree fastme,raxml-ng
```

What happens, per barcode:

1. **basecalling** — `dorado basecaller --kit-name`, `dorado demux`, a pod5 subset per barcode, `dorado duplex`. Result: `01_basecalling/duplex/barcode01.duplex.bam`, … and a table of duplex read counts. With a kit without barcodes, `dorado duplex` runs once on the whole run.
2. **cleanreads** — simplex reads that went into a duplex read are removed, adapters and barcodes trimmed (primers never), porechop, then a filter on read quality (`--min-q`, default 20), length (`--min-len`, default 1000) and GC. Result: `02_cleanreads/fastq/*.clean.fastq`.
3. **the analysis module** — see the tutorials for MEGANise (6, 7), TrEase (8, 9) and GENOMise (10–16).

At the end an HTML report is written: `results/run1/ONTanalyzer_report.html`.

**Notes**

* `--kit` is required for `basecalling` and `cleanreads`; it decides whether the run is barcoded. A kit that is not in the built-in list makes ONTanalyzer ask, or you say it yourself: `--multiplexed yes`.
* A faster, less accurate basecalling model: `--model hac` (default `sup`).
* The module you need is not in a workflow (for example TrEase after `cleanreads-…`)? Run the modules one after the other with the same `-o` (tutorial 4).
* The package names work as workflow names: `ONTanalyzer MEGANiseONT -i pod5 -o out --kit … --blast-db …`.
* The command can be run again: finished steps are skipped (tutorial 18). Use `--dry-run` first on a new data set.

---

## 3. Several runs or sub-folders in one command

**Situation:** a project folder with several runs, each with its own `pod5` folder somewhere below.

```
project/
  run1/pod5/*.pod5
  run2/sub/pod5/*.pod5
```

```bash
ONTanalyzer basecalling-cleanreads-GENOMise -i project -o results --kit SQK-NBD114-24
```

Every folder (at any depth) that directly holds the input files of the first module (`.pod5` here) is analysed **on its own**. Results go to `results/run1/…` and `results/run2/sub/…`. Extra files:

| file | content |
|---|---|
| `results/unit_map.tsv` | result folder, input folder, number of input files, run name, status |
| `results/combined_read_statistics.tsv` | the read statistics of all folders in one table |
| `results/combined_report.html` | links to the report of every folder |
| `results/<unit>/input_path.txt` | where the data of this folder came from |

A failing folder does not stop the others. The exit status is 1 if any folder failed; run the same command again and only the unfinished folders are redone.

Folders called `*_fail`, `*_skip` and hidden folders are skipped. To include them: `--include-fail-skip`.

### `--flat` and `--pool` (from `cleanreads` on)

These do not exist for `basecalling` (every pod5 folder is always its own unit). From `cleanreads` on:

| option | meaning |
|---|---|
| *(none)* | every folder = its own analysis, own result folder |
| `--flat` | ONE run: a folder with sub-folders = one sample per sub-folder, all results together in the output folder |
| `--pool` | merge the reads of the files into ONE sample |
| `--flat --pool` | merge the reads of all folders into ONE sample (one assembly, one tree analysis, …) |

```bash
# five sequencing files of the same genome, in folders lane1/ … lane5/, should give ONE assembly:
ONTanalyzer cleanreads -i duplex_bams -o results --kit SQK-NBD114-24 --flat --pool
```

For `MEGANise` and `TrEase` as first module the same rules apply to folders of FASTA/FASTQ (or BLAST XML) files; `--pool` exists for `cleanreads` and `GENOMise` only.

---

## 4. Only basecalling and clean reads (no further analysis)

```bash
ONTanalyzer basecalling-cleanreads -i pod5 -o results/run1 --kit SQK-NBD114-24
```

This is the same thing the stand-alone package **ONT2cleanDuplex** does. The result is `results/run1/02_cleanreads/fastq/*.clean.fastq` and the same reads as FASTA in `fasta/`, plus a table of how many reads were left after every step.

Or run the modules one by one, with the same `-o` (a module without `-i` reads the output of the previous module):

```bash
ONTanalyzer basecalling -i pod5 -o results/run1 --kit SQK-NBD114-24
ONTanalyzer cleanreads  -o results/run1 --kit SQK-NBD114-24
ONTanalyzer GENOMise    -o results/run1 --busco-lineage fungi_odb10      # or MEGANise / TrEase, with --blast-db
```

This is also how you combine modules that are not a ready-made workflow, for example the assembly **and** the BLAST + MEGAN classification of the same clean reads, or the tree analysis of a MEGAN run.

This is useful when you want to look at the duplex counts before you go on, or to change a setting between the steps.

---

## 5. Clean reads from duplex BAMs you already have

**Situation:** the basecalling was done elsewhere; you have duplex BAM (or FASTQ) files.

```bash
ONTanalyzer cleanreads -i duplex_bams -o results/run1 --kit SQK-NBD114-24
ONTanalyzer cleanreads-MEGANise -i duplex_bams -o results/run1 --kit SQK-NBD114-24 --blast-db /db/nt    # cleaning + BLAST + MEGAN in one command
```

Input shapes: one BAM/FASTQ file = one sample; a folder of files = one sample per file; with `--pool` all files of a folder = one sample.

**Changing the filters**

```bash
ONTanalyzer cleanreads -i duplex_bams -o results/run1 --kit SQK-NBD114-24 --min-q 18 --min-len 500
ONTanalyzer cleanreads -i duplex_bams -o results/run1 --kit SQK-NBD114-24 --set USE_PORECHOP=0      # no porechop
ONTanalyzer cleanreads -i duplex_bams -o results/run1 --kit SQK-NBD114-24 --set MIN_GC=0.2 --set MAX_GC=0.8
```

The read quality is the error-probability based one: `Q = −10·log10(mean(10^(−q/10)))` over the bases of the read. A mean of Phred values is never used (a read with Q10 and Q20 bases is Q 12.6, not 15).

---

## 6. BLAST + MEGAN from reads: `MEGANise`

**Situation:** clean reads (FASTA or FASTQ) and a local BLAST database; you want the number of reads per taxon in MEGAN.

```bash
ONTanalyzer MEGANise -i fasta -o results --blast-db /db/nt --blast-threads 8
```

What happens:

1. FASTQ input is converted to FASTA; the reads to blast are chosen (default: **a random 10 %**, see below).
2. `blastn -outfmt 5` against `--blast-db` → `03_MEGANise/blast_xml/*.xml`.
3. The TaxIDs of the hits are read from the BLAST database and written to `03_MEGANise/acc2taxid.tsv` — **no MEGAN mapping file is needed**.
4. `blast2rma` imports every XML into MEGAN with the **long-read LCA** and counts the **number of reads** per taxon → `03_MEGANise/<sample>.rma6`, plus `<sample>.summary.txt` (taxonomy summary) and a read-count check.

**Choosing the reads to blast** (at most ONE of the three; giving any of them replaces the default):

```bash
ONTanalyzer MEGANise -i fasta -o results --blast-db /db/nt                           # default: a random 10 % of the reads
ONTanalyzer MEGANise -i fasta -o results --blast-db /db/nt --random-percent 100      # all reads
ONTanalyzer MEGANise -i reads.fastq -o results --blast-db /db/nt --bestQ-percent 50  # the best 50 % by read quality (FASTQ only)
ONTanalyzer MEGANise -i fasta -o results --blast-db /db/nt --longest-percent 30      # the longest 30 %
ONTanalyzer MEGANise -i fasta -o results --blast-db /db/nt --random-percent 20 --seed 7
```

**Other options**

| option | meaning |
|---|---|
| `--blast-threads N` | blastn threads (default 4) |
| `--blast-only` | stop after the BLAST XML (no MEGAN import) — useful on a machine without MEGAN |
| `--assign alignedBases` | MEGAN counts nucleotides instead of reads (default `readCount`) |
| `--set MEGAN_READS=short` | short-read naive LCA instead of long-read LCA |
| `--set BLAST_EVALUE=1e-20` | the e-value of the search (default `10e-30`); also `BLAST_MAX_TARGET_SEQS` (10) and `BLAST_EXTRA` |
| `MEGAN_DIR` (config) | the MEGAN folder that holds `tools/blast2rma` |

Open the `.rma6` files in MEGAN. The XML file names carry the settings: `BC01.fasta-10-10e30-nt.xml` = sample, hits kept per read (`BLAST_MAX_TARGET_SEQS`), e-value (`10e-30`), database name.

---

## 7. MEGAN from BLAST XML you already have

**Situation:** the BLAST search was done before (or elsewhere); you only need the MEGAN import.

```bash
ONTanalyzer MEGANise -i xmls -o results --fasta-dir fasta --blast-db /db/nt
```

* `-i` is a BLAST XML file or a folder of them (XML made with `-outfmt 5`); `--fasta-dir` holds the query FASTA files the XML was made from (MEGAN needs the reads).
* `--blast-db` is still needed: the TaxIDs of the hits are looked up in it, so use the database the XML was made with.
* The BLAST search is skipped.

Two steps on two machines:

```bash
ONTanalyzer MEGANise -i fasta -o results --blast-db /db/nt --blast-only       # the machine with the database
ONTanalyzer MEGANise -i results/03_MEGANise/blast_xml -o results2 --fasta-dir fasta --blast-db /db/nt   # the machine with MEGAN
```

---

## 8. Placing reads on a tree: `TrEase`

**Situation:** you want to see where individual reads fall in a phylogeny — which known sequences they are closest to.

```bash
ONTanalyzer TrEase -i reads.fasta -o results --blast-db /db/nt
```

What happens, per sample (a folder of files gives one analysis per file):

1. `blastn` of the reads against `--blast-db`; the **best hit** of every read (highest bit score) is kept.
2. The hit region is cut out of the subject sequence — the unaligned ends of the read are projected onto the subject and `--flank-percent` (default 5 %) of the read length is added on each side; sequences on the minus strand are reverse-complemented.
3. Reads + hit sequences go into `intermediate_dataset.fasta` (reads `Q_…`, hits `H_<accession>_<from>-<to>_<fwd|rev>`).
4. Identical, contained and reverse-complement copies are removed (CD-HIT); the table `dedup_clusters.tsv` says what went into which representative.
5. MAFFT aligns (`--auto --adjustdirection`); the alignment is cleaned (tutorial 9).
6. The tree: **FastME** by default, with 1000 bootstrap replicates.

Result: `03_TrEase/<sample>/trees/fastme/tree.nwk` (+ `.png`, `.svg`), and a copy of the tree of the first method that worked in `03_TrEase/<sample>/tree.nwk/.png/.svg`. `hits_table.tsv` lists every read with its hit (`no_hit` and `fetch_failed` too).

**Which reads:** all reads by default (the opposite of MEGANise). With thousands of reads the alignment and the trees get slow: use a subset.

```bash
ONTanalyzer TrEase -i reads.fasta -o results --blast-db /db/nt --random-percent 10
ONTanalyzer TrEase -i reads.fastq -o results --blast-db /db/nt --bestQ-percent 20
ONTanalyzer TrEase -i reads.fasta -o results --blast-db /db/nt --longest-percent 10 --blast-threads 16
```

A tree needs at least 4 distinct sequences.

---

## 9. TrEase: tree methods, support values, alignment cleaning

**Several methods in one run** — the first one gives the topology:

```bash
ONTanalyzer TrEase -i reads.fasta -o results --blast-db /db/nt --tree fastme,raxml-ng,mrbayes
```

| method | default settings | options |
|---|---|---|
| **FastME** | TN93, 1000 bootstrap replicates (shown as percent) | `--fastme-model T\|4\|K\|J\|p\|L`, `--bootstrap N` (0 = none) |
| **RAxML-NG** | `--all`: ML search + 1000 bootstrap replicates, model GTR+I+G | `--raxml-model M`, `--bootstrap N` |
| **MrBayes** | GTR (`nst=6`), 5 000 000 generations, 30 % burn-in, 2 runs × 4 chains, sampling every 1000 | `--mrbayes-ngen N`, `--mrbayes-burnin F` (`0.30` or `30`) |

```bash
ONTanalyzer TrEase -i reads.fasta -o results --blast-db /db/nt --tree raxml-ng --raxml-model GTR+G --bootstrap 500
ONTanalyzer TrEase -i reads.fasta -o results --blast-db /db/nt --tree mrbayes --mrbayes-ngen 1000000 --mrbayes-burnin 0.25
```

* The trees stay **as the programs wrote them** in `trees/<method>/` (`raw/` holds the programs' own files). MrBayes writes `convergence.tsv`; an average standard deviation of split frequencies above 0.01 gives a warning that the runs have not converged.
* A method that fails is reported and skipped; the others go on. If no method gives a tree the run ends with an error.
* **Merged support values:** with more than one method, the support of every clade in every method is written onto the topology of the first tree as percentages with three digits, separated by `/` — for `--tree fastme,raxml-ng,mrbayes`, `100/087/034`. `XXX` = the clade is not in that method's tree, `---` = the clade is there but has no value; MrBayes posterior probabilities are multiplied by 100. Files: `trees/merged_support/tree_merged_support.nwk/.png/.svg` and `merged_support.tsv`. Switch off with `--no-merge-support`.

**Alignment cleaning** (the trees are built from `aligned_clean.fasta`; `aligned.fasta` stays the full MAFFT alignment):

1. **Crop** — the reference is the **first query sequence**; every column left of its first and right of its last nucleotide is removed from all sequences.
2. **Remove gappy sequences** — a sequence with more than 80 % gaps in the cropped alignment is dropped (`--max-gap-percent N`; the reference is never dropped).
3. What was removed is in `cleaning_report.tsv`, `dropped_sequences.tsv` and `TrEase_summary.tsv`.

---

## 10. Assembly from reads you already have

```bash
ONTanalyzer GENOMise -i reads.fastq.gz -o asm --busco-lineage fungi_odb10
```

* `-i` may be one FASTA/FASTQ file or a folder of them. A folder is assembled **together** (one assembly); with `--flye-per-file` every file is assembled on its own.
* Read type for Flye: `nano-hq` by default (duplex / Q20+ reads). For older, less accurate reads: `--flye-reads nano-raw`.
* Polishing iterations: `--flye-iterations 3` (default).
* Without `-o` the output goes to `./GENOMise_out`.

The result, per sample, in `asm/<sample>/`:

| file | content |
|---|---|
| `assembly.fasta`, `assembly_info.txt`, `flye.log` | the Flye assembly |
| `read_flow.tsv` | reads, bases, N50 and mean Q after every read-removing step |
| `reads_used_for_assembly.*.gz` | the reads that really went into Flye |
| `qc/` | QUAST, gfastats, Inspector, BUSCO, `qc_summary.tsv` |
| `asm/GENOMise_summary.tsv` | one row per sample: reads in / removed / used, contigs, length, N50, circular contigs, mitochondrial and chloroplast contigs |

---

## 11. Threads and extra Flye options

```bash
ONTanalyzer GENOMise -i reads.fastq.gz -o asm -t 64
ONTanalyzer GENOMise -i reads.fastq.gz -o asm --flye-threads 64
ONTanalyzer GENOMise -i reads.fastq.gz -o asm --set FLYE_EXTRA="--genome-size 100m --asm-coverage 40"
```

* `-t N` sets the threads of the whole program. `--flye-threads N` sets Flye alone. If neither is given, Flye uses **12**.
* `-t` / `--flye-threads` also drive minimap2, QUAST, Inspector and BUSCO.
* `FLYE_EXTRA` takes any further Flye options, written as one string. `--asm-coverage 40` makes Flye use only the longest reads for the initial assembly (it needs `--genome-size`).
* To see what will be run, add `--dry-run`: it prints the Flye command line, including `--threads`.

---

## 12. Metagenome assembly

```bash
ONTanalyzer GENOMise -i reads.fastq.gz -o metaasm --meta
```

`--meta` switches Flye to its metagenome mode (default off). Without `-o` the output goes to `./metaGENOMise_out`. Use `--busco-lineage` only if you know what lineage you expect; for a mixed sample leave it out.

---

## 13. Removing contaminant reads with a contaminant FASTA (minimap2)

**Situation:** you know what the contaminants are (bacteria, human, the host …) and have their genomes in one FASTA file.

```bash
ONTanalyzer GENOMise -i reads.fastq.gz -o asm --contam-fasta contaminants.fasta
```

What is done:

1. `minimap2 -x map-ont -d contaminants.mmi contaminants.fasta` (once per run)
2. `minimap2 -x map-ont --secondary=no -c contaminants.mmi reads > hits.paf`
3. a read is a contaminant if its hits with **MAPQ ≥ 20** and **identity ≥ 0.85** (matches / alignment length) cover **≥ 50 %** of the read
4. `seqkit grep -v -f contaminant_read_ids.txt` — the other reads go on to the assembly

Change the thresholds:

```bash
ONTanalyzer GENOMise -i reads.fastq.gz -o asm --contam-fasta contaminants.fasta \
    --contam-min-mapq 30 --contam-min-identity 0.9 --contam-min-fraction 0.6
```

* `--contam-min-identity 0` switches the identity filter off; minimap2 then runs without `-c`, which is faster.
* `--keep-contam-reads` also saves the removed reads, so you can look at what was removed.
* Written to `asm/<sample>/contamination/`: `hits.paf`, `contaminant_read_ids.txt`, `contaminant_summary.tsv` (a table per contaminant sequence).
* The column `reads_removed_contam_fasta` in `GENOMise_summary.tsv` says how many reads were removed.

**How to build the contaminant FASTA:** simply concatenate the genomes: `cat bacteria_genome1.fa human.fa phix.fa > contaminants.fasta`. Do not put your target organism, or a close relative of it, into the file.

---

## 14. Removing contaminant reads by taxon (BLAST + MEGAN)

**Situation:** you do not know exactly what the contaminants are, but you know which taxa you want to get rid of (all bacteria, human …).

```bash
ONTanalyzer GENOMise -i reads.fastq.gz -o asm \
    --contam-taxa "Bacteria,Homo sapiens" \
    --blast-db /db/nt --taxdump /db/taxdump --blast-threads 32
```

What is done:

1. `blastn` of **every** read against the BLAST database (`--blast-db`) — this is slow for a large data set; give it threads (`--blast-threads`).
2. MEGAN (`blast2rma`, long-read LCA) assigns every read to a taxon.
3. The read→taxon table is written (`rma2info -r2c`).
4. A read is removed when it is assigned to one of the listed taxa **or to anything below them**.

**Reads that stay:** reads without a BLAST hit, reads MEGAN could not assign, reads assigned *above* the listed taxon (e.g. to “cellular organisms”) and reads in sibling lineages. Only reads with a positive assignment inside the listed taxa are removed. Check `contamination/taxa/read_to_taxon.tsv` on your own data before relying on it.

**Prerequisites** (`ONTanalyzer check GENOMise --contam-taxa Bacteria` tells you):

* BLAST+ and MEGAN — installed by `./install.sh`, or `--blast-path`, `--megan-dir`. Not needed if you only use `--contam-fasta`.
* A BLAST database — NCBI `nt` (> 300 GB: `./install.sh --with-nt /data/blast`), or any nucleotide database with the taxa you want removed. Give it with `--blast-db` or `BLAST_DB` in the config.
* The NCBI taxonomy for the names you give. Either online, or offline from an unpacked `taxdump.tar.gz` with `--taxdump DIR` (<https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump.tar.gz>).

Names or TaxIDs are both accepted: `--contam-taxa "Bacteria,9606"`.

The BLAST search follows the settings `BLAST_EVALUE` (default `10e-30`), `BLAST_MAX_TARGET_SEQS` (10) and `BLAST_EXTRA`, e.g. `--set BLAST_EVALUE=1e-20`.

### Both ways together

```bash
ONTanalyzer GENOMise -i reads.fastq.gz -o asm \
    --contam-fasta phix_and_human.fasta \
    --contam-taxa "Bacteria" --blast-db /db/nt --taxdump /db/taxdump
```

The order is always: contaminant FASTA → contaminant taxa → organelles. Every step is a row in `read_flow.tsv` and a column in `GENOMise_summary.tsv`. The fast minimap2 step first means fewer reads for the slow BLAST step.

---

## 15. Assembling mitochondria and plastids first

**Situation:** a plant or alga; the organelle reads are many times more abundant than nuclear reads and disturb the assembly.

```bash
ONTanalyzer GENOMise -i reads.fastq.gz -o asm \
    --assemble-organelles --organelle-taxon Viridiplantae
```

What is done:

1. Reads that align (≥ 50 % of the read, ≥ 1 kb) to the organelle references are picked with minimap2.
2. They are assembled with `flye --meta`.
3. The contigs are classified as mitochondrial or plastid, circularity is reported; written to `organelles/` (`mitochondrion.fasta`, `chloroplast.fasta`, `organelle_summary.tsv`).
4. Reads that match the organelle assembly (≥ 90 % of the read, identity ≥ 0.9) are removed from the data set, then the rest is assembled. Reads with only a partial match (NUMTs, NUPTs) stay.

**References:** `--organelle-taxon X` downloads the RefSeq organelle genomes of that taxon from NCBI (name or TaxID; at most `--organelle-max-refs`, default 20, per type; kept in `--organelle-cache`). Or give your own: `--ref-mito mito.fasta --ref-chlo chloroplast.fasta`. The assembled organelle is compared with your references afterwards.

```bash
# own references, no download:
ONTanalyzer GENOMise -i reads.fastq.gz -o asm --assemble-organelles --ref-mito mito.fasta --ref-chlo chloroplast.fasta
```

---

## 16. Assembly quality control: BUSCO, QUAST, reference

QUAST, gfastats, Inspector and BUSCO run by default.

```bash
ONTanalyzer GENOMise -i reads.fastq.gz -o asm --busco-lineage embryophyta_odb10 --busco-download-path /db/busco
ONTanalyzer GENOMise -i reads.fastq.gz -o asm --reference related_genome.fasta
ONTanalyzer GENOMise -i reads.fastq.gz -o asm --skip-busco --skip-inspector
```

* `--busco-download-path` keeps BUSCO's lineage datasets (downloaded at first use) so they can be reused, also offline.
* `--reference FILE` gives QUAST a reference to compare with.
* `--skip-quast --skip-gfastats --skip-inspector --skip-busco` switch tools off.
* A failing QC tool (for example BUSCO without internet) does not stop the run; the assembly is kept and the failure is in the log.

---

## 17. Getting a BLAST database

MEGANise, TrEase and `GENOMise --contam-taxa` need a local BLAST nucleotide database. NCBI `nt` is the usual choice (> 300 GB).

```bash
mkdir -p /data/blastdb && cd /data/blastdb
update_blastdb.pl --decompress nt          # the full nt (resumable: run the same command again)
update_blastdb.pl --decompress core_nt     # smaller alternative: nt without most eukaryotic chromosomes
```

`update_blastdb.pl` is part of BLAST+, which `install.sh` installs; or let the installer do it: `./install.sh --with-nt /data/blastdb`.

Tell ONTanalyzer where it is with the path **with the database name and without any extension** — `/data/blastdb/nt` (not the folder, not `nt.000.nhr`):

```bash
ONTanalyzer MEGANise -i fasta -o results --blast-db /data/blastdb/nt          # per run
```

or once in the config: `BLAST_DB=/data/blastdb/nt`. `ONTanalyzer check MEGANise` runs `blastdbcmd -info` on it. The same database is used to look up the TaxIDs of the hits, so BLAST XML must have been made with it. Your own database made with `makeblastdb -parse_seqids -taxid_map …` also works if it carries TaxIDs.

---

## 18. Config file, `--set`, resume, `--force`, `--dry-run`

**Precedence:** built-in defaults < config file < command line.

The config file is looked for in this order: `-c FILE`, `./ONTanalyzer.conf`, `~/.config/ONTanalyzer/ONTanalyzer.conf`, `<package>/config/ONTanalyzer.conf` (written by `install.sh`). A commented example with every setting is `config/ONTanalyzer.conf.example`; it is a plain shell file (`KEY=value`, no spaces around `=`).

```bash
ONTanalyzer cleanreads -i duplex_bams -o out --kit SQK-NBD114-24 -c my_settings.conf
ONTanalyzer GENOMise -i reads.fastq.gz -o asm --set FLYE_ITERATIONS=2 --set BUSCO_LINEAGE=fungi_odb10
```

`--set KEY=VALUE` overrides any setting for this run only (one `--set` per setting). The list of keys: Part 2, section “Config keys”.

**Resume.** Finished work is skipped when you run the same command again: duplex BAMs, cleaned samples, finished assemblies (an interrupted Flye run is resumed). A workflow skips modules that are complete (`.done_<module>`). With nested folders only the unfinished folders are run.

**`--force`** redoes everything.

**`--dry-run`** prints the plan and every command, and changes nothing:

```bash
ONTanalyzer basecalling-cleanreads-GENOMise -i pod5 -o results/run1 --kit SQK-NBD114-24 --dry-run
```

Use it to check a new command line, and to see exactly which tool is called with which options.

---

## 19. Reading the results and rebuilding the report

```
results/run1/
  01_basecalling/   duplex/<barcode>.duplex.bam    counts/duplex_counts.tsv
  02_cleanreads/    fastq/*.clean.fastq   fasta/BCnn.fasta   cleanreads_report.tsv/.html   sample_map.tsv   skipped_samples.txt
  03_MEGANise/      blast_xml/*.xml   *.rma6   *.summary.txt   acc2taxid.tsv   megan_batch_summary_*.csv
  03_GENOMise/      <sample>/assembly.fasta …   GENOMise_summary.tsv
  03_TrEase/        <sample>/ (alignment, trees/)   TrEase_summary.tsv
  logs/             run_info.tsv   software_versions.tsv   <module>.log
  read_statistics.tsv   ONTanalyzer_report.html   report_tables/   report_plots/
```

Only the folders of the modules that ran exist. Where to look first:

| question | file |
|---|---|
| How many duplex reads per barcode? | `01_basecalling/counts/duplex_counts.tsv` |
| How many reads were lost in each cleaning step? | `02_cleanreads/cleanreads_report.tsv`, or `read_statistics.tsv` |
| Which barcode became which sample? | `02_cleanreads/sample_map.tsv` |
| Which taxa, and how many reads each? | the `.rma6` in MEGAN, or `03_MEGANise/<sample>.summary.txt` |
| Did every read get counted? | the read-count check of MEGANise (in the log and the report) |
| Which sequences are the reads closest to? | `03_TrEase/<sample>/hits_table.tsv`, the trees in `trees/` |
| How good is the assembly? | `03_GENOMise/GENOMise_summary.tsv`, `<sample>/qc/qc_summary.tsv` |
| What was removed as contamination, and how much? | `GENOMise_summary.tsv` (columns `reads_removed_*`), `<sample>/read_flow.tsv`, `<sample>/contamination/` |
| Which software and version did what? | `logs/software_versions.tsv` (also in the report) |
| What exactly was the command line? | the report, section “run summary”, and `logs/run_info.tsv` |

The report `ONTanalyzer_report.html` is one self-contained file with the plots embedded. To rebuild it for a finished run (for example after you edited a table):

```bash
ONTanalyzer report -o results/run1
```

`--no-report` on a run switches the automatic report off.

---

## 20. When something goes wrong

| symptom | what to do |
|---|---|
| “unknown option” | `ONTanalyzer <module> --help` shows what that module accepts. Options are per module: for example `--contam-fasta` is a GENOMise option. |
| a tool is not found | `ONTanalyzer check`; then `./install.sh` or `./install.sh --<tool>-path /path/to/tool`; a path in `config/ONTanalyzer.conf` beats the same tool in `PATH` |
| `dorado duplex` crashes (exit 139 = segmentation fault, 137 = killed, often out of memory) | the log is `01_basecalling/logs/dorado_duplex_<barcode>.log`. A crash is retried once with `--batchsize 64`. Set `DORADO_DUPLEX_RETRY_EXTRA` to change that, or `DORADO_DUPLEX_EXTRA="--device cuda:0"` to choose a GPU |
| Flye uses fewer threads than expected | `-t` or `--flye-threads` was not given → Flye uses 12. Run with `--dry-run` and look at the Flye command line |
| the run stopped half way | run the same command again; finished work is skipped |
| a folder failed in a nested run | see its status in `unit_map.tsv` and its log; the other folders are complete; fix and rerun |
| MEGANise: counts do not match | the read-count check compares with the FASTA that was really blasted; with the default 10 % that is 10 % of the reads, not all of them |
| MEGANise: no taxa / “taxon unknown” | `--blast-db` must be the database the XML was made with (the TaxIDs are read from it); check `acc2taxid.tsv` is not empty; `--set MEGAN_TAXA_OPTION=-a2t` if your MEGAN version needs the accession option |
| TrEase: “not enough sequences” | a tree needs at least 4 distinct sequences; look at `hits_table.tsv` (`no_hit`, `fetch_failed`) and `dropped_sequences.tsv` |
| TrEase is very slow | too many reads: `--random-percent 10`, `--longest-percent` or `--bestQ-percent`; a MrBayes run with the default 5 000 000 generations is long: `--mrbayes-ngen 1000000` |
| `--contam-taxa` removes nothing | check `contamination/taxa/read_to_taxon.tsv`: are the reads assigned at all? Is the database the right one? Is the taxon spelled as in the NCBI taxonomy (or use its TaxID)? |
| too many reads removed by `--contam-fasta` | raise `--contam-min-mapq`, `--contam-min-identity` or `--contam-min-fraction`; look at `contaminant_summary.tsv`; check that the contaminant FASTA does not contain your own organism |
| BUSCO fails | usually no internet for the lineage download: use `--busco-download-path` with a folder that holds the dataset |
| the report is missing | the run was started with `--no-report`, or it failed before the end: `ONTanalyzer report -o OUTDIR` |

## 21. Writing the command from a sentence: `MakeSyntax`

`ONTanalyzer MakeSyntax "…"` turns a sentence into the complete command line (or the few command lines) that do what you describe. It **prints commands only; it
never runs anything**, and it works **offline** — there is no AI service behind it: it looks for the words people use for the options (typos are tolerated,
`organnel` is understood), reads numbers (`2000`, `2 kb`, `q10`, `10q`, `>= 10`, `10 percent`, `32 threads`) and then checks what every command needs.
**What is missing is asked for**, one question at a time, instead of printing an incomplete command. If you run it in a script (or add `--no-ask`), the open
questions are printed together with the `--answer` options that answer them, and the exit status is 2.

Example — the sentence says nothing about the organism's genus, the kit, the paths or the BLAST database:

```bash
ONTanalyzer MakeSyntax "fastq input, reads >= 2000 len >= 10q, bacterial remove and assembled organnel, then genome, organism is a oomycete" --no-ask
```
```text
I understood:
  goal                     assembly   ("assembled")
  input kind               fastq   ("fastq")
  minimum quality          Q10   ("10q")
  minimum length           2000 bases   ("2000")
  organelles               assemble first, separately   ("organnel")
  contamination            remove Bacteria   ("bacterial")
  organism                 oomycete   ("oomycete")

I need 5 more answer(s) before I can give you a complete command:
 1. Which genus or species of oomycete? (NCBI name or TaxID - decides which organelle references are downloaded)
      Enter = use the whole group 'Oomycota' (few close references)
 2. Where is the BLAST database (e.g. /db/nt)?  (needed to find the contaminant reads)
 3. Which sequencing kit was used?  (e.g. SQK-NBD114-24, SQK-LSK114; needed to trim adapters / barcodes)
 4. Path of the FASTQ file or folder?
 5. Name of the output folder?

Rerun with the answers, e.g.:
  ONTanalyzer MakeSyntax 'fastq input, reads >= 2000 len >= 10q, bacterial remove and assembled organnel, then genome, organism is a oomycete' --answer organelle_taxon=<...> --answer blast_db=<...> --answer kit=<...> --answer input=<...> --answer outdir=<...>
(or run it in a terminal without --no-ask: it then asks the questions one by one)
```

Give the answers in advance (or answer the questions in the terminal when you do not use `--no-ask`):

```bash
ONTanalyzer MakeSyntax "fastq input, reads >= 2000 len >= 10q, bacterial remove and assembled organnel, then genome, organism is a oomycete" \
    --answer organelle_taxon=Phytophthora \
    --answer blast_db=/db/nt \
    --answer kit=SQK-LSK114 \
    --answer input=/data/run7/fastq \
    --answer outdir=asm_run7
```
```text
I understood:
  goal                     assembly   ("assembled")
  input kind               fastq   ("fastq")
  minimum quality          Q10   ("10q")
  minimum length           2000 bases   ("2000")
  organelles               assemble first, separately   ("organnel")
  contamination            remove Bacteria   ("bacterial")
  organism                 oomycete   ("oomycete")

Run these 2 commands one after the other (same output folder):

  ONTanalyzer cleanreads -i /data/run7/fastq -o asm_run7 --kit SQK-LSK114 --min-len 2000 \
        --min-q 10

  ONTanalyzer GENOMise -o asm_run7 --blast-db /db/nt --contam-taxa Bacteria --assemble-organelles \
        --organelle-taxon Phytophthora --busco-lineage stramenopiles_odb10

What the options do:
  --kit SQK-LSK114                   sequencing kit SQK-LSK114
  --min-len 2000                     keep reads of at least 2000 bases
  --min-q 10                         keep reads with an average quality of at least Q10
  --blast-db /db/nt                  BLAST database /db/nt
  --contam-taxa Bacteria             remove reads that BLAST + MEGAN assign to: Bacteria
  --assemble-organelles              assemble mitochondria / plastids first, remove their reads, then assemble the rest
  --organelle-taxon Phytophthora     download the RefSeq organelle references of Phytophthora
  --busco-lineage stramenopiles_odb10 BUSCO lineage stramenopiles_odb10

Why 2 commands: no workflow of ONTanalyzer covers all these steps. The later commands have no -i: each takes the output of the earlier one
from the same output folder.
Note: BUSCO lineage stramenopiles_odb10 was chosen from the organism (oomycete). Check the name with 'busco --list-datasets' for your BUSCO version, or delete the option to let BUSCO choose (auto-lineage).
Note: no --taxdump: the taxonomy of the contaminant taxa is asked from NCBI online (needs internet). For an offline run add  --taxdump /path/to/taxdump

Before running: 'ONTanalyzer check <module>' tests that the needed programs are installed (ONTanalyzer check cleanreads; ONTanalyzer check GENOMise); add --dry-run to any command to see the plan first.
```

Things to know

* Every command is built only from the options of **this** package; words it does not use are listed under "Words not used", so nothing is silently ignored.
* When no single workflow of the package covers everything the sentence asks for, the output is **several commands for the same output folder**, run one
  after the other; the later ones have no `-i` and take the result of the earlier one.
* `--verify` runs every printed command with `--dry-run` through the real program (needs the programs of the package, nothing is analysed) and stops with status 4
  if one of them is not accepted. `--save FILE` also writes the commands to a shell script. `--quiet` prints only the commands.
* Taught phrases: when it does not know a word you use, `--teach "PHRASE" --means "WHAT"` remembers it for you (`--means` is a list of options of this package, e.g.
  `"--contam-taxa Bacteria"`, or `concept:NAME`); `--phrasebook` lists the taught phrases and the concepts; `--forget "PHRASE"` removes one. Your phrasebook is
  `~/.config/ONTanalyzer/makesyntax_phrases.tsv`; `config/makesyntax_phrases.tsv` in the package folder (create it, same format) is shared with the whole lab.
* Names that come from the organism (the BUSCO lineage, the taxon for the organelle references) are suggestions: check the BUSCO lineage with
  `busco --list-datasets` for the version you installed, or delete the option to let BUSCO choose.
* The explanation under "What the options do" and the notes are part of the output: read them before you run the commands, and run `ONTanalyzer check` for the modules
  used.

---

# Part 2 — Reference

## Modules and workflows

| module | input → output | what it does |
|---|---|---|
| `basecalling` | pod5 folder → `01_basecalling/duplex/*.duplex.bam`, `counts/duplex_counts.tsv` | multiplexing kit: `dorado basecaller --kit-name` → `dorado demux --no-classify` → per barcode: read IDs → `pod5 subset` → `dorado duplex`. Other kits: `dorado duplex` on the whole run. Simplex calls, demux BAMs and pod5 subsets are deleted afterwards (`--keep-intermediate` keeps them). |
| `cleanreads` | duplex BAM/FASTQ → `02_cleanreads/` | remove simplex reads that contributed to duplex reads (`dx:i:-1`) → trim adapters and barcodes (multiplexed: `dorado demux --kit-name` again per barcode; otherwise `dorado trim --sequencing-kit --no-trim-primers`; primers are never trimmed) → porechop → minimum average Q (`--min-q`, 20) → minimum length (`--min-len`, 1000) → GC (0.01–0.99) → rename reads → FASTQ + FASTA. |
| `MEGANise` | FASTA/FASTQ or BLAST XML → `03_MEGANise/blast_xml/*.xml`, `03_MEGANise/*.rma6` | `blastn -outfmt 5` against the local database, then `blast2rma` with long-read LCA and read counts; TaxIDs from the BLAST database (`acc2taxid.tsv`); taxonomy summary per sample; read-count check. Default: a random 10 % of the reads. |
| `TrEase` | FASTA/FASTQ → `03_TrEase/<sample>/` | best BLAST hit of every read → hit region cut out → reads + hits → redundancy removed → MAFFT → alignment cleaning → FastME / RAxML-NG / MrBayes trees → pictures; merged support values for several methods. Default: all reads. |
| `GENOMise` | FASTA/FASTQ → `<sample>/assembly.fasta` | optional removal of contaminant reads (`--contam-fasta`, `--contam-taxa`) → optional organelle assembly first → Flye with 3 polishing iterations → QUAST, gfastats, Inspector, BUSCO. |

| workflow | starts from | stand-alone package |
|---|---|---|
| `basecalling-cleanreads-MEGANise` (also `all`) | pod5 folder | MEGANiseONT |
| `cleanreads-MEGANise` | duplex BAM/FASTQ | — |
| `basecalling-cleanreads-GENOMise` | pod5 folder | GENOMiseONT |
| `basecalling-cleanreads-TrEase` | pod5 folder | ONTrEase |
| `basecalling-cleanreads` | pod5 folder | ONT2cleanDuplex |

`-i` of a workflow is the input of its **first** module. Other chains: run the modules one after the other with the same `-o` (a module without `-i` reads the previous module's output). The stand-alone packages are at <https://github.com/ONT-sequence-analyses>.

## Sequencing kits

`--kit NAME` (or `KIT_NAME` in the config) is required for `basecalling` and `cleanreads`. It decides whether the run is multiplexed.

* Barcoded kits (recognized by `NBD`, `RBK`, `RAB`, `16S`, `PCB`, `MAB`, `PBK`, `PBC`, `LWB`, `RLB`, `RPB`, `BCS` in the name) → basecall, demux, duplex per barcode.
* Non-barcoded kits (`LSK`, `RAD`, `ULK`, `DCS`, `PCS`, `RNA`, `APK`, `LRK`, `CS9`) → duplex on the whole run.
* Any other kit: ONTanalyzer asks, or you give `--multiplexed yes|no`.

## Input shapes for `cleanreads`

| input | what is cleaned |
|---|---|
| one `.bam` / `.fastq` / `.fq` (`.gz` ok) | that file, one sample |
| folder with read files | all files of the folder = one sample (e.g. `barcode01/`); loose files in `-i` itself: one sample per file (`--pool`: one sample) |
| folder with sub-folders (any depth) | one analysis per folder (`--flat`: one sample per folder in one run) |

`unclassified*`, `*_fail`, `*_skip` and hidden names are skipped. Directly after `basecalling`, each barcode is cleaned on its own (unclassified is never part of it). A label containing `barcodeNN` gives the FASTA name `BCNN`.

## Nested input folders

A **unit** is any folder, at any depth, that directly holds the input files of the first module (`.pod5`; BAM/FASTQ; FASTA/FASTQ; BLAST `*.xml`). Every unit is analysed on its own and its results go to `OUTDIR/<path below -i>/`. `-n NAME` is the run name; with nested folders each unit is called `NAME_<path with _>`. A single folder (even deep below `-i`) gives flat output in `OUTDIR`. The folders ONTanalyzer itself made in an earlier run (`01_basecalling/duplex`, `02_cleanreads/fastq` …) are not repeated in the new paths, so the output of an earlier run can be used as `-i`.

## Read statistics

The quality of a read is the **error-probability based** one: `Q = −10·log10( mean( 10^(−q/10) ) )` over the bases of the read; the mean Q of a set of reads is calculated the same way over the reads. For every unit a read-statistics funnel is written (`read_statistics.tsv`): reads, bases, mean read length, N50, mean and median read Q after every step of every module that ran (all reads of the barcode → duplex reads → cleanreads steps → reads sent to BLAST → reads with a BLAST hit → reads assigned to a taxon; GENOMise: input → after removal of contaminant reads (FASTA, taxa) → after organelle removal → reads used for the assembly). `ONTanalyzer check cleanreads` verifies with a two-read test that your NanoFilt filters by error probability, too.

## Report

At the end of every run (and with `ONTanalyzer report -o OUTDIR`) `ONTanalyzer_report.html` is written, plus `report_tables/*.tsv` and `report_plots/*.png`. Sections depend on the modules that ran: run summary (command line, version, paths, settings that differ from the defaults), read statistics, basecalling counts, cleanreads steps and histograms, BLAST / MEGAN (reads blasted and hit, reads per taxon, top taxa), GENOMise (reads removed per step, assembly statistics, organelles, QC values), TrEase (sequences used and dropped, alignment, trees, MrBayes convergence), the software used for which part of the analysis with versions, and the paths of all result files. Nested runs get one report per unit plus `combined_report.html`.

## Output of each analysis module

**MEGANise** (`03_MEGANise/`): `blast_xml/*.xml` (and `fasta/` when FASTQ was converted), `<sample>.rma6`, `<sample>.summary.txt`, `acc2taxid.tsv`, `megan_batch_summary_*.csv`, `megan_logs/`.

**TrEase** (`03_TrEase/<sample>/`):

| file | content |
|---|---|
| `blast_hits.tsv`, `best_hits.tsv` | blastn table (`-max_hsps 1`); best hit per read = highest bit score, with the region to extract |
| `hits_table.tsv` | per read: subject, title, strand, query/subject positions, bit score, extracted range and length, name of the hit sequence (`no_hit` / `fetch_failed` are listed too) |
| `intermediate_dataset.fasta` | all reads (`Q_…`) + all extracted hit sequences (`H_<accession>_<from>-<to>_<fwd\|rev>`) |
| `nonredundant.fasta`, `dedup_clusters.tsv` | identical, contained and reverse-complement copies removed, and what went into which representative |
| `aligned.fasta`, `reversed_by_mafft.txt` | the MAFFT alignment; reads that MAFFT flipped |
| `aligned_clean.fasta`, `cleaning_report.tsv`, `dropped_sequences.tsv` | the alignment after cleaning; **the trees are built from this** |
| `aligned.phy`, `phylip_names.tsv` | what the tree programs read: PHYLIP with short names and the table short → original name |
| `trees/<method>/` | `tree.nwk`, `tree.png`, `tree.svg` and `raw/` for `fastme`, `raxml-ng`, `mrbayes` (+ `convergence.tsv`) |
| `trees/merged_support/` | with more than one method: `tree_merged_support.nwk/.png/.svg`, `merged_support.tsv` |
| `tree.nwk`, `tree.png`, `tree.svg` | copy of the tree of the first method that worked |
| `TrEase_summary.tsv` (in `03_TrEase/`) | one row per sample |

**GENOMise** (per sample, in `<outdir>/<sample>/`; inside a workflow in `OUTDIR/03_GENOMise/<sample>/`):

| file | content |
|---|---|
| `assembly.fasta`, `assembly_info.txt`, `flye.log` | the Flye assembly (3 polishing iterations; read type `nano-hq`, `--flye-reads nano-raw` for older data; threads `--flye-threads`, else `-t`, else 12) |
| `reads_used_for_assembly.<ext>.gz`, `read_flow.tsv` | the reads that went into Flye, and how many reads/bases/N50/Q were left after each removal step |
| `contamination/` | `--contam-fasta`: `hits.paf`, `contaminant_read_ids.txt`, `contaminant_summary.tsv`. `--contam-taxa`: `taxa/` with BLAST XML, MEGAN `.rma6`, `read_to_taxon.tsv`, `contaminant_read_ids.txt`, `contaminant_taxa.tsv` |
| `organelles/` | with `--assemble-organelles` |
| `qc/` | QUAST, gfastats, Inspector, BUSCO and `qc_summary.tsv` |
| `GENOMise_summary.tsv` (in the output folder) | per sample: status, input files, reads in, reads removed (contaminant FASTA / contaminant taxa / organelles), reads used, contigs, total length, largest contig, N50, circular contigs, mitochondrial and chloroplast contigs |

## Databases

ONTanalyzer installs programs, not databases. `ONTanalyzer check` tells you whether the databases are found.

| database | needed for | how to get it |
|---|---|---|
| Dorado models | basecalling | downloaded by dorado at first use (internet) |
| BLAST database (`nt`, `core_nt` or your own) | MEGANise, TrEase, `GENOMise --contam-taxa` | tutorial 17 |
| NCBI taxonomy | `--contam-taxa` only | online (Entrez), or offline: unpacked `taxdump.tar.gz` with `--taxdump DIR` |
| BUSCO lineage datasets | BUSCO | downloaded by BUSCO at first use; `--busco-download-path DIR` keeps them |
| Organelle references | `--assemble-organelles --organelle-taxon` | fetched from NCBI at run time and cached (`--organelle-cache`); or `--ref-mito` / `--ref-chlo` |

## Software

The table of programs, what uses them, where `install.sh` gets them and how to point to your own copy is in the README (“Software needed”). Rule for every program: a path you give (`--<tool>-path`, or `<TOOL>_BIN=` in the config) is used and nothing is installed for it; otherwise `install.sh` installs it and writes its path into `config/ONTanalyzer.conf`. A path in the config always beats the same program found in `PATH`.

## Resume, `--force`, `--dry-run`

Finished work is skipped on rerun (duplex BAMs, cleaned samples, complete BLAST XML, existing `.rma6`, finished assemblies; an interrupted Flye run is resumed); a workflow skips completed modules (`.done_<module>`); with nested folders only the unfinished units are run. `--force` redoes everything; `--dry-run` shows the plan.

## Config keys

Every setting of `config/ONTanalyzer.conf` can also be given for one run with `--set KEY=VALUE`. A key that is commented out (`#`) in the example has no default value of its own (the built-in default applies; see the comment). Precedence: built-in defaults < config file < command line. The config file is looked for in this order: `-c FILE`, `$ONTANALYZER_CONFIG`, `./ONTanalyzer.conf`, `~/.config/ONTanalyzer/ONTanalyzer.conf`, `<package>/config/ONTanalyzer.conf` (written by `install.sh`).

| key | example / default | meaning |
|---|---|---|
| `THREADS` | `32` | default: all available cores |
| `INCLUDE_FAIL_SKIP` | `1` | also analyse *_fail / *_skip folders (or --include-fail-skip) |
| `FLAT` | `1` | cleanreads onwards: ONE run, one sample per sub-folder, as before (or --flat); not for basecalling |
| `POOL` | `1` | merge the reads into ONE sample (with --flat: of all folders) (or --pool) |
| `KIT_NAME` | `SQK-NBD114-24` | sequencing / barcoding kit of the run (or --kit on the command line) |
| `MULTIPLEXED` | `auto` | auto = look the kit up (unknown kit -&gt; ONTanalyzer asks); yes / no to force |
| `DORADO_MODEL` | `sup` | 'sup' = automatically chosen super-accuracy model (needs internet the first time, or: `dorado download --model sup`) |
| `DORADO_EXTRA` | `""` | extra options for dorado basecaller / duplex |
| `DORADO_DUPLEX_EXTRA` | `""` | extra options for dorado duplex only, e.g. "--device cuda:0" |
| `DORADO_DUPLEX_RETRY_EXTRA` | `"--batchsize 64"` | after a crash (segmentation fault ...) dorado duplex is run once more with these added; "" = no retry |
| `DORADO_DEMUX_EXTRA` | `""` | extra options for dorado demux |
| `INCLUDE_UNCLASSIFIED` | `0` | 1 = also run duplex on the reads dorado could not assign to a barcode |
| `KEEP_INTERMEDIATE` | `0` | 1 = keep simplex calls, demux BAMs and pod5 subsets (large) |
| `USE_PORECHOP` | `1` | 0 = skip the porechop adapter-cleanup step |
| `MIN_Q` | `20` | minimum mean read quality |
| `MIN_LEN` | `1000` | minimum read length |
| `MIN_GC` | `0.01` | minimum GC fraction |
| `MAX_GC` | `0.99` | maximum GC fraction |
| `CLEAN_POOL` | `1` | loose files of the input folder are ONE sample instead of one sample per file |
| `BEST_Q_PERCENT` | `50` | best X % by mean read quality (FASTQ input only; after cleanreads the FASTQ is used automatically) |
| `LONGEST_PERCENT` | `50` | longest X % of the reads (FASTA or FASTQ) |
| `RANDOM_PERCENT` | `100` | random X % of the reads (FASTA or FASTQ); 100 = all reads, also for MEGANise |
| `SUBSET_SEED` | `1` | seed of the random subset |
| `BLAST_DB` | `/path/to/blastdb/nt` | local database prefix (e.g. .../nt  -&gt; nt.00.nin ...); or --blast-db |
| `BLAST_THREADS` | `4` | blastn threads; or --blast-threads |
| `BLAST_MAX_TARGET_SEQS` | `10` |  |
| `BLAST_EVALUE` | `10e-30` |  |
| `BLAST_EXTRA` | `""` |  |
| `MEGAN_TAXA_OPTION` | `-s2t` | blast2rma option that receives acc2taxid.tsv (-a2t = accession-to-taxonomy file) |
| `MEGAN_BLAST_MODE` | `BlastN` | BlastN for NT searches |
| `MEGAN_READS` | `long` | long / short   (long: long-read LCA) |
| `MEGAN_ASSIGN` | `readCount` | readCount = the NUMBER OF READS per taxon (default) / alignedBases = nucleotides   (or --assign) |
| `MEGAN_SUMMARY` | `1` | 1 = write &lt;sample&gt;.summary.txt next to each .rma6:  rma2info -i &lt;sample&gt;.rma6 $MEGAN_SUMMARY_ARGS &gt; &lt;sample&gt;.summary.txt |
| `MEGAN_SUMMARY_ARGS` | `"-m -c2c Taxonomy -n true -s"` |  |
| `MEGAN_READ_LEVEL` | `0` | 1 = also verify every single read name inside the .rma6 (slower) |
| `MEGAN_IMPORT_ARGS` | `"-ms 50 -me 0.01 -top 10"` | extra blast2rma options |
| `FLYE_ITERATIONS` | `3` | polishing iterations after assembly (flye -i); or --flye-iterations |
| `FLYE_META` | `0` | 1 = metagenome mode (flye --meta); or --meta on the command line |
| `FLYE_THREADS` | `12` | default: your -t / THREADS if you set one, otherwise 12; or --flye-threads |
| `FLYE_READ_TYPE` | `nano-hq` | nano-hq (duplex / Q20+ reads) / nano-raw / nano-corr |
| `FLYE_CLEAN_INPUT` | `fastq` | what the assembly reads after cleanreads: fastq or fasta (both hold all clean reads) |
| `FLYE_PER_FILE` | `1` | every file of a folder is assembled on its own instead of all files together |
| `FLYE_EXTRA` | `""` | any extra flye options |
| `CONTAM_FASTA` | `/path/contaminants.fasta` | or --contam-fasta |
| `CONTAM_MIN_MAPQ` | `20` | a hit counts when its mapping quality is &gt;= this               (--contam-min-mapq) |
| `CONTAM_MIN_IDENTITY` | `0.85` | ... and matches / alignment length &gt;= this; 0 = no identity filter, minimap2 then runs without -c (faster) |
| `CONTAM_MIN_FRACTION` | `0.5` | a read is removed when the hits cover &gt;= this fraction of it   (--contam-min-fraction) |
| `KEEP_CONTAM_READS` | `1` | also save the removed reads in &lt;sample&gt;/contamination/        (--keep-contam-reads) |
| `CONTAM_TAXA` | `"Bacteria,Homo sapiens,9606"` | or --contam-taxa |
| `CONTAM_TAXDUMP` | `/path/taxdump` | unpacked taxdump.tar.gz (nodes.dmp, names.dmp): no internet needed; or --taxdump |
| `ASSEMBLE_ORGANELLES` | `1` | or --assemble-organelles; needs ORGANELLE_TAXON and/or REF_MITO / REF_CHLO (they can be combined) |
| `ORGANELLE_TAXON` | `"Zea mays"` | NCBI RefSeq organelle genomes of this taxon (name or TaxID) are downloaded (a higher rank is used when it has none) |
| `REF_MITO` | `/path/to/mito.fasta` | your own references (--ref-mito / --ref-chlo); the assembly is compared with them afterwards |
| `REF_CHLO` | `/path/to/chloroplast.fasta` |  |
| `ORGANELLE_MAX_REFS` | `20` | most genomes downloaded per organelle type |
| `ORGANELLE_CACHE` | `/path/to/cache` | default: &lt;output&gt;/organelle_references |
| `ORGANELLE_BAIT_MIN_FRAC` | `0.5` | a read is bait when this fraction of it aligns to a reference ... |
| `ORGANELLE_BAIT_MIN_ALN` | `1000` | ... with at least this many aligned bases |
| `ORGANELLE_EXCLUDE_MIN_FRAC` | `0.9` | a read leaves the genome data set when this fraction of it aligns to the assembled organelles ... |
| `ORGANELLE_EXCLUDE_MIN_IDENT` | `0.9` | ... with at least this identity (partly matching reads - NUMTs / NUPTs - stay) |
| `GENOMISE_QUAST` | `1` | --skip-quast |
| `GENOMISE_GFASTATS` | `1` | --skip-gfastats |
| `GENOMISE_INSPECTOR` | `1` | --skip-inspector |
| `GENOMISE_BUSCO` | `1` | --skip-busco |
| `QUAST_REFERENCE` | `/path/ref.fasta` | optional reference for QUAST (--reference) |
| `BUSCO_LINEAGE` | `fungi_odb10` | a BUSCO dataset name (--busco-lineage); empty = BUSCO --auto-lineage |
| `BUSCO_DOWNLOAD_PATH` | `/path/busco_downloads` | where BUSCO keeps its datasets (--busco-download-path); downloaded at first use |
| `PHY_FLANK_PERCENT` | `5` | subject sequence kept on each side of the aligned region, % of the query length |
| `PHY_MAFFT_EXTRA` | `""` | extra mafft options (mafft --auto --adjustdirection is always used) |
| `PHY_MAX_GAP_PERCENT` | `80` | after the MSA is cropped to the first query sequence, sequences with MORE than this % gaps are removed (or --max-gap-percent N) |
| `PHY_FASTME_MODEL` | `T` | FastME DNA model, used as  fastme -d&lt;model&gt;:  T = TN93 (default), 4 = F84, K = K2P, J = JC69, p = p-distance, L = LogDet |
| `PHY_BOOTSTRAP` | `1000` | bootstrap replicates (fastme -b); shown as percent on the inner nodes; 0 = no bootstrap; or --bootstrap N |
| `PHY_FASTME_SEED` | `1` | seed of the bootstrap (fastme -z) |
| `PHY_FASTME_EXTRA` | `""` | extra FastME options |
| `PHY_TREE_METHODS` | `fastme` | one or more, in priority order: fastme,raxml-ng,mrbayes (or --tree fastme,raxml-ng). The FIRST tree gives the topology |
| `PHY_MERGE_SUPPORT` | `1` | more than one method: write the support values of all methods onto the first tree as percentages, |
| `RAXML_MODEL` | `GTR+I+G` | raxml-ng --model ; bootstrap replicates: RAXML_BOOTSTRAP (default PHY_BOOTSTRAP = 1000) |
| `MRBAYES_NST` | `6` | GTR = nst=6 |
| `MRBAYES_RATES` | `equal` | equal (plain GTR) / gamma / invgamma / propinv |
| `MRBAYES_NGEN` | `5000000` | generations (--mrbayes-ngen) |
| `MRBAYES_BURNIN` | `0.30` | burn-in fraction, 0.30 or 30 (--mrbayes-burnin) |
| `PHY_MAX_SEQS_WARN` | `3000` | warn when more sequences than this go into the alignment |
| `MRBAYES_NRUNS`, `MRBAYES_NCHAINS`, `MRBAYES_SAMPLEFREQ`, `MRBAYES_EXTRA` | `2`, `4`, `1000`, `""` | MrBayes runs, chains, sampling frequency, extra options (ASDSF > 0.01 gives a convergence warning) |

Program locations (`DORADO_BIN`, `POD5_BIN`, `SAMTOOLS_BIN`, `NANOFILT_BIN`, `PORECHOP_BIN`, `BLASTN_BIN`, `BLASTDBCMD_BIN`, `UPDATE_BLASTDB_BIN`, `FLYE_BIN`, `MAFFT_BIN`, `FASTME_BIN`, `CDHIT_BIN`, `RAXMLNG_BIN`, `MRBAYES_BIN`, `MINIMAP2_BIN`, `SEQKIT_BIN`, `QUAST_BIN`, `GFASTATS_BIN`, `INSPECTOR_BIN`, `BUSCO_BIN`, `BUSCO_ENV_BIN`, `MEGAN_DIR`, `ENV_BIN`) are written into the config by `install.sh`; set them by hand to use your own copy.


# Part 3 — Complete option reference (the full text of every help page)

This is the complete, detailed text of every help page of version 1.0.1 (the output of `ONTanalyzer --help-all` before the pages were shortened in 1.0.2), page by page. It names the aliases the short pages leave out (`--pod5`, `--bam`, `--fastq`, `--fasta`, `--xml`, `--xml-dir`, `--tree-methods`) and explains every option in full. Replace `ONTanalyzer 1.0.1` in the headings by the version you use; the option descriptions are unchanged.

## Main page — `ONTanalyzer --help`

```text
ONTanalyzer 1.0.1 - nanopore pod5 data -> BLAST -> MEGAN, assemblies and trees; five modules that run alone or chained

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
    basecalling-cleanreads-MEGANise    pod5 folder -> ... -> .rma6                = MEGANiseONT  ('all' is also an alias)
    cleanreads-MEGANise                duplex BAM/FASTQ -> ... -> .rma6           
    basecalling-cleanreads-GENOMise    pod5 folder -> ... -> assemblies           = GENOMiseONT
    basecalling-cleanreads-TrEase      pod5 folder -> ... -> alignment + trees    = ONTrEase
    basecalling-cleanreads             pod5 folder -> duplex BAMs -> clean reads  = ONT2cleanDuplex
  The package names work as workflow names too:  ONTanalyzer MEGANiseONT -i pod5 -o out --kit ...
  (the stand-alone packages are at https://github.com/ONT-sequence-analyses)
  Run one as:  ONTanalyzer <workflow> -i INPUT -o OUTDIR ...        (-i = input of the FIRST module)
  Other combinations: run the modules one after the other with the same -o (a module without -i reads the previous module's output).

HELP FOR ONE PART  (lists only the options that part understands, plus the options every part understands)
  ONTanalyzer basecalling --help             ONTanalyzer basecalling-cleanreads-MEGANise --help
  ONTanalyzer cleanreads --help              ONTanalyzer cleanreads-MEGANise --help
  ONTanalyzer MEGANise --help                ONTanalyzer basecalling-cleanreads-GENOMise --help
  ONTanalyzer TrEase --help                  ONTanalyzer basecalling-cleanreads-TrEase --help
  ONTanalyzer GENOMise --help                ONTanalyzer basecalling-cleanreads --help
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
  ONTanalyzer basecalling-cleanreads-MEGANise -i /data/run1/pod5 -o /data/results/run1 --kit SQK-NBD114-24 --blast-db /db/nt
  ONTanalyzer cleanreads -i /data/run1/duplex_bams -o /data/results/run1 --kit SQK-NBD114-24
  ONTanalyzer MEGANise -i /data/fasta -o /data/results/run1 --blast-db /db/nt
  ONTanalyzer GENOMise -i /data/clean_reads.fastq -o /data/asm --contam-fasta contaminants.fasta --assemble-organelles --organelle-taxon Viridiplantae
  ONTanalyzer report -o /data/results/run1
```

## `ONTanalyzer basecalling --help`

```text
ONTanalyzer 1.0.1 - basecalling

USAGE
  ONTanalyzer basecalling -i INPUT -o OUTDIR [options]
  ONTanalyzer basecalling --help

WHAT IT DOES
  pod5 folder -> duplex BAM per barcode (or for the whole run) + duplex count table
    multiplexing kit : dorado basecaller --kit-name -> dorado demux -> pod5 subset per barcode -> dorado duplex
    other kits       : dorado duplex on the whole run

GENERAL OPTIONS (every module and workflow understands them)
  -i, --input PATH      input of the first module (basecalling)   (also: --pod5)
                          a pod5 folder, or a parent folder: every folder (any depth) that holds .pod5 files is analysed on its own
  -o, --outdir DIR      output folder; creates in it: 01_basecalling logs
  -n, --name NAME       run name used in file names (default: name of the output folder; nested folders: NAME_<folder path>)
  -c, --config FILE     config file (default: ./ONTanalyzer.conf, ~/.config/ONTanalyzer/ONTanalyzer.conf, <bundle>/config/ONTanalyzer.conf)
  -t, --threads N       threads (default: all cores)
  --set KEY=VALUE       override any config setting for this run (one KEY=VALUE per --set), e.g. --set MEGAN_READS=short
  --no-report           do not write the HTML report at the end
  --force               redo work even if outputs already exist
  --dry-run             show what would be run, change nothing
  -h, --help            this page            (--option=value is accepted everywhere)

NESTED INPUT FOLDERS
  Give a folder with sub-folders and EVERY folder (any depth) that directly holds .pod5 files is analysed on its own. Its results
  go to OUTDIR/<path below -i>/; every result folder holds input_path.txt and OUTDIR/unit_map.tsv lists input folder -> result
  folder -> status. A failing folder does not stop the others (exit status 1); rerun to resume. OUTDIR also gets
  combined_read_statistics.tsv and combined_report.html over all folders.
  --include-fail-skip   also analyse folders called *_fail / *_skip (left out by default, like hidden folders)
  (--flat and --pool are not available when the run starts with basecalling: every folder that holds .pod5 files is analysed
   on its own. They work from cleanreads on, e.g. ONTanalyzer cleanreads --help)

BASECALLING OPTIONS
  --kit NAME            sequencing kit, e.g. SQK-NBD114-24 (or KIT_NAME in the config). Required: it decides whether the run is
                        multiplexed (barcoded)
  --multiplexed yes|no  override the kit lookup. A kit that is not in the built-in list makes ONTanalyzer ask.
  --model NAME          dorado model: sup (default), hac, fast, or a path to a model
  --keep-intermediate   keep the simplex calls, demux BAMs and pod5 subsets
  --include-unclassified  also run duplex on the unclassified reads
  More (config file or --set KEY=VALUE): DORADO_EXTRA, DORADO_DUPLEX_EXTRA, DORADO_DEMUX_EXTRA = extra dorado options

EXAMPLES
  ONTanalyzer basecalling -i /data/run1/pod5 -o /data/results/run1 --kit SQK-NBD114-24
  ONTanalyzer basecalling -i /data/run1/pod5 -o /data/results/run1 --kit SQK-LSK114 --model hac
```

## `ONTanalyzer cleanreads --help`

```text
ONTanalyzer 1.0.1 - cleanreads

USAGE
  ONTanalyzer cleanreads -i INPUT -o OUTDIR [options]
  ONTanalyzer cleanreads --help

WHAT IT DOES
  duplex BAM/FASTQ -> clean FASTQ + FASTA + a report of the reads left after every step
    remove simplex reads that contributed to duplex reads -> dorado demux again (multiplexed) or dorado trim --no-trim-primers
    (not multiplexed) -> porechop -> NanoFilt (average Q, length, GC) -> rename the reads

GENERAL OPTIONS (every module and workflow understands them)
  -i, --input PATH      input of the first module (cleanreads)   (also: --bam --fastq)
                          one BAM/FASTQ file (= 1 sample); or a folder with BAM/FASTQ files (1 sample per file; a nested folder
                          with files = 1 sample). unclassified*, *_fail and *_skip are left out
                        Without -i a module takes the output of the previous module from -o OUTDIR (see: ONTanalyzer --help).
  -o, --outdir DIR      output folder; creates in it: 02_cleanreads logs
  -n, --name NAME       run name used in file names (default: name of the output folder; nested folders: NAME_<folder path>)
  -c, --config FILE     config file (default: ./ONTanalyzer.conf, ~/.config/ONTanalyzer/ONTanalyzer.conf, <bundle>/config/ONTanalyzer.conf)
  -t, --threads N       threads (default: all cores)
  --set KEY=VALUE       override any config setting for this run (one KEY=VALUE per --set), e.g. --set MEGAN_READS=short
  --no-report           do not write the HTML report at the end
  --force               redo work even if outputs already exist
  --dry-run             show what would be run, change nothing
  -h, --help            this page            (--option=value is accepted everywhere)

NESTED INPUT FOLDERS
  Give a folder with sub-folders and EVERY folder (any depth) that directly holds the input files is analysed on its own. Its
  results go to OUTDIR/<path below -i>/; every result folder holds input_path.txt and OUTDIR/unit_map.tsv lists input folder ->
  result folder -> status. A failing folder does not stop the others (exit status 1); rerun to resume. OUTDIR also gets
  combined_read_statistics.tsv and combined_report.html over all folders. --flat gives the old behaviour (one run).
  --flat                no splitting of a nested input folder: ONE run, results together in OUTDIR (a folder with sub-folders =
                        one sample per sub-folder; GENOMise: one assembly per sub-folder)
  --pool                merge the reads of the files into ONE sample (with --flat: the reads of all folders)
  --include-fail-skip   also analyse folders called *_fail / *_skip (left out by default, like hidden folders)

CLEANREADS OPTIONS
  --kit NAME            sequencing kit, e.g. SQK-NBD114-24 (or KIT_NAME in the config). Required: it decides whether the run is
                        multiplexed (barcoded)
  --multiplexed yes|no  override the kit lookup. A kit that is not in the built-in list makes ONTanalyzer ask.
  --min-q N             minimum average read Q (default 20)       Q of a read = error-probability based, never an arithmetic mean
  --min-len N           minimum read length (default 1000)
  More (config file or --set KEY=VALUE): USE_PORECHOP=0 (skip porechop), MIN_GC, MAX_GC (default 0.01 / 0.99)

EXAMPLES
  ONTanalyzer cleanreads -i /data/run1/duplex_bams -o /data/results/run1 --kit SQK-NBD114-24
  ONTanalyzer cleanreads -i /data/run1/duplex_bams -o /data/results/run1 --kit SQK-NBD114-24 --min-q 18 --min-len 500
```

## `ONTanalyzer MEGANise --help`

```text
ONTanalyzer 1.0.1 - MEGANise

USAGE
  ONTanalyzer MEGANise -i INPUT -o OUTDIR [options]
  ONTanalyzer MEGANise --help

WHAT IT DOES
  FASTA/FASTQ -> blastn against a local database (e.g. NT) -> BLAST XML -> .rma6 files for MEGAN (number of reads per taxon,
  long-read LCA) with a read-count check. BLAST XML files you already have as input: the BLAST search is skipped and only the
  MEGAN import runs. --blast-only stops after the BLAST XML.

GENERAL OPTIONS (every module and workflow understands them)
  -i, --input PATH      input of the first module (MEGANise)   (also: --fasta --fastq --xml --xml-dir)
                          one FASTA/FASTQ file, or a folder of them (FASTQ is converted to FASTA);
                          or BLAST XML file(s) = import only (then --fasta-dir: the FASTA the XML was made from)
                        Without -i a module takes the output of the previous module from -o OUTDIR (see: ONTanalyzer --help).
  -o, --outdir DIR      output folder; creates in it: 03_MEGANise/blast_xml 03_MEGANise logs
  -n, --name NAME       run name used in file names (default: name of the output folder; nested folders: NAME_<folder path>)
  -c, --config FILE     config file (default: ./ONTanalyzer.conf, ~/.config/ONTanalyzer/ONTanalyzer.conf, <bundle>/config/ONTanalyzer.conf)
  -t, --threads N       threads (default: all cores)
  --set KEY=VALUE       override any config setting for this run (one KEY=VALUE per --set), e.g. --set MEGAN_READS=short
  --no-report           do not write the HTML report at the end
  --force               redo work even if outputs already exist
  --dry-run             show what would be run, change nothing
  -h, --help            this page            (--option=value is accepted everywhere)

NESTED INPUT FOLDERS
  Give a folder with sub-folders and EVERY folder (any depth) that directly holds the input files is analysed on its own. Its
  results go to OUTDIR/<path below -i>/; every result folder holds input_path.txt and OUTDIR/unit_map.tsv lists input folder ->
  result folder -> status. A failing folder does not stop the others (exit status 1); rerun to resume. OUTDIR also gets
  combined_read_statistics.tsv and combined_report.html over all folders. --flat gives the old behaviour (one run).
  --flat                no splitting of a nested input folder: ONE run, results together in OUTDIR (a folder with sub-folders =
                        one sample per sub-folder; GENOMise: one assembly per sub-folder)
  --include-fail-skip   also analyse folders called *_fail / *_skip (left out by default, like hidden folders)

MEGANISE OPTIONS
  --blast-db PATH       BLAST database, e.g. /db/nt                      (required)
  --blast-threads N     blastn threads (default 4)
  Which reads are blasted. Use at most ONE of:
    --bestQ-percent N     the best N % by mean read quality   (FASTQ input only)
    --longest-percent N   the longest N % of the reads        (FASTA or FASTQ)
    --random-percent N    a random N % of the reads           (FASTA or FASTQ)       --seed N  (default 1)
    Default without any of them: a random 10 % of the reads.
  --blast-only          stop after the BLAST XML files (no MEGAN import)
  --assign readCount|alignedBases   what MEGAN counts per taxon (default readCount = number of reads)
  --fasta-dir DIR       folder with the query FASTA files (default: the FASTA made by cleanreads / the BLAST step);
                        needed when the input is BLAST XML
  MEGAN itself: MEGAN_DIR in the config file (the folder with tools/blast2rma); more via --set, e.g. MEGAN_READS=short

EXAMPLES
  ONTanalyzer MEGANise -i /data/fasta -o /data/results/run1 --blast-db /db/nt --blast-threads 8
  ONTanalyzer MEGANise -i /data/xmls --fasta-dir /data/fasta -o /data/results/run1      (BLAST XML already there: import only)
```

## `ONTanalyzer TrEase --help`

```text
ONTanalyzer 1.0.1 - TrEase

USAGE
  ONTanalyzer TrEase -i INPUT -o OUTDIR [options]
  ONTanalyzer TrEase --help

WHAT IT DOES
  FASTA/FASTQ -> best BLAST hit of every read -> hit regions extracted (oriented, +5 % flanks) -> all queries + hits ->
  redundancy removed -> MAFFT alignment -> tree(s): FastME (default), RAxML-NG, MrBayes. With more than one method the support
  values of all trees are written onto the first tree.

GENERAL OPTIONS (every module and workflow understands them)
  -i, --input PATH      input of the first module (TrEase)   (also: --fasta --fastq)
                          one FASTA/FASTQ file, or a folder of them (one tree per file)
                        Without -i a module takes the output of the previous module from -o OUTDIR (see: ONTanalyzer --help).
  -o, --outdir DIR      output folder; creates in it: 03_TrEase logs
  -n, --name NAME       run name used in file names (default: name of the output folder; nested folders: NAME_<folder path>)
  -c, --config FILE     config file (default: ./ONTanalyzer.conf, ~/.config/ONTanalyzer/ONTanalyzer.conf, <bundle>/config/ONTanalyzer.conf)
  -t, --threads N       threads (default: all cores)
  --set KEY=VALUE       override any config setting for this run (one KEY=VALUE per --set), e.g. --set MEGAN_READS=short
  --no-report           do not write the HTML report at the end
  --force               redo work even if outputs already exist
  --dry-run             show what would be run, change nothing
  -h, --help            this page            (--option=value is accepted everywhere)

NESTED INPUT FOLDERS
  Give a folder with sub-folders and EVERY folder (any depth) that directly holds the input files is analysed on its own. Its
  results go to OUTDIR/<path below -i>/; every result folder holds input_path.txt and OUTDIR/unit_map.tsv lists input folder ->
  result folder -> status. A failing folder does not stop the others (exit status 1); rerun to resume. OUTDIR also gets
  combined_read_statistics.tsv and combined_report.html over all folders. --flat gives the old behaviour (one run).
  --flat                no splitting of a nested input folder: ONE run, results together in OUTDIR (a folder with sub-folders =
                        one sample per sub-folder; GENOMise: one assembly per sub-folder)
  --include-fail-skip   also analyse folders called *_fail / *_skip (left out by default, like hidden folders)

TREASE OPTIONS
  --blast-db PATH       BLAST database, e.g. /db/nt                      (required)
  --blast-threads N     blastn threads (default 4)
  Which reads are blasted. Use at most ONE of:
    --bestQ-percent N     the best N % by mean read quality   (FASTQ input only)
    --longest-percent N   the longest N % of the reads        (FASTA or FASTQ)
    --random-percent N    a random N % of the reads           (FASTA or FASTQ)       --seed N  (default 1)
    Default without any of them: all reads.
  --tree LIST           (alias --tree-methods) fastme (default), raxml-ng, mrbayes - comma list, e.g. fastme,raxml-ng,mrbayes. The FIRST gives the topology
                        of the merged-support tree; the trees stay as the programs wrote them
  --no-merge-support    do not write the merged-support tree (default: written when more than one method is used)
  --bootstrap N         FastME / RAxML-NG bootstrap replicates (default 1000; 0 = none)
  --fastme-model T|4|K|J|p|L   FastME distance model (default T = TN93)
  --raxml-model M       RAxML-NG model (default GTR+I+G)
  --mrbayes-ngen N      MrBayes generations (default 5000000)          --mrbayes-burnin F   (default 0.30; 30 = percent also works)
  --max-gap-percent N   after cropping the MSA to the first query, remove sequences with more than N % gaps (default 80)
  --flank-percent N     subject sequence kept on each side of the hit, % of query length (default 5)

EXAMPLES
  ONTanalyzer TrEase -i /data/fasta -o /data/results/run1 --blast-db /db/nt --random-percent 10 --tree fastme,raxml-ng,mrbayes
```

## `ONTanalyzer GENOMise --help`

```text
ONTanalyzer 1.0.1 - GENOMise

USAGE
  ONTanalyzer GENOMise -i INPUT -o OUTDIR [options]
  ONTanalyzer GENOMise --help

WHAT IT DOES
  FASTA/FASTQ -> removal of contaminant reads (optional) -> organelle assembly (optional) -> genome assembly with Flye
  (+ polishing) -> assembly quality reports (QUAST, gfastats, Inspector, BUSCO)

GENERAL OPTIONS (every module and workflow understands them)
  -i, --input PATH      input of the first module (GENOMise)   (also: --fasta --fastq)
                          one FASTA/FASTQ file; or a folder of them (assembled together, or one by one with --flye-per-file)
                        Without -i a module takes the output of the previous module from -o OUTDIR (see: ONTanalyzer --help).
  -o, --outdir DIR      output folder: the assemblies are written directly into it (<outdir>/<sample>/); in a chain they go to
                        <outdir>/03_GENOMise. Without -o: ./GENOMise_out (./metaGENOMise_out with --meta)
  -n, --name NAME       run name used in file names (default: name of the output folder; nested folders: NAME_<folder path>)
  -c, --config FILE     config file (default: ./ONTanalyzer.conf, ~/.config/ONTanalyzer/ONTanalyzer.conf, <bundle>/config/ONTanalyzer.conf)
  -t, --threads N       threads (default: all cores)
  --set KEY=VALUE       override any config setting for this run (one KEY=VALUE per --set), e.g. --set MEGAN_READS=short
  --no-report           do not write the HTML report at the end
  --force               redo work even if outputs already exist
  --dry-run             show what would be run, change nothing
  -h, --help            this page            (--option=value is accepted everywhere)

NESTED INPUT FOLDERS
  Give a folder with sub-folders and EVERY folder (any depth) that directly holds the input files is analysed on its own. Its
  results go to OUTDIR/<path below -i>/; every result folder holds input_path.txt and OUTDIR/unit_map.tsv lists input folder ->
  result folder -> status. A failing folder does not stop the others (exit status 1); rerun to resume. OUTDIR also gets
  combined_read_statistics.tsv and combined_report.html over all folders. --flat gives the old behaviour (one run).
  --flat                no splitting of a nested input folder: ONE run, results together in OUTDIR (a folder with sub-folders =
                        one sample per sub-folder; GENOMise: one assembly per sub-folder)
  --pool                merge the reads of the files into ONE sample (with --flat: the reads of all folders)
  --include-fail-skip   also analyse folders called *_fail / *_skip (left out by default, like hidden folders)

GENOMISE OPTIONS
  Assembly (Flye):
    --flye-reads nano-hq (default) | nano-raw | nano-corr          --flye-iterations N   polishing iterations (default 3)
    --meta                metagenome mode of Flye (default off)    --flye-threads N      (default: -t if given, else 12)
    --flye-per-file       every file of a folder is assembled on its own instead of all together
    Extra Flye options: --set FLYE_EXTRA="--genome-size 100m --asm-coverage 40"       (-t / --flye-threads also drive minimap2,
    QUAST, Inspector and BUSCO)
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
  Organelles first (mitochondrion / plastid):
    --assemble-organelles    assemble the organelles first (sub-folder organelles/), remove their reads, assemble the rest.
                             Needs references: --organelle-taxon and/or --ref-mito / --ref-chlo
    --organelle-taxon X      NCBI taxon (name or TaxID): download the RefSeq organelle genomes of that taxon as references
    --ref-mito FILE / --ref-chlo FILE   your own mitochondrial / chloroplast reference (can be combined with --organelle-taxon);
                             the assembled organelle is compared with it afterwards
    --organelle-max-refs N   most references downloaded per organelle type (default 20)
    --organelle-cache DIR    where the downloaded references are kept (default: <output>/organelle_references)
  Assembly quality (QUAST, gfastats, Inspector, BUSCO):
    --busco-lineage NAME     BUSCO dataset, the full name, e.g. fungi_odb10 or stramenopiles_odb10; without it BUSCO runs --auto-lineage
    --busco-download-path DIR   where BUSCO keeps its datasets          --reference FILE    reference for QUAST
    --skip-quast  --skip-gfastats  --skip-inspector  --skip-busco

EXAMPLES
  ONTanalyzer GENOMise -i clean.fastq.gz -o asm --busco-lineage fungi_odb10
  ONTanalyzer GENOMise -i clean.fastq.gz -o asm --contam-fasta bacteria_and_human.fasta --assemble-organelles --organelle-taxon Viridiplantae
  ONTanalyzer GENOMise -i clean.fastq.gz -o asm --contam-taxa "Bacteria,Homo sapiens" --blast-db /db/nt --taxdump /db/taxdump
  ONTanalyzer GENOMise -i clean.fastq.gz -o asm --flye-threads 64 --set FLYE_EXTRA="--genome-size 100m --asm-coverage 40"
```

## `ONTanalyzer basecalling-cleanreads-MEGANise --help`

```text
ONTanalyzer 1.0.1 - workflow basecalling-cleanreads-MEGANise
(= the stand-alone package MEGANiseONT; alias: all)

USAGE
  ONTanalyzer basecalling-cleanreads-MEGANise -i INPUT -o OUTDIR [options]
  ONTanalyzer basecalling-cleanreads-MEGANise --help

WHAT IT DOES
  the modules run one after the other, the output of one is the input of the next:  basecalling -> cleanreads -> MEGANise
  [basecalling]
  pod5 folder -> duplex BAM per barcode (or for the whole run) + duplex count table
    multiplexing kit : dorado basecaller --kit-name -> dorado demux -> pod5 subset per barcode -> dorado duplex
    other kits       : dorado duplex on the whole run
  [cleanreads]
  duplex BAM/FASTQ -> clean FASTQ + FASTA + a report of the reads left after every step
    remove simplex reads that contributed to duplex reads -> dorado demux again (multiplexed) or dorado trim --no-trim-primers
    (not multiplexed) -> porechop -> NanoFilt (average Q, length, GC) -> rename the reads
  [MEGANise]
  FASTA/FASTQ -> blastn against a local database (e.g. NT) -> BLAST XML -> .rma6 files for MEGAN (number of reads per taxon,
  long-read LCA) with a read-count check. BLAST XML files you already have as input: the BLAST search is skipped and only the
  MEGAN import runs. --blast-only stops after the BLAST XML.

GENERAL OPTIONS (every module and workflow understands them)
  -i, --input PATH      input of the first module (basecalling)   (also: --pod5)
                          a pod5 folder, or a parent folder: every folder (any depth) that holds .pod5 files is analysed on its own
  -o, --outdir DIR      output folder; creates in it: 01_basecalling 02_cleanreads 03_MEGANise/blast_xml 03_MEGANise logs
  -n, --name NAME       run name used in file names (default: name of the output folder; nested folders: NAME_<folder path>)
  -c, --config FILE     config file (default: ./ONTanalyzer.conf, ~/.config/ONTanalyzer/ONTanalyzer.conf, <bundle>/config/ONTanalyzer.conf)
  -t, --threads N       threads (default: all cores)
  --set KEY=VALUE       override any config setting for this run (one KEY=VALUE per --set), e.g. --set MEGAN_READS=short
  --no-report           do not write the HTML report at the end
  --force               redo work even if outputs already exist
  --dry-run             show what would be run, change nothing
  -h, --help            this page            (--option=value is accepted everywhere)

NESTED INPUT FOLDERS
  Give a folder with sub-folders and EVERY folder (any depth) that directly holds .pod5 files is analysed on its own. Its results
  go to OUTDIR/<path below -i>/; every result folder holds input_path.txt and OUTDIR/unit_map.tsv lists input folder -> result
  folder -> status. A failing folder does not stop the others (exit status 1); rerun to resume. OUTDIR also gets
  combined_read_statistics.tsv and combined_report.html over all folders.
  --include-fail-skip   also analyse folders called *_fail / *_skip (left out by default, like hidden folders)
  (--flat and --pool are not available when the run starts with basecalling: every folder that holds .pod5 files is analysed
   on its own. They work from cleanreads on, e.g. ONTanalyzer cleanreads --help)

BASECALLING OPTIONS
  --kit NAME            sequencing kit, e.g. SQK-NBD114-24 (or KIT_NAME in the config). Required: it decides whether the run is
                        multiplexed (barcoded)
  --multiplexed yes|no  override the kit lookup. A kit that is not in the built-in list makes ONTanalyzer ask.
  --model NAME          dorado model: sup (default), hac, fast, or a path to a model
  --keep-intermediate   keep the simplex calls, demux BAMs and pod5 subsets
  --include-unclassified  also run duplex on the unclassified reads
  More (config file or --set KEY=VALUE): DORADO_EXTRA, DORADO_DUPLEX_EXTRA, DORADO_DEMUX_EXTRA = extra dorado options

CLEANREADS OPTIONS (the kit options above apply here as well)
  --min-q N             minimum average read Q (default 20)       Q of a read = error-probability based, never an arithmetic mean
  --min-len N           minimum read length (default 1000)
  More (config file or --set KEY=VALUE): USE_PORECHOP=0 (skip porechop), MIN_GC, MAX_GC (default 0.01 / 0.99)

MEGANISE OPTIONS
  --blast-db PATH       BLAST database, e.g. /db/nt                      (required)
  --blast-threads N     blastn threads (default 4)
  Which reads are blasted. Use at most ONE of:
    --bestQ-percent N     the best N % by mean read quality   (FASTQ input only)
    --longest-percent N   the longest N % of the reads        (FASTA or FASTQ)
    --random-percent N    a random N % of the reads           (FASTA or FASTQ)       --seed N  (default 1)
    Default without any of them: a random 10 % of the reads.
  --blast-only          stop after the BLAST XML files (no MEGAN import)
  --assign readCount|alignedBases   what MEGAN counts per taxon (default readCount = number of reads)
  --fasta-dir DIR       folder with the query FASTA files (default: the FASTA made by cleanreads / the BLAST step);
                        needed when the input is BLAST XML
  MEGAN itself: MEGAN_DIR in the config file (the folder with tools/blast2rma); more via --set, e.g. MEGAN_READS=short

EXAMPLES
  ONTanalyzer basecalling-cleanreads-MEGANise -i /data/run1/pod5 -o /data/results/run1 --kit SQK-NBD114-24 --blast-db /db/nt
  ONTanalyzer basecalling-cleanreads-MEGANise -i /data/project -o /data/results --kit SQK-NBD114-24 --blast-db /db/nt   (many pod5 folders)
```

## `ONTanalyzer cleanreads-MEGANise --help`

```text
ONTanalyzer 1.0.1 - workflow cleanreads-MEGANise

USAGE
  ONTanalyzer cleanreads-MEGANise -i INPUT -o OUTDIR [options]
  ONTanalyzer cleanreads-MEGANise --help

WHAT IT DOES
  the modules run one after the other, the output of one is the input of the next:  cleanreads -> MEGANise
  [cleanreads]
  duplex BAM/FASTQ -> clean FASTQ + FASTA + a report of the reads left after every step
    remove simplex reads that contributed to duplex reads -> dorado demux again (multiplexed) or dorado trim --no-trim-primers
    (not multiplexed) -> porechop -> NanoFilt (average Q, length, GC) -> rename the reads
  [MEGANise]
  FASTA/FASTQ -> blastn against a local database (e.g. NT) -> BLAST XML -> .rma6 files for MEGAN (number of reads per taxon,
  long-read LCA) with a read-count check. BLAST XML files you already have as input: the BLAST search is skipped and only the
  MEGAN import runs. --blast-only stops after the BLAST XML.

GENERAL OPTIONS (every module and workflow understands them)
  -i, --input PATH      input of the first module (cleanreads)   (also: --bam --fastq)
                          one BAM/FASTQ file (= 1 sample); or a folder with BAM/FASTQ files (1 sample per file; a nested folder
                          with files = 1 sample). unclassified*, *_fail and *_skip are left out
                        Without -i a module takes the output of the previous module from -o OUTDIR (see: ONTanalyzer --help).
  -o, --outdir DIR      output folder; creates in it: 02_cleanreads 03_MEGANise/blast_xml 03_MEGANise logs
  -n, --name NAME       run name used in file names (default: name of the output folder; nested folders: NAME_<folder path>)
  -c, --config FILE     config file (default: ./ONTanalyzer.conf, ~/.config/ONTanalyzer/ONTanalyzer.conf, <bundle>/config/ONTanalyzer.conf)
  -t, --threads N       threads (default: all cores)
  --set KEY=VALUE       override any config setting for this run (one KEY=VALUE per --set), e.g. --set MEGAN_READS=short
  --no-report           do not write the HTML report at the end
  --force               redo work even if outputs already exist
  --dry-run             show what would be run, change nothing
  -h, --help            this page            (--option=value is accepted everywhere)

NESTED INPUT FOLDERS
  Give a folder with sub-folders and EVERY folder (any depth) that directly holds the input files is analysed on its own. Its
  results go to OUTDIR/<path below -i>/; every result folder holds input_path.txt and OUTDIR/unit_map.tsv lists input folder ->
  result folder -> status. A failing folder does not stop the others (exit status 1); rerun to resume. OUTDIR also gets
  combined_read_statistics.tsv and combined_report.html over all folders. --flat gives the old behaviour (one run).
  --flat                no splitting of a nested input folder: ONE run, results together in OUTDIR (a folder with sub-folders =
                        one sample per sub-folder; GENOMise: one assembly per sub-folder)
  --pool                merge the reads of the files into ONE sample (with --flat: the reads of all folders)
  --include-fail-skip   also analyse folders called *_fail / *_skip (left out by default, like hidden folders)

CLEANREADS OPTIONS
  --kit NAME            sequencing kit, e.g. SQK-NBD114-24 (or KIT_NAME in the config). Required: it decides whether the run is
                        multiplexed (barcoded)
  --multiplexed yes|no  override the kit lookup. A kit that is not in the built-in list makes ONTanalyzer ask.
  --min-q N             minimum average read Q (default 20)       Q of a read = error-probability based, never an arithmetic mean
  --min-len N           minimum read length (default 1000)
  More (config file or --set KEY=VALUE): USE_PORECHOP=0 (skip porechop), MIN_GC, MAX_GC (default 0.01 / 0.99)

MEGANISE OPTIONS
  --blast-db PATH       BLAST database, e.g. /db/nt                      (required)
  --blast-threads N     blastn threads (default 4)
  Which reads are blasted. Use at most ONE of:
    --bestQ-percent N     the best N % by mean read quality   (FASTQ input only)
    --longest-percent N   the longest N % of the reads        (FASTA or FASTQ)
    --random-percent N    a random N % of the reads           (FASTA or FASTQ)       --seed N  (default 1)
    Default without any of them: a random 10 % of the reads.
  --blast-only          stop after the BLAST XML files (no MEGAN import)
  --assign readCount|alignedBases   what MEGAN counts per taxon (default readCount = number of reads)
  --fasta-dir DIR       folder with the query FASTA files (default: the FASTA made by cleanreads / the BLAST step);
                        needed when the input is BLAST XML
  MEGAN itself: MEGAN_DIR in the config file (the folder with tools/blast2rma); more via --set, e.g. MEGAN_READS=short

EXAMPLES
  ONTanalyzer cleanreads-MEGANise -i /data/run1/duplex_bams -o /data/results/run1 --kit SQK-NBD114-24 --blast-db /db/nt
```

## `ONTanalyzer basecalling-cleanreads-GENOMise --help`

```text
ONTanalyzer 1.0.1 - workflow basecalling-cleanreads-GENOMise
(= the stand-alone package GENOMiseONT)

USAGE
  ONTanalyzer basecalling-cleanreads-GENOMise -i INPUT -o OUTDIR [options]
  ONTanalyzer basecalling-cleanreads-GENOMise --help

WHAT IT DOES
  the modules run one after the other, the output of one is the input of the next:  basecalling -> cleanreads -> GENOMise
  [basecalling]
  pod5 folder -> duplex BAM per barcode (or for the whole run) + duplex count table
    multiplexing kit : dorado basecaller --kit-name -> dorado demux -> pod5 subset per barcode -> dorado duplex
    other kits       : dorado duplex on the whole run
  [cleanreads]
  duplex BAM/FASTQ -> clean FASTQ + FASTA + a report of the reads left after every step
    remove simplex reads that contributed to duplex reads -> dorado demux again (multiplexed) or dorado trim --no-trim-primers
    (not multiplexed) -> porechop -> NanoFilt (average Q, length, GC) -> rename the reads
  [GENOMise]
  FASTA/FASTQ -> removal of contaminant reads (optional) -> organelle assembly (optional) -> genome assembly with Flye
  (+ polishing) -> assembly quality reports (QUAST, gfastats, Inspector, BUSCO)

GENERAL OPTIONS (every module and workflow understands them)
  -i, --input PATH      input of the first module (basecalling)   (also: --pod5)
                          a pod5 folder, or a parent folder: every folder (any depth) that holds .pod5 files is analysed on its own
  -o, --outdir DIR      output folder; creates in it: 01_basecalling 02_cleanreads 03_GENOMise logs
  -n, --name NAME       run name used in file names (default: name of the output folder; nested folders: NAME_<folder path>)
  -c, --config FILE     config file (default: ./ONTanalyzer.conf, ~/.config/ONTanalyzer/ONTanalyzer.conf, <bundle>/config/ONTanalyzer.conf)
  -t, --threads N       threads (default: all cores)
  --set KEY=VALUE       override any config setting for this run (one KEY=VALUE per --set), e.g. --set MEGAN_READS=short
  --no-report           do not write the HTML report at the end
  --force               redo work even if outputs already exist
  --dry-run             show what would be run, change nothing
  -h, --help            this page            (--option=value is accepted everywhere)

NESTED INPUT FOLDERS
  Give a folder with sub-folders and EVERY folder (any depth) that directly holds .pod5 files is analysed on its own. Its results
  go to OUTDIR/<path below -i>/; every result folder holds input_path.txt and OUTDIR/unit_map.tsv lists input folder -> result
  folder -> status. A failing folder does not stop the others (exit status 1); rerun to resume. OUTDIR also gets
  combined_read_statistics.tsv and combined_report.html over all folders.
  --include-fail-skip   also analyse folders called *_fail / *_skip (left out by default, like hidden folders)
  (--flat and --pool are not available when the run starts with basecalling: every folder that holds .pod5 files is analysed
   on its own. They work from cleanreads on, e.g. ONTanalyzer cleanreads --help)

BASECALLING OPTIONS
  --kit NAME            sequencing kit, e.g. SQK-NBD114-24 (or KIT_NAME in the config). Required: it decides whether the run is
                        multiplexed (barcoded)
  --multiplexed yes|no  override the kit lookup. A kit that is not in the built-in list makes ONTanalyzer ask.
  --model NAME          dorado model: sup (default), hac, fast, or a path to a model
  --keep-intermediate   keep the simplex calls, demux BAMs and pod5 subsets
  --include-unclassified  also run duplex on the unclassified reads
  More (config file or --set KEY=VALUE): DORADO_EXTRA, DORADO_DUPLEX_EXTRA, DORADO_DEMUX_EXTRA = extra dorado options

CLEANREADS OPTIONS (the kit options above apply here as well)
  --min-q N             minimum average read Q (default 20)       Q of a read = error-probability based, never an arithmetic mean
  --min-len N           minimum read length (default 1000)
  More (config file or --set KEY=VALUE): USE_PORECHOP=0 (skip porechop), MIN_GC, MAX_GC (default 0.01 / 0.99)

GENOMISE OPTIONS
  Assembly (Flye):
    --flye-reads nano-hq (default) | nano-raw | nano-corr          --flye-iterations N   polishing iterations (default 3)
    --meta                metagenome mode of Flye (default off)    --flye-threads N      (default: -t if given, else 12)
    --flye-per-file       every file of a folder is assembled on its own instead of all together
    Extra Flye options: --set FLYE_EXTRA="--genome-size 100m --asm-coverage 40"       (-t / --flye-threads also drive minimap2,
    QUAST, Inspector and BUSCO)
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
  Organelles first (mitochondrion / plastid):
    --assemble-organelles    assemble the organelles first (sub-folder organelles/), remove their reads, assemble the rest.
                             Needs references: --organelle-taxon and/or --ref-mito / --ref-chlo
    --organelle-taxon X      NCBI taxon (name or TaxID): download the RefSeq organelle genomes of that taxon as references
    --ref-mito FILE / --ref-chlo FILE   your own mitochondrial / chloroplast reference (can be combined with --organelle-taxon);
                             the assembled organelle is compared with it afterwards
    --organelle-max-refs N   most references downloaded per organelle type (default 20)
    --organelle-cache DIR    where the downloaded references are kept (default: <output>/organelle_references)
  Assembly quality (QUAST, gfastats, Inspector, BUSCO):
    --busco-lineage NAME     BUSCO dataset, the full name, e.g. fungi_odb10 or stramenopiles_odb10; without it BUSCO runs --auto-lineage
    --busco-download-path DIR   where BUSCO keeps its datasets          --reference FILE    reference for QUAST
    --skip-quast  --skip-gfastats  --skip-inspector  --skip-busco

EXAMPLES
  ONTanalyzer basecalling-cleanreads-GENOMise -i /data/run1/pod5 -o /data/results/run1 --kit SQK-NBD114-24 --busco-lineage fungi_odb10
```

## `ONTanalyzer basecalling-cleanreads-TrEase --help`

```text
ONTanalyzer 1.0.1 - workflow basecalling-cleanreads-TrEase
(= the stand-alone package ONTrEase)

USAGE
  ONTanalyzer basecalling-cleanreads-TrEase -i INPUT -o OUTDIR [options]
  ONTanalyzer basecalling-cleanreads-TrEase --help

WHAT IT DOES
  the modules run one after the other, the output of one is the input of the next:  basecalling -> cleanreads -> TrEase
  [basecalling]
  pod5 folder -> duplex BAM per barcode (or for the whole run) + duplex count table
    multiplexing kit : dorado basecaller --kit-name -> dorado demux -> pod5 subset per barcode -> dorado duplex
    other kits       : dorado duplex on the whole run
  [cleanreads]
  duplex BAM/FASTQ -> clean FASTQ + FASTA + a report of the reads left after every step
    remove simplex reads that contributed to duplex reads -> dorado demux again (multiplexed) or dorado trim --no-trim-primers
    (not multiplexed) -> porechop -> NanoFilt (average Q, length, GC) -> rename the reads
  [TrEase]
  FASTA/FASTQ -> best BLAST hit of every read -> hit regions extracted (oriented, +5 % flanks) -> all queries + hits ->
  redundancy removed -> MAFFT alignment -> tree(s): FastME (default), RAxML-NG, MrBayes. With more than one method the support
  values of all trees are written onto the first tree.

GENERAL OPTIONS (every module and workflow understands them)
  -i, --input PATH      input of the first module (basecalling)   (also: --pod5)
                          a pod5 folder, or a parent folder: every folder (any depth) that holds .pod5 files is analysed on its own
  -o, --outdir DIR      output folder; creates in it: 01_basecalling 02_cleanreads 03_TrEase logs
  -n, --name NAME       run name used in file names (default: name of the output folder; nested folders: NAME_<folder path>)
  -c, --config FILE     config file (default: ./ONTanalyzer.conf, ~/.config/ONTanalyzer/ONTanalyzer.conf, <bundle>/config/ONTanalyzer.conf)
  -t, --threads N       threads (default: all cores)
  --set KEY=VALUE       override any config setting for this run (one KEY=VALUE per --set), e.g. --set MEGAN_READS=short
  --no-report           do not write the HTML report at the end
  --force               redo work even if outputs already exist
  --dry-run             show what would be run, change nothing
  -h, --help            this page            (--option=value is accepted everywhere)

NESTED INPUT FOLDERS
  Give a folder with sub-folders and EVERY folder (any depth) that directly holds .pod5 files is analysed on its own. Its results
  go to OUTDIR/<path below -i>/; every result folder holds input_path.txt and OUTDIR/unit_map.tsv lists input folder -> result
  folder -> status. A failing folder does not stop the others (exit status 1); rerun to resume. OUTDIR also gets
  combined_read_statistics.tsv and combined_report.html over all folders.
  --include-fail-skip   also analyse folders called *_fail / *_skip (left out by default, like hidden folders)
  (--flat and --pool are not available when the run starts with basecalling: every folder that holds .pod5 files is analysed
   on its own. They work from cleanreads on, e.g. ONTanalyzer cleanreads --help)

BASECALLING OPTIONS
  --kit NAME            sequencing kit, e.g. SQK-NBD114-24 (or KIT_NAME in the config). Required: it decides whether the run is
                        multiplexed (barcoded)
  --multiplexed yes|no  override the kit lookup. A kit that is not in the built-in list makes ONTanalyzer ask.
  --model NAME          dorado model: sup (default), hac, fast, or a path to a model
  --keep-intermediate   keep the simplex calls, demux BAMs and pod5 subsets
  --include-unclassified  also run duplex on the unclassified reads
  More (config file or --set KEY=VALUE): DORADO_EXTRA, DORADO_DUPLEX_EXTRA, DORADO_DEMUX_EXTRA = extra dorado options

CLEANREADS OPTIONS (the kit options above apply here as well)
  --min-q N             minimum average read Q (default 20)       Q of a read = error-probability based, never an arithmetic mean
  --min-len N           minimum read length (default 1000)
  More (config file or --set KEY=VALUE): USE_PORECHOP=0 (skip porechop), MIN_GC, MAX_GC (default 0.01 / 0.99)

TREASE OPTIONS
  --blast-db PATH       BLAST database, e.g. /db/nt                      (required)
  --blast-threads N     blastn threads (default 4)
  Which reads are blasted. Use at most ONE of:
    --bestQ-percent N     the best N % by mean read quality   (FASTQ input only)
    --longest-percent N   the longest N % of the reads        (FASTA or FASTQ)
    --random-percent N    a random N % of the reads           (FASTA or FASTQ)       --seed N  (default 1)
    Default without any of them: all reads.
  --tree LIST           (alias --tree-methods) fastme (default), raxml-ng, mrbayes - comma list, e.g. fastme,raxml-ng,mrbayes. The FIRST gives the topology
                        of the merged-support tree; the trees stay as the programs wrote them
  --no-merge-support    do not write the merged-support tree (default: written when more than one method is used)
  --bootstrap N         FastME / RAxML-NG bootstrap replicates (default 1000; 0 = none)
  --fastme-model T|4|K|J|p|L   FastME distance model (default T = TN93)
  --raxml-model M       RAxML-NG model (default GTR+I+G)
  --mrbayes-ngen N      MrBayes generations (default 5000000)          --mrbayes-burnin F   (default 0.30; 30 = percent also works)
  --max-gap-percent N   after cropping the MSA to the first query, remove sequences with more than N % gaps (default 80)
  --flank-percent N     subject sequence kept on each side of the hit, % of query length (default 5)

EXAMPLES
  ONTanalyzer basecalling-cleanreads-TrEase -i /data/run1/pod5 -o /data/results/run1 --kit SQK-NBD114-24 --blast-db /db/nt --tree fastme,raxml-ng
```

## `ONTanalyzer basecalling-cleanreads --help`

```text
ONTanalyzer 1.0.1 - workflow basecalling-cleanreads
(= the stand-alone package ONT2cleanDuplex)

USAGE
  ONTanalyzer basecalling-cleanreads -i INPUT -o OUTDIR [options]
  ONTanalyzer basecalling-cleanreads --help

WHAT IT DOES
  the modules run one after the other, the output of one is the input of the next:  basecalling -> cleanreads
  [basecalling]
  pod5 folder -> duplex BAM per barcode (or for the whole run) + duplex count table
    multiplexing kit : dorado basecaller --kit-name -> dorado demux -> pod5 subset per barcode -> dorado duplex
    other kits       : dorado duplex on the whole run
  [cleanreads]
  duplex BAM/FASTQ -> clean FASTQ + FASTA + a report of the reads left after every step
    remove simplex reads that contributed to duplex reads -> dorado demux again (multiplexed) or dorado trim --no-trim-primers
    (not multiplexed) -> porechop -> NanoFilt (average Q, length, GC) -> rename the reads

GENERAL OPTIONS (every module and workflow understands them)
  -i, --input PATH      input of the first module (basecalling)   (also: --pod5)
                          a pod5 folder, or a parent folder: every folder (any depth) that holds .pod5 files is analysed on its own
  -o, --outdir DIR      output folder; creates in it: 01_basecalling 02_cleanreads logs
  -n, --name NAME       run name used in file names (default: name of the output folder; nested folders: NAME_<folder path>)
  -c, --config FILE     config file (default: ./ONTanalyzer.conf, ~/.config/ONTanalyzer/ONTanalyzer.conf, <bundle>/config/ONTanalyzer.conf)
  -t, --threads N       threads (default: all cores)
  --set KEY=VALUE       override any config setting for this run (one KEY=VALUE per --set), e.g. --set MEGAN_READS=short
  --no-report           do not write the HTML report at the end
  --force               redo work even if outputs already exist
  --dry-run             show what would be run, change nothing
  -h, --help            this page            (--option=value is accepted everywhere)

NESTED INPUT FOLDERS
  Give a folder with sub-folders and EVERY folder (any depth) that directly holds .pod5 files is analysed on its own. Its results
  go to OUTDIR/<path below -i>/; every result folder holds input_path.txt and OUTDIR/unit_map.tsv lists input folder -> result
  folder -> status. A failing folder does not stop the others (exit status 1); rerun to resume. OUTDIR also gets
  combined_read_statistics.tsv and combined_report.html over all folders.
  --include-fail-skip   also analyse folders called *_fail / *_skip (left out by default, like hidden folders)
  (--flat and --pool are not available when the run starts with basecalling: every folder that holds .pod5 files is analysed
   on its own. They work from cleanreads on, e.g. ONTanalyzer cleanreads --help)

BASECALLING OPTIONS
  --kit NAME            sequencing kit, e.g. SQK-NBD114-24 (or KIT_NAME in the config). Required: it decides whether the run is
                        multiplexed (barcoded)
  --multiplexed yes|no  override the kit lookup. A kit that is not in the built-in list makes ONTanalyzer ask.
  --model NAME          dorado model: sup (default), hac, fast, or a path to a model
  --keep-intermediate   keep the simplex calls, demux BAMs and pod5 subsets
  --include-unclassified  also run duplex on the unclassified reads
  More (config file or --set KEY=VALUE): DORADO_EXTRA, DORADO_DUPLEX_EXTRA, DORADO_DEMUX_EXTRA = extra dorado options

CLEANREADS OPTIONS (the kit options above apply here as well)
  --min-q N             minimum average read Q (default 20)       Q of a read = error-probability based, never an arithmetic mean
  --min-len N           minimum read length (default 1000)
  More (config file or --set KEY=VALUE): USE_PORECHOP=0 (skip porechop), MIN_GC, MAX_GC (default 0.01 / 0.99)

EXAMPLES
  ONTanalyzer basecalling-cleanreads -i /data/run1/pod5 -o /data/results/run1 --kit SQK-NBD114-24
```

## `ONTanalyzer MakeSyntax --help`

```text
ONTanalyzer MakeSyntax - write the complete command line(s) from a sentence

USAGE
  ONTanalyzer MakeSyntax "what you want to do" [options]

EXAMPLES
  ONTanalyzer MakeSyntax "fastq input, reads >= 2000 len >= 10q, bacterial remove and assembled organnel, then genome, organism is a oomycete"
  ONTanalyzer MakeSyntax "pod5 folder /data/run7/pod5, kit SQK-NBD114-24, which species are in my sample"
  ONTanalyzer MakeSyntax "make a phylogenetic tree with fastme and raxml from /data/reads.fasta, 10 percent random reads"

What is missing is ASKED (one question at a time in a terminal); in a script the open questions are printed instead.
Only commands are printed - nothing is run.

OPTIONS
  --answer KEY=VALUE   answer a question in advance (the key is printed with every question); repeatable
  --ask                always ask on standard input (for pipes and tests)
  --no-ask             never ask: print the open questions and exit with status 2
  --quiet              print only the command(s)
  --save FILE          also write the command(s) to a shell script
  --verify             test every command with --dry-run (needs the tools of the package; nothing is run)
  --teach "PHRASE" --means "WHAT"   teach a phrase: WHAT = options of this package (e.g. "--contam-taxa Bacteria")
                                     or concept:NAME (a synonym of a built-in concept, e.g. concept:contam_cue)
  --forget "PHRASE"    remove a taught phrase
  --phrasebook         list the taught phrases and the concepts that can be taught
  -h, --help           this page

Exit status: 0 = commands printed | 2 = questions are open | 3 = not possible / nothing understood

Phrasebook: /tmp/msdocla6u0xrd/.config/ONTanalyzer/makesyntax_phrases.tsv  (yours)   and  config/makesyntax_phrases.tsv in the package (shared with the lab).
Words it did not use are listed, and written to makesyntax_unrecognised.log next to your phrasebook - teach them with --teach.
```
