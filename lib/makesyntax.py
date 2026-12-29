#!/usr/bin/env python3
"""MakeSyntax - turns a sentence about what you want to do into the complete command line(s) of this package.

Offline and deterministic: a dictionary of the words people use for the options (typos are tolerated), a number
parser (2 kb, q10, >= 2000 len, 10 %, 32 threads ...) and a list of the facts every command needs. A fact that is
missing is ASKED for - there is never an incomplete command. It only prints commands, it never runs them.

Python 3.6+, standard library only.   Usage: see `<package> MakeSyntax --help`.
"""
import difflib
import os
import re
import shlex
import subprocess
import sys

VERSION_FILE = "VERSION"
MAIN_PKG = "ONTanalyzer"   # family-note: the multi-purpose package of the family (named in the "module missing" message)
PROG_DIR = [MAIN_PKG]     # the name of the running package; its phrasebook lives in ~/.config/<name>/

# =====================================================================================================================
#  1. what can the commands contain: every option, the modules it belongs to, and how it is explained
#     modules: bc basecalling | cl cleanreads | mg MEGANise | tr TrEase | ge GENOMise
# =====================================================================================================================
MODNAME = {"bc": "basecalling", "cl": "cleanreads", "mg": "MEGANise", "tr": "TrEase", "ge": "GENOMise"}
NAME2MOD = {v: k for k, v in MODNAME.items()}
ALL = "bc cl mg tr ge".split()

# flag, arity, modules, explanation (use {v} for the value)
OPTIONS = [
    ("-i", 1, ALL, "input"),
    ("-o", 1, ALL, "output folder"),
    ("--kit", 1, ["bc", "cl"], "sequencing kit {v}"),
    ("-t", 1, ALL, "{v} threads"),
    ("--model", 1, ["bc"], "basecalling model {v} (sup = most accurate, hac = faster, fast = fastest)"),
    ("--keep-intermediate", 0, ["bc"], "keep the intermediate basecalling files"),
    ("--include-unclassified", 0, ["bc"], "also run duplex on unclassified reads"),
    ("--include-fail-skip", 0, ALL, "also analyse the *_fail / *_skip folders"),
    ("--min-len", 1, ["cl"], "keep reads of at least {v} bases"),
    ("--min-q", 1, ["cl"], "keep reads with an average quality of at least Q{v}"),
    ("--flat", 0, ["cl", "mg", "tr", "ge"], "nested input: one run, one sample per sub-folder"),
    ("--pool", 0, ["bc", "cl", "mg", "tr", "ge"], "merge the reads of the files into ONE sample"),
    ("--blast-db", 1, ["mg", "tr", "ge"], "BLAST database {v}"),
    ("--blast-threads", 1, ["mg", "tr", "ge"], "{v} blastn threads"),
    ("--blast-only", 0, ["mg"], "stop after the BLAST XML files (no MEGAN import)"),
    ("--bestQ-percent", 1, ["mg", "tr"], "blast only the best {v} % of the reads by quality"),
    ("--longest-percent", 1, ["mg", "tr"], "blast only the longest {v} % of the reads"),
    ("--random-percent", 1, ["mg", "tr"], "blast a random {v} % of the reads"),
    ("--seed", 1, ["mg", "tr"], "random seed {v}"),
    ("--assign", 1, ["mg"], "MEGAN counts {v} per taxon"),
    ("--fasta-dir", 1, ["mg"], "the query FASTA files that belong to the BLAST XML input"),
    ("--tree", 1, ["tr"], "tree method(s): {v}"),
    ("--no-merge-support", 0, ["tr"], "no merged-support tree"),
    ("--bootstrap", 1, ["tr"], "{v} bootstrap replicates"),
    ("--fastme-model", 1, ["tr"], "FastME distance model {v}"),
    ("--raxml-model", 1, ["tr"], "RAxML-NG model {v}"),
    ("--mrbayes-ngen", 1, ["tr"], "MrBayes: {v} generations"),
    ("--mrbayes-burnin", 1, ["tr"], "MrBayes burn-in fraction {v}"),
    ("--max-gap-percent", 1, ["tr"], "drop sequences with more than {v} % gaps"),
    ("--flank-percent", 1, ["tr"], "keep {v} % of the hit sequence on each side"),
    ("--meta", 0, ["ge"], "metagenome mode of Flye"),
    ("--flye-threads", 1, ["ge"], "Flye uses {v} threads"),
    ("--flye-iterations", 1, ["ge"], "{v} polishing iterations"),
    ("--flye-reads", 1, ["ge"], "Flye read type {v}"),
    ("--flye-per-file", 0, ["ge"], "assemble every file of a folder on its own"),
    ("--contam-fasta", 1, ["ge"], "remove reads that map to the contaminant genomes in {v}"),
    ("--contam-min-mapq", 1, ["ge"], "contaminant hits need mapping quality >= {v}"),
    ("--contam-min-identity", 1, ["ge"], "contaminant hits need identity >= {v}"),
    ("--contam-min-fraction", 1, ["ge"], "contaminant hits must cover >= {v} of the read"),
    ("--keep-contam-reads", 0, ["ge"], "also save the removed contaminant reads"),
    ("--contam-taxa", 1, ["ge"], "remove reads that BLAST + MEGAN assign to: {v}"),
    ("--taxdump", 1, ["ge"], "NCBI taxonomy dump {v} (offline taxonomy)"),
    ("--assemble-organelles", 0, ["ge"], "assemble mitochondria / plastids first, remove their reads, then assemble the rest"),
    ("--organelle-taxon", 1, ["ge"], "download the RefSeq organelle references of {v}"),
    ("--ref-mito", 1, ["ge"], "own mitochondrial reference {v}"),
    ("--ref-chlo", 1, ["ge"], "own chloroplast reference {v}"),
    ("--organelle-max-refs", 1, ["ge"], "at most {v} organelle references per type"),
    ("--organelle-cache", 1, ["ge"], "keep the organelle references in {v}"),
    ("--busco-lineage", 1, ["ge"], "BUSCO lineage {v}"),
    ("--busco-download-path", 1, ["ge"], "BUSCO datasets are kept in {v}"),
    ("--reference", 1, ["ge"], "QUAST reference {v}"),
    ("--skip-quast", 0, ["ge"], "no QUAST"),
    ("--skip-gfastats", 0, ["ge"], "no gfastats"),
    ("--skip-inspector", 0, ["ge"], "no Inspector"),
    ("--skip-busco", 0, ["ge"], "no BUSCO"),
    ("--no-report", 0, ALL, "no HTML report"),
    ("--force", 0, ALL, "redo steps that already have results"),
    ("--dry-run", 0, ALL, "only show what would be done"),
]
OPT = {o[0]: o for o in OPTIONS}
ORDER = {o[0]: i for i, o in enumerate(OPTIONS)}
ALIAS = {"--input": "-i", "--outdir": "-o", "--threads": "-t", "--tree-methods": "--tree", "--kit-name": "--kit"}

# =====================================================================================================================
#  2. the vocabulary (the "language model"): phrases people use. | = alternatives, * = word start, typos are tolerated
# =====================================================================================================================
FILLER = set("""the a an of to be been is are was were can could should must shall will would may might it its i we my our
please want wish need like just also so that this these those for on at by with as and then but plus while some any
do does did have has had get gets got there here me us you your""".split())
NEGATORS = {"no", "not", "without", "never", "dont", "don't", "doesnt", "skip", "ignore", "nothing", "none", "nor"}

CONCEPTS = {
    # what to do
    "assembly": ["assembl*", "genom*", "flye", "contig*", "denovo", "de novo", "genomise", "scaffold*"],
    "taxonomy": ["taxonom*", "megan*", "blast*", "rma6", "rma", "species composition", "community", "classif*", "assign* reads",
                 "which species", "which organisms", "who is there", "metabarcod*", "read count*", "reads per taxon"],
    "tree": ["tree*", "phylogen*", "fastme", "raxml*", "mrbayes", "bayesian", "phylogram", "trease"],
    "clean": ["clean*", "filter*", "trim*", "porechop", "nanofilt", "quality control", "qc", "cleanreads"],
    "basecall": ["basecall*", "base call*", "dorado", "duplex", "demultiplex*"],
    # kind of input
    "in_pod5": ["pod5", "pod5s", "raw signal", "raw data", "fast5"],
    "in_bam": ["bam", "bams", "duplex bam*"],
    "in_fastq": ["fastq", "fastqs", "fq", "fastq.gz", "fq.gz"],
    "in_fasta": ["fasta", "fastas", "fa", "fna"],
    "in_xml": ["xml", "blast xml", "xmls"],
    # organelles and contamination
    "organelle": ["organel*", "organnel*", "orgnel*", "mitochond*", "mito", "mtdna", "chloroplast*", "plastid*", "chloro", "cpdna", "apicoplast*"],
    "contam_cue": ["contamin*", "decontam*", "remov*", "discard*", "exclud*", "eliminat*", "filter out", "take out", "taken out", "taking out",
                   "took out", "throw out", "thrown out", "throwing out", "get rid", "got rid", "drop", "dropped", "purge*", "clean out", "cleaned out",
                   "screen out", "screened out", "deplet*", "kick out", "kicked out"],
    # flags
    "flat": ["flat", "nested folders as one run", "one run"],
    "pool": ["pool*", "merge all", "merged all", "all barcodes together", "all samples together", "combine all", "combined all", "into one sample", "as one sample"],
    "force": ["force", "overwrite", "redo", "rerun", "re run", "start again", "from scratch"],
    "dry_run": ["dry run", "dryrun", "dry-run", "just show", "only show", "do not run", "dont run", "just check", "test run", "preview"],
    "no_report": ["no report", "without report", "skip report", "no html"],
    "meta": ["metagenom*", "mixed community", "meta mode", "metaflye"],
    "keep_intermediate": ["keep intermediate*", "keep all intermediate*", "keep temporary"],
    "include_unclassified": ["include unclassified", "unclassified reads"],
    "include_fail_skip": ["include fail", "fail folders", "skip folders", "pod5 fail", "pod5 skip", "fail and skip"],
    "skip_busco": ["skip busco", "no busco", "without busco"],
    "skip_quast": ["skip quast", "no quast", "without quast"],
    "skip_gfastats": ["skip gfastats", "no gfastats"],
    "skip_inspector": ["skip inspector", "no inspector", "without inspector"],
    "aligned_bases": ["aligned bases", "alignedbases", "aligned nucleotides", "count bases", "bases per taxon", "nucleotides per taxon"],
    "blast_only": ["blast only", "only blast", "stop after blast", "no megan import", "only the blast", "xml only"],
    "keep_contam": ["keep contaminant*", "keep removed", "save removed", "save contaminant*", "keep contam*"],
    "per_file": ["each file separately", "every file separately", "each file on its own", "per file", "assemble each file", "file by file"],
    "all_reads": ["all reads", "every read", "all the reads", "whole dataset", "no subsampl*", "without subsampl*"],
    "model_sup": ["sup", "super accurate", "super accuracy", "super high accuracy", "most accurate"],
    "model_hac": ["hac", "high accuracy", "high accurate", "high-accuracy"],
    "model_fast": ["fast model", "fast basecalling", "fastest model", "fast mode", "quick basecalling"],
    "tree_fastme": ["fastme", "distance tree", "distance method", "minimum evolution", "neighbor joining", "neighbour joining"],
    "tree_raxml": ["raxml*", "maximum likelihood", "ml tree*", "likelihood tree*"],
    "tree_mrbayes": ["mrbayes", "bayesian", "bayes"],
    "random_sub": ["random*", "subsampl*", "sample of", "sampling"],
    "longest_sub": ["longest", "longer reads", "top longest"],
    "bestq_sub": ["best quality", "best q", "highest quality", "top quality", "best reads", "highest q"],
    "maxlen": ["maximum length", "max length", "max len", "maxlen", "shorter than", "not longer than", "at most long", "below length", "no longer than"],
    "maxq": ["maximum quality", "max quality", "max q"],
    "lowq": ["lower quality", "poor quality"],
}

# words for the numeric concepts
LEN_WORDS = ["length", "len", "long", "longer", "size", "lengths", "bases", "bp", "nt"]
Q_WORDS = ["quality", "qual", "qscore", "phred", "q", "qscores"]
THR_WORDS = ["thread", "threads", "core", "cores", "cpu", "cpus", "processor", "processors"]
BOOT_WORDS = ["bootstrap", "bootstraps", "bootstrapping", "replicate", "replicates"]
UPPER_OPS = {"maximum", "max", "shorter", "below", "less", "under", "<=", "<", "upto", "most"}

# organism groups: key -> label, words, BUSCO lineage (odb10 names), organelles, fallback NCBI taxon for the organelle references
GROUPS = {
    "oomycete": dict(label="oomycete", words=["oomycete*", "oomycota", "peronospor*", "water mould", "water mold", "downy mildew*"],
                     busco="stramenopiles_odb10", organelles="mitochondria", taxon="Oomycota",
                     genera="Phytophthora Pythium Plasmopara Albugo Saprolegnia Aphanomyces Hyaloperonospora Bremia Peronospora".split()),
    "fungus": dict(label="fungus", words=["fungus", "fungi", "fungal", "yeast", "mould", "mold", "mushroom*"],
                   busco="fungi_odb10", organelles="mitochondria", taxon="Fungi",
                   genera="Saccharomyces Candida Aspergillus Fusarium Neurospora Penicillium Botrytis Magnaporthe Puccinia Trichoderma Cryptococcus Blumeria Zymoseptoria".split()),
    "plant": dict(label="land plant", words=["plant", "plants", "angiosperm*", "crop", "crops", "moss", "fern", "embryophyt*"],
                  busco="embryophyta_odb10", organelles="mitochondria and chloroplasts", taxon="Viridiplantae",
                  genera="Arabidopsis Oryza Zea Nicotiana Solanum Triticum Hordeum Brassica Glycine Populus Physcomitrium".split()),
    "green alga": dict(label="green alga", words=["green alga*", "chlorophyt*", "algae", "alga"],
                       busco="chlorophyta_odb10", organelles="mitochondria and chloroplasts", taxon="Chlorophyta", genera=["Chlamydomonas", "Chlorella", "Volvox"]),
    "stramenopile": dict(label="stramenopile (diatom, brown alga ...)", words=["diatom*", "stramenopil*", "kelp", "brown alga*"],
                         busco="stramenopiles_odb10", organelles="mitochondria and plastids", taxon="Stramenopiles", genera=["Phaeodactylum", "Thalassiosira", "Ectocarpus"]),
    "insect": dict(label="insect", words=["insect*"], busco="insecta_odb10", organelles="mitochondria", taxon="Insecta",
                   genera="Drosophila Anopheles Aedes Apis Bombus Tribolium Bombyx Culex".split()),
    "arthropod": dict(label="arthropod", words=["arthropod*", "crustacean*", "spider*", "mite", "mites", "tick", "ticks"],
                      busco="arthropoda_odb10", organelles="mitochondria", taxon="Arthropoda", genera=["Daphnia", "Tetranychus"]),
    "nematode": dict(label="nematode", words=["nematod*", "roundworm*"], busco="nematoda_odb10", organelles="mitochondria", taxon="Nematoda",
                     genera=["Caenorhabditis", "Meloidogyne", "Heterodera"]),
    "mammal": dict(label="mammal", words=["mammal*", "human", "mouse", "rat"], busco="mammalia_odb10", organelles="mitochondria", taxon="Mammalia",
                   genera=["Homo", "Mus", "Rattus", "Bos", "Sus"]),
    "bird": dict(label="bird", words=["bird", "birds", "avian"], busco="aves_odb10", organelles="mitochondria", taxon="Aves", genera=["Gallus"]),
    "fish": dict(label="fish", words=["fish", "teleost*"], busco="actinopterygii_odb10", organelles="mitochondria", taxon="Actinopterygii", genera=["Danio", "Oryzias"]),
    "vertebrate": dict(label="vertebrate", words=["vertebrate*"], busco="vertebrata_odb10", organelles="mitochondria", taxon="Vertebrata", genera=[]),
    "animal": dict(label="animal", words=["animal", "animals", "metazoa*"], busco="metazoa_odb10", organelles="mitochondria", taxon="Metazoa", genera=[]),
    "apicomplexan": dict(label="apicomplexan", words=["apicomplexa*"], busco="apicomplexa_odb10", organelles="mitochondria and apicoplast", taxon="Apicomplexa",
                         genera=["Plasmodium", "Toxoplasma", "Cryptosporidium", "Eimeria"]),
    "euglenozoan": dict(label="euglenozoan", words=["euglenozoa*", "kinetoplastid*"], busco="euglenozoa_odb10", organelles="mitochondria", taxon="Euglenozoa",
                        genera=["Trypanosoma", "Leishmania", "Euglena"]),
    "protist": dict(label="protist / other eukaryote", words=["protist*", "eukaryot*", "eukaryote*"], busco="eukaryota_odb10", organelles="mitochondria", taxon="Eukaryota", genera=[]),
    "bacterium": dict(label="bacterium", words=["bacteri*", "prokaryot*"], busco="bacteria_odb10", organelles="none", taxon="",
                      genera="Escherichia Bacillus Pseudomonas Salmonella Staphylococcus Streptococcus Mycobacterium Klebsiella Vibrio Listeria Xanthomonas".split()),
    "archaeon": dict(label="archaeon", words=["archae*"], busco="archaea_odb10", organelles="none", taxon="", genera=["Methanococcus", "Sulfolobus", "Haloferax"]),
}
GENUS2GROUP = {g: k for k, v in GROUPS.items() for g in v["genera"]}

# taxa that can be removed as contamination (word -> NCBI name or TaxID as accepted by --contam-taxa)
CONTAM_TAXA = [
    (["bacteri*", "prokaryot*"], "Bacteria"), (["archae*"], "Archaea"), (["virus*", "viral", "phage*"], "Viruses"),
    (["human", "homo sapiens", "man"], "Homo sapiens"), (["mouse", "mice"], "Mus musculus"),
    (["fungi", "fungal", "fungus", "yeast"], "Fungi"), (["plant", "plants"], "Viridiplantae"),
    (["e coli", "ecoli", "escherichia coli"], "Escherichia coli"),
    (["host"], "?host"),
]

STOP_REPORT = FILLER | set("""run running make making want used use using reads read data dataset input output folder file files
what when how which where whatever some more then than into onto very much many most should would could take taken
separate separately give gives need needed needs include included case maybe might bit lot code program software analysis analyses analyse
analyze run runs ran done doing do""".split())

# =====================================================================================================================
#  3. helpers
# =====================================================================================================================


def die(msg, code=3):
    print("MakeSyntax: " + msg, file=sys.stderr)
    sys.exit(code)


def tmatch(tok, pat):
    """does the word tok fit the pattern pat?  pat: exact word, 'word*' = starts with, otherwise typos are tolerated"""
    if pat.endswith("*"):
        p = pat[:-1]
        return tok.startswith(p)
    if tok == pat:
        return True
    if len(pat) >= 6 and len(tok) >= 5 and abs(len(tok) - len(pat)) <= 2:
        return difflib.SequenceMatcher(None, tok, pat).ratio() >= 0.84
    return False


class Sentence(object):
    """the sentence as words, with the numbers, paths and fused tokens (q10, 2kb, 10%) pulled out"""

    def __init__(self, text):
        self.orig = text
        self.paths = []          # (placeholder, string, kind, role cues)
        self.explicit = []       # (flag, value) typed in the sentence as real options
        self.numbers = []        # (index in words, concept, value, evidence)
        self._parse(text)

    # ---- the pre-processing -------------------------------------------------------------------------------------------
    def _parse(self, text):
        t = text.replace("\u2265", ">=").replace("\u2264", "<=").replace("\u00a0", " ")
        # real options typed in the sentence:  --min-len 2000   -t 32
        def take_opt(m):
            flag = ALIAS.get(m.group(1), m.group(1))
            if flag in OPT:
                if OPT[flag][1] == 1:
                    self.explicit.append((flag, m.group(2)))
                    return " "
                self.explicit.append((flag, None))
                return " "
            return m.group(0)
        t = re.sub(r"(?<![\w-])(--?[A-Za-z][\w-]*)(?:[ =]+([^\s,;]+))?",
                   lambda m: take_opt(m) if m.group(1) in OPT or ALIAS.get(m.group(1)) in OPT else m.group(0), t)
        # bare output / input names after an explicit cue:  "output asm_run7", "output folder results"
        def cue_name(kind, rx):
            def f(m):
                name = m.group(1).rstrip(".,;:")
                if name.lower() in STOP_REPORT or not name:
                    return m.group(0)
                if kind == "in" and not re.search(r"[_./\-0-9~]", name):
                    return m.group(0)
                self.paths.append(["PATH%d" % len(self.paths), os.path.expanduser(name) if name.startswith("~") else name, "dir", {kind}])
                return " PATH%d " % (len(self.paths) - 1)
            return f
        t = re.sub(r"(?i)\b(?:output(?:\s+(?:folder|dir|directory))?|outdir|out\s+folder|results?\s+(?:folder|dir|directory)|results?\s+(?:in|to|into)|"
                   r"save[sd]?\s+(?:in|to|into)|write\s+(?:to|into)|store\s+(?:in|into|to))\s*(?:is\s+|called\s+|named\s+|=|:)?\s*"
                   r"(?:folder\s+|dir(?:ectory)?\s+)?(?![-])([\w./~-]+)", cue_name("out", None), t)
        # "out o2", "out asm_run7": the short form, only for a name that cannot be a word (it has a digit, _ or .)
        t = re.sub(r"(?i)\bout\s+(?=[\w./~-]*[_0-9][\w./~-]*)(?![-])([\w./~-]+)", cue_name("out", None), t)
        # paths (with a slash or a known file extension)
        def take_path(m):
            p = m.group(0).rstrip(".,;:)")
            tail = m.group(0)[len(p):]
            kind = self._kind(p)
            self.paths.append(["PATH%d" % len(self.paths), os.path.expanduser(p) if p.startswith("~") else p, kind, set()])
            return " PATH%d %s" % (len(self.paths) - 1, tail)
        t = re.sub(r"(?<![\w.-])(?:~|\.{1,2})?/[^\s,;'\"()]+|(?<![\w/.-])[\w.-]+\.(?:fastq|fq|fasta|fa|fna|bam|pod5|xml)(?:\.gz)?(?![\w/])", take_path, t)
        t = t.replace("PATH%d" % 0, "PATH0") if False else t
        low = t.lower()
        # kit names
        m = re.search(r"\b((?:SQK|VSK|PCB|EXP|FLO)-[A-Za-z0-9-]+)", text)
        self.kit = m.group(1).upper() if m else None
        low = re.sub(r"\b(?:sqk|vsk|pcb|exp|flo)-[a-z0-9-]+", " kitname ", low)
        low = re.sub(r"\bfasta[ -]?(?:dir|folder|directory)\b", " fastadir ", low)
        # fused numeric tokens
        def fuse(rx, tag, fn):
            nonlocal low
            def f(m):
                v = fn(m)
                if v is None:
                    return m.group(0)
                self.numbers.append([None, tag, v, m.group(0).strip()])
                return " NUM%d " % (len(self.numbers) - 1)
            low = re.sub(rx, f, low)
        # operators next to a number are kept as words so that "max length" / "<=" can be recognised
        fuse(r"\bq\s*(?:>=|=>|=|:|>)?\s*(\d+(?:\.\d+)?)\b", "q", lambda m: float(m.group(1)))
        fuse(r"(?<![\w.])(\d+(?:\.\d+)?)\s*q\b", "q", lambda m: float(m.group(1)))
        fuse(r"(?<![\w.])(\d+(?:\.\d+)?)\s*(kbp|kb|k)\b(?!\w)", "len", lambda m: float(m.group(1)) * 1000)
        fuse(r"(?<![\w.])(\d+(?:\.\d+)?)\s*(mbp|mb)\b", "len", lambda m: float(m.group(1)) * 1000000)
        fuse(r"(?<![\w.])(\d+)\s*(?:bp|nt|bases|nucleotides)\b", "len", lambda m: float(m.group(1)))
        fuse(r"(?<![\w.])(\d+(?:\.\d+)?)\s*(?:%|percent|pct|per cent)", "pct", lambda m: float(m.group(1)))
        fuse(r"(?<![\w.])(\d+)\s*(?:threads?|cores?|cpus?|processors?)\b", "thr", lambda m: float(m.group(1)))
        fuse(r"\b(?:threads?|cores?|cpus?)\s*(?:=|:|of|to|are)?\s*(\d+)\b", "thr", lambda m: float(m.group(1)))
        fuse(r"(?<![\w.])(\d+)\s*(?:bootstraps?|replicates?)\b", "boot", lambda m: float(m.group(1)))
        fuse(r"\bbootstrap(?:s|ping)?\s*(?:=|:|of|with)?\s*(\d+)\b", "boot", lambda m: float(m.group(1)))
        # punctuation and clause boundaries
        low = re.sub(r">=|=>|<=|=<", lambda m: " " + {">=": "geq", "=>": "geq", "<=": "leq", "=<": "leq"}[m.group(0)] + " ", low)
        low = low.replace(">", " gt ").replace("<", " lt ")
        raw = re.findall(r"NUM\d+|PATH\d+|[a-z0-9][a-z0-9'_.+-]*[a-z0-9]|[a-z0-9]|[,;.:!?()\n]", low.replace("PATH", "PATH").replace("path", "path"))
        # note: PATHn / NUMn were lower-cased above, restore their markers
        raw = [r.replace("num", "NUM").replace("path", "PATH") if re.fullmatch(r"(num|path)\d+", r) else r for r in raw]
        self.words, self.clause, self.pos = [], [], []
        cl = 0
        sentence = 0
        self.sent = []
        for r in raw:
            if r in ",;:!?()\n":
                cl += 1
                continue
            if r == ".":
                cl += 1
                sentence += 1
                continue
            if r in ("and", "then", "but", "plus", "while", "afterwards", "after", "also"):
                cl += 1
                continue
            self.words.append(r)
            self.clause.append(cl)
            self.sent.append(sentence)
        # index the numbers by their position in the word list
        for i, w in enumerate(self.words):
            m = re.fullmatch(r"NUM(\d+)", w)
            if m:
                self.numbers[int(m.group(1))][0] = i
        # plain numbers (no unit) are numbers too
        for i, w in enumerate(self.words):
            if re.fullmatch(r"\d+(?:\.\d+)?", w):
                self.numbers.append([i, None, float(w), w])
        # content words: no fillers, no markers
        self.core = [i for i, w in enumerate(self.words) if w not in FILLER]

    @staticmethod
    def _kind(p):
        pl = p.lower()
        if re.search(r"\.(?:fasta|fa|fna)(?:\.gz)?$", pl):
            return "fasta"
        if re.search(r"\.(?:fastq|fq)(?:\.gz)?$", pl):
            return "fastq"
        if pl.endswith(".bam"):
            return "bam"
        if pl.endswith(".xml") or pl.endswith(".xml.gz"):
            return "xml"
        if pl.endswith(".pod5"):
            return "pod5"
        return "dir"

    # ---- matching ---------------------------------------------------------------------------------------------------
    def find(self, phrases):
        """all matches of any phrase: list of (first word index, last word index, negated)"""
        out = []
        cw = [self.words[i] for i in self.core]
        for ph in phrases:
            pw = ph.split()
            n = len(pw)
            for s in range(0, len(cw) - n + 1):
                if all(tmatch(cw[s + k], pw[k]) for k in range(n)):
                    a, b = self.core[s], self.core[s + n - 1]
                    # negation: a negator within three content words before, in the same clause
                    neg = False
                    for q in range(max(0, s - 3), s):
                        if cw[q] in NEGATORS and self.clause[self.core[q]] == self.clause[a]:
                            neg = True
                    out.append((a, b, neg))
        return out

    def has(self, concept, extra=()):
        return any(not neg for (_, _, neg) in self.find(CONCEPTS[concept] + list(extra)))

    def hit(self, concept):
        h = [x for x in self.find(CONCEPTS[concept]) if not x[2]]
        return h[0] if h else None

    def negated(self, concept):
        f = self.find(CONCEPTS[concept])
        return bool(f) and all(neg for (_, _, neg) in f)

    def text(self, a, b):
        return " ".join(self.words[a:b + 1])


# =====================================================================================================================
#  4. what the package can do
# =====================================================================================================================
class Package(object):
    def __init__(self, home, prog):
        self.home, self.prog = home, prog
        lib = os.path.join(home, "lib")
        have = lambda f: os.path.exists(os.path.join(lib, f))
        # the modules of the package: the MODULES line of its program (a lib file alone does not make a module: GENOMiseONT
        # carries the BLAST + MEGAN files for --contam-taxa, but has no MEGANise module)
        declared = None
        try:
            for line in open(os.path.join(home, "bin", prog), errors="replace"):
                m = re.match(r'^MODULES="([^"]*)"', line)
                if m:
                    declared = m.group(1).split()
                    break
        except Exception:
            pass
        files = {"bc": have("basecalling.sh"), "cl": have("cleanreads.sh"), "mg": have("MEGANise.sh") and have("blast.sh"),
                 "tr": have("TrEase.sh"), "ge": have("GENOMise.sh")}
        self.mods = [m for m in ALL if files[m] and (declared is None or MODNAME[m] in declared)]
        self.workflows = {}
        try:
            out = subprocess.run([os.path.join(home, "bin", prog), "workflows"], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL,
                                 universal_newlines=True, timeout=30).stdout
            for line in out.splitlines():
                nm = line.split()[0] if line.split() else ""
                chain = [NAME2MOD.get(x) for x in nm.split("-")]
                if nm and all(chain) and len(chain) >= 2:
                    self.workflows[nm] = chain
        except Exception:
            pass
        v = ""
        try:
            v = open(os.path.join(home, VERSION_FILE)).read().strip()
        except Exception:
            pass
        self.version = v

    def can(self, mod):
        return mod in self.mods

    def options_ok(self, flag):
        o = OPT.get(flag)
        return bool(o) and any(m in self.mods for m in o[2])


# =====================================================================================================================
#  5. asking back
# =====================================================================================================================
class Asker(object):
    def __init__(self, answers, interactive):
        self.answers, self.interactive = answers, interactive
        self.open = []          # (key, question, hint)

    def ask(self, key, question, hint="", default=None, optional=False, check=None, blocking=True):
        """returns the answer, or None when it is not known (then it is listed as an open question)"""
        if key in self.answers:
            v = self.answers[key].strip()
            if v == "" and optional:
                return ""
            if check:
                msg = check(v)
                if msg:
                    die("answer %s=%s: %s" % (key, v, msg), 2)
            return v
        if self.interactive:
            print()
            print(question + (("   " + hint) if hint else ""))
            while True:
                try:
                    sys.stdout.write("> ")
                    sys.stdout.flush()
                    v = sys.stdin.readline()
                except Exception:
                    v = ""
                if v == "":
                    self.open.append((key, question, hint))
                    return None
                v = v.strip()
                if v == "" and default is not None:
                    v = default
                if v == "" and optional:
                    return ""
                if v == "":
                    print("  (an answer is needed - or press Ctrl-C to stop)")
                    continue
                if check:
                    msg = check(v)
                    if msg:
                        print("  " + msg)
                        continue
                return v
        if not blocking:
            return ""          # an optional question that is not asked (script mode): the command is complete without it
        self.open.append((key, question, hint))
        return None


# =====================================================================================================================
#  6. the phrasebook (--teach)
# =====================================================================================================================
def phrasebook_paths(home):
    cfg = os.environ.get("XDG_CONFIG_HOME") or os.path.join(os.path.expanduser("~"), ".config")
    mine = os.environ.get("ONTANALYZER_PHRASEBOOK") or os.path.join(cfg, PROG_DIR[0], "makesyntax_phrases.tsv")
    shared = os.path.join(home, "config", "makesyntax_phrases.tsv")
    return mine, shared


def read_phrasebook(path):
    out = []
    if os.path.isfile(path):
        for line in open(path, encoding="utf-8", errors="replace"):
            line = line.rstrip("\n")
            if not line or line.startswith("#") or "\t" not in line:
                continue
            a, b = line.split("\t", 1)
            out.append((a.strip().lower(), b.strip()))
    return out


def validate_means(means, pkg):
    """a taught meaning: 'concept:NAME' or literal options of this package; returns an error text or ''"""
    if means.startswith("concept:"):
        c = means[8:].strip()
        if c not in CONCEPTS:
            return "unknown concept '%s' (known: %s)" % (c, ", ".join(sorted(CONCEPTS)))
        return ""
    try:
        toks = shlex.split(means)
    except ValueError as e:
        return str(e)
    i = 0
    if not toks:
        return "empty meaning"
    while i < len(toks):
        f = ALIAS.get(toks[i], toks[i])
        if f not in OPT:
            return "'%s' is not an option of this package (see: %s --help-all)" % (toks[i], pkg.prog)
        if not pkg.options_ok(f):
            return "'%s' belongs to a module that %s does not contain" % (toks[i], pkg.prog)
        if f in ("-i", "-o"):
            return "-i / -o are asked for separately - do not teach them"
        if OPT[f][1] == 1:
            if i + 1 >= len(toks) or toks[i + 1].startswith("--"):
                return "'%s' needs a value" % toks[i]
            i += 2
        else:
            i += 1
    return ""


# =====================================================================================================================
#  7. understanding the sentence
# =====================================================================================================================
class Plan(object):
    def __init__(self):
        self.goals = []              # clean, taxonomy, tree, assembly, basecall (order of discovery)
        self.input_kind = None
        self.input = None
        self.outdir = None
        self.opts = {}               # flag -> value (None for a flag without value); insertion order not used
        self.understood = []         # (label, value, evidence)
        self.notes = []
        self.unsupported = []        # (what, why)
        self.organism = None         # dict(group, label, taxon, busco, organelles)
        self.contam_taxa = []
        self.extra_unused = []

    def u(self, label, value, evidence=""):
        self.understood.append((label, value, evidence))

    def set(self, flag, value=None):
        self.opts[flag] = value


def organism_from_text(s, skip_clauses=()):
    """find an organism group / genus in a Sentence; returns dict or None"""
    for k, g in GROUPS.items():
        for (a, b, neg) in s.find(g["words"]):
            if neg or s.clause[a] in skip_clauses:
                continue
            return dict(group=k, label=g["label"], taxon=None, busco=g["busco"], organelles=g["organelles"], fallback=g["taxon"], evidence=s.text(a, b))
    return None


def organism_from_free_text(txt):
    """an answer like 'Phytophthora infestans', 'oomycete', 'fungus' -> dict"""
    s = Sentence(txt)
    org = organism_from_text(s)
    m = re.search(r"\b([A-Z][a-z]{3,})(?:\s+([a-z]{3,}))?\b", txt)
    genus = m.group(1) if m else None
    if not genus:
        m = re.search(r"\b([A-Za-z][a-z]{4,})\b", txt.strip())
        genus = m.group(1).capitalize() if m and m.group(1).capitalize() in GENUS2GROUP else None
    if genus and genus in GENUS2GROUP:
        g = GROUPS[GENUS2GROUP[genus]]
        o = dict(group=GENUS2GROUP[genus], label=g["label"], taxon=(m.group(0) if m and m.group(2) else genus), busco=g["busco"], organelles=g["organelles"],
                 fallback=g["taxon"], evidence=txt.strip())
        return o
    if org:
        if genus and genus.lower() not in ("the", "this"):
            org["taxon"] = genus if not (m and m.group(2)) else m.group(0)
        return org
    if genus:
        return dict(group=None, label=txt.strip(), taxon=txt.strip(), busco=None, organelles="unknown", fallback="", evidence=txt.strip())
    return None


def interpret(text, pkg, book):
    s = Sentence(text)
    p = Plan()
    p.sentence = s
    used = set()          # word positions that were understood

    def mark(a, b):
        for k in range(a, b + 1):
            used.add(k)

    # ---- real options typed in the sentence ---------------------------------------------------------------------------
    for flag, val in s.explicit:
        if flag == "-i":
            p.input = val
            p.u("input", val, "-i")
        elif flag == "-o":
            p.outdir = val
            p.u("output folder", val, "-o")
        else:
            if not pkg.options_ok(flag):
                p.unsupported.append((flag, "this option belongs to a module that %s does not contain" % pkg.prog))
                continue
            p.set(flag, val)
            p.u("option", flag + ((" " + val) if val else ""), "typed")

    # ---- what to do ----------------------------------------------------------------------------------------------------
    goal_words = [("assembly", "assembly"), ("taxonomy", "taxonomy (BLAST + MEGAN)"), ("tree", "trees"), ("clean", "clean reads"), ("basecall", "basecalling")]
    for g, label in goal_words:
        h = s.hit(g)
        if h:
            p.goals.append(g)
            p.u("goal", label, s.text(h[0], h[1]))
            mark(h[0], h[1])
    # 'duplex' / 'demultiplex' alone says nothing about analysis; basecalling is implied by pod5 input anyway

    # ---- input kind ---------------------------------------------------------------------------------------------------
    kinds = []
    for key, k in (("in_pod5", "pod5"), ("in_bam", "bam"), ("in_fastq", "fastq"), ("in_fasta", "fasta"), ("in_xml", "xml")):
        h = s.hit(key)
        if h:
            kinds.append((k, s.text(h[0], h[1]), h))
    if p.input is None:
        # the paths: roles from the words before them
        for ph in s.paths:
            idx = None
            for i, w in enumerate(s.words):
                if w == ph[0]:
                    idx = i
                    break
            if idx is None:
                continue
            before = []
            for w in reversed(s.words[max(0, idx - 4):idx]):
                if re.fullmatch(r"PATH\d+", w):
                    break
                before.insert(0, w)
            role = None
            if "out" in ph[3]:
                role = "out"
            elif any(w in ("output", "outdir", "out", "results", "into", "save", "write", "store") for w in before[-2:]):
                role = "out"
            elif any(w in ("taxdump", "taxdumps") for w in before):
                role = "taxdump"
            elif any(w in ("fastadir", "queries", "query") for w in before):
                role = "fastadir"
            elif any(w in ("nt", "database", "db", "nr", "databases") for w in before) and not any(w in ("input",) for w in before[-2:]):
                role = "blastdb"
            elif any(tmatch(w, "contamin*") or w in ("remove", "screen", "decontaminate") for w in before) and ph[2] in ("fasta", "dir"):
                role = "contam"
            elif any(w in ("mito", "mitochondrial", "mitochondria", "mitogenome") for w in before) and ph[2] in ("fasta", "dir"):
                role = "refmito"
            elif any(tmatch(w, "chlor*") or tmatch(w, "plastid*") for w in before) and ph[2] in ("fasta", "dir"):
                role = "refchlo"
            elif any(w in ("reference", "ref", "quast") for w in before) and ph[2] in ("fasta", "dir"):
                role = "quastref"
            else:
                role = "in"
            ph.append(role)
        for ph in s.paths:
            role = ph[4] if len(ph) > 4 else None
            if role == "in" and p.input is None:
                p.input = ph[1]
                p.u("input", ph[1], "path")
                if ph[2] != "dir":
                    kinds.insert(0, (ph[2], ph[1], None))
            elif role == "out" and p.outdir is None:
                p.outdir = ph[1]
                p.u("output folder", ph[1], "path")
            elif role == "taxdump":
                p.set("--taxdump", ph[1]); p.u("taxonomy dump", ph[1], "path")
            elif role == "blastdb":
                p.set("--blast-db", ph[1]); p.u("BLAST database", ph[1], "path")
            elif role == "contam":
                p.set("--contam-fasta", ph[1]); p.u("contaminant genomes", ph[1], "path")
            elif role == "refmito":
                p.set("--ref-mito", ph[1]); p.u("mitochondrial reference", ph[1], "path")
            elif role == "refchlo":
                p.set("--ref-chlo", ph[1]); p.u("chloroplast reference", ph[1], "path")
            elif role == "quastref":
                p.set("--reference", ph[1]); p.u("QUAST reference", ph[1], "path")
            elif role == "fastadir":
                p.set("--fasta-dir", ph[1]); p.u("FASTA folder", ph[1], "path")
            elif role == "in" and p.input is not None and ph[1] != p.input:
                p.notes.append("a second path in the sentence was not used: %s" % ph[1])
    else:
        for ph in s.paths:
            pass
    for _, ph in enumerate(s.paths):
        for i, w in enumerate(s.words):
            if w == ph[0]:
                used.add(i)
    if kinds:
        p.input_kind = kinds[0][0]
        p.u("input kind", kinds[0][0], kinds[0][1])
        if len(set(k for k, _, _ in kinds)) > 1:
            p.kind_conflict = [k for k, _, _ in kinds]
        else:
            p.kind_conflict = None
    else:
        p.kind_conflict = None

    # ---- kit, threads, model ------------------------------------------------------------------------------------------
    if s.kit:
        p.set("--kit", s.kit)
        p.u("kit", s.kit, "kit name")
    # numbers: fused ones carry their meaning; the others go to the nearest keyword
    num_len = num_q = num_thr = num_boot = None
    pcts = []
    leftover = []
    for n in s.numbers:
        idx, tag, val, ev = n
        if idx is not None:
            used.add(idx)
        if tag == "thr":
            num_thr = val
        elif tag == "boot":
            num_boot = val
        elif tag == "pct":
            pcts.append((idx, val, ev))
        elif tag == "q":
            num_q = val
            p.u("minimum quality", "Q%g" % val, ev)
        elif tag == "len":
            n[1] = "len"
    # unit-less numbers and fused lengths -> by the keyword they belong to (length / quality / threads / bootstrap)
    kinds_kw = {"len": LEN_WORDS, "q": Q_WORDS, "thr": THR_WORDS, "boot": BOOT_WORDS}
    MOD_FWD = {"minimum", "min", "minimal", "average", "avg", "mean", "median", "read", "reads", "mapping", "base", "per"}
    MOD_BWD = {"geq", "gt", "of", "at", "least", "minimum", "min", "average", "avg", "mean", "is", "equal", "to", "above", "over", "than", "greater",
               "higher", "bigger", "larger", "=", "a", "the", "be", "should", "must", "below", "under", "less", "lower", "shorter", "reads", "read", "score", "cutoff", "threshold", "value", "with", "using", "use", "set"}
    taken = {}
    cands = [n for n in s.numbers if n[1] in (None, "len") and n[0] is not None]
    for n in sorted(cands, key=lambda x: x[0]):
        idx, tag, val, ev = n
        near = s.words[max(0, idx - 3):idx + 1]
        removal = any(not neg and s.clause[a] == s.clause[idx] for (a, b, neg) in s.find(["remov*", "discard*", "exclud*", "drop*", "filter out", "throw out", "get rid", "eliminat*", "delet*", "cut off", "cutoff"]))
        hard_upper = [w for w in near if w in ("maximum", "max", "<=", "leq", "lt", "upto", "most")]
        soft_upper = [w for w in near if w in ("shorter", "below", "under", "less", "lower")]
        if hard_upper or (soft_upper and not removal):
            p.unsupported.append(("a maximum of %g" % val, "%s has no maximum read length / quality filter (only minimums: --min-len, --min-q)" % pkg.prog))
            continue
        if tag == "len":
            concept = "len"
        else:
            options = []
            cl = s.clause[idx]
            # forward: number [modifiers] keyword        ("2000 minimum length", "10 average quality")
            j = idx + 1
            while j < len(s.words) and j <= idx + 4 and s.clause[j] == cl:
                w = s.words[j]
                hit = [c for c, kws in kinds_kw.items() if any(tmatch(w, k) for k in kws)]
                if hit:
                    options.append((2 if j > idx + 1 else 1, 1, hit[0]))
                    break
                if w not in MOD_FWD:
                    break
                j += 1
            # backward: keyword [operators] number        ("length >= 2000", "quality of 10", "q 10")
            j = idx - 1
            while j >= 0 and j >= idx - 4 and s.clause[j] == cl:
                w = s.words[j]
                hit = [c for c, kws in kinds_kw.items() if any(tmatch(w, k) for k in kws)]
                if hit:
                    options.append((2 if j < idx - 1 else 1, 2, hit[0]))
                    break
                if w not in MOD_BWD:
                    break
                j -= 1
            concept = None
            for strength, pref, c in sorted(options, key=lambda o: (-o[0], -o[1])):
                if c in taken and taken[c] != val:
                    continue
                concept = c
                break
            if concept is None:
                leftover.append(n)
                continue
        taken[concept] = val
        if concept == "len":
            num_len = val
            p.u("minimum length", "%d bases" % val, ev)
        elif concept == "q":
            num_q = val
            p.u("minimum quality", "Q%g" % val, ev)
        elif concept == "thr":
            num_thr = val
        elif concept == "boot":
            num_boot = val
    if num_len is not None:
        p.set("--min-len", str(int(num_len)))
    if num_q is not None:
        p.set("--min-q", ("%g" % num_q))
    if num_thr is not None:
        p.set("-t", str(int(num_thr)))
        p.u("threads", int(num_thr), "")

    # ---- the flags ---------------------------------------------------------------------------------------------------
    flagmap = [("flat", "--flat"), ("pool", "--pool"), ("force", "--force"), ("dry_run", "--dry-run"), ("no_report", "--no-report"),
               ("meta", "--meta"), ("keep_intermediate", "--keep-intermediate"), ("include_unclassified", "--include-unclassified"),
               ("include_fail_skip", "--include-fail-skip"), ("skip_busco", "--skip-busco"), ("skip_quast", "--skip-quast"),
               ("skip_gfastats", "--skip-gfastats"), ("skip_inspector", "--skip-inspector"), ("blast_only", "--blast-only"),
               ("keep_contam", "--keep-contam-reads"), ("per_file", "--flye-per-file")]
    for concept, flag in flagmap:
        h = s.hit(concept)
        if h:
            mark(h[0], h[1])
            if pkg.options_ok(flag):
                p.set(flag)
                p.u("option", flag, s.text(h[0], h[1]))
            else:
                p.unsupported.append((flag, "%s has no module with this option" % pkg.prog))
    if s.hit("aligned_bases"):
        h = s.hit("aligned_bases")
        mark(h[0], h[1])
        if pkg.options_ok("--assign"):
            p.set("--assign", "alignedBases")
            p.u("MEGAN counts", "aligned bases", s.text(h[0], h[1]))
    if num_boot is not None and pkg.options_ok("--bootstrap"):
        p.set("--bootstrap", str(int(num_boot)))
        p.u("bootstrap replicates", int(num_boot), "")
    for key, name in (("model_sup", "sup"), ("model_hac", "hac"), ("model_fast", "fast")):
        h = s.hit(key)
        if h and pkg.options_ok("--model"):
            p.set("--model", name)
            p.u("basecalling model", name, s.text(h[0], h[1]))
            mark(h[0], h[1])
            break
    # tree methods
    meth = []
    for key, name in (("tree_fastme", "fastme"), ("tree_raxml", "raxml-ng"), ("tree_mrbayes", "mrbayes")):
        h = s.hit(key)
        if h:
            meth.append(name)
            mark(h[0], h[1])
    if meth and pkg.options_ok("--tree"):
        p.set("--tree", ",".join(meth))
        p.u("tree methods", ", ".join(meth), "")
    # BLAST subset
    for (idx, val, ev) in pcts:
        kind = None
        win = (max(0, idx - 4), idx + 4)
        for key, flag in (("random_sub", "--random-percent"), ("longest_sub", "--longest-percent"), ("bestq_sub", "--bestQ-percent")):
            for (a, b, neg) in s.find(CONCEPTS[key]):
                if not neg and win[0] <= a <= win[1]:
                    kind = flag
        if kind is None and idx is not None:
            # a percentage that belongs to the BLAST subset needs a kind - decided later (asked)
            p.pending_pct = val
            continue
        if kind and pkg.options_ok(kind):
            p.set(kind, ("%g" % val))
            p.u("reads blasted", "%s %g %%" % (kind[2:-8], val), ev)
    if s.hit("all_reads") and (pkg.can("mg")) and not any(f in p.opts for f in ("--random-percent", "--longest-percent", "--bestQ-percent")):
        h = s.hit("all_reads")
        p.all_reads = True
        p.u("reads blasted", "all reads", s.text(h[0], h[1]))
    # metagenome with an assembly implies the assembly goal
    # ---- organelles -------------------------------------------------------------------------------------------------
    h = s.hit("organelle")
    p.organelles = bool(h) and not s.negated("organelle")
    if h and not s.negated("organelle"):
        mark(h[0], h[1])
        p.u("organelles", "assemble first, separately", s.text(h[0], h[1]))
        if "assembly" not in p.goals:
            p.goals.append("assembly")
    elif s.negated("organelle"):
        p.u("organelles", "not wanted", "")

    # ---- contamination -------------------------------------------------------------------------------------------------
    cue_clauses = set()
    for (a, b, neg) in s.find(CONCEPTS["contam_cue"]):
        if not neg:
            cue_clauses.add(s.clause[a])
    # a list of taxa that the clause splitting cut at "and" / ",":  "remove human and bacterial and fungal reads"
    taxa_idx = set()
    for words, name in CONTAM_TAXA:
        for (a, b, neg) in s.find(words):
            if not neg:
                taxa_idx.update(range(a, b + 1))
    filler = {"reads", "read", "sequences", "sequence", "and", "or", "also", "all", "the", "any", "of", "plus", "as", "well", "too"}
    for c in sorted(cue_clauses):
        nxt = c + 1
        while True:
            idx = [i for i in range(len(s.words)) if s.clause[i] == nxt]
            core = [i for i in idx if s.words[i] not in filler]
            if idx and core and all(i in taxa_idx for i in core):
                cue_clauses.add(nxt)
                nxt += 1
            else:
                break
    # 'contamination' in one clause and 'bacterial reads can be taken out' in the next belong together
    contam_neg = s.negated("contam_cue")
    taxa = []
    for words, name in CONTAM_TAXA:
        for (a, b, neg) in s.find(words):
            if neg:
                continue
            c = s.clause[a]
            if c in cue_clauses or (c - 1 in cue_clauses and False):
                if name not in taxa:
                    taxa.append(name)
                    p.u("contamination", "remove %s" % name, s.text(a, b))
                    mark(a, b)
    # 'taxid 9606' / 'taxon 9606'
    for i, w in enumerate(s.words):
        if w in ("taxid", "taxon", "taxids", "taxa") and i + 1 < len(s.words) and re.fullmatch(r"\d{2,8}", s.words[i + 1]) and s.clause[i] in cue_clauses:
            if s.words[i + 1] not in taxa:
                taxa.append(s.words[i + 1]); p.u("contamination", "remove taxid %s" % s.words[i + 1], "")
    for (a, b, neg) in s.find(CONCEPTS["contam_cue"]):
        if not neg:
            mark(a, b)
    contam_word = any(not neg for (_, _, neg) in s.find(["contamin*", "decontam*"]))
    p.contam_cue = (contam_word and not contam_neg) or bool(taxa)
    p.contam_taxa = taxa
    # which clauses are 'contamination clauses': taxa words in them must not be taken as the organism
    p.contam_clauses = cue_clauses

    p.no_taxdump = any(neg for (_, _, neg) in s.find(["taxdump", "taxonomy dump"])) and "--taxdump" not in p.opts
    # ---- organism --------------------------------------------------------------------------------------------------
    # first an explicit Latin name written in the sentence (Phytophthora infestans)
    org = None
    for m in re.finditer(r"\b([A-Z][a-z]{3,})\s+([a-z]{3,})\b", text):
        if m.group(1) in GENUS2GROUP:
            g = GROUPS[GENUS2GROUP[m.group(1)]]
            org = dict(group=GENUS2GROUP[m.group(1)], label=g["label"], taxon=m.group(0), busco=g["busco"], organelles=g["organelles"], fallback=g["taxon"], evidence=m.group(0))
            break
    if org is None:
        for m in re.finditer(r"\b([A-Z][a-z]{4,})\b", text):
            if m.group(1) in GENUS2GROUP:
                g = GROUPS[GENUS2GROUP[m.group(1)]]
                org = dict(group=GENUS2GROUP[m.group(1)], label=g["label"], taxon=m.group(1), busco=g["busco"], organelles=g["organelles"], fallback=g["taxon"], evidence=m.group(1))
                break
    if org is None:
        org = organism_from_text(s, skip_clauses=cue_clauses)
    if org:
        p.organism = org
        p.u("organism", org["label"] + ((" (%s)" % org["taxon"]) if org.get("taxon") else ""), org.get("evidence", ""))

    # ---- the taught phrases -----------------------------------------------------------------------------------------
    p.taught = []
    for phrase, means in book:
        pw = phrase.split()
        cw = [s.words[i] for i in s.core]
        hit = any(all(cw[st + k] == pw[k] for k in range(len(pw))) for st in range(0, len(cw) - len(pw) + 1)) if pw else False
        if not hit:
            continue
        if means.startswith("concept:"):
            continue          # concept synonyms were merged into CONCEPTS before interpreting
        err = validate_means(means, pkg)
        if err:
            p.notes.append("the taught phrase '%s' was skipped: %s" % (phrase, err))
            continue
        toks = shlex.split(means)
        i = 0
        while i < len(toks):
            f = ALIAS.get(toks[i], toks[i])
            if OPT[f][1] == 1:
                p.set(f, toks[i + 1]); i += 2
            else:
                p.set(f); i += 1
        p.u("taught", "'%s' = %s" % (phrase, means), "phrasebook")
        # mark the words
        for k, w in enumerate(s.words):
            if w in pw:
                used.add(k)

    # ---- words that were not used ------------------------------------------------------------------------------------
    unknown = []
    for i, w in enumerate(s.words):
        if i in used or w in STOP_REPORT or w in NEGATORS:
            continue
        if re.fullmatch(r"NUM\d+|PATH\d+|\d+(\.\d+)?|geq|leq|gt|lt|kitname", w):
            continue
        if len(w) < 4:
            continue
        if any(tmatch(w, x) for x in LEN_WORDS + Q_WORDS + THR_WORDS + BOOT_WORDS):
            continue
        if w in ("minimum", "average", "mean", "maximum", "least", "most", "reads", "organism", "species", "might", "bacterial"):
            continue
        # words that are part of any lexicon phrase are known words
        if any(tmatch(w, tw) for ph in sum(CONCEPTS.values(), []) for tw in ph.split()):
            continue
        if any(tmatch(w, x) for g in GROUPS.values() for x in g["words"]):
            continue
        unknown.append(w)
    p.unknown = unknown
    p.leftover_numbers = [n[3] for n in leftover]
    return p


# =====================================================================================================================
#  8. from the plan to commands
# =====================================================================================================================
def kit_check(v):
    return "" if re.fullmatch(r"[A-Za-z]{2,4}-[A-Za-z0-9-]+", v) else "a kit name looks like SQK-NBD114-24 or SQK-LSK114"


def num_check(v):
    return "" if re.fullmatch(r"\d+(\.\d+)?", v) else "a number is needed"


def build(p, pkg, asker, quiet=False):
    """fills in everything that is missing (by asking) and returns the list of commands, each a list of (flag, value)"""
    prog = pkg.prog
    # ---- what is the goal? ---------------------------------------------------------------------------------------------
    goals = list(p.goals)
    if not goals and p.input_kind in (None, "pod5", "bam", "fastq", "fasta", "xml"):
        mods = pkg.mods
        choices = []
        if "cl" in mods: choices.append("clean reads")
        if "mg" in mods: choices.append("taxonomy (BLAST + MEGAN)")
        if "tr" in mods: choices.append("trees")
        if "ge" in mods: choices.append("assembly")
        a = asker.ask("goal", "What should be done with the data?  (%s)" % ", ".join(choices), "e.g. assembly")
        if a:
            s2 = Sentence(a)
            for g in ("assembly", "taxonomy", "tree", "clean", "basecall"):
                if s2.hit(g):
                    goals.append(g)
            if not goals:
                die("I did not understand the answer '%s' (choose from: %s)" % (a, ", ".join(choices)), 2)
            p.u("goal", ", ".join(goals), "answer")
    # ---- input kind -------------------------------------------------------------------------------------------------
    kind = p.input_kind
    if kind is None and "basecall" in goals:
        kind = "pod5"
        p.u("input kind", "pod5", "basecalling needs pod5 data")
    if kind is None and p.input:
        base = os.path.basename(p.input.rstrip("/")).lower()
        for k in ("pod5", "fastq", "fasta", "bam", "xml"):
            if k in base or (k == "fastq" and base in ("fq", "reads_fq")):
                kind = k
                p.u("input kind", k, "folder name " + os.path.basename(p.input.rstrip("/")))
                break
    if kind is None and p.input and os.path.isdir(p.input):
        kind = sniff_dir(p.input)
        if kind:
            p.u("input kind", kind, "files found in " + p.input)
    if getattr(p, "kind_conflict", None) and len(set(p.kind_conflict)) > 1:
        a = asker.ask("input_kind", "The sentence names several kinds of input (%s). Which one is the INPUT?  (pod5 / bam / fastq / fasta / xml)" % ", ".join(sorted(set(p.kind_conflict))),
                      check=lambda v: "" if v.lower() in ("pod5", "bam", "fastq", "fasta", "xml") else "pod5, bam, fastq, fasta or xml")
        if a:
            kind = a.lower()
    if kind is None:
        a = asker.ask("input_kind", "What kind of data is the input?  (pod5 / bam / fastq / fasta / xml)",
                      check=lambda v: "" if v.lower() in ("pod5", "bam", "fastq", "fasta", "xml") else "pod5, bam, fastq, fasta or xml")
        if a:
            kind = a.lower()
    if kind is None and asker.open:
        return None
    # ---- the chain of modules -------------------------------------------------------------------------------------------
    clean_wanted = ("clean" in goals) or ("--min-len" in p.opts) or ("--min-q" in p.opts)
    chain = []
    if kind == "pod5":
        chain = ["bc", "cl"]
    elif kind == "bam":
        chain = ["cl"]
    elif kind == "fastq":
        chain = ["cl"] if clean_wanted else []
    elif kind == "fasta":
        if clean_wanted:
            die("reads in FASTA format cannot be filtered by quality/length here: cleanreads needs BAM or FASTQ.\n"
                "  Remove the filter from the sentence, or start from the FASTQ files.", 3)
        chain = []
    elif kind == "xml":
        chain = []
    if kind == "xml":
        goals = ["taxonomy"]
    for g, m in (("taxonomy", "mg"), ("tree", "tr"), ("assembly", "ge")):
        if g in goals and m not in chain:
            chain.append(m)
    if not goals and kind in ("pod5", "bam") and not chain:
        chain = ["bc", "cl"] if kind == "pod5" else ["cl"]
    if "basecall" in goals and kind not in ("pod5", None):
        p.notes.append("basecalling needs pod5 data; the input is %s, so basecalling is not part of the commands" % kind)
    # modules the package does not have
    missing = [m for m in chain if not pkg.can(m)]
    if missing:
        names = ", ".join(MODNAME[m] for m in missing)
        a = asker.ask("unsupported", "%s has no %s module. Continue with the rest? (yes / no)" % (prog, names),
                      "%s contains all modules: https://github.com/ONT-sequence-analyses/%s" % (MAIN_PKG, MAIN_PKG),
                      check=lambda v: "" if v.lower() in ("yes", "no", "y", "n") else "yes or no")
        if a is None:
            return None
        if a.lower() in ("no", "n"):
            die("stopped: %s cannot do: %s. Use %s (all modules): https://github.com/ONT-sequence-analyses" % (prog, names, MAIN_PKG), 3)
        chain = [m for m in chain if pkg.can(m)]
        p.unsupported.append((names, "%s does not contain it - left out" % prog))
    if not chain:
        die("nothing to do: after reading the sentence no module is left.", 3)

    # ---- contamination: which taxa / genomes ---------------------------------------------------------------------------
    taxa = list(p.contam_taxa)
    if p.contam_cue and "ge" in chain and "--contam-taxa" not in p.opts and "--contam-fasta" not in p.opts:
        if taxa and "?host" in taxa:
            taxa.remove("?host")
            a = asker.ask("contam_host", "Which organism is the host whose reads should be removed?  (name or NCBI TaxID, e.g. 'Homo sapiens' or 9606)")
            if a:
                taxa.append(a)
        if not taxa:
            a = asker.ask("contam_what", "What is the contamination?  (taxa to remove, e.g. 'Bacteria, Homo sapiens' - or the path of a FASTA file of contaminant genomes)")
            if a:
                if re.search(r"\.(fa|fasta|fna)(\.gz)?$", a, re.I):
                    p.set("--contam-fasta", a)
                else:
                    s2 = Sentence("remove " + a)
                    for words, name in CONTAM_TAXA:
                        if s2.find(words) and name not in taxa and name != "?host":
                            taxa.append(name)
                    for tk in re.split(r"[,;]\s*", a):
                        tk = tk.strip()
                        if tk and not any(w for w, n in CONTAM_TAXA if Sentence(tk).find(w)) and tk not in taxa:
                            taxa.append(tk)
        if taxa:
            p.set("--contam-taxa", ",".join(taxa))
    elif p.contam_cue and "ge" not in chain and (taxa or p.contam_cue):
        if "ge" not in chain:
            p.notes.append("contamination removal is part of the assembly step (GENOMise); the sentence has no assembly, so no contamination option was added")
    # ---- organelles -----------------------------------------------------------------------------------------------------
    if p.organelles and "ge" in chain:
        p.set("--assemble-organelles")
        org = p.organism
        have_ref = any(f in p.opts for f in ("--organelle-taxon", "--ref-mito", "--ref-chlo"))
        if not have_ref:
            if org is None:
                a = asker.ask("organism", "What is the organism?  (decides the organelle references and the BUSCO lineage - a group such as 'oomycete', or a name such as 'Phytophthora infestans')")
                if a:
                    org = organism_from_free_text(a)
                    if org is None:
                        die("I could not read '%s' as an organism - give a genus/species name or a group (oomycete, fungus, plant, insect, ...)" % a, 2)
                    p.organism = org
                    p.u("organism", org["label"] + ((" (%s)" % org["taxon"]) if org.get("taxon") else ""), "answer")
            if org is not None:
                if org["group"] in ("bacterium", "archaeon"):
                    p.opts.pop("--assemble-organelles", None)
                    p.notes.append("%s have no mitochondria or plastids - --assemble-organelles was left out" % org["label"] + "s")
                elif not org.get("taxon"):
                    a = asker.ask("organelle_taxon", "Which genus or species of %s? (NCBI name or TaxID - decides which organelle references are downloaded)" % org["label"],
                                  "Enter = use the whole group '%s' (few close references)" % org["fallback"], default=org["fallback"])
                    if a:
                        org["taxon"] = a
                        if a == org["fallback"]:
                            p.notes.append("the whole group '%s' is used for the organelle references: a genus gives closer references" % a)
                if org.get("taxon"):
                    p.set("--organelle-taxon", org["taxon"])
    elif p.organelles and "ge" not in chain:
        p.notes.append("organelle assembly is part of GENOMise; %s has no assembly step, so it was left out" % prog)
    # BUSCO lineage from the organism
    if "ge" in chain and p.organism and p.organism.get("busco") and "--busco-lineage" not in p.opts and "--skip-busco" not in p.opts:
        p.set("--busco-lineage", p.organism["busco"])
        p.notes.append("BUSCO lineage %s was chosen from the organism (%s). Check the name with 'busco --list-datasets' for your BUSCO version, "
                       "or delete the option to let BUSCO choose (auto-lineage)." % (p.organism["busco"], p.organism["label"]))
    # ---- the BLAST database --------------------------------------------------------------------------------------------------
    need_db = ("mg" in chain or "tr" in chain) or ("--contam-taxa" in p.opts)
    if kind == "xml" and "mg" in chain:
        need_db = True
    if need_db and "--blast-db" not in p.opts:
        why = "needed to find the %s" % ("contaminant reads" if "--contam-taxa" in p.opts and not ("mg" in chain or "tr" in chain) else
                                         ("TaxIDs of the BLAST hits in the XML files" if kind == "xml" else "taxa"))
        a = asker.ask("blast_db", "Where is the BLAST database (e.g. /db/nt)?  (%s)" % why)
        if a:
            p.set("--blast-db", a)
    if "--contam-taxa" in p.opts and "--taxdump" not in p.opts:
        if getattr(p, "no_taxdump", False):
            a = ""
        else:
            a = asker.ask("taxdump", "Folder of the NCBI taxonomy dump (taxdump) for an OFFLINE taxonomy?  (Enter = none: the taxonomy is then asked from NCBI online)", optional=True, blocking=False)
        if a:
            p.set("--taxdump", a)
        else:
            p.notes.append("no --taxdump: the taxonomy of the contaminant taxa is asked from NCBI online (needs internet). For an offline run add  --taxdump /path/to/taxdump")
    # ---- percentages without a kind / all reads --------------------------------------------------------------------------
    if hasattr(p, "pending_pct") and ("mg" in chain or "tr" in chain) and not any(f in p.opts for f in ("--random-percent", "--longest-percent", "--bestQ-percent")):
        a = asker.ask("subset_kind", "%g %% of the reads should be blasted - which ones?  (random / longest / best quality)" % p.pending_pct,
                      check=lambda v: "" if re.search(r"rand|long|best|qual", v, re.I) else "random, longest or best quality")
        if a:
            fl = "--random-percent" if re.search(r"rand", a, re.I) else ("--longest-percent" if re.search(r"long", a, re.I) else "--bestQ-percent")
            p.set(fl, "%g" % p.pending_pct)
    if getattr(p, "all_reads", False) and "mg" in chain and not any(f in p.opts for f in ("--random-percent", "--longest-percent", "--bestQ-percent")):
        p.set("--random-percent", "100")
    if "--blast-only" in p.opts and "mg" not in chain:
        p.opts.pop("--blast-only")
    # ---- kit ---------------------------------------------------------------------------------------------------------------
    if any(m in chain for m in ("bc", "cl")) and "--kit" not in p.opts:
        why = "needed to trim adapters / barcodes" if chain[0] == "cl" else "needed for the basecalling and the barcode demultiplexing"
        a = asker.ask("kit", "Which sequencing kit was used?  (e.g. SQK-NBD114-24, SQK-LSK114; %s)" % why, check=kit_check)
        if a:
            p.set("--kit", a.upper())
    # ---- XML input needs the FASTA folder ------------------------------------------------------------------------------------------
    if kind == "xml" and "--fasta-dir" not in p.opts:
        a = asker.ask("fasta_dir", "Folder with the query FASTA files that belong to the BLAST XML files (--fasta-dir)?")
        if a:
            p.set("--fasta-dir", a)
    # ---- input and output ----------------------------------------------------------------------------------------------------------
    if p.input is None:
        what = {"pod5": "the pod5 folder", "bam": "the duplex BAM file or folder", "fastq": "the FASTQ file or folder", "fasta": "the FASTA file or folder", "xml": "the BLAST XML file or folder"}.get(kind, "the input file or folder")
        a = asker.ask("input", "Path of %s?" % what)
        if a:
            p.input = a
    if p.outdir is None:
        deflt = "GENOMise_out" if chain == ["ge"] else None
        a = asker.ask("outdir", "Name of the output folder?" + ("  (Enter = %s)" % deflt if deflt else ""), default=deflt)
        if a:
            p.outdir = a
    if asker.open:
        return None
    return plan_commands(p, pkg, chain, kind)


def sniff_dir(path):
    """kind of data in a folder: look at the first files (up to 3 levels)"""
    seen = {}
    n = 0
    for root, dirs, files in os.walk(path):
        depth = root[len(path):].count(os.sep)
        if depth > 3:
            dirs[:] = []
            continue
        for f in files:
            fl = f.lower()
            k = None
            if fl.endswith(".pod5"): k = "pod5"
            elif fl.endswith(".bam"): k = "bam"
            elif re.search(r"\.(fastq|fq)(\.gz)?$", fl): k = "fastq"
            elif re.search(r"\.(fasta|fa|fna)(\.gz)?$", fl): k = "fasta"
            elif fl.endswith(".xml") or fl.endswith(".xml.gz"): k = "xml"
            if k:
                seen[k] = seen.get(k, 0) + 1
            n += 1
            if n > 400:
                break
        if n > 400:
            break
    for k in ("pod5", "bam", "fastq", "fasta", "xml"):
        if k in seen:
            return k
    return None


def plan_commands(p, pkg, chain, kind):
    """split the module chain into commands: the longest known workflows first, then single modules"""
    cmds = []
    rest = list(chain)
    wfs = sorted(pkg.workflows.items(), key=lambda kv: -len(kv[1]))
    while rest:
        took = None
        for nm, ch in wfs:
            if len(ch) <= len(rest) and rest[:len(ch)] == ch:
                took = (nm, ch)
                break
        if took is None:
            m = rest[0]
            took = (MODNAME[m], [m])
        cmds.append(took)
        rest = rest[len(took[1]):]
    result = []
    for ci, (name, mods) in enumerate(cmds):
        opts = []
        if ci == 0 and p.input:
            opts.append(("-i", p.input))
        opts.append(("-o", p.outdir))
        for flag, val in p.opts.items():
            o = OPT.get(flag)
            if not o or flag in ("-i", "-o"):
                continue
            ok = any(m in mods for m in o[2])
            if flag == "--blast-db":
                ok = ("mg" in mods or "tr" in mods) or ("ge" in mods and "--contam-taxa" in p.opts)
            if flag in ("--blast-threads",):
                ok = ("mg" in mods or "tr" in mods) or ("ge" in mods and "--contam-taxa" in p.opts)
            if flag == "--flat" and mods[0] == "bc":
                p.notes.append("--flat was left out of '%s': it is not available when the run starts with basecalling (every pod5 folder is analysed on its own)" % name)
                ok = False
            if flag == "--taxdump":
                ok = "ge" in mods and "--contam-taxa" in p.opts
            if flag == "--fasta-dir":
                ok = "mg" in mods and ci == 0
            if ok:
                opts.append((flag, val))
        opts.sort(key=lambda fv: ORDER.get(fv[0], 99))
        result.append((name, opts))
    return result


# =====================================================================================================================
#  9. output
# =====================================================================================================================
def render(prog, name, opts, width=96):
    parts = [[prog, name]]
    for flag, val in opts:
        parts.append([flag] if val is None else [flag, shlex.quote(str(val))])
    lines, cur = [], ""
    for grp in parts:
        piece = " ".join(grp)
        if cur and len(cur) + 1 + len(piece) > width:
            lines.append(cur)
            cur = piece
        else:
            cur = (cur + " " + piece) if cur else piece
    lines.append(cur)
    return (" \\\n      ".join(lines))


def explain(flag, val):
    o = OPT.get(flag)
    if not o:
        return ""
    t = o[3].replace("{v}", str(val)) if "{v}" in o[3] else o[3]
    return t


def usage(prog, home=None):
    mods = Package(home, prog).mods if home else list(ALL)
    ex = []
    if "ge" in mods:
        ex.append("fastq input, reads >= 2000 len >= 10q, bacterial remove and assembled organnel, then genome, organism is a oomycete")
    if "mg" in mods:
        ex.append("pod5 folder /data/run7/pod5, kit SQK-NBD114-24, which species are in my sample")
    if "tr" in mods:
        ex.append("make a phylogenetic tree with fastme and raxml from /data/reads.fasta, 10 percent random reads")
    if not ex:
        ex.append("pod5 folder /data/run7/pod5, kit SQK-NBD114-24, make clean duplex reads, at least 2 kb and q18")
    examples = "\n".join('  %s MakeSyntax "%s"' % (prog, e) for e in ex)
    print("""%(p)s MakeSyntax - write the complete command line(s) from a sentence

USAGE
  %(p)s MakeSyntax "what you want to do" [options]

EXAMPLES
%(ex)s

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

Phrasebook: %(mine)s  (yours)   and  config/makesyntax_phrases.tsv in the package (shared with the lab).
Words it did not use are listed, and written to makesyntax_unrecognised.log next to your phrasebook - teach them with --teach.""" % dict(p=prog, ex=examples, mine=phrasebook_paths(os.environ.get("ONTANALYZER_HOME", "."))[0]))


def main(argv):
    args = list(argv)
    home = os.environ.get("ONTANALYZER_HOME", "")
    prog = MAIN_PKG
    while args and args[0] in ("--home", "--prog"):
        if args[0] == "--home":
            home = args[1]
        else:
            prog = args[1]
        args = args[2:]
    if args and args[0] == "--":
        args = args[1:]
    PROG_DIR[0] = prog
    sentence = None
    answers, quiet, save, verify = {}, False, None, False
    force_ask = no_ask = False
    teach = means = forget = None
    show_book = False
    i = 0
    while i < len(args):
        a = args[i]
        if a in ("-h", "--help", "help"):
            usage(prog, home); return 0
        elif a == "--answer":
            if i + 1 >= len(args) or "=" not in args[i + 1]:
                die("--answer needs KEY=VALUE", 2)
            k, v = args[i + 1].split("=", 1)
            answers[k.strip()] = v; i += 2
        elif a == "--ask": force_ask = True; i += 1
        elif a == "--no-ask": no_ask = True; i += 1
        elif a == "--quiet": quiet = True; i += 1
        elif a == "--verify": verify = True; i += 1
        elif a == "--save":
            save = args[i + 1] if i + 1 < len(args) else die("--save needs a file name", 2); i += 2
        elif a == "--teach":
            teach = args[i + 1] if i + 1 < len(args) else die("--teach needs a phrase", 2); i += 2
        elif a == "--means":
            means = args[i + 1] if i + 1 < len(args) else die("--means needs a meaning", 2); i += 2
        elif a == "--forget":
            forget = args[i + 1] if i + 1 < len(args) else die("--forget needs a phrase", 2); i += 2
        elif a == "--phrasebook": show_book = True; i += 1
        elif a.startswith("--") and sentence is None and a.split("=")[0] not in OPT and ALIAS.get(a) is None:
            die("unknown option %s for MakeSyntax (see: %s MakeSyntax --help)" % (a, prog), 2)
        else:
            sentence = a if sentence is None else sentence + " " + a
            i += 1
    if not home or not os.path.isdir(home):
        die("package folder not found (ONTANALYZER_HOME)", 3)
    pkg = Package(home, prog)
    mine, shared = phrasebook_paths(home)

    # ---- the phrasebook commands ---------------------------------------------------------------------------------------
    if teach is not None:
        if means is None:
            die("--teach \"PHRASE\" needs --means \"WHAT\" (options of this package, or concept:NAME)", 2)
        err = validate_means(means, pkg)
        if err:
            die("cannot teach this: " + err, 3)
        ph = " ".join(re.findall(r"[a-z0-9'_.+-]+", teach.lower()))
        if not ph:
            die("the phrase is empty", 2)
        book = [(a, b) for a, b in read_phrasebook(mine) if a != ph]
        book.append((ph, means))
        os.makedirs(os.path.dirname(mine), exist_ok=True)
        with open(mine, "w", encoding="utf-8") as f:
            f.write("# MakeSyntax phrasebook: phrase <TAB> meaning (options, or concept:NAME)\n")
            for a, b in book:
                f.write("%s\t%s\n" % (a, b))
        print("learned: '%s' = %s   (%s)" % (ph, means, mine))
        return 0
    if forget is not None:
        ph = " ".join(re.findall(r"[a-z0-9'_.+-]+", forget.lower()))
        book = read_phrasebook(mine)
        new = [(a, b) for a, b in book if a != ph]
        if len(new) == len(book):
            die("'%s' is not in your phrasebook (%s)" % (ph, mine), 2)
        with open(mine, "w", encoding="utf-8") as f:
            f.write("# MakeSyntax phrasebook: phrase <TAB> meaning (options, or concept:NAME)\n")
            for a, b in new:
                f.write("%s\t%s\n" % (a, b))
        print("forgotten: '%s'" % ph)
        return 0
    if show_book:
        for label, path in (("yours", mine), ("shared", shared)):
            rows = read_phrasebook(path)
            print("%s (%s): %s" % (label, path, "%d phrase(s)" % len(rows) if rows else "empty"))
            for a, b in rows:
                print("  '%s' = %s" % (a, b))
        print("concepts that can be taught as synonyms (--means concept:NAME): " + ", ".join(sorted(CONCEPTS)))
        return 0
    if not sentence or not sentence.strip():
        usage(prog, home)
        return 2

    # taught synonyms of concepts are merged into the vocabulary
    book = read_phrasebook(shared) + read_phrasebook(mine)
    for ph, mn in book:
        if mn.startswith("concept:") and mn[8:].strip() in CONCEPTS and ph not in CONCEPTS[mn[8:].strip()]:
            CONCEPTS[mn[8:].strip()].append(ph)

    p = interpret(sentence, pkg, book)
    interactive = (force_ask or (sys.stdin.isatty() and sys.stdout.isatty())) and not no_ask
    asker = Asker(answers, interactive)
    if not p.understood and not p.goals and not p.opts and p.input is None:
        log_unrecognised(mine, sentence, p.unknown)
        print("MakeSyntax: I did not understand this sentence - no known word for an analysis, an input or an option.", file=sys.stderr)
        if p.unknown:
            print("  words I could not use: %s" % ", ".join(p.unknown), file=sys.stderr)
        print("  Try e.g.: %s MakeSyntax \"fastq reads, assembly, reads >= 2000 long\"      (or teach me: --teach \"phrase\" --means \"--option value\")" % prog, file=sys.stderr)
        return 3

    cmds = build(p, pkg, asker, quiet)
    if not quiet:
        show_understood(p)
    if cmds is None:
        # open questions (non-interactive) -> print and exit 2
        print()
        print("I need %d more answer(s) before I can give you a complete command:" % len(asker.open))
        for n, (k, q, h) in enumerate(asker.open, 1):
            print(" %d. %s" % (n, q) + (("\n      " + h) if h else ""))
        print()
        hint = " ".join("--answer %s=<...>" % k for k, _, _ in asker.open)
        print("Rerun with the answers, e.g.:\n  %s MakeSyntax %s %s" % (prog, shlex.quote(sentence), hint))
        print("(or run it in a terminal without --no-ask: it then asks the questions one by one)")
        log_unrecognised(mine, sentence, p.unknown)
        return 2

    # ---- the result --------------------------------------------------------------------------------------------------------
    out_lines = []
    for name, opts in cmds:
        out_lines.append(render(prog, name, opts))
    if quiet:
        print("\n".join(out_lines))
    else:
        print()
        if len(cmds) == 1:
            print("Run this command:")
        else:
            print("Run these %d commands one after the other (same output folder):" % len(cmds))
        print()
        for l in out_lines:
            print("  " + l.replace("\n", "\n  "))
            print()
        # explanations
        shown = set()
        print("What the options do:")
        for name, opts in cmds:
            for flag, val in opts:
                if flag in shown or flag in ("-i", "-o"):
                    continue
                shown.add(flag)
                print("  %-34s %s" % (flag + ((" " + str(val)) if val is not None and len(str(val)) < 40 else ""), explain(flag, val)))
        if len(cmds) > 1:
            print()
            print("Why %d commands: no workflow of %s covers all these steps. The later commands have no -i: each takes the output of the earlier one" % (len(cmds), prog))
            print("from the same output folder.")
        for n in p.notes:
            print("Note: " + n)
        for what, why in p.unsupported:
            print("Not included: %s - %s" % (what, why))
        if p.unknown:
            print("Words not used: %s   (if one of them mattered: %s MakeSyntax --teach \"word\" --means \"--option value\")" % (", ".join(p.unknown), prog))
        if getattr(p, "leftover_numbers", None):
            print("Numbers not used (no keyword nearby): %s" % ", ".join(p.leftover_numbers))
        first = cmds[0][0]
        print()
        print("Before running: '%s check <module>' tests that the needed programs are installed (%s); add --dry-run to any command to see the plan first." % (
            prog, "; ".join("%s check %s" % (prog, n) for n, _ in cmds)))
    log_unrecognised(mine, sentence, p.unknown)

    if save:
        with open(save, "w") as f:
            f.write("#!/usr/bin/env bash\nset -euo pipefail\n# written by %s MakeSyntax\n# sentence: %s\n" % (prog, sentence.replace("\n", " ")))
            for l in out_lines:
                f.write(l + "\n")
        os.chmod(save, 0o755)
        print("written to %s" % save)
    if verify:
        bad = 0
        import tempfile
        tmpin = tempfile.mkdtemp(prefix="makesyntax_")
        with open(os.path.join(tmpin, "x.fastq"), "w") as fh:
            fh.write("@r\nACGT\n+\nIIII\n")
        for ci, (name, opts) in enumerate(cmds):
            o2 = list(opts)
            if ci > 0 and not any(f == "-i" for f, _ in o2):
                o2.insert(0, ("-i", tmpin))      # a dry run has no output of the earlier command yet: a dummy input will do for the syntax check
            # the dry run makes the output folder: it is a temporary one, so nothing is left behind in your folders
            o2 = [(f, os.path.join(tmpin, "out") if f in ("-o", "--outdir") else v) for f, v in o2]
            argv2 = [os.path.join(home, "bin", prog), name] + [x for fv in o2 for x in ((fv[0],) if fv[1] is None else (fv[0], str(fv[1])))] + ["--dry-run"]
            r = subprocess.run(argv2, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True, cwd=tmpin)
            if r.returncode == 0:
                print("verify: %s - accepted (dry run)" % name)
            else:
                bad += 1
                print("verify: %s - REJECTED:" % name)
                print("    " + "\n    ".join(r.stdout.strip().splitlines()[-4:]))
        try:
            import shutil
            shutil.rmtree(tmpin)
        except Exception:
            pass
        if bad:
            return 4
    return 0


def log_unrecognised(book_path, sentence, unknown):
    if not unknown:
        return
    try:
        d = os.path.dirname(book_path)
        os.makedirs(d, exist_ok=True)
        with open(os.path.join(d, "makesyntax_unrecognised.log"), "a", encoding="utf-8") as f:
            f.write("%s\t%s\n" % (",".join(unknown), sentence.replace("\n", " ")))
    except Exception:
        pass


def show_understood(p):
    print("I understood:")
    if not p.understood:
        print("  (nothing)")
    seen = set()
    for label, value, ev in p.understood:
        key = (label, str(value))
        if key in seen:
            continue
        seen.add(key)
        print("  %-24s %s%s" % (label + " ", value, ("   (\"%s\")" % ev) if ev and ev not in ("path", "answer", "typed", "") else ""))


if __name__ == "__main__":
    try:
        sys.exit(main(sys.argv[1:]))
    except KeyboardInterrupt:
        print("\nstopped.", file=sys.stderr)
        sys.exit(130)
