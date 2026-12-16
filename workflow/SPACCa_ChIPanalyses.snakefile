#########################################
## SPACCa: Snakefile for ChIP analyses ##
#########################################

import os
#conda_prefix = str(os.environ["CONDA_PREFIX"])

import sys
#sys.path.insert(1, conda_prefix+"/lib/python"+str(sys.version_info[0])+"."+str(sys.version_info[1])+"/site-packages")

from typing import List
import pathlib
import re
import numpy
import pandas as pd
import math
from itertools import combinations
import yaml


# Define general variables
### Genome annotations: from 'genomic_annotations' (this config file) or from the entry 'genome_id' of a genomes file ('genomes_file')
def genome_setting_error(message):
    sys.stdout.write("\033[1;31m\n!!! " + message + " !!!\n\n\033[0m")
    sys.stdout.flush()
    sys.exit(1)

def genome_config_string(value):
    # empty config values (e.g. 'genome_id:' with nothing after it) are read as None
    return "" if value is None else str(value).strip()

def genome_expand_path(path, base_dir = None):
    # '~' and $VARIABLES are expanded; relative paths of a genomes file are read from its folder (base_dir)
    path = os.path.expandvars(os.path.expanduser(genome_config_string(path)))
    if (path != "") and (base_dir is not None) and (not os.path.isabs(path)):
        path = os.path.normpath(os.path.join(base_dir, path))
    return path

def genome_chromosome_list(value):
    # space-separated string or yaml list -> space-separated string ("" = no chromosome)
    if value is None:
        return ""
    if isinstance(value, (list, tuple)):
        return " ".join([str(i).strip() for i in value if str(i).strip() != ""])
    return " ".join(str(value).split())

def genome_effective_size(value, source):
    try:
        size = float(genome_config_string(value))
    except ValueError:
        size = -1.0
    if not ((size > 0) and size.is_integer()):
        genome_setting_error("The effective genome size must be a positive whole number (found '" + genome_config_string(value) + "' in " + source + ")")
    return int(size)

genomic_annotations = config.get("genomic_annotations") or {}
genome_id = genome_config_string(config.get("genome_id"))
if (genome_id == ""):
    genome_id = genome_config_string(genomic_annotations.get("genome_id"))   # config files older than v0.1.5
genomes_file = genome_config_string(config.get("genomes_file"))
call_variants = (eval(str(config["somatic_variants"]["call_variants"])) == True)

if (genomes_file != ""):
    genomes_file = os.path.abspath(genome_expand_path(genomes_file))
    genome_source = genomes_file
    if not (os.path.isfile(genomes_file)):
        genome_setting_error("*genomes_file* does not exist: " + genomes_file)
    try:
        with open(genomes_file) as genomes_yaml:
            genomes_table = yaml.safe_load(genomes_yaml)
    except yaml.YAMLError as yaml_error:
        genome_setting_error("*genomes_file* is not a valid yaml file (" + genomes_file + "):\n" + str(yaml_error))
    if not (isinstance(genomes_table, dict) and (len(genomes_table) > 0)):
        genome_setting_error("*genomes_file* contains no genome: " + genomes_file)
    genomes_table = {str(k): v for k, v in genomes_table.items()}
    if (genome_id == ""):
        genome_setting_error("*genome_id* is empty: set it to one of the genomes in " + genomes_file + " (" + ", ".join(genomes_table) + ")")
    if not (genome_id in genomes_table):
        genome_setting_error("*genome_id* '" + genome_id + "' is not in " + genomes_file + "\nAvailable genomes: " + ", ".join(genomes_table))
    genome_entry = genomes_table[genome_id]
    required_genome_keys = ["fasta_path", "blacklist", "effective_genome_size", "ignore_for_normalization"] + (["dbSNP"] if call_variants else [])
    if not (isinstance(genome_entry, dict)):
        genome_setting_error("The genome '" + genome_id + "' in " + genomes_file + " must have the keys: " + ", ".join(required_genome_keys))
    missing_genome_keys = [k for k in required_genome_keys if not (k in genome_entry)]
    if (len(missing_genome_keys) > 0):
        genome_setting_error("The genome '" + genome_id + "' in " + genomes_file + " misses: " + ", ".join(missing_genome_keys))
    genomes_dir = os.path.dirname(genomes_file)
    genome_fasta = genome_expand_path(genome_entry["fasta_path"], genomes_dir)
    blacklist = genome_expand_path(genome_entry["blacklist"], genomes_dir)
    genomeSize = genome_effective_size(genome_entry["effective_genome_size"], genomes_file + ", genome '" + genome_id + "'")
    ignore_for_normalization = genome_chromosome_list(genome_entry["ignore_for_normalization"])
    dbsnp_file = genome_expand_path(genome_entry.get("dbSNP"), genomes_dir)
else:
    genome_source = "the 'genomic_annotations' of the config file"
    genome_fasta = genome_expand_path(genomic_annotations.get("genome_fasta"))
    blacklist = genome_expand_path(genomic_annotations.get("blacklist"))
    genomeSize = genome_effective_size(genomic_annotations.get("effective_genomeSize"), "genomic_annotations > effective_genomeSize")
    ignore_for_normalization = genome_chromosome_list(genomic_annotations.get("ignore_for_normalization"))
    dbsnp_file = genome_expand_path(config["somatic_variants"].get("dbsnp_file"))

genome_used = genome_id.lower()

# optional deepTools arguments: empty when there is no blacklist / no chromosome to ignore
blacklist_option = ("--blackListFileName " + blacklist) if (blacklist != "") else ""
ignore_for_normalization_option = ("--ignoreForNormalization " + ignore_for_normalization) if (ignore_for_normalization != "") else ""
chromosomes_to_skip_option = ("--chromosomesToSkip " + ignore_for_normalization) if (ignore_for_normalization != "") else ""


if ((eval(str(config["bam_features"]["paired_end"])) == True)):
    read_extension = "--extendReads"
else:
    read_extension = "--extendReads "+str(config["fragment_length"])


if ((eval(str(config["use_macs3"])) == True)):
    macs_version = "macs3"
else:
    macs_version = "macs2"


### working directory
home_dir = os.path.join(config["workflow_configuration"]["output_directory"],"")
shell('mkdir -p {home_dir}')
workdir: home_dir


### Checks of the genome annotations (after 'workdir': relative paths are checked as the rules will read them)
genome_described = "genome '" + genome_id + "' from " + genome_source
call_CNV = (eval(str(config["copy_number_variation"]["call_CNV"])) == True)
correct_GCbias = (eval(str(config["GCbias_correction"]["correct_GCbias"])) == True)

# the FASTA (and its index) is used by the GC-bias correction, the CNV correction and the variant calling
if (call_variants or call_CNV or correct_GCbias) and not (os.path.isfile(genome_fasta)):
    genome_setting_error("The genome FASTA does not exist: '" + genome_fasta + "' (" + genome_described + ")")
if (blacklist != "") and not (os.path.isfile(blacklist)):
    genome_setting_error("The blacklist does not exist: '" + blacklist + "' (" + genome_described + ")")
if call_variants:
    if (dbsnp_file == ""):
        genome_setting_error("*call_variants* is True but no dbSNP file is given (" + genome_described + ")")
    elif not (os.path.isfile(dbsnp_file)):
        genome_setting_error("The dbSNP file does not exist: '" + dbsnp_file + "' (" + genome_described + ")")
if call_CNV and not (re.sub("_.*$", "", genome_used) in ["hg18", "hg19", "hg38", "mm9", "mm10"]):
    genome_setting_error("CopywriteR (*call_CNV*) supports only the genomes hg18, hg19, hg38, mm9 and mm10: *genome_id* must be one of them, or start with one of them followed by '_' (e.g. 'hg38_noalt'); found '" + genome_id + "'")

sys.stdout.write("\033[1;36mGenome: " + genome_id + " (from " + genome_source + ")\n\033[0m")
if (blacklist == ""):
    sys.stdout.write("\033[1;33mNo blacklist given for the genome '" + genome_id + "': no regions are excluded from the bigWigs, the deepTools QC and the peaks\n\033[0m")
sys.stdout.flush()


### get the unique samples names and other variables
# loading the sample table
sample_metadata = pd.read_csv(str(config["workflow_configuration"]["sample_config_table"]),  sep='\t+', engine='python')   # target_id | input_id | broad | group (optional)

# more fields than header names would make pandas use the first column as index, shifting all the columns
if not isinstance(sample_metadata.index, pd.RangeIndex):
    os.system("printf '\033[1;31m\\n!!! The sample config table has more columns than names in its header line: give every column a name (e.g. *group* for the optional 4th column) !!!\\n\\n\033[0m'")
    sys.exit(1)

# optional 4th column: replicate group of each target
if (sample_metadata.shape[1] > 3):
    sample_group_column = list(sample_metadata.iloc[:,3])
else:
    sample_group_column = [None] * len(sample_metadata)

#sample_metadata = sample_metadata.iloc[:,0:3].set_axis(['target_id', 'input_id', 'broad'], axis=1, inplace=False)
sample_metadata = sample_metadata.iloc[:,0:3].set_axis(['target_id', 'input_id', 'broad'], axis=1, copy=False)
sample_metadata["group"] = sample_group_column

# A ChIP target can be called WITHOUT an input/control. This is triggered by
# setting the input_id to 'none' (case-insensitive) in the sample config table.
# These placeholder inputs must NOT be treated as real samples anywhere in the
# pipeline (no BAM filtering, no bigWig, no correlations, no peak-calling control).
def _is_no_input(value):
    return str(value).strip().lower() == "none"

# strip surrounding whitespace from the id columns (robustness)
sample_metadata["target_id"] = sample_metadata["target_id"].astype(str).str.strip()
sample_metadata["input_id"]  = sample_metadata["input_id"].astype(str).str.strip()

# map every target to its (normalized) input id; None means "no input / none"
def input_id_of(target):
    sub = sample_metadata.loc[sample_metadata.target_id == target, "input_id"]
    if len(sub) == 0:
        return None
    value = str(sub.iloc[0])
    return None if _is_no_input(value) else value

TARGETNAMES = list(numpy.unique(list(sample_metadata.target_id)))
# real inputs only: the 'none' placeholder is excluded from every sample list
INPUTNAMES = list(numpy.unique([str(i) for i in sample_metadata.input_id if not _is_no_input(i)]))
SAMPLENAMES = list(numpy.unique(TARGETNAMES + INPUTNAMES))


# Get bam list
if not (os.path.exists(config["workflow_configuration"]["runs_directory"])):
    os.system("printf '\033[1;31m\\n!!! *runs_directory* does not exist !!!\\n\\n\033[0m'")
else:
    BAMS = next(os.walk(config["workflow_configuration"]["runs_directory"]))[2]
    RUNNAMES = numpy.unique([re.sub(rf"{config['bam_features']['bam_suffix']}$", "", i) for i in BAMS])



### MACS2 or MACS3?
if ((eval(str(config["use_macs3"])) == True)):
    PEAKCALLER = "macs3"
else:
    PEAKCALLER = "macs2"

### other generic variable
if ((eval(str(config["bam_features"]["remove_duplicates"])) == True)):
    DUP = "dedup"
else:
    DUP = "mdup"


### Reusable path fragments and input-functions for the (optional) input/control.
### control_bam / control_bai return the BAM/BAI of a target's input, or an empty
### list when the target has no input ('none'), so the rule simply gains no control
### dependency in that case.
FILTERED_BAM_SUFFIX = "_mapq" + str(config["bam_features"]["MAPQ_threshold"]) + "_" + DUP + "_sorted.bam"
FILTERED_BAI_SUFFIX = "_mapq" + str(config["bam_features"]["MAPQ_threshold"]) + "_" + DUP + "_sorted.bai"

def control_bam(wildcards):
    inp = input_id_of(wildcards.TARGET)
    return [] if inp is None else os.path.join("01_BAM_filtered", inp + FILTERED_BAM_SUFFIX)

def control_bai(wildcards):
    inp = input_id_of(wildcards.TARGET)
    return [] if inp is None else os.path.join("01_BAM_filtered", inp + FILTERED_BAI_SUFFIX)



### Optional analysis outputs
if ((eval(str(config["perform_plotFingerprint"])) == True)):
    plotFingerprint_results = expand("05_Quality_controls_and_statistics/plotFingerprint/{target}_fingerPrinting_plot.pdf", target = TARGETNAMES)
else:
    plotFingerprint_results = []

if ((eval(str(config["perform_fragmentSizeDistribution"])) == True) & (eval(str(config["bam_features"]["paired_end"])) == True)):
    fragmentSizeDistribution_results = "05_Quality_controls_and_statistics/fragmentSize_distribution/fragmentSize_distribution_metrics.txt"
else:
    fragmentSizeDistribution_results = []

if (len(SAMPLENAMES) > 2):
    if (len(INPUTNAMES) > 2):
        PCA_wholeGenome_12 = expand("05_Quality_controls_and_statistics/sample_comparisons_wholeGenome/sample_correlation_PCA.1-2_heatmap_wholeGenome_{ip}.pdf", ip = ["targets", "inputs"])
        PCA_wholeGenome_23 = expand("05_Quality_controls_and_statistics/sample_comparisons_wholeGenome/sample_correlation_PCA.2-3_heatmap_wholeGenome_{ip}.pdf", ip = ["targets", "inputs"])
    else:
        PCA_wholeGenome_12 = "05_Quality_controls_and_statistics/sample_comparisons_wholeGenome/sample_correlation_PCA.1-2_heatmap_wholeGenome_targets.pdf"
        PCA_wholeGenome_23 = "05_Quality_controls_and_statistics/sample_comparisons_wholeGenome/sample_correlation_PCA.2-3_heatmap_wholeGenome_targets.pdf"
else:
    PCA_wholeGenome_12 = []
    PCA_wholeGenome_23 = []


if (len(TARGETNAMES) > 2):
    PCA_atPeaks_12 = "05_Quality_controls_and_statistics/sample_comparisons_atPeaks/sample_correlation_PCA.1-2_heatmap_atPeaks.pdf"
    PCA_atPeaks_23 = "05_Quality_controls_and_statistics/sample_comparisons_atPeaks/sample_correlation_PCA.2-3_heatmap_atPeaks.pdf"
else:
    PCA_atPeaks_12 = []
    PCA_atPeaks_23 = []


if (len(SAMPLENAMES) > 1):
    if (len(INPUTNAMES) > 2):
        correlation_heatmap_wholeGenome_pearson = expand("05_Quality_controls_and_statistics/sample_comparisons_wholeGenome/sample_pearson.correlation_heatmap_wholeGenome_{ip}.pdf", ip = ["targets", "inputs"])
        correlation_heatmap_wholeGenome_spearman = expand("05_Quality_controls_and_statistics/sample_comparisons_wholeGenome/sample_spearman.correlation_heatmap_wholeGenome_{ip}.pdf", ip = ["targets", "inputs"])
    else:
        correlation_heatmap_wholeGenome_pearson = "05_Quality_controls_and_statistics/sample_comparisons_wholeGenome/sample_pearson.correlation_heatmap_wholeGenome_targets.pdf"
        correlation_heatmap_wholeGenome_spearman = "05_Quality_controls_and_statistics/sample_comparisons_wholeGenome/sample_spearman.correlation_heatmap_wholeGenome_targets.pdf"
else:
    correlation_heatmap_wholeGenome_pearson = []
    correlation_heatmap_wholeGenome_spearman = []


if (len(TARGETNAMES) > 1):
    correlation_heatmap_atPeaks_pearson = "05_Quality_controls_and_statistics/sample_comparisons_atPeaks/sample_pearson.correlation_heatmap_atPeaks.pdf"
    correlation_heatmap_atPeaks_spearman = "05_Quality_controls_and_statistics/sample_comparisons_atPeaks/sample_spearman.correlation_heatmap_atPeaks.pdf"
else:
    correlation_heatmap_atPeaks_pearson = []
    correlation_heatmap_atPeaks_spearman = []


if ((eval(str(config["bam_features"]["paired_end"])) == True)):
    peaks = expand("04_Called_peaks/{target}.filtered.BAMPE_peaks.xls", target = TARGETNAMES)
    peak_type = "BAMPE"
else:
    peaks = expand("04_Called_peaks/{target}.filtered.BAM_peaks.xls", target = TARGETNAMES)
    peak_type = "BAM"


### Somatic Variants & CopyWriteR
if (eval(str(config["somatic_variants"]["call_variants"])) == True):
    GATKDIR = "06a_Somatic_variants"
    COPYWRITERDIR = "06b_Copy_Number_Variation"
else:
    GATKDIR = ""
    COPYWRITERDIR = "06b_Copy_Number_Variation"


if (eval(str(config["somatic_variants"]["call_variants"])) == True):
    somatic_variants = expand(os.path.join(GATKDIR, "SV_count_plots/all.samples_{variant}_counts_plot.pdf"), variant = ["SNP", "InDel"])
else:
    somatic_variants = []


if (eval(str(config["copy_number_variation"]["call_CNV"])) == True):
    CNV_results = expand(os.path.join("03_bigWig_bamCoverage/RPGC_normalized_CNA.corrected/", ''.join(["{target}_mapq", str(config["bam_features"]["MAPQ_threshold"]), "_", DUP, "_RPGC.normalized_bs", str(config["bigWig_binSize"]), "_CNA.corrected.bw"])), target = TARGETNAMES)
    CNV_coverage_plot = expand(os.path.join(GATKDIR, "coverage_plots/{target}_plotCoverage.pdf"), target = TARGETNAMES)

    if (eval(str(config["GCbias_correction"]["correct_GCbias"])) == True):
        CNV_results_GCbias = expand(os.path.join("03_bigWig_bamCoverage/RPGC_normalized_GC.corrected_CNA.corrected/", ''.join(["{target}_mapq", str(config["bam_features"]["MAPQ_threshold"]), "_", DUP, "_RPGC.normalized_bs", str(config["bigWig_binSize"]), "_GC.corrected_CNA.corrected.bw"])), target = TARGETNAMES)
    else:
        CNV_results_GCbias = []
else:
    CNV_results = []
    CNV_results_GCbias = []
    CNV_coverage_plot = []


### GC-bias correction
if (eval(str(config["GCbias_correction"]["correct_GCbias"])) == True):
    GC_corrected_bam = expand(os.path.join("01_BAM_filtered/GCbias_corrected_files", ''.join(["{sample}_mapq", str(config["bam_features"]["MAPQ_threshold"]), "_", DUP, "_sorted_GC.corrected.bam"])), sample = SAMPLENAMES)
    GC_corrected_bw = expand(os.path.join("03_bigWig_bamCoverage/RPGC_normalized_GC.corrected/", ''.join(["{sample}_mapq", str(config["bam_features"]["MAPQ_threshold"]), "_", DUP, "_RPGC.normalized_bs", str(config["bigWig_binSize"]), "_GC.corrected.bw"])), sample = SAMPLENAMES)
else:
    GC_corrected_bam = []
    GC_corrected_bw = []



### Replicate groups (optional 4th column of the sample config table)
# Targets sharing a group get a group average (deepTools bigwigAverage) of every normalized/corrected
# bigWig set and, when consensusRegions is available, a consensus peak set (consensusRegions).
# An empty cell, 'none' or 'NA' leaves the target out of any group.
def _colour_message(text, colour):
    print("\033[1;" + colour + "m" + text + "\033[0m", flush = True)

def _is_no_group(value):
    return (value is None) or (str(value).strip().lower() in ["", "none", "na", "nan"])

def _group_name(value):
    if isinstance(value, float) and value.is_integer():
        value = int(value)
    return str(value).strip()

TARGET_GROUP = {}
for _target, _group in zip(sample_metadata["target_id"], sample_metadata["group"]):
    if _is_no_group(_group):
        continue
    _group = _group_name(_group)
    if re.fullmatch(r"[A-Za-z0-9._-]+", _group) is None:
        _colour_message("\n!!! Group name *"+_group+"* (target *"+_target+"*) is not valid: use only letters, digits, dots, underscores and dashes !!!\n", "31")
        sys.exit(1)
    if (_target in TARGET_GROUP) and (TARGET_GROUP[_target] != _group):
        _colour_message("\n!!! Target *"+_target+"* is assigned to more than one group in the sample config table !!!\n", "31")
        sys.exit(1)
    TARGET_GROUP[_target] = _group

GROUP_TARGETS = {}
for _target in sorted(TARGET_GROUP):
    GROUP_TARGETS.setdefault(TARGET_GROUP[_target], []).append(_target)

for _group in sorted(GROUP_TARGETS):
    if (len(GROUP_TARGETS[_group]) < 2):
        _colour_message("Group *"+_group+"* has a single target: no group average or consensus peaks for it.", "33")
        del GROUP_TARGETS[_group]

GROUPNAMES = sorted(GROUP_TARGETS)


# Value of a sample table column for a target, read exactly as the shell rules do (awk '$1==target' on whitespace)
def _sample_table_field(target, column):
    with open(str(config["workflow_configuration"]["sample_config_table"]), newline='') as table:
        for line in table:
            fields = [x for x in re.split(r"[ \t\n]+", line) if x != ""]
            if (len(fields) > 0) and (fields[0] == target):
                return fields[column-1] if (len(fields) >= column) else ""
    return ""

# MACS calls broad peaks unless the 'broad' column reads 'false' (case-insensitive)
TARGET_IS_BROAD = {t: (_sample_table_field(t, 3).lower() != "false") for t in TARGETNAMES}
PEAK_FILE = {t: ''.join(["04_Called_peaks/", t, ".filtered.", peak_type, "_peaks.", ("broadPeak" if TARGET_IS_BROAD[t] else "narrowPeak")]) for t in TARGETNAMES}


# Group averages of every normalized/corrected bigWig set (folder -> file name part after '{sample}_mapqX_DUP_')
BW_SAMPLE_INFIX = ''.join(["_mapq", str(config["bam_features"]["MAPQ_threshold"]), "_", DUP, "_"])
BW_BASENAME = ''.join(["RPGC.normalized_bs", str(config["bigWig_binSize"])])
BIGWIG_AVERAGE_SETS = {"RPGC_normalized": BW_BASENAME}
if (eval(str(config["GCbias_correction"]["correct_GCbias"])) == True):
    BIGWIG_AVERAGE_SETS["RPGC_normalized_GC.corrected"] = BW_BASENAME + "_GC.corrected"
if (eval(str(config["copy_number_variation"]["call_CNV"])) == True):
    BIGWIG_AVERAGE_SETS["RPGC_normalized_CNA.corrected"] = BW_BASENAME + "_CNA.corrected"
    if (eval(str(config["GCbias_correction"]["correct_GCbias"])) == True):
        BIGWIG_AVERAGE_SETS["RPGC_normalized_GC.corrected_CNA.corrected"] = BW_BASENAME + "_GC.corrected_CNA.corrected"

# bigwigAverage exists only from deepTools 3.5.2
BIGWIGAVERAGE_AVAILABLE = os.path.exists(os.path.join(os.environ.get("CONDA_PREFIX", ""), "bin", "bigwigAverage"))

if (len(GROUPNAMES) > 0) and BIGWIGAVERAGE_AVAILABLE:
    group_average_bigWigs = [os.path.join("03_bigWig_bamCoverage", bw_set+"_merged", ''.join([group, BW_SAMPLE_INFIX, bw_type, "_merged.bw"])) for bw_set, bw_type in BIGWIG_AVERAGE_SETS.items() for group in GROUPNAMES]
else:
    group_average_bigWigs = []
    if (len(GROUPNAMES) > 0):
        _colour_message("\n!!! bigwigAverage not found in $CONDA_PREFIX/bin (it needs deepTools >= 3.5.2): the group-averaged bigWigs are skipped.\n    Update deepTools with: conda install -c conda-forge -c bioconda deeptools=3.5.5\n", "31")


# Consensus peaks (consensusRegions) for groups of targets that are all narrow or all broad
consensus_config = config.get("consensus_peaks", {})
if not isinstance(consensus_config, dict):
    consensus_config = {}

def _consensus_setting(key, default):
    value = consensus_config.get(key, default)
    return default if (value is None) else value

CONSENSUS_RSCRIPT = os.path.expanduser(os.path.expandvars(str(_consensus_setting("Rscript", "")).strip()))
CONSENSUS_ENABLED = (CONSENSUS_RSCRIPT.lower() != "none")
CONSENSUS_ENV_DIR = os.path.join(os.environ["CONDA_PREFIX"], "share", "consensusRegions_env") if (os.environ.get("CONDA_PREFIX", "") != "") else ""
CONSENSUS_DIR = "04_Called_peaks/consensus_peaks"
CONSENSUS_STATUS = os.path.join(CONSENSUS_DIR, "consensusRegions_environment.txt")
CONSENSUS_COMBINATION = str(_consensus_setting("combination_method", "stouffer")).strip()
CONSENSUS_WEIGHTS = str(_consensus_setting("weight_method", "equal")).strip()
CONSENSUS_MIN_REPLICATES = str(_consensus_setting("min_replicates", "")).strip()
CONSENSUS_CALIBRATE = str(_consensus_setting("calibrate_threshold", False)).strip().lower() in ["true", "t", "yes", "1"]
CONSENSUS_N_PERMUTATIONS = int(_consensus_setting("n_permutations", 50))
CONSENSUS_TARGET_FDR = float(_consensus_setting("target_FDR", 0.05))
CONSENSUS_SEED = int(_consensus_setting("seed", 42))
CONSENSUS_RECENTRE_WIDTH = int(_consensus_setting("recentre_width", 0))

if CONSENSUS_ENABLED and (len(GROUPNAMES) > 0):
    if CONSENSUS_COMBINATION not in ["stouffer", "fisher", "lancaster", "rankProduct"]:
        _colour_message("\n!!! consensus_peaks > combination_method must be one among: stouffer, fisher, lancaster, rankProduct !!!\n", "31")
        sys.exit(1)
    if CONSENSUS_WEIGHTS not in ["equal", "frip", "librarySize", "intrinsic"]:
        _colour_message("\n!!! consensus_peaks > weight_method must be one among: equal, frip, librarySize, intrinsic !!!\n", "31")
        sys.exit(1)
    if (CONSENSUS_MIN_REPLICATES.lower() not in ["", "none", "null"]) and (re.fullmatch(r"[0-9]*\.?[0-9]+%?", CONSENSUS_MIN_REPLICATES) is None):
        _colour_message("\n!!! consensus_peaks > min_replicates must be a count (2), a proportion (0.5) or a percentage (\"50%\") !!!\n", "31")
        sys.exit(1)

CONSENSUS_GROUPS = []
for _group in GROUPNAMES:
    if (len(set([TARGET_IS_BROAD[t] for t in GROUP_TARGETS[_group]])) > 1):
        _colour_message("Group *"+_group+"* mixes narrow and broad peak calling: no consensus peaks for it (its group-averaged bigWigs are still made).", "33")
    else:
        CONSENSUS_GROUPS.append(_group)

if not CONSENSUS_ENABLED:
    CONSENSUS_GROUPS = []

CONSENSUS_OUTPUTS = [os.path.join(CONSENSUS_DIR, "{GROUP}", "{GROUP}_consensus_peaks.bed"),
                     os.path.join(CONSENSUS_DIR, "{GROUP}", "{GROUP}_consensus_stats.tsv"),
                     os.path.join(CONSENSUS_DIR, "{GROUP}", "{GROUP}_consensus_QC.pdf"),
                     os.path.join(CONSENSUS_DIR, "{GROUP}", "{GROUP}_consensusRegions.rds")]

if (len(CONSENSUS_GROUPS) > 0):
    # status written by the checkpoint consensusRegions_environment: 'available<TAB>Rscript' or 'unavailable<TAB>reason'
    def consensus_environment_status():
        with open(checkpoints.consensusRegions_environment.get().output.status) as status_file:
            fields = status_file.readline().rstrip("\n").split("\t")
        return fields + [""] * (2 - len(fields))

    def consensus_peak_results(wildcards):
        if (consensus_environment_status()[0] == "available"):
            return expand(CONSENSUS_OUTPUTS, GROUP = CONSENSUS_GROUPS)
        else:
            return []
else:
    consensus_peak_results = []



### Generation of global wildcard_constraints
# Function to handle the values for the wilcards
def constraint_to(values: List[str]) -> str:
    """
    From a list, return a regular expression allowing each
    value and not other.
    ex: ["a", "b", "v"] -> (a|b|v)
    """
    if isinstance(values, str):
            raise ValueError("constraint_to(): Expected a list, got str instead")
    return "({})".format("|".join(values))

wildcard_constraints:
    SAMPLE = constraint_to(SAMPLENAMES),
    TARGET = constraint_to(TARGETNAMES),
    INPUT = constraint_to(INPUTNAMES if len(INPUTNAMES) > 0 else ["__no_input__"]),
    GROUP = constraint_to([re.escape(g) for g in GROUPNAMES] if len(GROUPNAMES) > 0 else ["__no_group__"]),
    BWSET = constraint_to([re.escape(s) for s in BIGWIG_AVERAGE_SETS.keys()]),
    BWTYPE = constraint_to([re.escape(t) for t in BIGWIG_AVERAGE_SETS.values()])


ruleorder: fastQC_filtered_BAM > normalized_bigWig > raw_bigWig

# ========================================================================================
# >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
# ========================================================================================
# Function to run all funtions
if (set(SAMPLENAMES) <= set(RUNNAMES)):
    rule AAA_initialization:
        input:
            fastqc_bam_zip = expand(os.path.join("02_fastQC_on_BAM_filtered/", ''.join(["{sample}_mapq", str(config["bam_features"]["MAPQ_threshold"]), "_", DUP, "_sorted_fastqc.zip"])), sample = SAMPLENAMES),
            plotFingerprint_results = plotFingerprint_results,
            fragmentSizeDistribution_results = fragmentSizeDistribution_results,
            normalized_bigWig = expand(os.path.join("03_bigWig_bamCoverage/RPGC_normalized/", ''.join(["{sample}_mapq", str(config["bam_features"]["MAPQ_threshold"]), "_", DUP, "_RPGC.normalized_bs", str(config["bigWig_binSize"]), ".bw"])), sample = SAMPLENAMES),
            raw_bigWig = expand(os.path.join("03_bigWig_bamCoverage/raw_coverage/", ''.join(["{sample}_mapq", str(config["bam_features"]["MAPQ_threshold"]), "_", DUP, "_raw.coverage_bs", str(config["bigWig_binSize"]), ".bw"])), sample = SAMPLENAMES),
            correlation_heatmap_wholeGenome_pearson = correlation_heatmap_wholeGenome_pearson,
            correlation_heatmap_wholeGenome_spearman = correlation_heatmap_wholeGenome_spearman,
            PCA_wholeGenome_12 = PCA_wholeGenome_12,
            PCA_wholeGenome_23 = PCA_wholeGenome_23,
            peaks = peaks,
            multiqc_report = "05_Quality_controls_and_statistics/multiQC/multiQC_report.html",
            correlation_heatmap_atPeaks_pearson = correlation_heatmap_atPeaks_pearson,
            correlation_heatmap_atPeaks_spearman = correlation_heatmap_atPeaks_spearman,
            PCA_atPeaks_12 = PCA_atPeaks_12,
            PCA_atPeaks_23 = PCA_atPeaks_23,
            aggregated_qc = "05_Quality_controls_and_statistics/peaks_stats/all_samples_FRiP_report.tsv",
            somatic_variants = somatic_variants,
            CNV_results = CNV_results,
            CNV_coverage_plot = CNV_coverage_plot,
            CNV_results_GCbias = CNV_results_GCbias,
            GC_corrected_bam = GC_corrected_bam,
            GC_corrected_bw = GC_corrected_bw,
            group_average_bigWigs = group_average_bigWigs,
            consensus_peaks = consensus_peak_results
        shell:
            """
            printf '\033[1;36mPipeline ended!\\n\033[0m'
            """
else:
    missing_samples = '\\n  - '.join(list(set(SAMPLENAMES) - set(RUNNAMES)))
    os.system("printf '\033[1;31m\\n!!! Not all bam files are avalable in the input directory !!!\\n\\nPlease provide files for:\\n  - "+missing_samples+"\\n\\n\033[0m'")

# ========================================================================================
# >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
# ========================================================================================

if (eval(str(config["bam_features"]["skip_bam_filtering"])) == False):
    rule MAPQ_filter:
        input:
            source_bam = os.path.join(config["workflow_configuration"]["runs_directory"], ''.join(["{SAMPLE}", config["bam_features"]["bam_suffix"]]))
        output:
            bam_mapq_only = temp(os.path.join("01_BAM_filtered", ''.join(["{SAMPLE}_mapq", str(config["bam_features"]["MAPQ_threshold"]), ".bam"]))),
            bam_mapq_only_sorted = temp(os.path.join("01_BAM_filtered", ''.join(["{SAMPLE}_mapq", str(config["bam_features"]["MAPQ_threshold"]), "_sorted.bam"]))),
            bam_mapq_only_sorted_index = temp(os.path.join("01_BAM_filtered", ''.join(["{SAMPLE}_mapq", str(config["bam_features"]["MAPQ_threshold"]), "_sorted.bam.bai"])))
        params:
            sample = "{SAMPLE}",
            MAPQ_threshold = config["bam_features"]["MAPQ_threshold"],
            paired_end = str(eval(str(config["bam_features"]["paired_end"])) == True)
        threads:
            max(math.floor(workflow.cores/len(SAMPLENAMES)), 1)
        benchmark:
            "benchmarks/MAPQ_filter/MAPQ_filter---{SAMPLE}_benchmark.txt"
        shell:
            """
            printf '\033[1;36m{params.sample}: filtering MAPQ and re-indexing...\\n\033[0m'

            $CONDA_PREFIX/bin/samtools view -@ {threads} -h -q {params.MAPQ_threshold} {input.source_bam} -o {output.bam_mapq_only}

            if [[ "{params.paired_end}" == "True" ]]; then
                # Paired-end: the MAPQ filter acts on single reads: when only one mate is removed, the other one stays as an
                # orphan that still carries the old proper-pair flag and TLEN (R1 and R2 counts differ, MACS BAMPE and
                # bamCoverage --extendReads treat the orphan as a full fragment). Mates are re-paired (collate + fixmate)
                # and only proper pairs are kept. -F 2828 = unmapped, mate unmapped, secondary, QC-fail, supplementary.
                # Streamed: no intermediate BAM is written (samtools temporary chunks are removed).
                printf '\033[1;36m{params.sample}: keeping complete read pairs only...\\n\033[0m'
                $CONDA_PREFIX/bin/samtools collate -@ {threads} -O -u {output.bam_mapq_only} 01_BAM_filtered/{params.sample}_collate_tmp | \
                $CONDA_PREFIX/bin/samtools fixmate -@ {threads} -m -u - - | \
                $CONDA_PREFIX/bin/samtools view -@ {threads} -u -f 2 -F 2828 - | \
                $CONDA_PREFIX/bin/samtools sort -@ {threads} -T 01_BAM_filtered/{params.sample}_sort_tmp -o {output.bam_mapq_only_sorted} -
                rm -f 01_BAM_filtered/{params.sample}_collate_tmp* 01_BAM_filtered/{params.sample}_sort_tmp*
            else
                $CONDA_PREFIX/bin/samtools sort -@ {threads} {output.bam_mapq_only} -o {output.bam_mapq_only_sorted}
            fi
            $CONDA_PREFIX/bin/samtools index -@ {threads} -b {output.bam_mapq_only_sorted} {output.bam_mapq_only_sorted_index}
            """


    if ((eval(str(config["bam_features"]["paired_end"])) == True) & (eval(str(config["bam_features"]["umi_present"])) == True)):
        rule gatk4_markdups_umiAware:
            input:
                bam_mapq_only_sorted = os.path.join("01_BAM_filtered", ''.join(["{SAMPLE}_mapq", str(config["bam_features"]["MAPQ_threshold"]), "_sorted.bam"])),
                bam_mapq_only_sorted_index = os.path.join("01_BAM_filtered", ''.join(["{SAMPLE}_mapq", str(config["bam_features"]["MAPQ_threshold"]), "_sorted.bam.bai"]))
            output:
                bam_mdup = os.path.join("01_BAM_filtered", ''.join(["{SAMPLE}_mapq", str(config["bam_features"]["MAPQ_threshold"]), "_", DUP, "_sorted.bam"])),
                bai_mdup = os.path.join("01_BAM_filtered", ''.join(["{SAMPLE}_mapq", str(config["bam_features"]["MAPQ_threshold"]), "_", DUP, "_sorted.bai"])),
                umi_metrics = "01_BAM_filtered/umi_metrics/{SAMPLE}_UMI_metrics.txt",
                dup_metrics = "01_BAM_filtered/MarkDuplicates_metrics/{SAMPLE}_MarkDuplicates_metrics.txt",
                flagstat_filtered = os.path.join("01_BAM_filtered/flagstat/", ''.join(["{SAMPLE}_mapq", str(config["bam_features"]["MAPQ_threshold"]), "_", DUP, "_sorted_flagstat.txt"]))
            params:
                remove_duplicates = (str(config["bam_features"]["remove_duplicates"])).lower(),
                sample = "{SAMPLE}"
            log:
                out = "01_BAM_filtered/MarkDuplicates_logs/{SAMPLE}_MarkDuplicates.out",
                err = "01_BAM_filtered/MarkDuplicates_logs/{SAMPLE}_MarkDuplicates.err"
            threads:
                max((workflow.cores-1), 1)
            benchmark:
                "benchmarks/gatk4_markdups_umiAware/gatk4_markdups_umiAware---{SAMPLE}_benchmark.txt"
            shell:
                """
                printf '\033[1;36m{params.sample}: UMI-aware gatk MarkDuplicates...\\n\033[0m'

                mkdir -p 01_BAM_filtered/umi_metrics
                mkdir -p 01_BAM_filtered/MarkDuplicates_metrics
                mkdir -p 01_BAM_filtered/MarkDuplicates_logs
                mkdir -p 01_BAM_filtered/flagstat

                $CONDA_PREFIX/bin/gatk UmiAwareMarkDuplicatesWithMateCigar \
                --INPUT {input.bam_mapq_only_sorted} \
                --OUTPUT {output.bam_mdup} \
                --REMOVE_DUPLICATES {params.remove_duplicates} \
                --MAX_EDIT_DISTANCE_TO_JOIN 1 \
                --UMI_METRICS_FILE {output.umi_metrics} \
                --OPTICAL_DUPLICATE_PIXEL_DISTANCE 2500 \
                --UMI_TAG_NAME RX \
                --CREATE_INDEX true \
                --VALIDATION_STRINGENCY STRICT \
                --METRICS_FILE {output.dup_metrics} 2> {log.out} > {log.err}

                $CONDA_PREFIX/bin/samtools flagstat -@ {threads} {output.bam_mdup} > {output.flagstat_filtered}
                """
    else: # Single-end/no-UMI dedup
        rule gatk4_markdups:
            input:
                bam_mapq_only_sorted = os.path.join("01_BAM_filtered", ''.join(["{SAMPLE}_mapq", str(config["bam_features"]["MAPQ_threshold"]), "_sorted.bam"])),
                bam_mapq_only_sorted_index = os.path.join("01_BAM_filtered", ''.join(["{SAMPLE}_mapq", str(config["bam_features"]["MAPQ_threshold"]), "_sorted.bam.bai"]))
            output:
                bam_mdup = os.path.join("01_BAM_filtered", ''.join(["{SAMPLE}_mapq", str(config["bam_features"]["MAPQ_threshold"]), "_", DUP, "_sorted.bam"])),
                bai_mdup = os.path.join("01_BAM_filtered", ''.join(["{SAMPLE}_mapq", str(config["bam_features"]["MAPQ_threshold"]), "_", DUP, "_sorted.bai"])),
                dup_metrics = "01_BAM_filtered/MarkDuplicates_metrics/{SAMPLE}_MarkDuplicates_metrics.txt",
                flagstat_filtered = os.path.join("01_BAM_filtered/flagstat/", ''.join(["{SAMPLE}_mapq", str(config["bam_features"]["MAPQ_threshold"]), "_", DUP, "_sorted_flagstat.txt"]))
            params:
                remove_duplicates = (str(config["bam_features"]["remove_duplicates"])).lower(),
                sample = "{SAMPLE}"
            log:
                out = "01_BAM_filtered/MarkDuplicates_logs/{SAMPLE}_MarkDuplicates.out",
                err = "01_BAM_filtered/MarkDuplicates_logs/{SAMPLE}_MarkDuplicates.err"
            threads:
                max((workflow.cores-1), 1)
            benchmark:
                "benchmarks/gatk4_markdups/gatk4_markdups---{SAMPLE}_benchmark.txt"
            shell:
                """
                printf '\033[1;36m{params.sample}: 'standard' gatk MarkDuplicates...\\n\033[0m'

                mkdir -p 01_BAM_filtered/MarkDuplicates_metrics
                mkdir -p 01_BAM_filtered/MarkDuplicates_logs
                mkdir -p 01_BAM_filtered/flagstat

                $CONDA_PREFIX/bin/gatk MarkDuplicates \
                --INPUT {input.bam_mapq_only_sorted} \
                --OUTPUT {output.bam_mdup} \
                --REMOVE_DUPLICATES {params.remove_duplicates} \
                --OPTICAL_DUPLICATE_PIXEL_DISTANCE 2500 \
                --VALIDATION_STRINGENCY LENIENT \
                --CREATE_INDEX true \
                --METRICS_FILE {output.dup_metrics} 2> {log.out} > {log.err}

                $CONDA_PREFIX/bin/samtools flagstat -@ {threads} {output.bam_mdup} > {output.flagstat_filtered}
                """
else:
    rule bam_link__skip_filtering:
        input:
            source_bam = os.path.join(config["workflow_configuration"]["runs_directory"], ''.join(["{SAMPLE}", config["bam_features"]["bam_suffix"]]))
        output:
            bam_mdup = os.path.join("01_BAM_filtered", ''.join(["{SAMPLE}_mapq", str(config["bam_features"]["MAPQ_threshold"]), "_", DUP, "_sorted.bam"])),
            bai_mdup = os.path.join("01_BAM_filtered", ''.join(["{SAMPLE}_mapq", str(config["bam_features"]["MAPQ_threshold"]), "_", DUP, "_sorted.bai"])),
            flagstat_filtered = os.path.join("01_BAM_filtered/flagstat/", ''.join(["{SAMPLE}_mapq", str(config["bam_features"]["MAPQ_threshold"]), "_", DUP, "_sorted_flagstat.txt"]))
        params:
            sample = "{SAMPLE}"
        threads:
            max(math.floor(workflow.cores/len(SAMPLENAMES)), 1)
        benchmark:
            "benchmarks/bam_link__skip_filtering/bam_link__skip_filtering---{SAMPLE}_benchmark.txt"
        shell:
            """
            printf '\033[1;36m{params.sample} (skip filtering): linking bam, indexing and computing flagstat...\\n\033[0m'

            mkdir -p 01_BAM_filtered/flagstat

            BAM_REAL=$(realpath {input.source_bam})
            ln -s $BAM_REAL {output.bam_mdup}
            $CONDA_PREFIX/bin/samtools index -@ {threads} -b {output.bam_mdup} {output.bai_mdup}

            $CONDA_PREFIX/bin/samtools flagstat -@ {threads} {output.bam_mdup} > {output.flagstat_filtered}
            """



rule fastQC_filtered_BAM:
    input:
        bam_mapq = os.path.join("01_BAM_filtered", ''.join(["{SAMPLE}_mapq", str(config["bam_features"]["MAPQ_threshold"]), "_", DUP, "_sorted.bam"])),
        bai_mapq = os.path.join("01_BAM_filtered", ''.join(["{SAMPLE}_mapq", str(config["bam_features"]["MAPQ_threshold"]), "_", DUP, "_sorted.bai"]))
    output:
        html = os.path.join("02_fastQC_on_BAM_filtered/", ''.join(["{SAMPLE}_mapq", str(config["bam_features"]["MAPQ_threshold"]), "_", DUP, "_sorted_fastqc.html"])),
        zip = os.path.join("02_fastQC_on_BAM_filtered/", ''.join(["{SAMPLE}_mapq", str(config["bam_features"]["MAPQ_threshold"]), "_", DUP, "_sorted_fastqc.zip"]))
    params:
        fastQC_BAMs_outdir = os.path.join("02_fastQC_on_BAM_filtered/"),
        sample = "{SAMPLE}"
    threads:
        max(math.floor(workflow.cores/len(SAMPLENAMES)), 1)
    benchmark:
        "benchmarks/fastQC_filtered_BAM/fastQC_filtered_BAM---{SAMPLE}_benchmark.txt"
    shell:
        """
        mkdir -p 02_fastQC_on_BAM_filtered

        printf '\033[1;36m{params.sample}: Performing fastQC on deduplicated bam...\\n\033[0m'
        $CONDA_PREFIX/bin/fastqc -t {threads} --outdir {params.fastQC_BAMs_outdir} {input.bam_mapq}
        """

# ------------------------------------------------------------------------------

rule plotFingerprint:
    input:
        target_bam = os.path.join("01_BAM_filtered", ''.join(["{TARGET}_mapq", str(config["bam_features"]["MAPQ_threshold"]), "_", DUP, "_sorted.bam"])),
        target_bai = os.path.join("01_BAM_filtered", ''.join(["{TARGET}_mapq", str(config["bam_features"]["MAPQ_threshold"]), "_", DUP, "_sorted.bai"])),
        input_bam = control_bam,
        input_bai = control_bai
    output:
        lorenz_curve_pdf = os.path.join("05_Quality_controls_and_statistics/plotFingerprint/{TARGET}_fingerPrinting_plot.pdf"),
        quality_metrics = os.path.join("05_Quality_controls_and_statistics/plotFingerprint/quality_metrics/{TARGET}_fingerPrinting_quality_metrics.txt")
    params:
        sample = "{TARGET}",
        sample_config_table = config["workflow_configuration"]["sample_config_table"],
        input_suffix = "_mapq"+str(config["bam_features"]["MAPQ_threshold"])+"_"+DUP+"_sorted.bam",
        read_extension = read_extension,
        blacklist_option = blacklist_option
    threads:
        max(math.floor(workflow.cores/len(TARGETNAMES)), 1)
    log:
        out = "05_Quality_controls_and_statistics/plotFingerprint/logs/{TARGET}_fingerPrinting_log.out",
        err = "05_Quality_controls_and_statistics/plotFingerprint/logs/{TARGET}_fingerPrinting_log.err"
    benchmark:
        "benchmarks/plotFingerprint/plotFingerprint---{TARGET}_benchmark.txt"
    shell:
        """
        printf '\033[1;36m{params.sample}: plotting fingerprint...\\n\033[0m'

        mkdir -p 05_Quality_controls_and_statistics/plotFingerprint/logs
        mkdir -p 05_Quality_controls_and_statistics/plotFingerprint/quality_metrics

        INPUT_ID=$(awk -v s="{params.sample}" '$1==s {{print $2; exit}}' {params.sample_config_table})
        INPUT_LC=$(printf '%s' "$INPUT_ID" | tr '[:upper:]' '[:lower:]')

        if [ -z "$INPUT_ID" ] || [ "$INPUT_LC" == "none" ]; then
            printf '\033[1;33m{params.sample}: no input provided, plotting fingerprint for the target only...\\n\033[0m'
            BAM_FILES="{input.target_bam}"
            JSD_ARG=""
            LABELS="{params.sample}"
        else
            BAM_FILES="{input.target_bam} 01_BAM_filtered/${{INPUT_ID}}{params.input_suffix}"
            JSD_ARG="--JSDsample 01_BAM_filtered/${{INPUT_ID}}{params.input_suffix}"
            LABELS="{params.sample} ${{INPUT_ID}}"
        fi

        $CONDA_PREFIX/bin/plotFingerprint \
        -b ${{BAM_FILES}} \
        ${{JSD_ARG}} \
        -plot {output.lorenz_curve_pdf} \
        {params.read_extension} \
        --samFlagExclude 1024 \
        --outQualityMetrics {output.quality_metrics} \
        --labels ${{LABELS}} \
        {params.blacklist_option} \
        -p {threads} > {log.out} 2> {log.err}
        """



rule fragmentSizeDistribution:
    input:
        all_bams = expand(os.path.join("01_BAM_filtered", ''.join(["{sample}_mapq", str(config["bam_features"]["MAPQ_threshold"]), "_", DUP, "_sorted.bam"])), sample = SAMPLENAMES),
        all_bais = expand(os.path.join("01_BAM_filtered", ''.join(["{sample}_mapq", str(config["bam_features"]["MAPQ_threshold"]), "_", DUP, "_sorted.bai"])), sample = SAMPLENAMES)
    output:
        fragment_distribution_plot = "05_Quality_controls_and_statistics/fragmentSize_distribution/fragmentSize_distribution_plot.pdf",
        fragmentSize_metrics = "05_Quality_controls_and_statistics/fragmentSize_distribution/fragmentSize_distribution_metrics.txt",
        fragmentSize_RawFragmentLengths = "05_Quality_controls_and_statistics/fragmentSize_distribution/fragmentSize_distribution_RawFragmentLengths.tab"
    params:
        labels = ' '.join(SAMPLENAMES),
        blacklist_option = blacklist_option
    threads:
        max((workflow.cores-1), 1)
    log:
        out = "05_Quality_controls_and_statistics/fragmentSize_distribution/logs/fragmentSize_distribution_log.out",
        err = "05_Quality_controls_and_statistics/fragmentSize_distribution/logs/fragmentSize_distribution_log.err"
    benchmark:
        "benchmarks/fragmentSizeDistribution/fragmentSizeDistribution---allSamples_benchmark.txt"
    shell:
        """
        printf '\033[1;36mPlotting fragment size distribution...\\n\033[0m'

        mkdir -p 05_Quality_controls_and_statistics/fragmentSize_distribution/logs

        $CONDA_PREFIX/bin/bamPEFragmentSize \
        --bamfiles {input.all_bams} \
        --binSize 1000000 \
        {params.blacklist_option} \
        --samplesLabel {params.labels} \
        --histogram {output.fragment_distribution_plot} \
        --table {output.fragmentSize_metrics} \
        --outRawFragmentLengths {output.fragmentSize_RawFragmentLengths} \
        -p {threads} > {log.out} 2> {log.err}
        """

# ------------------------------------------------------------------------------

rule normalized_bigWig:
    input:
        bam = os.path.join("01_BAM_filtered", ''.join(["{SAMPLE}_mapq", str(config["bam_features"]["MAPQ_threshold"]), "_", DUP, "_sorted.bam"])),
        bai = os.path.join("01_BAM_filtered", ''.join(["{SAMPLE}_mapq", str(config["bam_features"]["MAPQ_threshold"]), "_", DUP, "_sorted.bai"]))
    output:
        normalized_bigWig = os.path.join("03_bigWig_bamCoverage/RPGC_normalized/", ''.join(["{SAMPLE}_mapq", str(config["bam_features"]["MAPQ_threshold"]), "_", DUP, "_RPGC.normalized_bs", str(config["bigWig_binSize"]), ".bw"])),
    params:
        sample = "{SAMPLE}",
        blacklist_option = blacklist_option,
        genomeSize = genomeSize,
        ignore_for_normalization_option = ignore_for_normalization_option,
        read_extension = read_extension,
        bw_binSize = config["bigWig_binSize"]
    threads:
        max(math.floor(workflow.cores/len(SAMPLENAMES)), 1)
    log:
        out = "03_bigWig_bamCoverage/RPGC_normalized/logs/{SAMPLE}_bamCoverage_log.out",
        err = "03_bigWig_bamCoverage/RPGC_normalized/logs/{SAMPLE}_bamCoverage_log.err"
    benchmark:
        "benchmarks/normalized_bigWig/normalized_bigWig---{SAMPLE}_benchmark.txt"
    shell:
        """
        printf '\033[1;36m{params.sample}: generating RPGC normalized bigWig...\\n\033[0m'

        mkdir -p 03_bigWig_bamCoverage/RPGC_normalized/logs

        $CONDA_PREFIX/bin/bamCoverage \
        -b {input.bam} \
        -o {output.normalized_bigWig} \
        --binSize {params.bw_binSize} \
        --normalizeUsing RPGC \
        --effectiveGenomeSize {params.genomeSize} \
        {params.ignore_for_normalization_option} \
        {params.blacklist_option} \
	    --samFlagExclude 1024 \
        {params.read_extension} \
        -p {threads} > {log.out} 2> {log.err}
        """



rule raw_bigWig:
    input:
        bam = os.path.join("01_BAM_filtered", ''.join(["{SAMPLE}_mapq", str(config["bam_features"]["MAPQ_threshold"]), "_", DUP, "_sorted.bam"])),
        bai = os.path.join("01_BAM_filtered", ''.join(["{SAMPLE}_mapq", str(config["bam_features"]["MAPQ_threshold"]), "_", DUP, "_sorted.bai"]))
    output:
        raw_bigWig = os.path.join("03_bigWig_bamCoverage/raw_coverage/", ''.join(["{SAMPLE}_mapq", str(config["bam_features"]["MAPQ_threshold"]), "_", DUP, "_raw.coverage_bs", str(config["bigWig_binSize"]), ".bw"])),
    params:
        sample = "{SAMPLE}",
        blacklist_option = blacklist_option,
        genomeSize = genomeSize,
        ignore_for_normalization_option = ignore_for_normalization_option,
        read_extension = read_extension,
        bw_binSize = config["bigWig_binSize"]
    threads:
        max(math.floor(workflow.cores/len(SAMPLENAMES)), 1)
    log:
        out = "03_bigWig_bamCoverage/raw_coverage/logs/{SAMPLE}_fragmentSize_distribution_log.out",
        err = "03_bigWig_bamCoverage/raw_coverage/logs/{SAMPLE}_fragmentSize_distribution_log.err"
    benchmark:
        "benchmarks/raw_bigWig/raw_bigWig---{SAMPLE}_benchmark.txt"
    shell:
        """
        printf '\033[1;36m{params.sample}: generating raw coverage bigWig...\\n\033[0m'

        mkdir -p 03_bigWig_bamCoverage/raw_coverage/logs

        $CONDA_PREFIX/bin/bamCoverage \
        -b {input.bam} \
        -o {output.raw_bigWig} \
        --binSize {params.bw_binSize} \
        --normalizeUsing None \
        --effectiveGenomeSize {params.genomeSize} \
        {params.ignore_for_normalization_option} \
        {params.blacklist_option} \
	    --samFlagExclude 1024 \
        {params.read_extension} \
        -p {threads} > {log.out} 2> {log.err}
        """

# ------------------------------------------------------------------------------

rule multiBigwigSummary_wholeGenome_targets:
    input:
        all_norm_bigwig = expand(os.path.join("03_bigWig_bamCoverage/RPGC_normalized/", ''.join(["{sample}_mapq", str(config["bam_features"]["MAPQ_threshold"]), "_", DUP, "_RPGC.normalized_bs", str(config["bigWig_binSize"]), ".bw"])), sample = TARGETNAMES),
    output:
        multiBigWig_matrix_wholeGenome = "05_Quality_controls_and_statistics/sample_comparisons_wholeGenome/multiBigWigSummary_matrix_wholeGenome_targets.npz"
    params:
        labels = ' '.join(TARGETNAMES),
        blacklist_option = blacklist_option,
        chromosomes_to_skip_option = chromosomes_to_skip_option
    threads:
        max((workflow.cores-1), 1)
    log:
        out = "05_Quality_controls_and_statistics/sample_comparisons_wholeGenome/logs/multiBigWigSummary_matrix_wholeGenome_targets_log.out",
        err = "05_Quality_controls_and_statistics/sample_comparisons_wholeGenome/logs/multiBigWigSummary_matrix_wholeGenome_targets_log.err"
    benchmark:
        "benchmarks/multiBigwigSummary_wholeGenome_targets/multiBigwigSummary_wholeGenome_targets---allSamples_benchmark.txt"
    shell:
        """
        printf '\033[1;36mComputing multiBigwigSummary matrix (whole genome - TARGETS)...\\n\033[0m'

        mkdir -p 05_Quality_controls_and_statistics/sample_comparisons_wholeGenome/logs

        $CONDA_PREFIX/bin/multiBigwigSummary bins \
        -b {input.all_norm_bigwig} \
        -o {output.multiBigWig_matrix_wholeGenome} \
        --labels {params.labels} \
        --binSize 1000 \
        {params.chromosomes_to_skip_option} \
        {params.blacklist_option} \
        -p {threads} > {log.out} 2> {log.err}
        """



rule correlations_wholeGenome_targets:
    input:
        multiBigWig_matrix_wholeGenome = "05_Quality_controls_and_statistics/sample_comparisons_wholeGenome/multiBigWigSummary_matrix_wholeGenome_targets.npz"
    output:
        correlation_heatmap_wholeGenome_pearson = "05_Quality_controls_and_statistics/sample_comparisons_wholeGenome/sample_pearson.correlation_heatmap_wholeGenome_targets.pdf",
        correlation_heatmap_wholeGenome_spearman = "05_Quality_controls_and_statistics/sample_comparisons_wholeGenome/sample_spearman.correlation_heatmap_wholeGenome_targets.pdf",
        correlation_heatmap_wholeGenome_pearson_matrix = "05_Quality_controls_and_statistics/sample_comparisons_wholeGenome/sample_pearson.correlation_heatmap_wholeGenome_targets_matrix.txt",
        correlation_heatmap_wholeGenome_spearman_matrix = "05_Quality_controls_and_statistics/sample_comparisons_wholeGenome/sample_spearman.correlation_heatmap_wholeGenome_targets_matrix.txt"
    params:
        labels = ' '.join(TARGETNAMES),
        blacklist = blacklist,
        ignore_for_normalization = ignore_for_normalization,
        heatmap_color = config["correlation_heatmap_colorMap"]
    threads: 1
    log:
        out_pearson = "05_Quality_controls_and_statistics/sample_comparisons_wholeGenome/logs/sample_pearson.correlation_heatmap_wholeGenome_targets_log.out",
        err_pearson = "05_Quality_controls_and_statistics/sample_comparisons_wholeGenome/logs/sample_pearson.correlation_heatmap_wholeGenome_targets_log.err",
        out_spearman = "05_Quality_controls_and_statistics/sample_comparisons_wholeGenome/logs/sample_spearman.correlation_heatmap_wholeGenome_targets_log.out",
        err_spearman = "05_Quality_controls_and_statistics/sample_comparisons_wholeGenome/logs/sample_spearman.correlation_heatmap_wholeGenome_targets_log.err"
    benchmark:
        "benchmarks/correlations_wholeGenome_targets/correlations_wholeGenome_targets---allSamples_benchmark.txt"
    shell:
        """
        printf '\033[1;36mPlotting sample correlations (whole genome - TARGETS)...\\n\033[0m'

        $CONDA_PREFIX/bin/plotCorrelation \
        -in {input.multiBigWig_matrix_wholeGenome} \
        --labels {params.labels} \
        --corMethod pearson \
        --whatToPlot heatmap \
        --skipZeros \
        --plotNumbers \
        --removeOutliers \
        --zMin 0 \
        --zMax 1 \
        --plotTitle 'Pearson correlation whole genome RPGC normalized coverage (TARGETS)' \
        --plotFile {output.correlation_heatmap_wholeGenome_pearson} \
        --outFileCorMatrix {output.correlation_heatmap_wholeGenome_pearson_matrix} \
        --colorMap {params.heatmap_color} > {log.out_pearson} 2> {log.err_pearson}


        $CONDA_PREFIX/bin/plotCorrelation \
        -in {input.multiBigWig_matrix_wholeGenome} \
        --labels {params.labels} \
        --corMethod spearman \
        --whatToPlot heatmap \
        --skipZeros \
        --plotNumbers \
        --removeOutliers \
        --zMin 0 \
        --zMax 1 \
        --plotTitle 'Spearman correlation whole genome RPGC normalized coverage (TARGETS)' \
        --plotFile {output.correlation_heatmap_wholeGenome_spearman} \
        --outFileCorMatrix {output.correlation_heatmap_wholeGenome_spearman_matrix} \
        --colorMap {params.heatmap_color} > {log.out_spearman} 2> {log.err_spearman}
        """



rule PCA_wholeGenome_targets:
    input:
        multiBigWig_matrix_wholeGenome = "05_Quality_controls_and_statistics/sample_comparisons_wholeGenome/multiBigWigSummary_matrix_wholeGenome_targets.npz"
    output:
        PCA_wholeGenome_12 = "05_Quality_controls_and_statistics/sample_comparisons_wholeGenome/sample_correlation_PCA.1-2_heatmap_wholeGenome_targets.pdf",
        PCA_wholeGenome_23 = "05_Quality_controls_and_statistics/sample_comparisons_wholeGenome/sample_correlation_PCA.2-3_heatmap_wholeGenome_targets.pdf"
    params:
        labels = ' '.join(TARGETNAMES),
        blacklist = blacklist,
        ignore_for_normalization = ignore_for_normalization,
        heatmap_color = config["correlation_heatmap_colorMap"]
    threads: 1
    log:
        out_12 = "05_Quality_controls_and_statistics/sample_comparisons_wholeGenome/logs/sample_correlation_PCA.1-2_heatmap_wholeGenome_targets_log.out",
        err_12 = "05_Quality_controls_and_statistics/sample_comparisons_wholeGenome/logs/sample_correlation_PCA.1-2_heatmap_wholeGenome_targets_log.err",
        out_23 = "05_Quality_controls_and_statistics/sample_comparisons_wholeGenome/logs/sample_correlation_PCA.2-3_heatmap_wholeGenome_targets_log.out",
        err_23 = "05_Quality_controls_and_statistics/sample_comparisons_wholeGenome/logs/sample_correlation_PCA.2-3_heatmap_wholeGenome_targets_log.err"
    benchmark:
        "benchmarks/multiBigWig_matrix_wholeGenome_targets/multiBigWig_matrix_wholeGenome_targets---allSamples_benchmark.txt"
    shell:
        """
        printf '\033[1;36mPlotting PCA (whole genome - TARGETS)...\\n\033[0m'

        $CONDA_PREFIX/bin/plotPCA \
        -in {input.multiBigWig_matrix_wholeGenome} \
        --labels {params.labels} \
        --PCs 1 2 \
        --plotTitle 'PCA whole genome (TARGETS): PC1 vs PC2 (RPGC normalized coverage)' \
        --plotFile {output.PCA_wholeGenome_12} > {log.out_12} 2> {log.err_12}

        $CONDA_PREFIX/bin/plotPCA \
        -in {input.multiBigWig_matrix_wholeGenome} \
        --labels {params.labels} \
        --PCs 2 3 \
        --plotTitle 'PCA whole genome (TARGETS): PC2 vs PC3 (RPGC normalized coverage)' \
        --plotFile {output.PCA_wholeGenome_23} > {log.out_23} 2> {log.err_23}
        """

##

rule multiBigwigSummary_wholeGenome_inputs:
    input:
        all_norm_bigwig = expand(os.path.join("03_bigWig_bamCoverage/RPGC_normalized/", ''.join(["{sample}_mapq", str(config["bam_features"]["MAPQ_threshold"]), "_", DUP, "_RPGC.normalized_bs", str(config["bigWig_binSize"]), ".bw"])), sample = INPUTNAMES),
    output:
        multiBigWig_matrix_wholeGenome = "05_Quality_controls_and_statistics/sample_comparisons_wholeGenome/multiBigWigSummary_matrix_wholeGenome_inputs.npz"
    params:
        labels = ' '.join(INPUTNAMES),
        blacklist_option = blacklist_option,
        chromosomes_to_skip_option = chromosomes_to_skip_option
    threads:
        max((workflow.cores-1), 1)
    log:
        out = "05_Quality_controls_and_statistics/sample_comparisons_wholeGenome/logs/multiBigWigSummary_matrix_wholeGenome_inputs_log.out",
        err = "05_Quality_controls_and_statistics/sample_comparisons_wholeGenome/logs/multiBigWigSummary_matrix_wholeGenome_inputs_log.err"
    benchmark:
        "benchmarks/multiBigwigSummary_wholeGenome_inputs/multiBigwigSummary_wholeGenome_inputs---allSamples_benchmark.txt"
    shell:
        """
        printf '\033[1;36mComputing multiBigwigSummary matrix (whole genome - INPUTS)...\\n\033[0m'

        mkdir -p 05_Quality_controls_and_statistics/sample_comparisons_wholeGenome/logs

        $CONDA_PREFIX/bin/multiBigwigSummary bins \
        -b {input.all_norm_bigwig} \
        -o {output.multiBigWig_matrix_wholeGenome} \
        --labels {params.labels} \
        --binSize 1000 \
        {params.chromosomes_to_skip_option} \
        {params.blacklist_option} \
        -p {threads} > {log.out} 2> {log.err}
        """



rule correlations_wholeGenome_inputs:
    input:
        multiBigWig_matrix_wholeGenome = "05_Quality_controls_and_statistics/sample_comparisons_wholeGenome/multiBigWigSummary_matrix_wholeGenome_inputs.npz"
    output:
        correlation_heatmap_wholeGenome_pearson = "05_Quality_controls_and_statistics/sample_comparisons_wholeGenome/sample_pearson.correlation_heatmap_wholeGenome_inputs.pdf",
        correlation_heatmap_wholeGenome_spearman = "05_Quality_controls_and_statistics/sample_comparisons_wholeGenome/sample_spearman.correlation_heatmap_wholeGenome_inputs.pdf",
        correlation_heatmap_wholeGenome_pearson_matrix = "05_Quality_controls_and_statistics/sample_comparisons_wholeGenome/sample_pearson.correlation_heatmap_wholeGenome_inputs_matrix.txt",
        correlation_heatmap_wholeGenome_spearman_matrix = "05_Quality_controls_and_statistics/sample_comparisons_wholeGenome/sample_spearman.correlation_heatmap_wholeGenome_inputs_matrix.txt"
    params:
        labels = ' '.join(INPUTNAMES),
        blacklist = blacklist,
        ignore_for_normalization = ignore_for_normalization,
        heatmap_color = config["correlation_heatmap_colorMap"]
    threads: 1
    log:
        out_pearson = "05_Quality_controls_and_statistics/sample_comparisons_wholeGenome/logs/sample_pearson.correlation_heatmap_wholeGenome_inputs_log.out",
        err_pearson = "05_Quality_controls_and_statistics/sample_comparisons_wholeGenome/logs/sample_pearson.correlation_heatmap_wholeGenome_inputs_log.err",
        out_spearman = "05_Quality_controls_and_statistics/sample_comparisons_wholeGenome/logs/sample_spearman.correlation_heatmap_wholeGenome_inputs_log.out",
        err_spearman = "05_Quality_controls_and_statistics/sample_comparisons_wholeGenome/logs/sample_spearman.correlation_heatmap_wholeGenome_inputs_log.err"
    benchmark:
        "benchmarks/correlations_wholeGenome_inputs/correlations_wholeGenome_inputs---allSamples_benchmark.txt"
    shell:
        """
        printf '\033[1;36mPlotting sample correlations (whole genome - INPUTS)...\\n\033[0m'

        $CONDA_PREFIX/bin/plotCorrelation \
        -in {input.multiBigWig_matrix_wholeGenome} \
        --labels {params.labels} \
        --corMethod pearson \
        --whatToPlot heatmap \
        --skipZeros \
        --plotNumbers \
        --removeOutliers \
        --zMin 0 \
        --zMax 1 \
        --plotTitle 'Pearson correlation whole genome RPGC normalized coverage (INPUTS)' \
        --plotFile {output.correlation_heatmap_wholeGenome_pearson} \
        --outFileCorMatrix {output.correlation_heatmap_wholeGenome_pearson_matrix} \
        --colorMap {params.heatmap_color} > {log.out_pearson} 2> {log.err_pearson}


        $CONDA_PREFIX/bin/plotCorrelation \
        -in {input.multiBigWig_matrix_wholeGenome} \
        --labels {params.labels} \
        --corMethod spearman \
        --whatToPlot heatmap \
        --skipZeros \
        --plotNumbers \
        --removeOutliers \
        --zMin 0 \
        --zMax 1 \
        --plotTitle 'Spearman correlation whole genome RPGC normalized coverage (INPUTS)' \
        --plotFile {output.correlation_heatmap_wholeGenome_spearman} \
        --outFileCorMatrix {output.correlation_heatmap_wholeGenome_spearman_matrix} \
        --colorMap {params.heatmap_color} > {log.out_spearman} 2> {log.err_spearman}
        """



rule PCA_wholeGenome_inputs:
    input:
        multiBigWig_matrix_wholeGenome = "05_Quality_controls_and_statistics/sample_comparisons_wholeGenome/multiBigWigSummary_matrix_wholeGenome_inputs.npz"
    output:
        PCA_wholeGenome_12 = "05_Quality_controls_and_statistics/sample_comparisons_wholeGenome/sample_correlation_PCA.1-2_heatmap_wholeGenome_inputs.pdf",
        PCA_wholeGenome_23 = "05_Quality_controls_and_statistics/sample_comparisons_wholeGenome/sample_correlation_PCA.2-3_heatmap_wholeGenome_inputs.pdf"
    params:
        labels = ' '.join(INPUTNAMES),
        blacklist = blacklist,
        ignore_for_normalization = ignore_for_normalization,
        heatmap_color = config["correlation_heatmap_colorMap"]
    threads: 1
    log:
        out_12 = "05_Quality_controls_and_statistics/sample_comparisons_wholeGenome/logs/sample_correlation_PCA.1-2_heatmap_wholeGenome_inputs_log.out",
        err_12 = "05_Quality_controls_and_statistics/sample_comparisons_wholeGenome/logs/sample_correlation_PCA.1-2_heatmap_wholeGenome_inputs_log.err",
        out_23 = "05_Quality_controls_and_statistics/sample_comparisons_wholeGenome/logs/sample_correlation_PCA.2-3_heatmap_wholeGenome_inputs_log.out",
        err_23 = "05_Quality_controls_and_statistics/sample_comparisons_wholeGenome/logs/sample_correlation_PCA.2-3_heatmap_wholeGenome_inputs_log.err"
    benchmark:
        "benchmarks/multiBigWig_matrix_wholeGenome_inputs/multiBigWig_matrix_wholeGenome_inputs---allSamples_benchmark.txt"
    shell:
        """
        printf '\033[1;36mPlotting PCA (whole genome - INPUTS)...\\n\033[0m'

        $CONDA_PREFIX/bin/plotPCA \
        -in {input.multiBigWig_matrix_wholeGenome} \
        --labels {params.labels} \
        --PCs 1 2 \
        --plotTitle 'PCA whole genome (INPUTS): PC1 vs PC2 (RPGC normalized coverage)' \
        --plotFile {output.PCA_wholeGenome_12} > {log.out_12} 2> {log.err_12}

        $CONDA_PREFIX/bin/plotPCA \
        -in {input.multiBigWig_matrix_wholeGenome} \
        --labels {params.labels} \
        --PCs 2 3 \
        --plotTitle 'PCA whole genome (INPUTS): PC2 vs PC3 (RPGC normalized coverage)' \
        --plotFile {output.PCA_wholeGenome_23} > {log.out_23} 2> {log.err_23}
        """


# ------------------------------------------------------------------------------

if ((eval(str(config["bam_features"]["paired_end"])) == True)):
    rule macs_callpeak_PE:
        input:
            target_bam = os.path.join("01_BAM_filtered", ''.join(["{TARGET}_mapq", str(config["bam_features"]["MAPQ_threshold"]), "_", DUP, "_sorted.bam"])),
            target_bai = os.path.join("01_BAM_filtered", ''.join(["{TARGET}_mapq", str(config["bam_features"]["MAPQ_threshold"]), "_", DUP, "_sorted.bai"])),
            control_bam = control_bam
        output:
            peaksPE = "04_Called_peaks/{TARGET}.filtered.BAMPE_peaks.xls"
        params:
            sample = "{TARGET}",
            macs_version = macs_version,
            sample_config_table = config["workflow_configuration"]["sample_config_table"],
            input_suffix = "_mapq"+str(config["bam_features"]["MAPQ_threshold"])+"_"+DUP+"_sorted.bam",
            read_extension = read_extension,
            genomeSize = genomeSize,
            macs_qValue_cutoff = config["macs_qValue_cutoff"],
            blacklist = blacklist
        threads:
            max(math.floor(workflow.cores/len(TARGETNAMES)), 1)
        log:
            out = "04_Called_peaks/logs/{TARGET}_macs.callpeak.BAMPE_log.out",
            err = "04_Called_peaks/logs/{TARGET}_macs.callpeak.BAMPE_log.err"
        benchmark:
            "benchmarks/macs_callpeak_PE/macs_callpeak_PE---{TARGET}_benchmark.txt"
        shell:
            """
            printf '\033[1;36m{params.sample}: calling peaks ({params.macs_version})...\\n\033[0m'

            mkdir -p 04_Called_peaks/logs

            INPUT_ID=$(awk -v s="{params.sample}" '$1==s {{print $2; exit}}' {params.sample_config_table})
            INPUT_LC=$(printf '%s' "$INPUT_ID" | tr '[:upper:]' '[:lower:]')
            CALL_BROAD=$(awk -v s="{params.sample}" '$1==s {{print $3; exit}}' {params.sample_config_table} | sed -e 's/\\(.*\\)/\\L\\1/')

            if [ $CALL_BROAD == "false" ]; then
                BROAD=""
            else
                BROAD="--broad"
            fi

            # build the control (-c) argument; drop it entirely when input is 'none'
            if [ -z "$INPUT_ID" ] || [ "$INPUT_LC" == "none" ]; then
                CONTROL=""
                printf '\033[1;33m{params.sample}: calling peaks WITHOUT input control...\\n\033[0m'
            else
                CONTROL="-c 01_BAM_filtered/${{INPUT_ID}}{params.input_suffix}"
            fi

            $CONDA_PREFIX/bin/{params.macs_version} callpeak \
            -t {input.target_bam} \
            ${{CONTROL}} \
            -f BAMPE \
            -g {params.genomeSize} \
            -q {params.macs_qValue_cutoff} \
            --keep-dup all \
            --outdir 04_Called_peaks \
            --name {params.sample}.filtered.BAMPE ${{BROAD}} > {log.err} 2> {log.out}
            """
else:
    rule phantom_SE:
        input:
            target_bam = os.path.join("01_BAM_filtered", ''.join(["{TARGET}_mapq", str(config["bam_features"]["MAPQ_threshold"]), "_", DUP, "_sorted.bam"])),
            target_bai = os.path.join("01_BAM_filtered", ''.join(["{TARGET}_mapq", str(config["bam_features"]["MAPQ_threshold"]), "_", DUP, "_sorted.bai"])),
            control_bam = control_bam
        output:
            phantom = '04_Called_peaks/phantom/{TARGET}.phantom.spp.out'
        params:
            sample = "{TARGET}",
            sample_config_table = config["workflow_configuration"]["sample_config_table"],
            input_suffix = "_mapq"+str(config["bam_features"]["MAPQ_threshold"])+"_"+DUP+"_sorted.bam",
            genomeSize = genomeSize,
            macs_qValue_cutoff = config["macs_qValue_cutoff"],
            blacklist = blacklist
        threads:
            max((workflow.cores-1), 1)
        log:
            out = '04_Called_peaks/phantom/logs/{TARGET}.phantom.log'
        benchmark:
            "benchmarks/phantom_SE/phantom_SE---{TARGET}_benchmark.txt"
        shell:
            """
            printf '\033[1;36m{params.sample}: calculating phantom peak...\\n\033[0m'
            mkdir -p 04_Called_peaks/phantom/logs

            INPUT_ID=$(awk -v s="{params.sample}" '$1==s {{print $2; exit}}' {params.sample_config_table})
            INPUT_LC=$(printf '%s' "$INPUT_ID" | tr '[:upper:]' '[:lower:]')

            # drop the -i control argument when the target has no input ('none')
            if [ -z "$INPUT_ID" ] || [ "$INPUT_LC" == "none" ]; then
                INPUT_ARG=""
                printf '\033[1;33m{params.sample}: estimating fragment length WITHOUT input control...\\n\033[0m'
            else
                INPUT_ARG="-i=01_BAM_filtered/${{INPUT_ID}}{params.input_suffix}"
            fi

            ${{CONDA_PREFIX}}/bin/Rscript ${{CONDA_PREFIX}}/bin/run_spp.R -rf -c='{input.target_bam}' ${{INPUT_ARG}} -savp -out={output.phantom} &> {log.out}
            """



    rule fragment_length:
        input:
            phantom = '04_Called_peaks/phantom/{TARGET}.phantom.spp.out'
        output:
            fragment_length_phanthom = temp('04_Called_peaks/phantom/{TARGET}.fragment_length')
        benchmark:
            "benchmarks/fragment_length/fragment_length---{TARGET}_benchmark.txt"
        shell:
            """
            awk '{{print $3}}' < {input.phantom} | tr ',' '\\t' | awk '{{if($1!=0) print $1; else print $2}}' > {output.fragment_length_phanthom}
            """



    rule macs_callpeak_SE:
        input:
            target_bam = os.path.join("01_BAM_filtered", ''.join(["{TARGET}_mapq", str(config["bam_features"]["MAPQ_threshold"]), "_", DUP, "_sorted.bam"])),
            target_bai = os.path.join("01_BAM_filtered", ''.join(["{TARGET}_mapq", str(config["bam_features"]["MAPQ_threshold"]), "_", DUP, "_sorted.bai"])),
            control_bam = control_bam,
            phantom = '04_Called_peaks/phantom/{TARGET}.fragment_length'
        output:
            peaksSE = "04_Called_peaks/{TARGET}.filtered.BAM_peaks.xls"
        params:
            sample = "{TARGET}",
            macs_version = macs_version,
            sample_config_table = config["workflow_configuration"]["sample_config_table"],
            input_suffix = "_mapq"+str(config["bam_features"]["MAPQ_threshold"])+"_"+DUP+"_sorted.bam",
            genomeSize = genomeSize,
            macs_qValue_cutoff = config["macs_qValue_cutoff"],
            blacklist = blacklist
        threads:
            max(math.floor(workflow.cores/len(TARGETNAMES)), 1)
        log:
            out = "04_Called_peaks/logs/{TARGET}_macs.callpeak.BAM_log.out",
            err = "04_Called_peaks/logs/{TARGET}_macs.callpeak.BAM_log.err"
        benchmark:
            "benchmarks/macs_callpeak_SE/macs_callpeak_SE---{TARGET}_benchmark.txt"
        shell:
            """
            printf '\033[1;36m{params.sample}: calling peaks ({params.macs_version})...\\n\033[0m'

            mkdir -p 04_Called_peaks/logs

            INPUT_ID=$(awk -v s="{params.sample}" '$1==s {{print $2; exit}}' {params.sample_config_table})
            INPUT_LC=$(printf '%s' "$INPUT_ID" | tr '[:upper:]' '[:lower:]')
            CALL_BROAD=$(awk -v s="{params.sample}" '$1==s {{print $3; exit}}' {params.sample_config_table} | sed -e 's/\\(.*\\)/\\L\\1/')

            if [ $CALL_BROAD == "false" ]; then
                BROAD=""
            else
                BROAD="--broad"
            fi

            # build the control (-c) argument; drop it entirely when input is 'none'
            if [ -z "$INPUT_ID" ] || [ "$INPUT_LC" == "none" ]; then
                CONTROL=""
                printf '\033[1;33m{params.sample}: calling peaks WITHOUT input control...\\n\033[0m'
            else
                CONTROL="-c 01_BAM_filtered/${{INPUT_ID}}{params.input_suffix}"
            fi

            EXTSIZEPHANTOM=$(cat {input.phantom})

            if [ "$EXTSIZEPHANTOM" -lt 1 ]; then
              EXTSIZEPHANTOM=200
            fi

            $CONDA_PREFIX/bin/{params.macs_version} callpeak \
            -t {input.target_bam} \
            ${{CONTROL}} \
            -f BAM \
            -g {params.genomeSize} \
            --nomodel \
            -q {params.macs_qValue_cutoff} \
            --outdir 04_Called_peaks \
            --name {params.sample}.filtered.BAM \
            --extsize $EXTSIZEPHANTOM ${{BROAD}} > {log.err} 2> {log.out}
            """

# ------------------------------------------------------------------------------

if (eval(str(config["bam_features"]["skip_bam_filtering"])) == False):
    picard_metrics_file = expand("01_BAM_filtered/MarkDuplicates_metrics/{sample}_MarkDuplicates_metrics.txt", sample = SAMPLENAMES)
    picard_metrics_dir = "01_BAM_filtered/MarkDuplicates_metrics"
else:
    picard_metrics_file = []
    picard_metrics_dir = []


if ((eval(str(config["bam_features"]["paired_end"])) == True)):
    rule multiQC_PE:
        input:
            fastqc = expand(os.path.join("02_fastQC_on_BAM_filtered/", ''.join(["{sample}_mapq", str(config["bam_features"]["MAPQ_threshold"]), "_", DUP, "_sorted_fastqc.zip"])), sample = SAMPLENAMES),
            picard_metrics = picard_metrics_file,
            flagstat = expand(os.path.join("01_BAM_filtered/flagstat/", ''.join(["{sample}_mapq", str(config["bam_features"]["MAPQ_threshold"]), "_", DUP, "_sorted_flagstat.txt"])), sample = SAMPLENAMES),
            peaks = expand("04_Called_peaks/{target}.filtered.BAMPE_peaks.xls", target = TARGETNAMES)
        output:
            multiqc_report = "05_Quality_controls_and_statistics/multiQC/multiQC_report.html"
        params:
            out_directory = "05_Quality_controls_and_statistics/multiQC/",
            multiqc_report_name = "multiQC_report.html",
            picard_metrics_dir = picard_metrics_dir
        threads: 1
        log:
            out = "05_Quality_controls_and_statistics/multiQC/multiQC_report_log.out",
            err = "05_Quality_controls_and_statistics/multiQC/multiQC_report_log.err"
        benchmark:
            "benchmarks/multiQC_PE/multiQC_PE---allSamples_benchmark.txt"
        shell:
            """
            mkdir -p 05_Quality_controls_and_statistics/multiQC/

            $CONDA_PREFIX/bin/multiqc -f \
            -o {params.out_directory} \
            -n {params.multiqc_report_name} \
            --dirs 02_fastQC_on_BAM_filtered {params.picard_metrics_dir} 01_BAM_filtered/flagstat 04_Called_peaks > {log.err} 2> {log.out}
            """
else:
    rule multiQC_SE:
        input:
            fastqc = expand(os.path.join("02_fastQC_on_BAM_filtered/", ''.join(["{sample}_mapq", str(config["bam_features"]["MAPQ_threshold"]), "_", DUP, "_sorted_fastqc.zip"])), sample = SAMPLENAMES),
            picard_metrics = picard_metrics_file,
            flagstat = expand(os.path.join("01_BAM_filtered/flagstat/", ''.join(["{sample}_mapq", str(config["bam_features"]["MAPQ_threshold"]), "_", DUP, "_sorted_flagstat.txt"])), sample = SAMPLENAMES),
            peaks = expand("04_Called_peaks/{target}.filtered.BAM_peaks.xls", target = TARGETNAMES),
            phanthom = expand('04_Called_peaks/phantom/{target}.phantom.spp.out', target = TARGETNAMES)
        output:
            multiqc_report = "05_Quality_controls_and_statistics/multiQC/multiQC_report.html"
        params:
            out_directory = "05_Quality_controls_and_statistics/multiQC/",
            multiqc_report_name = "multiQC_report.html",
            picard_metrics_dir = picard_metrics_dir
        threads: 1
        log:
            out = "05_Quality_controls_and_statistics/multiQC/multiQC_report_log.out",
            err = "05_Quality_controls_and_statistics/multiQC/multiQC_report_log.err"
        benchmark:
            "benchmarks/multiQC_SE/multiQC_SE---allSamples_benchmark.txt"
        shell:
            """
            printf '\033[1;36mGenerating multiQC report...\\n\033[0m'

            mkdir -p 05_Quality_controls_and_statistics/multiQC/

            $CONDA_PREFIX/bin/multiqc -f \
            -o {params.out_directory} \
            -n {params.multiqc_report_name} \
            --dirs 02_fastQC_on_BAM_filtered {params.picard_metrics_dir} 01_BAM_filtered/flagstat 04_Called_peaks > {log.err} 2> {log.out}
            """

# ------------------------------------------------------------------------------

if ((eval(str(config["bam_features"]["paired_end"])) == True)):
    rule merge_all_peaks_PE:
        input:
            peaks = expand("04_Called_peaks/{target}.filtered.BAMPE_peaks.xls", target = TARGETNAMES)
        output:
            concat_peaks = temp("05_Quality_controls_and_statistics/sample_comparisons_atPeaks/all_peaks_concat.bed"),
            concat_peaks_sorted = temp("05_Quality_controls_and_statistics/sample_comparisons_atPeaks/all_peaks_concat_sorted.bed"),
            merged_peaks_sorted = "05_Quality_controls_and_statistics/sample_comparisons_atPeaks/all_peaks_merged_sorted.bed"
        params:
            labels = ' '.join(SAMPLENAMES),
            peak_files = ' '.join([PEAK_FILE[t] for t in TARGETNAMES]),
            blacklist = blacklist,
            ignore_for_normalization = ignore_for_normalization
        threads:
            max((workflow.cores-1), 1)
        benchmark:
            "benchmarks/merge_all_peaks_PE/merge_all_peaks_PE---allTargets_benchmark.txt"
        shell:
            """
            printf '\033[1;36mMerging all peaks...\\n\033[0m'

            mkdir -p 05_Quality_controls_and_statistics/sample_comparisons_atPeaks/

            # peak files of the targets of this run only (not the *_peaks_chr copies or files left by other runs)
            PEAK_LIST="{params.peak_files}"

            for i in ${{PEAK_LIST}}
            do
                cut -f 1-6 $i >> {output.concat_peaks}
            done

            sort -V -k1,1 -k2,2 {output.concat_peaks} > {output.concat_peaks_sorted}

            $CONDA_PREFIX/bin/bedtools merge -i {output.concat_peaks_sorted} | sort -V -k1,1 -k2,2 > {output.merged_peaks_sorted}
            """
else:
    rule merge_all_peaks_SE:
        input:
            peaks = expand("04_Called_peaks/{target}.filtered.BAM_peaks.xls", target = TARGETNAMES)
        output:
            concat_peaks = temp("05_Quality_controls_and_statistics/sample_comparisons_atPeaks/all_peaks_concat.bed"),
            concat_peaks_sorted = temp("05_Quality_controls_and_statistics/sample_comparisons_atPeaks/all_peaks_concat_sorted.bed"),
            merged_peaks_sorted = "05_Quality_controls_and_statistics/sample_comparisons_atPeaks/all_peaks_merged_sorted.bed"
        params:
            labels = ' '.join(SAMPLENAMES),
            peak_files = ' '.join([PEAK_FILE[t] for t in TARGETNAMES]),
            blacklist = blacklist,
            ignore_for_normalization = ignore_for_normalization
        threads:
            workflow.cores
        benchmark:
            "benchmarks/merge_all_peaks_SE/merge_all_peaks_SE---allTargets_benchmark.txt"
        shell:
            """
            printf '\033[1;36mMerging all peaks...\\n\033[0m'

            mkdir -p 05_Quality_controls_and_statistics/sample_comparisons_atPeaks/

            # peak files of the targets of this run only (not the *_peaks_chr copies or files left by other runs)
            PEAK_LIST="{params.peak_files}"

            for i in ${{PEAK_LIST}}
            do
                cut -f 1-6 $i >> {output.concat_peaks}
            done

            sort -V -k1,1 -k2,2 {output.concat_peaks} > {output.concat_peaks_sorted}

            $CONDA_PREFIX/bin/bedtools merge -i {output.concat_peaks_sorted} | sort -V -k1,1 -k2,2 > {output.merged_peaks_sorted}
            """



rule multiBigwigSummary_atPeaks:
    input:
        all_norm_bigwig = expand(os.path.join("03_bigWig_bamCoverage/RPGC_normalized/", ''.join(["{target}_mapq", str(config["bam_features"]["MAPQ_threshold"]), "_", DUP, "_RPGC.normalized_bs", str(config["bigWig_binSize"]), ".bw"])), target = TARGETNAMES),
        merged_peaks_sorted = "05_Quality_controls_and_statistics/sample_comparisons_atPeaks/all_peaks_merged_sorted.bed"
    output:
        multiBigWig_matrix_atPeaks = "05_Quality_controls_and_statistics/sample_comparisons_atPeaks/multiBigWigSummary_matrix_atPeaks.npz"
    params:
        labels = ' '.join(TARGETNAMES),
        blacklist_option = blacklist_option,
        chromosomes_to_skip_option = chromosomes_to_skip_option
    threads:
        max((workflow.cores-1), 1)
    log:
        out = "05_Quality_controls_and_statistics/sample_comparisons_atPeaks/logs/multiBigWigSummary_matrix_atPeaks_log.out",
        err = "05_Quality_controls_and_statistics/sample_comparisons_atPeaks/logs/multiBigWigSummary_matrix_atPeaks_log.err"
    benchmark:
        "benchmarks/all_norm_bigwig/all_norm_bigwig---allTargets_benchmark.txt"
    shell:
        """
        printf '\033[1;36mComputing multiBigwigSummary matrix (at peaks)...\\n\033[0m'

        mkdir -p 05_Quality_controls_and_statistics/sample_comparisons_atPeaks/logs

        $CONDA_PREFIX/bin/multiBigwigSummary BED-file \
        --BED {input.merged_peaks_sorted} \
        -b {input.all_norm_bigwig} \
        -o {output.multiBigWig_matrix_atPeaks} \
        --labels {params.labels} \
        --binSize 1000 \
        {params.chromosomes_to_skip_option} \
        {params.blacklist_option} \
        -p {threads} > {log.out} 2> {log.err}
        """



rule correlations_atPeaks:
    input:
        multiBigWig_matrix_atPeaks = "05_Quality_controls_and_statistics/sample_comparisons_atPeaks/multiBigWigSummary_matrix_atPeaks.npz"
    output:
        correlation_heatmap_atPeaks_pearson = "05_Quality_controls_and_statistics/sample_comparisons_atPeaks/sample_pearson.correlation_heatmap_atPeaks.pdf",
        correlation_heatmap_atPeaks_spearman = "05_Quality_controls_and_statistics/sample_comparisons_atPeaks/sample_spearman.correlation_heatmap_atPeaks.pdf",
        correlation_heatmap_atPeaks_pearson_matrix = "05_Quality_controls_and_statistics/sample_comparisons_atPeaks/sample_pearson.correlation_heatmap_atPeaks_matrix.txt",
        correlation_heatmap_atPeaks_spearman_matrix = "05_Quality_controls_and_statistics/sample_comparisons_atPeaks/sample_spearman.correlation_heatmap_atPeaks_matrix.txt"
    params:
        labels = ' '.join(TARGETNAMES),
        blacklist = blacklist,
        ignore_for_normalization = ignore_for_normalization,
        heatmap_color = config["correlation_heatmap_colorMap"]
    threads: 1
    log:
        out_pearson = "05_Quality_controls_and_statistics/sample_comparisons_atPeaks/logs/sample_pearson.correlation_heatmap_atPeaks_log.out",
        err_pearson = "05_Quality_controls_and_statistics/sample_comparisons_atPeaks/logs/sample_pearson.correlation_heatmap_atPeaks_log.err",
        out_spearman = "05_Quality_controls_and_statistics/sample_comparisons_atPeaks/logs/sample_spearman.correlation_heatmap_atPeaks_log.out",
        err_spearman = "05_Quality_controls_and_statistics/sample_comparisons_atPeaks/logs/sample_spearman.correlation_heatmap_atPeaks_log.err"
    benchmark:
        "benchmarks/correlations_atPeaks/correlations_atPeaks---allTargets_benchmark.txt"
    shell:
        """
        printf '\033[1;36mPlotting sample correlations (at peaks)...\\n\033[0m'

        $CONDA_PREFIX/bin/plotCorrelation \
        -in {input.multiBigWig_matrix_atPeaks} \
        --labels {params.labels} \
        --corMethod pearson \
        --whatToPlot heatmap \
        --skipZeros \
        --plotNumbers \
        --removeOutliers \
        --zMin 0 \
        --zMax 1 \
        --plotTitle 'Pearson correlation at peaks RPGC normalized coverage' \
        --plotFile {output.correlation_heatmap_atPeaks_pearson} \
        --outFileCorMatrix {output.correlation_heatmap_atPeaks_pearson_matrix} \
        --colorMap {params.heatmap_color} > {log.out_pearson} 2> {log.err_pearson}


        $CONDA_PREFIX/bin/plotCorrelation \
        -in {input.multiBigWig_matrix_atPeaks} \
        --labels {params.labels} \
        --corMethod spearman \
        --whatToPlot heatmap \
        --skipZeros \
        --plotNumbers \
        --removeOutliers \
        --zMin 0 \
        --zMax 1 \
        --plotTitle 'Spearman correlation at peaks RPGC normalized coverage' \
        --plotFile {output.correlation_heatmap_atPeaks_spearman} \
        --outFileCorMatrix {output.correlation_heatmap_atPeaks_spearman_matrix} \
        --colorMap {params.heatmap_color} > {log.out_spearman} 2> {log.err_spearman}
        """



rule PCA_atPeaks:
    input:
        multiBigWig_matrix_atPeaks = "05_Quality_controls_and_statistics/sample_comparisons_atPeaks/multiBigWigSummary_matrix_atPeaks.npz"
    output:
        PCA_atPeaks_12 = "05_Quality_controls_and_statistics/sample_comparisons_atPeaks/sample_correlation_PCA.1-2_heatmap_atPeaks.pdf",
        PCA_atPeaks_23 = "05_Quality_controls_and_statistics/sample_comparisons_atPeaks/sample_correlation_PCA.2-3_heatmap_atPeaks.pdf"
    params:
        labels = ' '.join(TARGETNAMES),
        blacklist = blacklist,
        ignore_for_normalization = ignore_for_normalization
    threads: 1
    log:
        out_12 = "05_Quality_controls_and_statistics/sample_comparisons_atPeaks/logs/sample_correlation_PCA.1-2_heatmap_atPeaks_log.out",
        err_12 = "05_Quality_controls_and_statistics/sample_comparisons_atPeaks/logs/sample_correlation_PCA.1-2_heatmap_atPeaks_log.err",
        out_23 = "05_Quality_controls_and_statistics/sample_comparisons_atPeaks/logs/sample_correlation_PCA.2-3_heatmap_atPeaks_log.out",
        err_23 = "05_Quality_controls_and_statistics/sample_comparisons_atPeaks/logs/sample_correlation_PCA.2-3_heatmap_atPeaks_log.err"
    benchmark:
        "benchmarks/PCA_atPeaks/PCA_atPeaks---allTargets_benchmark.txt"
    shell:
        """
        printf '\033[1;36mPlotting PCA (at peaks)...\\n\033[0m'

        $CONDA_PREFIX/bin/plotPCA \
        -in {input.multiBigWig_matrix_atPeaks} \
        --labels {params.labels} \
        --PCs 1 2 \
        --plotTitle 'PCA at peaks: PC1 vs PC2 (RPGC normalized coverage)' \
        --plotFile {output.PCA_atPeaks_12} > {log.out_12} 2> {log.err_12}

        $CONDA_PREFIX/bin/plotPCA \
        -in {input.multiBigWig_matrix_atPeaks} \
        --labels {params.labels} \
        --PCs 2 3 \
        --plotTitle 'PCA at peaks: PC2 vs PC3 (RPGC normalized coverage)' \
        --plotFile {output.PCA_atPeaks_23} > {log.out_23} 2> {log.err_23}
        """

# ------------------------------------------------------------------------------

if ((eval(str(config["bam_features"]["paired_end"])) == True)):
    rule MACS_peak_QC_PE:
        input:
            target_bam = os.path.join("01_BAM_filtered", ''.join(["{TARGET}_mapq", str(config["bam_features"]["MAPQ_threshold"]), "_", DUP, "_sorted.bam"])),
            target_bai = os.path.join("01_BAM_filtered", ''.join(["{TARGET}_mapq", str(config["bam_features"]["MAPQ_threshold"]), "_", DUP, "_sorted.bai"])),
            peaks = "04_Called_peaks/{TARGET}.filtered.BAMPE_peaks.xls"
        output:
            qc = temp("05_Quality_controls_and_statistics/peaks_stats/{TARGET}.filtered.BAMPE_peaks.qc.txt")
        params:
            sample_config_table = config["workflow_configuration"]["sample_config_table"],
            peak_prefix = "04_Called_peaks/{TARGET}.filtered.BAMPE_peaks",
            blacklist = blacklist,
            target = "{TARGET}",
            genomeSize = genomeSize
        threads:
            max(math.floor(workflow.cores/len(TARGETNAMES)), 1)
        benchmark:
            "benchmarks/MACS_peak_QC_PE/MACS_peak_QC_PE---{TARGET}_benchmark.txt"
        shell:
            """
            printf '\033[1;36m{params.target}: computing peak stats...\\n\033[0m'

            mkdir -p 05_Quality_controls_and_statistics/peaks_stats/

            # define peak file
            CALL_BROAD=$(awk -v s="{params.target}" '$1==s {{print $3; exit}}' {params.sample_config_table} | sed -e 's/\\(.*\\)/\\L\\1/')

            if [ $CALL_BROAD == "false" ]; then
                CALLING_MODE="narrow"
                PEAK="{params.peak_prefix}.narrowPeak"
                PEAK_CHR="{params.peak_prefix}_chr.narrowPeak"
            else
                CALLING_MODE="broad"
                PEAK="{params.peak_prefix}.broadPeak"
                PEAK_CHR="{params.peak_prefix}_chr.broadPeak"
            fi

            # get the number of peaks
            peak_count=$(wc -l < $PEAK)

            # get the number of mapped reads
            mapped_reads=$($CONDA_PREFIX/bin/samtools view -c -F 4 {input.target_bam})

            # calculate the number of alignments overlapping the peaks
            # exclude reads flagged as unmapped (unmapped reads will be reported when using -L)
            reads_in_peaks=$($CONDA_PREFIX/bin/samtools view -@ {threads} -c -F 4 -L $PEAK {input.target_bam})

            # calculate Fraction of Reads In Peaks
            frip=$(bc -l <<< "$reads_in_peaks/$mapped_reads")

            # compute peak genome coverage
            peak_len=$(awk '{{total+=$3-$2}}END{{print total}}' $PEAK)
            genome_size={params.genomeSize}
            genomecov=$(bc -l <<< "$peak_len/$genome_size")

            # rounding fractions
            genomecov_round=$(printf "%.5f\n" "$genomecov")
            frip_round=$(printf "%.3f\n" "$frip")

            # write peak-based QC metrics to output file
            printf '{params.target}\\t'$CALLING_MODE'\\t'$peak_count'\\t'$frip_round'\\t'$genomecov_round'\\n' > {output.qc}

	        # add chr to peak files
            if [ -n "{params.blacklist}" ]; then
                $CONDA_PREFIX/bin/bedtools subtract -nonamecheck -a $PEAK -b {params.blacklist}
            else
                cat $PEAK
            fi | awk '{{if (length($1) <3 && $1 !="MT"){{print "chr"$0}} else {{print $0}} }}' > $PEAK_CHR
	        """

    rule aggregate_FRiP_PE:
        input:
            qc = expand("05_Quality_controls_and_statistics/peaks_stats/{target}.filtered.BAMPE_peaks.qc.txt", target = TARGETNAMES)
        output:
            aggregated_qc = "05_Quality_controls_and_statistics/peaks_stats/all_samples_FRiP_report.tsv"
        params:
            all_qc = ' '.join(expand("05_Quality_controls_and_statistics/peaks_stats/{target}.filtered.BAMPE_peaks.qc.txt", target = TARGETNAMES))
        threads: 1
        benchmark:
            "benchmarks/aggregate_FRiP_PE/aggregate_FRiP_PE---allTargets_benchmark.txt"
        shell:
            """
            # print header of FRiP report
            printf 'sample\\tcalling_mode\\tn_peaks\\tFRiP\\tfraction_genome_coverage\\n' > {output.aggregated_qc}
            cat {params.all_qc} >> {output.aggregated_qc}
            """

#*******************************************************************
else:
    rule MACS_peak_QC_SE:
        input:
            target_bam = os.path.join("01_BAM_filtered", ''.join(["{TARGET}_mapq", str(config["bam_features"]["MAPQ_threshold"]), "_", DUP, "_sorted.bam"])),
            target_bai = os.path.join("01_BAM_filtered", ''.join(["{TARGET}_mapq", str(config["bam_features"]["MAPQ_threshold"]), "_", DUP, "_sorted.bai"])),
            peaks = "04_Called_peaks/{TARGET}.filtered.BAM_peaks.xls"
        output:
            qc = temp("05_Quality_controls_and_statistics/peaks_stats/{TARGET}.filtered.BAM_peaks.qc.txt")
        params:
            sample_config_table = config["workflow_configuration"]["sample_config_table"],
            peak_prefix = "04_Called_peaks/{TARGET}.filtered.BAM_peaks",
            blacklist = blacklist,
            target = "{TARGET}",
            genomeSize = genomeSize
        threads:
            max(math.floor(workflow.cores/len(TARGETNAMES)), 1)
        benchmark:
            "benchmarks/MACS_peak_QC_SE/MACS_peak_QC_SE---{TARGET}_benchmark.txt"
        shell:
            """
            printf '\033[1;36m{params.target}: computing peak stats...\\n\033[0m'

            mkdir -p 05_Quality_controls_and_statistics/peaks_stats/

            # define peak file
            CALL_BROAD=$(awk -v s="{params.target}" '$1==s {{print $3; exit}}' {params.sample_config_table} | sed -e 's/\\(.*\\)/\\L\\1/')

            if [ $CALL_BROAD == "false" ]; then
                CALLING_MODE="narrow"
                PEAK="{params.peak_prefix}.narrowPeak"
                PEAK_CHR="{params.peak_prefix}_chr.narrowPeak"
            else
                CALLING_MODE="broad"
                PEAK="{params.peak_prefix}.broadPeak"
                PEAK_CHR="{params.peak_prefix}_chr.broadPeak"
            fi

            # get the number of peaks
            peak_count=$(wc -l < $PEAK)

            # get the number of mapped reads
            mapped_reads=$($CONDA_PREFIX/bin/samtools view -c -F 4 {input.target_bam})

            # calculate the number of alignments overlapping the peaks
            # exclude reads flagged as unmapped (unmapped reads will be reported when using -L)
            reads_in_peaks=$($CONDA_PREFIX/bin/samtools view -@ {threads} -c -F 4 -L $PEAK {input.target_bam})

            # calculate Fraction of Reads In Peaks
            frip=$(bc -l <<< "$reads_in_peaks/$mapped_reads")

            # compute peak genome coverage
            peak_len=$(awk '{{total+=$3-$2}}END{{print total}}' $PEAK)
            genome_size={params.genomeSize}
            genomecov=$(bc -l <<< "$peak_len/$genome_size")

            # rounding fractions
            genomecov_round=$(printf "%.5f\n" "$genomecov")
            frip_round=$(printf "%.3f\n" "$frip")

            # write peak-based QC metrics to output file
            printf '{params.target}\\t'$CALLING_MODE'\\t'$peak_count'\\t'$frip_round'\\t'$genomecov_round'\\n' > {output.qc}

	        # add chr to peak files
            if [ -n "{params.blacklist}" ]; then
                $CONDA_PREFIX/bin/bedtools subtract -nonamecheck -a $PEAK -b {params.blacklist}
            else
                cat $PEAK
            fi | awk '{{if (length($1) <3 && $1 !="MT"){{print "chr"$0}} else {{print $0}} }}' > $PEAK_CHR
	        """

    rule aggregate_FRiP_SE:
        input:
            qc = expand("05_Quality_controls_and_statistics/peaks_stats/{target}.filtered.BAM_peaks.qc.txt", target = TARGETNAMES)
        output:
            aggregated_qc = "05_Quality_controls_and_statistics/peaks_stats/all_samples_FRiP_report.tsv"
        params:
            all_qc = ' '.join(expand("05_Quality_controls_and_statistics/peaks_stats/{target}.filtered.BAM_peaks.qc.txt", target = TARGETNAMES))
        threads: 1
        benchmark:
            "benchmarks/aggregate_FRiP_SE/aggregate_FRiP_SE---allTargets_benchmark.txt"
        shell:
            """
            # print header of FRiP report
            printf 'sample\\tcalling_mode\\tn_peaks\\tFRiP\\tfraction_genome_coverage\\n' > {output.aggregated_qc}
            cat {params.all_qc} >> {output.aggregated_qc}
            """


# >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
# GC bias correction
# >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>

# Create 2bit genome
rule convert_genome_to_2bit:
    input:
        genome = ancient(genome_fasta)
    output:
        genome_2bit = ''.join([re.sub("[.]([a-z]|[A-Z])*$", "",genome_fasta),'.2bit'])
    benchmark:
        "benchmarks/convert_genome_to_2bit/convert_genome_to_2bit---benchmark.txt"
    shell:
        """
        printf '\033[1;36mConverting genome fasta to .2bit format...\\n\033[0m'

        $CONDA_PREFIX/bin/faToTwoBit {input.genome} {output.genome_2bit}
        """

# Compute GC bias
rule compute_GC_bias:
    input:
        genome_2bit = ancient(''.join([re.sub("[.]([a-z]|[A-Z])*$", "",genome_fasta),'.2bit'])),
        sample_bam = os.path.join("01_BAM_filtered", ''.join(["{SAMPLE}_mapq", str(config["bam_features"]["MAPQ_threshold"]), "_", DUP, "_sorted.bam"])),
        sample_bai = os.path.join("01_BAM_filtered", ''.join(["{SAMPLE}_mapq", str(config["bam_features"]["MAPQ_threshold"]), "_", DUP, "_sorted.bai"])),
    output:
        GCbiasFrequenciesFile = "01_BAM_filtered/GCbias_corrected_files/GCbias_frequencies_files/{SAMPLE}_GCbiasFrequencies.txt",
        biasPlot = "01_BAM_filtered/GCbias_corrected_files/bias_plots/{SAMPLE}_biasPlot.pdf"
    params:
        sample = "{SAMPLE}",
        genome = genome_fasta,
        genomeSize = genomeSize,
        blacklist_option = blacklist_option,
        fragmentLength = str(config["GCbias_correction"]["GCbias_fragment_length"])
    log:
        out = "01_BAM_filtered/GCbias_corrected_files/GCbias_frequencies_files/logs/{SAMPLE}_GCbiasFrequencies.out",
        err = "01_BAM_filtered/GCbias_corrected_files/GCbias_frequencies_files/logs/{SAMPLE}_GCbiasFrequencies.err"
    threads:
        max(math.floor(workflow.cores/2), 1)
    benchmark:
        "benchmarks/compute_GC_bias/compute_GC_bias---{SAMPLE}_benchmark.txt"
    shell:
        """
        printf '\033[1;36m{params.sample}: Compute GCbias frequencies...\\n\033[0m'

        $CONDA_PREFIX/bin/computeGCBias \
        --bamfile {input.sample_bam} \
        --effectiveGenomeSize {params.genomeSize} \
        --genome {input.genome_2bit} \
        --fragmentLength {params.fragmentLength} \
        {params.blacklist_option} \
        --numberOfProcessors {threads} \
        --biasPlot {output.biasPlot} \
        --GCbiasFrequenciesFile {output.GCbiasFrequenciesFile} > {log.out} 2> {log.err}
        """


# GC bias correction
rule correct_GC_bias:
    input:
        genome_2bit = ancient(''.join([re.sub("[.]([a-z]|[A-Z])*$", "",genome_fasta),'.2bit'])),
        sample_bam = os.path.join("01_BAM_filtered", ''.join(["{SAMPLE}_mapq", str(config["bam_features"]["MAPQ_threshold"]), "_", DUP, "_sorted.bam"])),
        sample_bai = os.path.join("01_BAM_filtered", ''.join(["{SAMPLE}_mapq", str(config["bam_features"]["MAPQ_threshold"]), "_", DUP, "_sorted.bai"])),
        GCbiasFrequenciesFile = "01_BAM_filtered/GCbias_corrected_files/GCbias_frequencies_files/{SAMPLE}_GCbiasFrequencies.txt"
    output:
        corrected_bam = os.path.join("01_BAM_filtered/GCbias_corrected_files", ''.join(["{SAMPLE}_mapq", str(config["bam_features"]["MAPQ_threshold"]), "_", DUP, "_sorted_GC.corrected.bam"])),
        corrected_bai = os.path.join("01_BAM_filtered/GCbias_corrected_files", ''.join(["{SAMPLE}_mapq", str(config["bam_features"]["MAPQ_threshold"]), "_", DUP, "_sorted_GC.corrected.bai"]))
    params:
        sample = "{SAMPLE}",
        genome = genome_fasta,
        genomeSize = genomeSize
    log:
        out = "01_BAM_filtered/GCbias_corrected_files/logs/{SAMPLE}_GCbias_correction.out",
        err = "01_BAM_filtered/GCbias_corrected_files/logs/{SAMPLE}_GCbias_correction.err"
    threads:
        max(math.floor(workflow.cores/2), 1)
    benchmark:
        "benchmarks/correct_GC_bias/correct_GC_bias---{SAMPLE}_benchmark.txt"
    shell:
        """
        printf '\033[1;36m{params.sample}: Compute GCbias frequencies...\\n\033[0m'

        $CONDA_PREFIX/bin/correctGCBias \
        --bamfile {input.sample_bam} \
        --effectiveGenomeSize {params.genomeSize} \
        --genome {input.genome_2bit} \
        --GCbiasFrequenciesFile {input.GCbiasFrequenciesFile} \
        --correctedFile {output.corrected_bam} \
        --numberOfProcessors {threads} > {log.out} 2> {log.err}

        $CONDA_PREFIX/bin/samtools index -@ {threads} -b {output.corrected_bam} {output.corrected_bai}
        """


# Normalize GC corrected bam files
rule GCcorrected_normalized_bigWig:
    input:
        corrected_bam = os.path.join("01_BAM_filtered/GCbias_corrected_files", ''.join(["{SAMPLE}_mapq", str(config["bam_features"]["MAPQ_threshold"]), "_", DUP, "_sorted_GC.corrected.bam"])),
        corrected_bai = os.path.join("01_BAM_filtered/GCbias_corrected_files", ''.join(["{SAMPLE}_mapq", str(config["bam_features"]["MAPQ_threshold"]), "_", DUP, "_sorted_GC.corrected.bai"]))
    output:
        normalized_bigWig = os.path.join("03_bigWig_bamCoverage/RPGC_normalized_GC.corrected/", ''.join(["{SAMPLE}_mapq", str(config["bam_features"]["MAPQ_threshold"]), "_", DUP, "_RPGC.normalized_bs", str(config["bigWig_binSize"]), "_GC.corrected.bw"])),
    params:
        sample = "{SAMPLE}",
        blacklist_option = blacklist_option,
        genomeSize = genomeSize,
        ignore_for_normalization_option = ignore_for_normalization_option,
        read_extension = read_extension,
        bw_binSize = config["bigWig_binSize"]
    threads:
        max(math.floor(workflow.cores/len(SAMPLENAMES)), 1)
    log:
        out = "03_bigWig_bamCoverage/RPGC_normalized_GC.corrected/logs/{SAMPLE}_bamCoverage_GCcorrection_log.out",
        err = "03_bigWig_bamCoverage/RPGC_normalized_GC.corrected/logs/{SAMPLE}_bamCoverage_GCcorrection_log.err"
    benchmark:
        "benchmarks/GCcorrected_normalized_bigWig/GCcorrected_normalized_bigWig---{SAMPLE}_benchmark.txt"
    shell:
        """
        printf '\033[1;36m{params.sample}: generating RPGC normalized bigWig...\\n\033[0m'

        mkdir -p 03_bigWig_bamCoverage/RPGC_normalized/logs

        $CONDA_PREFIX/bin/bamCoverage \
        -b {input.corrected_bam} \
        -o {output.normalized_bigWig} \
        --binSize {params.bw_binSize} \
        --normalizeUsing RPGC \
        --effectiveGenomeSize {params.genomeSize} \
        {params.ignore_for_normalization_option} \
        {params.blacklist_option} \
	    --samFlagExclude 1024 \
        {params.read_extension} \
        -p {threads} > {log.out} 2> {log.err}
        """


# >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
# >>>>>>>>>>>>>>>>>>>>>>>>>>>>  VARIANT CALLING  <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
# >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>

# ----------------------------------------------------------------------------------------
# Create reference genome dictionary
rule make_reference_genome_dictionary:
    input:
        genome = ancient(genome_fasta)
    output:
        genome_dict = ''.join([re.sub("[.]([a-z]|[A-Z])*$", "",genome_fasta),'.dict'])
    benchmark:
        "benchmarks/make_reference_genome_dictionary/make_reference_genome_dictionary---benchmark.txt"
    shell:
        """
        printf '\033[1;36mGenerating genome dictionary...\\n\033[0m'

        $CONDA_PREFIX/bin/gatk CreateSequenceDictionary REFERENCE={input.genome} OUTPUT={output.genome_dict}
        """
# ----------------------------------------------------------------------------------------

# run base score recalibration (BSQR) of the bams
rule GATK_bam_base_quality_score_recalibration:
    input:
        genome_dict = ancient(''.join([re.sub("[.]([a-z]|[A-Z])*$", "",genome_fasta),'.dict'])),
        target_bam = os.path.join("01_BAM_filtered", ''.join(["{TARGET}_mapq", str(config["bam_features"]["MAPQ_threshold"]), "_", DUP, "_sorted.bam"])),
        target_bai = os.path.join("01_BAM_filtered", ''.join(["{TARGET}_mapq", str(config["bam_features"]["MAPQ_threshold"]), "_", DUP, "_sorted.bai"])),
    output:
        target_bam_withRG = temp(os.path.join(GATKDIR, "recalibrated_bams", ''.join(["{TARGET}_mapq", str(config["bam_features"]["MAPQ_threshold"]), "_", DUP, "_sorted_withRG.bam"]))),
        bsqr_table = os.path.join(GATKDIR, "recalibrated_bams", ''.join(["bsqr_tables/{TARGET}_mapQ", str(config["bam_features"]["MAPQ_threshold"]), "_sorted_woMT_", DUP, "_bsqr.table"])),
        target_bam_bsqr = os.path.join(GATKDIR, "recalibrated_bams", ''.join(["{TARGET}_mapQ", str(config["bam_features"]["MAPQ_threshold"]), "_sorted_woMT_", DUP, "_bsqr.bam"])),
        target_bam_bsqr_index = os.path.join(GATKDIR, "recalibrated_bams", ''.join(["{TARGET}_mapQ", str(config["bam_features"]["MAPQ_threshold"]), "_sorted_woMT_", DUP, "_bsqr.bai"]))
    params:
        sample = "{TARGET}",
        gatk_directory = GATKDIR,
        genome = genome_fasta,
        dbsnp = dbsnp_file
    log:
        readGroup_log = os.path.join(GATKDIR, "recalibrated_bams/logs/{TARGET}_addReadGroup.log"),
        BaseRecalibrator_log = os.path.join(GATKDIR, "recalibrated_bams/logs/{TARGET}_BaseRecalibrator.log"),
        ApplyBQSR_log = os.path.join(GATKDIR, "recalibrated_bams/logs/{TARGET}_ApplyBQSR.log")
    threads:
        max(math.floor(workflow.cores/2), 1)
    benchmark:
        "benchmarks/GATK_bam_base_quality_score_recalibration/GATK_bam_base_quality_score_recalibration---{TARGET}_benchmark.txt"
    shell:
        """
        printf '\033[1;36m{params.sample}: Adding Read Groups to filtered bams...\\n\033[0m'

        $CONDA_PREFIX/bin/gatk AddOrReplaceReadGroups \
        -I {input.target_bam} \
        -O {output.target_bam_withRG} \
        -RGID 1 \
        -RGLB lib1 \
        -RGPL illumina \
        -RGPU unit1 \
        -RGSM {params.sample} &> {log.readGroup_log}


        printf '\033[1;36m{params.sample}: Base Quality Score Recalibration of the deduplicated bam...\\n\033[0m'

        $CONDA_PREFIX/bin/gatk BaseRecalibrator \
        --input {output.target_bam_withRG} \
        --known-sites {params.dbsnp} \
        --output {output.bsqr_table} \
        --reference {params.genome} &> {log.BaseRecalibrator_log}

        $CONDA_PREFIX/bin/gatk ApplyBQSR \
        -R {params.genome} \
        -I {output.target_bam_withRG} \
        --bqsr-recal-file {output.bsqr_table} \
        -O {output.target_bam_bsqr} &> {log.ApplyBQSR_log}

        printf '\033[1;36m{params.sample}: Indexing recalibrated bam...\\n\033[0m'
        $CONDA_PREFIX/bin/samtools index -@ {threads} -b {output.target_bam_bsqr} {output.target_bam_bsqr_index}
        """

# ----------------------------------------------------------------------------------------


# compute the coverage
rule plotCoverage_merged_peaks:
    input:
        target_bam_bsqr = os.path.join(GATKDIR, "recalibrated_bams", ''.join(["{TARGET}_mapQ", str(config["bam_features"]["MAPQ_threshold"]), "_sorted_woMT_", DUP, "_bsqr.bam"])),
        concatenation_bed_collapsed_sorted = "05_Quality_controls_and_statistics/sample_comparisons_atPeaks/all_peaks_merged_sorted.bed"
    output:
        coverage_plot = os.path.join(GATKDIR, "coverage_plots/{TARGET}_plotCoverage.pdf")
    params:
        label = "{TARGET}",
        blacklist_option = blacklist_option
    threads:
        max(math.floor(workflow.cores/len(TARGETNAMES)), 1)
    log:
        out = os.path.join(GATKDIR, "coverage_plots/logs/{TARGET}_plotCoverage.log")
    benchmark:
        "benchmarks/plotCoverage_merged_peaks/plotCoverage_merged_peaks---{TARGET}_benchmark.txt"
    shell:
        """
        printf '\033[1;36m{params.label}: Plotting coverage at ChIP (merged) peaks...\\n\033[0m'

        $CONDA_PREFIX/bin/plotCoverage \
        --bamfiles {input.target_bam_bsqr} \
        --labels {params.label} \
        --BED {input.concatenation_bed_collapsed_sorted} \
        {params.blacklist_option} \
        --plotFile {output.coverage_plot} \
        --plotTitle {params.label} \
        --numberOfProcessors {threads} &> {log.out}
        """

# ----------------------------------------------------------------------------------------

# run gatk haplotype caller
rule GATK_haplotype_calling:
    input:
        concatenation_bed_collapsed_sorted = "05_Quality_controls_and_statistics/sample_comparisons_atPeaks/all_peaks_merged_sorted.bed",
        target_bam_bsqr = os.path.join(GATKDIR, "recalibrated_bams", ''.join(["{TARGET}_mapQ", str(config["bam_features"]["MAPQ_threshold"]), "_sorted_woMT_", DUP, "_bsqr.bam"])),
        target_bam_bsqr_index = os.path.join(GATKDIR, "recalibrated_bams", ''.join(["{TARGET}_mapQ", str(config["bam_features"]["MAPQ_threshold"]), "_sorted_woMT_", DUP, "_bsqr.bai"]))
    params:
        genome = genome_fasta,
        sample = "{TARGET}",
        to_copy_bed = os.path.join(GATKDIR, "all_samples_peak_concatenation_collapsed_sorted.bed")
    output:
        gvcf = temp(os.path.join(GATKDIR, ''.join(["VCF/{TARGET}_", DUP, "_gatk.g.vcf.gz"]))),
        gvcf_idx = temp(os.path.join(GATKDIR, ''.join(["VCF/{TARGET}_", DUP, "_gatk.g.vcf.gz.tbi"])))
    threads:
        max(math.floor(workflow.cores/2), 1)
    log:
        out = os.path.join(GATKDIR, "VCF/logs/{TARGET}_HaplotypeCaller.log")
    benchmark:
        "benchmarks/GATK_haplotype_calling/GATK_haplotype_calling---{TARGET}_benchmark.txt"
    shell:
        """
        cp {input.concatenation_bed_collapsed_sorted} {params.to_copy_bed}

        printf '\033[1;36m{params.sample}: GATK Haplotype calling...\\n\033[0m'

        $CONDA_PREFIX/bin/gatk HaplotypeCaller \
        -L {input.concatenation_bed_collapsed_sorted} \
        -R {params.genome} \
        -I {input.target_bam_bsqr} \
        -O {output.gvcf} \
        -ERC GVCF \
        -G StandardAnnotation \
        -G AS_StandardAnnotation \
        -G StandardHCAnnotation &> {log.out}
        """


# correct the genotypes that come out of haplotype caller
rule GATK_haplotype_calling_correction:
    input:
        concatenation_bed_collapsed_sorted = "05_Quality_controls_and_statistics/sample_comparisons_atPeaks/all_peaks_merged_sorted.bed",
        gvcf = os.path.join(GATKDIR, ''.join(["VCF/{TARGET}_", DUP, "_gatk.g.vcf.gz"])),
        gvcf_idx = os.path.join(GATKDIR, ''.join(["VCF/{TARGET}_", DUP, "_gatk.g.vcf.gz.tbi"]))
    params:
        sample = "{TARGET}",
        genome = genome_fasta
    output:
        vcf = os.path.join(GATKDIR, ''.join(["VCF/{TARGET}_", DUP, "_gatk.vcf.gz"]))
    threads:
        max(math.floor(workflow.cores/4), 1)
    log:
        out = os.path.join(GATKDIR, "VCF/logs/{TARGET}_GenotypeGVCFs.log")
    benchmark:
        "benchmarks/GATK_haplotype_calling_correction/GATK_haplotype_calling_correction---{TARGET}_benchmark.txt"
    shell:
        """
        printf '\033[1;36m{params.sample}: GATK Haplotype call correction...\\n\033[0m'

        $CONDA_PREFIX/bin/gatk GenotypeGVCFs \
        --include-non-variant-sites \
        -L {input.concatenation_bed_collapsed_sorted} \
        -R {params.genome} \
        -V {input.gvcf} \
        -O {output.vcf} &> {log.out}
        """

# ----------------------------------------------------------------------------------------


# Call SNPs
rule GATK_call_SNPs:
    input:
        concatenation_bed_collapsed_sorted = "05_Quality_controls_and_statistics/sample_comparisons_atPeaks/all_peaks_merged_sorted.bed",
        vcf = os.path.join(GATKDIR, ''.join(["VCF/{TARGET}_", DUP, "_gatk.vcf.gz"]))
    params:
        sample = "{TARGET}",
        genome = genome_fasta
    output:
        snp = temp(os.path.join(GATKDIR, ''.join(["VCF/SNP/{TARGET}_", DUP, "_gatk-snp.vcf"]))),
        snp_idx = temp(os.path.join(GATKDIR, ''.join(["VCF/SNP/{TARGET}_", DUP, "_gatk-snp.vcf.idx"])))
    threads:
        max(math.floor(workflow.cores/4), 1)
    log:
        out = os.path.join(GATKDIR, ''.join(["VCF/SNP/logs/{TARGET}_SNP_SelectVariants.log"]))
    benchmark:
        "benchmarks/GATK_call_SNPs/GATK_call_SNPs---{TARGET}_benchmark.txt"
    shell:
        """
        printf '\033[1;36m{params.sample}: GATK SNP calling...\\n\033[0m'

        $CONDA_PREFIX/bin/gatk SelectVariants \
        -L {input.concatenation_bed_collapsed_sorted} \
        -R {params.genome} \
        -V {input.vcf} \
        --select-type SNP \
        --select-type NO_VARIATION \
        --select-type-to-exclude INDEL \
        --select-type-to-exclude MIXED \
        --select-type-to-exclude SYMBOLIC \
        --select-type-to-exclude MNP \
        -O {output.snp} &> {log.out}
        """


# Filter SNPs
rule SnpSift_filter_SNPs:
    input:
        snp_vcf = os.path.join(GATKDIR, ''.join(["VCF/SNP/{TARGET}_", DUP, "_gatk-snp.vcf"]))
    output:
        filtered_snp_vcf = temp(os.path.join(GATKDIR, ''.join(["VCF/SNP/{TARGET}_", DUP, "_gatk-snp_filtered.DP", str(config["somatic_variants"]["DP_snp_threshold"]), ".QUAL", str(config["somatic_variants"]["QUAL_snp_threshold"]), ".vcf"])))
    params:
        sample = "{TARGET}",
        DP_snp_threshold = config["somatic_variants"]["DP_snp_threshold"],
        QUAL_snp_threshold = config["somatic_variants"]["QUAL_snp_threshold"]
    threads:
        max(math.floor(workflow.cores/len(TARGETNAMES)), 1)
    benchmark:
        "benchmarks/SnpSift_filter_SNPs/SnpSift_filter_SNPs---{TARGET}_benchmark.txt"
    shell:
        """
        printf '\033[1;36m{params.sample}: SnpSift SNP filtering...\\n\033[0m'
        $CONDA_PREFIX/bin/SnpSift filter '( DP > {params.DP_snp_threshold} & ( QUAL > {params.QUAL_snp_threshold} ))' {input.snp_vcf} > {output.filtered_snp_vcf}
        """


# Annotate SNP
rule SnpSift_annotate_SNPs:
    input:
        filtered_snp_vcf = os.path.join(GATKDIR, ''.join(["VCF/SNP/{TARGET}_", DUP, "_gatk-snp_filtered.DP", str(config["somatic_variants"]["DP_snp_threshold"]), ".QUAL", str(config["somatic_variants"]["QUAL_snp_threshold"]), ".vcf"]))
    output:
        filtered_snp_vcf_annotated = temp(os.path.join(GATKDIR, ''.join(["VCF/SNP/{TARGET}_", DUP, "_gatk-snp_filtered.DP", str(config["somatic_variants"]["DP_snp_threshold"]), ".QUAL", str(config["somatic_variants"]["QUAL_snp_threshold"]), "_annotated.vcf"]))),
        filtered_snp_vcf_annotated_gz = os.path.join(GATKDIR, ''.join(["VCF/SNP/{TARGET}_", DUP, "_gatk-snp_filtered.DP", str(config["somatic_variants"]["DP_snp_threshold"]), ".QUAL", str(config["somatic_variants"]["QUAL_snp_threshold"]), "_annotated.vcf.gz"])),
        filtered_snp_vcf_gz_annotated_idx = os.path.join(GATKDIR, ''.join(["VCF/SNP/{TARGET}_", DUP, "_gatk-snp_filtered.DP", str(config["somatic_variants"]["DP_snp_threshold"]), ".QUAL", str(config["somatic_variants"]["QUAL_snp_threshold"]), "_annotated.vcf.gz.tbi"]))
    params:
        sample = "{TARGET}",
        dbsnp = dbsnp_file
    threads:
        max(math.floor(workflow.cores/len(TARGETNAMES)), 1)
    log:
        out = os.path.join(GATKDIR, "VCF/SNP/logs/{TARGET}_SnpSift_annotate_SNPs.log")
    benchmark:
        "benchmarks/SnpSift_annotate_SNPs/SnpSift_annotate_SNPs---{TARGET}_benchmark.txt"
    shell:
        """
        printf '\033[1;36m{params.sample}: SnpSift SNP annotation...\\n\033[0m'
        $CONDA_PREFIX/bin/SnpSift annotate -a {params.dbsnp} {input.filtered_snp_vcf} > {output.filtered_snp_vcf_annotated} 2> {log.out}

        printf '\033[1;36m{params.sample}: Filtered SNP vcf bgzipping...\\n\033[0m'
        $CONDA_PREFIX/bin/bgzip -@ {threads} -c {output.filtered_snp_vcf_annotated} > {output.filtered_snp_vcf_annotated_gz}
        $CONDA_PREFIX/bin/tabix -p vcf {output.filtered_snp_vcf_annotated_gz}
        """


# Export SNPs table
rule GATK_vcf2txt_SNPs:
    input:
        filtered_snp_vcf_annotated_gz = os.path.join(GATKDIR, ''.join(["VCF/SNP/{TARGET}_", DUP, "_gatk-snp_filtered.DP", str(config["somatic_variants"]["DP_snp_threshold"]), ".QUAL", str(config["somatic_variants"]["QUAL_snp_threshold"]), "_annotated.vcf.gz"]))
    output:
        filtered_snp_allGT_tb_annotated = temp(os.path.join(GATKDIR, ''.join(["VCF/SNP/{TARGET}_", DUP, "_gatk-snp_filtered.DP", str(config["somatic_variants"]["DP_snp_threshold"]), ".QUAL", str(config["somatic_variants"]["QUAL_snp_threshold"]), "_allGT_annotated.txt"]))),
        filtered_snp_tb_annotated = os.path.join(GATKDIR, ''.join(["VCF/SNP/{TARGET}_", DUP, "_gatk-snp_filtered.DP", str(config["somatic_variants"]["DP_snp_threshold"]), ".QUAL", str(config["somatic_variants"]["QUAL_snp_threshold"]), "_annotated.txt"]))
    params:
        sample = "{TARGET}",
        fileds = ''.join(['"', '" "'.join(config["somatic_variants"]["SnpSift_vcf_fields_to_extract"]), '"'])
    threads:
        max(math.floor(workflow.cores/5), 1)
    log:
        out = os.path.join(GATKDIR, "VCF/SNP/logs/{TARGET}_GATK_vcf2txt_SNPs.log")
    benchmark:
        "benchmarks/GATK_vcf2txt_SNPs/GATK_vcf2txt_SNPs---{TARGET}_benchmark.txt"
    shell:
        """
        printf '\033[1;36m{params.sample}: Filtered SNP export to txt...\\n\033[0m'

        $CONDA_PREFIX/bin/SnpSift extractFields \
        -s "," \
        -e "." \
        {input.filtered_snp_vcf_annotated_gz} \
        {params.fileds} > {output.filtered_snp_allGT_tb_annotated} 2> {log.out}

        grep -v '0/0' {output.filtered_snp_allGT_tb_annotated} > {output.filtered_snp_tb_annotated}
        """


# Merge all SNPs tables
rule GATK_merge_SNP_tables:
    input:
        snp_txt = expand(os.path.join(GATKDIR, ''.join(["VCF/SNP/{target}_", DUP, "_gatk-snp_filtered.DP", str(config["somatic_variants"]["DP_snp_threshold"]), ".QUAL", str(config["somatic_variants"]["QUAL_snp_threshold"]), "_annotated.txt"])), target=TARGETNAMES)
    params:
        sample = TARGETNAMES,
        gatk_dir = GATKDIR,
        suffix_tb = ''.join(["_", DUP, "_gatk-snp_filtered.DP", str(config["somatic_variants"]["DP_snp_threshold"]), ".QUAL", str(config["somatic_variants"]["QUAL_snp_threshold"]), "_annotated.txt"])
    output:
        merged_snps = os.path.join(GATKDIR, ''.join(["VCF/SNP/all.samples_", DUP, "_gatk-snp_filtered.DP", str(config["somatic_variants"]["DP_snp_threshold"]), ".QUAL", str(config["somatic_variants"]["QUAL_snp_threshold"]), "_annotated.txt"]))
    threads: 1
    benchmark:
        "benchmarks/GATK_merge_SNP_tables/GATK_merge_SNP_tables---allTargets_benchmark.txt"
    run:
        shell("printf '\033[1;36mMerging all SNP txt tables in one...\\n\033[0m'")

        import pandas as pd

        merged_table = pd.DataFrame()

        for s in params.sample:
            if os.path.getsize(''.join([GATKDIR, "/VCF/SNP/", s, params.suffix_tb])) > 0:
                tb = pd.read_table(''.join([GATKDIR, "/VCF/SNP/", s, params.suffix_tb]))
                tb.insert(0, "sample_ID", s, allow_duplicates=True)
                merged_table = pd.concat([merged_table, tb], ignore_index = True, sort = False)

        merged_table.to_csv(output.merged_snps, encoding="utf-8", index=False, header=True, sep="\t")



# Plot SNP occurences
rule GATK_plot_SNPs:
    input:
        merged_SNPs = os.path.join(GATKDIR, ''.join(["VCF/SNP/all.samples_", DUP, "_gatk-snp_filtered.DP", str(config["somatic_variants"]["DP_snp_threshold"]), ".QUAL", str(config["somatic_variants"]["QUAL_snp_threshold"]), "_annotated.txt"]))
    params:
        sample = TARGETNAMES,
        plot_title = ''.join(["SNPs (on ", DUP, " bams): DP > ", str(config["somatic_variants"]["DP_snp_threshold"]), ", QUAL > ", str(config["somatic_variants"]["QUAL_snp_threshold"]), ", w\o 0|0"])
    output:
        snp_plot = os.path.join(GATKDIR, "SV_count_plots/all.samples_SNP_counts_plot.pdf")
    threads: 1
    benchmark:
        "benchmarks/GATK_plot_SNPs/GATK_plot_SNPs---allTargets_benchmark.txt"
    run:
        shell("printf '\033[1;36mPlotting SNP occurences per sample...\\n\033[0m'")

        import pandas as pd
        import numpy as np
        import matplotlib as mpl
        mpl.use('Agg')
        import matplotlib.pyplot as plt

        tb = pd.read_table(input.merged_SNPs)

        occurences = []
        for s in np.flip(params.sample):
            occurences.append(len(tb[tb["sample_ID"] == s].index))

        occurences_tb = pd.DataFrame({'Sample':np.flip(params.sample), 'SNP.counts':occurences})
        plot = occurences_tb.plot.barh(x='Sample', y='SNP.counts', title = params.plot_title, legend=False, xlabel = "SNP count")
        plot.figure.savefig(output.snp_plot, bbox_inches='tight')


# ----------------------------------------------------------------------------------------


# Call InDels
rule GATK_call_InDels:
    input:
        concatenation_bed_collapsed_sorted = "05_Quality_controls_and_statistics/sample_comparisons_atPeaks/all_peaks_merged_sorted.bed",
        vcf = os.path.join(GATKDIR, ''.join(["VCF/{TARGET}_", DUP, "_gatk.vcf.gz"]))
    output:
        indels = temp(os.path.join(GATKDIR, ''.join(["VCF/InDel/{TARGET}_", DUP, "_gatk-indel.vcf"]))),
        indels_idx = temp(os.path.join(GATKDIR, ''.join(["VCF/InDel/{TARGET}_", DUP, "_gatk-indel.vcf.idx"])))
    params:
        sample = "{TARGET}",
        genome = genome_fasta
    threads:
        max(math.floor(workflow.cores/2), 1)
    log:
        out = os.path.join(GATKDIR, "VCF/InDel/logs/{TARGET}_InDel_SelectVariants.log")
    benchmark:
        "benchmarks/GATK_call_InDels/GATK_call_InDels---{TARGET}_benchmark.txt"
    shell:
        """
        printf '\033[1;36m{params.sample}: GATK Indel calling...\\n\033[0m'

        $CONDA_PREFIX/bin/gatk SelectVariants \
        -L {input.concatenation_bed_collapsed_sorted} \
        -R {params.genome} \
        -V {input.vcf} \
        --select-type INDEL \
        --select-type NO_VARIATION \
        --select-type-to-exclude SNP \
        --select-type-to-exclude MIXED \
        --select-type-to-exclude SYMBOLIC \
        --select-type-to-exclude MNP \
        -O {output.indels} &> {log.out}
        """


# Filter InDels
rule SnpSift_filter_InDels:
    input:
        indel_vcf = os.path.join(GATKDIR, ''.join(["VCF/InDel/{TARGET}_", DUP, "_gatk-indel.vcf"]))
    output:
        filtered_indel_vcf = temp(os.path.join(GATKDIR, ''.join(["VCF/InDel/{TARGET}_", DUP, "_gatk-indel_filtered.DP", str(config["somatic_variants"]["DP_indel_threshold"]), ".QUAL", str(config["somatic_variants"]["QUAL_indel_threshold"]), ".vcf"])))
    params:
        sample = "{TARGET}",
        DP_indel_threshold = config["somatic_variants"]["DP_indel_threshold"],
        QUAL_indel_threshold = config["somatic_variants"]["QUAL_indel_threshold"]
    threads:
        max(math.floor(workflow.cores/len(TARGETNAMES)), 1)
    log:
        out = os.path.join(GATKDIR, "VCF/InDel/logs/{TARGET}_filter_InDels.log")
    benchmark:
        "benchmarks/SnpSift_filter_InDels/SnpSift_filter_InDels---{TARGET}_benchmark.txt"
    shell:
        """
        printf '\033[1;36m{params.sample}: SnpSift InDel filtering...\\n\033[0m'
        $CONDA_PREFIX/bin/SnpSift filter '( (DP > {params.DP_indel_threshold}) & ( QUAL > {params.QUAL_indel_threshold} ))' {input.indel_vcf} > {output.filtered_indel_vcf} 2> {log.out}
        """


# Annotate InDels
rule SnpSift_annotate_InDels:
    input:
        filtered_indel_vcf = os.path.join(GATKDIR, ''.join(["VCF/InDel/{TARGET}_", DUP, "_gatk-indel_filtered.DP", str(config["somatic_variants"]["DP_indel_threshold"]), ".QUAL", str(config["somatic_variants"]["QUAL_indel_threshold"]), ".vcf"]))
    output:
        filtered_indel_vcf_annotated = temp(os.path.join(GATKDIR, ''.join(["VCF/InDel/{TARGET}_", DUP, "_gatk-indel_filtered.DP", str(config["somatic_variants"]["DP_indel_threshold"]), ".QUAL", str(config["somatic_variants"]["QUAL_indel_threshold"]), "_annotated.vcf"]))),
        filtered_indel_vcf_annotated_gz = os.path.join(GATKDIR, ''.join(["VCF/InDel/{TARGET}_", DUP, "_gatk-indel_filtered.DP", str(config["somatic_variants"]["DP_indel_threshold"]), ".QUAL", str(config["somatic_variants"]["QUAL_indel_threshold"]), "_annotated.vcf.gz"])),
        filtered_indel_vcf_gz_annotated_idx = os.path.join(GATKDIR, ''.join(["VCF/InDel/{TARGET}_", DUP, "_gatk-indel_filtered.DP", str(config["somatic_variants"]["DP_indel_threshold"]), ".QUAL", str(config["somatic_variants"]["QUAL_indel_threshold"]), "_annotated.vcf.gz.tbi"]))
    params:
        sample = "{TARGET}",
        dbsnp = dbsnp_file
    threads:
        max(math.floor(workflow.cores/len(TARGETNAMES)), 1)
    log:
        out = os.path.join(GATKDIR, "VCF/InDel/logs/{TARGET}_SnpSift_annotate_InDels.log")
    benchmark:
        "benchmarks/SnpSift_annotate_InDels/SnpSift_annotate_InDels---{TARGET}_benchmark.txt"
    shell:
        """
        printf '\033[1;36m{params.sample}: SnpSift InDel annotation...\\n\033[0m'
        $CONDA_PREFIX/bin/SnpSift annotate -a {params.dbsnp} {input.filtered_indel_vcf} > {output.filtered_indel_vcf_annotated} 2> {log.out}

        printf '\033[1;36m{params.sample}: Filtered InDel vcf bgzipping...\\n\033[0m'
        $CONDA_PREFIX/bin/bgzip -@ {threads} -c {output.filtered_indel_vcf_annotated} > {output.filtered_indel_vcf_annotated_gz}
        $CONDA_PREFIX/bin/tabix -p vcf {output.filtered_indel_vcf_annotated_gz}
        """


# Export InDels table
rule GATK_vcf2txt_InDels:
    input:
        filtered_indel_vcf_annotated_gz = os.path.join(GATKDIR, ''.join(["VCF/InDel/{TARGET}_", DUP, "_gatk-indel_filtered.DP", str(config["somatic_variants"]["DP_indel_threshold"]), ".QUAL", str(config["somatic_variants"]["QUAL_indel_threshold"]), "_annotated.vcf.gz"]))
    output:
        filtered_indel_allGT_tb_annotated = temp(os.path.join(GATKDIR, ''.join(["VCF/InDel/{TARGET}_", DUP, "_gatk-indel_filtered.DP", str(config["somatic_variants"]["DP_indel_threshold"]), ".QUAL", str(config["somatic_variants"]["QUAL_indel_threshold"]), "_allGT_annotated.txt"]))),
        filtered_indel_tb_annotated = os.path.join(GATKDIR, ''.join(["VCF/InDel/{TARGET}_", DUP, "_gatk-indel_filtered.DP", str(config["somatic_variants"]["DP_indel_threshold"]), ".QUAL", str(config["somatic_variants"]["QUAL_indel_threshold"]), "_annotated.txt"]))
    params:
        sample = "{TARGET}",
        fileds = ''.join(['"', '" "'.join(config["somatic_variants"]["SnpSift_vcf_fields_to_extract"]), '"'])
    threads:
        max(math.floor(workflow.cores/5), 1)
    log:
        out = os.path.join(GATKDIR, "VCF/InDel/logs/{TARGET}_GATK_vcf2txt_InDels.log")
    benchmark:
        "benchmarks/GATK_vcf2txt_InDels/GATK_vcf2txt_InDels---{TARGET}_benchmark.txt"
    shell:
        """
        printf '\033[1;36m{params.sample}: Filtered InDel export to txt...\\n\033[0m'

        $CONDA_PREFIX/bin/SnpSift extractFields \
        -s "," \
        -e "." \
        {input.filtered_indel_vcf_annotated_gz} \
        {params.fileds} > {output.filtered_indel_allGT_tb_annotated} 2> {log.out}

        grep -v '0/0' {output.filtered_indel_allGT_tb_annotated} > {output.filtered_indel_tb_annotated}
        """



# Merge all InDels tables
rule GATK_merge_InDel_tables:
    input:
        indel_txt_annotated = expand(os.path.join(GATKDIR, ''.join(["VCF/InDel/{target}_", DUP, "_gatk-indel_filtered.DP", str(config["somatic_variants"]["DP_indel_threshold"]), ".QUAL", str(config["somatic_variants"]["QUAL_indel_threshold"]), "_annotated.txt"])), target=TARGETNAMES)
    output:
        merged_indels_annotated = os.path.join(GATKDIR, ''.join(["VCF/InDel/all.samples_", DUP, "_gatk-indel_filtered.DP", str(config["somatic_variants"]["DP_indel_threshold"]), ".QUAL", str(config["somatic_variants"]["QUAL_indel_threshold"]), "_annotated.txt"]))
    params:
        sample = TARGETNAMES,
        gatk_dir = GATKDIR,
        suffix_tb = ''.join(["_", DUP, "_gatk-indel_filtered.DP", str(config["somatic_variants"]["DP_indel_threshold"]), ".QUAL", str(config["somatic_variants"]["QUAL_indel_threshold"]), "_annotated.txt"])
    threads: 1
    benchmark:
        "benchmarks/GATK_merge_InDel_tables/GATK_merge_InDel_tables---allTargets_benchmark.txt"
    run:
        shell("printf '\033[1;36mMerging all InDel txt tables in one...\\n\033[0m'")

        import pandas as pd

        merged_table = pd.DataFrame()

        for s in params.sample:
            if os.path.getsize(''.join([GATKDIR, "/VCF/InDel/", s, params.suffix_tb])) > 0:
                tb = pd.read_table(''.join([GATKDIR, "/VCF/InDel/", s, params.suffix_tb]))
                tb.insert(0, "sample_ID", s, allow_duplicates=True)
                merged_table = pd.concat([merged_table, tb], ignore_index = True, sort = False)

        merged_table.to_csv(output.merged_indels_annotated, encoding="utf-8", index=False, header=True, sep="\t")



# Plot InDels occurences
rule GATK_plot_InDels:
    input:
        merged_indels_annotated = os.path.join(GATKDIR, ''.join(["VCF/InDel/all.samples_", DUP, "_gatk-indel_filtered.DP", str(config["somatic_variants"]["DP_indel_threshold"]), ".QUAL", str(config["somatic_variants"]["QUAL_indel_threshold"]), "_annotated.txt"]))
    params:
        sample = TARGETNAMES,
        plot_title = ''.join(["InDels (on ", DUP, " bams): DP > ", str(config["somatic_variants"]["DP_indel_threshold"]), ", QUAL > ", str(config["somatic_variants"]["QUAL_indel_threshold"]), ", w\o 0|0"])
    output:
        indel_plot = os.path.join(GATKDIR, "SV_count_plots/all.samples_InDel_counts_plot.pdf")
    threads: 1
    benchmark:
        "benchmarks/GATK_plot_InDels/GATK_plot_InDels---allTargets_benchmark.txt"
    run:
        shell("printf '\033[1;36mPlotting indel occurences per sample...\\n\033[0m'")

        import pandas as pd
        import numpy as np
        import matplotlib as mpl
        mpl.use('Agg')
        import matplotlib.pyplot as plt

        tb = pd.read_table(input.merged_indels_annotated)

        occurences = []
        for s in np.flip(params.sample):
            occurences.append(len(tb[tb["sample_ID"] == s].index))

        occurences_tb = pd.DataFrame({'Sample':np.flip(params.sample), 'InDel.counts':occurences})
        plot = occurences_tb.plot.barh(x='Sample', y='InDel.counts', title = params.plot_title, legend=False, xlabel = "InDel count")
        plot.figure.savefig(output.indel_plot, bbox_inches='tight')



# ------------------------------------------------------------------------------
# ------------------------------------------------------------------------------
# generate copywriteR script
rule generate_copywriteR_Rscript:
    output:
        script = os.path.join(COPYWRITERDIR, "CopywriteR_script.R")
    threads: 1
    benchmark:
        "benchmarks/generate_copywriteR_Rscript/generate_copywriteR_Rscript---genomeMappability_benchmark.txt"
    run:
        shell("printf '\033[1;36mGenerating the Rscript used to compute and visualize the log2 fequencies (CopywriteR)...\\n\033[0m'")

        x = """# Load parameters
        args = commandArgs(trailingOnly = TRUE)

        sample_id = as.character(strsplit(grep('--SAMPLENAME*', args, value = TRUE), split = '=')[[1]][[2]])
        target_id = as.character(strsplit(grep('--BAMFILE*', args, value = TRUE), split = '=')[[1]][[2]])
        peaks = as.character(strsplit(grep('--PEAKS*', args, value = TRUE), split = '=')[[1]][[2]])
        cores = as.numeric(strsplit(grep('--CORES*', args, value = TRUE), split = '=')[[1]][[2]])
        data.folder = as.character(strsplit(grep('--COPYWRITERDIR*', args, value = TRUE), split = '=')[[1]][[2]])
        kb.resolution = as.numeric(strsplit(grep('--RESOLUTION*', args, value = TRUE), split = '=')[[1]][[2]])
        genome = as.character(strsplit(grep('--GENOME*', args, value = TRUE), split = '=')[[1]][[2]])
        CNA_threshold = as.numeric(strsplit(grep('--CNATHRESHOLD*', args, value = TRUE), split = '=')[[1]][[2]])
        CNA_color = as.character(strsplit(grep('--LINECOLOR*', args, value = TRUE), split = '=')[[1]][[2]])
        point_size = as.numeric(strsplit(grep('--POINTSIZE*', args, value = TRUE), split = '=')[[1]][[2]])
        point_alpha = as.numeric(strsplit(grep('--POINTALPHA*', args, value = TRUE), split = '=')[[1]][[2]])



        #########################
        # Load libs
        require(dplyr)
        require(ggplot2)


        ### Set-up copywriteR
        bp.param = BiocParallel::SnowParam(workers = cores, type = "SOCK")


        # Run CopyWriteR
        sample_dir = paste0(gsub("/$","",data.folder), "/", sample_id)

        CopywriteR::CopywriteR(sample.control = data.frame(target_id, target_id),
                               destination.folder = sample_dir,
                               reference.folder = paste0(data.folder,"/",genome,"_",kb.resolution,"kb"),
                               capture.regions.file = peaks,
                               bp.param = bp.param,
                               keep.intermediary.files = F)


        # Plot by copyWriteR
        CopywriteR::plotCNA(destination.folder = sample_dir)


        # Read segmentation
        loadRData = function(fileName){
          load(fileName)
          get(ls()[ls() != "fileName"])}

        segmentation = loadRData(paste0(sample_dir, "/CNAprofiles/segment.Rdata"))


        # Read log2_readCounts and plot it
        log2.tb =
          read.table(file = file.path(sample_dir, "CNAprofiles", "log2_read_counts.igv"), header = TRUE) %>%
          #dplyr::filter(Chromosome != "Y") %>%
          dplyr::mutate(mid.point = (Start+End)/2,
                        Chromosome = factor(Chromosome, levels = unique(Chromosome)))
        names(log2.tb)[5] = "log2.value"


        # Re-plot CNA
        ymax = ceiling(max(abs(boxplot(log2.tb$log2.value, na.rm = T)$stats[,1]))) + 1

        CNA.plot =
          ggplot(log2.tb,
                 aes(x = mid.point,
                     y = log2.value)) +
          geom_point(size = point_size,
                     stroke = NA,
                     alpha = point_alpha) +
          theme_classic() +
          theme(axis.text.x = element_blank(),
                axis.ticks.x = element_blank(),
                axis.ticks.y = element_line(color = "black"),
                axis.text.y = element_text(color = "black"),
                panel.spacing = unit(0,'lines'),
                strip.background = element_blank(),
                strip.placement = "outside",
                panel.grid = element_blank(),
                panel.border = element_blank()) +
          geom_hline(yintercept = c(-1,1)*log2(CNA_threshold), linetype = 2, color = CNA_color) +
          geom_vline(xintercept = +Inf, linetype = 3, color = "gray60") +
          ylim(c(-1,1)*ymax) +
          xlab("Chromosome") +
          ylab("log2(copy number)") +
          ggtitle(sample_id) +
          geom_segment(data =
                         dplyr::filter(segmentation$output, abs(seg.mean) > 0) %>%
                         dplyr::mutate(chrom = gsub("23", "X", chrom)) %>%
                         dplyr::mutate(chrom = gsub("24", "Y", chrom)) %>%
                         dplyr::mutate(chrom = factor(chrom)) %>%
                         dplyr::rename(Chromosome = chrom,
                                       log2.value = seg.mean),
                       aes(x = loc.start,
                           xend = loc.end,
                           y = log2.value,
                           yend = log2.value),
                       show.legend = F,
                       inherit.aes = F,
                       color = CNA_color,
                       linewidth = 0.75) +
          facet_grid(~ Chromosome,
                     space = "free_x",
                     scales = "free_x",
                     switch = "x")


        pdf(paste0(sample_dir, "/CNA.plot_", sample_id, "_all.chr_",kb.resolution,"kb.pdf"), width = 16, height = 5)
        print(CNA.plot)
        invisible(dev.off())"""

        with open(str(output.script),"w+") as f:
          f.writelines(x)


# Calculate genome GC_mappability
rule generate_copywriteR_genome_map:
    output:
        genome_mappability = os.path.join(COPYWRITERDIR, ''.join([str(re.sub("_.*$", "", genome_used).lower()),"_",str(config["copy_number_variation"]["kb_bin_resolution"]),"kb/GC_mappability.rda"]))
    params:
        data_folder = os.path.join(home_dir, COPYWRITERDIR),
        resolution = str(config["copy_number_variation"]["kb_bin_resolution"]),
        genome = genome_used
    log:
        out = os.path.join(COPYWRITERDIR, "logs/genome_mappability_file_generation_copywriteR.log")
    benchmark:
        "benchmarks/generate_copywriteR_genome_map/generate_copywriteR_genome_map---genomeMappability_benchmark.txt"
    shell:
        """
        ### Generate genome index
        printf '\033[1;36mGenerating genome mappability files (CopywriteR)...\\n\033[0m'
        $CONDA_PREFIX/bin/Rscript -e 'CopywriteR::preCopywriteR(output.folder = "{params.data_folder}", bin.size = {params.resolution}*1000, ref.genome = "{params.genome}", prefix = "")' &> {log.out}
        """


# Running CopyWriteR
rule CopywriteR:
    input:
        target_bam = os.path.join("01_BAM_filtered", ''.join(["{TARGET}_mapq", str(config["bam_features"]["MAPQ_threshold"]), "_", DUP, "_sorted.bam"])),
        target_bai = os.path.join("01_BAM_filtered", ''.join(["{TARGET}_mapq", str(config["bam_features"]["MAPQ_threshold"]), "_", DUP, "_sorted.bai"])),
        peaks = "04_Called_peaks/{TARGET}.filtered."+peak_type+"_peaks.xls",
        copywriteR_script = os.path.join(COPYWRITERDIR, "CopywriteR_script.R"),
        genome_mappability = os.path.join(COPYWRITERDIR, ''.join([str(re.sub("_.*$", "", genome_used).lower()),"_",str(config["copy_number_variation"]["kb_bin_resolution"]),"kb/GC_mappability.rda"]))
    output:
        #CNA_plot = os.path.join(COPYWRITERDIR, ''.join(["{TARGET}/CNA.plot_{TARGET}_all.chr_", str(config["copy_number_variation"]["kb_bin_resolution"]), "kb.pdf"])),
        collapsed_peak = temp(os.path.join(COPYWRITERDIR, "{TARGET}/{TARGET}_collapsed_peaks_chr.bed")),
        log2_read_counts = os.path.join(COPYWRITERDIR, "{TARGET}/CNAprofiles/log2_read_counts.igv")
    params:
        sample_config_table = config["workflow_configuration"]["sample_config_table"],
        outdir = os.path.join(home_dir, COPYWRITERDIR, "{TARGET}"),
        sample = "{TARGET}",
        target = os.path.join(home_dir, "01_BAM_filtered", ''.join(["{TARGET}_mapq", str(config["bam_features"]["MAPQ_threshold"]), "_", DUP, "_sorted.bam"])),
        collapsed_peak = os.path.join(home_dir, COPYWRITERDIR, "{TARGET}/{TARGET}_collapsed_peaks_chr.bed"),
        data_folder = os.path.join(home_dir, COPYWRITERDIR),
        resolution = str(config["copy_number_variation"]["kb_bin_resolution"]),
        genome = re.sub("_.*$", "", genome_used).lower(),
        peak_suffix = "04_Called_peaks/{TARGET}.filtered."+peak_type+"_peaks_chr",
        CNA_threshold = abs(config["copy_number_variation"]["CNA_threshold"]),
        CNA_plot_line_colors = config["copy_number_variation"]["CNA_plot_line_colors"],
        CNA_plot_point_size = config["copy_number_variation"]["CNA_plot_point_size"],
        CNA_plot_point_alpha = config["copy_number_variation"]["CNA_plot_point_transparency"]
    threads:
        max(math.floor(workflow.cores/2), 1)
    log:
        out = os.path.join(COPYWRITERDIR, "logs/{TARGET}_copywriteR.log")
    benchmark:
        "benchmarks/CopywriteR/CopywriteR---{TARGET}_benchmark.txt"
    shell:
        """
        printf '\033[1;36m{params.sample}: Running CopywriteR...\\n\033[0m'

        mkdir -p {params.outdir}/CNAprofiles
        rm -r {params.outdir}/CNAprofiles
        mkdir -p {params.outdir}

        BROAD=$(awk -v s="{params.sample}" '$1==s {{print $3; exit}}' {params.sample_config_table} | sed -e 's/\\(.*\\)/\\L\\1/')

        if [ $BROAD == "false" ]; then
            EXT="narrowPeak"
        else
            EXT="broadPeak"
        fi

        $CONDA_PREFIX/bin/bedtools merge -i {params.peak_suffix}.${{EXT}} > {output.collapsed_peak}

        $CONDA_PREFIX/bin/Rscript {input.copywriteR_script} \
        --SAMPLENAME={params.sample} \
        --BAMFILE={params.target} \
        --PEAKS={params.collapsed_peak} \
        --CORES={threads} \
        --COPYWRITERDIR={params.data_folder} \
        --RESOLUTION={params.resolution} \
        --GENOME={params.genome} \
        --CNATHRESHOLD={params.CNA_threshold} \
        --LINECOLOR={params.CNA_plot_line_colors} \
        --POINTSIZE={params.CNA_plot_point_size} \
        --POINTALPHA={params.CNA_plot_point_alpha} &> {log.out}
        """


# Conversion of CNA counts (filtered to threshold) to bedGraph
rule convert_CNA_to_bedGraph:
    input:
        log2_read_counts = os.path.join(COPYWRITERDIR, "{TARGET}/CNAprofiles/log2_read_counts.igv")
    output:
        bedGraph_filtered = temp(os.path.join(COPYWRITERDIR, ''.join(["{TARGET}/CNAprofiles/{TARGET}_filtered.abs.", str(config["copy_number_variation"]["CNA_threshold"]), "_linear_CNAcounts.bedGraph"])))
    params:
        sample = "{TARGET}",
        CNA_threshold = float(config["copy_number_variation"]["CNA_threshold"]),
        ploidy = float(config["copy_number_variation"].get("ploidy", 2))
    threads: 1
    benchmark:
        "benchmarks/convert_CNA_to_bedGraph/convert_CNA_to_bedGraph---{TARGET}_benchmark.txt"
    run:
        shell("printf '\033[1;36m {params.sample}: Filter and converting CNA counts to bedGraph...\\n\033[0m'")

        counts = pd.read_csv(input.log2_read_counts,  sep='\t+', engine='python', skiprows=1)

        # log2 ratio (relative to the sample baseline) -> integer copy number (round half up) -> linear ratio
        copy_number = numpy.floor(params.ploidy * 2**counts.iloc[:,4] + 0.5)
        ratio = copy_number / params.ploidy

        # Correct gains AND losses beyond the threshold; never CN = 0 (cannot divide by 0)
        keep = ((ratio >= params.CNA_threshold) | (ratio <= 1 / params.CNA_threshold)) & (copy_number > 0)

        # Store (ratio - 1): bigwigCompare adds a pseudocount of 1 to this track, so the
        # signal is divided by the ratio in CNA regions and by 1 everywhere else
        bdg = counts.iloc[:,[0,1,2]].copy()
        bdg["correction"] = ratio - 1
        bdg[keep].to_csv(output.bedGraph_filtered, header=False, index=False, sep='\t')



# Create reference genome index if not present
if not any([os.path.exists(''.join([re.sub(".gz", "", genome_fasta, count=0, flags=0),".fai"]))]):
    rule make_reference_genome_index:
        input:
            genome = ancient(genome_fasta)
        output:
            genome_fai = ''.join([re.sub(".gz", "", genome_fasta, count=0, flags=0),".fai"])
        benchmark:
            "benchmarks/make_reference_genome_index/make_reference_genome_index---benchmark.txt"
        shell:
            """
            printf '\033[1;36mGenerating genome index (.fai)...\\n\033[0m'
            $CONDA_PREFIX/bin/samtools faidx {input.genome} -o {output.genome_fai}
            """


# Extract chromosome sizes fro converstion to bigWig
rule extract_chromosome_sizes:
    input:
        genome_fai = ancient(''.join([re.sub(".gz", "", genome_fasta, count=0, flags=0),".fai"]))
    output:
        chrSizes = "03_bigWig_bamCoverage/.genome_chromosome_sizes.txt"
    benchmark:
        "benchmarks/extract_chromosome_sizes/extract_chromosome_sizes---benchmark.txt"
    shell:
        """
        printf '\033[1;36mExtracting chromosome sizes from genome index (.fai)...\\n\033[0m'
        cut -f1,2 {input.genome_fai} > {output.chrSizes}
        """


# Correct CNV on RPGC normalized bigWigs
rule correct_CNV_normalized_bigWigs:
    input:
        bedGraph_filtered = os.path.join(COPYWRITERDIR, ''.join(["{TARGET}/CNAprofiles/{TARGET}_filtered.abs.", str(config["copy_number_variation"]["CNA_threshold"]), "_linear_CNAcounts.bedGraph"])),
        chrSizes = "03_bigWig_bamCoverage/.genome_chromosome_sizes.txt",
        normalized_bigWig = os.path.join("03_bigWig_bamCoverage/RPGC_normalized/", ''.join(["{TARGET}_mapq", str(config["bam_features"]["MAPQ_threshold"]), "_", DUP, "_RPGC.normalized_bs", str(config["bigWig_binSize"]), ".bw"]))
    output:
        sorted_bedGraph = os.path.join(COPYWRITERDIR, ''.join(["{TARGET}/CNAprofiles/{TARGET}_filtered.abs.", str(config["copy_number_variation"]["CNA_threshold"]), "_linear_CNAcounts_sorted.bedGraph"])),
        CNA_corrected_bw = os.path.join("03_bigWig_bamCoverage/RPGC_normalized_CNA.corrected/", ''.join(["{TARGET}_mapq", str(config["bam_features"]["MAPQ_threshold"]), "_", DUP, "_RPGC.normalized_bs", str(config["bigWig_binSize"]), "_CNA.corrected.bw"]))
    params:
        sample = "{TARGET}",
        bigWig_filtered = os.path.join(COPYWRITERDIR, ''.join(["{TARGET}/CNAprofiles/{TARGET}_filtered.abs.", str(config["copy_number_variation"]["CNA_threshold"]), "_linear_CNAcounts.bw"])),
        bw_binSize = config["bigWig_binSize"]
    threads:
        max((workflow.cores-1), 1)
    log:
        bedGraphToBigWig_out = os.path.join(COPYWRITERDIR, "logs/{TARGET}_bedGraphToBigWig.log"),
        bigwigCompare_out = os.path.join("03_bigWig_bamCoverage/RPGC_normalized_CNA.corrected/log/{TARGET}_CNA.correction_bigwig.out")
    benchmark:
        "benchmarks/correct_CNV_normalized_bigWigs/correct_CNV_normalized_bigWigs---{TARGET}_benchmark.txt"
    shell:
        """
        sort -k1,1 -k2,2n {input.bedGraph_filtered} > {output.sorted_bedGraph}
        NROWSBDG=$(wc -l {output.sorted_bedGraph} | head -n 1 | cut -f 1 -d ' ')

        if [[ $NROWSBDG -gt 0 ]]
        then
            printf '\033[1;36m{params.sample}: signal correction for CNA...\\n\033[0m'

            $CONDA_PREFIX/bin/bedGraphToBigWig {output.sorted_bedGraph} {input.chrSizes} {params.bigWig_filtered} &> {log.bedGraphToBigWig_out}

            # signal / (track + 1): the track stores (copy ratio - 1) in CNA bins and is empty (= 0) elsewhere
            $CONDA_PREFIX/bin/bigwigCompare \
            --bigwig1 {input.normalized_bigWig} \
            --bigwig2 {params.bigWig_filtered} \
            -o {output.CNA_corrected_bw} \
            --operation ratio \
            --binSize {params.bw_binSize} \
            -p {threads} \
            -of bigwig \
            --pseudocount 0 1 &> {log.bigwigCompare_out}
        else
            cp {input.normalized_bigWig} {output.CNA_corrected_bw}
        fi
        """


# Correct GCbiased bigWigs
rule correct_CNV_GCbias_corrected_bigWigs:
    input:
        bedGraph_filtered = os.path.join(COPYWRITERDIR, ''.join(["{TARGET}/CNAprofiles/{TARGET}_filtered.abs.", str(config["copy_number_variation"]["CNA_threshold"]), "_linear_CNAcounts.bedGraph"])),
        chrSizes = "03_bigWig_bamCoverage/.genome_chromosome_sizes.txt",
        normalized_bigWig = os.path.join("03_bigWig_bamCoverage/RPGC_normalized_GC.corrected/", ''.join(["{TARGET}_mapq", str(config["bam_features"]["MAPQ_threshold"]), "_", DUP, "_RPGC.normalized_bs", str(config["bigWig_binSize"]), "_GC.corrected.bw"])),
        sorted_bedGraph = os.path.join(COPYWRITERDIR, ''.join(["{TARGET}/CNAprofiles/{TARGET}_filtered.abs.", str(config["copy_number_variation"]["CNA_threshold"]), "_linear_CNAcounts_sorted.bedGraph"]))
    output:
        CNA_corrected_bw = os.path.join("03_bigWig_bamCoverage/RPGC_normalized_GC.corrected_CNA.corrected/", ''.join(["{TARGET}_mapq", str(config["bam_features"]["MAPQ_threshold"]), "_", DUP, "_RPGC.normalized_bs", str(config["bigWig_binSize"]), "_GC.corrected_CNA.corrected.bw"]))
    params:
        sample = "{TARGET}",
        bigWig_filtered = os.path.join(COPYWRITERDIR, ''.join(["{TARGET}/CNAprofiles/{TARGET}_filtered.abs.", str(config["copy_number_variation"]["CNA_threshold"]), "_linear_CNAcounts.bw"])),
        bw_binSize = config["bigWig_binSize"]
    threads:
        max(math.floor(workflow.cores/2), 1)
    log:
        bedGraphToBigWig_out = os.path.join(COPYWRITERDIR, "logs/{TARGET}_bedGraphToBigWig.log"),
        bigwigCompare_out = os.path.join("03_bigWig_bamCoverage/RPGC_normalized_GC.corrected_CNA.corrected/log/{TARGET}_CNA.correction_GC.corrected.bigwig.out")
    benchmark:
        "benchmarks/correct_CNV_GCbias_corrected_bigWigs/correct_CNV_GCbias_corrected_bigWigs---{TARGET}_benchmark.txt"
    shell:
        """
        NROWSBDG=$(wc -l {input.sorted_bedGraph} | head -n 1 | cut -f 1 -d ' ')

        if [[ $NROWSBDG -gt 0 ]]
        then
            printf '\033[1;36m{params.sample}: signal correction for CNA of GCbias corrected bigWigs...\\n\033[0m'

            #$CONDA_PREFIX/bin/bedGraphToBigWig {input.sorted_bedGraph} {input.chrSizes} {params.bigWig_filtered} &> {log.bedGraphToBigWig_out}

            # signal / (track + 1): the track stores (copy ratio - 1) in CNA bins and is empty (= 0) elsewhere
            $CONDA_PREFIX/bin/bigwigCompare \
            --bigwig1 {input.normalized_bigWig} \
            --bigwig2 {params.bigWig_filtered} \
            -o {output.CNA_corrected_bw} \
            --operation ratio \
            --binSize {params.bw_binSize} \
            -p {threads} \
            -of bigwig \
            --pseudocount 0 1 &> {log.bigwigCompare_out}
        else
            cp {input.normalized_bigWig} {output.CNA_corrected_bw}
        fi
        """



# >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
# >>>>>>>>>>>>>>>>>>>>>>>>>>>  REPLICATE GROUPS  <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
# >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
# Optional 4th column 'group' of the sample config table: group average of every
# normalized/corrected bigWig set, and consensus peaks of the targets of each group.

# ----------------------------------------------------------------------------------------
# Group average of the normalized/corrected bigWigs (deepTools bigwigAverage)
rule bigwigAverage_replicate_groups:
    input:
        bigWigs = lambda wildcards: [os.path.join("03_bigWig_bamCoverage", wildcards.BWSET, ''.join([t, BW_SAMPLE_INFIX, wildcards.BWTYPE, ".bw"])) for t in GROUP_TARGETS[wildcards.GROUP]]
    output:
        group_average = os.path.join("03_bigWig_bamCoverage", "{BWSET}_merged", ''.join(["{GROUP}", BW_SAMPLE_INFIX, "{BWTYPE}_merged.bw"]))
    params:
        group = "{GROUP}",
        bw_set = "{BWSET}",
        outdir = os.path.join("03_bigWig_bamCoverage", "{BWSET}_merged"),
        blacklist_option = blacklist_option,
        bw_binSize = config["bigWig_binSize"]
    threads:
        max(math.floor(workflow.cores/max(len(GROUPNAMES), 1)), 1)
    log:
        out = os.path.join("03_bigWig_bamCoverage", "{BWSET}_merged", "logs", "{GROUP}_{BWTYPE}_bigwigAverage_log.out"),
        err = os.path.join("03_bigWig_bamCoverage", "{BWSET}_merged", "logs", "{GROUP}_{BWTYPE}_bigwigAverage_log.err")
    benchmark:
        "benchmarks/bigwigAverage_replicate_groups/bigwigAverage_replicate_groups---{BWSET}---{GROUP}_{BWTYPE}_benchmark.txt"
    shell:
        """
        printf '\033[1;36m{params.group}: averaging the {params.bw_set} bigWigs of the group...\\n\033[0m'

        mkdir -p {params.outdir}/logs

        $CONDA_PREFIX/bin/bigwigAverage \
        -b {input.bigWigs} \
        -o {output.group_average} \
        --binSize {params.bw_binSize} \
        {params.blacklist_option} \
        -p {threads} > {log.out} 2> {log.err}
        """



# ----------------------------------------------------------------------------------------
# Consensus peaks of each group (consensusRegions)
if (len(CONSENSUS_GROUPS) > 0):

    # Can consensusRegions be loaded? Without 'consensus_peaks > Rscript' the pipeline uses, and on
    # first use builds, a separate R environment inside the SPACCa one: $CONDA_PREFIX/share/consensusRegions_env.
    # Always exits 0: the status file says whether the consensus peaks can be made, and Snakemake
    # re-evaluates the jobs to run once this checkpoint is done. The status file is removed at the end of the run.
    localrules: consensusRegions_environment

    checkpoint consensusRegions_environment:
        output:
            status = CONSENSUS_STATUS
        params:
            rscript = CONSENSUS_RSCRIPT,
            env_dir = CONSENSUS_ENV_DIR,
            consensus_dir = CONSENSUS_DIR
        threads: 1
        log:
            out = os.path.join(CONSENSUS_DIR, "logs", "consensusRegions_environment.log")
        benchmark:
            "benchmarks/consensusRegions_environment/consensusRegions_environment---allGroups_benchmark.txt"
        shell:
            """
            printf '\033[1;36mChecking for consensusRegions...\\n\033[0m'

            mkdir -p {params.consensus_dir}/logs
            : > {log.out}

            # exit status 0 when the Rscript given as first argument can load consensusRegions
            has_consensusRegions() {{
                [ -x "$1" ] && "$1" -e 'quit(status = as.integer(!requireNamespace("consensusRegions", quietly = TRUE)))' >> {log.out} 2>&1
            }}

            REASON=""
            if [ -n "{params.rscript}" ]; then
                # R installation given in the config file: check it, never build anything
                RSCRIPT="{params.rscript}"
                if ! has_consensusRegions "$RSCRIPT"; then
                    REASON="consensusRegions cannot be loaded by $RSCRIPT (consensus_peaks > Rscript)"
                fi
            elif [ -z "{params.env_dir}" ]; then
                RSCRIPT=""
                REASON="CONDA_PREFIX is not set, so there is no SPACCa environment to build the consensusRegions environment in"
            else
                ENV_DIR="{params.env_dir}"
                RSCRIPT="$ENV_DIR/bin/Rscript"
                if ! has_consensusRegions "$RSCRIPT"; then
                    mkdir -p "$(dirname "$ENV_DIR")" 2>> {log.out} || true
                    if [ ! -w "$(dirname "$ENV_DIR")" ]; then
                        REASON="$(dirname "$ENV_DIR") is not writable (SPACCa environment shared with other users?)"
                    else
                        CONDA_BIN="${{CONDA_EXE:-${{MAMBA_EXE:-}}}}"
                        if [ -z "$CONDA_BIN" ]; then
                            CONDA_BIN=$(command -v mamba || command -v conda || command -v micromamba || true)
                        fi

                        if [ -z "$CONDA_BIN" ]; then
                            REASON="no conda, mamba or micromamba found to build the consensusRegions environment"
                        else
                            # one build at a time, also between runs sharing the same SPACCa environment
                            exec 9> "$ENV_DIR.lock"
                            if command -v flock > /dev/null 2>&1; then
                                flock -w 7200 9 || true
                            fi

                            if ! has_consensusRegions "$RSCRIPT"; then
                                printf '\033[1;36mBuilding the consensusRegions environment in %s (first use only, it takes some minutes)...\\n\033[0m' "$ENV_DIR"
                                rm -rf "$ENV_DIR"

                                # 1. the bioconda package
                                "$CONDA_BIN" create -y -q -p "$ENV_DIR" --override-channels -c conda-forge -c bioconda bioconductor-consensusregions >> {log.out} 2>&1 || true

                                # 2. if not available: R and the dependencies from conda, consensusRegions from Bioconductor (GitHub as last resort)
                                if ! has_consensusRegions "$RSCRIPT"; then
                                    rm -rf "$ENV_DIR"
                                    "$CONDA_BIN" create -y -q -p "$ENV_DIR" --override-channels -c conda-forge -c bioconda \
                                    "r-base>=4.5" r-biocmanager r-dplyr r-ggplot2 r-rlang r-tibble r-tidyr \
                                    bioconductor-biocgenerics bioconductor-biocparallel bioconductor-genomeinfodb bioconductor-genomicranges \
                                    bioconductor-iranges bioconductor-rsamtools bioconductor-rtracklayer bioconductor-s4vectors \
                                    bioconductor-summarizedexperiment >> {log.out} 2>&1 || true

                                    if [ -x "$RSCRIPT" ]; then
                                        "$RSCRIPT" -e 'options(repos = c(CRAN = "https://cloud.r-project.org")); try(BiocManager::install("consensusRegions", update = FALSE, ask = FALSE)); if (!requireNamespace("consensusRegions", quietly = TRUE)) install.packages("https://github.com/sebastian-gregoricchio/consensusRegions/archive/refs/heads/main.tar.gz", repos = NULL, type = "source")' >> {log.out} 2>&1 || true
                                    fi
                                fi

                                if has_consensusRegions "$RSCRIPT"; then
                                    # optional, only used for the UpSet plot
                                    "$RSCRIPT" -e 'if (!requireNamespace("ComplexUpset", quietly = TRUE)) try(install.packages("ComplexUpset", repos = "https://cloud.r-project.org"))' >> {log.out} 2>&1 || true
                                else
                                    rm -rf "$ENV_DIR"
                                    REASON="the consensusRegions environment could not be built (no internet connection?)"
                                fi
                            fi

                            rm -f "$ENV_DIR.lock"
                        fi
                    fi
                fi
            fi

            if [ -z "$REASON" ]; then
                printf 'available\\t%s\\n' "$RSCRIPT" > {output.status}
                printf '\033[1;36mconsensusRegions found: %s\\n\033[0m' "$RSCRIPT"
            else
                printf 'unavailable\\t%s\\n' "$REASON" > {output.status}
                printf '\033[1;33mConsensus peaks skipped: %s.\\nDetails in {log.out}. To build the environment by hand:\\n  conda create -y -p $CONDA_PREFIX/share/consensusRegions_env -c conda-forge -c bioconda bioconductor-consensusregions\\n\033[0m' "$REASON"
            fi
            """



    # R script used by every group; written at run time and deleted when the last group is done
    rule generate_consensusRegions_Rscript:
        output:
            script = temp(os.path.join(CONSENSUS_DIR, "SPACCa_consensusRegions_script.R"))
        threads: 1
        benchmark:
            "benchmarks/generate_consensusRegions_Rscript/generate_consensusRegions_Rscript---allGroups_benchmark.txt"
        run:
            shell("printf '\033[1;36mGenerating the Rscript used to build the consensus peaks (consensusRegions)...\\n\033[0m'")

            x = r"""# SPACCa: consensus peaks of one replicate group with consensusRegions
            # Written by the pipeline at run time and deleted at the end of the run.

            args = commandArgs(trailingOnly = TRUE)

            get_arg = function(key, default = "") {
                hit = grep(paste0("^--", key, "="), args, value = TRUE)
                if (length(hit) == 0) return(default)
                sub(paste0("^--", key, "="), "", hit[1])
            }
            split_arg = function(key) {
                value = get_arg(key)
                if (!nzchar(value)) return(character(0))
                strsplit(value, ",", fixed = TRUE)[[1]]
            }

            group = get_arg("GROUP")
            peak_files = split_arg("PEAKS")
            target_names = split_arg("TARGETS")
            bam_files = split_arg("BAMS")
            frip_table = get_arg("FRIPTABLE")
            blacklist = get_arg("BLACKLIST")
            out_bed = get_arg("OUTBED")
            out_stats = get_arg("OUTSTATS")
            out_qc = get_arg("OUTQC")
            out_rds = get_arg("OUTRDS")
            threads = max(as.integer(get_arg("THREADS", "1")), 1L)
            combination = get_arg("COMBINATION", "stouffer")
            weighting = get_arg("WEIGHTS", "equal")
            min_replicates_setting = get_arg("MINREPLICATES", "")
            calibrate = toupper(get_arg("CALIBRATE", "FALSE")) == "TRUE"
            n_permutations = as.integer(get_arg("NPERMUTATIONS", "50"))
            target_fdr = as.numeric(get_arg("TARGETFDR", "0.05"))
            seed = as.integer(get_arg("SEED", "42"))
            recentre_width = as.integer(get_arg("RECENTREWIDTH", "0"))
            broad = toupper(get_arg("BROAD", "FALSE")) == "TRUE"

            suppressPackageStartupMessages(library(consensusRegions))
            message("Group: ", group, " (", length(peak_files), " replicates: ", paste(target_names, collapse = ", "), ")")
            message("consensusRegions version: ", as.character(utils::packageVersion("consensusRegions")))
            n_replicates = length(peak_files)


            ## Replicates that must hold a peak: a count, a proportion (< 1) or a percentage ("50%"), rounded up
            ## as consensusRegions does, then kept between 2 (smallest consensus) and the size of the group
            resolve_min_replicates = function(value, n) {
                value = trimws(value)
                if (!nzchar(value) || tolower(value) %in% c("none", "null", "na")) return(NULL)
                if (grepl("%$", value)) {
                    total = ceiling(as.numeric(sub("%$", "", value)) / 100 * n)
                } else {
                    number = as.numeric(value)
                    total = if (number < 1) ceiling(number * n) else round(number)
                }
                if (is.na(total) || total <= 0) stop("min_replicates '", value, "' is not a count, a proportion or a percentage")
                if (total < 2) {
                    message("min_replicates '", value, "' gives ", total, " of ", n, " replicates: 2 are used, the smallest consensus")
                    total = 2
                }
                if (total > n) {
                    message("min_replicates '", value, "' gives ", total, " replicates but the group has ", n, ": ", n, " are used")
                    total = n
                }
                as.integer(total)
            }
            min_replicates = resolve_min_replicates(min_replicates_setting, n_replicates)
            message("Replicates that must hold a peak: ", if (is.null(min_replicates)) "2 (consensusRegions default)" else min_replicates)


            ## Blacklisted regions (the BED file given to deepTools)
            exclude_regions = NULL
            if (nzchar(blacklist) && file.exists(blacklist)) {
                exclude_regions = tryCatch({
                    bl = utils::read.delim(blacklist, header = FALSE, comment.char = "#", stringsAsFactors = FALSE)
                    GenomicRanges::GRanges(seqnames = as.character(bl[[1]]),
                                           ranges = IRanges::IRanges(start = as.integer(bl[[2]]) + 1L, end = as.integer(bl[[3]])))
                }, error = function(e) {
                    message("The blacklist could not be read (", conditionMessage(e), "): no regions excluded")
                    NULL
                })
            }
            message("Blacklisted regions: ", if (is.null(exclude_regions)) 0 else length(exclude_regions))


            ## Peaks as MACS wrote them, chromosome names untouched
            peak_list = readPeakSets(peak_files,
                                     sampleNames = target_names,
                                     keepStandardChromosomes = FALSE,
                                     seqlevelsStyle = NULL)


            ## Replicate weights
            frip = NULL
            if (weighting == "frip") {
                frip_tb = utils::read.delim(frip_table, stringsAsFactors = FALSE)
                frip = as.numeric(frip_tb$FRiP[match(target_names, frip_tb$sample)])
            }
            library_size = NULL
            if (weighting == "librarySize") {
                ## mapped reads from the BAM index; SPACCa names it *.bai rather than *.bam.bai, so try both
                mapped_reads = function(bam) {
                    for (index in unique(c(bam, sub("\\.bam$", "", bam), sub("\\.bam$", ".bai", bam)))) {
                        value = tryCatch(sum(Rsamtools::idxstatsBam(bam, index = index)$mapped), error = function(e) NA_real_)
                        if (!is.na(value)) return(value)
                    }
                    stop("no index found for ", bam)
                }
                library_size = unname(vapply(bam_files, mapped_reads, numeric(1)))
            }
            weights = computeReplicateWeights(peak_list,
                                              method = weighting,
                                              frip = frip,
                                              librarySize = library_size)
            message("Replicate weights (", weighting, "): ", paste(names(weights), signif(weights, 3), sep = " = ", collapse = ", "))


            ## Optional calibration of the combined threshold, with the same settings as the consensus
            calibration = NULL
            if (calibrate) {
                calibration = calibrateThreshold(peak_list,
                                                 weights = weights,
                                                 combinationMethod = combination,
                                                 nPermutations = n_permutations,
                                                 targetFDR = target_fdr,
                                                 minReplicates = min_replicates,
                                                 excludeRegions = exclude_regions,
                                                 BPPARAM = threads,
                                                 seed = seed)
            }


            ## Consensus
            result = buildConsensus(peak_list,
                                    weights = weights,
                                    calibration = calibration,
                                    combinationMethod = combination,
                                    minReplicates = min_replicates,
                                    excludeRegions = exclude_regions)
            consensus = consensusRanges(result)
            message("Consensus regions: ", length(consensus))


            ## Consensus BED (score = 10 x combined -log10 p, capped at 1000, as exportConsensus() does)
            if (length(consensus) == 0) {
                message("WARNING: the consensus of group ", group, " is empty, the BED file is empty")
                invisible(file.create(out_bed))
            } else if ((recentre_width > 0) && !broad) {
                message("Recentring the consensus on the summits: ", recentre_width, " bp")
                recentred = recentrePeaks(result, width = recentre_width)
                neg_log10_p = S4Vectors::mcols(recentred)$combinedNegLog10P
                if (is.null(neg_log10_p)) neg_log10_p = rep(NA_real_, length(recentred))
                score = pmin(round(neg_log10_p * 10), 1000)
                score[is.na(score)] = 0
                S4Vectors::mcols(recentred) = S4Vectors::DataFrame(name = paste0("consensus_", seq_along(recentred)),
                                                                   score = as.integer(pmax(score, 0)))
                rtracklayer::export(recentred, con = out_bed, format = "bed")
            } else {
                exportConsensus(result, file = out_bed, format = "bed")
            }


            ## Per-replicate statistics
            utils::write.table(as.data.frame(consensusStats(result)), file = out_stats, sep = "\t", quote = FALSE, row.names = FALSE)


            ## QC plots
            draw_plot = function(label, plot) {
                tryCatch(print(plot), error = function(e) message("Plot ", label, " skipped: ", conditionMessage(e)))
            }
            grDevices::pdf(out_qc, width = 8, height = 6)
            draw_plot("plotRescue", plotRescue(result))
            draw_plot("plotJaccard", plotJaccard(result))
            if (!is.null(calibration)) draw_plot("plotCalibration", plotCalibration(calibration))
            if (requireNamespace("ComplexUpset", quietly = TRUE) && (length(consensus) > 0)) {
                draw_plot("plotUpset", plotUpset(result))
            } else {
                message("Plot plotUpset skipped: it needs the ComplexUpset package and a non-empty consensus")
            }
            invisible(grDevices::dev.off())


            ## Whole result, for further work in R
            saveRDS(result, file = out_rds)
            message("Done.")
            """

            with open(str(output.script), "w") as f:
                f.write(x)



    # Consensus peaks of one group
    rule consensus_peaks_replicate_groups:
        input:
            peaks = lambda wildcards: [''.join(["04_Called_peaks/", t, ".filtered.", peak_type, "_peaks.xls"]) for t in GROUP_TARGETS[wildcards.GROUP]],
            bams = (lambda wildcards: [os.path.join("01_BAM_filtered", t + FILTERED_BAM_SUFFIX) for t in GROUP_TARGETS[wildcards.GROUP]]) if (CONSENSUS_WEIGHTS == "librarySize") else [],
            bais = (lambda wildcards: [os.path.join("01_BAM_filtered", t + FILTERED_BAI_SUFFIX) for t in GROUP_TARGETS[wildcards.GROUP]]) if (CONSENSUS_WEIGHTS == "librarySize") else [],
            frip_table = "05_Quality_controls_and_statistics/peaks_stats/all_samples_FRiP_report.tsv" if (CONSENSUS_WEIGHTS == "frip") else [],
            script = os.path.join(CONSENSUS_DIR, "SPACCa_consensusRegions_script.R"),
            environment_status = ancient(CONSENSUS_STATUS)   # gives the Rscript to use; ancient: re-written at every run, it must not trigger re-runs
        output:
            bed = os.path.join(CONSENSUS_DIR, "{GROUP}", "{GROUP}_consensus_peaks.bed"),
            stats = os.path.join(CONSENSUS_DIR, "{GROUP}", "{GROUP}_consensus_stats.tsv"),
            qc = os.path.join(CONSENSUS_DIR, "{GROUP}", "{GROUP}_consensus_QC.pdf"),
            rds = os.path.join(CONSENSUS_DIR, "{GROUP}", "{GROUP}_consensusRegions.rds")
        params:
            group = "{GROUP}",
            outdir = os.path.join(CONSENSUS_DIR, "{GROUP}"),
            rscript = lambda wildcards: consensus_environment_status()[1],
            peaks = lambda wildcards: ','.join([PEAK_FILE[t] for t in GROUP_TARGETS[wildcards.GROUP]]),
            targets = lambda wildcards: ','.join(GROUP_TARGETS[wildcards.GROUP]),
            bams = lambda wildcards: ','.join([os.path.join("01_BAM_filtered", t + FILTERED_BAM_SUFFIX) for t in GROUP_TARGETS[wildcards.GROUP]]),
            frip_table = "05_Quality_controls_and_statistics/peaks_stats/all_samples_FRiP_report.tsv",
            broad = lambda wildcards: str(TARGET_IS_BROAD[GROUP_TARGETS[wildcards.GROUP][0]]),
            blacklist = blacklist,
            combination_method = CONSENSUS_COMBINATION,
            weight_method = CONSENSUS_WEIGHTS,
            min_replicates = CONSENSUS_MIN_REPLICATES,
            calibrate = str(CONSENSUS_CALIBRATE),
            n_permutations = CONSENSUS_N_PERMUTATIONS,
            target_FDR = CONSENSUS_TARGET_FDR,
            seed = CONSENSUS_SEED,
            recentre_width = CONSENSUS_RECENTRE_WIDTH
        threads:
            max(math.floor(workflow.cores/len(CONSENSUS_GROUPS)), 1)
        log:
            out = os.path.join(CONSENSUS_DIR, "{GROUP}", "logs", "{GROUP}_consensusRegions.log")
        benchmark:
            "benchmarks/consensus_peaks_replicate_groups/consensus_peaks_replicate_groups---{GROUP}_benchmark.txt"
        shell:
            """
            printf '\033[1;36m{params.group}: building the consensus peaks (consensusRegions)...\\n\033[0m'

            mkdir -p {params.outdir}/logs

            "{params.rscript}" {input.script} \
            "--GROUP={params.group}" \
            "--PEAKS={params.peaks}" \
            "--TARGETS={params.targets}" \
            "--BAMS={params.bams}" \
            "--FRIPTABLE={params.frip_table}" \
            "--BLACKLIST={params.blacklist}" \
            "--OUTBED={output.bed}" \
            "--OUTSTATS={output.stats}" \
            "--OUTQC={output.qc}" \
            "--OUTRDS={output.rds}" \
            "--THREADS={threads}" \
            "--COMBINATION={params.combination_method}" \
            "--WEIGHTS={params.weight_method}" \
            "--MINREPLICATES={params.min_replicates}" \
            "--CALIBRATE={params.calibrate}" \
            "--NPERMUTATIONS={params.n_permutations}" \
            "--TARGETFDR={params.target_FDR}" \
            "--SEED={params.seed}" \
            "--RECENTREWIDTH={params.recentre_width}" \
            "--BROAD={params.broad}" &> {log.out}
            """


### The consensusRegions status file is checked again at every run: remove it when the run ends
def _remove_consensus_status():
    if os.path.exists(CONSENSUS_STATUS):
        os.remove(CONSENSUS_STATUS)

onsuccess:
    _remove_consensus_status()

onerror:
    _remove_consensus_status()



# ------------------------------------------------------------------------------
#                                 END pipeline
# ------------------------------------------------------------------------------

