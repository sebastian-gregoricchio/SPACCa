---
title: "changeLog"
---

# SPACCa [<img src="https://sebastian-gregoricchio.github.io/SPACCa/SPACCa_logo.svg" align="right" height = 150/>](https://sebastian-gregoricchio.github.io/SPACCa)
[![forks](https://img.shields.io/github/forks/sebastian-gregoricchio/SPACCa?style=social)](https://github.com/sebastian-gregoricchio/SPACCa/fork)


<br>

#### [v0.1.4](https://github.com/sebastian-gregoricchio/SPACCa/releases/tag/0.1.4) - December 10<sup>th</sup> 2026
* **Replicate groups** (ChIP-analyses workflow): new optional 4th column `group` in the sample config table. Tables with three columns work as before. Targets with an empty cell, `none` or `NA` belong to no group; groups with a single target are skipped. Group names may contain letters, digits, dots, underscores and dashes only.
* **Group-averaged bigWigs**: for every group, the normalized/corrected bigWigs of its targets are averaged with deepTools `bigwigAverage` (same bin size and blacklist as the per-sample bigWigs): `RPGC_normalized` always, and `RPGC_normalized_GC.corrected`, `RPGC_normalized_CNA.corrected`, `RPGC_normalized_GC.corrected_CNA.corrected` when GC-bias and/or CNA correction are on. Raw-coverage bigWigs are not averaged. Output: `03_bigWig_bamCoverage/<set>_merged/<group>_mapq<MAPQ>_<dup>_<suffix>_merged.bw`. `bigwigAverage` needs deepTools >= 3.5.2: the conda environment now pins deepTools 3.5.5, and older environments skip the averages with a message.
* **Consensus peaks** with [consensusRegions](https://bioconductor.org/packages/consensusRegions) for every group whose targets are all narrow or all broad: `04_Called_peaks/consensus_peaks/<group>/` with `<group>_consensus_peaks.bed`, `<group>_consensus_stats.tsv`, `<group>_consensus_QC.pdf` and `<group>_consensusRegions.rds`. The peaks are those called by MACS (`*_peaks.narrowPeak/broadPeak`, not the `_chr` copies), chromosome names are kept as they are and the blacklist is excluded. consensusRegions needs R >= 4.5, which cannot live in the SPACCa environment (CopywriteR needs R 4.2): at the first run with groups the pipeline builds a separate R environment in `$CONDA_PREFIX/share/consensusRegions_env` and uses it afterwards. When this is not possible (no internet, environment not writable) the consensus peaks are skipped with a message and the rest of the pipeline runs. New config section `consensus_peaks` (defaults are used when it is missing): `Rscript` (another R installation, or `none` to switch the consensus peaks off), `min_replicates` (count, proportion or percentage of the group's replicates that must hold a peak), `combination_method`, `weight_method`, `calibrate_threshold`, `n_permutations`, `target_FDR`, `seed`, `recentre_width`.
* Peaks merged for the correlations/PCA at peaks (`all_peaks_merged_sorted.bed`) are built from the declared peak file of each target of the run only: the glob used before also caught the `*_peaks_chr` copies (duplicated, `chr`-prefixed regions for genomes without `chr`) and peak files left by other runs.
* The `broad` value of a target is now read by exact match on the first column in `MACS_peak_QC` and `CopywriteR` (as the MACS rules already did), so a group or input named like a target no longer breaks it.
* Fixed `make_reference_genome_index` (ChIP-analyses workflow), which referred to an input name that does not exist (`{input.genome_fasta}`) and therefore failed whenever the genome FASTA had no `.fai` index next to it.

<br>

#### [v0.1.3](https://github.com/sebastian-gregoricchio/SPACCa/releases/tag/0.1.3) - November 22<sup>th</sup> 2026
* **Paired-end data: filtered BAMs keep complete read pairs only** (DNA-mapping and ChIP-analyses workflows). The MAPQ filter acts on single reads, so a read whose mate was removed stayed in the BAM as an orphan that still carried the old proper-pair flag, mate position and TLEN: R1 and R2 counts differed in the filtered BAMs, and MACS (`-f BAMPE`) and `bamCoverage --extendReads` treated orphans as complete fragments. After the MAPQ filter, mates are now re-paired (`samtools collate` + `samtools fixmate -m`) and only primary, properly paired alignments are kept (`samtools view -f 2 -F 2828`) before duplicate marking. Secondary and supplementary alignments are removed as well. Single-end data are not affected. Output file names are unchanged; the step is streamed and leaves no intermediate files.
* **CNA correction fixed**: copy numbers are rounded to integers (round(ploidy x 2<sup>log2</sup>)), gains and losses beyond `CNA_threshold` are both corrected (CN = 0 is not corrected), the signal is divided by CN/ploidy and `CNA_threshold` is no longer truncated to an integer. Applies to both the RPGC and the GC-corrected CNA-corrected bigWigs. New config parameter `copy_number_variation > ploidy` (default 2).

<br>

#### [v0.1.2](https://github.com/sebastian-gregoricchio/SPACCa/releases/tag/0.1.2) - July 5<sup>th</sup> 2026
* The analyses snakefile now allos for samples without input/control sample.

<br>

#### [v0.1.1](https://github.com/sebastian-gregoricchio/SPACCa/releases/tag/0.1.1) - July 5<sup>th</sup> 2026
* Minor bug fixing for handling sample names in peak calling rule.
* Manual update.

<br>

#### [v0.1.0](https://github.com/sebastian-gregoricchio/SPACCa/releases/tag/0.1.0) - April 30<sup>th</sup> 2025
* First release (some manuals are still missing but the workflow is functional).
