# pearl-viromics
**Repository status:** Research analysis scripts organised by figure, documenting the computational analyses performed for this study.
Code and intermediate data for the analysis of the extracellular faecal virome of 15 mother-infant pairs from the Pregnancy and EARly Life (PEARL) study.
Krishnamurthy R., Cook R., Ponsero A., Mijic L., Tiwari S., Talas J., Dyball X., Pye H., Telatin A., Baker D., Philips S., Watt R., Hughes S., Savva G., Hayhoe A., Hall L., Adriaenssens E. *Preferential sharing of virus populations between mothers and infants in early life.* Preprint, posted 26 August 2026. https://doi.org/10.21203/rs.3.rs-9843599/v1
**Raw sequencing data:** ENA accession PRJEB123118 # 

## Repository structure

```
pearl-viromics/
├── vOTUs_identification_code.rtf          Command-line pipeline (assembly to microdiversity)
├── Fig1.R                                 Cohort overview, vOTU properties, decontamination
├── Fig2.R                                 Proteomic trees and family-level clustering
├── Fig3.R                                 Alpha and beta diversity
├── Fig4.R                                 Persistence and sharing classification
├── Fig5.R                                 Microdiversity, selection and sharing enrichment
├── 3531_pearl.fa.gz                       Final non-redundant vOTU database (3,531 sequences)
├── medium_and_above_dereplicated_vOTUs_list.csv   CheckV quality + geNomad taxonomy per vOTU
├── raw_coverM_blank_vOTUs.csv             Raw CoverM RPKM table, all samples + 2 blanks
└── global_gene_microdiversity.tsv.zip     MetaPop per-gene pi and pN/pS output (~224 MB unzipped)
```

### Selected data files included here

| File | Description |
|------|-------------|
| `3531_pearl.fa.gz` | Nucleotide FASTA of the 3,531 final vOTU representatives, each named by its source contig. Used as the mapping reference and as input to iPHoP, PhaTYP, Pharokka and MetaPop. |
| `medium_and_above_dereplicated_vOTUs_list.csv` | 6,751 rows, one per medium-quality-and-above dereplicated viral contig, before abundance filtering. Columns: `contig_id`, CheckV fields (`CV_contig_length`, `provirus`, `gene_count`, `viral_genes`, `CV_checkv_quality`, `miuvig_quality`, `completeness`, `completeness_method`, `contamination`, `kmer_freq`, `warnings`) and geNomad taxonomy (`GN_Realm`, `Kingdom`, `Phylum`, `Class`, `Order`, `Family`). |
| `raw_coverM_blank_vOTUs.csv` | Raw CoverM RPKM matrix: rows are contigs (`contig_id`), columns are the 137 samples (e.g. `E002B_M12` for an infant sample and `E002_T2` for a maternal sample) plus `Blank_1.RPKM` and `Blank_2.RPKM`. This is the pre-threshold, pre-decontamination table. |
| `global_gene_microdiversity.tsv.zip` | MetaPop global microdiversity output, one row per gene per sample. Columns: `contig_gene`, `source` (sample BAM name), `contig`, `pi`, `num_snps`, `gene_len`, `theta`, `taj_D`, `expN`, `expS`, `obsN`, `obsS`, `pNpS_ratio`, `snps_present`. Covers 3,529 of the 3,531 vOTUs. |

### External files required but not included in this repository

The complete scripts cannot be run unchanged using only the files in this repository. The following additional inputs are needed for the indicated steps; they are not all necessary to inspect the reported tables and results.

| File | Needed by | Where to get it |
|------|-----------|-----------------|
| `V1_Minor revised_Supplementary_tables_revised.xlsx` (sheets `S1-Metadata`, `S2-Taxonomy`, `S4-vOTU_Abundance`) | Fig1.R, Fig3.R, Fig4.R, Fig5.R | Supplementary material of the manuscript. Scripts expect it at `~/PEARL_Nature_Micro_Submission/V1_Minor revised_Supplementary_tables_revised.xlsx`. |
| `seqfu_stats.csv` | Fig1.R | Locally prepared sequencing-statistics/metadata input, not supplied here. The script expects fields including `SampleID`, `Month` / `Months`, `PairID`, `SampleType`, `SeqCount`, `Feeding_Label`, `Delivery_mode`. |
| `all_bracken_long_unified.tsv` | Fig3.R (Supplementary Fig 5 only) | Bracken-derived long-format table, not deposited here. Expected columns include `TaxName`, `New_est_reads` and sample identifiers. |
| ViPTreeGen Newick trees | Fig2.R | Not deposited. Exact tree-based cluster regeneration requires the corresponding trees and clustering inputs; the assigned classifications can be inspected in the supplementary taxonomy table. |

---

## How to run

The R scripts are sequential, not standalone: downstream scripts use objects created by earlier scripts in the same R session. Some steps additionally require the external inputs above and manual file selection or figure assembly.

```
Fig1.R  →  builds the `PEARL` phyloseq object (OTU table, taxonomy, sample data)
            and applies the 15-RPKM threshold + removes 5 blank-derived contaminants
   ↓
Fig2.R  →  subsets `PEARL` by realm to produce the vOTU lists for ViPTreeGen
   ↓
Fig3.R  →  builds `otu_long` / `bubble_data` (long-format abundance per vOTU x pair x timepoint x type)
   ↓
Fig4.R  →  builds `pers_df_all`, `pers_with_months`, `pers_long` (persistence and sharing classes)
   ↓
Fig5.R  →  joins the above with `global_gene_microdiversity.tsv`
```

---
## Command-line processing: `vOTUs_identification_code.rtf`

Shell commands for upstream processing are recorded in the order they were run. Commands were run stepwise on an HPC cluster.

**Manuscript sections:** Methods, *Assembly and mining viral sequences*; *Abundance estimation, decontamination, and denoising*; *Taxonomic Assignment and other functional annotations*; *Persistence and sharing of vOTU classification* (MetaPop).

| Step | Tool | Input | Output |
|------|------|-------|--------|
| Assembly | MEGAHIT (`--k-min 21 --k-max 149 --k-step 24 --min-contig-len 1500`) | QC'd, dehumanised paired reads per sample | `final.assembly.fa` |
| Assembly refinement | Phables v1.3.2 | assembly graph | refined contigs |
| Viral identification | geNomad `end-to-end`, VirSorter2 (`--include-groups dsDNAphage,ssDNA,RNA --min-score 0.9`), DeepVirFinder (`-l 1500`), VIBRANT | `final.assembly.fa` | per-tool viral contig predictions; combined and dereplicated at 100% |
| Quality assessment | CheckV `end_to_end` | combined viral contigs | `quality_summary.tsv` → filtered to medium-quality and above (see `medium_and_above_dereplicated_vOTUs_list.csv`) |
| vOTU clustering | BLAST+ `makeblastdb`/`blastn`, then CheckV `anicalc.py` and `aniclust.py` (`--min_ani 95 --min_tcov 85`) | viral contigs | `my_viral_clusters.tsv` → species-level vOTU representatives (`3531_pearl.fa.gz`) |
| Abundance | minimap2 (`-x sr`) + SAMtools, then CoverM `contig` (`-m rpkm --min-read-percent-identity 0.90 --min-read-aligned-percent 0.75 --min-covered-fraction 0.75`; `0` for blanks) | reads + vOTU reference | per-sample RPKM tables → `raw_coverM_blank_vOTUs.csv` |
| Functional annotation | Pharokka v1.7.4 (`-g prodigal-gv`) | `3531_pearl.fa` | CDS predictions and functional annotation; the `.faa` feeds vConTACT2 |
| Taxonomy | geNomad `annotate`; vConTACT2 with INPHARED; `graphanalyzer.py`; ViPTreeGen | assembly / amino acid files | realm-to-family assignments (`GN_Realm` ... `Family` columns) |
| Host prediction | iPHoP v1.3.3 (`add_to_db` with renamed MAGs + GTDB results, then `predict`, min confidence 90) | `3531_pearl.fa` + custom DB | host predictions at family level |
| Lifestyle | PhaTYP via phabox2 (`--task phatyp`, score >= 0.7) | `3531_pearl.fa` | temperate / virulent calls (`ViralLifestyle`) |
| Microdiversity | MetaPop (`--global --id_min 90 --min_len 75 --min_cov 75 --min_qual 30 --subsample_size 10 --skip_preproc --no_macro --no_viz`) | BAM files + vOTU FASTA | `global_gene_microdiversity.tsv` |

---

## `Fig1.R`

Builds the `PEARL` phyloseq object used by every downstream script, plots the cohort overview and vOTU properties, and documents the abundance threshold and decontamination.

Manuscript sections: Figure 1A-C; Results, *The human gut extracellular virome is predominantly composed of members of the realm Duplodnaviria*; Methods, *Abundance estimation, decontamination, and denoising*; Supplementary Figures 1-2.

Inputs
- `V1_Minor revised_Supplementary_tables_revised.xlsx`, sheets `S1-Metadata` (sample metadata, keyed on `Sample`), `S2-Taxonomy` (per-vOTU taxonomy, keyed on `genome_id`), `S4-vOTU_Abundance` (filtered abundance matrix, keyed on `genome_id`)
- `seqfu_stats.csv` 
- `raw_coverM_blank_vOTUs.csv` 
- `medium_and_above_dereplicated_vOTUs_list.csv` 

Outputs
- `combined_figure1.svg` - Figure 1: panel A (sequencing depth bubble plot by pair and timepoint, with feeding and delivery mode), panel B (vOTU length distribution with realm-wise medians), panel C (vOTU count per realm)
- Printed to console: per-realm mean/median vOTU length and count table (the values quoted in the Results text: 36.9 kb Duplodnaviria, 5.1 kb former "Monodnaviria", 2.6 kb Riboviria)
- Supplementary Figures 1-2, displayed not saved: Blank_1 vs Blank_2 RPKM correlation plot, and a log-scale RPKM boxplot with the 15-RPKM threshold line
- Printed to console: Spearman correlations of family richness and detected vOTU count against sequencing depth
- R-session objects: `PEARL`, `samples_df`, `seq_stats`, `tax_mat`, `otu_mat`

Key parameters
- RPKM values `<= 15` are set to 0 (a threshold informed by the blank controls); a vOTU is counted as detected when RPKM > 15.
- Five vOTUs are removed as blank-derived contaminants based on blank: `E015B_11591`, `E002_42230`, `E028B_05407`, `E026_11323`, `E027B_16480`
- `pair_map` recodes the original identifiers (`E002`-`E039`) to the published pair labels (A-O)

---

## `Fig2.R`

Splits vOTUs by realm, exports contig lists for FASTA subsetting and ViPTreeGen, and parses the resulting trees into family-level clusters (`Family_Cluster_id`).

Manuscript sections: Figure 2A-C (proteomic trees); Methods, *Taxonomic Assignment and other functional annotations* (the family-level clustering of unclassified vOTUs).

Inputs
- `PEARL` phyloseq object - for taxonomy (from Supplementary table)
- Newick tree(s) from ViPTreeGen, e.g. `Duplo_unclassified.newick` (not in repo)

Outputs
- `Duplolist.txt`, `Monolist.txt`(former "Monodnaviria"), `Ribolist.txt` (Riboviria)
- `subtree_tips_output.txt` - two columns: `subtree_id` and the comma-separated tip labels of each subtree
- `Duplo_subtrees_table.txt` - produced from the above with the `awk` one-liner in the comments; one row per `subtree_id` / contig pair. These subtree IDs become the `Cluster<N>` family-level identifiers used throughout the manuscript.
- The trees themselves were visualised in iTOL; Figure 2 was assembled outside R using Inkscape.

Key parameters
- `treeSlice(tree, 0.045, trivial = TRUE, orientation = "tipwards")` - the 0.045 branch-length cutoff was calibrated against a reference tree of 34 known families
- Grouping for the trees: Duplodnaviria + unclassified; former "Monodnaviria" + *Anelloviridae*; Riboviria separately. Varidnaviria (6 vOTUs) was excluded.

---

## `Fig3.R`

Alpha diversity (mixed models), beta diversity (NMDS, PERMANOVA, PERMDISP), and the assembled Figure 3 panel. Also creates `bubble_data`, which `Fig4.R` and `Fig5.R` both depend on.

Manuscript sections: Figure 3A-F; Results, *The largest observed changes in extracellular virome composition occurred during month 4 in infants*; Methods, *Statistical methods and data visualisation*; Supplementary Figures 4, 5, 6, 7, 8 and the Supplementary Figure 3 pairwise tables.

Inputs
- `PEARL`, `samples_df` (from `Fig1.R`)
- `Supplementary_tables.xlsx`, sheet `S2-Taxonomy` (as `recent_UHGV_ammended_taxonomy`)
- `all_bracken_long_unified.tsv`, selected interactively (not in repo; Supplementary Figure 5 only)

Outputs
- `Fig3_final_revised.pdf` - the assembled six-panel Figure 3: A alpha diversity with model-estimated marginal means, B global NMDS coloured by pair, C infant NMDS by month, D maternal NMDS by month, E infant beta dispersion, F maternal beta dispersion
- `Associated Supplementary stats` - complete infant alpha-diversity statistics: Type III omnibus tests, fixed-effect coefficients, random effects and model information, estimated marginal means, all pairwise month contrasts, and model diagnostics, the equivalent table for mothers
- `Supplementary_Fig3_infant_pairwise_PERMANOVA.tsv` and `Supplementary_Fig3_mother_pairwise_PERMANOVA.tsv` - pairwise PERMANOVA with raw and BH-adjusted p-values
- `genus_stacked_faceted.png` - Supplementary Figure 5, top 50 genera from Bracken
- Supplementary Figures 4, 6, 7 and 8 are generated as plot objects and printed to screen; no scripted output filenames (plots displayed in the R session; export explicitly if needed)
- In-session objects: `otu_long`, `bubble_data`, `recent_UHGV_ammended_taxonomy`, `samples_df_richness`, `samples_df_richness_long`

Key parameters
- Infant alpha models: `Diversity ~ Months + Delivery + (1 | Pair)`; negative-binomial GLMM (`glmmTMB`) for observed richness, LMM (`lmer`) for Shannon. Maternal models drop the delivery term.
- Type III omnibus tests via `car::Anova`; post-hoc via `emmeans` with Tukey adjustment; residual diagnostics via `DHARMa::simulateResiduals`
- Beta diversity: Bray–Curtis and Sørensen distances; `adonis2` with 999 permutations restricted within `Pair` (`permute::how`), `pairwise.adonis2` for exploratory comparisons with BH correction
- Timepoints excluded for low n: infant `W3` and maternal `T1` (2 samples each)

---

## `Fig4.R`

Classifies every vOTU within every mother-infant pair along the sharing and persistence axes, then plots the resulting distributions. Creates `pers_df_all` and `pers_long`, both needed by `Fig5.R`.

Manuscript sections: Figure 4A-C; Results, *Early life is dominated by influx of unique vOTUs*; Methods, *Persistence and sharing of vOTU classification*; Supplementary Figures 9 and 10; Supplementary Table 5.

Inputs
-  `PEARL` phyloseq object (from `Fig1.R`)
- `recent_UHGV_ammended_taxonomy` (sheet `S2-Taxonomy`)

Outputs
- `shared_unique_patterns_combined_circle.pdf` - Figure 4B, counts and proportions of vOTUs per category for each pair
- Figure 4C (unique vOTUs, transient vs persistent, by host) is printed to screen; no scripted export filename (plot displayed in the R session)
- `Stronglyshared_vOTUs_BubblePlot_A4_newtax_data.pdf` - Supplementary Figure 10, bubble plot of strongly shared (persistent in both) vOTUs
- `All_shared_not_strongly_shared_vOTUs_bubble.pdf` - Supplementary Figure 9, the other shared subclasses (switch the `filter()` on `Subclass` as indicated in the comment)
- `Pair_Sharing_Summary.csv` - Supplementary Table 5, per-pair counts and proportions of shared vOTUs
- Printed to console: the Wilcoxon tests quoted in the Results (infant transient vs persistent unique, p = 0.0002348; infant vs mother persistent unique, p = 0.002131) and median/IQR summaries
- In-session objects: `pers_df_all`, `pers_with_months`, `pers_long`
- Figure 4A is a schematic drawn outside R using Inkscape.

Key parameters
- Persistence: a vOTU is persistent in an individual when detected (`Abundance > 0`, i.e. RPKM > 15) in at least `ceiling(n_timepoints / 2)` of that individual's sampled timepoints
- Maternal timepoints `B`, `W1` and `W3` are pooled into a single `Early` timegroup; infant timepoints are not pooled
- Pairs `G` and `M` are excluded (one infant sample each, so persistence is undefined)
- Pairs `I` and `K` are additionally excluded from the infant side of the Figure 4C comparison
- Eight mutually exclusive subclasses are assigned per pair, then collapsed into the `Interpretation` labels used in the figures (Strongly Shared, Transiently Shared, Persistent/Transient Unique to Baby or Mother)

---

## `Fig5.R`

Joins the MetaPop microdiversity output to the persistence classes, tests enrichment of positive selection across subclasses, and tests which viral families and predicted hosts are preferentially shared.

Manuscript sections: Figure 5A-D; Results, *Persistent maternal viruses shared with infants exhibit strong signatures of positive selection* and *Preferential sharing of maternal viruses with infants is associated with specific host and viral families*; Supplementary Figures 11-14; Supplementary Tables 6, 7 and 8.

Inputs
- `global_gene_microdiversity.tsv` (extract from `global_gene_microdiversity.tsv.zip` before running). The file is selected interactively using `file.choose()`
- `pers_df_all` (from `Fig4.R`), `bubble_data` (from `Fig3.R`)
- `recent_UHGV_ammended_taxonomy` (sheet `S2-Taxonomy`), which supplies `Family_Cluster_id`, `Final_Host_Family`, `Final_Host_Genus`, `ICTV_Broad_Host_Domain` and `ViralLifestyle`

Outputs
- Figure 5 panels are built as objects `pA` (5A, odds-ratio matrix of positive selection across subclasses), `pB` (5B, forest plot of family associations with persistence vs transience), `pC` and `pD` (forest plots of hosts and families enriched or depleted for maternal sharing). Per the Methods, panels were combined in Inkscape; no export command is included in the current script; panels were assembled in Inkscape after export outside the script
- `5D_Supplementary_Family_Sharing_Table1.csv` and `5C_Supplementary_Host_Sharing_Table.csv` - Supplementary Table 6; per-family and per-host sharing counts split by maternal-persistent and maternal-transient pool
- `hostfamily_fisher_persistence.csv` - Supplementary Figure 11 underlying statistics; Fisher's tests for host-family enrichment among persistent vs transient vOTUs.
- Supplementary Figure 12 (*Anelloviridae* dynamics and heatmap), Supplementary Figure 13 (viral lifestyle over time, with LMMs) and Supplementary Figure 14 (lifestyle vs persistence) are plotted in-session; no scripted output filenames (plots displayed in the R session; export explicitly if needed)
- Printed to console: SNP summary and the Wilcoxon test on pair-level mean pi between mothers and infants (p = 0.3107)

Key parameters
- Positive selection flag: a gene is positively selected when `pNpS_ratio > 1` or `Inf`; `NA` is treated as not selected. A vOTU carries the flag if at least one of its genes does.
- Contig names are normalised with `fix_contig()` (dots to underscores) to match the MetaPop output
- Pairs excluded: (G) and (M), consistent with `Fig4.R`
- `source` in the microdiversity table is parsed to recover `Pair` (`E\d+`) and `HostType` (infant samples carry the `B` suffix: `^E\d+B_`)
- Enrichment: Fisher's exact tests on 2x2 tables, Benjamini-Hochberg FDR, significance at FDR < 0.05. Infinite odds ratios are retained in the tables and capped in the figures.
- Unique transient vOTUs are excluded from the comparative selection analyses

---

## Dependencies

### Command-line tools

Versions are as recorded in the manuscript or author's notes where available. A source-code link identifies a software repository, but **does not specify the installed version or commit**.

| Tool | Version or source | Tool | Version or source |
|------|-------------------|------|-------------------|
| fastp | 0.23.2 (virome) / 0.20.0 (metagenome) | CheckV | 1.0.1 |
| Kraken2 | 2.1.0 / 2.1.1 | BLAST+ | 2.10.0 |
| MEGAHIT | 1.1.1-2 (virome) / 1.2.9 (MAGs) | minimap2 | 2.8 |
| Phables | 1.3.2 | SAMtools | 1.4.1 |
| geNomad | 1.8.1 | CoverM | 0.7.0 |
| VirSorter2 | 2.2.4 | Pharokka | 1.7.4 |
| VIBRANT | 1.2.1 | prodigal-gv | 2.11.0 |
| DeepVirFinder | 1.0 | vConTACT2 | 0.11.3 |
| QUAST | 5.3.0 | ViPTreeGen | 1.1.3 |
| MetaWRAP | 1.3.2 | iPHoP | 1.3.3 |
| MetaBAT2 | 2.12.1 | PhaTYP (via phabox2) | [PhaBOX repository](https://github.com/KennthShang/PhaBOX)|
| MaxBin2 | 2.2.6 | MetaPop | [MetaPop repository](https://github.com/metaGmetapop/metapop)|
| CONCOCT | 1.0.0 | SeqFu | 1.29.1 |
| CheckM | 1.1.3 | Inkscape | 1.4.4 |
| BWA-MEM | 0.7.17 | SPAdes | 3.13.0 |
| GTDB-Tk | 2.4.0 (GTDB R220) | graphanalyzer|


Databases: GRCh38.p13 and `human_20200311` (host removal), GTDB R220, INPHARED, iPHoP `Aug_2023_pub_rw` plus the custom MAG additions, ICTV VMR 39 and Master Species List MSL41.v1, UHGV and AVrC catalogues.

### R

R v4.3.2. Package versions below were collected from the available R environment on 29 November 2026 and are not necessarily identical to versions used for every original analysis (the manuscript lists ggplot2 v3.5.1 whereas this environment reports v3.5.2).

| Package | Version | Used in |
|---------|---------|---------|
| tidyverse | 2.0.0 | Fig1, Fig3 |
| dplyr | 1.1.4 | all |
| ggplot2 | 3.5.2 | all |
| ggpubr | 0.6.0 | Fig3 |
| vegan | 2.6.8 | Fig3 |
| phyloseq | 1.46.0 | Fig1, Fig2, Fig3 |
| readxl | 1.4.5 | Fig1, Fig3 |
| readr | 2.1.5 | Fig1, Fig3 |
| tibble | 3.3.0 | Fig1, Fig3 |
| tidyr | 1.3.1 | Fig1, Fig3, Fig4, Fig5 |
| purrr | 1.0.4 | Fig3, Fig4, Fig5 |
| stringr | 1.5.1 | Fig1, Fig3, Fig5 |
| forcats | 1.0.0 | Fig1, Fig5 |
| magrittr | 2.0.3 | Fig3 |
| reshape2 | 1.4.4 | Fig3 |
| plyr | 1.8.9 | Fig3 |
| patchwork | 1.3.0 | Fig1, Fig3, Fig4, Fig5 |
| cowplot | 1.1.3 | Fig3 |
| scales | 1.4.0 | Fig1, Fig4 |
| viridis | 0.6.5 | Fig3, Fig4 |
| ggrepel | 0.9.5 | Fig1, Fig3 |
| ggpattern | 1.0.1 | Fig3, Fig4 |
| ggnewscale | 0.5.1 | Fig3 |
| ggthemes | 5.1.0 | Fig3 |
| glmmTMB | 1.1.11 | Fig3 |
| lme4 | 1.1.35.4 | Fig3, Fig5 |
| lmerTest | 3.1.3 | Fig3, Fig5 |
| emmeans | 1.11.1 | Fig3 |
| car | 3.1.2 | Fig3 |
| DHARMa | 0.4.7 | Fig3 |
| permute | 0.9.7 | Fig3 |
| pairwiseAdonis | 0.4.1 | Fig3 |
| broom | 1.0.8 | Fig5 |
| ape | 5.8 | Fig2 |
| phytools | 2.3.0 | Fig2 |

`pairwiseAdonis` is not on CRAN and is installed from GitHub (`pmartinezarbizu/pairwiseAdonis`); `phyloseq` is from Bioconductor.

