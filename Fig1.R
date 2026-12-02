library(ggplot2)
library(dplyr)
library(stringr)
library(readr)
library(phyloseq)
library(tidyverse)
library(phyloseq)
library(patchwork)
library(readxl)
##################################

colData <- read_excel("~/V1_Minor revised_Supplementary_tables_revised.xlsx",sheet = "S1-Metadata")
tax_mat <- read_excel("~/V1_Minor revised_Supplementary_tables_revised.xlsx",sheet = "S2-Taxonomy")#Supplementary table 2S2-Taxonomy
otu_mat <- read_excel("~/V1_Minor revised_Supplementary_tables_revised.xlsx",sheet = "S4-vOTU_Abundance")#Supplementary table 4
# Takes first column and passes to rownames
otu_mat <- otu_mat %>%
  tibble::column_to_rownames("genome_id") 
# Data formatting...
tax_mat <- tax_mat %>% 
  tibble::column_to_rownames("genome_id")
samples_df <- colData %>% 
  tibble::column_to_rownames("Sample")
otu_mat <- as.data.frame(otu_mat)
tax_mat <- as.matrix(tax_mat)
# Producing the  phyloseq object
OTU = phyloseq::otu_table(as.matrix(otu_mat), taxa_are_rows = TRUE)
TAX = tax_table(as.matrix(tax_mat))
samples = sample_data(samples_df)

PEARL1 <- phyloseq(OTU, TAX, samples)
PEARL <-prune_taxa(taxa_sums(PEARL1) > 0, PEARL1)
tax_table_df <- as.data.frame(as.matrix(tax_table(PEARL)))  # Convert to data frame
tax_table(PEARL) <- tax_table(as.matrix(tax_table_df))  # Convert back to matrix

# === Load sequencing stats ===
seq_stats <- read.csv("~/seqfu_stats.csv")

# Order months
time_order <- c("T1", "T2", "T3", "B", "W1", "W3", "M4", "M8", "M12", "M16", "M20", "M24")
seq_stats <- seq_stats %>%
  mutate(
    Month = factor(Month, levels = time_order),
    PairID = factor(PairID),
    SampleType = factor(SampleType, levels = c("Mother", "Baby"))
  )
# Add an identifier to the data so we know which panel we're in
seq_stats <- seq_stats %>%
  mutate(PanelPosition = if_else(SampleType == "Baby", "right", "left"))

# === p1_mother: Reads - Mother only with y-axis ===
p1_mother <- seq_stats %>%
  filter(SampleType == "Mother") %>%
  ggplot(aes(x = Month, y = PairID)) +
  geom_point(aes(size = log10(SeqCount), fill = SampleType), shape = 21, stroke = 0, alpha = 0.7) +
  scale_size_continuous(name = "log10(# Sequences)", range = c(0.5, 4)) +
  scale_fill_manual(values = c("Mother" = "cyan4")) +
  labs(title = "Sequencing Depth", x = "Timepoint", y = "Pair ID") +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    strip.text = element_blank(),
    legend.position = "none"
  )

# === p1_baby: Reads - Baby only WITHOUT y-axis ===
p1_baby <- seq_stats %>%
  filter(SampleType == "Baby") %>%
  ggplot(aes(x = Month, y = PairID)) +
  geom_point(aes(size = log10(SeqCount), fill = SampleType), shape = 21, stroke = 0, alpha = 0.7) +
  scale_size_continuous(name = "log10(# Sequences)", range = c(0.5, 4)) +
  scale_fill_manual(values = c("Baby" = "red1")) +
  labs(title = NULL, x = "Timepoint", y = NULL) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    axis.title.y = element_blank(),
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    strip.text = element_blank(),
    legend.position = "none"
  )

# === p2: Feeding Mode ===
feedingmode <- seq_stats %>%
  filter(SampleType == "Baby", !is.na(Feeding_Label)) %>%
  ggplot(aes(x = Month, y = PairID)) +
  geom_point(aes(color = Feeding_Label), size = 2, alpha = 0.9) +
  scale_color_manual(
    name = "Feeding Mode",
    values = c(
      "Breastfed" = "green",
      "Breastfed + Solids" = "darkgreen",
      "Formula" = "purple",
      "Formula + Solids" = "purple4",
      "Solids only" = "orange",
      "Not Available" = "grey50",
      "Breastfed + Formula" = "orchid",
      "Other" = "black"
    )
  ) +
  facet_wrap(~ "Feeding Mode", ncol = 1) +
  labs(x = "Timepoint", y = NULL, title = NULL) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.title.y = element_blank(),
    strip.text = element_text(size = 12, face = "bold"),
    legend.position = "right"
  )

# === p3: Delivery Mode ===
deliverymode <- seq_stats %>%
  filter(SampleType == "Baby", !is.na(Delivery_mode)) %>%
  mutate(Facet = "Delivery Mode") %>%
  ggplot(aes(x = "Delivery", y = PairID)) +
  geom_point(aes(color = Delivery_mode), size = 1.5, alpha = 0.9) +
  scale_color_manual(
    name = "Delivery Mode",
    values = c(
      "Vaginal delivery" = "dodgerblue",
      "C- Section" = "firebrick",
      "Emergency C- Section" = "goldenrod",
      "Not available" = "grey50"
    )
  ) +
  facet_wrap(~ Facet, ncol = 1) +
  labs(x = NULL, y = NULL, title = NULL) +
  theme_minimal() +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.title.y = element_blank(),
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    strip.text = element_text(size = 12, face = "bold"),
    legend.position = "right"
  )

# === Combine all ===
p1 <- (
  (p1_mother + p1_baby + plot_layout(widths = c(1, 1))) | feedingmode | deliverymode
) + plot_layout(guides = "collect",widths = c(2.5, 1, 0.1))

p1


#####################################################

library(phyloseq)
library(ggplot2)
library(dplyr)
# Define realm color palette
realm_colors <- c("Duplodnaviria" = "#ff1493", "Monodnaviria" = "#9370db", 
                  "Riboviria" = "#00ced1", "Varidnaviria" = "#000080", "Unclassified" = "#00ff00")
# Extract vOTU metadata from tax_table
votu_metadata <- as.data.frame(tax_table(PEARL))
votu_metadata$phatyp_length <- as.numeric(as.character(votu_metadata$genome_length))
# Plot length distribution (histogram)
# Compute mean and median
length_mean <- mean(log10(votu_metadata$phatyp_length), na.rm = TRUE)
length_median <- median(log10(votu_metadata$phatyp_length), na.rm = TRUE)

realm_means <- votu_metadata %>%
  filter(GN_Realm %in% names(realm_colors), !is.na(phatyp_length)) %>%
  mutate(Length = as.numeric(phatyp_length)) %>%
  group_by(GN_Realm) %>%
  summarise_at(vars(Length),
    list(
    log10_mean = ~log10(mean(., na.rm = TRUE)),
    log10_median = ~log10(median(., na.rm = TRUE))
      ))
p2<- ggplot(votu_metadata, aes(x = log10(phatyp_length))) +
  geom_histogram(binwidth = 0.01, fill = "black", color = "black") +
  # Add one vline per realm
  geom_vline(
    data = realm_means,
    aes(xintercept = log10_median, color = GN_Realm),
    linetype = "dashed",
    size = 1
  ) +
  scale_color_manual(values = realm_colors, name = "GN Realm (Median)") +
  xlim(3, 6) +
  labs(
    #title = "vOTU Length Distribution with Realm-wise Medians",
    x = "log10 vOTU Length (bp)",
    y = "vOTU Count"
  ) +
  theme_minimal()+
  theme(
    legend.position = "none",
  )

# Extract realm counts
votu_metadata <- as.data.frame(tax_table(PEARL))
realm_counts <- votu_metadata %>%
  dplyr::filter(!is.na(GN_Realm)) %>%
  dplyr::group_by(GN_Realm) %>%
  dplyr::summarise(Count = dplyr::n()) %>%
  dplyr::ungroup() %>%
  dplyr::mutate(GN_Realm = forcats::fct_reorder(GN_Realm, Count))

# Plot
p3 <- ggplot(realm_counts, aes(x = GN_Realm, y = Count, fill = GN_Realm)) +
  geom_bar(stat = "identity", color = "black") +
  scale_fill_manual(values = realm_colors) +
  labs(
    y = "vOTU count"
  ) +
  theme_minimal() +
  theme(
    legend.position = "none",
    axis.text.x = element_text(angle = 45, hjust = 1)
  )
library(patchwork)
combined_plot <-p1/(p2 | p3) +
  plot_layout(heights = c(2, 1))  # make p1 taller than p2/p3

ggsave("combined_figure1.svg", plot = combined_plot, width = 10, height = 10, dpi = 300)
###########################
library(phyloseq)
library(dplyr)

# Extract tax_table as a data frame
votu_metadata <- as.data.frame(tax_table(PEARL))

# Ensure proper types
votu_metadata$Length <- votu_metadata$genome_length # adjust if different column name

# Filter and compute mean length per realm
votu_metadata <- votu_metadata %>%
  dplyr::mutate(Length = as.numeric(genome_length))

length_summary <- votu_metadata %>%
  dplyr::filter(
    GN_Realm %in% c("Riboviria", "Monodnaviria", "Varidnaviria",
                    "Unclassified", "Duplodnaviria"),
    !is.na(Length)
  ) %>%
  dplyr::group_by(GN_Realm) %>%
  dplyr::summarise(
    mean_length = mean(Length, na.rm = TRUE),
    median_length = median(Length, na.rm = TRUE),
    count = length(Length)
  ) %>%
  dplyr::ungroup()
# A tibble: 5 × 4
#GN_Realm      mean_length median_length count
#<chr>               <dbl>         <dbl> <int>
#1 Duplodnaviria      49575.        36953   2443
#2 Monodnaviria        5363.         5131    641
#3 Riboviria           4179.         2662.   104
#4 Unclassified       13878.        12419    337
#5 Varidnaviria       17128.        16344      6

####################################################
seq_stats %>%
  filter(
    SampleType == "Baby",
    Months %in% c("M4", "M8", "M12", "M16", "M24"),
    SeqCount > 0
  ) %>%
  mutate(
    Months = factor(
      Months,
      levels = c("M4","M8", "M12", "M16", "M24")
    )
  ) %>%
  ggplot(aes(x = SeqCount, colour = Months, fill = Months)) +
  geom_boxplot(alpha = 0.15, linewidth = 1) +
  theme_classic()

library(phyloseq)
library(dplyr)
library(ggplot2)
library(scales)

# Check the exact taxonomy rank names
rank_names(PEARL)


################################################################################
# 2. Aggregate detected vOTUs to viral family
################################################################################

PEARL_family <- tax_glom(
  PEARL,
  taxrank = "Family_Cluster_id",
  NArm = TRUE
)
PEARL_family
ntaxa(PEARL_family)

PEARL_long <- psmelt(PEARL)
colnames(PEARL_long)

##############################################################################
###Calculate Richness every month for baby samples
##############################################################################
family_richness <- PEARL_long %>%
  filter(
    Type == "Baby",
    Abundance > 0
  )%>%
  distinct(Sample, Months, Pair, Family_Cluster_id) %>%
  dplyr::count(
    Sample,
    Months,
    Pair,
    name = "FamilyRichness"
  ) %>%
  dplyr::rename(SampleID = Sample)

#############################################################################
#Add read counts
############################################################################
family_richness <- family_richness %>%
  left_join(
    seq_stats %>%
      dplyr::select(SampleID, SeqCount,Delivery_mode),
    by = "SampleID"
  )

head(family_richness)
family_richness %>%
  dplyr::count(Months)

write.csv(family_richness,"seqcountvs_viral_family_counts.csv")
#############################################################################
#Do correlation
############################################################################
correlation_result <- cor.test(
  family_richness$FamilyRichness,
  family_richness$SeqCount,
  method = "spearman",
  exact = FALSE
)

correlation_result
ggplot(
  family_richness,
  aes(
    x = SeqCount,
    y = FamilyRichness,
    colour = Months,
    shape = Delivery_mode
  )
) +
  geom_point(size = 3, alpha = 0.8) +
  geom_smooth(
    aes(group = 1),
    method = "lm",
    formula = y ~ log10(x),
    se = TRUE,
    colour = "black"
  ) +
  #scale_x_log10(labels = scales::comma) +
  labs(
    x = "Sequence read count",
    y = "Number of viral families detected",
    colour = "Time point"
  ) +
  theme_classic()



###########################

otu_matrix <- as(otu_table(PEARL), "matrix")

# Count the number of non-zero vOTUs in every sample
if (taxa_are_rows(PEARL)) {
  
  number_vOTUs <- colSums(otu_matrix > 0, na.rm = TRUE)
  
} else {
  
  number_vOTUs <- rowSums(otu_matrix > 0, na.rm = TRUE)
}
# Count detected vOTUs in each sample
vOTU_counts <- data.frame(
  SampleID = names(number_vOTUs),
  Number_vOTUs = as.numeric(number_vOTUs)
)

# Add sequence counts
vOTU_counts <- vOTU_counts %>%
  left_join(
    seq_stats %>%
      dplyr::select(SampleID,SeqCount,SampleType,Delivery_mode),
    by = "SampleID"
  )


sum(is.na(vOTU_counts$SeqCount))
nrow(vOTU_counts)

cor.test(
  vOTU_counts$Number_vOTUs,
  vOTU_counts$SeqCount,
  method = "spearman",
  exact = FALSE
)
ggplot(vOTU_counts, aes(x = SeqCount, y = Number_vOTUs,colour = SampleType)) +
  geom_point(size = 2.5, alpha = 0.7) +
  #scale_x_log10(labels = scales::comma) +
  geom_smooth(
    method = "lm",
    formula = y ~ log10(x),
    se = TRUE,
    colour = "black"
  ) +
  labs(
    x = "Sequence count",
    y = "Number of detected vOTUs"
  ) +
  theme_classic()

############################Supplementary Blank data Figures- Abundance threshold determination ######################
cordata<- read.csv(file.choose(), header = TRUE)#raw vOTU abundance data needed that you will get after coverM to reproduce this
correlation_coefficient <- cor(cordata$Blank_1.RPKM, cordata$Blank_2.RPKM)
p <- ggplot(cordata, aes(x = Blank_1.RPKM, y = Blank_2.RPKM)) +
  geom_point(color = "steelblue", size = 3, alpha = 0.7) + # Add points
  geom_smooth(method = "lm", color = "darkred", se = TRUE) + # Add a linear regression line
  labs(
    title = "Correlation Plot",
    x = "Blank 1 RPKM",
    y = "Blank 2 RPKM"
  ) +
  #xlim(c(0, 10)) +  #  for x-axis limits
  #ylim(c(0, 10)) +  #  for y-axis limits
  
  theme_minimal() + # Minimal theme for a clean look
  theme(
    plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
    axis.title.x = element_text(size = 14),
    axis.title.y = element_text(size = 14),
    axis.text = element_text(size = 12)
  ) +
  geom_text_repel(
    aes(label = ifelse(Blank_1.RPKM > 8| Blank_2.RPKM > 8, contig_id, "")),
    hjust = 1.1, vjust = 1.1,
    size = 3,
    color = "black"
  ) +
  geom_text(
    aes(x = Inf, y = Inf, label = paste("R =", format(correlation_coefficient, digits = 3))),
    hjust = 1.1, vjust = 1.5,
    size = 5,
    color = "black"
  )

# Print the plot
print(p)

###
#boxplot(cordata$Blank_1.RPKM, cordata$Blank_2.RPKM)

library(ggplot2)
library(tidyr)

# Assuming cordata is your data frame
# Create a new data frame that contains the data you want to plot
plot_data <- data.frame(
  Blank_1_RPKM = cordata$Blank_1.RPKM,
  Blank_2_RPKM = cordata$Blank_2.RPKM
)

# Reshape the data to long format for ggplot
plot_data_long <- pivot_longer(plot_data, cols = everything(), names_to = "Sample", values_to = "RPKM")

# Create the boxplot using ggplot
ggplot(plot_data_long, aes(x = Sample, y = RPKM)) +
  geom_boxplot() +
  #coord_cartesian(ylim = c(0, 1))+
  scale_y_log10()+
  theme_minimal() +
  labs(title = "Boxplot of RPKM Values", x = "Sample", y = "RPKM Value")+
  geom_hline(yintercept = 15)+
  geom_text(aes(1.5,15,label = "threshold=15", vjust = -0.5))
#############################################################Decontamination#####################
vOTUabundance <- read.csv(file.choose(),sep=",",header=TRUE,stringsAsFactors = FALSE)#raw_coverM_blank_vOTUs.csv- use identifier to pair name## Original identifier → new Pair name to get it integrated with coldata using phyloseq.
pair_map <- c(
  "E002" = "A",
  "E003" = "B",
  "E006" = "C",
  "E009" = "D",
  "E010" = "E",
  "E012" = "F",
  "E013" = "G",
  "E014" = "H",
  "E015" = "I",
  "E021" = "J",
  "E026" = "K",
  "E027" = "L",
  "E028" = "M",
  "E037" = "N",
  "E039" = "O"
)
vOTUtaxonomy <- read.csv(file.choose(),sep="\t",header=TRUE,stringsAsFactors = FALSE)#medium and above_dereplicated_vOTUs_lisy.csv/S2-- this is extensive yaxa information added file
colData <- read.csv(file.choose(),sep=",",header=TRUE,stringsAsFactors = FALSE)#S1_Supplementary table
vOTUabundance <- as.data.frame(vOTUabundance[-1])
#Transform vOTUabundance to 0 if <=15
vOTUabundance <- cbind(vOTUabundance[1],as.data.frame(lapply(vOTUabundance[-1], function(x) suppressWarnings(as.numeric(x)))))
head(vOTUabundance)
vOTUabundance[-1] <-  apply(vOTUabundance[,-1], 2, function(x) ifelse(x <= 15, 0, x))
nrow(vOTUabundance)
vOTUtax <- as.data.frame(cbind(vOTUtaxonomy[1:3],vOTUtaxonomy[8],vOTUtaxonomy[18:25],vOTUtaxonomy[34:46]))
head(vOTUtax)
tax_mat <- vOTUtax
samples_df <- colData

# Takes first column and passes to rownames
otu_mat <- otu_mat %>%
  tibble::column_to_rownames("contig_id") 

# Data formatting...
tax_mat <- tax_mat %>% 
  tibble::column_to_rownames("contig_id")

samples_df <- colData %>% 
  tibble::column_to_rownames("Sample")


otu_mat <- as.data.frame(otu_mat)
tax_mat <- as.matrix(tax_mat)

# Producing the  phyloseq object
OTU = otu_table(otu_mat, taxa_are_rows = TRUE)
TAX = tax_table(tax_mat)
samples = sample_data(samples_df)

# Produce the phyloseq object!
PEARL1 <- phyloseq(OTU, TAX, samples)
PEARL <-prune_taxa(taxa_sums(PEARL1) > 0, PEARL1)
tax_table_df <- as.data.frame(as.matrix(tax_table(PEARL)))  # Convert to data frame
colnames(tax_table_df)
tax_table(PEARL) <- tax_table(as.matrix(tax_table_df))  # Convert back to matrix

# list of vOTUs to remove that has high RPKM- Top5, likely to be contam from the blank distribution results
vOTUs_to_remove <- c("E015B_11591", "E002_42230", "E028B_05407", "E026_11323", "E027B_16480")

# Remove these vOTUs from the PEARL dataset
PEARL <- prune_taxa(!taxa_names(PEARL) %in% vOTUs_to_remove, PEARL)
nrow(tax_table(PEARL))


