global_gene_microdiversity <- read.csv(file.choose(),sep='\t',header =TRUE)

###############Total contigs found was 3529/3531 ; SNPs Found in 2649 ############## 
# 1. List of contigs with at least one SNP
contigs_with_snps <- global_gene_microdiversity %>%
  filter(snps_present == TRUE) %>%
  pull(contig) %>%
  unique()

# 2. List of all contigs
all_contigs <- unique(global_gene_microdiversity$contig)

# 3. Contigs without SNPs = setdiff
contigs_without_snps <- setdiff(all_contigs, contigs_with_snps)

# 4. Summary
snp_summary_fixed <- tibble(
  Category = c("With SNPs", "Without SNPs", "Total"),
  n_contigs = c(length(contigs_with_snps), length(contigs_without_snps), length(all_contigs))
)
print(snp_summary_fixed)
# A tibble: 3 × 2
#Category     n_contigs
#<chr>            <int>
#  1 With SNPs        2728
#2 Without SNPs       801
#3 Total             3529# 2 missing_contigs, which is not in Metapop_data "E002_27789" "E003_30561"
###################################################################################Fig 5A###############
#NOW LETS CHECK HOW THE SELECTION PRESSURE CHANGES ACROSS DIFFERENT VOTU PERSISTENCE SUBCLASSES!
# Building the persistence subclass table with microdiversity table: Remember the microdiversity cutoff_and the persistence_cutoff are two different things(RPKM and coverage based)! 
#The legitimate vOTUs are only marked in the pers_df_all (Abundance>0,which means RPKM >=15), so we will group the vOTUs that are not in pers_df_all as low abundant if seen in microdiversity vOTUs here. 

library(dplyr)
library(stringr)
## Build month table with summarise_at() USING THE BUBBLE_DATA WHICH IS LONG FORMAT OF PEARL PHYLOSEQ OBJECT ------------------------------

bubble_months <- bubble_data %>% #Check Fig3.R
  filter(Abundance > 0) %>%                       # only true detections
  group_by(Pair, OTU, Type) %>% 
  summarise_at(
    vars(Months),
    list(
      Months_present = ~ paste(sort(unique(.)), collapse = ";"),
      n_months       = ~ n_distinct(.)
    )
  ) %>% 
  ungroup()

# Join *twice* — once for Baby months, once for Mother months
pers_with_months <- pers_df_all %>% #Check Fig4.R
  # join for Baby months
  left_join(
    bubble_months %>% filter(Type == "Baby")  %>% 
      select(Pair, OTU, BabyMonths = Months_present,
             Baby_n    = n_months),
    by = c("Pair", "OTU")
  ) %>% 
  # join for Mother months
  left_join(
    bubble_months %>% filter(Type == "Mother") %>% 
      select(Pair, OTU, MotherMonths = Months_present,
             Mother_n    = n_months),
    by = c("Pair", "OTU")
  )

# ──> `pers_with_months`
#     Pair | OTU | … | BabyMonths | Baby_n | MotherMonths | Mother_n
#
# • For subclasses that are “unique-… in Baby”,   `MotherMonths` will be NA
# • For subclasses that are “unique-… in Mother”, `BabyMonths`   will be NA
# • For shared subclasses you will have entries in both columns.

########################
#Testcase
########################
pers_with_months %>% 
  filter(OTU == "E002B_10558",
         Pair == "E003") %>% 
  select(Pair, OTU, Class, Subclass,
         BabyMonths, MotherMonths)
PB <- pers_with_months[pers_with_months$Subclass == "Persistent in Both",]
unique(PB$OTU)#100 which is correct!
#########################################################################################
pers_long <- pers_with_months %>% 
  mutate(contig_fix = str_replace_all(OTU, "\\.", "_")) %>%        # make name format match with the microdiversity contig as I have replaced.with _ while testing the name issue run for metapop
  pivot_longer(                                    # wide → long
    cols   = c(BabyMonths, MotherMonths),
    names_to  = "HostType",
    values_to = "Months"
  ) %>% 
  mutate(
    HostType = if_else(HostType == "BabyMonths", "Baby", "Mother")
  ) %>% 
  filter(!is.na(Months) & Months != "") %>%        # keep only rows that actually occur
  separate_rows(Months, sep = ";")                 # one month per row

################################################################
#################################################################
#######################################################################
## 0 ───  libraries  +  helper functions for categoring the pN/PS across subclass categories##
#######################################################################
library(dplyr)      # summarise_at(), filter(), etc.
library(stringr)    # str_detect(), str_extract()

## A.  unify contig spelling  (dots → underscores)
fix_contig <- function(x) stringr::str_replace_all(x, "\\.", "_")####IMPORTANT FUNCTION USED IN MANY PLACES

## B.  positive-selection flag  (NA → FALSE ;  Inf or >1 → TRUE)
is_pos_select <- function(x){
  ifelse(!is.na(x) & (is.infinite(x) | x > 1), TRUE, FALSE)
}

## C.  which pairs we keep- exclude 13 and 28 as one baby sample cant define persistence
keep_pairs <- setdiff(unique(pers_long$Pair), c("E013", "E028"))

## D.  which subclasses belong to both mother and baby, this needs to added in list of both of them
both_hosts <- c("Persistent in Both",
                "Shared but not Persistent in Either",
                "Persistent in Baby, detected in Mother",
                "Persistent in Mother, detected in Baby")

#######################################################################
##  MICRO-DIVERSITY  (all kept pairs, host derived from source) ##
#######################################################################
micro_all <- global_gene_microdiversity        %>%     # 1 946 344 rows
  filter(str_detect(source, "^E"))              %>%     # drop non-pair lines
  transform(
    Pair       = str_extract(source, "^E[0-9]+"),
    HostType   = ifelse(str_detect(source, "^E[0-9]+B_"),
                        "Baby","Mother"),
    contig_fix = fix_contig(contig),
    pos_select = is_pos_select(pNpS_ratio)
  )                                              %>%
  filter(Pair %in% keep_pairs) # This removed samples that could not be categorised in persistence_df due to one baby sample.                          

#######################################################################
##  CATEGORY MAP from pers_long  (Pair + Host + contig)        ##
#######################################################################
pers_map_raw <- pers_long                       %>%     # already “long”
  transform(contig_fix = fix_contig(OTU))       %>%
  select(Pair, contig_fix, Subclass)            %>%     # one label per vOTU
  distinct()

##  attach HostType
pers_map <- pers_map_raw                        %>%
  ## rows that clearly belong to Baby or Mother
  transform(
    HostType = ifelse(grepl("Baby",   Subclass), "Baby",
                      ifelse(grepl("Mother", Subclass), "Mother", NA))
  )

## duplicate the “both host” subclasses
pers_both_only   <-  pers_map %>% filter(Subclass %in% both_hosts)
pers_both_baby   <-  transform(pers_both_only,   HostType = "Baby")
pers_both_mother <-  transform(pers_both_only,   HostType = "Mother")

## final tidy map  (no NAs in HostType)
pers_map_final <- bind_rows(
  pers_map %>% filter(!Subclass %in% both_hosts),     # already has HostType
  pers_both_baby,
  pers_both_mother
)
#Test tail(pers_map_final[pers_map_final$Pair == "E027" & pers_map_final$contig_fix == "E015_phage_comp_1618_cycle_1_fasta_1" ,])
#######################################################################
##  ─  LEFT-JOIN microdiversity and persistence data ##
#######################################################################
micro_all_cat <- micro_all                                   %>%
  left_join(pers_map_final,
            by = c("Pair","HostType","contig_fix")) %>% 
  filter(!is.na(Subclass))
# ────────────────────────────────────────────────────────────────
# FILTER: Exclude subclasses enriched with singletons (unique-transient in M/B as Unique transient vOTUs are detected limited over time which renders them unsuitable for comparison with persistent or shared categories)
# ────────────────────────────────────────────────────────────────
micro_all_cat_filtered <- micro_all_cat %>%
  filter(!Subclass %in% c("unique-transient in Mother", "unique-transient in Baby"))

# ────────────────────────────────────────────────────────────────
# Collapse to one row per vOTU with selection flag
# ────────────────────────────────────────────────────────────────
contig_flags <- micro_all_cat_filtered %>%
  group_by(Pair, Subclass, contig_fix) %>%
  summarise(vOTU_selected = any(pos_select), .groups = "drop")

# ────────────────────────────────────────────────────────────────
# Summary at Pair × Subclass level
# ────────────────────────────────────────────────────────────────
summary_pair <- contig_flags %>%
  group_by(Pair, Subclass) %>%
  summarise(
    n_vOTUs    = length(vOTU_selected),
    n_selected = sum(vOTU_selected, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(prop_sel = n_selected / n_vOTUs)

# ────────────────────────────────────────────────────────────────
# Aggregate across all pairs
# ────────────────────────────────────────────────────────────────
subclass_totals <- summary_pair %>%
  group_by(Subclass) %>%
  summarise(
    n_total      = sum(n_vOTUs),
    n_selected   = sum(n_selected),
    .groups = "drop"
  ) %>%
  mutate(n_not_selected = n_total - n_selected)

# ────────────────────────────────────────────────────────────────
# Fisher test for all subclass pairs 2×2 tables (selected vs. non-selected vOTUs) 
# ────────────────────────────────────────────────────────────────
subclass_pairs <- combn(unique(subclass_totals$Subclass), 2, simplify = FALSE)

compare_subclasses <- function(class1, class2, df){
  r1 <- df %>% filter(Subclass == class1)
  r2 <- df %>% filter(Subclass == class2)
  
  tbl <- matrix(
    c(r1$n_selected, r1$n_not_selected,
      r2$n_selected, r2$n_not_selected),
    nrow = 2, byrow = TRUE,
    dimnames = list(c(class1, class2), c("Selected","NotSelected"))
  )
  
  ft <- fisher.test(tbl)
  
  data.frame(
    Subclass1 = class1,
    Subclass2 = class2,
    OR        = unname(ft$estimate),
    p_value   = ft$p.value,
    CI_low    = ft$conf.int[1],
    CI_high   = ft$conf.int[2]
  )
}

fisher_results_all <- purrr::map_dfr(subclass_pairs, ~ compare_subclasses(.x[1], .x[2], subclass_totals)) %>%
  mutate(p_adj = p.adjust(p_value, method = "BH"))

# ────────────────────────────────────────────────────────────────
# 6. Heatmap of log2(OR) with significance
# ────────────────────────────────────────────────────────────────
subclass_order <- sort(unique(c(fisher_results_all$Subclass1, fisher_results_all$Subclass2)))

heat_df <- fisher_results_all %>%
  mutate(
    Subclass1 = factor(Subclass1, levels = subclass_order),
    Subclass2 = factor(Subclass2, levels = subclass_order),
    log2_OR   = log2(OR),
    stars     = case_when(
      p_adj <= 0.001 ~ "***",
      p_adj <= 0.01  ~ "**",
      p_adj <= 0.05  ~ "*",
      TRUE           ~ ""
    ),
    label_num = sprintf("%.2f", OR)
  ) %>%
  filter(as.numeric(Subclass1) < as.numeric(Subclass2))

diag_df <- tibble(
  Subclass1 = subclass_order,
  Subclass2 = subclass_order,
  log2_OR   = 0,
  label_num = "1",
  stars     = ""
)

plot_df <- bind_rows(heat_df, diag_df)

pA <- ggplot(plot_df,
             aes(x = Subclass2, y = Subclass1, fill = log2_OR)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = label_num), size = 3) +
  geom_text(aes(label = stars), nudge_y = -0.25, size = 4, fontface = "bold") +
  scale_fill_gradient2(low = "#4575b4", mid = "white", high = "#d73027",
                       midpoint = 0, name = "log₂(OR)") +
  scale_x_discrete(position = "top") +
  scale_y_discrete(limits = rev) +
  coord_fixed() +
  #labs(
  # title = "Positive-selection odds-ratios between vOTU subclasses",
  #subtitle = "Tile = log₂(OR) | value = OR | stars = FDR significance",
  # x = NULL, y = NULL
  #) +
  theme_minimal(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 0),
    axis.text.y = element_text(hjust = 1),
    panel.grid  = element_blank(),
    plot.title  = element_text(face = "bold", hjust = 0.5),
    plot.subtitle = element_text(hjust = 0.5)
  )

############Are Persistent vOTUs more represented from a certain vOTU family than Transient ones, across the dataset as a whole?
library(dplyr)
library(tidyr)
library(purrr)
library(broom)
library(ggplot2)

# --- 0) Define your persistent subclasses exactly (as you do elsewhere)
persistent_levels <- c(
  "Persistent in Both",
  "Persistent in Baby, detected in Mother",
  "Persistent in Mother, detected in Baby",
  "unique-Persistent in Baby",
  "unique-Persistent in Mother"
)

# --- 1) vOTU-level labels (one row per vOTU; no Pair)
votu_labels <- pers_df_all %>%
  group_by(contig_fix) %>%
  summarise(
    PersistenceClass = if (any(Subclass %in% persistent_levels)) "Persistent" else "Transient",
    .groups = "drop"
  )

# --- 2) Viral family annotation 
# From  recent_UHGV_ammended_taxonomy' has columns genome_id, Family
recent_UHGV_ammended_taxonomy<- read.csv(file.choose(),header=TRUE)
votu_family <- recent_UHGV_ammended_taxonomy %>%
  transmute(contig_fix = gsub("\\.", "_", genome_id), Family = Family_Cluster_id) %>%
  distinct(contig_fix, Family) %>%
  filter(!is.na(Family))

# If your Family is in a different object, replace the block above accordingly.

# --- 3) Merge labels + family, one row per vOTU
lab_family <- votu_labels %>%
  inner_join(votu_family, by = "contig_fix")

# ---- A) PERSISTENCE: per-family Fisher’s (family vs all-others) ----
# Build counts per family
fam_counts <- lab_family %>%
  count(Family, PersistenceClass) %>%
  pivot_wider(names_from = PersistenceClass, values_from = n, values_fill = 0)

# Add totals outside the family (for the 2x2 “family vs others” table)
totals <- lab_family %>% count(PersistenceClass) %>% pivot_wider(names_from = PersistenceClass, values_from = n, values_fill = 0)

fam_tests <- fam_counts %>%
  rowwise() %>%
  mutate(
    a = Persistent,
    b = Transient,
    # counts in "all other families"
    c = totals$Persistent - a,
    d = totals$Transient  - b,
    .fisher = list(fisher.test(matrix(c(a,b,c,d), nrow = 2))),
    or  = unname(.fisher$estimate),
    p   = .fisher$p.value
  ) %>%
  ungroup() %>%
  mutate(p_adj = p.adjust(p, method = "BH")) %>%
  arrange(p_adj) %>%
  select(Family, a, b, c, d, or, p, p_adj)

print(fam_tests, n = 30)

# ---- Plot significant families (OR and 95% CI from an exact test via broom::tidy) ----
# Recompute with broom::tidy to pull CI (still very fast, only per-family)
fam_tests_ci <- fam_counts %>%
  rowwise() %>%
  mutate(
    a = Persistent,
    b = Transient,
    c = totals$Persistent - a,
    d = totals$Transient  - b,
    .fisher = list(fisher.test(matrix(c(a,b,c,d), nrow = 2)))
  ) %>%
  ungroup() %>%
  mutate(
    or   = map_dbl(.fisher, ~ unname(.$estimate)),
    p    = map_dbl(.fisher, ~ .$p.value),
    conf = map(.fisher, ~ .$conf.int)
  ) %>%
  mutate(
    conf.low  = map_dbl(conf, 1),
    conf.high = map_dbl(conf, 2),
    p_adj = p.adjust(p, "BH")
  ) %>%
  select(Family, or, conf.low, conf.high, p, p_adj) %>%
  arrange(p)

sig_fam <- fam_tests_ci %>% filter(p < 0.05)

# Make sure fisher_family_persist has OR, CI_low, CI_high, p.value, p_adj
# Filter to p.value < 0.05 for plotting
# Input: fisher_family_persist with columns:
#   Family_Cluster_id, Persistent, Transient

library(dplyr)
library(ggplot2)

# --- Expecting fisher_family_persist with: Family_Cluster_id, Transient, Persistent, odds_ratio, p.value
fam <- sig_fam 

fam <- sig_fam %>%
  mutate(
    sigFDR = p_adj < 0.05   # ensure this is logical TRUE/FALSE
  )

# Remove Inf ORs (caused by 0 counts in one group)
fam <- fam %>%
  filter(is.finite(or), or > 0) %>%
  filter(is.finite(or)) %>%
  filter(!is.infinite(conf.low), !is.infinite(conf.high), conf.low > 0)

# Keep top N by FDR (always keep Microviridae & Anelloviridae)
topN <- 25
fam_keep <- fam %>%
  arrange(p_adj) %>%
  slice_head(n = topN) %>%
  pull(Family)

fam_plot <- fam %>%
  filter(Family %in% fam_keep) %>%
  arrange(or) %>%
  mutate(Family = factor(Family, levels = unique(Family)))

# Panel D plot: raw Fisher OR
pB <- ggplot(fam_plot,
             aes(x = or,
                 y = Family,
                 xmin = conf.low, xmax = conf.high,
                 color = sigFDR)) +
  geom_vline(xintercept = 1, linetype = "dashed",color ="red") +
  geom_pointrange() +
  scale_x_log10() +
  scale_color_manual(values = c(`TRUE` = "red", `FALSE` = "black"),
                     labels = c("FDR < 0.05", "FDR ≥ 0.05"), name = NULL) +
  labs(
    #title = "D | Viral family associations with persistence",
    #subtitle = "Raw Fisher’s OR & 95% CI plotted (Inf values removed); BH-FDR for significance",
    x = "Transient <---- Odds ratio (log scale) ----> Persistent",
    y = NULL
  ) +
  theme_minimal(base_size = 12) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5),
        panel.grid.minor = element_blank(),
        legend.position = "right")


pB

# ---- (Optional) Console table for manuscript/supp ----
family_sig_print <- fam %>%
  filter(p_raw < 0.05) %>%
  transmute(Family_Cluster_id,
            Persistent = a, Transient = b,
            OR_plot = OR, CI_low, CI_high,
            p_raw, p_adj,
            FDR_flag = if_else(p_adj < 0.05, "FDR<0.05", "ns after FDR")) %>%
  arrange(p_adj)

family_sig_print
# write.csv(family_sig_print, "Fig5B_family_significant.csv", row.names = FALSE)

######################################################5C and 5D Sharing ASSOCIATION#############################
####################################################################
################################################################################################
#Maternal vOTUs from both Persistent and Transient pool any enrichment for sharing with infants?
#Let's figure this out from the persdf_all dataset by defining the shared and not shared pool?
####################################################################
################################################################################################
#Maternal Persistent Sharing any enrichment? Ans is yes! Host as well as vOTU families specifically enriched/ depleted for sharing.
################################################################################################

library(dplyr)
library(ggplot2)
## A.  unify contig spelling  (dots → underscores)
fix_contig <- function(x) stringr::str_replace_all(x, "\\.", "_")
pers_df_all$contig_fix <- fix_contig(pers_df_all$OTU) # --- Map vOTUs into two maternal buckets (per Pair): MotherPersistent vs MotherTransient
maternal_map <- pers_df_all %>%
mutate(
    MaternalPersistence = case_when(
      grepl("Persistent in Mother", Subclass, ignore.case = TRUE) |
        grepl("Persistent in Both",  Subclass, ignore.case = TRUE) |
        grepl("unique-Persistent in Mother", Subclass, ignore.case = TRUE) ~ "MotherPersistent",
      
      grepl("unique-transient in Mother", Subclass, ignore.case = TRUE) |
        grepl("Shared but not Persistent in Either", Subclass, ignore.case = TRUE) |
        grepl("Persistent in Baby, detected in Mother", Subclass, ignore.case = TRUE) ~ "MotherTransient",
      
      TRUE ~ NA_character_
    ),
    SharedClass = if_else(grepl("unique", Class, ignore.case = TRUE), "Unique", "Shared")
  ) %>%
  filter(!is.na(MaternalPersistence)) %>%
  # deduplicate at vOTU×Pair
  distinct(Pair, contig_fix, MaternalPersistence, SharedClass)



##################################
#Maternal Persistent: Any Enrichment?
##################################
library(dplyr)
library(purrr)

# Restrict to maternal-persistent only
mp_only <- maternal_map %>%
  filter(MaternalPersistence == "MotherPersistent")

# Join with host genus info
mp_host <- mp_only %>%
  left_join(final_recent_UHGV_taxonomy %>%
              mutate(Host_Genus_final = coalesce(Final_Host_Genus, ICTV_Broad_Host_Domain)),
            by = "contig_fix") %>%
  filter(!is.na(Host_Genus_final))

# Build 2×2 table for each genus: shared vs not-shared (within maternal-persistent)
# global totals across all genera
total_shared    <- sum(mp_host$SharedClass == "Shared")
total_notshared <- sum(mp_host$SharedClass == "Unique")

host_fisher_mp <- mp_host %>%
  count(Host_Genus_final, SharedClass) %>%
  tidyr::pivot_wider(names_from = SharedClass, values_from = n, values_fill = 0) %>%
  rename(Shared = Shared, NotShared = Unique) %>%
  rowwise() %>%
  mutate(
    ft = list(
      fisher.test(matrix(c(Shared,
                           NotShared,
                           total_shared - Shared,
                           total_notshared - NotShared),
                         nrow = 2, byrow = TRUE))
    ),
    OR      = ft$estimate,
    CI_low  = ft$conf.int[1],
    CI_high = ft$conf.int[2],
    p_value = ft$p.value
  ) %>%
  ungroup() %>%
  mutate(p_adj = p.adjust(p_value, method = "BH")) %>%
  arrange(p_adj)
host_fisher_mp %>% filter(p_adj < 0.05)
############################
# Map contigs to viral family
votu_family <- final_recent_UHGV_taxonomy %>%
  transmute(contig_fix = gsub("\\.", "_", contig_fix),
            Family_Cluster_id = Family_Cluster_id) %>%
  filter(!is.na(Family_Cluster_id))

# Join to maternal-persistent pool
mp_family <- mp_only %>%
  left_join(votu_family, by = c("contig_fix"="contig_fix")) %>%
  filter(!is.na(Family_Cluster_id))

# global totals across all genera
total_shared_family    <- sum(mp_family$SharedClass == "Shared")
total_notshared_family <- sum(mp_family$SharedClass == "Unique")

# global totals across all families (maternal-persistent only)
total_shared    <- sum(mp_family$SharedClass == "Shared")
total_notshared <- sum(mp_family$SharedClass == "Unique")

family_fisher_mp <- mp_family %>%
  count(Family_Cluster_id, SharedClass) %>%
  tidyr::pivot_wider(names_from = SharedClass, values_from = n, values_fill = 0) %>%
  rename(Shared = Shared, NotShared = Unique) %>%
  rowwise() %>%
  mutate(
    ft = list(
      fisher.test(matrix(c(Shared,
                           NotShared,
                           total_shared - Shared,
                           total_notshared - NotShared),
                         nrow = 2, byrow = TRUE))
    ),
    OR      = ft$estimate,
    CI_low  = ft$conf.int[1],
    CI_high = ft$conf.int[2],
    p_value = ft$p.value
  ) %>%
  ungroup() %>%
  mutate(p_adj = p.adjust(p_value, method = "BH")) %>%
  arrange(p_adj)

family_fisher_mp %>% filter(p_adj < 0.05)

####################################################################
################################################################################################
#Maternal Transient Sharing any enrichment?
################################################################################################
# 1) Subset maternal–transient and attach host genus
mt_only <- maternal_map %>% filter(MaternalPersistence == "MotherTransient")

mt_host <- mt_only %>%
  left_join(
    final_recent_UHGV_taxonomy %>%
      mutate(Host_Genus_final = coalesce (Final_Host_Genus, ICTV_Broad_Host_Domain)),
    by = "contig_fix"
  ) %>%
  filter(!is.na(Host_Genus_final))

# 2) Global totals (within maternal–transient)
total_shared_mt    <- sum(mt_host$SharedClass == "Shared", na.rm = TRUE)
total_notshared_mt <- sum(mt_host$SharedClass == "Unique", na.rm = TRUE)

# 3) Per-genus Fisher: Shared vs NotShared for that genus vs all other genera
host_fisher_mt <- mt_host %>%
  count(Host_Genus_final, SharedClass) %>%
  pivot_wider(names_from = SharedClass, values_from = n, values_fill = 0) %>%
  rename(Shared = Shared, NotShared = Unique) %>%
  rowwise() %>%
  mutate(
    ft = list(fisher.test(matrix(c(
      Shared,
      NotShared,
      total_shared_mt    - Shared,
      total_notshared_mt - NotShared
    ), nrow = 2, byrow = TRUE))),
    OR      = unname(ft$estimate),
    CI_low  = suppressWarnings(unname(ft$conf.int[1])),
    CI_high = suppressWarnings(unname(ft$conf.int[2])),
    p_value = ft$p.value
  ) %>%
  ungroup() %>%
  mutate(p_adj = p.adjust(p_value, method = "BH")) %>%
  arrange(p_adj)

# 4) Inspect results
host_fisher_mt %>% filter(p_value < 0.05)         # nominal
host_fisher_mt %>% filter(p_adj   < 0.05)         # FDR-significant

print(host_fisher_mt %>% filter(p_adj   < 0.05), n=50)

######
# 1) Map contigs to viral family/cluster (adjust column names if needed)
votu_family <- final_recent_UHGV_taxonomy %>%
  transmute(contig_fix = gsub("\\.", "_", contig_fix),
            Family_Cluster_id = Family_Cluster_id) %>%
  filter(!is.na(Family_Cluster_id))

# 2) Join onto maternal–transient set
mt_family <- mt_only %>%
  left_join(votu_family, by = "contig_fix") %>%
  filter(!is.na(Family_Cluster_id))

# 3) Global totals (within maternal–transient)
total_shared_mt_fam    <- sum(mt_family$SharedClass == "Shared", na.rm = TRUE)
total_notshared_mt_fam <- sum(mt_family$SharedClass == "Unique", na.rm = TRUE)

# 4) Per-family Fisher: Shared vs NotShared for that family vs all other families
family_fisher_mt <- mt_family %>%
  count(Family_Cluster_id, SharedClass) %>%
  pivot_wider(names_from = SharedClass, values_from = n, values_fill = 0) %>%
  rename(Shared = Shared, NotShared = Unique) %>%
  rowwise() %>%
  mutate(
    ft = list(fisher.test(matrix(c(
      Shared,
      NotShared,
      total_shared_mt_fam    - Shared,
      total_notshared_mt_fam - NotShared
    ), nrow = 2, byrow = TRUE))),
    OR      = unname(ft$estimate),
    CI_low  = suppressWarnings(unname(ft$conf.int[1])),
    CI_high = suppressWarnings(unname(ft$conf.int[2])),
    p_value = ft$p.value
  ) %>%
  ungroup() %>%
  mutate(p_adj = p.adjust(p_value, method = "BH")) %>%
  arrange(p_adj)

# 5) Inspect results
family_fisher_mt %>% filter(p_value < 0.05)       # nominal
family_fisher_mt %>% filter(p_adj   < 0.05)       # FDR-significant
##############################################################################################################
library(dplyr)
library(ggplot2)
library(patchwork)
library(forcats)

# ==========================
# Helper to prep a forest df
# ==========================
prep_forest <- function(df_mp, df_mt, term_col, label) {
  bind_rows(
    df_mp %>% mutate(Pool = "Maternal Persistent"),
    df_mt %>% mutate(Pool = "Maternal Transient")
  ) %>%
    filter(p_adj < 0.05) %>%                             # show only FDR-significant
    select(all_of(term_col), OR, CI_low, CI_high, p_adj, Pool) %>%
    rename(term = !!term_col) %>%
    mutate(src = label)
}

# ---- Build data for Panel C (hosts) & Panel D (families) ----
host_sig <- prep_forest(host_fisher_mp, host_fisher_mt, "Host_Genus_final", "Host")
fam_sig  <- prep_forest(family_fisher_mp, family_fisher_mt, "Family_Cluster_id", "Family")

# ---- Cap extreme values (to keep panels readable) ----
cap_val <- 100

cap_df <- function(df, cap_val = 100, floor_val = 0.01) {
  df %>%
    mutate(
      zero_cell = if_else(!is.finite(OR) | OR == 0, TRUE, FALSE),
      OR_plot   = case_when(
        !is.finite(OR) & OR > 1 ~ cap_val,
        OR == 0 ~ floor_val,
        TRUE ~ pmin(OR, cap_val)
      ),
      lo_plot = case_when(
        !is.finite(CI_low) | CI_low <= 0 ~ floor_val,
        TRUE ~ pmin(CI_low, cap_val)
      ),
      hi_plot = case_when(
        !is.finite(CI_high) ~ cap_val,
        TRUE ~ pmin(CI_high, cap_val)
      ),
      is_capped = zero_cell | (OR > cap_val) | (CI_high > cap_val)
    ) %>%
    group_by(term) %>%
    mutate(term_max_or = max(OR_plot, na.rm = TRUE)) %>%
    ungroup() %>%
    mutate(term = fct_reorder(term, term_max_or))
}

host_plot_df <- cap_df(host_sig)
fam_plot_df  <- cap_df(fam_sig)

# ---- Nice x-limits from data (avoid one extreme squeezing all)
x_lo <- max(1e-2,
            quantile(c(host_plot_df$lo_plot, fam_plot_df$lo_plot), 0.02, na.rm = TRUE))
x_hi <- min(cap_val,
            quantile(c(host_plot_df$hi_plot, fam_plot_df$hi_plot), 0.98, na.rm = TRUE))
x_hi <- max(x_hi, 1.5)   # make sure we see the region >1

# ==========================
# Panel C: Hosts forest plot#Fig5C
# ==========================
pC_hosts <- ggplot(host_plot_df, 
                   aes(x = OR_plot, y = term,
                       xmin = lo_plot, xmax = hi_plot,
                       color = Pool, shape = is_capped)) +
  geom_vline(xintercept = 1, linetype = "dashed") +
  geom_pointrange(position = position_dodge(width = 0.6), size = 0.5) +
  scale_x_log10(limits = c(x_lo, x_hi)) +
  scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 17),
                     labels = c("Exact", paste0("Capped at ", cap_val)),
                     name = "CI status") +
  labs(
    #title = "C  | Host genera enriched among maternal vOTUs shared with infants",
    x = "Not shared <---- (odds ratio, log scale) ---->Shared",
    y = "Host genus"
  ) +
  theme_minimal(base_size = 12) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5),
        panel.grid.minor = element_blank(),
        legend.position = "right")+
  scale_shape_manual(
    values = c(`FALSE` = 16, `TRUE` = 17),
    labels = c("Exact/within scale", "Capped or zero-cell"),
    name = "CI/OR status"
  )

# ================================
# Panel D: Families/clusters forest # Fig 5D
# ================================
pD_families <- ggplot(fam_plot_df,
                      aes(x = OR_plot, y = term,
                          xmin = lo_plot, xmax = hi_plot,
                          color = Pool, shape = is_capped)) +
  geom_vline(xintercept = 1, linetype = "dashed") +
  geom_pointrange(position = position_dodge(width = 0.6), size = 0.5) +
  scale_x_log10(limits = c(x_lo, x_hi)) +
  scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 17),
                     labels = c("Exact", paste0("Capped at ", cap_val)),
                     name = "CI status") +
  labs(
    #title = "D  | Viral families/clusters enriched among maternal vOTUs shared with infants",
    x = "Not shared <---- (odds ratio, log scale) ---->Shared",
    y = "Viral family / cluster"
  ) +
  theme_minimal(base_size = 12) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5),
        panel.grid.minor = element_blank(),
        legend.position = "")+
  scale_shape_manual(
    values = c(`FALSE` = 16, `TRUE` = 17),
    labels = c("Exact/within scale", "Capped or zero-cell"),
    name = "CI/OR status"
  )



#############################################################################STATS########################################################
#########################################
#Does the overall microdiversity (π) change between baby and mother
#########################################
## ------------------------------------------------------------------
## 0. Helpers --------------------------------------------------------
## ------------------------------------------------------------------
# 0A.  flag Baby / Mother, add Pair
add_labels <- function(df){
  df %>% transform(
    HostType = ifelse(stringr::str_detect(source, "^E\\d+B_"),
                      "Baby", "Mother"),
    Pair     = stringr::str_extract(source, "E\\d+")
  )
}

# 0B.  OPTIONAL weighted-mean function you can plug into summarise_at
w_mean <- function(x, w) stats::weighted.mean(x, w, na.rm = TRUE)

## ------------------------------------------------------------------
## 1.  Bring in the micro-diversity table ---------------------------
## ------------------------------------------------------------------
micro_all <- global_gene_microdiversity %>%
  add_labels() %>% 
  filter(!Pair %in% c("E013", "E028"))          # drop excluded pairs

## ------------------------------------------------------------------
## 2.  π  gene ➜ contig ➜ sample ➜ pair (all with summarise_at) ----
## ------------------------------------------------------------------

## 2A.  Gene ➜ Contig level
contig_pi <- micro_all %>%
  group_by(source, Pair, HostType, contig) %>% 
  summarise_at(vars(pi),           # the column to collapse
               list(contig_pi = ~mean(., na.rm = TRUE))) %>% 
  ungroup()

##   • If you prefer a weighted mean by gene length, swap the line above for:
##     summarise_at(vars(pi),
##                  list(contig_pi = ~w_mean(., w = gene_len)))

## 2B.  Contig ➜ Sample level
sample_pi <- contig_pi %>% 
  group_by(source, Pair, HostType) %>% 
  summarise_at(vars(contig_pi),
               list(sample_pi = ~mean(., na.rm = TRUE))) %>% 
  ungroup()

## 2C.  Sample ➜ Pair × HostType level
pair_pi <- sample_pi %>% 
  group_by(Pair, HostType) %>% 
  summarise_at(vars(sample_pi),
               list(pair_avg_pi = ~mean(., na.rm = TRUE))) %>% 
  ungroup()

## ------------------------------------------------------------------
## 3.  Quick visual & Wilcoxon test ---------------------------------
## ------------------------------------------------------------------
library(ggplot2)

ggplot(pair_pi,
       aes(x = HostType, y = pair_avg_pi, fill = HostType)) +
  geom_boxplot(width = .55, alpha = .7, outlier.shape = NA) +
  geom_jitter(width = .12, size = 2, shape = 21, colour = "black") +
  scale_fill_manual(values = c(Baby = "#F8766D", Mother = "#00BFC4")) +
  labs(title = "Average π per Pair (contig-level first)",
       x = "Host Type", y = "Mean π of all contigs") +
  theme_minimal(base_size = 13) +
  theme(legend.position = "none")

## Wilcoxon rank-sum on pair-level averages
wilcox.test(pair_avg_pi ~ HostType, data = pair_pi)#W = 64, p-value = 0.3107
###############################################################################
#########################################
#How many vOTUs are positively selected for in each pair of Baby and Mother?(This is not different either!)
##########################################

library(dplyr)
library(ggplot2)
global_gene_microdiversity <- read.csv(file.choose(),sep='\t',header =TRUE)
head(global_gene_microdiversity)
# Step 1: Annotate selection status including Inf as positive selection
gene_positive_selection <- global_gene_microdiversity  %>%
  mutate(
    Pair = str_extract(source, "E\\d+"),
    HostType = case_when(
      str_detect(source, "^E\\d+B_") ~ "Baby",
      TRUE ~ "Mother"
    ),
    is_selected = case_when(
      is.infinite(pNpS_ratio) ~ TRUE,
      pNpS_ratio > 1 ~ TRUE,
      TRUE ~ FALSE
    )
  )

# Step 2: Get all vOTUs per Pair & HostType (denominator)
total_votus <- gene_positive_selection %>%
  select(Pair, HostType, contig) %>%
  distinct() %>%
  group_by(Pair, HostType) %>%
  summarise_at(vars(contig), list(total_vOTUs = ~n_distinct(.))) %>%
  ungroup()

# Step 3: Get positively selected contigs (numerator)
selected_votu_summary <- gene_positive_selection %>%
  filter(is_selected == TRUE) %>%
  select(Pair, HostType, contig) %>%
  distinct() %>%
  group_by(Pair, HostType) %>%
  summarise_at(vars(contig), list(n_selected = ~n_distinct(.))) %>%
  ungroup()

# Step 4: Join and calculate proportions
votu_proportion_summary <- left_join(selected_votu_summary, total_votus,
                                     by = c("Pair", "HostType")) %>%
  mutate(prop_selected = n_selected / total_vOTUs)
print(votu_proportion_summary,n=30)
# Step 5: Plot boxplot
ggplot(votu_proportion_summary, aes(x = HostType, y = prop_selected, fill = HostType)) +
  geom_boxplot(width = 0.6, alpha = 0.8, color = "black") +
  geom_jitter(width = 0.15, size = 2, alpha = 0.7, shape = 21, stroke = 0.2) +
  labs(
    title = "Proportion of Positively Selected vOTUs with atleast one gene pN/pS>1",
    y = "Proportion of vOTUs with atleast one gene pN/pS > 1"
  ) +
  theme_minimal(base_size = 14) +
  scale_fill_manual(values = c("Baby" = "#F8766D", "Mother" = "#00BFC4")) +
  theme(legend.position = "none", plot.title = element_text(hjust = 0.5))

# Step 6: Stats – Wilcoxon test
wilcox.test(prop_selected ~ HostType, data = votu_proportion_summary)#W = 92.5, p-value = 0.4186