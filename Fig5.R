global_gene_microdiversity <- read.csv(file.choose(),sep='\t',header =TRUE)# available in github

###############HELPERS######################################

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
#3 Total             3529# 2 missing_contigs, which is not in Metapop_data "E002_27789" "E003_30561" ~2600bp one is Circoviridae and the other is Inoviridae
###################################################################################Fig 5A###############
#NOW LETS CHECK HOW THE SELECTION PRESSURE CHANGES ACROSS DIFFERENT VOTU PERSISTENCE SUBCLASSES!
# Building the persistence subclass table with microdiversity table: Remember the microdiversity cutoff_and the persistence_cutoff are two different things(RPKM and coverage based)! 
#The legitimate vOTUs are only marked in the pers_df_all (Abundance>0,which means RPKM >=15), so we will group the vOTUs that are not in pers_df_all as low abundant if seen in microdiversity vOTUs here. 

library(dplyr)
library(stringr)
## Build month table with summarise_at() USING THE BUBBLE_DATA WHICH IS LONG FORMAT OF PEARL PHYLOSEQ OBJECT ------------------------------

bubble_months <- bubble_data %>% #Check Fig3.R
  filter(Abundance > 0) %>%                       # only true detections
  group_by(Pair, contig_fix, Type) %>% 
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
      select(Pair, contig_fix, BabyMonths = Months_present,
             Baby_n    = n_months),
    by = c("Pair", "contig_fix")
  ) %>% 
  # join for Mother months
  left_join(
    bubble_months %>% filter(Type == "Mother") %>% 
      select(Pair, contig_fix, MotherMonths = Months_present,
             Mother_n    = n_months),
    by = c("Pair", "contig_fix")
  )

# ──> `pers_with_months`
#     Pair | contig_fix| … | BabyMonths | Baby_n | MotherMonths | Mother_n
#
# For subclasses that are “unique-… in Baby”,   `MotherMonths` will be NA
# For subclasses that are “unique-… in Mother”, `BabyMonths`   will be NA
# For shared subclasses you will have entries in both columns.

########################
#Testcase
########################
pers_with_months %>% 
  filter(contig_fix == "E002B_10558",
         Pair == "B") %>% 
  select(Pair, contig_fix, Class, Subclass,
         BabyMonths, MotherMonths)
PB <- pers_with_months[pers_with_months$Subclass == "Persistent in Both",]
unique(PB$contig_fix)#100 which is correct!
#########################################################################################
pers_long <- pers_with_months %>% 
  mutate(contig_fix = str_replace_all(contig_fix, "\\.", "_")) %>%        # make name format match with the microdiversity contig as I have replaced.with _ while testing the name issue run for metapop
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
keep_pairs <- setdiff(unique(pers_long$Pair), c("G", "M"))

## D.  which subclasses belong to both mother and baby, this needs to added in list of both of them
both_hosts <- c("Persistent in Both",
                "Shared but not Persistent in Either",
                "Persistent in Baby, detected in Mother",
                "Persistent in Mother, detected in Baby")

#######################################################################
##  MICRO-DIVERSITY  (all kept pairs, host derived from source) ##
#######################################################################
library(dplyr)
library(stringr)

# Original identifier → new Pair name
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

# Use the pair names present in the persistence classification
keep_pairs <- unique(pers_df_all$Pair)

micro_all <- global_gene_microdiversity %>%
  dplyr::filter(
    stringr::str_detect(source, "^E[0-9]+")
  ) %>%
  dplyr::mutate(
    # Retain the original identifier for checking
    Pair_original = stringr::str_extract(
      source,
      "^E[0-9]+"
    ),
    
    # Convert E002, E003, etc. to A, B, etc.
    Pair = unname(pair_map[Pair_original]),
    
    HostType = dplyr::if_else(
      stringr::str_detect(source, "^E[0-9]+B_"),
      "Baby",
      "Mother"
    ),
    
    contig_fix = fix_contig(contig),
    
    pos_select = is_pos_select(pNpS_ratio)
  ) %>%
  dplyr::filter(
    !is.na(Pair),
    Pair %in% keep_pairs
  )


#######################################################################
##  CATEGORY MAP from pers_long  (Pair + Host + contig)        ##
#######################################################################
pers_map_raw <- pers_long                       %>%     # already “long”
  transform(contig_fix = fix_contig(contig_fix))       %>%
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
#Test tail(pers_map_final[pers_map_final$Pair == "L" & pers_map_final$contig_fix == "E015_phage_comp_1618_cycle_1_fasta_1" ,])
#######################################################################
##  ─  LEFT-JOIN microdiversity and persistence data ##
#######################################################################
micro_all_cat <- micro_all %>%
  dplyr::left_join(pers_map_final,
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
  dplyr::summarise(vOTU_selected = any(pos_select), .groups = "drop")

# ────────────────────────────────────────────────────────────────
# Summary at Pair × Subclass level
# ────────────────────────────────────────────────────────────────
summary_pair <- contig_flags %>%
  group_by(Pair, Subclass) %>%
  dplyr::summarise(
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
  dplyr::summarise(
    n_total      = sum(n_vOTUs),
    n_selected   = sum(n_selected),
    .groups = "drop"
  ) %>%
  dplyr::mutate(n_not_selected = n_total - n_selected)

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
  geom_text(aes(label = stars), nudge_y = -0.25, size = 6, fontface = "bold") +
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
  theme_minimal(base_size = 14) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 0),
    axis.text.y = element_text(hjust = 1),
    panel.grid  = element_blank(),
    plot.title  = element_text(face = "bold", hjust = 0.5),
    plot.subtitle = element_text(hjust = 0.5)
  )

############ Figure 5B : Are Persistent vOTUs more represented from a certain vOTU family than Transient ones?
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
  mutate(contig_fix = gsub("\\.", "_", contig_fix)) %>%
  group_by(contig_fix,Pair) %>%
  dplyr::summarise(
    PersistenceClass = if (any(Subclass %in% persistent_levels)) "Persistent" else "Transient",
    .groups = "drop"
  )

# --- 2) Viral family annotation 
# For recent_UHGV_ammended_taxonomy' - Use the supplementary table provided

votu_family <- recent_UHGV_ammended_taxonomy %>%
  transmute(contig_fix = gsub("\\.", "_", contig_fix), Family = Family_Cluster_id) %>%
  distinct(contig_fix, Family) %>%
  filter(!is.na(Family))


# --- 3) Merge labels + family, one row per vOTU
lab_family <- votu_labels %>%
  inner_join(votu_family, by = "contig_fix")

# ---- A) PERSISTENCE: per-family Fisher’s (family vs all-others) ----
# Build counts per family
fam_counts <- lab_family %>%
  dplyr::count(Family, PersistenceClass) %>%
  pivot_wider(names_from = PersistenceClass, values_from = n, values_fill = 0)

# Add totals outside the family (for the 2x2 “family vs others” table)
totals <- lab_family %>% dplyr::count(PersistenceClass) %>% pivot_wider(names_from = PersistenceClass, values_from = n, values_fill = 0)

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
    or   = purrr::map_dbl(.fisher, ~ unname(.$estimate)),
    p    = purrr::map_dbl(.fisher, ~ .$p.value),
    conf = purrr::map(.fisher, ~ .$conf.int)
  ) %>%
  mutate(
    conf.low  = purrr::map_dbl(conf, 1),
    conf.high = purrr::map_dbl(conf, 2),
    p_adj = p.adjust(p, "BH")
  ) %>%
  select(Family, or, conf.low, conf.high, p, p_adj) %>%
  arrange(p)

sig_fam <- fam_tests_ci %>% filter(p_adj < 0.05)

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
#fam <- fam %>%
#  filter(is.finite(or), or > 0) %>%
#  filter(is.finite(or)) %>%
# 3 filter(!is.infinite(conf.low), !is.infinite(conf.high), conf.low > 0)

# Keep top N by FDR (always keep Microviridae & Anelloviridae)
topN <- 50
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
  scale_color_manual(values = c(`TRUE` = "black", `FALSE` = "red"),
                     labels = c("FDR < 0.05", "FDR ≥ 0.05"), name = NULL) +
  labs(
    #title = "D | Viral family associations with persistence",
    #subtitle = "Raw Fisher’s OR & 95% CI plotted (Inf values removed); BH-FDR for significance",
    x = "Transient <---- Odds ratio (log scale) ----> Persistent",
    y = NULL
  ) +
  theme_minimal(base_size = 14) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5),
        panel.grid.minor = element_blank(),
        legend.position = "right")


pB

# ---- If required Console table for manuscript/supp ----
family_sig_print <- fam %>%
  filter(p_raw < 0.05) %>%
  transmute(Family_Cluster_id,
            Persistent = a, Transient = b,
            OR_plot = OR, CI_low, CI_high,
            p_raw, p_adj,
            FDR_flag = if_else(p_adj < 0.05, "FDR<0.05", "ns after FDR")) %>%
  arrange(p_adj)

family_sig_print
#write.csv(fam, "Fig5B_family_significant.csv", row.names = FALSE)

###############All 2*2 counts################
fig5B_counts <- fam_tests %>%
  left_join(
    fam_tests_ci %>%
      select(Family, conf.low, conf.high),
    by = "Family"
  ) %>%
  transmute(
    Family,
    Family_Persistent = a,
    Family_Transient = b,
    OtherFamilies_Persistent = c,
    OtherFamilies_Transient = d,
    OR = or,
    CI_low = conf.low,
    CI_high = conf.high,
    p_value = p,
    p_adj_BH = p_adj
  )

write.csv(
  fig5B_counts,
  "Fig5B_complete_2x2_counts.csv",
  row.names = FALSE
)

######################################################5C and 5D Maternal Sharing ASSOCIATION#############################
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
pers_df_all$contig_fix <- fix_contig(pers_df_all$contig_fix) # --- Map vOTUs into two maternal buckets (per Pair): MotherPersistent vs MotherTransient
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
  left_join(
    recent_UHGV_ammended_taxonomy %>%
      mutate(
        Host_Family_final = coalesce(
          na_if(na_if(Final_Host_Family, ""), "NA"),
          na_if(na_if(ICTV_Broad_Host_Domain, ""), "NA")
        )
      ),
    by = "contig_fix"
  ) %>%
  filter(!is.na(Host_Family_final))

# Build 2×2 table for each genus: shared vs not-shared (within maternal-persistent)
# global totals across all genera
total_shared    <- sum(mp_host$SharedClass == "Shared")
total_notshared <- sum(mp_host$SharedClass == "Unique")

host_fisher_mp <- mp_host %>%
  dplyr::count(Host_Family_final, SharedClass) %>%
  tidyr::pivot_wider(names_from = SharedClass, values_from = n, values_fill = 0) %>%
  dplyr::rename(Shared = Shared, NotShared = Unique) %>%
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
votu_family <- recent_UHGV_ammended_taxonomy %>%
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
  dplyr::count(Family_Cluster_id, SharedClass) %>%
  tidyr::pivot_wider(names_from = SharedClass, values_from = n, values_fill = 0) %>%
  dplyr::rename(Shared = Shared, NotShared = Unique) %>%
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
#Maternal Transient Sharing any enrichment?#final_recent_UHGV_taxonomy
################################################################################################
# 1) Subset maternal–transient and attach host genus
mt_only <- maternal_map %>% filter(MaternalPersistence == "MotherTransient")

mt_host <- mt_only %>%
  left_join(
    recent_UHGV_ammended_taxonomy %>%
      mutate(
        Host_Family_final = coalesce(
          na_if(na_if(Final_Host_Family, ""), "NA"),
          na_if(na_if(ICTV_Broad_Host_Domain, ""), "NA")
        )
      ),
    by = "contig_fix"
  ) %>%
  filter(!is.na(Host_Family_final))

# 2) Global totals (within maternal–transient)
total_shared_mt    <- sum(mt_host$SharedClass == "Shared", na.rm = TRUE)
total_notshared_mt <- sum(mt_host$SharedClass == "Unique", na.rm = TRUE)

# 3) Per-genus Fisher: Shared vs NotShared for that genus vs all other genera
host_fisher_mt <- mt_host %>%
  dplyr::count(Host_Family_final, SharedClass) %>%
  pivot_wider(names_from = SharedClass, values_from = n, values_fill = 0) %>%
  dplyr::rename(Shared = Shared, NotShared = Unique) %>%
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
votu_family <- recent_UHGV_ammended_taxonomy %>%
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
  dplyr::count(Family_Cluster_id, SharedClass) %>%
  pivot_wider(names_from = SharedClass, values_from = n, values_fill = 0) %>%
  dplyr::rename(Shared = Shared, NotShared = Unique) %>%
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
    dplyr::rename(term = !!term_col) %>%
    mutate(src = label)
}

# ---- Build data for Panel C (hosts) & Panel D (families) ----
host_sig <- prep_forest(host_fisher_mp, host_fisher_mt, "Host_Family_final", "Host")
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
library(stringr)

host_label <- function(x) {
  sapply(x, function(i) {
    if (str_detect(i, "^(uba660|cag-508|bog-38|cag-465)")) {
      toupper(i)                     # Keep UBA, CAG, BOG uppercase
    } else {
      str_to_sentence(i)             # Sentence case for everything else
    }
  })
}
pC_hosts <- ggplot(host_plot_df,
                   aes(x = OR_plot, y = term,
                       xmin = lo_plot, xmax = hi_plot,
                       color = Pool, shape = is_capped)) +
  geom_vline(xintercept = 1, linetype = "dashed") +
  geom_pointrange(position = position_dodge(width = 0.6), size = 0.5) +
  scale_x_log10(limits = c(x_lo, x_hi)) +
  scale_y_discrete(labels = host_label) +
  scale_shape_manual(
    values = c(`FALSE` = 16, `TRUE` = 17),
    labels = c("Exact/within scale", "Capped or zero-cell"),
    name = "CI/OR status"
  ) +
  labs(
    x = "Not shared <---- (odds ratio, log scale) ----> Shared",
    y = "Host genus"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5),
    panel.grid.minor = element_blank(),
    legend.position = "right",
    axis.text.y = element_text(size = 14)
  )

# ================================
# Panel D: Families/clusters forest # Fig 5D
# ================================

host_label <- function(x) {
  sapply(x, function(i) {
    if (str_detect(i, "^(uba660|cag-508|bog-38|cag-465)")) {
      toupper(i)                     # Keep UBA, CAG, BOG uppercase
    } else {
      str_to_sentence(i)             # Sentence case for everything else
    }
  })
}
pD_families <- ggplot(fam_plot_df,
                      aes(x = OR_plot, y = term,
                          xmin = lo_plot, xmax = hi_plot,
                          color = Pool, shape = is_capped)) +
  geom_vline(xintercept = 1, linetype = "dashed") +
  geom_pointrange(position = position_dodge(width = 0.6), size = 0.5) +
  scale_x_log10(limits = c(x_lo, x_hi)) +
  scale_y_discrete(labels = host_label) +
  scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 17),
                     labels = c("Exact", paste0("Capped at ", cap_val)),
                     name = "CI status") +
  labs(
    #title = "D  | Viral families/clusters enriched among maternal vOTUs shared with infants",
    x = "Not shared <---- (odds ratio, log scale) ---->Shared",
    y = "Viral family / cluster"
  ) +
  theme_minimal(base_size = 14) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5),
        panel.grid.minor = element_blank(),
        legend.position = "") +
  scale_shape_manual(
    values = c(`FALSE` = 16, `TRUE` = 17),
    labels = c("Exact/within scale", "Capped or zero-cell"),
    name = "CI/OR status"
  )
#write.csv(fam_plot_df,"5C.csv",row.names = FALSE) Supplementary table 8
#write.csv(host_plot_df,"5D.csv") Supplementary table 8

##########################################Supplementary table 8###############################
# =========================
# Viral Family summary (Raw data_MaternalSharing_Whole_data)
# =========================

fam_summary_mp <- mp_family %>%
  group_by(Family_Cluster_id) %>%
  dplyr::summarise(
    Pool = "Maternal Persistent",
    
    Total_vOTUs = n(),
    Shared_vOTUs = sum(SharedClass == "Shared"),
    NotShared_vOTUs = sum(SharedClass == "Unique"),
    PercentShared = (Shared_vOTUs / Total_vOTUs) * 100,
    
    n_mother_pairs = n_distinct(Pair),
    n_shared_pairs = n_distinct(Pair[SharedClass == "Shared"]),
    
    .groups = "drop"
  )

fam_summary_mt <- mt_family %>%
  group_by(Family_Cluster_id) %>%
  dplyr::summarise(
    Pool = "Maternal Transient",
    
    Total_vOTUs = n(),
    Shared_vOTUs = sum(SharedClass == "Shared"),
    NotShared_vOTUs = sum(SharedClass == "Unique"),
    PercentShared = (Shared_vOTUs / Total_vOTUs) * 100,
    
    n_mother_pairs = n_distinct(Pair),
    n_shared_pairs = n_distinct(Pair[SharedClass == "Shared"]),
    
    .groups = "drop"
  )

family_summary_final <- bind_rows(fam_summary_mp, fam_summary_mt) %>%
  arrange(Family_Cluster_id, Pool)

write.csv(family_summary_final,
          "5D_Supplementary_Family_Sharing_Table1.csv",
          row.names = FALSE)

# =========================
# Host Family summary table (final)
# =========================

# Maternal Persistent
host_summary_mp <- mp_host %>%
  group_by(Final_Host_Family) %>%
  dplyr::summarise(
    Pool = "Maternal Persistent",
    
    Total_vOTUs = n(),
    Shared_vOTUs = sum(SharedClass == "Shared"),
    NotShared_vOTUs = sum(SharedClass == "Unique"),
    PercentShared = round((Shared_vOTUs / Total_vOTUs) * 100, 2),
    
    n_mother_pairs = n_distinct(Pair),
    n_shared_pairs = n_distinct(Pair[SharedClass == "Shared"]),
    
    .groups = "drop"
  )

# Maternal Transient
host_summary_mt <- mt_host %>%
  group_by(Final_Host_Family) %>%
  dplyr::summarise(
    Pool = "Maternal Transient",
    
    Total_vOTUs = n(),
    Shared_vOTUs = sum(SharedClass == "Shared"),
    NotShared_vOTUs = sum(SharedClass == "Unique"),
    PercentShared = round((Shared_vOTUs / Total_vOTUs) * 100, 2),
    
    n_mother_pairs = n_distinct(Pair),
    n_shared_pairs = n_distinct(Pair[SharedClass == "Shared"]),
    
    .groups = "drop"
  )

# Combine
host_summary_final <- bind_rows(host_summary_mp, host_summary_mt) %>%
  arrange(Final_Host_Family, Pool)

# Write CSV
write.csv(host_summary_final,
          "5C_Supplementary_Host_Sharing_Table.csv",
          row.names = FALSE)


############################SUPPLEMENTARY 11#################################################
##########Are there any enrichment of  hosts of Persistent vOTUs than Transient ones, across the dataset as a whole?
library(dplyr)
library(tidyr)
library(purrr)
library(ggplot2)
library(stringr)
library(forcats)

# ---------------------------------------------------
# To make sure persistence is available per Pair×vOTU
# ---------------------------------------------------
# If PersistenceClass already exists in pers_df_all, keep this simpler block:
pers_table <- pers_df_all %>%
  mutate(
    PersistenceClass = case_when(
      Subclass %in% c(
        "Persistent in Both",
        "Persistent in Baby, detected in Mother",
        "Persistent in Mother, detected in Baby",
        "unique-persistent in Baby",
        "unique-persistent in Mother"
      ) ~ "Persistent",
      TRUE ~ "Transient"
    )
  ) %>%
  distinct(Pair, contig_fix, PersistenceClass)

# ---------------------------------------------------
# Attach final host family
# ---------------------------------------------------
hostfam_table <- recent_UHGV_ammended_taxonomy %>%
  select(contig_fix, Final_Host_Family, Host_Source) %>%
  distinct()

pers_hostfam <- pers_table %>%
  left_join(hostfam_table, by = "contig_fix") %>%
  filter(!is.na(Final_Host_Family))

# ---------------------------------------------------
# Count Persistent vs Transient per host family
# ---------------------------------------------------
hostfam_counts <- pers_hostfam %>%
  dplyr::count(Final_Host_Family, PersistenceClass) %>%
  pivot_wider(
    names_from = PersistenceClass,
    values_from = n,
    values_fill = list(n = 0)
  )

# total counts across all host families
total_persistent <- sum(hostfam_counts$Persistent, na.rm = TRUE)
total_transient  <- sum(hostfam_counts$Transient, na.rm = TRUE)

# ---------------------------------------------------
# Fisher’s exact test for each host family
# ---------------------------------------------------
hostfam_fisher <- hostfam_counts %>%
  rowwise() %>%
  mutate(
    ft = list(
      fisher.test(
        matrix(
          c(
            Persistent,
            Transient,
            total_persistent - Persistent,
            total_transient  - Transient
          ),
          nrow = 2,
          byrow = TRUE
        )
      )
    ),
    OR      = unname(ft$estimate),
    CI_low  = unname(ft$conf.int[1]),
    CI_high = unname(ft$conf.int[2]),
    p_value = ft$p.value
  ) %>%
  ungroup() %>%
  mutate(
    p_adj = p.adjust(p_value, method = "BH")
  ) %>%
  arrange(p_adj)

hostfam_fisher

# FDR-significant only
hostfam_fisher_sig <- hostfam_fisher %>%
  filter(p_adj < 0.05)

print(hostfam_fisher_sig, n = 100)

# ---------------------------------------------------
# Prepare for plotting
# ---------------------------------------------------
plot_df <- hostfam_fisher %>%
  filter(p_adj < 0.05) %>%
  mutate(
    direction = case_when(
      is.infinite(OR) ~ "Persistent-enriched",
      OR > 1          ~ "Persistent-enriched",
      OR < 1          ~ "Transient-enriched",
      TRUE            ~ "Neutral"
    )
  )

# cap extreme values for plotting
cap_hi  <- 100
cap_lo  <- 0.01

plot_df <- plot_df %>%
  mutate(
    OR_plot = case_when(
      is.infinite(OR) ~ cap_hi,
      OR == 0         ~ cap_lo,
      TRUE            ~ OR
    ),
    CI_low_plot = case_when(
      is.infinite(CI_low) | CI_low <= 0 ~ cap_lo,
      TRUE                              ~ CI_low
    ),
    CI_high_plot = case_when(
      is.infinite(CI_high) ~ cap_hi,
      TRUE                 ~ pmin(CI_high, cap_hi)
    ),
    capped = case_when(
      is.infinite(OR) | OR == 0 | is.infinite(CI_high) | CI_low <= 0 ~ TRUE,
      TRUE ~ FALSE
    )
  )

# order by OR
plot_df <- plot_df %>%
  mutate(
    Final_Host_Family = fct_reorder(Final_Host_Family, OR_plot)
  )

# ---------------------------------------------------
# Forest plot
# ---------------------------------------------------
p_hostfam <- ggplot(
  plot_df,
  aes(
    x = OR_plot,
    y = Final_Host_Family,
    xmin = CI_low_plot,
    xmax = CI_high_plot,
    color = direction,
    shape = capped
  )
) +
  geom_vline(xintercept = 1, linetype = "dashed") +
  geom_pointrange(size = 0.5) +
  scale_x_log10(
    limits = c(cap_lo, cap_hi),
    breaks = c(0.01, 0.1, 1, 10, 100)
  ) +
  scale_color_manual(
    values = c(
      "Persistent-enriched" = "black",
      "Transient-enriched"  = "black",
      "Neutral"             = "grey80"
    )
  ) +
  scale_shape_manual(
    values = c(`TRUE` = 17, `FALSE` = 16),
    labels = c(`FALSE` = "Exact", `TRUE` = "Capped/zero-cell"),
    name = "OR/CI status"
  ) +
  labs(
    title = "Host-family enrichment in Persistent vs Transient vOTUs",
    subtitle = "Fisher’s exact test with BH-FDR correction (FDR < 0.05 shown)",
    x = "Odds ratio (Transient<------OR log scale -------> Persistent)",
    y = "Host family",
    color = "Direction"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5),
    panel.grid.minor = element_blank(),
    legend.position = "top"
  )

p_hostfam

p_hostfam +
  geom_text(
    aes(label = paste0("FDR=", signif(p_adj, 2))),
    hjust = -0.1,
    size = 3,
    color = "black"
  )

write.csv(hostfam_fisher, "hostfamily_fisher_persistence.csv", row.names = FALSE)

#ggsave(
# "hostfamily_fisher_forestplot.pdf",
#p_hostfam,
# width = 8,
# height = 10
#)
#############################################################################STATS########################################################
#########################################
#Does the overall microdiversity (π) change between baby and mother
#########################################
## ------------------------------------------------------------------
## Helpers --------------------------------------------------------
## ------------------------------------------------------------------
# flag Baby / Mother, add Pair
add_labels <- function(df){
  df %>% transform(
    HostType = ifelse(stringr::str_detect(source, "^E\\d+B_"),
                      "Baby", "Mother"),
    Pair     = stringr::str_extract(source, "E\\d+")
  )
}

#  OPTIONAL weighted-mean function you can plug into summarise_at
w_mean <- function(x, w) stats::weighted.mean(x, w, na.rm = TRUE)

## ------------------------------------------------------------------
## Append in the micro-diversity table ---------------------------
## ------------------------------------------------------------------
#micro_all <- global_gene_microdiversity %>%
  #add_labels() %>% 
  #filter(!Pair %in% c("G", "M"))          # drop excluded pairs

## ------------------------------------------------------------------
##  π  gene ➜ contig ➜ sample ➜ pair (all with summarise_at) ----
## ------------------------------------------------------------------

## Gene ➜ Contig level
contig_pi <- micro_all %>%
  group_by(source, Pair, HostType, contig) %>% 
  summarise_at(vars(pi),           # the column to collapse
               list(contig_pi = ~mean(., na.rm = TRUE))) %>% 
  ungroup()

## For a weighted mean by gene length, swap the line with:
##     summarise_at(vars(pi),
##                  list(contig_pi = ~w_mean(., w = gene_len)))

## Contig ➜ Sample level
sample_pi <- contig_pi %>% 
  group_by(source, Pair, HostType) %>% 
  summarise_at(vars(contig_pi),
               list(sample_pi = ~mean(., na.rm = TRUE))) %>% 
  ungroup()

## Sample ➜ Pair × HostType level
pair_pi <- sample_pi %>% 
  group_by(Pair, HostType) %>% 
  summarise_at(vars(sample_pi),
               list(pair_avg_pi = ~mean(., na.rm = TRUE))) %>% 
  ungroup()

## ------------------------------------------------------------------
## Quick visual & Wilcoxon test ---------------------------------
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
# Annotate selection status including Inf as positive selection
gene_positive_selection <- global_gene_microdiversity  %>%
  mutate(
    Pair = str_extract(source, "E\\d+"),
    HostType = case_when(
      str_detect(source, "^E\\d+B_") ~ "Baby",
      TRUE ~ "Mother"
    ),
    is_selected = case_when(
      is.infinite(pNpS_ratio) ~ TRUE, # This is because Inf here mean they are divided by 0 which happens only when no synonymous substitution found
      pNpS_ratio > 1 ~ TRUE,
      TRUE ~ FALSE
    )
  )

# Get all vOTUs per Pair & HostType (denominator)
total_votus <- gene_positive_selection %>%
  select(Pair, HostType, contig) %>%
  distinct() %>%
  group_by(Pair, HostType) %>%
  summarise_at(vars(contig), list(total_vOTUs = ~n_distinct(.))) %>%
  ungroup()

# Get positively selected contigs (numerator)
selected_votu_summary <- gene_positive_selection %>%
  filter(is_selected == TRUE) %>%
  select(Pair, HostType, contig) %>%
  distinct() %>%
  group_by(Pair, HostType) %>%
  summarise_at(vars(contig), list(n_selected = ~n_distinct(.))) %>%
  ungroup()

# Join and calculate proportions
votu_proportion_summary <- left_join(selected_votu_summary, total_votus,
                                     by = c("Pair", "HostType")) %>%
  mutate(prop_selected = n_selected / total_vOTUs)
print(votu_proportion_summary,n=30)
# Plot boxplot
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

# Stats – Wilcoxon test
wilcox.test(prop_selected ~ HostType, data = votu_proportion_summary)#W = 92.5, p-value = 0.4186
#####################Supplementary Figure 12############################################################################
##########Anelloviridae_dynamics#######################
library(dplyr)
library(ggplot2)

# Ensure month order
month_order <- c("W3", "M4", "M8", "M12", "M16", "M20", "M24")
#month_order <- c("T1","T2","T3","B","W1","W3","M4")
# Subset to Anelloviridae vOTUs
anello_data <- bubble_data %>%
  filter(Abundance > 0) %>%
  left_join(recent_UHGV_ammended_taxonomy[, c("genome_id", "Family_Cluster_id")], by = c("OTU" = "genome_id")) %>%
  filter(Family_Cluster_id == "Anelloviridae", Type == "Baby") %>%
  select(Pair, Months,OTU,Type) %>%
  distinct()

# For each baby, track first appearance of each OTU
anello_first <- anello_data %>%
  group_by(Pair, OTU) %>%
  dplyr::summarise(first_month = Months[which.min(match(Months, month_order))], .groups = "drop")

# Count cumulative OTUs over months
anello_cumulative <- anello_first %>%
  group_by(Pair, first_month) %>%
  dplyr::summarise(new_OTUs = n(), .groups = "drop") %>%
  mutate(first_month = factor(first_month, levels = month_order)) %>%
  arrange(Pair, first_month) %>%
  group_by(Pair) %>%
  mutate(cumulative_OTUs = cumsum(new_OTUs)) %>%
  ungroup()

# Plot cumulative accumulation curves
ggplot(anello_cumulative, aes(x = first_month, y = cumulative_OTUs, group = Pair, color = Pair)) +
  geom_line(size = 1) +
  geom_point(size = 2) +
  scale_x_discrete(limits = month_order, drop = FALSE) +
  labs(
    title = "Cumulative Accumulation of Anelloviridae vOTUs in Infants",
    x = "Month",
    y = "Cumulative Anelloviridae vOTUs"
  ) +
  theme_minimal(base_size = 14) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "right"
  )
##########Anello heatmap
library(dplyr)
library(tidyr)
library(ggplot2)
library(stringr)

# -----------------------------
#  Month order
# -----------------------------
month_order <- c("W3","M4","M8","M12","M16","M20","M24")

# -----------------------------
# Baby + Anelloviridae: presence table (Pair, OTU, Months)
#    Assumes:
#      - bubble_data: OTU, Months, Pair, Type, Abundance
#      - tax_data: vOTU, Family_Cluster_id
# -----------------------------
anello_baby <- bubble_data %>%
  filter(Abundance > 0, Type == "Baby") %>%
  left_join(tax_data %>% select(genome_id, Family_Cluster_id),
            by = c("OTU" = "genome_id")) %>%
  filter(Family_Cluster_id == "Anelloviridae",
         !is.na(OTU), !is.na(Pair), !is.na(Months)) %>%
  mutate(Months = factor(trimws(Months), levels = month_order)) %>%
  select(Pair, OTU, Months) %>%
  distinct()

# Presence flag per (Pair, OTU, Months)
pres_df <- anello_baby %>%
  mutate(present = 1L) %>%
  distinct(Pair, OTU, Months, present)

# -----------------------------
#Complete grid of Pair × OTU × Month
# -----------------------------
grid_df <- pres_df %>%
  distinct(Pair, OTU) %>%
  tidyr::expand(Pair, OTU, Month = month_order)

# -----------------------------
# First detection index per (Pair, OTU)
# -----------------------------
first_hits <- pres_df %>%
  mutate(month_idx = as.numeric(Months)) %>%
  group_by(Pair, OTU) %>%
  dplyr::summarise(first_idx = min(month_idx), .groups = "drop")   # first observed month index

# -----------------------------
# Build heatmap DF with Value: 0=absent, 1=first, 2=sustained
# -----------------------------
heatmap_df <- grid_df %>%
  left_join(pres_df %>% dplyr::rename(Month = Months), by = c("Pair","OTU","Month")) %>%
  left_join(first_hits, by = c("Pair","OTU")) %>%
  mutate(
    present   = ifelse(is.na(present), 0L, present),
    month_idx = match(Month, month_order),
    Value = dplyr::case_when(
      present == 1L & !is.na(first_idx) & month_idx == first_idx ~ 1L, # first
      present == 1L & !is.na(first_idx) & month_idx  > first_idx ~ 2L, # sustained
      TRUE ~ 0L
    ),
    Month = factor(Month, levels = month_order)
  )

# -----------------------------
# Order OTUs within each Pair by first_idx (NA -> Inf goes last)
# -----------------------------
heatmap_df <- heatmap_df %>%
  group_by(Pair) %>%
  mutate(
    .ord_first = ifelse(is.na(first_idx), Inf, first_idx),
    # tie-breaker: earliest month seen at all in this Pair (stabilises ordering)
    .ord_tie   = ifelse(any(present == 1L),
                        min(month_idx[present == 1L]),
                        Inf),
    OTU = factor(OTU, levels = unique(OTU[order(.ord_first, .ord_tie, month_idx, na.last = TRUE)]))
  ) %>%
  ungroup() %>%
  select(-.ord_first, -.ord_tie)

# (Optional) quick sanity check
print(unique(heatmap_df$Value))  # expect c(0,1,2) in some order

library(dplyr)
library(ggplot2)

# Keep only OTUs that appear at least once within each Pair
relevant <- heatmap_df %>%
  group_by(Pair, OTU) %>%
  dplyr::summarise(any_present = any(Value > 0), .groups = "drop") %>%
  filter(any_present)

heatmap_relevant <- heatmap_df %>%
  semi_join(relevant, by = c("Pair","OTU"))

# Compute first_idx per Pair–OTU (for ordering). If no 'first' tile, push to bottom.
first_hits <- heatmap_relevant %>%
  group_by(Pair, OTU) %>%
  dplyr::summarise(first_idx = ifelse(any(Value == 1L),
                               min(month_idx[Value == 1L]),
                               Inf),
            .groups = "drop")

heatmap_relevant <- heatmap_relevant %>%
  left_join(first_hits, by = c("Pair","OTU","first_idx")) %>%
  group_by(Pair) %>%
  mutate(
    OTU = factor(
      OTU,
      levels = unique(OTU[order(first_idx, month_idx, na.last = TRUE)])
    )
  ) %>%
  ungroup()

# Plot — each Pair gets only its relevant OTUs (no all-zero rows)
ggplot(heatmap_relevant, aes(x = Month, y = OTU, fill = factor(Value))) +
  geom_tile(color = "grey85", width = 0.95, height = 0.95) +
  scale_fill_manual(
    values = c(`0`="white", `1`="black", `2`="grey60"),
    labels = c("Absent","First","Sustained"),
    name = NULL
  ) +
  facet_wrap(~ Pair, ncol = 4, scales = "free_y") +
  scale_x_discrete(drop = FALSE) +
  labs(
    title = "Anelloviridae vOTUs per Infant: First Detection (black) and Sustained Presence (grey)",
    x = "Month", y = "vOTU"
  ) +
  theme_minimal(base_size = 14) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1),
    axis.text.y = element_blank(),    # Remove OTU labels
    legend.position = "top",
    strip.text = element_text(face = "bold")
  )


#################vOTU_Lifestylecode-- Supplementary Figure 13############################################################
#########
lifestyle_by_sample <- bubble_data %>%
  filter(Abundance > 0) %>%
  left_join(
    recent_UHGV_ammended_taxonomy[, c("contig_fix", "ViralLifestyle","Family_Cluster_id")], 
    by = c("OTU"="contig_fix")
  ) %>%
  left_join(
    samples_df[, c("sample_id","Pair", "Months", "Type")],
    by = c("Pair", "Months", "Type")
  ) %>%
  filter(!is.na(ViralLifestyle))

# Summarize per Month, Type (Baby/Mother), and Lifestyle
lifestyle_summary <- lifestyle_by_sample %>%
  group_by(sample_id,Months, Type, ViralLifestyle) %>%
  summarise_at(vars(OTU), ~n_distinct(.)) %>%
  rename_at(vars(OTU), ~"Count") %>%
  ungroup()

library(ggplot2)
library(dplyr)


# Order months 
month_order <- c("T1", "T2", "T3", "B", "W1", "W3", 
                 "M4", "M8", "M12", "M16", "M20", "M24")
lifestyle_summary$Months <- factor(lifestyle_summary$Months, levels = month_order)

abund <- bubble_data %>%
  filter(Abundance > 0) %>%
  left_join(votu_lifestyle_clean[, c("contig_fix", "ViralLifestyle", "Family_Cluster_id")], by = c("OTU"="contig_fix")) %>%
  filter(
    !is.na(ViralLifestyle),
    GN_Realm == "Duplodnaviria" | 
      Family_Cluster_id %in% c("Inoviridae", "Microviridae")
  ) %>%
  left_join(samples_df[, c("Pair", "Months", "Type", "sample_id")], 
            by = c("Pair", "Months", "Type")) %>%
  mutate(
    SampleID = paste0(Pair, ifelse(Type == "Baby", "B", ""), "_", Months)
  )

abund_summary <- abund %>%
  group_by(SampleID, Months, Type, ViralLifestyle) %>%
  summarise_at(vars(Abundance), sum) %>%
  rename_at(vars(Abundance), ~ "TotalAbundance") %>%#Abundance of virulent/temerate/unsure
  ungroup()

# Total per sample
sample_totals <- abund_summary %>%
  group_by(SampleID) %>%
  summarise_at(vars(TotalAbundance), sum) %>%
  rename_at(vars(TotalAbundance), ~ "SampleTotal") # Total abundance in each sample

# Relative abundance per lifestyle
abund_normalized <- abund_summary %>%
  left_join(sample_totals, by = "SampleID") %>%
  mutate(RelativeAbundance = TotalAbundance / SampleTotal) # Category abundance /total abundance

abund_normalized$Months <- factor(abund_normalized$Months, levels = month_order)
abund_normalized$Type = factor(abund_normalized$Type, levels = c("Mother", "Baby"))

library(ggplot2)
ggplot(abund_normalized, aes(x = Months, y = RelativeAbundance, fill = ViralLifestyle)) +
  geom_boxplot(outlier.shape = NA, position = position_dodge(width = 0.8)) +
  geom_jitter(aes(color = ViralLifestyle), size = 1, alpha = 0.5, position = position_dodge(width = 0.8)) +
  facet_wrap(~Type, nrow = 1, scales = "free") +
  scale_fill_brewer(palette = "Set2") +
  scale_color_brewer(palette = "Set2") +
  theme_minimal(base_size = 14) +
  labs(
    title = "Relative Abundance of vOTU Lifestyles (Duplodnaviria, Microviridae, Inoviridae)",
    x = "Month",
    y = "Relative Abundance",
    fill = "Lifestyle",
    color = "Lifestyle"
  ) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

####################

library(dplyr)

# Filter only Temperate and Virulent
temp_vir <- abund_normalized %>%
  filter(ViralLifestyle %in% c("Temperate", "Virulent","Unsure"))

# Wilcoxon test: compare Baby vs Mother for each lifestyle
temp_vir_stats <- temp_vir %>%
  group_by(ViralLifestyle) %>%
  summarise_at(
    vars(RelativeAbundance),
    list(
      p_value = ~ wilcox.test(. ~ Type)$p.value #wilcox.test(RelativeAbundance ~ Type)
    )
  ) %>%
  rename_at(vars(p_value), ~ "p_value") %>%
  mutate(adj_p = p.adjust(p_value, method = "fdr"))

# View the results
print(temp_vir_stats)
#1 Temperate      0.00217    0.00325  
#2 Unsure         0.00000693 0.0000208
#3 Virulent       0.778      0.778  
ggplot(
  abund_normalized %>% filter(ViralLifestyle %in% c("Virulent")),
  aes(x = Type, y = RelativeAbundance, fill = Type)
) +
  geom_boxplot(outlier.shape = "circle") +
  geom_jitter(width = 0.2, alpha = 0.5) +
  labs(title = "Relative Abundance of Virulent Duplodnaviria,Microviridae,Inoviridae",
       y = "Relative Abundance", x = "") +
  theme_minimal()+
  scale_fill_manual(values = c("Baby" = "red1", "Mother" = "cyan4")) 

ggplot(
  abund_normalized %>% filter(ViralLifestyle %in% c("Temperate")),
  aes(x = Type, y = RelativeAbundance, fill = Type)
) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.2, alpha = 0.5) +
  labs(title = "Relative Abundance of temperate Duplodnaviria,Microviridae,Inoviridae",
       y = "Relative Abundance", x = "") +
  theme_minimal()+
  scale_fill_manual(values = c("Baby" = "red1", "Mother" = "cyan4")) 

ggplot(
  abund_normalized %>% filter(ViralLifestyle %in% c("Unsure")),
  aes(x = Type, y = RelativeAbundance, fill = Type)
) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.2, alpha = 0.5) +
  labs(title = "Relative Abundance of unsure Duplodnaviria,Microviridae,Inoviridae",
       y = "Relative Abundance", x = "") +
  theme_minimal()+
  scale_fill_manual(values = c("Baby" = "red1", "Mother" = "cyan4"))

###########################
##############LMM for this longitudianal data- Viral Life Style ###########

library(dplyr)
library(stringr)

abund_normalized <- abund_normalized %>%
  mutate(Pair = str_extract(SampleID, "^E[0-9]+"))
table(abund_normalized$Pair)
library(lme4)
library(lmerTest)
model_virulent <- lmer(RelativeAbundance ~ Type + (1 | Pair),
                       data = abund_normalized %>% 
                         filter(ViralLifestyle == "Virulent"))
model_temperate <- lmer(RelativeAbundance ~ Type + (1 | Pair),
                        data = abund_normalized %>% 
                          filter(ViralLifestyle == "Temperate"))
model_unsure <- lmer(RelativeAbundance ~ Type + (1 | Pair),
                     data = abund_normalized %>% 
                       filter(ViralLifestyle == "Unsure"))
summary(model_virulent)
summary(model_temperate)
summary(model_unsure)

###############Viral_Lifesyle- Persistence Vs Transience--Supplementary Figure 14#####################
# Collapse subclasses to two classes and deduplicate at vOTU level
pers_two <- pers_df_all %>%
  mutate(PersistenceClass = if_else(grepl("Persistent", Subclass),
                                    "Persistent", "Transient")) %>%
  distinct(Pair, contig_fix,PersistenceClass)

votu_lifestyle_unique <- votu_lifestyle_clean %>%
  distinct(contig_fix, ViralLifestyle)

# Join lifestyle ↔ persistence (keep only vOTUs that have a lifestyle)
votu_full <- pers_two %>%
  left_join(recent_UHGV_ammended_taxonomy, by = "contig_fix") %>%
  filter(!is.na(ViralLifestyle))

# Count vOTUs by Persistence × Lifestyle
lifestyle_summary <- votu_full %>%
  group_by(PersistenceClass,ViralLifestyle) %>%
  summarise(n_vOTUs = n(), .groups = "drop") %>%
  group_by(PersistenceClass) %>%
  mutate(
    Total = sum(n_vOTUs),
    Percent = n_vOTUs / Total
  ) %>%
  ungroup()

print(lifestyle_summary)

ggplot(lifestyle_summary,
       aes(x = PersistenceClass, y = Percent, fill = ViralLifestyle)) +
  geom_col(width = 0.6, position = "fill") +
  scale_y_continuous(labels = scales::percent) +
  scale_fill_manual(values = c("Temperate"="#1b9e77",
                               "Virulent"="#d95f02",
                               "Unsure"="grey70")) +
  labs(
    title = "vOTU Lifestyle Composition by Persistence Class",
    x = NULL, y = "Proportion of vOTUs", fill = "Lifestyle"
  ) +
  theme_minimal(base_size = 13) +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"),
        legend.position = "top")


# Per-pair lifestyle proportions + Wilcoxon example (Virulent shown)
pair_props <- votu_full %>%
  group_by(Pair, PersistenceClass, ViralLifestyle) %>%
  summarise(n=n(), .groups="drop_last") %>%
  mutate(prop=n/sum(n)) %>% ungroup()

ggplot(filter(pair_props, ViralLifestyle=="Virulent"),
       aes(PersistenceClass, prop, fill=PersistenceClass)) +
  geom_boxplot(outlier.shape=NA, width=.55) +
  geom_jitter(width=.1, alpha=.6, size=2) +
  scale_y_continuous(labels=scales::percent) +
  theme_minimal(base_size=13) + theme(legend.position="none")+
  labs(
    title = "Virulent vOTUs proportion between Persistent and transient Subclasses",
    x = NULL, y = "Proportion of lytic vOTUs", fill = "Lifestyle"
  )

wilcox.test(prop ~ PersistenceClass,
            data = filter(pair_props, ViralLifestyle=="Virulent"))#W = 117, p-value = 0.1007

ggplot(filter(pair_props, ViralLifestyle=="Temperate"),
       aes(PersistenceClass, prop, fill=PersistenceClass)) +
  geom_boxplot(outlier.shape=NA, width=.55) +
  geom_jitter(width=.1, alpha=.6, size=2) +
  scale_y_continuous(labels=scales::percent) +
  theme_minimal(base_size=13) + theme(legend.position="none")+
  labs(
    title = "Temperate vOTUs proportion between Persistent and transient Subclasses",
    x = NULL, y = "Proportion of lysogenic vOTUs", fill = "Lifestyle"
  )

wilcox.test(prop ~ PersistenceClass,
            data = filter(pair_props, ViralLifestyle=="Temperate"))#W = 50, p-value = 0.08114



#The lifestyle of vOTU did not explain persistence as I see both lytic and lysogenic vOTUs equally enriched. 




