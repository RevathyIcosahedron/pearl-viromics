#Unclassified vOTUs, grouped with Duplodnaviria; Anelloviridae is in Monodnaviria hence grouped with Monodnaviria;Varidnaviria was just 6 vOTUs not included here; were further examined by grouping based on shared realm-level taxonomy and clustering by proteome similarity using VipTreeGen. 
#A Newick tree was generated, and clades were defined by splitting the tree at branch lengths consistent with known viral family divergence (e.g., ~0.4–0.5). 
#These interim clades were used for downstream ecological analyses to avoid oversimplified “Unclassified” categories.

Duplodna <- subset_taxa(PEARL, GN_Realm=="Duplodnaviria")#2443 69%
write.csv(rownames(otu_table(Duplodna)),"Duplolist.txt",row.names = FALSE)
write.csv(rownames(rownames(tax_table(subset_taxa(unclassified, !Family == "Anelloviridae"))),"337unclassified-Anellolist.txt",row.names = FALSE)
#Group the above two
          
Monodna <- subset_taxa(PEARL, GN_Realm=="Monodnaviria")#531 15.03%
write.csv(rownames(otu_table(Monodna)),"Monolist.txt",row.names = FALSE)
write.csv(rownames(rownames(tax_table(subset_taxa(unclassified, Family == "Anelloviridae"))),"110-Anellolist.txt",row.names = FALSE)
#Group the above two
          
Ribo <- subset_taxa(PEARL, GN_Realm=="Riboviria")#104 2.94%
write.csv(rownames(otu_table(Ribo)),"Ribolist.txt",row.names = FALSE)
#Do this separately

#Now, get teh fasta file for each of this list.
#COPIED THIS TO ~/Revathy/Revathy/3531_decontaminated_list IN VRHYME VM
#Get the .fa file using seqfu for each category ;Example used seqfu to get this!! 
# 2443 Duplo+337 Unclassified; 531 Mono + 110 "Anelloviridae" = 641 Monodna ; 104 Ribo
#Run VIPTREE for each category after getting the fasta file for each category
#ubuntu@revathyvrhyme:~/Revathy/Revathy/3531_decontaminated_list$ for file in *.txt; do seqfu list "$file" ~/pearl_vOTUs.fa > "${file%}.fa"; done
#ViPTreeGen


#!/bin/bash
#SBATCH -p qib-medium# partition (queue)
#SBATCH -c 12 #number of cores
#SBATCH -t 32:00:00 #time
#SBATCH -J Viptreegen #job name
#SBATCH --mem 120G # memory pool for all cores in MB
#SBATCH --mail-type=END,FAIL # notifications for job done & fail
#SBATCH --mail-user=revathy.krishnamurthy@quadram.ac.uk # send-to address
#Load package
#source package aa4abf30-8953-4f7c-84ea-7a0944ad93b3

#Do the thing
#ViPTreeGen /qib/research-groups/Evelien-Adriaenssens/Revathy/*.fa --ncpus 12 Viptreegen_realm_results/   
#Now parse the resulting .newick file as below
#####################################################################################################
#Getting the Family level Clusters/
#####################################################################################################
library(ape)
library(phytools)
#Function as below to get the tree tip label as ids (This will be the cluster id).
get_subtree_tips <- function(multi_phylo) {
  subtree_ids <- paste0("Subtree", seq_along(multi_phylo))
  tip_labels <- lapply(multi_phylo, function(x) x[["tip.label"]])
  result <- data.frame(
    subtree_id = subtree_ids,
    tip_labels = sapply(tip_labels, function(x) paste(x, collapse = ", "))
  )
  write.table(result, "subtree_tips_output.txt", sep = "\t", row.names = FALSE, quote = FALSE)
  return(result)
}
#Family level cluster id clades were defined by splitting the tree at branch lengths consistent with known viral family divergence (e.g., ~0.04–0.05) using the reference genome downloaded from VMR 39
# Ryan's reference Tree with 34 Families ;treeSlice(tree1, 0.045, trivial=TRUE, orientation="tipwards")--->34 family level sub trees with cutoff
tree <- read.tree("Duplo_unclassified.newick")# My Duplodna viria Tree
my_splice <- treeSlice(tree, 0.045, trivial=TRUE, orientation="tipwards")
subtree_tips <- get_subtree_tips(my_splice)
#Split the comma separated second column values and append it with the first column values ,using awk as below in local, then join this with the recent taxonomy, where available, else use the cluster id
#awk -F'\t' '{split($2, values, ", "); for (i in values) print $1 "\t" values[i]}' subtree_tips_output.txt > Duplo_subtrees_table.txt # 1056 trees of 2780 leaves
#Used iTol for the visualisation
#Sanity Check: As of November 2024;Known families were cut as single clusters/clusters close by .
#Cluster 431/432/433 - All were annotated as Suoliviridae by vCONTACT2
#Cluster 428/429- All were annotated as Intestiviridae by vCONTACT2
#Cluster 434/435/436/437- All were annotated as Steigviridae by vCONTACT2
#Cluster 1056 - All the 33 sequences were cut as 1 cluster
########################









