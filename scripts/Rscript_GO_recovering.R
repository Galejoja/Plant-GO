### Functional annotation R script
### recovering GO terms from BLASTP and InterProScan hits
library(magrittr)
library(stringr)
library(dplyr)
library(GO.db)
library(tidyr)

### Variables from Bash
DB <- "Plant-GO"
evid_code_primary <- "EVIDENCE_CODE"	#"ISS" for standard blast homology or "ISO" for RBH; field replaced by the bash script #tair
evid_code_uniprot <- "ISS"		#UniProt
iprs_evid_code <- "IEA"			#InterProScan
taxon <- "TAX_ID"			#field replaced by the bash script
date_c14 <- "DATE_C14"			#field replaced by the bash script

### Significant hits in the primary species
read.table("BLASTP_PRIMARY", skip = 0, header = FALSE, sep = "\t", quote = "", comment.char = "") -> Blastp_vs_primary
read.delim("PRIMARY_GAF", skip = 3, header = FALSE, sep = "\t", quote = "") -> gene_association_primary

Blastp_vs_primary <- Blastp_vs_primary %>%
  mutate(primary_ID = str_extract(V2, ".{9}")) 

GOs_from_Blastp_vs_primary <- Blastp_vs_primary %>%
  left_join(gene_association_primary %>% dplyr::select(V2_primary = V2, V5, V9, V11), 
            by = c("primary_ID" = "V2_primary"), relationship = "many-to-many") %>%
  mutate(source = "BLAST-Primary")

GOs_from_Blastp_vs_primary[,c(1,14,15,13,16,17)] -> GOs_from_Blastp_vs_primary
colnames(GOs_from_Blastp_vs_primary) <- c("Gene_ID", "GO_Term", "Ontology", "Hit", "Description", "Source")

rownames(GOs_from_Blastp_vs_primary) <- NULL

### Significant hits in the UniProt-SwissProt db
read.delim("UNIPROT_GAF", skip = 3, header = FALSE, sep = "\t", quote = "") -> gene_association_uniprot
read.table("BLASTP_UNIPROT", skip = 0, header = FALSE, sep = "\t", quote = "", comment.char = "") -> Blastp_vs_Uniprot

Blastp_vs_Uniprot <- Blastp_vs_Uniprot %>%
  mutate(Uniprot_ID = str_extract(V2, "(?<=#)\\w+(?=#)"))

GOs_from_Blastp_vs_Uniprot <- Blastp_vs_Uniprot %>%
  left_join(gene_association_uniprot %>% dplyr::select(V2_Uniprot = V2, V5, V9, V10), 
            by = c("Uniprot_ID" = "V2_Uniprot"), relationship = "many-to-many") %>%
  mutate(source = "BLAST-UniProt")

GOs_from_Blastp_vs_Uniprot[,c(1,14,15,13,16,17)] -> GOs_from_Blastp_vs_Uniprot

colnames(GOs_from_Blastp_vs_Uniprot) <- c("Gene_ID", "GO_Term", "Ontology", "Hit", "Description", "Source")

GOs_from_Blastp_vs_Uniprot %>% drop_na("GO_Term") -> GOs_from_Blastp_vs_Uniprot

#rownames(GOs_from_Blastp_vs_Uniprot) <- NULL
rownames(GOs_from_Blastp_vs_Uniprot) <- NULL
#identical(GOs_from_Blastp_vs_Uniprot, GOs_from_Blastp_vs_Uniprot_fast)

### InterProScan results
read.delim("IPRS", skip = 0, header = FALSE, sep = "\t", quote = "") -> InterProScan_results
InterProScan_results[,c(1,4,5,13,14)] -> InterProScan_results

InterProScan_results %>% mutate(IDs = if_else(
  V5 != "-",
  paste(V4, V5, sep = ":"), V4)) %>% mutate(source = "InterProScan") -> InterProScan_results

InterProScan_results %<>% mutate(Ontology = NA)
InterProScan_results[, c(1, 5, 8, 6, 4, 7)] -> InterProScan_results

colnames(InterProScan_results) <- c("Gene_ID", "GO_Term", "Ontology", "Hit", "Description", "Source")

InterProScan_results %<>% filter(`GO_Term` != "-") %>% distinct()

InterProScan_results %>%
  dplyr::group_by(`Gene_ID`, `GO_Term`, Ontology, Description, Source) %>%
  dplyr::summarise(across(Hit,\(x) str_c(x, collapse = "||"))) -> InterProScan_results

InterProScan_results %<>% tidyr::separate_rows(`GO_Term`, sep = "\\|")

InterProScan_results$`GO_Term` %>% str_remove("\\(\\w+\\)") -> InterProScan_results$`GO_Term`

Ontology(InterProScan_results$`GO_Term`) %>% substr(2,2) -> InterProScan_results$Ontology

InterProScan_results[, c(1,2,3,6,4,5)] -> InterProScan_results

InterProScan_results %<>% distinct()

rbind(InterProScan_results, GOs_from_Blastp_vs_Uniprot, GOs_from_Blastp_vs_primary) -> GO_table

#remove GO terms without Ontology which are likely obsolete
GO_table %>% drop_na("Ontology") -> GO_table
GO_table %>% mutate(DataBase = DB,) -> GO_table
GO_table %>% mutate(Relation = ifelse(Ontology == "F", "enables",
                                      ifelse(Ontology == "P", "acts_upstream_of_or_within",
                                             "located_in")
                                      )
                    ) -> GO_table

GO_table %>% mutate(Evidence_code = ifelse(Source == "BLAST-Primary", evid_code_primary,
                                           ifelse(Source == "BLAST-UniProt", evid_code_uniprot,
                                                  iprs_evid_code)
                                           )
                    ) -> GO_table

GO_table %>% mutate(Object_Type = "protein") -> GO_table
GO_table %>% mutate(taxon_id = taxon) -> GO_table
GO_table %>% mutate(date = date_c14) -> GO_table
GO_table %>% mutate("Data_base_reference" = ifelse(Source == "BLAST-Primary", paste0("Primary_species:", Hit),
                                                   ifelse(Source == "BLAST-UniProt", paste0("UniProt:", Hit),
                                                          Hit)
                                                   )
                    ) -> GO_table
GO_table %>% mutate(with_From = "-") -> GO_table
GO_table %>% mutate(Gene_product = "-") -> GO_table
GO_table %>% mutate(Annotation_Ext = "-") -> GO_table
GO_table %>% mutate(Gene_Product_ID = "-") -> GO_table

cbind(GO_table$DataBase,
      GO_table$Gene_ID,
      GO_table$Gene_ID,
      GO_table$Relation,
      GO_table$GO_Term,
      GO_table$Data_base_reference,
      GO_table$Evidence_code,
      GO_table$with_From,
      GO_table$Ontology,
      GO_table$Gene_product,
      GO_table$Description,
      GO_table$Object_Type,
      GO_table$taxon_id,
      GO_table$date,
      GO_table$Source,
      GO_table$Annotation_Ext,
      GO_table$Gene_Product_ID
      ) -> GAF_table
rownames(GAF_table) <- NULL

write.table(GAF_table, "GO_table.gaf", sep = "\t", row.names = FALSE, col.names = FALSE, quote = FALSE)
