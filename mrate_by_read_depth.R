#### Estimate mutation rate per read depth
#### AVC August 2024


#### Set up environment --------------------------------------------------------
library(tidyverse)
library(viridis)

# get metadata
genome_metadata <- read.csv("genome_metadata.csv") %>% 
  filter(reference == "Kbre")

#### Cumulative SNP count by depth ---------------------------------------------

## NOTE THIS IS NOW ACCOMPLISHED VIA SED AND AWK USING readdepth_count_snps.slurm
# snps <- vcf_snp_data %>% 
#   separate(FILE, into = c("gt","phred"), sep = ":") %>% 
#   mutate(gt = case_when(gt =="0/1"~"het",
#                         gt=="1/1"~"hom",
#                         gt=="1/2"~"aallele",
#                         TRUE~"error")) %>% 
#   separate(INFO, into = c("depth",NA,NA,NA,NA,NA), remove = FALSE, sep = ";") %>%
#   separate(depth, into = c(NA, "depth"), sep = "=") %>%
#   group_by(species, depth, gt) %>% 
#   summarise(num.loci = n()) %>% 
#   ungroup()
# 
# cumulative_snps <- snps %>% 
#   mutate(depth = as.numeric(depth)) %>% 
#   group_by(species, gt) %>% 
#   arrange(depth) %>% 
#   mutate(cum.snps = cumsum(num.loci)) %>% 
#   select(-num.loci) %>% 
#   pivot_wider(names_from = gt, values_from = cum.snps) %>% 
#   unnest(c(species)) %>% 
#   filter(grepl("files",species)) %>% 
#   separate(species, into = c(NA, "species"))
# 
# load("cumsnps_by_readdepth.Rdata")
# 
# cum.snps <- cumulative_snps %>% 
#   select(-num.loci) %>% 
#   pivot_longer(hom:aallele, names_to = "type", values_to = "cum.snps") %>% 
#   filter(!is.na(cum.snps)) %>% 
#   pivot_wider(names_from = type, values_from = cum.snps) %>% 
#   unnest(c(species)) %>% 
#   filter(grepl("files",species)) %>% 
#   separate(species, into = c(NA, "species"))

#### Get SNP counts per read depth ---------------------------------------------

rd_snp_files <- list.files("M:/Mutation_Rate/snp_counts", "_snp_rd_summary.tsv", full.names = TRUE)

rd_snp_nolength <- sapply(rd_snp_files, read_csv, simplify=FALSE) %>% 
  bind_rows(.id = "id") %>% 
  separate(id, into = c(NA,NA, NA, "filename"), sep = "/") %>% 
  separate(filename, into = c("species", NA, NA), sep = "_") %>% 
  separate(2, into = c("depth_bin", "het", "hom", "aallele", "cumhet", "cumhom", "cumaallele"), sep = "\t") %>% 
  mutate(across(het:cumaallele, as.numeric))

#### Attach total length per read depth ----------------------------------------

length_rd <- read.delim("all_sites_callable_by_depth_Kbre.txt")

rd_snp <- rd_snp_nolength %>% 
  mutate(depth_bin = ifelse(depth_bin %in% c("1-10", "11-20"), "1-20", depth_bin)) %>%
  group_by(species, depth_bin) %>%
  slice_tail() %>% 
  mutate(het = case_when(depth_bin == "1-20"~cumhet,
                         TRUE~het)) %>% 
  mutate(hom = case_when(depth_bin == "1-20"~cumhom,
                         TRUE~hom)) %>% 
  mutate(aallele = case_when(depth_bin == "1-20"~cumaallele,
                         TRUE~aallele)) %>% 
  separate(depth_bin, into = c('DPMIN', 'DPMAX')) %>% 
  mutate(DPMAX = as.numeric(DPMAX)) %>% 
  left_join(length_rd, by = c("species" = "sample", "DPMAX" = "MAX_DPS")) %>% 
  arrange(species, DPMAX) %>% 
  group_by(species) %>% 
  mutate(cum_callable = cumsum(as.numeric(callable_bases))) %>%
  ungroup()
  
#### Calculate cumulative mutation rate at each read depth for each species ----

cum_mrate_read_depth <- data.frame()

for (i in 1:nrow(rd_snp)) {
  AALLELE=rd_snp$cumaallele[i]
  TOTAL=rd_snp$cum_callable[i] - AALLELE #total length of Kbre genome taken from whole genome mrate estimates
  HET=rd_snp$cumhet[i]
  HOMALT=rd_snp$cumhom[i]
  HOMREF=TOTAL-(HOMALT+HET)
  
  # Heterozygosity
  PI=HET/TOTAL
  
  # Divergence (number of het and hom alt alleles divided by the total number of 
  # alleles)
  DIV=(HET+(2*HOMALT))/(2*TOTAL)
  
  #Time to coalesence in years
  T=genome_metadata[which(genome_metadata$abbrev == rd_snp$species[i]),]$div_mcgowen2020
  
  #noPi mutation rate
  noPI_mutation <- DIV/(2*T)
  
  #Pi mutation rate
  #PI_mutation <- (DIV-PI)/(2*T)
  
  temp_depth_data <- data.frame(species = rd_snp$species[i], 
                                 read_depth = rd_snp$DPMAX[i],
                                 cum_rate = noPI_mutation)
  
  cum_mrate_read_depth <- rbind(cum_mrate_read_depth, temp_depth_data)
}

#### Calculate mutation rate at each read depth for each species ---------------

mrate_read_depth <- data.frame()

for (i in 1:nrow(rd_snp)) {
  AALLELE=rd_snp$aallele[i]
  TOTAL=rd_snp$callable_bases[i] - AALLELE #total length of Kbre genome taken from whole genome mrate estimates
  HET=rd_snp$het[i]
  HOMALT=rd_snp$hom[i]
  HOMREF=TOTAL-(HOMALT+HET)
  
  # Heterozygosity
  PI=HET/TOTAL
  
  # Divergence (number of het and hom alt alleles divided by the total number of 
  # alleles)
  DIV=(HET+(2*HOMALT))/(2*TOTAL)
  
  #Time to coalesence in years
  T=genome_metadata[which(genome_metadata$abbrev == rd_snp$species[i]),]$div_mcgowen2020
  
  #noPi mutation rate
  noPI_mutation <- DIV/(2*T)
  
  #Pi mutation rate
  #PI_mutation <- (DIV-PI)/(2*T)
  
  temp_depth_data <- data.frame(species = rd_snp$species[i], 
                                read_depth = rd_snp$DPMAX[i],
                                rate = noPI_mutation)
  
  mrate_read_depth <- rbind(mrate_read_depth, temp_depth_data)
}

mrate_read_depth_all <- mrate_read_depth %>% 
  left_join(cum_mrate_read_depth, by = c("species", "read_depth")) %>% 
  mutate(suborder = case_when(species %in% c("Bmus","Egla","Bacu","Erob","Bric", "Mnov")~"Mysticete",
                              species %in% c("Kbre","Igeo","Pele","Mden","Oorc","Psin","Ddel","Hamp","Scoe", "Ggri", "Gmel", "Pcra", "Lalb")~"Odontocete",
                              TRUE~NA))

mrate_read_depth_all <- mrate_read_depth_all %>% 
  left_join(genome_metadata, by = c("species" = "abbrev")) 

save(mrate_read_depth_all, file = "mrate_per_read_depth.Rdata") 

ggplot(data = mrate_read_depth_all, aes(x=read_depth, y=cum_rate))+
  geom_line(aes(color = species),size = 0.5) +
  #geom_smooth(color = "black") +
  theme_minimal() +
  scale_color_viridis(discrete = TRUE) +
  xlab("Maximum read depth threshold") +
  ylab("Cumulative mutation rate \n (mutations/site/year)") +
  theme(legend.position = "none")

ggplot(data = mrate_read_depth_all, aes(x=read_depth, y=rate))+
  geom_line(aes(color = species),size = 0.5) +
  #geom_smooth(color = "black") +
  theme_minimal() +
  scale_color_viridis(discrete = TRUE) +
  xlab("Maximum read depth threshold") +
  ylab("Mutation rate \n (mutations/site/year)") +
  theme(legend.position = "none")

#Test if normally distributed

rd_normality <- shapiro.test(mrate_read_depth$rate)
rd_normality
#p-value < 2.2e-16 = not normal

hist(mrate_read_depth$rate)

library(mgcv)

rd_model <- gam(rate ~ s(read_depth), data = mrate_read_depth)
summary(rd_model)

plot(rd_model)

#Estimate effect size

kw_read_depth <- kruskal.test(rate~read_depth, data = mrate_read_depth)
kw_read_depth

#mrate_read_depth %>% kruskal_effsize(rate~rd_start) %>% pull(effsize)
