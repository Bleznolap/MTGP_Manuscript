library(MTSGP)
source("Manuscript_function.R")

cat("-------------------------------- All trait --------------------------------------", "\n")
cat("------------------------ Standardized Genotypes and GRM--------------------------", "\n")
cat("---------------------------------------------------------------------------------", "\n\n")

## Load Data

jd_geno <- readRDS("~/Genotypes.rds")
dim(jd_geno)
jd_geno[1:10, 1:5]
head(colnames(jd_geno))
head(rownames(jd_geno))

## Phenotype for analysis

phR <- read_xlsx("~/122_2017_2975_MOESM3_ESM.xlsx",sheet = 1)|>drop_na()
unique_pheno <- phR[!duplicated(phR$Genotype), ]
names(unique_pheno)[1] <- "ID"
head(unique_pheno)
dim(unique_pheno)

skim(unique_pheno)

ayto <- grep("AYT-O", unique_pheno$ID, value = T)
head(ayto)
dim(unique_pheno[unique_pheno$ID%in%ayto,])
phen_ayto <- unique_pheno[unique_pheno$ID%in%ayto,]

ayts <- grep("AYT-S", unique_pheno$ID, value = T)
head(ayts)
dim(unique_pheno[unique_pheno$ID%in%ayts,])
phen_ayts <- unique_pheno[unique_pheno$ID%in%ayts,]

pyts <- grep("PYT", unique_pheno$ID, value = T)
head(pyts)
dim(unique_pheno[unique_pheno$ID%in%pyts,])
phen_pyts <- unique_pheno[unique_pheno$ID%in%pyts,]

#Update genoytype
geno <- jd_geno[rownames(jd_geno)%in%unique_pheno$ID,]
geno[1:5, 1:5]
gen <- geno+1
gen[1:5, 1:5]

p0 <- colMeans(gen)/2; maf <- pmin(p0, 1-p0) > 0.05; geno0 <- gen[, maf]

dim(geno0)

cat("Geno lines ------------------", "\n\n")
geno_ayto <- geno0[rownames(geno0)%in%phen_ayto$ID, ]
dim(geno_ayto)
geno_ayts <- geno0[rownames(geno0)%in%phen_ayts$ID, ]
dim(geno_ayts)
geno_pyts <- geno0[rownames(geno0)%in%phen_pyts$ID, ]
dim(geno_pyts)

## Line GRM
Zm_ayto <- MTSGP::GRM_VR(geno_ayto,v=4)
Zm_ayts <- MTSGP::GRM_VR(geno_ayts,v=4)
Zm_pyts <- MTSGP::GRM_VR(geno_pyts,v=4)

cat("Dim Z_all w/common SNP IDs","\n")
dim(Zm_ayto$zmat)
dim(Zm_ayts$zmat)
dim(Zm_pyts$zmat)

zit <- intersect(intersect(colnames(Zm_ayto$zmat),colnames(Zm_ayts$zmat)),colnames(Zm_pyts$zmat))
cat("Length of common SNP IDs:", length(zit), "\n\n")

save(Zm_ayto, Zm_ayts, Zm_pyts, file="Standardized_geno_All_6426.RData")

## Complete GRM
geno1 <- geno0[,zit]

cat("Joint geno with common SNP IDs","\n")
dim(geno1)

cat("","\n")
grm_all <- MTSGP::GRM_VR(geno1, v=4)

cat("Joint Zm and GRM with common SNP IDs","\n")
dim(grm_all$zmat)
dim(grm_all$GRM)

summary(diag(grm_all$GRM))

cat("Length of common SNP IDs and combined", length(intersect(colnames(grm_all$zmat), zit)), "\n\n")

save(grm_all, file = "GRM_complete_All_6426.RData")



