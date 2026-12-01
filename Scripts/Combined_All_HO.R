library(MTSGP)

cat("# ---------------------------------------------------------------------- #", "\n")
cat("# ----------------------- Sunday, Sept 13, 2026 ------------------------ #", "\n")
cat("# ---------------- COMPUTE HOLDOUT FOR COMBINED-GBLUP ------------------ #", "\n")
cat("# ------------------------ FOR ALL SIX TRAITS -------------------------- #", "\n")
cat("# ---------------------------------------------------------------------- #", "\n\n")


###################
## HO_combined
###################
load("~/selected_pheno_91126.RData")
load("~/GRM_complete_All_6426.RData") ## Complete GRM

phen_BM <- y_BM
phen_GYD <- y_GYD
phen_MT <- y_MT
phen_ND <- y_ND
phen_PH <- y_PH
phen_TKW <- y_TKW

cat("# -------------------- Complete GRM -------------------------- #", "\n\n")

cat("GRM summary  --------------------------", "\n\n")
dim(grm_all$GRM)
summary(diag(grm_all$GRM))
grm_all$GRM[1:5, 1:5]

dim(grm_all$zmat)
grm_all$zmat[1:10, 1:5]

cat("", "\n")

cat("# ---------------------- HO Combined ------------------------- #", "\n\n")
# Perform k-fold cross-validation

CV_All <- function(y, rsp, yadj, grm){

yT <- y
ayto <- grep("AYT-O", rownames(yT), value = T)
ayts <- grep("AYT-S", rownames(yT), value = T)
pyt <- grep("PYT", rownames(yT), value = T)

modCV <- matrix(NA, 3, 3)
colnames(modCV) <- c("acc", "rmse", "bias")
rownames(modCV) <- c("AYTO", "AYTS", "PYTS")

fld <- list(ayto,ayts,pyt)
sapply(fld, length)

ls_trt <- list("AYTO", "AYTS", "PYTS")

for (i in seq_along(fld)) {

  # Extract training and testing data for phenotype
  tr_pop <- yT[!rownames(yT)%in%fld[[i]],]
  ts_pop <- yT[rownames(yT)%in%fld[[i]], ]
  
  # Obtain standardized genotype for training and testing data
  ztr <- grm$zmat[rownames(tr_pop), ]
  zts <- grm$zmat[rownames(ts_pop), ]
  
  # Perform genomic prediction
  
  gb<- MTSGP::model_gp(G_mtr=G = grm$GRM, pheno = tr_pop,rsp = rsp, random=c("Range", "Row"), pos= 'T')
  
  gw <- MTSGP::run_gwas(gb=gb, g=ztr, scale=FALSE)
  
  # Calculate the uhat1 and uhat2 values
  uhat_cv <- zts%*%gw$ghat

  
  # Calculate the correlation between observed phenotype and predicted values for i
  y_pop <- ts_pop[, yadj]
  modCV[ls_trt[[i]], "acc"] <- cor(y_pop, uhat_cv)
  modCV[ls_trt[[i]], "rmse"] <- Metrics::rmse(y_pop, uhat_cv)
  modCV[ls_trt[[i]], "bias"] <- lm(y_pop~uhat_cv)$coefficients[["uhat_cv"]]
}
return(modCV)
}

cat("# ----Now running BM ----------------------------------- #", "\n\n")


CV_BM <- CV_All(y=phen_BM, rsp="Biomass", yadj="adj_BM", grm=grm_all)
CV_BM

cat("# ----Now running GYD ----------------------------------- #", "\n\n")

CV_GYD <- CV_All(y=phen_GYD, rsp="Grain Yield", yadj="adj_GYD", grm=grm_all)
CV_GYD

cat("# ----Now running MT ----------------------------------- #", "\n\n")

CV_MT <- CV_All(y=phen_MT, rsp="Maturity", yadj="adj_MT", grm=grm_all)
CV_MT

cat("# ----Now running ND ----------------------------------- #", "\n\n")

CV_ND <- CV_All(y=phen_ND, rsp="NDVI", yadj="adj_ND", grm=grm_all)
CV_ND

cat("# ----Now running PH ----------------------------------- #", "\n\n")

CV_PH <- CV_All(y=phen_PH, rsp="Plant Height", yadj="adj_PH", grm=grm_all)
CV_PH

cat("# ----Now running TKW ----------------------------------- #", "\n\n")

CV_TKW <- CV_All(y=phen_TKW, rsp="Grain Size (TKW)", yadj="adj_TKW", grm=grm_all)
CV_TKW

save(CV_BM, CV_GYD, CV_MT, CV_ND, CV_PH, CV_TKW, file="modCV_All_trait_91426.RData")


