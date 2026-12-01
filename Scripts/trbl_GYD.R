library(MTSGP)
source("Manuscript_function.R")

cat("-------------------------------- GYD -------------------------------------", "\n")
cat("------------------------ TL-MA: 5-CV & Holdout ---------------------------", "\n")
cat("--------------------------------------------------------------------------", "\n\n")


load("~/selected_pheno_91126.RData")

load("~/Standardized_geno_All_6426.RData") ## Standardized genotype
load("~/GRM_complete_All_6426.RData") ## Complete GRM

## Load Data

jd_geno <- readRDS("~/Genotypes.rds")
dim(jd_geno)

summ <- function(Trt, n){
    n <- nrow(n)
    min <- min(Trt)
    max <- max(Trt)
    sd <- sd(Trt)
    mean <- mean(Trt)
    median <- median(Trt)
    CV <- (sd/mean)*100
    cmb <- cbind(n, min, max, sd, mean, median, CV)
return(cmb)
}

####################################################################################

## Phenotype for analysis (GYD)

phen_GYD <- y_GYD
skim(phen_GYD)

ayto <- grep("AYT-O", rownames(phen_GYD), value = T)
dim(phen_GYD[rownames(phen_GYD)%in%ayto,])
phen_ayto <- phen_GYD[rownames(phen_GYD)%in%ayto,]

ayts <- grep("AYT-S", rownames(phen_GYD), value = T)
dim(phen_GYD[rownames(phen_GYD)%in%ayts,])
phen_ayts <- phen_GYD[rownames(phen_GYD)%in%ayts,]

pyt <- grep("PYT", rownames(phen_GYD), value = T)
dim(phen_GYD[rownames(phen_GYD)%in%pyt,])
phen_pyt <- phen_GYD[rownames(phen_GYD)%in%pyt,]

cat("Descriptive statistics -----------------", "\n\n")

summ(phen_ayto$`Grain Yield`, phen_ayto)
summ(phen_ayts$`Grain Yield`, phen_ayts)
summ(phen_pyt$`Grain Yield`, phen_pyt)
summ(phen_GYD$`Grain Yield`, phen_GYD)

#Update genoytype
geno0 <- jd_geno[rownames(jd_geno)%in%rownames(phen_GYD),]
geno0[1:5, 1:5]
gen <- geno0+1
cat("GYD genotype ----------------", "\n\n")

gen[1:5, 1:5]
cat("Geno:", dim(gen), "\n\n")

cat("Genotype MAF----------------", "\n\n")
pm <- colMeans(gen)/2; maf <- pmin(pm, 1-pm) > 0.05; geno <- gen[, maf]
head(maf)
dim(geno)
geno[1:5, 1:5]

GRM_W <- function(x){z0 <- x; G0 <- tcrossprod(z0); return(list(GRM=G0, zmat=z0))}

cat("Geno lines ------------------", "\n\n")
geno_ayto <- Zm_ayto$zmat[rownames(Zm_ayto$zmat)%in%rownames(phen_ayto), ]
dim(geno_ayto)
geno_ayts <- Zm_ayts$zmat[rownames(Zm_ayts$zmat)%in%rownames(phen_ayts), ]
dim(geno_ayts)
geno_pyt <- Zm_pyts$zmat[rownames(Zm_pyts$zmat)%in%rownames(phen_pyt), ]
dim(geno_pyt)

## Line GRM
grm_ayto <- GRM_W(geno_ayto)
grm_ayts <- GRM_W(geno_ayts)
grm_pyt <- GRM_W(geno_pyt)


cat("GRM summary  --------------------------", "\n\n")
## Verify results

cat("Line types ---------","\n\n")

cat("AYT-O----------------","\n\n")
all(rownames(grm_ayto$GRM)%in%rownames(phen_ayto))
summary(diag(grm_ayto$GRM))
dim(grm_ayto$GRM)
dim(grm_ayto$zmat)

cat("AYT-S-----------------","\n\n")

all(rownames(grm_ayts$GRM)%in%rownames(phen_ayts))
summary(diag(grm_ayts$GRM))
dim(grm_ayts$GRM)
dim(grm_ayts$zmat)

cat("PYT-----------------","\n\n")

all(rownames(grm_pyt$GRM)%in%rownames(phen_pyt))
summary(diag(grm_pyt$GRM))
dim(grm_pyt$GRM)
dim(grm_pyt$zmat)
cat("-----------------","\n\n")


cat("Complete line ---------","\n\n")
all(rownames(grm_all$GRM)%in%rownames(phen_GYD))

summary(diag(grm_all$GRM))
dim(grm_all$GRM)
dim(grm_all$zmat)

cat("GP by line --------------------------", "\n\n")
## Genomic prediction by company

gp_ayto <- MTSGP::model_gp(G_mtr= grm_ayto$GRM, pheno = phen_ayto,rsp = "Grain Yield", random=c("Range", "Row"), pos= 'T')
gp_ayts <- MTSGP::model_gp(G_mtr= grm_ayts$GRM, pheno = phen_ayts,rsp = "Grain Yield", random=c("Range", "Row"), pos= 'T')
gp_pyt <-  MTSGP::model_gp(G_mtr= grm_pyt$GRM, pheno = phen_pyt,rsp = "Grain Yield", random=c("Range", "Row"), pos= 'T')


varcomp(gp_ayto)
varcomp(gp_ayts)
varcomp(gp_pyt)


cat("Complete GP --------------------------", "\n\n")
## Complete Genomic prediction

gpred <-  MTSGP::model_gp(G_mtr= grm_all$GRM, pheno = phen_GYD,rsp = "Grain Yield", random=c("Range", "Row"), pos= 'T')

varcomp(gpred)
gpred$sigma

## Estimation of SNP Effects

ghat_ayto <- gwas(gp_ayto, t(grm_ayto$zmat))
dim(ghat_ayto)
head(ghat_ayto)
ghat_ayts <- gwas(gp_ayts, t(grm_ayts$zmat))
dim(ghat_ayts)
head(ghat_ayts)
ghat_pyt <- gwas(gp_pyt, t(grm_pyt$zmat))
dim(ghat_pyt)
head(ghat_pyt)

cat("---------------------------------------------------------------------", "\n\n\n")
cat("TL & MA --------------------------", "\n\n")

##########################################################
## Across-population: TL-GBLUP and MA-GBLUP
##########################################################

#########################
## Transfer learning
#########################

#Genomic prediction

### Across TL_function



mod_met <- function(y, Z, Mrk){
  table <- matrix(NA, nrow = length(Mrk), ncol = 3)
  colnames(table) <- c("acc", "rmse", "bias")
  for (i in seq_along(Mrk)) {
    UHat <- Z%*%Mrk[[i]]
  table[i, "acc"] <- cor(y, UHat)
  table[i, "rmse"] <- Metrics::rmse(y, UHat)
  table[i, "bias"] <- lm(y~UHat)$coefficients[["UHat"]]
  }
  
  return(table)
}


#############################
### Across without AYT-O
#############################

cat("---------------------------------------------------", "\n")
cat("---------------------------------------------------", "\n")
cat("TL_across AYT-O --------------------------", "\n\n")

P2_pred <- MTSGP::TLGP(Z=grm_ayts$zmat, yT=phen_ayts, gHat = list(ghat_pyt), GRM = grm_ayts$GRM,random=c("Range","Row"), rsp="Grain Yield", v=4,pos="T)

P2_pred$gpred$coefm[grep("^poly",rownames(P2_pred$gpred$coefm), value=TRUE), ]

P3_pred <- MTSGP::TLGP(Z=grm_pyt$zmat, yT=phen_pyt, gHat = list(ghat_ayts), GRM = grm_pyt$GRM,random=c("Range","Row"), rsp="Grain Yield", v=4,pos="T)

P3_pred$gpred$coefm[grep("^poly",rownames(P3_pred$gpred$coefm), value=TRUE), ]



cat("TL_across AYT-O prediction--------------------------", "\n\n")
#### Across 1 Prediction
yT1 <- phen_ayto$adj_GYD

## Complete markers
pred1 <- mod_met(yT1, grm_ayto$zmat, Mrk=list(P2_pred$ghat_TL,P3_pred$ghat_TL))
pred1

TL_gh1_GD <- list(P2_pred$ghat_TL,P3_pred$ghat_TL,pred1)

cat("---------------------------------------------------", "\n")
cat("---------------------------------------------------", "\n")

rm(P2_pred, P3_pred)

#############################
### Across without AYT-S
#############################

cat("---------------------------------------------------", "\n")
cat("---------------------------------------------------", "\n")
cat("TL_across AYT-S --------------------------", "\n\n")

P1_pred <- MTSGP::TLGP(Z=grm_ayto$zmat, yT=phen_ayto, gHat = list(ghat_pyt), GRM = grm_ayto$GRM,random=c("Range","Row"), rsp="Grain Yield", v=4,pos="T)

P1_pred$gpred$coefm[grep("^poly",rownames(P1_pred$gpred$coefm), value=TRUE), ]

P3_pred <- MTSGP::TLGP(Z=grm_pyt$zmat, yT=phen_pyt, gHat = list(ghat_ayto), GRM = grm_pyt$GRM,random=c("Range","Row"), rsp="Grain Yield", v=4,pos="T)

P3_pred$gpred$coefm[grep("^poly",rownames(P3_pred$gpred$coefm), value=TRUE), ]


cat("TL_across AYT-S prediction--------------------------", "\n\n")
#### Across 2 Prediction
yT2 <- phen_ayts$adj_GYD

## Complete markers
pred2 <- mod_met(yT2, grm_ayts$zmat, Mrk=list(P1_pred$ghat_TL,P3_pred$ghat_TL))
pred2

TL_gh2_GD <- list(P1_pred$ghat_TL,P3_pred$ghat_TL,pred2)

cat("---------------------------------------------------", "\n")
cat("---------------------------------------------------", "\n")

rm(P1_pred, P3_pred)

#############################
### Across without PYT
############################

cat("---------------------------------------------------", "\n")
cat("---------------------------------------------------", "\n")
cat("TL_across PYT --------------------------", "\n\n")

P1_pred <- MTSGP::TLGP(Z=grm_ayto$zmat, yT=phen_ayto, gHat = list(ghat_ayts), GRM = grm_ayto$GRM,random=c("Range","Row"), rsp="Grain Yield", v=4,pos="T)

P1_pred$gpred$coefm[grep("^poly",rownames(P1_pred$gpred$coefm), value=TRUE), ]

P2_pred <- MTSGP::TLGP(Z=grm_ayts$zmat, yT=phen_ayts, gHat = list(ghat_ayto), GRM = grm_ayts$GRM,random=c("Range","Row"), rsp="Grain Yield", v=4,pos="T)


P2_pred$gpred$coefm[grep("^poly",rownames(P2_pred$gpred$coefm), value=TRUE), ]


cat("TL_across PYT prediction--------------------------", "\n\n")
#### Across 3 Prediction
yT3 <- phen_pyt$adj_GYD

## Complete markers
pred3 <- mod_met(yT3, grm_pyt$zmat, Mrk=list(P1_pred$ghat_TL,P2_pred$ghat_TL))
pred3

TL_gh3_GD <- list(P1_pred$ghat_TL,P2_pred$ghat_TL,pred3)

save(TL_gh1_GD, TL_gh2_GD, TL_gh3_GD, file="TL_gh_GYD_91326.RData")


cat("---------------------------------------------------", "\n\n")
cat("MA_across --------------------------", "\n\n")

cat("------------------------------------------------------------------------", "\n\n\n")

##########################
## Meta-analysis
##########################

phenot <- list(phen_ayto, phen_ayts, phen_pyt)
Z1 <- list(grm_ayto$zmat, grm_ayts$zmat, grm_pyt$zmat)
geno_pred <- list(gp_ayto, gp_ayts, gp_pyt)
gwa_c <- list(ghat_ayto, ghat_ayts, ghat_pyt)
G_cl <- list(grm_ayto$GRM, grm_ayts$GRM, grm_pyt$GRM)

meta_funct <- function(f,t,gVar){
    
    meta_y <- phenot[[t]][rownames(geno_pred[[t]]$model$G),]
    
    Meta <- MTSGP::run_meta(Z=Z1[[t]], yval = meta_y$adj_GYD, N= c(nrow(phenot[[f[1]]]), nrow(phenot[[f[2]]])),
                geno_pred[[f[1]]]$sigma[[1]], gwa_c[[f[1]]], geno_pred[[f[2]]]$sigma[[1]], gwa_c[[f[2]]])

return(list(metaT=metaT,acc=Meta$acc,rmse=Meta$rmse))
}

cat("-----------------------------------", "\n\n")
cat("MA_across AYT-O --------------------------", "\n\n")
## Meta 1

meta1 <- meta_funct(f=c(2,3),1, gVar=gp_ayto$sigma[[1]])

rbind(cbind(meta1$acc, meta1$rmse, meta1$bias))

meta_1 <- phenot[[1]][rownames(geno_pred[[1]]$model$G),]
dim(meta_1)
all(rownames(phenot[[1]])%in%rownames(meta_1))
rm(meta_1)

cat("-----------------------------------", "\n\n")
cat("MA_across AYT-S --------------------------", "\n\n")
## Meta 2

meta2 <- meta_funct(f=c(1,3),2, gVar=gp_ayts$sigma[[1]])

rbind(cbind(meta2$acc, meta2$rmse, meta2$bias))

meta_2 <- phenot[[2]][rownames(geno_pred[[2]]$model$G),]
dim(meta_2)
all(rownames(phenot[[2]])%in%rownames(meta_2))
rm(meta_2)

cat("-----------------------------------", "\n\n")
cat("MA_across PYT --------------------------", "\n\n")
## Meta 3

meta3 <- meta_funct(f=c(1,2),3, gVar=gp_pyt$sigma[[1]])

rbind(cbind(meta3$acc, meta3$rmse, meta3$bias))

meta_3 <- phenot[[3]][rownames(geno_pred[[3]]$model$G),]
dim(meta_3)
all(rownames(phenot[[3]])%in%rownames(meta_3))
rm(meta_3)

MA_gh1_GD <- meta1
MA_gh2_GD <- meta2
MA_gh3_GD <- meta3

save(MA_gh1_GD, MA_gh2_GD, MA_gh3_GD, file="MA_gh_GYD_91326.RData")

##########################################################
## Within-population: within-GBLUP, TL-GBLUP and MA-GBLUP
##########################################################

cat("TL_MA ------------------------------", "\n\n")


cv_funct <- function(t, f, seed=106){
ya <- phenot[[t]]
set.seed(seed)
# Perform k-fold cross-validation

mod <- matrix(NA, 5, 3)
colnames(mod) <- c("acc","rmse", "bias")

mod_TL <- matrix(NA, 5, 3)
colnames(mod_TL) <- c("acc","rmse", "bias")

mod_MA <- matrix(NA, 5, 3)
colnames(mod_MA) <- c("acc","rmse", "bias")


GP <- list()
Gh <- list()
mt_out <- list()
tl_gh <- list()

folds <- createFolds(rownames(ya), k=5)
for (i in seq_along(folds)) {
  
  # Extract training and testing data for phenotype
  tr_pop <- ya[-folds[[i]], ]
  ts_pop <- ya[folds[[i]], ]
  
  # Obtain standardized genotype for training and testing data
  ztr <- Z1[[t]][-folds[[i]], ]
  zts <- Z1[[t]][folds[[i]], ]
  
  # Perform genomic prediction
  gb <- MTSGP::model_gp(G_mtr=G_cl[[t]], pheno = tr_pop,rsp = "Grain Yield", random=c("Range", "Row"), pos= 'T')
  
  gw <- MTSGP::run_gwas(gb=gb, g=ztr, scale=FALSE)
  

  TL_pred <- MTSGP::TLGP(Z=ztr, yT=tr_pop, gHat = list(gwa_c[[f[[1]]]],gwa_c[[f[[2]]]]), GRM = G_cl[[t]],random=c("Range","Row"), rsp="Grain Yield", v=4,pos="T)

  
  metaT <- MTSGP::MAGP(N= c(nrow(tr_pop),nrow(phenot[[f[1]]]), nrow(phenot[[f[2]]])),
                gb$sigma[[1]], gw, geno_pred[[f[1]]]$sigma[[1]], gwa_c[[f[1]]], geno_pred[[f[2]]]$sigma[[1]], gwa_c[[f[2]]]) 
                
  # Calculate the uhat values
  uhat <- zts%*%gw$ghat
  
  uhat_TL <- zts%*%TL_pred$Mrk
  
  uhat_MA <- zts%*%metaT$ghat
  
  uhat_MA2 <- zts%*%metaT$ghat2

  
  # Calculate the correlation between observed phenotype and predicted values for i
  y_pop <- ts_pop$adj_GYD
 
  mod[i, "acc"] <- cor(y_pop, uhat)
  mod[i, "rmse"] <- Metrics::rmse(y_pop, uhat)
  mod[i, "bias"] <- lm(y_pop~uhat)$coefficients[["uhat"]]
  
  mod_TL[i, "acc"] <- cor(y_pop, uhat_TL)
  mod_TL[i, "rmse"] <- Metrics::rmse(y_pop, uhat_TL)
  mod_TL[i, "bias"] <- lm(y_pop~uhat_TL)$coefficients[["uhat_TL"]]
  
  mod_MA[i, "acc"] <- cor(y_pop, uhat_MA)
  mod_MA[i, "rmse"] <- Metrics::rmse(y_pop, uhat_MA)
  mod_MA[i, "bias"] <- lm(y_pop~uhat_MA)$coefficients[["uhat_MA"]]
  
  
  GP[[i]] <- gb$sigma[[1]]
  Gh[[i]] <- gw$ghat
  mt_out[[i]] <- metaT$ghat
  tl_gh[[i]] <- TL_pred$Mrk

}
return(list(mod_GYD =mod, mod_GYD_TL=mod_TL, mod_GYD_MA=mod_MA, GP=GP, Gh=Gh, mt_out=mt_out, tl_gh=tl_gh, fld=folds))
}


cat("--------------------------------", "\n\n")

mod_GYD_cv1 <- cv_funct(1, f=c(2,3))

cat("Pop1 within ---------------------", "\n\n")
mod_GYD_cv1$mod_GYD
colMeans(mod_GYD_cv1$mod_GYD)

cat("Pop1 TL ---------------------", "\n\n")
mod_GYD_cv1$mod_GYD_TL
colMeans(mod_GYD_cv1$mod_GYD_TL)

cat("Pop1 MA ---------------------", "\n\n")
mod_GYD_cv1$mod_GYD_MA
colMeans(mod_GYD_cv1$mod_GYD_MA)



cat("--------------------------------", "\n\n")

mod_GYD_cv2 <- cv_funct(2, f=c(1,3))

cat("Pop2 within ---------------------", "\n\n")
mod_GYD_cv2$mod_GYD
colMeans(mod_GYD_cv2$mod_GYD)

cat("Pop2 TL ---------------------", "\n\n")
mod_GYD_cv2$mod_GYD_TL
colMeans(mod_GYD_cv2$mod_GYD_TL)

cat("Pop2 MA ---------------------", "\n\n")
mod_GYD_cv2$mod_GYD_MA
colMeans(mod_GYD_cv2$mod_GYD_MA)



cat("--------------------------------", "\n\n")

mod_GYD_cv3 <- cv_funct(3, f=c(1,2))

cat("Pop3 within ---------------------", "\n\n")
mod_GYD_cv3$mod_GYD
colMeans(mod_GYD_cv3$mod_GYD)

cat("Pop3 TL ---------------------", "\n\n")
mod_GYD_cv3$mod_GYD_TL
colMeans(mod_GYD_cv3$mod_GYD_TL)

cat("Pop3 MA ---------------------", "\n\n")
mod_GYD_cv3$mod_GYD_MA
colMeans(mod_GYD_cv3$mod_GYD_MA)



cat("--------------------------------", "\n\n")

####################################
## Within-population: combined-GBLUP
####################################

cat("CV Complete --------------------------------------------", "\n\n")
grm_all$zmat[1:10, 1:5]
dim(grm_all$zmat)
zmat <- grm_all$zmat[rownames(phen_GYD),]
zmat[1:10, 1:5]
dim(zmat)

set.seed(101)
# Perform k-fold cross-validation

mod_GYD_cplt <- matrix(NA, 5, 3)
colnames(mod_GYD_cplt) <- c("acc", "rmse", "bias")

flds <- createFolds(rownames(phen_GYD), k=5)
save(flds, file="fld_GYD_cmplt_91326.RData")

for (i in seq_along(flds)) {

  # Extract training and testing data for phenotype
  tr_pop <- phen_GYD[-flds[[i]], ]
  ts_pop <- phen_GYD[flds[[i]], ]
  
  # Obtain standardized genotype for training and testing data
  ztr <- zmat[-flds[[i]], ]
  zts <- zmat[flds[[i]], ]
  
  # Perform genomic prediction
  
  gb<-gblup(rsp = "Grain Yield",data = tr_pop,pos= c(T,T,T,T),
                  design =  c(formula(y~1), (formula(paste("~",paste(c("Range", "Row"), collapse = "+"))))) ,G = grm_all$GRM)
  
  gw <- gwas(gb, t(ztr))
  gb <- MTSGP::model_gp(G_mtr=grm_all$GRM, pheno = tr_pop,rsp = "Grain Yield", random=c("Range", "Row"), pos= 'T')
  
  gw <- MTSGP::run_gwas(gb=gb, g=ztr, scale=FALSE)
  
  # Calculate the uhat1 and uhat2 values
  uhat_cv <- zts%*%gw$ghat

  
  # Calculate the correlation between observed phenotype and predicted values for i
  y_pop <- ts_pop$adj_GYD
  mod_GYD_cplt[i, "acc"] <- cor(y_pop, uhat_cv)
  mod_GYD_cplt[i, "rmse"] <- Metrics::rmse(y_pop, uhat_cv)
  mod_GYD_cplt[i, "bias"] <- lm(y_pop~uhat_cv)$coefficients[["uhat_cv"]]
}


mod_GYD_cplt
colMeans(mod_GYD_cplt)

save(mod_GYD_cv1, mod_GYD_cv2, mod_GYD_cv3, mod_GYD_cplt, file="CV_GYD_91326.RData")




