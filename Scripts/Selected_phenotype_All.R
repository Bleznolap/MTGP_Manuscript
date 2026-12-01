library(MTSGP)
source("Manuscript_function.R")

cat("----------------------------------------------------------","\n")
cat("------------------ Selected phenotype --------------------","\n")
cat("--------- Add addititve genetic effect to model ----------","\n")
cat("----------------------------------------------------------","\n\n")

## Load Data


load("~/GRM_complete_All_6426.RData")
dim(grm_all$GRM)

phR<-read_xlsx("~/122_2017_2975_MOESM3_ESM.xlsx",sheet = 1)|>drop_na()
unique_pheno <- phR[!duplicated(phR$Genotype), ]
names(unique_pheno)[1]<-"ID"

# "ID", "Range", "Row", "NDVI", "Plant Height","Biomass", "Maturity", "Grain Yield", "Grain Size (TKW)"


cat("NDVI-------------------", "\n\n")

y_ND <- unique_pheno|>select(c(1:3,7))|>mutate_at("NDVI", as.numeric)|>drop_na()|>mutate_at(c("Range", "Row"), as.factor) |> column_to_rownames(var = "ID")
dim(y_ND)
sum(is.na(y_ND))

gND <- grm_all$GRM[rownames(y_ND), rownames(y_ND)]

fmND <- regress(y_ND$NDVI~1, ~y_ND$Range+y_ND$Row+gND)

shatND <- BLUP(fmND, RE="y_ND$Range")[["Mean"]]
fhatND <- BLUP(fmND, RE="y_ND$Row")[["Mean"]]

gres <- BLUP(fmND, RE="gND")[["Mean"]]
eres <- BLUP(fmND, RE="In")[["Mean"]]
y_ND[,"adj_ND"] <- gres+eres

y2y <- y_ND$NDVI-(fmND$fitted+fmND$Z$`y_ND$Range`%*%shatND+fmND$Z$`y_ND$Row`%*%fhatND)
cat("COR: ", cor(y2y, y_ND$adj_ND), "\n\n")

summary(y_ND)
dim(y_ND)

summ <- function(Trt, n){
    n <- nrow(n)
    min <- min(Trt)
    max <- max(Trt)
    sd <- sd(Trt)
    mean <- mean(Trt)
    median <- median(Trt)
    CV <- (sd/mean)
    cmb <- cbind(n, min, max, sd, mean, median, CV)
return(cmb)
}

cat("Desc Stat-------------------", "\n\n")

summ(y_ND$NDVI, y_ND)

rm(gres, eres, y2y)


cat("-------------------", "\n\n")

cat("Plant height-------------------", "\n\n")

y_PH <- unique_pheno|>select(c(1:3,8))|>mutate_at("Plant Height", as.integer)|>drop_na()|>mutate_at(c("Range", "Row"), as.factor) |> column_to_rownames(var = "ID")
dim(y_PH)
sum(is.na(y_PH))

gPH <- grm_all$GRM[rownames(y_PH), rownames(y_PH)]

fmPH <- regress(y_PH$`Plant Height`~1, ~y_PH$Range+y_PH$Row+gPH)

fhatPH <- BLUP(fmPH, RE="y_PH$Row")[["Mean"]]
shatPH <- BLUP(fmPH, RE="y_PH$Range")[["Mean"]]

gres <- BLUP(fmPH, RE="gPH")[["Mean"]]
eres <- BLUP(fmPH, RE="In")[["Mean"]]
y_PH[,"adj_PH"] <- gres+eres

y2y <- y_PH$`Plant Height`-(fmPH$fitted+fmPH$Z$`y_PH$Range`%*%shatPH+fmPH$Z$`y_PH$Row`%*%fhatPH)
cat("COR: ", cor(y2y, y_PH$adj_PH), "\n\n")

summary(y_PH)
dim(y_PH)

cat("Desc Stat-------------------", "\n\n")

summ(y_PH$`Plant Height`, y_PH)

rm(gres, eres, y2y)

cat("-------------------", "\n\n")

cat("Biomass -------------------", "\n\n")

y_BM <- unique_pheno|>select(c(1:3,13))|>mutate_at("Biomass", as.integer)|>drop_na()|>mutate_at(c("Range", "Row"), as.factor) |> column_to_rownames(var = "ID")
dim(y_BM)
sum(is.na(y_BM))

gBM <- grm_all$GRM[rownames(y_BM), rownames(y_BM)]

fmBM <- regress(y_BM$Biomass~1, ~y_BM$Range+y_BM$Row+gBM)

fhatBM <- BLUP(fmBM, RE="y_BM$Row")[["Mean"]]
shatBM <- BLUP(fmBM, RE="y_BM$Range")[["Mean"]]

gres <- BLUP(fmBM, RE="gBM")[["Mean"]]
eres <- BLUP(fmBM, RE="In")[["Mean"]]
y_BM[,"adj_BM"] <- gres+eres

y2y <- y_BM$Biomass-(fmBM$fitted+fmBM$Z$`y_BM$Range`%*%shatBM+fmBM$Z$`y_BM$Row`%*%fhatBM)
cat("COR: ", cor(y2y, y_BM$adj_BM), "\n\n")
summary(y_BM)
dim(y_BM)

cat("Desc Stat-------------------", "\n\n")

summ(y_BM$Biomass, y_BM)

rm(gres, eres, y2y)

cat("-------------------", "\n\n")

cat("Maturity -------------------", "\n\n")

y_MT <- unique_pheno|>select(c(1:3,15))|>mutate_at("Maturity", as.integer)|>drop_na()|>mutate_at(c("Range", "Row"), as.factor) |> column_to_rownames(var = "ID")
dim(y_MT)
sum(is.na(y_MT))

gMT <- grm_all$GRM[rownames(y_MT), rownames(y_MT)]

fmMT <- regress(y_MT$Maturity~1, ~y_MT$Range+y_MT$Row+gMT)

fhatMT <- BLUP(fmMT, RE="y_MT$Row")[["Mean"]]
shatMT <- BLUP(fmMT, RE="y_MT$Range")[["Mean"]]

gres <- BLUP(fmMT, RE="gMT")[["Mean"]]
eres <- BLUP(fmMT, RE="In")[["Mean"]]
y_MT[,"adj_MT"] <- gres+eres

y2y <- y_MT$Maturity-(fmMT$fitted+fmMT$Z$`y_MT$Range`%*%shatMT+fmMT$Z$`y_MT$Row`%*%fhatMT)
cat("COR: ", cor(y2y, y_MT$adj_MT), "\n\n")
summary(y_MT)
dim(y_MT)

cat("Desc Stat-------------------", "\n\n")

summ(y_MT$Maturity, y_MT)

rm(gres, eres, y2y)


cat("-------------------", "\n\n")

cat("Grain Yield -------------------", "\n\n")

y_GYD <- unique_pheno|>select(c(1:3,16))|>mutate_at("Grain Yield", as.numeric)|>drop_na()|>mutate_at(c("Range", "Row"), as.factor) |> column_to_rownames(var = "ID")
dim(y_GYD)
sum(is.na(y_GYD))

gGYD <- grm_all$GRM[rownames(y_GYD), rownames(y_GYD)]

fmGYD <- regress(y_GYD$`Grain Yield`~1, ~y_GYD$Range+y_GYD$Row+gGYD)

fhatGYD <- BLUP(fmGYD, RE="y_GYD$Row")[["Mean"]]
shatGYD <- BLUP(fmGYD, RE="y_GYD$Range")[["Mean"]]

gres <- BLUP(fmGYD, RE="gGYD")[["Mean"]]
eres <- BLUP(fmGYD, RE="In")[["Mean"]]
y_GYD[,"adj_GYD"] <- gres+eres

y2y <- y_GYD$`Grain Yield`-(fmGYD$fitted+fmGYD$Z$`y_GYD$Range`%*%shatGYD+fmGYD$Z$`y_GYD$Row`%*%fhatGYD)
cat("COR: ", cor(y2y, y_GYD$adj_GYD), "\n\n")
summary(y_GYD)
dim(y_GYD)

cat("Desc Stat-------------------", "\n\n")

summ(y_GYD$`Grain Yield`, y_GYD)

rm(gres, eres, y2y)

cat("-------------------", "\n\n")

cat("Grain Size (TKW) -------------------", "\n\n")

y_TKW <- unique_pheno|>select(c(1:3,18))|>mutate_at("Grain Size (TKW)", as.numeric)|>drop_na()|>mutate_at(c("Range", "Row"), as.factor) |> column_to_rownames(var = "ID")
dim(y_TKW)
sum(is.na(y_TKW))

gTKW <- grm_all$GRM[rownames(y_TKW), rownames(y_TKW)]

fmTKW <- regress(y_TKW$`Grain Size (TKW)`~1, ~y_TKW$Range+y_TKW$Row+gTKW)

fhatTKW <- BLUP(fmTKW, RE="y_TKW$Row")[["Mean"]]
shatTKW <- BLUP(fmTKW, RE="y_TKW$Range")[["Mean"]]

gres <- BLUP(fmTKW, RE="gTKW")[["Mean"]]
eres <- BLUP(fmTKW, RE="In")[["Mean"]]
y_TKW[,"adj_TKW"] <- gres+eres

y2y <- y_TKW$`Grain Size (TKW)`-(fmTKW$fitted+fmTKW$Z$`y_TKW$Range`%*%shatTKW+fmTKW$Z$`y_TKW$Row`%*%fhatTKW)
cat("COR: ", cor(y2y, y_TKW$adj_TKW), "\n\n")
summary(y_TKW)
dim(y_TKW)

cat("Desc Stat-------------------", "\n\n")

summ(y_TKW$`Grain Size (TKW)`, y_TKW)

cat("-------------------", "\n\n")

cat("DONE! -------------------", "\n\n")

save(y_ND, y_PH, y_BM, y_MT, y_GYD, y_TKW, file="selected_pheno_91126.RData")
