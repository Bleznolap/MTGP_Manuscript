pkgs <- c("tidyverse", "readxl", "data.table","regress","knitr",
            "kableExtra", "magrittr", "ggplot2","GGally","ggcorrplot",
            "ggpubr", "flextable", "Metrics", "cowplot", "skimr", "caret",
            "devtools", "readr", "Matrix", "gwaR", "rrBLUP", "flextable",
            "Rcpp","qqman","Hmisc","Matrix", "caret")

for (i in seq_along(pkgs)){
    pkg <- as.character(pkgs[[i]])
    tryCatch(if(pkg%in%rownames(installed.packages())){
        #cat("Available:", pkg, "\n")
        suppressPackageStartupMessages(library(pkg, character.only = TRUE))
        #cat("Package loaded:", pkg,"\n")
    }
    else{
        #cat("Not available:",pkg,">> now installing...", "\n")
        install.packages(pkg, repos =  "https://cloud.r-project.org")
        cat("Now available:", pkg, "\n")
        suppressPackageStartupMessages(library(pkg, character.only = TRUE))
        #cat("Package loaded:", pkg,"\n")
    }
    )
}

version