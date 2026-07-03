#!/usr/bin/env Rscript

suppressPackageStartupMessages({
library(Seurat)
library(Matrix)
library(mclust)
library(dplyr)
library(readr)
})

rds_path <- "/Users/alvarofajardo/Desktop/Justin/8 hs/PR8_8h_analysis_output/PR8_8hpi_seurat_20251112-193915.rds"
output_dir <- "/Users/alvarofajardo/Desktop/Justin/8 hs/PR8_8h_analysis_output/Without_percentage_cutoffs"

seu <- readRDS(rds_path)
counts <- GetAssayData(seu, assay="RNA", slot="counts")

viral_genes <- c(
"PR8-PB2","PR8-PB1","PR8-PA",
"PR8-HA","PR8-NP","PR8-NA",
"PR8-M1","PR8-M2","PR8-NS1","PR8-NS2"
)

viral_counts <- counts[viral_genes,,drop=FALSE]

find_cutoff <- function(x){

x <- log10(x+1)

fit <- Mclust(x,G=2,verbose=FALSE)

ord <- order(fit$parameters$mean)

mu <- fit$parameters$mean[ord]
sd <- sqrt(fit$parameters$variance$sigmasq[ord])
pr <- fit$parameters$pro[ord]

mix <- function(z){
pr[1]*dnorm(z,mu[1],sd[1])+
pr[2]*dnorm(z,mu[2],sd[2])
}

cutoff_log10 <- optimize(mix,interval=mu,maximum=FALSE)$minimum

tibble(
cutoff_log10=cutoff_log10,
cutoff_counts=round(10^cutoff_log10-1)
)

}

features <- c(sub("^PR8-","",viral_genes),"total_IAV_UMIs")

results <- bind_rows(lapply(features,function(f){

vals <- if(f=="total_IAV_UMIs"){
Matrix::colSums(viral_counts)
}else{
viral_counts[paste0("PR8-",f),]
}

bind_cols(
tibble(feature=f),
find_cutoff(as.numeric(vals))
)

}))

dir.create(output_dir,showWarnings=FALSE,recursive=TRUE)

write_csv(
results,
file.path(output_dir,"GMM_cutoffs_viral_genes_and_total_IAV_UMIs.csv")
)

print(results)
