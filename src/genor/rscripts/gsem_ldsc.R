# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Amir H. Amanzadi
#
# genor gsem ldsc: GenomicSEM::ldsc on the job GeNor wrote. Usage: Rscript --vanilla gsem_ldsc.R job.json
# Writes ldsc.rds (the covstruc for genor gsem model) and ldsc.json (its matrices) next to the job file.
job <- jsonlite::fromJSON(commandArgs(trailingOnly = TRUE)[1])
suppressPackageStartupMessages(library(GenomicSEM))
setwd(dirname(commandArgs(trailingOnly = TRUE)[1]))
res <- ldsc(traits = job$traits, sample.prev = as.numeric(job$sample_prev),
            population.prev = as.numeric(job$population_prev), ld = job$ld, wld = job$wld,
            trait.names = job$names, sep_weights = TRUE, stand = TRUE, ldsc.log = "genomicsem")
saveRDS(res, "ldsc.rds")
jsonlite::write_json(lapply(res, unclass), "ldsc.json", digits = NA, na = "null", matrix = "rowmajor")
