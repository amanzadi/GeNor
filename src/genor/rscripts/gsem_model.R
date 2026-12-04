# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Amir H. Amanzadi
#
# genor gsem model: GenomicSEM::commonfactor or ::usermodel on a gsem ldsc covstruc.
# Usage: Rscript --vanilla gsem_model.R job.json. Writes parameters.raw.tsv and model.json next to the job
# file; model.json carries the fit table and everything GenomicSEM and lavaan printed or warned.
job <- jsonlite::fromJSON(commandArgs(trailingOnly = TRUE)[1])
suppressPackageStartupMessages(library(GenomicSEM))
setwd(dirname(commandArgs(trailingOnly = TRUE)[1]))
covstruc <- readRDS(job$ldsc)
warns <- character()
printed <- capture.output(fit <- withCallingHandlers(
  if (job$common_factor) commonfactor(covstruc, estimation = job$estimation)
  else usermodel(covstruc, estimation = job$estimation, model = job$model),
  warning = function(w) { warns <<- c(warns, conditionMessage(w)); invokeRestart("muffleWarning") }))
write.table(fit$results, "parameters.raw.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
jsonlite::write_json(list(modelfit = fit$modelfit, printed = printed, warnings = warns), "model.json",
                     digits = NA, na = "null", auto_unbox = TRUE)
