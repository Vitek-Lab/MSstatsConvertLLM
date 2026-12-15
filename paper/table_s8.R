# table_s8.R - Supplementary Table S8, time per trial
#
# For each model, the median and the range of elapsed_sec, the seconds that
# infer_specification() waited for the model, over its 72 trials; then, for
# each dataset, the ratio of deepseek-r1-14b's median to llama3.1-8b's. Times
# and ratios are rounded to two decimals, exact halves to even.
#
# Run from the root of the repository, with the package installed from this
# checkout or loaded with devtools::load_all():
#   Rscript paper/table_s8.R

suppressPackageStartupMessages({
  library(data.table)
  library(MSstatsConvertLLM)
})
source("paper/round_half_even.R")

MODELS   <- c("llama3.2-3b", "llama3.1-8b", "deepseek-r1-14b", "claude-sonnet")
DATASETS <- c(spectronaut         = "Spectronaut",
              proteome_discoverer = "Proteome Discoverer",
              metamorpheus        = "MetaMorpheus")
two_decimals <- function(x) sprintf("%.2f", round_half_even(x, 2))

trials <- readRDS("inst/extdata/raw_trials_benchmark_20261007_163702.rds")
times <- rbindlist(lapply(trials, function(tr) {
  data.table(model = tr$model, tool = tr$tool, elapsed_sec = tr$elapsed_sec)
}))
stopifnot(!anyNA(times$elapsed_sec))

table_s8_models <- times[, .(
  trials     = .N,
  median_sec = two_decimals(median(elapsed_sec)),
  min_sec    = two_decimals(min(elapsed_sec)),
  max_sec    = two_decimals(max(elapsed_sec))
), by = model][match(MODELS, model)]

two_models <- times[model %in% c("llama3.1-8b", "deepseek-r1-14b")]
medians <- dcast(two_models[, .(median_sec = median(elapsed_sec)),
                            by = .(tool, model)],
                 tool ~ model, value.var = "median_sec")
medians <- medians[match(names(DATASETS), tool)]
table_s8_ratio <- medians[, .(
  dataset                      = unname(DATASETS[tool]),
  `llama3.1-8b median_sec`     = two_decimals(`llama3.1-8b`),
  `deepseek-r1-14b median_sec` = two_decimals(`deepseek-r1-14b`),
  ratio = two_decimals(`deepseek-r1-14b` / `llama3.1-8b`)
)]

cat("Time per trial, by model\n")
fwrite(table_s8_models, "")
cat("\nRatio of deepseek-r1-14b's median to llama3.1-8b's, by dataset\n")
fwrite(table_s8_ratio, "")
