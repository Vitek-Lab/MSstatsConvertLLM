# table_s7.R - Supplementary Table S7, mapping accuracy in detail
#
# Panel (a) gives, for each prompt and model, the exact-match rate (the strict
# match of score_trial()) and the accuracy (its acceptable match) over all
# eight fields, pooled over the three datasets and three repeats. Panel (b)
# gives, for each dataset and model, the accuracy over the five essential
# fields, pooled over the eight prompts and three repeats. Both count only the
# trials whose conversion specification passed validate_specification(),
# checked against the tool output in benchmark_data/. Values are rounded to
# three decimals, exact halves to even, and a dash marks a cell without such
# a trial.
#
# Run from the root of the repository, with the package installed from this
# checkout or loaded with devtools::load_all():
#   Rscript paper/table_s7.R

suppressPackageStartupMessages({
  library(data.table)
  library(MSstatsConvertLLM)
})
source("paper/round_half_even.R")

MODELS    <- c("llama3.2-3b", "llama3.1-8b", "deepseek-r1-14b", "claude-sonnet")
DATASETS  <- c(spectronaut         = "Spectronaut",
               proteome_discoverer = "Proteome Discoverer",
               metamorpheus        = "MetaMorpheus")
ESSENTIAL <- c("ProteinName", "PeptideSequence", "PrecursorCharge",
               "Run", "Intensity")
TRIAL     <- c("model", "tool", "prompt", "rep")

# Both panels, from per-field scores (one row per trial and field) and the
# validation status of each trial (a logical column `passed`)
table_s7 <- function(scores, status) {
  kept <- merge(scores, status[passed == TRUE, TRIAL, with = FALSE], by = TRIAL)
  fmt <- function(x) {
    fifelse(is.na(x), "-", sprintf("%.3f", round_half_even(x, 3)))
  }

  a <- kept[, .(exact = mean(exact_match), accuracy = mean(acceptable_match)),
            by = .(prompt, model)]
  panel_a <- data.table(prompt = names(PROMPT_VERSIONS))
  for (m in MODELS) {
    cells <- a[model == m][match(panel_a$prompt, prompt)]
    panel_a[, (paste(m, "exact")) := fmt(cells$exact)]
    panel_a[, (paste(m, "accuracy")) := fmt(cells$accuracy)]
  }

  b <- kept[field %in% ESSENTIAL, .(accuracy = mean(acceptable_match)),
            by = .(tool, model)]
  panel_b <- data.table(dataset = unname(DATASETS))
  for (m in MODELS) {
    cells <- b[model == m][match(names(DATASETS), tool)]
    panel_b[, (m) := fmt(cells$accuracy)]
  }
  list(a = panel_a, b = panel_b)
}

trials <- readRDS("inst/extdata/raw_trials_benchmark_20261007_163702.rds")
tools <- unique(vapply(trials, `[[`, "", "tool"))
tool_output <- setNames(lapply(tools, load_test_dataset, source = "benchmark"),
                        tools)
trial_key <- function(tr) {
  data.table(model = tr$model, tool = tr$tool, prompt = tr$prompt, rep = tr$rep)
}
scores <- rbindlist(lapply(trials, function(tr) {
  cbind(trial_key(tr), score_trial(tr))
}))
status <- rbindlist(lapply(trials, function(tr) {
  cbind(trial_key(tr), passed = validate_specification(
    tr$mapping, tool_output[[tr$tool]])$passed)
}))

table_s7_panels <- table_s7(scores, status)
cat("Panel (a)\n")
fwrite(table_s7_panels$a, "")
cat("\nPanel (b)\n")
fwrite(table_s7_panels$b, "")
