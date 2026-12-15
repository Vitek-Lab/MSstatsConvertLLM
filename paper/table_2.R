# table_2.R - Table 2 of the manuscript, error-free trials and accuracy
#
# A trial is error-free when validate_specification() finds no problem in its
# conversion specification, checked against the tool output in benchmark_data/
# that the model was shown; LLMtoMSstatsFormat() stops on a specification that
# fails the check. The first half gives, for each prompt and model, the
# proportion of error-free trials, and the second half the proportion of
# correct decisions over the five essential fields among the error-free
# trials. A decision is correct when the chosen column is one that the
# hand-written converter accepts. Each half ends with the mean over the eight
# prompts. Values are rounded to three decimals, exact halves to even. A last
# table lists, for each model and prompt, the datasets with at least one
# error-free trial, and the script then compares the values with those printed
# in the manuscript.
#
# Run from the root of the repository, with the package installed from this
# checkout or loaded with devtools::load_all():
#   Rscript paper/table_2.R

suppressPackageStartupMessages({
  library(data.table)
  library(MSstatsConvertLLM)
})
source("paper/round_half_even.R")

ESSENTIAL <- c("ProteinName", "PeptideSequence", "PrecursorCharge",
               "Run", "Intensity")
MODELS    <- c("llama3.2-3b", "llama3.1-8b", "deepseek-r1-14b", "claude-sonnet")
DATASETS  <- c(spectronaut         = "Spectronaut",
               proteome_discoverer = "Proteome Discoverer",
               metamorpheus        = "MetaMorpheus")
PROMPTS   <- names(PROMPT_VERSIONS)

trials <- readRDS("inst/extdata/raw_trials_benchmark_20261007_163702.rds")

# The tool output that each model was shown, which the conversion
# specifications are checked against.
tools <- unique(vapply(trials, `[[`, "", "tool"))
tool_output <- setNames(lapply(tools, load_test_dataset, source = "benchmark"),
                        tools)

# A conversion runs when validate_specification() finds no problem in the
# conversion specification. Otherwise LLMtoMSstatsFormat() stops.
scored <- rbindlist(lapply(trials, function(tr) {
  ran <- validate_specification(tr$mapping, tool_output[[tr$tool]])$passed
  s <- score_trial(tr)[field %in% ESSENTIAL]
  s[, .(model = tr$model, tool = tr$tool, prompt = tr$prompt, rep = tr$rep,
        field, predicted, acceptable_match, ran = ran)]
}))
trial_ran <- unique(scored[, .(model, tool, prompt, rep, ran)])

# One row per prompt and a column per model, then the mean over the prompts
by_prompt <- function(values) {
  wide <- dcast(values, prompt ~ model, value.var = "value")
  wide <- wide[match(PROMPTS, prompt)]
  wide <- rbind(wide, wide[, c(list(prompt = "average"), lapply(.SD, mean)),
                           .SDcols = MODELS])
  setcolorder(wide, c("prompt", MODELS))
}
error_free <- by_prompt(trial_ran[, .(value = mean(ran)),
                                  by = .(model, prompt)])
accuracy <- by_prompt(scored[ran == TRUE, .(value = mean(acceptable_match)),
                             by = .(model, prompt)])

three_decimals <- function(x) {
  x <- copy(x)
  x[, (MODELS) := lapply(.SD, function(v) {
    sprintf("%.3f", round_half_even(v, 3))
  }), .SDcols = MODELS][]
}
table_2_error_free <- three_decimals(error_free)
table_2_accuracy <- three_decimals(accuracy)

per_dataset <- trial_ran[, .(error_free = sum(ran)),
                         by = .(model, prompt, tool)]
table_2_datasets <- per_dataset[, .(datasets = if (any(error_free > 0)) {
  paste(DATASETS[intersect(names(DATASETS), tool[error_free > 0])],
        collapse = "; ")
} else {
  "none"
}), by = .(model, prompt)][order(match(model, MODELS), match(prompt, PROMPTS))]

cat("Error-free trials\n")
fwrite(table_2_error_free, "")
cat("\nEssential-field accuracy among error-free trials\n")
fwrite(table_2_accuracy, "")
cat("\nDatasets with an error-free trial\n")
fwrite(table_2_datasets, "")

# The values printed in the manuscript: the accuracy for each prompt, and the
# proportion of trials whose conversion ran (the mean of the first half)
paper <- data.table(
  prompt            = c(PROMPTS, "conversion ran"),
  `llama3.2-3b`     = c(0.900, 0.700, 0.800, 0.700, 0.800, 0.800, 0.800, 0.600, 0.500),
  `llama3.1-8b`     = c(0.867, 0.900, 0.900, 0.900, 1.000, 1.000, 0.933, 0.900, 0.750),
  `deepseek-r1-14b` = c(0.867, 0.800, 1.000, 0.800, 0.933, 1.000, 0.933, 0.933, 0.958),
  `claude-sonnet`   = c(1.000, 1.000, 1.000, 1.000, 1.000, 1.000, 1.000, 1.000, 1.000))

here <- rbind(accuracy[prompt %in% PROMPTS],
              error_free[prompt == "average"][, prompt := "conversion ran"])
here[, (MODELS) := lapply(.SD, round_half_even, digits = 3), .SDcols = MODELS]
long <- function(x) melt(x, id.vars = "prompt", variable.name = "model")
differences <- merge(long(here), long(paper), by = c("prompt", "model"),
                     suffixes = c("_here", "_paper"))[
  abs(value_here - value_paper) > 1e-9]
cat("\n")
if (nrow(differences) == 0) {
  cat("Every value matches the manuscript.\n")
} else {
  print(differences)
}
