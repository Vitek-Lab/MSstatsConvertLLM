# incorrect_mappings.R - the incorrect mappings behind the Results sentence on
# self-reported scores and alternative candidates
#
# An incorrect mapping names a column, existing or not, that the hand-written
# converter does not accept, or several columns for one field; a field left
# unassigned is not a mapping. For the five essential fields and for all eight,
# over all 288 trials of the first run and over the lean and filter_aware
# trials only, this counts the incorrect mappings, those with a self-reported
# score (confidence) of 0.9 or more, and those whose alternative candidates
# include an accepted column. A field mapped to several columns counts once,
# with the score and candidates of its first entry.
#
# Run from the root of the repository, with the package installed from this
# checkout or loaded with devtools::load_all():
#   Rscript paper/incorrect_mappings.R

suppressPackageStartupMessages({
  library(data.table)
  library(MSstatsConvertLLM)
})

ESSENTIAL <- c("ProteinName", "PeptideSequence", "PrecursorCharge",
               "Run", "Intensity")
SCORE_PROMPTS <- c("lean", "filter_aware")

trials <- readRDS("inst/extdata/raw_trials_benchmark_20261007_163702.rds")
scores <- rbindlist(lapply(trials, function(tr) {
  cbind(data.table(prompt = tr$prompt), score_trial(tr))
}))
incorrect <- scores[acceptable_match == FALSE & !is.na(predicted)]

count_incorrect <- function(fields, prompts) {
  x <- incorrect[field %in% fields & prompt %in% prompts]
  data.table(incorrect            = nrow(x),
             score_0.9_or_more    = sum(x$confidence >= 0.9, na.rm = TRUE),
             accepted_alternative = sum(x$candidate_hit))
}

incorrect_mappings <- rbind(
  data.table(fields = "essential", trials = "all",
             count_incorrect(ESSENTIAL, names(PROMPT_VERSIONS))),
  data.table(fields = "essential", trials = "lean and filter_aware",
             count_incorrect(ESSENTIAL, SCORE_PROMPTS)),
  data.table(fields = "all eight", trials = "all",
             count_incorrect(MSSTATS_FIELDS, names(PROMPT_VERSIONS))),
  data.table(fields = "all eight", trials = "lean and filter_aware",
             count_incorrect(MSSTATS_FIELDS, SCORE_PROMPTS))
)
fwrite(incorrect_mappings, "")
