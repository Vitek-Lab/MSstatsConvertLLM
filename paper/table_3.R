# table_3.R - Table 3 of the manuscript, the columns the models chose
#
# For each field on which the 288 trials of the first run did not all agree,
# every column that a conversion specification chose, and the hand-written
# converter's default column when no trial chose it. Each row gives the
# converter's verdict (default, accepted or not accepted), the trials per
# model out of the 24 on that dataset, and the self-reported score: the median
# confidence of the lean and filter_aware trials that chose the column, the two
# prompts that do not tell the model which values to use, rounded half up to
# two decimals. A dash marks a row with no column or with no such trial.
# Columns are named as the tools write them; "(none)" is a field left
# unassigned and "several columns" a field mapped to more than one column.
#
# Run from the root of the repository, with the package installed from this
# checkout or loaded with devtools::load_all():
#   Rscript paper/table_3.R

suppressPackageStartupMessages({
  library(data.table)
  library(MSstatsConvertLLM)
})

MODELS   <- c("llama3.2-3b", "llama3.1-8b", "deepseek-r1-14b", "claude-sonnet")
DATASETS <- c(spectronaut         = "Spectronaut",
              proteome_discoverer = "Proteome Discoverer",
              metamorpheus        = "MetaMorpheus")
# The tool outputs the models were shown, as load_test_dataset() reads them
FILES    <- c(spectronaut         = "Puyvelde2022_Spectronaut_Report-001.tsv",
              proteome_discoverer = "PXD005642_PD_input.csv",
              metamorpheus        = "Solivais2024_QuantifiedPeaks.tsv")
SCORE_PROMPTS <- c("lean", "filter_aware")

# Rounds half up, so 0.925 becomes 0.93. The inner round() removes
# floating-point noise such as 0.825 * 100 = 82.49999999999999.
round_half_up <- function(x, digits = 2) {
  floor(round(x * 10^digits, 6) + 0.5) / 10^digits
}

trials <- readRDS("inst/extdata/raw_trials_benchmark_20261007_163702.rds")
scores <- rbindlist(lapply(trials, function(tr) {
  cbind(data.table(model = tr$model, tool = tr$tool, prompt = tr$prompt),
        score_trial(tr))
}))
scores[, choice := fifelse(is.na(predicted), "(none)", predicted)]
scores[, verdict := fifelse(exact_match, "default",
                            fifelse(acceptable_match, "accepted",
                                    "not accepted"))]

# The fields whose choices differed among the 96 trials on a dataset
differed <- scores[, .(choices = uniqueN(choice)), by = .(tool, field)][
  choices > 1, .(tool, field)]

rows <- scores[differed, on = .(tool, field)][, c(
  list(verdict = verdict[1]),
  setNames(lapply(MODELS, function(m) sum(model == m)), MODELS),
  list(score = median(confidence[prompt %in% SCORE_PROMPTS]))),
  by = .(tool, field, choice)]

# The converter's default column, when no trial chose it
norm <- function(x) tolower(gsub("[^a-zA-Z0-9]", "", x))
defaults <- rbindlist(lapply(seq_len(nrow(differed)), function(i) {
  d <- differed[i]
  default <- GOLD_STANDARD[[d$tool]][[d$field]][1]
  chosen <- rows[tool == d$tool & field == d$field, choice]
  if (is.null(default) || norm(default) %in% norm(chosen)) {
    return(NULL)
  }
  data.table(tool = d$tool, field = d$field, choice = default,
             verdict = "default")
}))
rows <- rbind(rows, defaults, fill = TRUE)
for (m in MODELS) {
  set(rows, which(is.na(rows[[m]])), m, 0L)
}

# Column names as the tools write them
raw_names <- unique(rbindlist(lapply(names(FILES), function(tool) {
  raw <- names(fread(file.path("benchmark_data", FILES[[tool]]), nrows = 0))
  data.table(tool = tool, choice = normalize_colname(raw), column = raw)
})), by = c("tool", "choice"))
rows <- merge(rows, raw_names, by = c("tool", "choice"), all.x = TRUE)
rows[is.na(column), column := choice]

rows[, trials := do.call(paste, c(.SD, sep = " / ")), .SDcols = MODELS]
rows[, total := Reduce(`+`, .SD), .SDcols = MODELS]
rows[, score := fifelse(choice == "(none)" | is.na(score), "-",
                        sprintf("%.2f", round_half_up(score)))]
rows <- rows[order(match(tool, names(DATASETS)), match(field, MSSTATS_FIELDS),
                   match(verdict, c("default", "accepted", "not accepted")),
                   -total)]

table_3 <- rows[, .(dataset = unname(DATASETS[tool]), field, column, verdict,
                    `trials 3b / 8b / 14b / Sonnet` = trials,
                    `self-reported score` = score)]
fwrite(table_3, "")
