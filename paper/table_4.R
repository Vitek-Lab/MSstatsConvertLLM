# table_4.R - Table 4 of the manuscript, the filters proposed for each tool
#
# For each tool, the number of the 12 filter-aware trials per model (see
# paper/filter_proposals.R) that proposed each named filter, then every other
# proposal grouped as "other filters" by its class in
# paper/filter_classification.csv, counting the trials with at least one. A
# named filter also covers a proposed variant only if the variant keeps exactly
# the same rows of the tool output; this was checked on the full outputs and
# the 500-row files. F.ExcludedFromQuantification not_equals TRUE and
# not_equals FALSE, PG.Qvalue <= 0.01 (no value is 0.01), PSM Ambiguity
# not_equals Ambiguous (every PSM is Unambiguous) and PIP PEP <= 0.01 (the
# column is empty) pass; Rank = 1 keeps 431 rows that Search Engine Rank = 1
# drops, so it stays among the other filters.
#
# Run from the root of the repository, with the package installed from this
# checkout or loaded with devtools::load_all():
#   Rscript paper/table_4.R

suppressPackageStartupMessages({
  library(data.table)
  library(MSstatsConvertLLM)
})
source("paper/filter_proposals.R")

MODELS   <- c("llama3.2-3b", "llama3.1-8b", "deepseek-r1-14b", "claude-sonnet")
DATASETS <- c(spectronaut         = "Spectronaut",
              proteome_discoverer = "Proteome Discoverer",
              metamorpheus        = "MetaMorpheus")
CLASSES  <- c("matches converter default",
              "converter option, off by default", "plausible extra",
              "inverted", "unusable value", "no quality basis")

named_filter <- function(tool, filter, column, operation, value) {
  data.table(tool = tool, filter = filter, column = column,
             operation = operation, value = value)
}
NAMED <- rbind(
  named_filter("spectronaut", "F.FrgLossType = noloss", "F.FrgLossType",
               "equals", "noloss"),
  named_filter("spectronaut", "F.ExcludedFromQuantification = FALSE",
               "F.ExcludedFromQuantification", c("equals", "not_equals"),
               c("FALSE", "TRUE")),
  named_filter("spectronaut", "F.ExcludedFromQuantification = TRUE",
               "F.ExcludedFromQuantification", c("equals", "not_equals"),
               c("TRUE", "FALSE")),
  named_filter("spectronaut", "PG.Qvalue below 0.01", "PG.Qvalue",
               c("less_than", "less_than_or_equals"), "0.01"),
  named_filter("proteome_discoverer", "PSM Ambiguity = Unambiguous",
               "PSM.Ambiguity", c("equals", "not_equals"),
               c("Unambiguous", "Ambiguous")),
  named_filter("proteome_discoverer", "Confidence Level = High",
               "Confidence.Level", "equals", "High"),
  named_filter("proteome_discoverer", "Search Engine Rank = 1",
               "Search.Engine.Rank", "equals", "1"),
  named_filter("proteome_discoverer", "Decoy Peptides Matched = 0",
               "Decoy.Peptides.Matched", "equals", "0"),
  named_filter("proteome_discoverer", "IonScore above 20", "IonScore",
               "greater_than", "20"),
  named_filter("metamorpheus", "Decoy Peptide = FALSE", "Decoy.Peptide",
               "equals", "FALSE"),
  named_filter("metamorpheus", "Random RT = FALSE", "Random.RT",
               "equals", "FALSE"),
  named_filter("metamorpheus", "Peak Detection Type = MSMS",
               "Peak.Detection.Type", "equals", "MSMS"),
  named_filter("metamorpheus", "PIP PEP below 0.01 or 0.05", "PIP.PEP",
               c("less_than", "less_than_or_equals", "less_than"),
               c("0.01", "0.01", "0.05"))
)

proposals <- filter_proposals()
key <- c("tool", "column", "operation", "value")
proposals <- merge(proposals, NAMED, by = key, all.x = TRUE)

# Trials out of 12 per model, written 3b / 8b / 14b / Sonnet
trials <- function(rows) {
  n <- unique(rows[, .(model, prompt, rep)])[, .N, by = model]
  counts <- n$N[match(MODELS, n$model)]
  paste(ifelse(is.na(counts), 0L, counts), collapse = " / ")
}

table_4 <- rbindlist(lapply(names(DATASETS), function(t) {
  on_tool <- proposals[tool == t]
  named <- unique(NAMED[tool == t, filter])
  named_rows <- rbindlist(lapply(named, function(f) {
    rows <- on_tool[filter == f]
    data.table(filter = f, class = paste(unique(rows$class), collapse = "; "),
               trials = trials(rows))
  }))
  others <- on_tool[is.na(filter)]
  other_classes <- intersect(c(CLASSES, UNCLASSIFIED), others$class)
  other_rows <- rbindlist(lapply(other_classes, function(k) {
    data.table(filter = "other filters", class = k,
               trials = trials(others[class == k]))
  }))
  cbind(dataset = DATASETS[[t]], rbind(named_rows, other_rows))
}))
setnames(table_4, "trials", "trials 3b / 8b / 14b / Sonnet (of 12)")
fwrite(table_4, "")
