# table_s9.R - Supplementary Table S9, the proposed filters by class
#
# Each filter proposed in the 12 filter-aware trials per model and tool (see
# paper/filter_proposals.R) is classified by its rule in
# paper/filter_classification.csv: it matches the converter's default, is a
# converter option that is off by default, is a plausible extra filter, is
# inverted, has an unusable value, or has no quality basis. The last three are
# incorrect, and each incorrect rule has a wrong_kind: not a filter column, or
# a wrong filter value. For each model, the table counts the proposals in each
# class and each wrong kind, any proposal whose rule is not in the
# classification, all proposals, and the share of all proposals that is
# incorrect, rounded to three decimals with exact halves to even.
#
# Run from the root of the repository, with the package installed from this
# checkout or loaded with devtools::load_all():
#   Rscript paper/table_s9.R

suppressPackageStartupMessages({
  library(data.table)
  library(MSstatsConvertLLM)
})
source("paper/round_half_even.R")
source("paper/filter_proposals.R")

MODELS      <- c("llama3.2-3b", "llama3.1-8b", "deepseek-r1-14b",
                 "claude-sonnet")
CLASSES     <- c("matches converter default",
                 "converter option, off by default", "plausible extra",
                 "inverted", "unusable value", "no quality basis")
INCORRECT   <- c("inverted", "unusable value", "no quality basis")
WRONG_KINDS <- c("not a filter column", "wrong filter value")

proposals <- filter_proposals()
stopifnot(all(proposals$class %in% c(CLASSES, UNCLASSIFIED)),
          all(proposals[class %in% INCORRECT, wrong_kind] %in% WRONG_KINDS),
          all(proposals[!class %in% INCORRECT, wrong_kind] == ""))

per_model <- function(rows) {
  n <- rows[, .N, by = model]
  counts <- n$N[match(MODELS, n$model)]
  as.list(setNames(as.character(ifelse(is.na(counts), 0L, counts)), MODELS))
}
incorrect <- proposals[class %in% INCORRECT, .N, by = model]
all_rows <- proposals[, .N, by = model]
share <- incorrect$N[match(MODELS, incorrect$model)] /
  all_rows$N[match(MODELS, all_rows$model)]

table_s9 <- rbindlist(c(
  lapply(intersect(c(CLASSES, UNCLASSIFIED), c(CLASSES, proposals$class)),
         function(k) c(list(row = k), per_model(proposals[class == k]))),
  lapply(WRONG_KINDS, function(k) {
    c(list(row = k), per_model(proposals[wrong_kind == k]))
  }),
  list(c(list(row = "all proposals"), per_model(proposals)),
       c(list(row = "share incorrect"),
         as.list(setNames(sprintf("%.3f", round_half_even(share, 3)), MODELS))))
))
fwrite(table_s9, "")
