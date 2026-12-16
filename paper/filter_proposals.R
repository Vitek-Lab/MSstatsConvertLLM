# filter_proposals.R - the filters proposed in the filter-aware trials, each
# with the class of its rule in paper/filter_classification.csv
#
# The 12 filter-aware trials per model and tool are the four filter-aware
# prompts, three repeats each. The first run (benchmark 20261007_163702)
# holds the filter_aware and constrained_filter trials; its
# constrained_filter_v2 and v3 trials proposed no filters, and those two
# prompts were rerun on 18 Oct (benchmark 20261018_200144). Each proposal is
# joined to its rule by tool, column, operation and value; the classification
# writes an empty value as "(empty)", and a proposal whose value is null (the
# string "null", or a JSON null, which the CSV holds as an empty field) counts
# as empty. A proposal without a rule is reported and kept with the class
# "not in the classification"; a rule whose count differs from its
# `proposals` column is reported.

UNCLASSIFIED <- "not in the classification"

FILTER_RUNS <- list(
  "results/filters_benchmark_20261007_163702.csv" =
    c("filter_aware", "constrained_filter"),
  "results/filters_benchmark_20261018_200144.csv" =
    c("constrained_filter_v2", "constrained_filter_v3")
)

filter_proposals <- function(runs = FILTER_RUNS,
                             rules_file = "paper/filter_classification.csv") {
  proposals <- rbindlist(lapply(names(runs), function(path) {
    fread(path, colClasses = "character")[prompt %in% runs[[path]]]
  }))
  proposals[is.na(value) | value == "null", value := ""]
  rules <- fread(rules_file, colClasses = "character")
  rules[value == "(empty)", value := ""]
  key <- c("tool", "column", "operation", "value")
  classes <- rules[, c(key, "class", "wrong_kind"), with = FALSE]
  joined <- merge(proposals, classes, by = key, all.x = TRUE)

  unjoined <- joined[is.na(class)]
  if (nrow(unjoined) > 0) {
    message(nrow(unjoined), " proposals have no rule in ", rules_file, ":")
    print(unjoined[, .N, by = c(key, "model")])
  }
  joined[is.na(class), `:=`(class = UNCLASSIFIED, wrong_kind = "")]
  counted <- merge(rules[, c(key, "proposals"), with = FALSE],
                   joined[, .(counted = .N), by = key],
                   by = key, all.x = TRUE)
  counted[is.na(counted), counted := 0L]
  differ <- counted[as.integer(proposals) != counted]
  if (nrow(differ) > 0) {
    message(nrow(differ),
            " rules count differently from their proposals column:")
    print(differ)
  }
  joined[]
}
