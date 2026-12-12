#' MSstatsConvertLLM: LLM-guided conversion of tool output to the MSstats format
#'
#' Converts the output of spectral processing tools to the MSstats format with
#' help from a large language model (LLM). A local or hosted LLM proposes a
#' conversion specification (a column mapping and, optionally, a filter
#' selection) from the column names and a few example rows of the tool output
#' ([infer_specification()]). Deterministic code then checks the specification
#' ([validate_specification()]) and applies it to the full output
#' ([LLMtoMSstatsFormat()]), with the same MSstatsConvert preprocessing as the
#' hand-written converters. The package also includes a harness
#' ([run_benchmark_trial()], [score_trial()], [print_scorecard()]) that
#' benchmarks models and prompts against a gold standard taken from the
#' hand-written converters.
#'
#' @keywords internal
#' @import data.table
#' @importFrom jsonlite fromJSON toJSON
#' @importFrom utils head
"_PACKAGE"

# data.table uses non-standard evaluation, so the column names referenced bare
# inside `[...]` would otherwise trip R CMD check's "no visible binding" note.
utils::globalVariables(c(
  ".", "Intensity", "PrecursorCharge", "ProductCharge", "Qvalue",
  "PeptideSequence", "ProteinName", "Run", "N"
))
