test_that("LLMtoMSstatsFormat() stops and lists every problem", {
  specification <- specification_with(
    Run = NULL, PeptideSequence = "PEP.ModifiedSequence",
    Intensity = "R.Condition", ProductCharge = "FG.Charge")
  annotation <- data.table::data.table(Run = c("run_1", "run_2"),
                                       Condition = c("A", "B"),
                                       BioReplicate = c(1, 2))
  error <- expect_error(
    LLMtoMSstatsFormat(example_tool_output(), annotation, specification,
                       use_log_file = FALSE, verbose = FALSE),
    "failed validation")
  problems <- c(
    "Run is not mapped to a column",
    paste("PeptideSequence is mapped to column 'PEP.ModifiedSequence',",
          "which is not in the input"),
    "Intensity is mapped to column 'R.Condition', which is not numeric",
    paste("Column 'FG.Charge' is assigned to 2 fields:",
          "PrecursorCharge, ProductCharge"))
  for (problem in problems) {
    expect_match(conditionMessage(error), problem, fixed = TRUE)
  }
})
