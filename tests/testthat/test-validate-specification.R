test_that("a valid specification passes", {
  validation <- validate_specification(make_specification(VALID_COLUMNS),
                                       example_tool_output())
  expect_true(validation$passed)
  expect_identical(validation$issues, character(0))

  # Saved specifications hold their entries in a data frame
  as_table <- data.frame(field = names(VALID_COLUMNS),
                         from = unlist(VALID_COLUMNS))
  expect_true(validate_specification(list(mappings = as_table),
                                     example_tool_output())$passed)
})

test_that("each essential field must be mapped", {
  columns <- VALID_COLUMNS
  columns$PrecursorCharge <- "null"
  columns$Run <- NULL
  validation <- validate_specification(make_specification(columns),
                                       example_tool_output())
  expect_false(validation$passed)
  expect_setequal(validation$issues,
                  c("PrecursorCharge is not mapped to a column",
                    "Run is not mapped to a column"))

  # The other fields may stay unmapped
  optional <- specification_with(FragmentIon = NULL, ProductCharge = NULL,
                                 Qvalue = NULL)
  expect_true(validate_specification(optional, example_tool_output())$passed)
})

test_that("every named column must exist in the input", {
  validation <- validate_specification(
    specification_with(PeptideSequence = "PEP.ModifiedSequence"),
    example_tool_output())
  expect_false(validation$passed)
  expect_identical(validation$issues,
                   paste("PeptideSequence is mapped to column",
                         "'PEP.ModifiedSequence', which is not in the input"))

  # Column names are compared after normalize_colname()
  raw_header <- example_tool_output()
  data.table::setnames(raw_header, "R.FileName", "R FileName")
  expect_true(validate_specification(make_specification(VALID_COLUMNS),
                                     raw_header)$passed)
})

test_that("Intensity must be numeric and the charges whole numbers", {
  validation <- validate_specification(
    specification_with(Intensity = "R.Condition",
                       PrecursorCharge = "FG.PrecMz"),
    example_tool_output())
  expect_false(validation$passed)
  expect_setequal(validation$issues, c(
    "Intensity is mapped to column 'R.Condition', which is not numeric",
    paste("PrecursorCharge is mapped to column 'FG.PrecMz',",
          "which does not hold whole numbers")))

  expect_identical(
    validate_specification(specification_with(ProductCharge = "FG.PrecMz"),
                           example_tool_output())$issues,
    paste("ProductCharge is mapped to column 'FG.PrecMz',",
          "which does not hold whole numbers"))

  # Whole numbers stored as doubles are fine
  doubles <- example_tool_output()
  doubles$FG.Charge <- as.numeric(doubles$FG.Charge)
  expect_true(validate_specification(make_specification(VALID_COLUMNS),
                                     doubles)$passed)
})

test_that("a column must not be assigned to two fields", {
  validation <- validate_specification(
    specification_with(ProductCharge = "FG.Charge"), example_tool_output())
  expect_false(validation$passed)
  expect_identical(validation$issues, paste(
    "Column 'FG.Charge' is assigned to 2 fields:",
    "PrecursorCharge, ProductCharge"))

  # A repeated entry of one field counts once, and keys that are not MSstats
  # fields are ignored
  columns <- c(VALID_COLUMNS, list(Intensity = "F.PeakArea",
                                   ProteinGroup = "PG.ProteinGroups"))
  expect_true(validate_specification(make_specification(columns),
                                     example_tool_output())$passed)
})

test_that("a field must not be mapped to two columns", {
  columns <- c(VALID_COLUMNS, list(ProteinName = "R.Condition"))
  validation <- validate_specification(make_specification(columns),
                                       example_tool_output())
  expect_false(validation$passed)
  expect_identical(validation$issues, paste(
    "ProteinName is mapped to 2 columns:",
    "PG.ProteinGroups, R.Condition"))

  # The same column spelled two ways is one column
  columns <- c(VALID_COLUMNS, list(Run = "R FileName"))
  expect_true(validate_specification(make_specification(columns),
                                     example_tool_output())$passed)
})
