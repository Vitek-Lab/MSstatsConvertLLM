test_that("a field mapped to several columns is scored incorrect", {
  # Both columns are accepted for ProteinName on their own
  trial <- list(tool = "spectronaut", mapping = make_specification(
    c(VALID_COLUMNS, list(ProteinName = "PG.ProteinAccessions"))))
  scores <- score_trial(trial)
  protein <- scores[scores$field == "ProteinName", ]
  expect_identical(protein$predicted, "several columns")
  expect_false(protein$exact_match)
  expect_false(protein$acceptable_match)

  # A repeated entry with the same column is scored on that column
  trial$mapping <- make_specification(
    c(VALID_COLUMNS, list(Intensity = "F.PeakArea")))
  scores <- score_trial(trial)
  expect_identical(scores$predicted[scores$field == "Intensity"], "F.PeakArea")
  expect_true(scores$acceptable_match[scores$field == "Intensity"])
})
