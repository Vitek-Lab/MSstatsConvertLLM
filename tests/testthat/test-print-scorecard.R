# Prints the scorecard of `trial` with MSSTATS_BENCHMARK_DATA set to `dir`
scorecard_with_data_dir <- function(trial, dir) {
  old <- Sys.getenv("MSSTATS_BENCHMARK_DATA", unset = NA)
  Sys.setenv(MSSTATS_BENCHMARK_DATA = dir)
  on.exit(if (is.na(old)) {
    Sys.unsetenv("MSSTATS_BENCHMARK_DATA")
  } else {
    Sys.setenv(MSSTATS_BENCHMARK_DATA = old)
  })
  utils::capture.output(print_scorecard(score_trial(trial), trial))
}

# A trial whose stored check passed, although FG.Charge serves two fields
stale_trial <- function() {
  list(model = "llama3.1-8b", tool = "spectronaut", prompt = "lean",
       elapsed_sec = 1, source = "benchmark",
       mapping = specification_with(ProductCharge = "FG.Charge"),
       validation = list(passed = TRUE, issues = character(0)))
}

test_that("print_scorecard() checks the specification again", {
  dir <- tempfile("benchmark_data")
  dir.create(dir)
  data.table::fwrite(example_tool_output(), sep = "\t",
                     file.path(dir, "Puyvelde2022_Spectronaut_Report-001.tsv"))
  output <- scorecard_with_data_dir(stale_trial(), dir)
  expect_true(any(grepl("Column 'FG.Charge' is assigned to 2 fields", output,
                        fixed = TRUE)))
  expect_false(any(grepl("All post-hoc checks passed", output, fixed = TRUE)))
})

test_that("print_scorecard() leaves the check out without the tool output", {
  trial <- stale_trial()
  trial$validation <- list(passed = FALSE, issues = "a stored issue")
  output <- scorecard_with_data_dir(trial, tempfile("missing"))
  expect_false(any(grepl("stored issue", output, fixed = TRUE)))
  expect_false(any(grepl("Validation issues|post-hoc checks", output)))
})

test_that("print_scorecard() leaves the check out without a recorded source", {
  dir <- tempfile("benchmark_data")
  dir.create(dir)
  data.table::fwrite(example_tool_output(), sep = "\t",
                     file.path(dir, "Puyvelde2022_Spectronaut_Report-001.tsv"))
  trial <- stale_trial()
  trial$source <- NULL
  output <- scorecard_with_data_dir(trial, dir)
  expect_false(any(grepl("Validation issues|post-hoc checks", output)))
})
