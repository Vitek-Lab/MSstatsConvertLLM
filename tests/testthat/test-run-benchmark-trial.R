test_that("run_benchmark_trial() records the source of its input file", {
  skip_if_not(utils::packageVersion("testthat") >= "3.1.7")
  local_mocked_bindings(infer_specification = function(...) {
    structure(make_specification(VALID_COLUMNS), elapsed_sec = 0.1)
  })
  trial <- run_benchmark_trial("llama3.1-8b", "spectronaut", source = "fixture")
  expect_identical(trial$source, "fixture")
})
