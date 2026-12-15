# ============================================================
# benchmark.R — Run a single benchmark trial
# ============================================================

# Prompts that ask for filter discovery. Each needs the output type with a
# filters field. Listed once so the two places that check it stay in step.
FILTER_PROMPTS <- c("filter_aware", "constrained_filter",
                    "constrained_filter_v2", "constrained_filter_v3")

# ------------------------------------------------------------------
# Create a chat object for a given model key
# ------------------------------------------------------------------

#' Create an `ellmer` chat object for a registered model
#'
#' @param model_key Key into [MODEL_REGISTRY].
#' @return An `ellmer` chat object configured for the model's provider.
#' @details Requires the optional `ellmer` package.
#' @export
create_chat <- function(model_key) {
  if (!requireNamespace("ellmer", quietly = TRUE)) {
    stop("The 'ellmer' package is required for live inference. ",
         "Install it with install.packages('ellmer').", call. = FALSE)
  }

  spec <- MODEL_REGISTRY[[model_key]]
  if (is.null(spec)) {
    stop("Unknown model: ", model_key,
         "\nAvailable: ", paste(names(MODEL_REGISTRY), collapse = ", "))
  }

  if (spec$provider == "ollama") {
    ellmer::chat_ollama(
      model = spec$model,
      base_url = .ollama_url(),
      params = ellmer::params(
        format      = "json",
        temperature = 0,
        top_p       = 1,
        seed        = 1,
        num_ctx     = 4096,
        num_predict = -1
      )
    )
  } else if (spec$provider == "anthropic") {
    ellmer::chat_anthropic(
      model = spec$model,
      params = ellmer::params(max_tokens  = 4096)
    )
  } else {
    stop("Unknown provider: ", spec$provider)
  }
}

# ------------------------------------------------------------------
# Infer a conversion specification for any table of tool output
# ------------------------------------------------------------------

#' Infer an MSstats conversion specification for a table of tool output
#'
#' Builds the data preview, asks a model to map the columns onto the MSstats
#' schema, and returns the parsed conversion specification. This is the step
#' [run_benchmark_trial()] performs, without the benchmark bookkeeping: call it
#' directly on the output of a tool that has no converter of its own, then pass
#' the result to [LLMtoMSstatsFormat()].
#'
#' @param data A data frame of raw tool output. Only its column names and the
#'   first `n_preview` rows are sent to the model.
#' @param model_key Key into [MODEL_REGISTRY] (e.g. `"llama3.1-8b"`).
#' @param prompt_key One of `names(PROMPT_VERSIONS)` (e.g. `"lean"`,
#'   `"constrained"`, `"constrained_filter"`).
#' @param acquisition `"DIA"`, `"DDA"`, or `NULL` to let the model guess.
#' @param n_preview Number of rows to include in the data preview.
#' @param allow_transforms Enable packed-column transform detection.
#' @param use_structured Use `chat_structured()` (`TRUE`) or raw `chat()`
#'   (`FALSE`).
#' @return The parsed conversion specification: a list with `mappings`,
#'   `confidence`, `notes` and `warnings`, plus `filters` for a filter-aware
#'   prompt. This is the object [run_benchmark_trial()] returns as its `mapping`
#'   element and the one [LLMtoMSstatsFormat()] takes as `specification`. How long
#'   the model took is attached as the `elapsed_sec` attribute.
#' @details Requires the optional `ellmer` package and a running model backend
#'   (e.g. Ollama).
#' @export
infer_specification <- function(data,
                                model_key,
                                prompt_key = "constrained",
                                acquisition = NULL,
                                n_preview = 3,
                                allow_transforms = FALSE,
                                use_structured = TRUE) {

  preview <- make_json_preview(data, n_rows = n_preview)
  system_prompt <- PROMPT_VERSIONS[[prompt_key]]
  user_prompt   <- build_user_prompt(preview, acquisition = acquisition,
                                     allow_transforms = allow_transforms)

  # Create fresh chat with system prompt
  chat <- create_chat(model_key)
  chat$set_system_prompt(system_prompt)

  # Run inference with timing
  t0 <- Sys.time()

  # Pick the right structured type based on prompt and transforms
  has_filters <- prompt_key %in% FILTER_PROMPTS
  result_type <- .select_mapping_type(has_filters, allow_transforms)

  if (use_structured) {
    result <- tryCatch(
      chat$chat_structured(user_prompt, type = result_type, convert = TRUE),
      error = function(e) {
        message("  [WARN] chat_structured failed: ", e$message)
        message("  [INFO] Falling back to raw chat()")
        NULL
      }
    )

    # Fallback: raw chat + manual parse
    if (is.null(result)) {
      chat2 <- create_chat(model_key)
      chat2$set_system_prompt(system_prompt)
      raw_text <- chat2$chat(user_prompt)
      result <- tryCatch(
        jsonlite::fromJSON(raw_text, simplifyVector = FALSE),
        error = function(e) {
          message("  [WARN] JSON parse failed: ", e$message)
          list(mappings = list(), raw_response = raw_text)
        }
      )
    }
  } else {
    raw_text <- chat$chat(user_prompt)
    result <- tryCatch(
      jsonlite::fromJSON(raw_text, simplifyVector = FALSE),
      error = function(e) {
        message("  [WARN] JSON parse failed: ", e$message)
        list(mappings = list(), raw_response = raw_text)
      }
    )
  }

  elapsed <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  attr(result, "elapsed_sec") <- round(elapsed, 2)
  result
}

# ------------------------------------------------------------------
# Run one benchmark trial
# ------------------------------------------------------------------

#' Run one schema-inference trial
#'
#' Loads a tool's test dataset, builds the prompt, queries a local model, and
#' returns the parsed conversion specification together with validation and
#' timing metadata.
#' Requires the optional `ellmer` package and a running model backend
#' (e.g. Ollama).
#'
#' @param model_key Key into [MODEL_REGISTRY] (e.g. `"llama3.1-8b"`).
#' @param tool_name Key into [GOLD_STANDARD] / [load_test_dataset()].
#' @param prompt_key One of `names(PROMPT_VERSIONS)` (e.g. `"lean"`,
#'   `"constrained"`, `"constrained_filter"`).
#' @param acquisition `"DIA"`, `"DDA"`, or `NULL` to let the model guess.
#' @param allow_transforms Enable packed-column transform detection.
#' @param n_preview Number of rows to include in the data preview.
#' @param source `"fixture"` or `"benchmark"`, passed to [load_test_dataset()].
#' @param use_structured Use `chat_structured()` (`TRUE`) or raw `chat()`
#'   (`FALSE`).
#' @return A list with `model`, `tool`, `prompt`, `mapping` (the parsed
#'   conversion specification), `validation`, `elapsed_sec`, `timestamp`, and
#'   `source`, which with `tool` names the input file.
#' @export
run_benchmark_trial <- function(model_key,
                                tool_name,
                                prompt_key = "constrained",
                                acquisition = NULL,
                                allow_transforms = FALSE,
                                n_preview  = 3,
                                use_structured = TRUE,
                                source = "fixture") {
  
  # Load the data, then infer the conversion specification. The model call is
  # timed inside infer_specification(), which attaches the time as an attribute;
  # it is moved to elapsed_sec so that `mapping` holds the bare specification.
  df <- load_test_dataset(tool_name, source = source)
  result <- infer_specification(df, model_key, prompt_key,
                                acquisition      = acquisition,
                                n_preview        = n_preview,
                                allow_transforms = allow_transforms,
                                use_structured   = use_structured)
  elapsed <- attr(result, "elapsed_sec")
  attr(result, "elapsed_sec") <- NULL

  # Post-hoc validation
  validation <- validate_specification(result, df)
  
  list(
    model       = model_key,
    tool        = tool_name,
    prompt      = prompt_key,
    # The specification is stored as `mapping`, the name used by the 288 saved
    # trials in inst/extdata, so that score_trial() and downstream.R still read
    # them.
    mapping     = result,
    validation  = validation,
    elapsed_sec = round(elapsed, 2),
    timestamp   = Sys.time(),
    source      = source
  )
}

# ------------------------------------------------------------------
# Check a conversion specification against the tool output
# ------------------------------------------------------------------

# The fields that a conversion cannot do without.
ESSENTIAL_FIELDS <- c("ProteinName", "PeptideSequence", "PrecursorCharge",
                      "Run", "Intensity")

#' Check a conversion specification against the tool output
#'
#' Checks that each essential field (ProteinName, PeptideSequence,
#' PrecursorCharge, Run and Intensity) is mapped to a column, that every
#' column the conversion specification names exists in `input`, that the
#' Intensity column is numeric and the PrecursorCharge and ProductCharge
#' columns hold whole numbers, that no column is assigned to two fields, and
#' that no field is mapped to two columns. Column names are compared after
#' [normalize_colname()]. Only the fields in [MSSTATS_FIELDS] are checked, and
#' repeated entries of a field with the same column count once. Every problem
#' found is reported.
#'
#' [LLMtoMSstatsFormat()] runs this check first and stops if it fails.
#'
#' @param specification A parsed conversion specification (with a
#'   `$mappings` element).
#' @param input A data frame of the tool output that the specification is
#'   applied to.
#' @return A list with `passed` (logical) and `issues` (character vector, one
#'   element per problem).
#' @export
validate_specification <- function(specification, input) {
  if (!is.data.frame(input)) {
    stop("input must be a data frame of the tool output.", call. = FALSE)
  }
  pairs <- .mappedColumns(specification)
  found <- .matchColumns(pairs$column, names(input))
  issues <- character(0)

  # Each essential field is mapped
  for (field in setdiff(ESSENTIAL_FIELDS, pairs$field)) {
    issues <- c(issues, sprintf("%s is not mapped to a column", field))
  }

  # Every named column exists in the input
  for (i in which(is.na(found))) {
    issues <- c(issues, sprintf(
      "%s is mapped to column '%s', which is not in the input",
      pairs$field[i], pairs$column[i]))
  }

  # The Intensity column is numeric and the charge columns hold whole numbers
  for (i in which(!is.na(found))) {
    values <- input[[found[i]]]
    if (pairs$field[i] == "Intensity" && !is.numeric(values)) {
      issues <- c(issues, sprintf(
        "Intensity is mapped to column '%s', which is not numeric", found[i]))
    }
    if (pairs$field[i] %in% c("PrecursorCharge", "ProductCharge") &&
        !.isWholeNumber(values)) {
      issues <- c(issues, sprintf(
        "%s is mapped to column '%s', which does not hold whole numbers",
        pairs$field[i], found[i]))
    }
  }

  # No column is assigned to two fields
  column_key <- ifelse(is.na(found), normalize_colname(pairs$column), found)
  for (column in unique(column_key)) {
    fields <- unique(pairs$field[column_key == column])
    if (length(fields) > 1) {
      issues <- c(issues, sprintf(
        "Column '%s' is assigned to %d fields: %s",
        column, length(fields), paste(fields, collapse = ", ")))
    }
  }

  # No field is mapped to two columns
  for (field in unique(pairs$field)) {
    columns <- unique(column_key[pairs$field == field])
    if (length(columns) > 1) {
      issues <- c(issues, sprintf(
        "%s is mapped to %d columns: %s",
        field, length(columns), paste(columns, collapse = ", ")))
    }
  }

  list(passed = length(issues) == 0, issues = issues)
}

# The field-column pairs that a specification maps, for the fields in
# MSSTATS_FIELDS only, each pair once.
.mappedColumns <- function(specification) {
  mappings <- specification$mappings
  if (is.data.frame(mappings)) {
    mappings <- lapply(seq_len(nrow(mappings)),
                       function(i) as.list(mappings[i, ]))
  }
  mapped <- Filter(function(m) {
    isTRUE(m[["field"]] %in% MSSTATS_FIELDS) && !.isUnmapped(m[["from"]])
  }, mappings)
  entry <- function(m, name) as.character(m[[name]])
  unique(data.frame(
    field  = vapply(mapped, entry, character(1), name = "field"),
    column = vapply(mapped, entry, character(1), name = "from"),
    stringsAsFactors = FALSE
  ))
}

# The input's own name for each column, matched after normalize_colname(), or
# NA where the input has no such column.
.matchColumns <- function(columns, available) {
  available[match(normalize_colname(columns), normalize_colname(available))]
}

# TRUE when every value present is a whole number.
.isWholeNumber <- function(values) {
  is.numeric(values) && all(values == round(values), na.rm = TRUE)
}

# ------------------------------------------------------------------
# Score a single trial against the gold standard
# ------------------------------------------------------------------

#' Score a trial against the gold standard
#'
#' Each field is scored on its first entry in the conversion specification. A
#' field mapped to two or more different columns is recorded as the choice
#' `"several columns"` and scored incorrect; its confidence and candidates
#' still come from its first entry.
#'
#' @param trial_result A list returned by [run_benchmark_trial()].
#' @return A `data.table` with one row per MSstats field: `field`, `predicted`,
#'   `expected`, `n_acceptable`, `exact_match`, `acceptable_match`,
#'   `candidate_hit`, `confidence`, `has_candidates`, `n_candidates`.
#' @export
score_trial <- function(trial_result) {
  tool <- trial_result$tool
  truth <- GOLD_STANDARD[[tool]]
  
  if (is.null(truth)) {
    stop("No gold standard for tool: ", tool)
  }
  
  mappings_raw <- trial_result$mapping$mappings
  
  # Normalize to list-of-lists regardless of what chat_structured returned
  if (is.data.frame(mappings_raw)) {
    mappings <- lapply(seq_len(nrow(mappings_raw)), function(i) as.list(mappings_raw[i, ]))
  } else if (is.list(mappings_raw) && !is.null(names(mappings_raw))) {
    # Single mapping returned as a named list instead of list-of-lists
    mappings <- list(mappings_raw)
  } else {
    mappings <- mappings_raw
  }
  
  # A field mapped to two or more different columns is the choice "several
  # columns", scored incorrect, as validate_specification() rejects it.
  pairs <- .mappedColumns(list(mappings = mappings))
  several <- function(field) {
    length(unique(normalize_colname(pairs$column[pairs$field == field]))) > 1
  }

  rows <- lapply(MSSTATS_FIELDS, function(field) {
    # Find this field in the LLM output
    entry <- NULL
    for (m in mappings) {
      if (identical(m$field, field) || identical(m[["field"]], field)) {
        entry <- m
        break
      }
    }
    
    raw_from   <- entry[["from"]]
    if (length(raw_from) > 1) raw_from <- raw_from[1]
    predicted  <- if (is.null(raw_from) || is.na(raw_from) || 
                      raw_from == "" || tolower(raw_from) == "null") {
      NA_character_
    } else {
      raw_from
    }
    is_several <- several(field)
    if (is_several) {
      predicted <- "several columns"
    }
    # The gold standard may be NULL, a single string, or a character vector
    # (first element = primary, rest = acceptable alternates)
    accepted   <- truth[[field]]
    accepted   <- if (is.null(accepted)) character(0) else accepted
    expected   <- if (length(accepted) == 0) NA_character_ else accepted[1]
    confidence <- if (!is.null(entry[["confidence"]])) entry[["confidence"]] else NA_real_

    norm <- function(x) tolower(gsub("[^a-zA-Z0-9]", "", x))

    # Exact = matches primary expected name
    exact <- if (is_several) {
      FALSE
    } else if (is.na(predicted) && is.na(expected)) {
      TRUE
    } else if (is.na(predicted) || is.na(expected)) {
      FALSE
    } else {
      norm(predicted) == norm(expected)
    }

    # Acceptable = matches any element of the gold-standard vector
    acceptable <- if (is_several) {
      FALSE
    } else if (is.na(predicted) && length(accepted) == 0) {
      TRUE
    } else if (is.na(predicted) || length(accepted) == 0) {
      FALSE
    } else {
      norm(predicted) %in% norm(accepted)
    }
    
    # Candidates may be a data.frame or list-of-lists
    cands <- entry[["candidates"]]
    n_candidates <- if (is.null(cands)) 0L
                    else if (is.data.frame(cands)) nrow(cands)
                    else length(cands)
    has_candidates <- n_candidates > 0L
    
    candidate_hit <- FALSE
    if (!acceptable && has_candidates && length(accepted) > 0) {
      if (is.data.frame(cands)) {
        cand_names <- cands$from
      } else {
        cand_names <- sapply(cands, function(c) c[["from"]])
      }
      candidate_hit <- any(norm(cand_names) %in% norm(accepted))
    }
    
    data.table(
      field            = field,
      predicted        = predicted,
      expected         = expected,
      n_acceptable     = length(accepted),
      exact_match      = exact,
      acceptable_match = acceptable,
      candidate_hit    = candidate_hit,
      confidence       = confidence,
      has_candidates   = has_candidates,
      n_candidates     = n_candidates
    )
  })
  
  rbindlist(rows)
}

# ------------------------------------------------------------------
# Pretty-print a scored trial
# ------------------------------------------------------------------

#' Pretty-print a scored trial to the console
#'
#' The conversion specification is checked again with
#' [validate_specification()] against the trial's tool output, read with
#' [load_test_dataset()] from the `source` the trial records. When the trial
#' records no source, or its file cannot be read, no check is shown. The check
#' stored in the trial is never shown.
#'
#' @param scores A `data.table` returned by [score_trial()].
#' @param trial_result The list returned by [run_benchmark_trial()].
#' @return `scores`, invisibly.
#' @export
print_scorecard <- function(scores, trial_result) {
  cat("\n", strrep("=", 60), "\n")
  cat(sprintf("Model: %-25s  Prompt: %s\n",
              trial_result$model, trial_result$prompt))
  cat(sprintf("Tool:  %-25s  Time:   %.1fs\n",
              trial_result$tool, trial_result$elapsed_sec))
  cat(strrep("-", 60), "\n")
  
  for (i in seq_len(nrow(scores))) {
    r <- scores[i]
    status <- if (r$exact_match) "\u2705"
              else if (r$acceptable_match) "\U0001f7e2"
              else if (r$candidate_hit) "\U0001f7e1"
              else "\u274c"
    expected_str <- if (is.na(r$expected)) {
      "(null)"
    } else if (r$n_acceptable > 1) {
      sprintf("%s (+%d alt)", r$expected, r$n_acceptable - 1L)
    } else {
      r$expected
    }
    cat(sprintf("  %s %-17s  predicted=%-25s expected=%s\n",
                status, r$field,
                ifelse(is.na(r$predicted), "(null)", r$predicted),
                expected_str))
  }
  
  cat(strrep("-", 60), "\n")
  cat(sprintf("  Strict:     %d/%d (%.0f%%)   primary-only matches\n",
              sum(scores$exact_match), nrow(scores),
              mean(scores$exact_match) * 100))
  cat(sprintf("  Acceptable: %d/%d (%.0f%%)   primary or alternate\n",
              sum(scores$acceptable_match), nrow(scores),
              mean(scores$acceptable_match) * 100))
  cat(sprintf("  Candidate recovery: %d\n", sum(scores$candidate_hit)))
  
  # Check the specification again against the trial's recorded tool output;
  # the check stored in the trial may predate the current rules
  v <- NULL
  if (!is.null(trial_result$source)) {
    v <- tryCatch(
      validate_specification(trial_result$mapping,
                             load_test_dataset(trial_result$tool,
                                               trial_result$source)),
      error = function(e) NULL)
  }
  if (!is.null(v) && !v$passed) {
    cat(sprintf("  \u26a0\ufe0f  Validation issues (%d):\n", length(v$issues)))
    for (issue in v$issues) {
      cat("     ", issue, "\n")
    }
  } else if (!is.null(v) && v$passed) {
    cat("  \u2705 All post-hoc checks passed\n")
  }
  
  # Show filter results if this was a filter-aware prompt
  if (trial_result$prompt %in% FILTER_PROMPTS) {
    predicted_filters <- trial_result$mapping$filters
    if (is.data.frame(predicted_filters)) {
      predicted_filters <- lapply(
        seq_len(nrow(predicted_filters)),
        function(i) as.list(predicted_filters[i, ])
      )
    }
    if (is.null(predicted_filters)) predicted_filters <- list()
    
    cat(strrep("-", 60), "\n")
    cat(sprintf("  Discovered filters (%d):\n", length(predicted_filters)))
    if (length(predicted_filters) == 0) {
      cat("    (none)\n")
    } else {
      for (f in predicted_filters) {
        cat(sprintf("    keep rows where %s %s %s  (conf=%.2f)\n",
                    f[["column"]], f[["operation"]], f[["value"]],
                    as.numeric(f[["confidence"]])))
        cat(sprintf("      %s\n", f[["description"]]))
      }
    }
  }
  cat(strrep("=", 60), "\n\n")
  
  invisible(scores)
}