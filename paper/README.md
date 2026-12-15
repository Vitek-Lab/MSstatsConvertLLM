# Reproducing the benchmark of the manuscript

This directory is not part of the package. It shows how to reproduce Tables 2
and 3, the counts of incorrect mappings, the downstream figure and
Supplementary Table S7 of the manuscript from the saved results in
`inst/extdata`, and how to rerun the benchmark. Tables 2, 3 and S7 also need
the tool outputs in `benchmark_data/`: the conversion specifications are
checked against them, and Table 3 takes its column names from them. Run the
code from the root of the repository, with the package installed or loaded
with `devtools::load_all()`. The saved results need no language model, API key
or network connection.

```r
library(MSstatsConvertLLM)
library(data.table)
```

## What was compared

The benchmark asked four models, three local models served with Ollama and one
hosted model, to map the columns of the output of three spectral processing
tools, Spectronaut, Proteome Discoverer and MetaMorpheus, to the MSstats format.
Each combination of model and tool was run with eight prompt variants and
repeated three times, which gives 288 trials. The prompt variants are lean,
constrained, filter_aware and constrained_filter, and two revisions (v2 and v3)
of the two constrained variants.

```r
trials <- readRDS("inst/extdata/raw_trials_benchmark_20261007_163702.rds")
length(trials)

table(vapply(trials, `[[`, "", "model"), vapply(trials, `[[`, "", "tool"))
names(PROMPT_VERSIONS)
```

Each trial stores the output of `run_benchmark_trial()`, including the
conversion specification returned by the model. `score_trial()` compares the
column that the conversion specification chose for each field with the gold
standard, which was read from the source code of the hand-written converter.
A strict match requires the default column of the converter, and an
acceptable match allows any column that the converter accepts.

## Table 2

Table 2 of the manuscript reports, for each model and prompt, the proportion of
correct decisions over the five essential fields (ProteinName, PeptideSequence,
PrecursorCharge, Run and Intensity) among the trials whose conversion ran. A
conversion ran when `validate_specification()` found no problem in the
conversion specification, checked against the tool output in `benchmark_data/`
that the model was shown: each essential field is mapped to a column, every
named column exists, Intensity is numeric and the charges are whole numbers, no
column is assigned to two fields, and no field is mapped to two columns. A
specification that fails the check stops `LLMtoMSstatsFormat()`. A decision is
correct when the chosen column is one that the hand-written converter accepts.
The last row gives the proportion of trials whose conversion ran, the
error-free trials of the manuscript.

```r
ESSENTIAL <- c("ProteinName", "PeptideSequence", "PrecursorCharge",
               "Run", "Intensity")
MODELS <- c("llama3.2-3b", "llama3.1-8b", "deepseek-r1-14b", "claude-sonnet")

# The tool output that each model was shown, which the conversion
# specifications are checked against.
tools <- unique(vapply(trials, `[[`, "", "tool"))
tool_output <- setNames(lapply(tools, load_test_dataset, source = "benchmark"),
                        tools)

# A conversion runs when validate_specification() finds no problem in the
# conversion specification. Otherwise LLMtoMSstatsFormat() stops.
scored <- rbindlist(lapply(trials, function(tr) {
  ran <- validate_specification(tr$mapping, tool_output[[tr$tool]])$passed
  s <- score_trial(tr)[field %in% ESSENTIAL]
  s[, .(model = tr$model, tool = tr$tool, prompt = tr$prompt, rep = tr$rep,
        field, predicted, acceptable_match, ran = ran)]
}))

accuracy <- dcast(scored[ran == TRUE, .(value = mean(acceptable_match)),
                         by = .(model, prompt)],
                  prompt ~ model, value.var = "value")
ran_share <- dcast(unique(scored[, .(model, tool, prompt, rep, ran)])[
                     , .(prompt = "conversion ran", value = mean(ran)), by = model],
                   prompt ~ model, value.var = "value")

table2 <- rbind(accuracy[match(names(PROMPT_VERSIONS), prompt)], ran_share)
setcolorder(table2, c("prompt", MODELS))
table2[, (MODELS) := lapply(.SD, round, 3), .SDcols = MODELS]
table2
```

The following code compares these values with the values printed in the
manuscript, and lists any value that differs.

```r
paper <- data.table(
  prompt            = c(names(PROMPT_VERSIONS), "conversion ran"),
  `llama3.2-3b`     = c(0.900, 0.700, 0.800, 0.700, 0.800, 0.800, 0.800, 0.600, 0.500),
  `llama3.1-8b`     = c(0.867, 0.900, 0.900, 0.900, 1.000, 1.000, 0.933, 0.900, 0.750),
  `deepseek-r1-14b` = c(0.867, 0.800, 1.000, 0.800, 0.933, 1.000, 0.933, 0.933, 0.958),
  `claude-sonnet`   = c(1.000, 1.000, 1.000, 1.000, 1.000, 1.000, 1.000, 1.000, 1.000))

long <- function(x) melt(x, id.vars = "prompt", variable.name = "model")
differences <- merge(long(table2), long(paper), by = c("prompt", "model"),
                     suffixes = c("_here", "_paper"))[value_here != value_paper]

if (nrow(differences) == 0) "every cell matches the paper" else differences
```

## Table 3

Table 3 lists, for each field on which the 288 trials did not all agree, every
column that a conversion specification chose, and the hand-written converter's
default column when no trial chose it. Each row gives the converter's verdict
(default, accepted or not accepted), the trials per model out of the 24 on that
dataset, and the self-reported score: the median confidence of the lean and
filter_aware trials that chose the column, rounded half up to two decimals.
These are the two prompts that do not tell the model which values to use. A
dash marks a row with no column or with no trial under those prompts. Columns
are named as the tools write them; "(none)" is a field left unassigned and
"several columns" a field mapped to more than one column.

```r
source("paper/table_3.R")
```

## Incorrect mappings

The Results count the incorrect mappings of essential fields, how many had a
self-reported score of 0.9 or more, and how many listed an accepted
alternative among their candidates. An incorrect mapping names a column,
existing or not, that the hand-written converter does not accept, or several
columns for one field; a field left unassigned is not a mapping.
`incorrect_mappings.R` gives these counts for the essential fields and for
all eight, over all trials and over the lean and filter_aware trials only.

```r
source("paper/incorrect_mappings.R")
```

## The downstream figure

The manuscript compares the differential abundance results of the hand-written
converter and the LLM-based converter for six choices that the models made in
the conversion specification. The saved table holds, for each choice, one row
per protein and comparison that either converter reports, with the adjusted
p-value from each converter and whether the protein was spiked, which is
missing for a protein of mixed or unknown species. On the Spectronaut and
MetaMorpheus datasets, MSstats normalized the runs on global standards, a
random 20% of the human proteins, drawn once with a fixed seed and the same
with both converters. These proteins are left out of the table and of every
count. The counts below are the significant proteins, the spiked proteins
among them, and the proteins whose significance changed. They are the counts
reported in the manuscript. The vignettes "2. Case Study: LLM converter
assigns different columns for intensity", "3. Case Study: LLM converter
without filter-aware prompt leads to different results" and "4. Case Study:
LLM converter selects a different column for peptide sequence, leading to
marginally different results" walk through three of the six choices.

```r
panels <- readRDS("inst/extdata/downstream_panels.rds")
ALPHA <- 0.05   # significance
CAP   <- 20     # display cap on -log10 adjusted p

counts <- panels[, .(hand        = sum(sig_h, na.rm = TRUE),
                     hand_spiked = sum(sig_h & spiked, na.rm = TRUE),
                     llm         = sum(sig_l, na.rm = TRUE),
                     llm_spiked  = sum(sig_l & spiked, na.rm = TRUE),
                     changed     = sum(xor(sig_h %in% TRUE, sig_l %in% TRUE))),
                 by = .(panel, data)]

counts
```

The figure redraws the six panels. Each point is one protein in one comparison,
and points on the dashed line have the same adjusted p-value with both
converters. A protein of mixed or unknown species would be drawn in a third
colour; the six panels have none.

```r
library(ggplot2)

strips <- unique(panels[, .(panel, data)])[order(panel)]
strips[, strip := paste(panel, data, sep = "\n")]

points <- merge(panels[in_h & in_l & !is.na(adjp_h) & !is.na(adjp_l)],
                strips, by = c("panel", "data"))
points[, `:=`(x     = pmin(-log10(pmax(adjp_h, 1e-300)), CAP),
              y     = pmin(-log10(pmax(adjp_l, 1e-300)), CAP),
              truth = fcase(spiked, "changes (spiked)",
                            !spiked, "does not change",
                            default = "mixed or unknown species"),
              strip = factor(strip, levels = strips$strip))]

ggplot(points, aes(x, y, colour = truth)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey55") +
  geom_hline(yintercept = -log10(ALPHA), linetype = "dotted", colour = "grey65") +
  geom_vline(xintercept = -log10(ALPHA), linetype = "dotted", colour = "grey65") +
  geom_point(alpha = 0.35, size = 0.6) +
  facet_wrap(~ strip, ncol = 3, scales = "free") +
  scale_colour_manual(values = c("changes (spiked)"         = "#B03A2E",
                                 "does not change"          = "#8C9AA3",
                                 "mixed or unknown species" = "#C9A227"),
                      name = NULL) +
  guides(colour = guide_legend(override.aes = list(alpha = 1, size = 2))) +
  labs(x = "-log10 adjusted p-value, hand-written converter",
       y = "-log10 adjusted p-value, LLM-based converter") +
  theme_minimal(base_size = 8.5) +
  theme(legend.position = "bottom",
        strip.text = element_text(hjust = 0, face = "bold", lineheight = 1.05),
        panel.grid.minor = element_blank())
```

## Supplementary Table S7

Supplementary Table S7 gives the mapping accuracy in detail, over the trials
whose conversion ran (see Table 2). Panel (a) gives, for each prompt and model,
the exact-match rate (the strict match of `score_trial()`) and the accuracy
(its acceptable match) over all eight fields, pooled over the three datasets
and the three repeats. Panel (b) gives, for each dataset and model, the
accuracy over the five essential fields, pooled over the eight prompts and the
three repeats. A dash marks a cell without such a trial.

```r
source("paper/table_s7.R")
```

## Rerunning the benchmark

The results above were produced with the settings and scripts below. Rerunning
them requires Ollama with the three local models, an Anthropic API key in
`ANTHROPIC_API_KEY` for the hosted model, and, for the comparison scripts, the
full exports of the three datasets in `data/`, which are not in the repository.
The local models were run at temperature 0 with a fixed seed. Ollama reuses the
cached beginning of the previous request, so the first call after a change of
prompt can differ from the following calls, and it is discarded.

The comparison scripts draw the global standards of the Spectronaut and
MetaMorpheus datasets with the seed in `compare_puyvelde2022.R` and
`compare_solivais.R`, and list them in `results/normalization_proteins_*.csv`.
MSstats 4.20.0 reports protein names given as global standards as missing from
the data, because it compares them with the codes of its factor of proteins,
and stops; `downstream.R` corrects that comparison before normalizing.

The filter prompts in the package now state that each filter describes the rows
to keep. To rerun the benchmark exactly as in the manuscript, use the prompts of
the tag benchmark-2026-10.

```r
# create_chat() passes these settings to ellmer. MSSTATS_OLLAMA_URL is read on
# every use, so it can be set after the package is attached.
Sys.setenv(MSSTATS_OLLAMA_URL = "http://localhost:11434")
ellmer::params(format = "json", temperature = 0, top_p = 1, seed = 1,
               num_ctx = 4096, num_predict = -1)
```

```r
TOOLS <- c("spectronaut", "proteome_discoverer", "metamorpheus")

for (model in names(MODEL_REGISTRY)) {
  for (tool in TOOLS) {
    for (prompt in names(PROMPT_VERSIONS)) {
      args <- list(model, tool, prompt,
                   acquisition = TOOL_ACQUISITION[[tool]],
                   allow_transforms = isTRUE(TOOL_TRANSFORMS[[tool]]),
                   source = "benchmark")
      do.call(run_benchmark_trial, args)  # discarded: first call after a change
      for (rep in 1:3) {
        trial <- do.call(run_benchmark_trial, args)
        print_scorecard(score_trial(trial), trial)
      }
    }
  }
}
```

`run_all.R` runs this loop and saves the trials in
`results/raw_trials_benchmark_<date>_<time>.rds`. It runs the hosted model
only when `--models` names it, as below, and records a trial whose model call
failed as an error in `results/field_scores_benchmark_<date>_<time>.csv`
instead of saving it with the trials. The differential abundance results come
from six runs of the three comparison scripts, which take the conversion
specifications from the trials named in `TRIALS_RDS`, and
`inst/scripts/make_benchmark_data.R` copies these trials to `inst/extdata`,
where the code above reads them, and reduces the output of the comparisons to
the tables used above. Without `TRIALS_RDS`, the scripts use the trials of the
manuscript; the `export` line below selects the trials that `run_all.R` has
just saved. `inst/scripts/make_case_study_data.R` then cuts the files that the
case-study vignettes read from these tables. The commands are run from the
root of the repository.

```sh
Rscript run_all.R --source benchmark \
  --models llama3.2-3b,llama3.1-8b,deepseek-r1-14b,claude-sonnet
export TRIALS_RDS=$(ls -t results/raw_trials_benchmark_*.rds | head -n 1)

LLM_MODEL=reference REF_SWAP=ProteinName=PG.ProteinNames Rscript compare_puyvelde2022.R
LLM_MODEL=reference REF_SWAP=Intensity=F.NormalizedPeakArea Rscript compare_puyvelde2022.R
LLM_MODEL=reference REF_FILTERS=none Rscript compare_puyvelde2022.R
LLM_MODEL=llama3.1-8b LLM_PROMPT=constrained_v3 Rscript compare_pxd005642.R
LLM_MODEL=deepseek-r1-14b LLM_PROMPT=filter_aware Rscript compare_pxd005642.R
LLM_MODEL=llama3.1-8b LLM_PROMPT=lean Rscript compare_solivais.R

Rscript inst/scripts/make_benchmark_data.R
Rscript inst/scripts/make_case_study_data.R
```
