# Reproducing the benchmark of the manuscript

This directory is not part of the package. It shows how to reproduce Tables 2 to
4, the counts of incorrect mappings, the downstream figure and Supplementary
Tables S7 to S9 of the manuscript from the saved results in `inst/extdata` and
`results/`, how to reproduce Supplementary Table S10 and the Venn counts of
Supplementary Figure S1 from the processed outputs on Zenodo, and how to rerun
the benchmark. Tables 2, 3 and S7 also need the tool outputs in
`benchmark_data/`: the conversion specifications are checked against them, and
Table 3 takes its column names from them. The scripts round with
`round_half_even.R`, which takes an exact half to the even neighbour. Run the
code from the root of the repository, with the package installed or loaded with
`devtools::load_all()`. The saved results need no language model, API key or
network connection.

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
error-free trials and, among them, the proportion of correct decisions over the
five essential fields (ProteinName, PeptideSequence, PrecursorCharge, Run and
Intensity). A trial is error-free when `validate_specification()` found no
problem in its conversion specification, checked against the tool output in
`benchmark_data/` that the model was shown: each essential field is mapped to a
column, every named column exists, Intensity is numeric and the charges are
whole numbers, no column is assigned to two fields, and no field is mapped to
two columns. A specification that fails the check stops `LLMtoMSstatsFormat()`.
A decision is correct when the chosen column is one that the hand-written
converter accepts. `table_2.R` prints both halves, each ending with the mean
over the eight prompts, and for each model and prompt the datasets with an
error-free trial. It then compares the values with those printed in the
manuscript and lists any that differ.

```r
source("paper/table_2.R")
```

## Table 3

Table 3 lists, for each field on which the 288 trials did not all agree, every
column that a conversion specification chose, and the hand-written converter's
default column when no trial chose it. Each row gives the converter's verdict
(default, accepted or not accepted), the trials per model out of the 24 on that
dataset, and the self-reported score: the median confidence of the lean and
filter_aware trials that chose the column, rounded to two decimals.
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

## Table 4

Table 4 counts, for each tool, the filter-aware trials in which each model
proposed a filter. The 12 filter-aware trials per model and tool are the four
filter-aware prompts, three repeats each: filter_aware and constrained_filter
from the first run, and constrained_filter_v2 and constrained_filter_v3 from
their rerun of 18 Oct, because in the first run these two prompts proposed no
filters. `filter_proposals.R` reads the proposals from
`results/filters_benchmark_*.csv` and joins each to its rule in
`filter_classification.csv` by tool, column, operation and value, which gives
its class and, for an incorrect filter, the kind of error. `table_4.R` lists
the named filters of each tool, then groups every other proposal as other
filters by class, counting the trials with at least one. A named filter also
covers a proposed variant, such as "not_equals TRUE" for "= FALSE", only if
the variant keeps exactly the same rows of the tool output. A proposal whose
value is null counts as empty.

```r
source("paper/table_4.R")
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

Supplementary Table S7 gives the mapping accuracy in detail, over the
error-free trials (see Table 2). Panel (a) gives, for each prompt and model,
the exact-match rate (the strict match of `score_trial()`) and the accuracy
(its acceptable match) over all eight fields, pooled over the three datasets
and the three repeats. Panel (b) gives, for each dataset and model, the
accuracy over the five essential fields, pooled over the eight prompts and the
three repeats. A dash marks a cell without such a trial.

```r
source("paper/table_s7.R")
```

## Supplementary Table S8

`table_s8.R` gives, for each model, the median and the range of the time per
trial over its 72 trials (`elapsed_sec`, the seconds that
`infer_specification()` waited for the model), and for each dataset the ratio
of deepseek-r1-14b's median to llama3.1-8b's.

```r
source("paper/table_s8.R")
```

## Supplementary Table S9

`table_s9.R` counts, for each model, the proposed filters (see Table 4) in each
class of the classification, the incorrect ones by kind of error, and the
share of all proposals that is incorrect. A proposal whose rule is not in the
classification is reported and counted on its own row.

```r
source("paper/table_s9.R")
```

## Supplementary Table S10 and the Venn counts of Supplementary Figure S1

Supplementary Table S10 and the Venn diagram of Supplementary Figure S1 come
from the six runs of the comparison scripts behind the downstream figure. Each
script sources `downstream.R`, which converts the full output of a spectral
processing tool with both converters and analyses both results with MSstats.
These outputs are too large for the repository and are deposited on Zenodo
(https://doi.org/10.5281/zenodo.24693757) as `A_tool_outputs.zip`. Unzip it at
the root of the repository, which puts the files in `data/`, and run the six
comparisons with MSstats 4.20.0 and MSstatsConvert 1.22.1, the versions of the
manuscript. Without `TRIALS_RDS`, the scripts take the conversion
specifications from the trials of the manuscript in `inst/extdata`, so no
language model is needed.

```sh
unzip A_tool_outputs.zip
LLM_MODEL=reference REF_SWAP=ProteinName=PG.ProteinNames Rscript compare_puyvelde2022.R
LLM_MODEL=reference REF_SWAP=Intensity=F.NormalizedPeakArea Rscript compare_puyvelde2022.R
LLM_MODEL=reference REF_FILTERS=none Rscript compare_puyvelde2022.R
LLM_MODEL=llama3.1-8b LLM_PROMPT=constrained_v3 Rscript compare_pxd005642.R
LLM_MODEL=deepseek-r1-14b LLM_PROMPT=filter_aware Rscript compare_pxd005642.R
LLM_MODEL=llama3.1-8b LLM_PROMPT=lean Rscript compare_solivais.R
```

Each run writes `results/downstream_<dataset>_<label>_summary.csv`, with one
row per comparison: for each converter, the proteins tested and called
significant, the true and false positives, the median log2 fold changes and
the empirical FDR, and the proteins called significant by both converters
(`sig_shared`) or by one only (`sig_only_hand`, `sig_only_llm`). Table S10
comes from these rows. The figures of a run, among them a Venn diagram of each
comparison, go to `results/downstream_<dataset>_<label>/`. The Venn counts of
Supplementary Figure S1 are `hand_significant`, `llm_significant` and
`sig_shared` in the row `Mix2-Mix3` of
`results/downstream_pxd005642_llama3.1-8b_constrained_v3_summary.csv`, the run
of panel (d). The summaries of the runs in the manuscript are already in
`results/`, and on Zenodo in `F_downstream_results.zip`.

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
