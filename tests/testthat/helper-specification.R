# A small Spectronaut-like tool output and conversion specifications for it,
# shared by the validation and conversion tests.

example_tool_output <- function() {
  data.table::data.table(
    PG.ProteinGroups    = c("P1", "P2"),
    EG.ModifiedSequence = c("_PEPTIDEK_", "_PEPTIDER_"),
    FG.Charge           = c(2L, 3L),
    FG.PrecMz           = c(512.27, 433.91),
    F.FrgIon            = c("y4", "y5"),
    F.FrgZ              = c(1L, 1L),
    R.FileName          = c("run_1", "run_2"),
    R.Condition         = c("A", "B"),
    F.PeakArea          = c(1520.5, 830.2),
    PG.Qvalue           = c(0.001, 0.004)
  )
}

# The columns of a specification that passes, by field
VALID_COLUMNS <- list(
  ProteinName     = "PG.ProteinGroups",
  PeptideSequence = "EG.ModifiedSequence",
  PrecursorCharge = "FG.Charge",
  FragmentIon     = "F.FrgIon",
  ProductCharge   = "F.FrgZ",
  Run             = "R.FileName",
  Intensity       = "F.PeakArea",
  Qvalue          = "PG.Qvalue"
)

# A specification with one entry per element of `columns`, in order; repeated
# names give repeated entries, and NULL leaves a field unmapped.
make_specification <- function(columns) {
  list(mappings = lapply(seq_along(columns), function(i) {
    list(field = names(columns)[i], from = columns[[i]])
  }))
}

# The valid specification with the given fields changed
specification_with <- function(...) {
  make_specification(utils::modifyList(VALID_COLUMNS, list(...),
                                       keep.null = TRUE))
}
