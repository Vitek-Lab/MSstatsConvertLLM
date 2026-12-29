# figure4_downstream.R
# Figure 4 (downstream comparison) and the replicate-CV check, built from the
# saved downstream results. Nothing is recomputed: every number comes from
# results/<run>/full_results.rds and the conversion caches.
#
# Run from the repo root:  Rscript figure4_downstream.R
# Writes results/Figure4_downstream.pdf and .png, and prints the counts the
# caption needs. The replicate-CV check is in diagnose_pd_intensity.R.

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

# One panel per mapping choice, in the order the Results text discusses them.
panels <- list(
  list(run = "downstream_puyvelde2022_reference_ProteinName_PG.ProteinNames",
       choice = "(a) Mnemonics",
       data = "Spectronaut"),
  list(run = "downstream_solivais_llama3.1-8b_lean",
       choice = "(b) Unmodified",
       data = "MetaMorpheus"),
  list(run = "downstream_puyvelde2022_reference_Intensity_F.NormalizedPeakArea",
       choice = "(c) Normalized area",
       data = "Spectronaut"),
  list(run = "downstream_pxd005642_llama3.1-8b_constrained_v3",
       choice = "(d) Intensity",
       data = "Proteome Discoverer"),
  list(run = "downstream_puyvelde2022_reference_nofilters",
       choice = "(e) No filtering",
       data = "Spectronaut"),
  list(run = "downstream_pxd005642_deepseek-r1-14b_filter_aware",
       choice = "(f) Extra filters",
       data = "Proteome Discoverer")
)
CAP   <- 20      # cap -log10(adjusted p) for display only; stated in the caption
ALPHA <- 0.05

points <- list(); counts <- list()
for (p in panels) {
  f <- file.path("results", p$run, "full_results.rds")
  if (!file.exists(f)) stop("Missing ", f, ". This run's downstream comparison has not been saved.")
  r   <- readRDS(f)
  pos <- r$config$positive
  neg <- r$config$negative
  h   <- as.data.table(r$hand)
  l   <- as.data.table(r$llm)

  # Every protein and comparison that either path reports, so that a protein
  # one path calls and the other does not report still counts as a disagreement
  m <- merge(h[, .(Protein, Label, species, adjp_h = adj.pvalue, sig_h = sig)],
             l[, .(Protein, Label, species, adjp_l = adj.pvalue, sig_l = sig)],
             by = c("Protein", "Label", "species"), all = TRUE)
  # A protein of mixed or unknown species ("OTHER") is neither spiked nor
  # unchanged, so it is kept apart from both
  m[, truth := fcase(species == pos, "changes (spiked)",
                     species == neg, "does not change",
                     default = "mixed or unknown species")]
  m[, x := pmin(-log10(pmax(adjp_h, 1e-300)), CAP)]
  m[, y := pmin(-log10(pmax(adjp_l, 1e-300)), CAP)]
  m[, panel := p$choice]
  points[[p$run]] <- m[!is.na(x) & !is.na(y)]

  n_sig <- function(d) sum(d$sig, na.rm = TRUE)
  n_tp  <- function(d) sum(d$sig & d$species == pos, na.rm = TRUE)
  n_fp  <- function(d) sum(d$sig & d$species == neg, na.rm = TRUE)
  disc  <- m[xor(sig_h %in% TRUE, sig_l %in% TRUE)]
  counts[[p$run]] <- data.table(
    panel = p$choice, data = p$data, run = p$run,
    conv_sig = n_sig(h), conv_true = n_tp(h), conv_false = n_fp(h),
    llm_sig  = n_sig(l), llm_true  = n_tp(l), llm_false  = n_fp(l),
    disagree = nrow(disc))
}

d   <- rbindlist(points)
ann <- rbindlist(counts)
# Two lines: the choice in bold, the tool below it in regular. Markdown rather
# than plotmath, because plotmath's atop() centres the two lines against each
# other and these have to stay flush left.
ann[, strip := sprintf("**%s**<br>%s", panel, data)]
d <- merge(d, ann[, .(panel, strip)], by = "panel")
d[, strip := factor(strip, levels = ann$strip)]
# Significant proteins on each path, spiked ones in brackets, and the proteins
# whose call changed between the paths
big <- function(n) formatC(n, format = "d", big.mark = ",")
ann[, counts := sprintf("Hand-written %s (%s)<br>LLM-based %s (%s)<br>Changed %s",
                        big(conv_sig), big(conv_true), big(llm_sig), big(llm_true),
                        big(disagree))]
ann[, strip := factor(strip, levels = levels(d$strip))]

thr <- -log10(ALPHA)
g <- ggplot(d, aes(x, y, colour = truth)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey55") +
  geom_hline(yintercept = thr, linetype = "dotted", colour = "grey65") +
  geom_vline(xintercept = thr, linetype = "dotted", colour = "grey65") +
  # Points only are rasterised, so the PDF opens quickly; text and lines stay
  # vector. ragg, because ggrastr's default Cairo device needs XQuartz.
  ggrastr::rasterise(geom_point(alpha = 0.35, size = 0.6), dpi = 600, dev = "ragg") +
  # No corner is free of points in every panel (panel d has points in all
  # four), but the left edge just below the row of capped points is, so the
  # counts sit there: 0.06 in under that row, 0.05 in from the panel edge.
  ggtext::geom_richtext(data = ann, aes(x = -Inf, y = CAP, label = counts),
                        inherit.aes = FALSE, hjust = 0, vjust = 1, size = 8 / .pt,
                        fill = NA, label.colour = NA,
                        label.padding = unit(c(0.06, 0, 0, 0.05), "in")) +
  facet_wrap(~ strip, ncol = 3, scales = "free") +
  scale_colour_manual(values = c("changes (spiked)" = "#B03A2E", "does not change" = "#8C9AA3",
                                 "mixed or unknown species" = "#C9A227"),
                      labels = c("changes (spiked)" = "proteins differentially abundant by design",
                                 "does not change" = "proteins not differentially abundant by design",
                                 "mixed or unknown species" = "mixed or unknown species"),
                      name = NULL) +
  guides(colour = guide_legend(override.aes = list(alpha = 1, size = 2))) +
  labs(x = "-log10 adjusted p-value, hand-written converter",
       y = "-log10 adjusted p-value, LLM-based converter") +
  # Every text but the counts in the panels (8 pt, to fit beside the points)
  # prints at 9 pt at the 6.5 in width the paper places this at.
  # base_size sets the axis titles; the tick labels, panel titles and legend
  # would default to 0.8 of it, so they are set to 9 pt in their own right.
  theme_minimal(base_size = 9) +
  theme(legend.position = "bottom",
        axis.text = element_text(size = 9),
        legend.text = element_text(size = 9),
        strip.text = ggtext::element_markdown(hjust = 0, lineheight = 1.05,
                                              size = 9),
        panel.grid.minor = element_blank())

# 5.54 in leaves the six panels square at this width: the rows that are not
# panels take 1.87 in, so each of the two panel rows gets 1.84 in, the width
# the three panel columns get once the axes have taken their 1.98 in.
ggsave("results/Figure4_downstream.pdf", g, width = 6.5, height = 5.54)
ggsave("results/Figure4_downstream.png", g, width = 6.5, height = 5.54, dpi = 200)

cat("\n=== Figure 4 counts (paste these back) ===\n")
print(ann[, .(run, conv_sig, conv_true, conv_false, llm_sig, llm_true, llm_false, disagree)])
cat(sprintf("Display cap: -log10 adjusted p clipped at %d.\n", CAP))

cat("\nFigure written to results/Figure4_downstream.pdf and .png\n")