# round_half_even.R - the rounding used by the tables in paper/
#
# Rounds to `digits` decimals and takes an exact half to the even neighbour, so
# 0.925 becomes 0.92 and 0.935 becomes 0.94. A value within 1e-9 of a half
# counts as an exact half: a decimal such as 0.825 is stored as
# 0.82499999999999996, and would otherwise be rounded by its binary form
# rather than by its value.

round_half_even <- function(x, digits = 0) {
  scale <- 10^digits
  lower <- floor(x * scale)
  half <- abs(x - (lower + 0.5) / scale) <= 1e-9
  ifelse(half, lower + lower %% 2, round(x * scale)) / scale
}
