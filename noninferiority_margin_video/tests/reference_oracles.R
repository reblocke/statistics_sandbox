#!/usr/bin/env Rscript
# Independent fixtures for NI-00. Uses base-R distribution functions and
# numerical inversion. No input comes from the Python production code.
options(digits = 16)

check <- function(label, condition) {
  if (!isTRUE(condition)) stop(label, call. = FALSE)
}

close <- function(label, actual, expected, relative = 5e-11) {
  ok <- length(actual) == length(expected) &&
    all(abs(actual - expected) <= relative * pmax(abs(expected), .Machine$double.xmin))
  if (!isTRUE(ok)) {
    stop(label, "\n  expected: ", paste(expected, collapse = ", "),
         "\n  actual:   ", paste(actual, collapse = ", "), call. = FALSE)
  }
}

cat(R.version.string, "\n")
alpha <- 1 / 40
z <- qnorm(alpha, lower.tail = FALSE)
q <- qnorm(.90)
close("Normal quantiles", c(z, q), c(1.959963984540054, 1.281551565544601))

cat("\nA. Observed synthetic result in percentage points\n")
estimate <- 2
observed_se <- 1.5 / z
ci <- qnorm(c(alpha, 1 - alpha), mean = estimate, sd = observed_se)
margins <- c(3, 3.5, 5, 8)
p <- pnorm(estimate, mean = margins, sd = observed_se)
zero_test <- 2 * pnorm(estimate, sd = observed_se, lower.tail = FALSE)
close("Estimator standard error", observed_se, .765320185386981)
close("Observed interval", ci, c(.5, 3.5))
close("P-values, including tiny nonzero tail", p,
      c(.09566705117023047, .025, .00004428771916070208, 2.255318094363150e-15))
close("Two-sided zero test", zero_test, .008967640459553058)
close("Reversing sign and tail together", pnorm(-estimate, -margins, observed_se,
      lower.tail = FALSE), p)
# qnorm returns 3.4999999999999996 for the constructed upper limit on this
# platform. Treat noise at equality as equality, independent of display rounding.
met <- margins - ci[2] > 1e-12
check("Strict CI rule, including equality", identical(met, c(FALSE, FALSE, TRUE, TRUE)))
check("CI and p agree away from equality", identical(met[-2], (p < alpha)[-2]))
around <- c(3.5 - 1e-9, 3.5 + 1e-9)
check("Different decisions despite equal display rounding",
      all(round(around, 1) == 3.5) && identical(around - ci[2] > 1e-12, c(FALSE, TRUE)))
truth <- c(ci[1] > 0, ci[2] < 5, ci[2] < 3, ci[1] > 1)
check("Whole-interval claims", identical(truth, c(TRUE, TRUE, FALSE, FALSE)))
print(list(SE = observed_se, CI = ci, p_zero = zero_test, strict_claims = truth))
print(data.frame(margin = margins, p = p, met = met))

cat("\nB. Exact hypothetical risk counts per 100\n")
worlds <- rbind(A = c(untreated = 20, standard = 10, new = 12),
                B = c(untreated = 13, standard = 10, new = 12))
historical <- worlds[, "untreated"] - worlds[, "standard"]
retained <- worlds[, "untreated"] - worlds[, "new"]
switch <- worlds[, "new"] - worlds[, "standard"]
meets <- retained >= historical / 2
close("Historical and retained benefits", c(historical, retained), c(10, 3, 8, 1))
close("Retention fractions", retained / historical, c(4 / 5, 1 / 3))
close("Half-preservation permits 5 and 1.5 pp", historical / 2, c(5, 1.5))
close("Active mortality comparison stays fixed", switch, c(2, 2))
check("Point-value rule switches verdicts", identical(unname(meets), c(TRUE, FALSE)))
thresholds <- c(20 - 5, 5) / 5
close("Break-even thresholds", thresholds, c(3, 1))
utility <- thresholds[1] - c(estimate, rev(ci))
close("Fixed-benefit net utility and interval", utility, c(1, -.5, 2.5))
print(cbind(worlds, historical, retained, fraction = retained / historical,
            allowed = historical / 2, switch, meets))
print(list(nonfatal_toxicities_avoided_per_100 = 20 - 5))
cat("\nArchived arithmetic exercise with an assumed utility weight. The film assigns no such weight.\n")
print(list(conditional_thresholds = thresholds, conditional_net_utility = utility))

cat("\nC. Independent equal-risk design in percentage points\n")
risks <- c(.1, .1)
v <- sum(dbinom(1, 1, risks) * dbinom(0, 1, risks))
se <- function(n) 100 * sqrt(v / n)
half_width <- function(n) qnorm(alpha, sd = se(n), lower.tail = FALSE)
cutoff <- function(n, margin) qnorm(alpha, mean = margin, sd = se(n))
power <- function(n, margin, d) pnorm(cutoff(n, margin), mean = d, sd = se(n))
root <- function(f, interval) uniroot(f, interval, tol = 1e-10)$root
close("Variance proxy in proportions", v, .18)
n <- c(250, 500, 1000, 2000, 4000)
reverse <- vapply(n, function(arm) root(function(m) power(arm, m, 0) - .9, c(0, 20)), 0)
close("Planning half-widths", half_width(n),
      c(5.259135243459488, 3.718770193827368, 2.629567621729744, 1.859385096913684, 1.314783810864872))
close("Reverse 90% margins", reverse,
      c(8.697898944134295, 6.150343325472670, 4.348949472067146, 3.075171662736335, 2.174474736033573))
close("Reverse power", power(n, reverse, 0), rep(.9, length(n)))
check("Expected half-width decreases with n", all(diff(half_width(n)) < 0))
cutoff_1000 <- cutoff(1000, reverse[3])
close("Estimator rejection cutoff at 1,000 per arm", cutoff_1000, 1.719381850337402)
close("Sampling density and shaded power, by quadrature",
      c(integrate(dnorm, -Inf, Inf, sd = se(1000))$value,
        integrate(dnorm, -Inf, cutoff_1000, sd = se(1000))$value), c(1, .9))

designs <- data.frame(margin = c(5, 2.5, 5, 3, 3), d = c(0, 0, 2, 0, 2))
sized <- mapply(function(m, d) root(function(arm) power(arm, m, d) - .9, c(1, 1e6)),
                designs$margin, designs$d)
arms <- ceiling(sized)
close("Whole number per arm for 90% power", arms, c(757, 3027, 2102, 2102, 18914))
check("Every forward n is minimal", all(power(arms - 1, designs$margin, designs$d) < .9) &&
      all(power(arms, designs$margin, designs$d) >= .9))
precision_n <- function(h) root(function(arm) half_width(arm) - h, c(1, 1e6))
check("Minimal half-width target n", ceiling(precision_n(2.5)) == 1107 &&
      half_width(1106) > 2.5 && half_width(1107) <= 2.5)
close("Half the width requires four times the continuous n",
      precision_n(1.25) / precision_n(2.5), 4)

# Enumerate every integer candidate. For power, the required margin is the
# target quantile of the sampling distribution of the upper confidence limit.
integer_sizes <- seq_len(max(n) + 1L)
boundary_sizes <- c(1, n)
check_integer_boundaries <- function(label, forward) {
  for (size in boundary_sizes) {
    target <- forward[size]
    binade <- 2^floor(log2(target))
    step <- binade * .Machine$double.eps
    lower_step <- if (target == binade) step / 2 else step
    limits <- c(target - lower_step, target, target + step)
    first <- vapply(limits, function(limit) which(forward <= limit)[1L], integer(1))
    check(paste(label, "at n =", size), all(first == c(size + 1, size, size)))
  }
  cat(label, "passed at the tighter, exact and looser targets for n =",
      paste(boundary_sizes, collapse = ", "), "\n")
}
check_integer_boundaries("Anticipated half-width", half_width(integer_sizes))
power_cases <- data.frame(d = c(0, 2, -.75), p = c(.9, .9, .8))
for (i in seq_len(nrow(power_cases))) {
  d <- power_cases$d[i]
  p <- power_cases$p[i]
  required <- qnorm(p, mean = d + half_width(integer_sizes), sd = se(integer_sizes))
  check_integer_boundaries(paste("Margin for power", p, "with true loss", d), required)
}

p_d <- power(1000, 5, c(0, 2, 5, 6))
close("Power sensitivity and boundary at 1,000 per arm", p_d,
      c(.9613704740240264, .6087659030488964, alpha, .003411931190374138))
print(data.frame(n, anticipated_half_width = half_width(n), reverse_margin = reverse,
                 estimator_cutoff = cutoff(n, reverse)))
print(cbind(designs, continuous_n = sized, n = arms,
            power_n_minus_1 = power(arms - 1, designs$margin, designs$d),
            power_n = power(arms, designs$margin, designs$d)))
print(list(half_width_2.5_n = ceiling(precision_n(2.5)), d_values = c(0, 2, 5, 6),
           power = p_d))
cat("\nAll independent oracle checks passed.\n")
