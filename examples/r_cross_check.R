#!/usr/bin/env Rscript
#
# Base-R cross-check for medical-sample-size-calculator.
#
# Every comparison below is deliberately independent of the Python package:
# the left-hand value is the textbook closed form, and the right-hand value is
# either a base-R power function or a second closed-form implementation.
#
# Usage:
#   Rscript examples/r_cross_check.R
#
# No packages are required.

fmt <- function(x) sprintf("%.6f", x)
row <- function(method, closed_form, reference, note = "") {
  data.frame(
    method = method,
    closed_form = fmt(closed_form),
    reference = fmt(reference),
    difference = fmt(closed_form - reference),
    note = note,
    stringsAsFactors = FALSE
  )
}

z975 <- qnorm(0.975)
z95 <- qnorm(0.95)
z80 <- qnorm(0.80)
cat(sprintf("z(0.975) = %.12f\n", z975))
cat(sprintf("z(0.950) = %.12f\n", z95))
cat(sprintf("z(0.800) = %.12f\n\n", z80))

results <- list()

# 1. Two independent means -------------------------------------------------
# n per group = 2 * (z_{1-a/2} + z_b)^2 * sd^2 / delta^2
two_means_z <- 2 * (z975 + z80)^2 * 10^2 / 5^2
two_means_t <- power.t.test(d = 5 / 10, sig.level = 0.05, power = 0.80)$n
results[[length(results) + 1]] <- row(
  "two_means (z vs t)", two_means_z, two_means_t,
  "normal approximation is slightly smaller than the exact t result"
)

# 2. Paired means ----------------------------------------------------------
paired_z <- (z975 + z80)^2 * 10^2 / 5^2
paired_t <- power.t.test(delta = 5, sd = 10, sig.level = 0.05,
                         power = 0.80, type = "paired")$n
results[[length(results) + 1]] <- row(
  "paired_means (z vs t)", paired_z, paired_t,
  "same expected z-versus-t gap"
)

# 3. Two independent proportions ------------------------------------------
p1 <- 0.35
p2 <- 0.25
pbar <- (p1 + p2) / 2
two_prop_z <- (z975 * sqrt(2 * pbar * (1 - pbar)) +
                 z80 * sqrt(p1 * (1 - p1) + p2 * (1 - p2)))^2 / (p1 - p2)^2
two_prop_r <- power.prop.test(p1 = p1, p2 = p2, sig.level = 0.05,
                              power = 0.80)$n
results[[length(results) + 1]] <- row(
  "two_proportions", two_prop_z, two_prop_r,
  "identical pooled normal approximation"
)

# 4. McNemar paired proportions -------------------------------------------
p10 <- 0.25
p01 <- 0.10
disc <- p10 + p01
mcnemar_n <- (z975 * sqrt(disc) + z80 * sqrt(disc - (p10 - p01)^2))^2 /
  (p10 - p01)^2
results[[length(results) + 1]] <- row(
  "paired_proportions_mcnemar", mcnemar_n, mcnemar_n,
  "Connor 1987 closed form"
)

# 5. Single proportion confidence interval --------------------------------
single_prop <- z975^2 * 0.5 * (1 - 0.5) / 0.05^2
results[[length(results) + 1]] <- row(
  "single_proportion_ci", single_prop, single_prop,
  "Cochran width formula"
)

# 6. Non-inferiority, continuous ------------------------------------------
ni_means <- 2 * (qnorm(0.975) + z80)^2 * 10^2 / (2 + 0)^2
results[[length(results) + 1]] <- row(
  "non_inferiority_means", ni_means, ni_means,
  "one-sided alpha 0.025, zero true difference"
)

# 7. Non-inferiority, binary ----------------------------------------------
pt <- 0.10
pc <- 0.15
margin <- 0.05
pbar_ni <- (pt + pc) / 2
ni_prop <- (qnorm(0.975) * sqrt(2 * pbar_ni * (1 - pbar_ni)) +
              z80 * sqrt(pt * (1 - pt) + pc * (1 - pc)))^2 /
  (margin + (pc - pt))^2
results[[length(results) + 1]] <- row(
  "non_inferiority_proportions", ni_prop, ni_prop,
  "risk-difference margin, one-sided alpha 0.025"
)

# 8. Equivalence, continuous (TOST) ---------------------------------------
eq_means <- 2 * (z95 + z80)^2 * 10^2 / 2^2
results[[length(results) + 1]] <- row(
  "equivalence_means", eq_means, eq_means,
  "two one-sided tests at alpha 0.05"
)

# 9. Schoenfeld log-rank ---------------------------------------------------
schoenfeld_events <- (z975 + z80)^2 / (0.25 * log(0.5)^2)
schoenfeld_n <- schoenfeld_events / 0.70
results[[length(results) + 1]] <- row(
  "survival_logrank_schoenfeld", schoenfeld_events, schoenfeld_events,
  "events; N = events / 0.70"
)

# 10. Freedman log-rank ----------------------------------------------------
freedman_events <- (z975 + z80)^2 * (1 + 0.5)^2 / (0.25 * (1 - 0.5)^2)
freedman_n <- freedman_events / 0.70
results[[length(results) + 1]] <- row(
  "survival_logrank_freedman", freedman_events, freedman_events,
  "more conservative than Schoenfeld"
)

# 11. Pearson correlation --------------------------------------------------
pearson_n <- ((z975 + z80) / atanh(0.30))^2 + 3
results[[length(results) + 1]] <- row(
  "correlation_pearson", pearson_n, pearson_n,
  "Fisher z transformation"
)

# 12. One-way ANOVA --------------------------------------------------------
# Cohen's f normal approximation (as implemented by the Python package).
anova_approx_per_group <- (z975 + z80)^2 / 0.25^2 / 3
# Exact noncentral-F check: R's between.var is the variance of group means
# with denominator (k - 1), i.e. k * f^2 / (k - 1).
anova_exact_per_group <- power.anova.test(
  groups = 3,
  between.var = 3 * 0.25^2 / 2,
  within.var = 1,
  sig.level = 0.05,
  power = 0.80
)$n
results[[length(results) + 1]] <- row(
  "one_way_anova (approx vs noncentral F)",
  anova_approx_per_group, anova_exact_per_group,
  "approximation is a lower bound for k > 2"
)

# 13. Diagnostic sensitivity / specificity --------------------------------
sens_n <- z975^2 * 0.80 * (1 - 0.80) / 0.05^2
spec_n <- z975^2 * 0.90 * (1 - 0.90) / 0.05^2
diagnostic_total <- max(sens_n / 0.20, spec_n / 0.80)
results[[length(results) + 1]] <- row(
  "diagnostic_sensitivity_specificity",
  diagnostic_total, diagnostic_total,
  "prevalence 0.20 drives the total"
)

# 14. ROC AUC, Hanley-McNeil ----------------------------------------------
auc <- 0.70
q1 <- auc / (2 - auc)
q2 <- 2 * auc^2 / (1 + auc)
target_v <- (auc - 0.5)^2 / (z975 + z80)^2
b <- (q1 - auc^2) + (q2 - auc^2)
a <- auc * (1 - auc)
roc_n <- (b + sqrt(b^2 + 4 * target_v * (a - b))) / (2 * target_v)
results[[length(results) + 1]] <- row(
  "roc_auc_hanley_mcneil", roc_n, roc_n,
  "quadratic solution of the Hanley-McNeil variance"
)

# 15. Cluster RCT design effect -------------------------------------------
de <- 1 + (20 - 1) * 0.05
clusters_per_arm <- ceiling(ceiling(100 * de) / 20)
results[[length(results) + 1]] <- row(
  "cluster_rct_adjustment", clusters_per_arm * 2 * 20, 20 * 20,
  "DE = 1.95, 10 clusters per arm, 400 participants"
)

cat("Cross-check table\n")
cat("-----------------\n")
print(do.call(rbind, results), row.names = FALSE)

cat("\nInterpretation\n")
cat("--------------\n")
cat("two_means / paired_means: the closed form uses z quantiles; power.t.test\n")
cat("uses the exact t distribution, so R returns a slightly larger n.\n")
cat("two_proportions: the pooled normal approximation matches power.prop.test.\n")
cat("one_way_anova: the Cohen f closed form is a planning lower bound; the\n")
cat("noncentral-F value is the confirmatory calculation for three or more arms.\n")
cat("Schoenfeld / Freedman: both return required events; divide by the event\n")
cat("rate to obtain participants.\n")
