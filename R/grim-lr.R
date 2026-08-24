# grim_lr(): likelihood-ratio evidence layer on top of scrutiny::grim()
#
# Requires the polishing branch:
#   pak::pak("lhdjung/scrutiny@polishing")
#
# API assumptions (verified against R/grim.R on that branch):
#   - grim(x, n, digits_x, items, percent, rounding, threshold, symmetric)
#     with numeric `x` and required integer `digits_x` (both vectorized)
#   - returns NA for undecidable cases (bad n/items, NA inputs)
#
# Per pair i, with eps_i = P(reporting/transcription error):
#   H_A (authentic):          P(fail) = eps_i * (1 - p_pass_i)
#   H_F (naive fabrication):  P(fail) = 1 - p_pass_i  (uniform over the grid)
#   LR_i = (1 - eps_i*(1 - p_pass_i))/p_pass_i on pass;  eps_i on fail.
#
# The (1 - p_pass_i) factor under H_A is easy to drop but essential: an error
# does not automatically break GRIM. The corrupted value lands elsewhere on the
# reporting grid and is itself consistent with probability p_pass_i. Setting
# P(fail | H_A) = eps_i instead makes eps_i absorb the test's power, and the
# evidence inverts wherever eps_i > 1 - p_pass_i (at 2 dp and eps = .02, that
# is any n >= 98): failures start favouring authenticity and passes start
# counting against it.
#
# As specified, LR_i >= 1 on pass and LR_i = eps_i <= 1 on fail, with LR_i = 1
# exactly when p_pass_i = 1 -- a pair GRIM cannot discriminate contributes no
# evidence in either direction.
# LR > 1 favours authenticity; sum(log_lr) is total evidence under independence.

library(scrutiny)
library(dplyr)
library(purrr)
library(rlang)

# Exact base rate of GRIM consistency for a uniform-random mean reported
# with `digits_x` decimal places, under the given rounding convention.
# Consistency is periodic in x with period 1 (period 100 for percentages),
# so enumerating one period of the reporting grid is exact.
grim_p_pass <- function(digits_x, n, items = 1,
                        rounding = "up_or_down",
                        percent = FALSE,
                        threshold = 5, symmetric = FALSE) {
  period <- if (percent) 100 else 1
  step   <- 10^-digits_x
  grid   <- seq(0, period - step, by = step)
  res <- scrutiny::grim(
    x = grid, n = n, digits_x = digits_x, items = items,
    percent = percent, rounding = rounding,
    threshold = threshold, symmetric = symmetric
  )
  mean(res)  # grid values are decidable whenever n/items are, so no NAs here
}

# Reconcile the old character-x convention with the new numeric-x + digits_x
# API. Character input is still the safest way to carry trailing zeros through
# extraction, so accept it and derive digits_x; numeric input requires an
# explicit digits_x (mirroring grim() itself, which has no default because none
# can be inferred). Shared by grim_lr() and grim_lr_block().
grim_lr_prep <- function(data, items = 1) {
  stopifnot(is.data.frame(data), all(c("x", "n") %in% names(data)))
  if (is.character(data$x)) {
    if (!"digits_x" %in% names(data)) {
      data$digits_x <- scrutiny::decimal_places(data$x)
    }
    data$x <- as.numeric(data$x)
  } else if (!"digits_x" %in% names(data)) {
    abort(paste(
      "`x` is numeric, so `digits_x` cannot be inferred:",
      "1.4 and 1.40 are the same number but GRIM differently.",
      "Add a `digits_x` column, or supply `x` as character."
    ))
  }
  if (!"items" %in% names(data)) data$items <- items
  data
}

grim_lr <- function(data,
                    items    = 1,
                    epsilon  = 0.02,  # P(reporting error), not P(GRIM fail | authentic)
                    rounding = "up_or_down",
                    percent  = FALSE,
                    threshold = 5,
                    symmetric = FALSE,
                    warn_duplicates = TRUE) {
  
  data <- grim_lr_prep(data, items = items)
  if (!"epsilon" %in% names(data)) data$epsilon <- epsilon
  stopifnot(all(data$epsilon > 0), all(data$epsilon < 0.5))
  
  if (warn_duplicates &&
      anyDuplicated(data[c("x", "digits_x", "n", "items")])) {
    warning("Exact duplicate x/digits_x/n/items rows present. If these are ",
            "the same reported value copied across tables, their evidence is ",
            "not independent; consider deduplicating before summing log LRs.")
  }
  
  out <- data |>
    mutate(
      consistency = scrutiny::grim(
        x = x, n = n, digits_x = digits_x, items = items,
        percent = percent, rounding = rounding,
        threshold = threshold, symmetric = symmetric
      ),
      p_pass = pmap_dbl(
        list(digits_x, n, items),
        \(d, nn, it) {
          # undecidable pairs get no base rate either
          if (is.na(nn) || is.na(it)) return(NA_real_)
          grim_p_pass(d, nn, items = it, rounding = rounding,
                      percent = percent, threshold = threshold,
                      symmetric = symmetric)
        }
      ),
      p_fail = 1 - p_pass,
      informative = p_pass < 1,
      lr = case_when(
        is.na(consistency)             ~ NA_real_,  # undecidable: no evidence
        consistency                    ~ (1 - epsilon * p_fail) / p_pass,
        !consistency & p_fail > 0      ~ epsilon,
        .default = NA_real_                          # impossible fail: data error
      ),
      log_lr = log(lr)
    )
  
  impossible <- !is.na(out$consistency) & !out$consistency & out$p_fail == 0
  if (any(impossible, na.rm = TRUE)) {
    warning("Inconsistent pair(s) with p_fail = 0. Impossible under GRIM; ",
            "check x/n/digits_x extraction for those rows (returned as NA).")
  }
  if (any(is.na(out$consistency))) {
    message(sum(is.na(out$consistency)),
            " undecidable pair(s) (NA / non-whole n or items) carried as NA ",
            "and excluded from aggregation.")
  }
  
  class(out) <- c("grim_lr", class(out))
  out
}

# Article-/study-level aggregation; `...` takes grouping columns.
grim_lr_audit <- function(lr_tbl, ...) {
  grp <- enquos(...)
  lr_tbl |>
    filter(!is.na(log_lr)) |>
    group_by(!!!grp) |>
    summarise(
      n_pairs        = n(),
      n_informative  = sum(informative),
      n_inconsistent = sum(!consistency),
      mean_p_pass    = mean(p_pass),
      sum_log_p_pass = sum(log(p_pass)),   # for grim_lr_bound()
      all_consistent = all(consistency),   # for grim_lr_bound()
      sum_log_lr     = sum(log_lr),
      lr_total       = exp(sum_log_lr),
      .groups = "drop"
    ) |>
    mutate(evidence = evidence_label(lr_total))
}

# Jeffreys-style cutoffs.
evidence_label <- function(lr) {
  case_when(
    lr >= 100   ~ "extreme in favour of authenticity",
    lr >= 30    ~ "very strong in favour of authenticity",
    lr >= 10    ~ "strong in favour of authenticity",
    lr >= 3     ~ "moderate in favour of authenticity",
    lr >= 1     ~ "anecdotal in favour of authenticity",
    lr >= 1/3   ~ "anecdotal against authenticity",
    lr >= 1/10  ~ "moderate against authenticity",
    lr >= 1/30  ~ "strong against authenticity",
    lr >= 1/100 ~ "very strong against authenticity",
    .default = "extreme against authenticity"
  )
}

# ---------------------------------------------------------------------------
# Dependence layer.
#
# grim_lr()/grim_lr_audit() multiply per-pair LRs, which assumes the pass/fail
# indicators are independent. A shared n does NOT by itself break that: under
# H_F the reported means are independent uniform draws, so conditional on n the
# indicators are iid Bernoulli(p_pass(n)) and the product is exact. What breaks
# it is (a) n being shared and *uncertain*, and (b) faults that hit the whole
# table at once. The two functions below handle those.
# ---------------------------------------------------------------------------

# (a) Shared latent n.
#
# If k means come from one sample whose true n is uncertain -- per-variable
# missingness, dropouts counted inconsistently -- the tests are dependent
# because one n has to explain all k means at once. Marginalising over
# candidates n in N with prior w:
#
#   LR_block = sum_n w(n) * prod_i [ (1 - eps)*1{c_i(n)}/p_pass(n) + eps ]
#
# which collapses to the per-pair formula when N = {n_reported}: the pass term
# is (1-eps)/p_pass + eps = (1 - eps*p_fail)/p_pass, the fail term is eps.
#
# This is a genuine gain, not a discount. Failures that are *coherent* (one
# alternative n explains all of them) are evidence of a miscounted sample, and
# the block LR swings to favour authenticity; failures that are *incoherent*
# (no single n explains them) keep the full per-pair penalty. The independent
# product cannot tell those cases apart and calls both extreme evidence of
# fabrication. Note also that a fabricator who simulates raw data at the
# reported n produces values coherent at n_reported only, so the block test
# keeps its power against sophisticated fabrication.
#
# Caveat worth stating explicitly: if every mean is allowed its OWN slack, the
# sum factorises back into a product and the coherence signal disappears. The
# power here comes from insisting on one shared n, so keep `slack` tight and
# justified by the reported missingness rather than tuned until it fits.
grim_lr_block <- function(data,
                          slack     = 0L,
                          prior     = NULL,
                          items     = 1,
                          epsilon   = 0.02,
                          rounding  = "up_or_down",
                          percent   = FALSE,
                          threshold = 5,
                          symmetric = FALSE) {

  data <- grim_lr_prep(data, items = items)
  n_rep <- unique(data$n)
  if (length(n_rep) != 1L) {
    abort("`grim_lr_block()` describes one sample: `n` must be a single value.")
  }
  stopifnot(slack >= 0, epsilon > 0, epsilon < 0.5)

  candidates <- n_rep - (0:slack)
  candidates <- candidates[candidates >= 1]
  if (is.null(prior)) {
    # Half the mass on the reported n, the rest spread evenly over the slack.
    # A judgement call: state it, do not tune it.
    prior <- if (length(candidates) == 1L) 1 else
      c(0.5, rep(0.5 / (length(candidates) - 1L), length(candidates) - 1L))
  }
  stopifnot(length(prior) == length(candidates), all(prior >= 0))
  prior <- prior / sum(prior)

  terms <- vapply(candidates, function(nn) {
    p_pass <- grim_p_pass(data$digits_x[1], nn, items = data$items[1],
                          rounding = rounding, percent = percent,
                          threshold = threshold, symmetric = symmetric)
    cons <- scrutiny::grim(x = data$x, n = nn, digits_x = data$digits_x,
                           items = data$items, percent = percent,
                           rounding = rounding, threshold = threshold,
                           symmetric = symmetric)
    prod((1 - epsilon) * cons / p_pass + epsilon)
  }, numeric(1))

  weighted <- prior * terms
  tibble(
    n_reported  = n_rep,
    k           = nrow(data),
    n_candidate = candidates,
    prior       = prior,
    posterior   = weighted / sum(weighted),
    lr_block    = sum(weighted),
    evidence    = evidence_label(sum(weighted))
  )
}

# (b) Table-level faults, which bound the evidence in both directions.
#
# With probability `pi_fault` the whole table is faulted -- wrong n, wrong
# `items`, half-up rounding where up_or_down was assumed -- and authentic means
# then look uniform on the grid, which is exactly what H_F predicts. Those
# likelihood terms cancel, leaving
#
#   LR = (1 - pi_fault) * LR_raw + pi_fault
#
# so the evidence AGAINST authenticity can never exceed 1/pi_fault: sloppy
# reporting explains everything fabrication explains.
#
# Symmetrically, a fraction `gamma_clean` of fabricators produce GRIM-clean
# values (simulating raw data, or computing means from a fabricated dataset)
# rather than inventing means directly. They pass with probability 1, so an
# all-consistent table caps out near 1/gamma_clean however powerful GRIM is.
#
# Both defaults are placeholders. They are assumptions about the field, not
# estimates, and the bounds they impose are usually tighter than anything the
# raw LR reports -- which is the point.
grim_lr_bound <- function(audit_tbl,
                          pi_fault    = 0.05,
                          gamma_clean = 0.10) {
  stopifnot(all(c("lr_total", "sum_log_p_pass", "all_consistent")
                %in% names(audit_tbl)))
  stopifnot(pi_fault >= 0, pi_fault < 1, gamma_clean >= 0, gamma_clean < 1)

  audit_tbl |>
    mutate(
      # A clean fabricator's likelihood relative to the naive one: 1/prod(p_pass)
      # when every pair passes, 0 otherwise (they never produce an inconsistency).
      lr_bounded = ((1 - pi_fault) * lr_total + pi_fault) /
        ((1 - gamma_clean) +
           gamma_clean * if_else(all_consistent, exp(-sum_log_p_pass), 0)),
      evidence_bounded = evidence_label(lr_bounded)
    )
}

# character x carries trailing zeros; digits_x derived automatically
tibble(x = c("5.19", "4.20", "7.13", "7.50"), n = c(28, 11, 99, 99)) |>
  grim_lr() |>
  select(x, digits_x, n, consistency, p_pass, lr, log_lr)

# numeric x requires explicit digits_x, matching grim()'s own contract
tibble(x = c(5.19, 4.2, 7.13, 7.50), digits_x = 2, n = c(28, 11, 99, 99)) |>
  grim_lr() |>
  grim_lr_audit() |>
  select(n_pairs, n_incon = n_inconsistent, sum_log_lr, lr_total, evidence)


# ---------------------------------------------------------------------------
# Examples. Values within each tibble are distinct: repeating one reported
# value would warn (rightly) about duplicates, and summing its log LR several
# times would treat one observation as several independent ones.
# ---------------------------------------------------------------------------

# Same number of consistent pairs, different n, hence different evidence.
# GRIM's power is what carries the evidence: at n = 28 a uniform fabricator
# lands on a consistent value only 28% of the time, so four passes are hard to
# fake; at n = 99 they pass 99% of the time and four passes say almost nothing.
tibble(x = c(7.49, 7.51, 3.23, 4.85), digits_x = 2, n = 99) |>
  grim_lr() |>
  grim_lr_audit() |>
  select(n_pairs, n_incon = n_inconsistent, mean_p_pass, sum_log_lr, lr_total, evidence)

tibble(x = c(5.21, 4.36, 3.07, 6.14), digits_x = 2, n = 28) |>
  grim_lr() |>
  grim_lr_audit() |>
  select(n_pairs, n_incon = n_inconsistent, mean_p_pass, sum_log_lr, lr_total, evidence)


# Three vs four consistent pairs at the same n: evidence accumulates.
tibble(x = c(5.21, 4.36, 3.07), digits_x = 2, n = 28) |>
  grim_lr() |>
  grim_lr_audit() |>
  select(n_pairs, n_incon = n_inconsistent, sum_log_lr, lr_total, evidence)

tibble(x = c(5.21, 4.36, 3.07, 6.14), digits_x = 2, n = 28) |>
  grim_lr() |>
  grim_lr_audit() |>
  select(n_pairs, n_incon = n_inconsistent, sum_log_lr, lr_total, evidence)


# Three vs four inconsistent pairs at the same n: evidence accumulates.
tibble(x = c(5.19, 7.13, 3.23), digits_x = 2, n = 28) |>
  grim_lr() |>
  grim_lr_audit() |>
  select(n_pairs, n_incon = n_inconsistent, sum_log_lr, lr_total, evidence)

tibble(x = c(5.19, 7.13, 3.23, 4.85), digits_x = 2, n = 28) |>
  grim_lr() |>
  grim_lr_audit() |>
  select(n_pairs, n_incon = n_inconsistent, sum_log_lr, lr_total, evidence)


# An inconsistent pair always counts against authenticity, by exactly log(eps)
# regardless of n. 7.50 at n = 99 is inconsistent (742.5 rounds to 7.49 or
# 7.51, never 7.50), so this is evidence against, not for -- even though GRIM
# is nearly powerless at n = 99 and would have let almost any other value pass.
tibble(x = c(7.50, 5.19, 4.20, 7.13), digits_x = 2, n = c(99, 28, 11, 28)) |>
  grim_lr() |>
  select(x, n, consistency, p_pass, lr, log_lr)


# A pair GRIM cannot discriminate (p_pass = 1) contributes lr = 1 exactly:
# no evidence in either direction, rather than a small penalty.
tibble(x = c(5.19, 5.19), digits_x = 2, n = c(100, 250)) |>
  grim_lr(warn_duplicates = FALSE) |>
  select(x, n, consistency, p_pass, informative, lr, log_lr)


# ---------------------------------------------------------------------------
# Dependence examples.
# ---------------------------------------------------------------------------

# A shared, KNOWN n is not a dependence: under H_F the means are independent
# uniform draws, so conditional on n the pass/fail indicators are iid and the
# product of per-pair LRs is exact. With N = {n_reported} the block likelihood
# reproduces grim_lr_audit() exactly.
tibble(x = c(5.21, 4.36, 3.07, 6.14), digits_x = 2, n = 28) |>
  grim_lr_block(slack = 0) |>
  select(k, n_candidate, lr_block, evidence)

# A shared, UNCERTAIN n is. These four means are all inconsistent with the
# reported n = 28, so the independent product returns 1.6e-07, "extreme against
# authenticity". But all four are consistent with n = 26, and the block
# likelihood recovers that: the evidence swings to favour authenticity and the
# posterior puts all its mass on two participants having been dropped.
coherent <- tibble(x = c(5.08, 5.12, 5.15, 5.19), digits_x = 2, n = 28)

coherent |> grim_lr() |> grim_lr_audit() |> select(n_incon = n_inconsistent, lr_total, evidence)
coherent |> grim_lr_block(slack = 2) |> select(n_candidate, posterior, lr_block, evidence)

# Incoherent failures are not rescued: no single n in 26:28 explains these, the
# posterior never moves off the prior, and the full penalty stands.
tibble(x = c(5.01, 5.02, 5.03, 5.05), digits_x = 2, n = 28) |>
  grim_lr_block(slack = 2) |>
  select(n_candidate, posterior, lr_block, evidence)


# Table-level faults bound the evidence both ways. Four consistent means at
# n = 28 report 154:1 for authenticity, but if one fabricator in ten simulates
# raw data the honest ceiling is far lower; four inconsistent means report
# 6e+06:1 against, but if one table in twenty has a misreported n the floor
# binds long before that.
tibble(x = c(5.21, 4.36, 3.07, 6.14), digits_x = 2, n = 28) |>
  grim_lr() |> grim_lr_audit() |> grim_lr_bound() |>
  select(lr_total, evidence, lr_bounded, evidence_bounded)

tibble(x = c(5.19, 7.13, 3.23, 4.85), digits_x = 2, n = 28) |>
  grim_lr() |> grim_lr_audit() |> grim_lr_bound() |>
  select(lr_total, evidence, lr_bounded, evidence_bounded)
