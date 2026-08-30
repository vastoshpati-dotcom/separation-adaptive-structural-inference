# ============================================================
# Separation-Adaptive Structural Inference at Intersections of Statistical Models
# FINAL SEPARATE REAL-DATA PROGRAM: MAGNESIUM META-ANALYSIS
# ============================================================
#
# Purpose
# -------
# This script is the real-data companion to the paper.  It is deliberately
# independent of the adversarial simulation program and does not modify or
# source that program.
#
# Scientific application
# ----------------------
# Twenty-two randomized trials examine intravenous magnesium for prevention
# of death following acute myocardial infarction (metadat::dat.li2007).
# The analysis contrasts the evidence before and after inclusion of ISIS-4.
#
# Study-level working model
# -------------------------
#   Y_i | mu, tau ~ N(mu, v_i + tau^2),  i = 1,...,K,
# where Y_i is the log odds ratio and v_i its estimated sampling variance.
# Sampling variances are conditioned on throughout the structural analysis.
#
# Candidate-model lattice
# -----------------------
#   M_N : mu = 0, tau = 0                         (null)
#   M_A : tau = 0                                 (average effect only)
#   M_H : mu = 0                                  (heterogeneity only)
#   M_F : unrestricted mu, tau >= 0               (full)
#
#   M_N = M_A intersect M_H, with M_A,M_H subset M_F.
#
# The four disjoint reported states are N, A, H, F.
#
# Hellinger scale for independent non-identically distributed studies
# --------------------------------------------------------------------
# For study i, rho_i is the Bhattacharyya affinity between the two normal
# sampling laws.  We use the per-study normalized product affinity
#
#   rho_av(theta1,theta2) = exp{ K^{-1} sum_i log rho_i },
#   H_av^2 = 2(1-rho_av).
#
# This reduces to the usual one-observation Hellinger distance in the iid
# case and preserves a K^{-1/2} finite-resolution threshold.
#
# Primary calibration
# -------------------
# The primary finite-resolution analysis uses alpha = 0.05.  For each
# candidate restriction N, A, H, a restricted parametric bootstrap estimates
# the (1-alpha) quantile of sqrt(K) * D_hat_k.  A single common threshold is
# then formed as the maximum candidate-specific critical value, preserving
# the structural inclusion order.
#
# Additional diagnostics
# ----------------------
#   * conventional equal-effects summary and Cochran Q test;
#   * ML random-effects/full-model fit;
#   * numerical contact-order diagnostic (location m~1, heterogeneity m~2);
#   * alpha-sensitivity path;
#   * parametric structural-stability frequencies;
#   * leave-one-study-out influence diagnostic, emphasizing ISIS-4.
#
# Data
# ----
# The 22-trial table is embedded directly for reproducibility and corresponds
# to metadat::dat.li2007 (Li et al., 2007).  No internet access or package
# installation is required.  Base R only.
# ============================================================

rm(list = ls())
options(stringsAsFactors = FALSE, scipen = 6, digits = 7)

# ============================================================
# 0. Reproducibility controls
# ============================================================

MASTER_SEED <- 20260830L
set.seed(MASTER_SEED)

OUTDIR <- "Magnesium_meta_structural_output"
if (!dir.exists(OUTDIR)) dir.create(OUTDIR, recursive = TRUE)

PRIMARY_ALPHA <- 0.05
ALPHA_GRID <- c(0.01, 0.025, 0.05, 0.10, 0.20)
CAL_B <- 2000L
STABILITY_B <- 5000L
CONTACT_R_GRID <- exp(seq(log(0.002), log(0.20), length.out = 24))
TIE_TOL <- 1e-10

SEED_CAL_PRE <- MASTER_SEED + 101L
SEED_CAL_ALL <- MASTER_SEED + 102L
SEED_STAB_PRE <- MASTER_SEED + 201L
SEED_STAB_ALL <- MASTER_SEED + 202L

cat("============================================================\n")
cat("FINAL MAGNESIUM META-ANALYSIS STRUCTURAL PROGRAM V2\n")
cat("Master seed:", MASTER_SEED, "\n")
cat("Output directory:", normalizePath(OUTDIR, mustWork = FALSE), "\n")
cat("Primary alpha:", PRIMARY_ALPHA, "\n")
cat("Restricted-bootstrap calibration replicates:", CAL_B, "\n")
cat("Parametric stability replicates:", STABILITY_B, "\n")
cat("============================================================\n\n")

write_csv <- function(x, filename, row.names = FALSE) {
  write.csv(x, file.path(OUTDIR, filename), row.names = row.names)
}

state_name <- function(x) {
  unname(c(
    N = "Null",
    A = "Average effect only",
    H = "Heterogeneity only",
    F = "Average effect + heterogeneity"
  )[x])
}

# ============================================================
# 1. Embedded dat.li2007 trial data
# ============================================================

magnesium_raw <- data.frame(
  id = 1:22,
  study = c(
    "Morton", "Rasmussen", "Smith", "Abraham", "Ceremuzynski",
    "Shechter", "Singh", "Feldstedt", "Shechter", "Woods",
    "Wu", "Thogersen", "Shechter", "ISIS-4", "Bhargava",
    "Urek", "Raghu", "MAGIC", "Gyamlani", "Santoro", "Zhu",
    "Nakashima"
  ),
  year = c(
    1984, 1986, 1986, 1987, 1989, 1990, 1990, 1991, 1991, 1992,
    1992, 1995, 1995, 1995, 1995, 1996, 1999, 2000, 2000, 2000,
    2002, 2004
  ),
  ai = c(1, 4, 2, 1, 1, 1, 6, 10, 2, 90, 5, 4, 4, 2216, 3, 1, 6, 475, 2, 0, 101, 1),
  n1i = c(40, 56, 92, 48, 25, 50, 81, 150, 21, 1150, 125, 130, 96, 29011, 40, 31, 169, 3113, 50, 75, 1691, 89),
  ci = c(2, 14, 7, 1, 3, 9, 11, 8, 4, 118, 12, 8, 17, 2103, 3, 0, 18, 472, 10, 1, 134, 3),
  n2i = c(36, 74, 93, 46, 23, 53, 81, 148, 25, 1150, 102, 122, 98, 29039, 38, 30, 181, 3100, 50, 75, 1488, 91),
  stringsAsFactors = FALSE
)

# Log odds ratios and large-sample sampling variances.
# A continuity correction of 0.5 is applied only to a study containing a
# zero cell, matching the standard metafor escalc default behavior.
compute_log_or <- function(dat) {
  b <- dat$n1i - dat$ai
  d <- dat$n2i - dat$ci
  zero <- dat$ai == 0 | b == 0 | dat$ci == 0 | d == 0
  cc <- ifelse(zero, 0.5, 0)

  a1 <- dat$ai + cc
  b1 <- b + cc
  c1 <- dat$ci + cc
  d1 <- d + cc

  dat$yi <- log((a1 * d1) / (b1 * c1))
  dat$vi <- 1 / a1 + 1 / b1 + 1 / c1 + 1 / d1
  dat$sei <- sqrt(dat$vi)
  dat$ci_lb <- dat$yi - qnorm(0.975) * dat$sei
  dat$ci_ub <- dat$yi + qnorm(0.975) * dat$sei
  dat$zero_cell_correction <- zero
  dat
}

magnesium <- compute_log_or(magnesium_raw)

if (!any(magnesium$study == "ISIS-4")) stop("ISIS-4 not found in embedded data.")
isis_id <- magnesium$id[magnesium$study == "ISIS-4"]

write_csv(magnesium, "Table_data_audit_and_effect_sizes.csv")

# ============================================================
# 2. Conventional meta-analysis summaries
# ============================================================

fixed_effect_summary <- function(y, v) {
  w <- 1 / v
  mu <- sum(w * y) / sum(w)
  se <- sqrt(1 / sum(w))
  z <- mu / se
  p <- 2 * pnorm(-abs(z))
  Q <- sum(w * (y - mu)^2)
  df <- length(y) - 1L
  pQ <- pchisq(Q, df = df, lower.tail = FALSE)
  I2 <- if (Q > 0) max(0, (Q - df) / Q) * 100 else 0

  list(
    mu = mu,
    se = se,
    z = z,
    p = p,
    ci_lb = mu - qnorm(0.975) * se,
    ci_ub = mu + qnorm(0.975) * se,
    Q = Q,
    Q_df = df,
    Q_p = pQ,
    I2 = I2
  )
}

# Negative log likelihood for independent normal effects with known v_i.
nll_meta <- function(y, v, mu, tau) {
  if (!is.finite(mu) || !is.finite(tau) || tau < 0) return(Inf)
  s2 <- v + tau^2
  if (any(!is.finite(s2)) || any(s2 <= 0)) return(Inf)
  0.5 * sum(log(2 * pi * s2) + (y - mu)^2 / s2)
}

profile_mu <- function(y, v, tau) {
  w <- 1 / (v + tau^2)
  sum(w * y) / sum(w)
}

safe_tau_upper <- function(y, v) {
  sy <- sd(y)
  base <- max(1, sy, sqrt(max(v)), abs(mean(y)))
  max(2, 6 * base)
}

fit_meta_model <- function(y, v, model = c("N", "A", "H", "F")) {
  model <- match.arg(model)
  K <- length(y)
  stopifnot(length(v) == K, K >= 3L, all(is.finite(y)), all(is.finite(v)), all(v > 0))

  if (model == "N") {
    mu <- 0
    tau <- 0
    nll <- nll_meta(y, v, mu, tau)
  } else if (model == "A") {
    mu <- profile_mu(y, v, 0)
    tau <- 0
    nll <- nll_meta(y, v, mu, tau)
  } else if (model == "H") {
    upper <- safe_tau_upper(y, v)
    op <- optimize(
      function(tt) nll_meta(y, v, 0, tt),
      interval = c(0, upper),
      tol = 1e-10
    )
    mu <- 0
    tau <- op$minimum
    nll <- op$objective

    # Explicitly compare the boundary tau=0.
    nll0 <- nll_meta(y, v, 0, 0)
    if (nll0 <= nll) {
      tau <- 0
      nll <- nll0
    }
  } else {
    upper <- safe_tau_upper(y, v)
    objective <- function(tt) {
      mm <- profile_mu(y, v, tt)
      nll_meta(y, v, mm, tt)
    }
    op <- optimize(objective, interval = c(0, upper), tol = 1e-10)
    tau <- op$minimum
    mu <- profile_mu(y, v, tau)
    nll <- op$objective

    # Explicitly compare the boundary tau=0.
    mu0 <- profile_mu(y, v, 0)
    nll0 <- nll_meta(y, v, mu0, 0)
    if (nll0 <= nll) {
      tau <- 0
      mu <- mu0
      nll <- nll0
    }
  }

  list(model = model, mu = as.numeric(mu), tau = as.numeric(tau), nll = as.numeric(nll))
}

fit_all_meta_models <- function(y, v) {
  out <- lapply(c("N", "A", "H", "F"), function(m) fit_meta_model(y, v, m))
  names(out) <- c("N", "A", "H", "F")
  out
}

# ============================================================
# 3. Hellinger geometry for the heteroscedastic normal experiment
# ============================================================

normal_affinity <- function(mu1, s21, mu2, s22) {
  s1 <- sqrt(s21)
  s2 <- sqrt(s22)
  log_rho <- 0.5 * log(2 * s1 * s2 / (s21 + s22)) -
    (mu1 - mu2)^2 / (4 * (s21 + s22))
  exp(pmin(0, log_rho))
}

# Per-study normalized product Hellinger distance.
hellinger_meta <- function(mu1, tau1, mu2, tau2, v) {
  s21 <- v + tau1^2
  s22 <- v + tau2^2

  s1 <- sqrt(s21)
  s2 <- sqrt(s22)
  log_rho_i <- 0.5 * log(2 * s1 * s2 / (s21 + s22)) -
    (mu1 - mu2)^2 / (4 * (s21 + s22))

  log_rho_av <- mean(log_rho_i)
  rho_av <- exp(min(0, log_rho_av))
  sqrt(max(0, 2 * (1 - rho_av)))
}

project_meta_hellinger <- function(full_fit, v, target = c("N", "A", "H")) {
  target <- match.arg(target)
  muF <- as.numeric(full_fit$mu)
  tauF <- as.numeric(full_fit$tau)

  # The null model N is the intersection of A and H.  Hence every numerical
  # projection onto A or H must be no farther than the distance to N.  This
  # boundary invariant is enforced explicitly below.  It is particularly
  # important after ISIS-4, whose very small sampling variance makes an
  # optimizer that merely approaches tau=0 numerically distinguishable from
  # the exact boundary tau=0.
  dN <- hellinger_meta(muF, tauF, 0, 0, v)

  if (target == "N") {
    return(list(distance = dN, mu = 0, tau = 0, boundary_used = TRUE))
  }

  if (target == "A") {
    # In M_A, tau=0 and mu is unrestricted.  Since the full law has the same
    # mean muF in every study, the Hellinger affinity is maximized exactly at
    # mu=muF; only the variance component is being removed.  Evaluating this
    # point directly avoids unnecessary one-dimensional optimization.
    dA <- hellinger_meta(muF, tauF, muF, 0, v)

    # N is contained in A, so retain the exact intersection point as a
    # numerical upper bound.  The min() is theoretically redundant but makes
    # the nesting invariant exact to machine precision.
    if (dN <= dA) {
      return(list(distance = dN, mu = 0, tau = 0, boundary_used = TRUE))
    }

    return(list(distance = dA, mu = muF, tau = 0, boundary_used = FALSE))
  }

  # In M_H, mu=0 and tau>=0.  Optimize in lambda=tau^2, the variance-component
  # coordinate through which the law changes.  Most importantly, compare the
  # interior optimizer explicitly with lambda=0 (the nested null model N).
  # R's optimize() does not guarantee exact evaluation of a boundary point;
  # without this comparison, high-precision studies can create spurious
  # violations D_N >= D_H during null bootstrap calibration.
  upper_tau <- max(2, 6 * max(1, tauF, sqrt(max(v))))
  upper_lambda <- upper_tau^2

  op <- optimize(
    function(lambda) {
      hellinger_meta(muF, tauF, 0, sqrt(max(lambda, 0)), v)
    },
    interval = c(0, upper_lambda),
    tol = 1e-12
  )

  d_int <- as.numeric(op$objective)
  tau_int <- sqrt(max(as.numeric(op$minimum), 0))

  if (!is.finite(d_int) || dN <= d_int) {
    return(list(distance = dN, mu = 0, tau = 0, boundary_used = TRUE))
  }

  list(distance = d_int, mu = 0, tau = tau_int, boundary_used = FALSE)
}

departures_from_fits <- function(fits, v) {
  full <- fits$F
  pN <- project_meta_hellinger(full, v, "N")
  pA <- project_meta_hellinger(full, v, "A")
  pH <- project_meta_hellinger(full, v, "H")

  D <- c(N = pN$distance, A = pA$distance, H = pH$distance)

  if (any(!is.finite(D)) || any(D < -1e-10) || any(D > sqrt(2) + 1e-8)) {
    stop("Invalid Hellinger departure vector.")
  }

  # M_N subset M_A and M_N subset M_H => D_N >= max(D_A,D_H).
  if (D["N"] + 1e-7 < max(D[c("A", "H")])) {
    stop("Candidate-model departure ordering failed.")
  }

  list(D = pmax(D, 0), projections = list(N = pN, A = pA, H = pH))
}

classify_meta <- function(D, K, c_common, tie_order = c("A", "H")) {
  tau_n <- c_common / sqrt(K)

  if (D["N"] <= tau_n) {
    selected <- "N"
  } else {
    A_ok <- D["A"] <= tau_n
    H_ok <- D["H"] <= tau_n

    if (!A_ok && !H_ok) {
      selected <- "F"
    } else if (A_ok && !H_ok) {
      selected <- "A"
    } else if (!A_ok && H_ok) {
      selected <- "H"
    } else {
      if (abs(D["A"] - D["H"]) <= TIE_TOL) {
        selected <- tie_order[1]
      } else {
        selected <- if (D["A"] < D["H"]) "A" else "H"
      }
    }
  }

  list(selected = selected, tau_n = tau_n)
}

# ============================================================
# 4. Numerical contact-order diagnostic on the observed v_i
# ============================================================

contact_diagnostic <- function(v, analysis_label) {
  rows <- list()
  rr <- 1L

  for (r in CONTACT_R_GRID) {
    rows[[rr]] <- data.frame(
      analysis = analysis_label,
      branch = "Location",
      r = r,
      Delta = hellinger_meta(r, 0, 0, 0, v),
      stringsAsFactors = FALSE
    )
    rr <- rr + 1L

    rows[[rr]] <- data.frame(
      analysis = analysis_label,
      branch = "Heterogeneity",
      r = r,
      Delta = hellinger_meta(0, r, 0, 0, v),
      stringsAsFactors = FALSE
    )
    rr <- rr + 1L
  }

  curves <- do.call(rbind, rows)

  slopes <- do.call(rbind, lapply(split(curves, curves$branch), function(z) {
    z <- z[order(z$r), , drop = FALSE]
    k <- floor(nrow(z) / 2)
    z0 <- z[seq_len(k), , drop = FALSE]
    fit <- lm(log(Delta) ~ log(r), data = z0)
    data.frame(
      analysis = analysis_label,
      branch = unique(z$branch),
      m_hat = unname(coef(fit)[2]),
      intercept = unname(coef(fit)[1]),
      R2 = summary(fit)$r.squared,
      r_min = min(z0$r),
      r_max = max(z0$r),
      n_local_points = nrow(z0),
      stringsAsFactors = FALSE
    )
  }))
  rownames(slopes) <- NULL

  list(curves = curves, slopes = slopes)
}

# ============================================================
# 5. Restricted parametric-bootstrap calibration
# ============================================================

simulate_meta_from_fit <- function(fit, v) {
  rnorm(length(v), mean = fit$mu, sd = sqrt(v + fit$tau^2))
}

calibration_engine <- function(y, v, B, seed, analysis_label, verbose = TRUE) {
  set.seed(seed)
  K <- length(y)
  point_fits <- fit_all_meta_models(y, v)

  candidates <- c("N", "A", "H")
  Tvals <- matrix(NA_real_, nrow = B, ncol = length(candidates),
                  dimnames = list(NULL, candidates))
  failures <- setNames(integer(length(candidates)), candidates)
  failure_messages <- setNames(vector("list", length(candidates)), candidates)

  for (kk in seq_along(candidates)) {
    cand <- candidates[kk]
    fit0 <- point_fits[[cand]]

    for (b in seq_len(B)) {
      err_msg <- NULL
      ans <- tryCatch({
        yb <- simulate_meta_from_fit(fit0, v)
        fits_b <- fit_all_meta_models(yb, v)
        dep_b <- departures_from_fits(fits_b, v)$D
        sqrt(K) * dep_b[cand]
      }, error = function(e) {
        err_msg <<- conditionMessage(e)
        NA_real_
      })

      if (is.finite(ans)) {
        Tvals[b, cand] <- ans
      } else {
        failures[cand] <- failures[cand] + 1L
        if (length(failure_messages[[cand]]) < 20L) {
          failure_messages[[cand]] <- c(failure_messages[[cand]], err_msg)
        }
      }
    }

    if (verbose) {
      cat("  calibration:", analysis_label, cand,
          "success", sum(is.finite(Tvals[, cand])), "of", B, "\n")
    }
  }

  if (any(failures > 0L)) {
    log_lines <- unlist(lapply(candidates, function(k) {
      msgs <- failure_messages[[k]]
      if (!length(msgs)) return(character(0))
      c(
        paste0("[", analysis_label, "] candidate ", k,
               ": failures = ", failures[k]),
        paste0("  ", unique(msgs))
      )
    }))
    if (length(log_lines)) {
      writeLines(
        log_lines,
        file.path(
          OUTDIR,
          paste0(
            "calibration_failure_log_",
            gsub("[^A-Za-z0-9]+", "_", analysis_label),
            ".txt"
          )
        )
      )
    }
  }

  if (any(colSums(is.finite(Tvals)) < max(100L, floor(0.90 * B)))) {
    stop("Too many restricted-bootstrap calibration failures; see calibration failure log.")
  }

  candidate_tab <- do.call(rbind, lapply(ALPHA_GRID, function(a) {
    data.frame(
      analysis = analysis_label,
      alpha = a,
      candidate = candidates,
      c_candidate = vapply(candidates, function(k) {
        as.numeric(quantile(Tvals[, k], probs = 1 - a, na.rm = TRUE, type = 8))
      }, numeric(1)),
      success = colSums(is.finite(Tvals)),
      failed = failures,
      stringsAsFactors = FALSE
    )
  }))

  common_tab <- do.call(rbind, lapply(ALPHA_GRID, function(a) {
    z <- candidate_tab[candidate_tab$alpha == a, , drop = FALSE]
    data.frame(
      analysis = analysis_label,
      alpha = a,
      c_common = max(z$c_candidate),
      binding_candidate = z$candidate[which.max(z$c_candidate)],
      stringsAsFactors = FALSE
    )
  }))

  list(point_fits = point_fits, Tvals = Tvals,
       candidate = candidate_tab, common = common_tab,
       failures = failures, failure_messages = failure_messages)
}

# ============================================================
# 6. Primary structural analysis and alpha sensitivity
# ============================================================

analyze_stage <- function(dat, analysis_label, cal_B, cal_seed) {
  y <- dat$yi
  v <- dat$vi
  K <- nrow(dat)

  fe <- fixed_effect_summary(y, v)
  cal <- calibration_engine(y, v, B = cal_B, seed = cal_seed,
                            analysis_label = analysis_label, verbose = TRUE)
  fits <- cal$point_fits
  dep <- departures_from_fits(fits, v)

  c_primary <- cal$common$c_common[abs(cal$common$alpha - PRIMARY_ALPHA) < 1e-12]
  primary <- classify_meta(dep$D, K, c_primary)

  sensitivity <- do.call(rbind, lapply(seq_len(nrow(cal$common)), function(i) {
    a <- cal$common$alpha[i]
    cc <- cal$common$c_common[i]
    cls <- classify_meta(dep$D, K, cc)
    data.frame(
      analysis = analysis_label,
      alpha = a,
      c_common = cc,
      tau_n = cls$tau_n,
      selected = cls$selected,
      selected_name = state_name(cls$selected),
      stringsAsFactors = FALSE
    )
  }))

  summary <- data.frame(
    analysis = analysis_label,
    K = K,
    mu_EE = fe$mu,
    se_EE = fe$se,
    p_effect_EE = fe$p,
    OR_EE = exp(fe$mu),
    OR_EE_lb = exp(fe$ci_lb),
    OR_EE_ub = exp(fe$ci_ub),
    Q = fe$Q,
    Q_df = fe$Q_df,
    p_heterogeneity_Q = fe$Q_p,
    I2_percent = fe$I2,
    mu_full_ML = fits$F$mu,
    tau_full_ML = fits$F$tau,
    D_N = dep$D["N"],
    D_A = dep$D["A"],
    D_H = dep$D["H"],
    alpha_primary = PRIMARY_ALPHA,
    c_common = c_primary,
    tau_resolution = primary$tau_n,
    selected = primary$selected,
    selected_name = state_name(primary$selected),
    stringsAsFactors = FALSE
  )

  list(
    data = dat,
    fe = fe,
    fits = fits,
    departures = dep,
    calibration = cal,
    primary = primary,
    sensitivity = sensitivity,
    summary = summary
  )
}

# ============================================================
# 7. Parametric structural stability under the fitted full model
# ============================================================

structural_stability <- function(stage, B, seed, analysis_label, verbose = TRUE) {
  set.seed(seed)
  y <- stage$data$yi
  v <- stage$data$vi
  K <- length(y)
  c_primary <- stage$summary$c_common
  fitF <- stage$fits$F
  states <- c("N", "A", "H", "F")
  counts <- setNames(integer(length(states)), states)
  failures <- 0L

  for (b in seq_len(B)) {
    ans <- tryCatch({
      yb <- simulate_meta_from_fit(fitF, v)
      fits_b <- fit_all_meta_models(yb, v)
      dep_b <- departures_from_fits(fits_b, v)$D
      classify_meta(dep_b, K, c_primary)$selected
    }, error = function(e) NA_character_)

    if (is.na(ans)) failures <- failures + 1L else counts[ans] <- counts[ans] + 1L

    if (verbose && b %% max(100L, floor(B / 10)) == 0L) {
      cat("  stability:", analysis_label, b, "of", B, "\n")
    }
  }

  success <- sum(counts)
  if (success < max(100L, floor(0.90 * B))) stop("Too many structural-stability failures.")

  data.frame(
    analysis = analysis_label,
    state = states,
    state_name = vapply(states, state_name, character(1)),
    frequency = counts / success,
    success = success,
    failed = failures,
    stringsAsFactors = FALSE
  )
}

# ============================================================
# 8. Leave-one-study-out influence diagnostic
# ============================================================

leave_one_out_influence <- function(dat, full_stage) {
  c_ref <- full_stage$summary$c_common
  rows <- vector("list", nrow(dat))

  for (i in seq_len(nrow(dat))) {
    di <- dat[-i, , drop = FALSE]
    y <- di$yi
    v <- di$vi
    fits <- fit_all_meta_models(y, v)
    dep <- departures_from_fits(fits, v)$D
    cls <- classify_meta(dep, nrow(di), c_ref)
    fe <- fixed_effect_summary(y, v)

    rows[[i]] <- data.frame(
      omitted_id = dat$id[i],
      omitted_study = dat$study[i],
      omitted_year = dat$year[i],
      K = nrow(di),
      mu_EE = fe$mu,
      p_effect_EE = fe$p,
      Q = fe$Q,
      p_heterogeneity_Q = fe$Q_p,
      mu_full_ML = fits$F$mu,
      tau_full_ML = fits$F$tau,
      D_N = dep["N"],
      D_A = dep["A"],
      D_H = dep["H"],
      c_reference = c_ref,
      tau_resolution = cls$tau_n,
      selected = cls$selected,
      selected_name = state_name(cls$selected),
      stringsAsFactors = FALSE
    )
  }

  do.call(rbind, rows)
}

# ============================================================
# 9. Figures
# ============================================================

plot_contact_orders <- function(contact_all) {
  file <- file.path(OUTDIR, "Figure1_meta_contact_orders.png")
  png(file, width = 1400, height = 950, res = 160)
  old <- par(no.readonly = TRUE)
  on.exit({par(old); dev.off()}, add = TRUE)

  analyses <- unique(contact_all$analysis)
  pchs <- c(1, 4)
  ltys <- c(1, 2)
  par(mfrow = c(1, length(analyses)), mar = c(4.5, 4.5, 2.8, 1.2))

  for (aa in seq_along(analyses)) {
    z <- contact_all[contact_all$analysis == analyses[aa], , drop = FALSE]
    plot(range(z$r), range(z$Delta), type = "n", log = "xy",
         xlab = "Raw structural departure r", ylab = expression(Delta(r)),
         main = analyses[aa])
    branches <- c("Location", "Heterogeneity")
    for (j in seq_along(branches)) {
      zz <- z[z$branch == branches[j], , drop = FALSE]
      lines(zz$r, zz$Delta, type = "b", pch = pchs[j], lty = ltys[j])
    }
    legend("topleft", legend = branches, pch = pchs, lty = ltys, bty = "n")
  }
}

plot_structural_transition <- function(summary_tab) {
  file <- file.path(OUTDIR, "Figure2_before_after_ISIS4_structural_transition.png")
  png(file, width = 1400, height = 900, res = 160)
  old <- par(no.readonly = TRUE)
  on.exit({par(old); dev.off()}, add = TRUE)

  par(mfrow = c(1, 2), mar = c(5.0, 4.8, 3.0, 1.0))
  for (i in seq_len(nrow(summary_tab))) {
    D <- as.numeric(summary_tab[i, c("D_N", "D_A", "D_H")])
    names(D) <- c("Null", "Average effect", "Heterogeneity")
    ymax <- max(D, summary_tab$tau_resolution[i]) * 1.18
    bp <- barplot(D, ylim = c(0, ymax), ylab = "Hellinger departure",
                  main = paste0(summary_tab$analysis[i], "\nSelected: ", summary_tab$selected[i]))
    abline(h = summary_tab$tau_resolution[i], lty = 2)
    text(bp, D, labels = formatC(D, digits = 3, format = "f"), pos = 3, cex = 0.85)
    legend("topright", legend = "Calibrated threshold", lty = 2, bty = "n")
  }
}

plot_alpha_sensitivity <- function(sens) {
  file <- file.path(OUTDIR, "Figure3_alpha_sensitivity.png")
  png(file, width = 1350, height = 850, res = 160)
  old <- par(no.readonly = TRUE)
  on.exit({par(old); dev.off()}, add = TRUE)

  states <- c("N", "A", "H", "F")
  ymap <- setNames(seq_along(states), states)
  analyses <- unique(sens$analysis)
  pchs <- c(1, 19)

  plot(range(sens$alpha), c(0.7, 4.3), type = "n",
       xlab = expression(alpha), ylab = "Selected structural state",
       yaxt = "n", main = "Error-level sensitivity of structural selection")
  axis(2, at = seq_along(states), labels = paste0(states, ": ", vapply(states, state_name, character(1))), las = 1)

  for (i in seq_along(analyses)) {
    z <- sens[sens$analysis == analyses[i], , drop = FALSE]
    z <- z[order(z$alpha), , drop = FALSE]
    lines(z$alpha, ymap[z$selected], type = "b", pch = pchs[i], lty = i)
  }
  abline(v = PRIMARY_ALPHA, lty = 3)
  legend("bottomright", legend = analyses, pch = pchs[seq_along(analyses)],
         lty = seq_along(analyses), bty = "n")
}

plot_forest <- function(dat) {
  file <- file.path(OUTDIR, "Figure4_magnesium_forest_logOR.png")
  png(file, width = 1500, height = 1600, res = 160)
  old <- par(no.readonly = TRUE)
  on.exit({par(old); dev.off()}, add = TRUE)

  ord <- seq_len(nrow(dat))
  y <- rev(ord)
  xlim <- range(c(dat$ci_lb, dat$ci_ub), finite = TRUE)
  pad <- diff(xlim) * 0.08
  plot(c(xlim[1] - pad, xlim[2] + pad), c(0.5, nrow(dat) + 0.5), type = "n",
       xlab = "Log odds ratio for mortality", ylab = "", yaxt = "n",
       main = "Intravenous magnesium trials")
  abline(v = 0, lty = 3)

  for (i in seq_len(nrow(dat))) {
    yy <- y[i]
    segments(dat$ci_lb[i], yy, dat$ci_ub[i], yy)
    points(dat$yi[i], yy, pch = if (dat$study[i] == "ISIS-4") 19 else 1,
           cex = if (dat$study[i] == "ISIS-4") 1.2 else 0.9)
  }
  axis(2, at = y, labels = paste(dat$study, dat$year), las = 1, cex.axis = 0.72)
}

plot_loo <- function(loo) {
  file <- file.path(OUTDIR, "Figure5_leave_one_out_influence.png")
  png(file, width = 1500, height = 950, res = 160)
  old <- par(no.readonly = TRUE)
  on.exit({par(old); dev.off()}, add = TRUE)

  states <- c("N", "A", "H", "F")
  ymap <- setNames(seq_along(states), states)
  x <- seq_len(nrow(loo))
  plot(x, ymap[loo$selected], type = "p", pch = ifelse(loo$omitted_study == "ISIS-4", 19, 1),
       xaxt = "n", yaxt = "n", ylim = c(0.7, 4.3),
       xlab = "Omitted study", ylab = "Selected state",
       main = "Leave-one-study-out structural influence")
  axis(1, at = x, labels = loo$omitted_study, las = 2, cex.axis = 0.65)
  axis(2, at = seq_along(states), labels = states, las = 1)
  abline(v = which(loo$omitted_study == "ISIS-4"), lty = 2)
}

# ============================================================
# 10. Numerical self-tests and source validation
# ============================================================

run_self_tests <- function() {
  # Hellinger identity and symmetry.
  v <- c(0.1, 0.2, 0.4)
  h0 <- hellinger_meta(0, 0, 0, 0, v)
  h12 <- hellinger_meta(0.2, 0.1, -0.1, 0.3, v)
  h21 <- hellinger_meta(-0.1, 0.3, 0.2, 0.1, v)
  if (!is.finite(h0) || h0 > 1e-10) stop("Hellinger self-distance test failed.")
  if (!isTRUE(all.equal(h12, h21, tolerance = 1e-12))) stop("Hellinger symmetry test failed.")

  # Nested candidate ordering on the observed full dataset.
  fits <- fit_all_meta_models(magnesium$yi, magnesium$vi)
  dep <- departures_from_fits(fits, magnesium$vi)$D
  if (dep["N"] + 1e-7 < max(dep[c("A", "H")])) stop("Observed candidate ordering test failed.")

  # Boundary-stress projection test mimicking the high-precision ISIS-4
  # setting.  N is contained in both A and H, so the numerical projection
  # must preserve D_N >= max(D_A,D_H) even when tau_F=0 and one v_i is tiny.
  v_stress <- c(0.001, 0.03, 0.08, 0.20, 0.50)
  full_stress <- list(mu = 0.05, tau = 0)
  pN_stress <- project_meta_hellinger(full_stress, v_stress, "N")$distance
  pA_stress <- project_meta_hellinger(full_stress, v_stress, "A")$distance
  pH_stress <- project_meta_hellinger(full_stress, v_stress, "H")$distance
  if (pN_stress + 1e-12 < max(pA_stress, pH_stress)) {
    stop("Boundary-stress candidate ordering test failed.")
  }

  # Validate embedded data against published dat.li2007 example summaries.
  pre <- magnesium[magnesium$study != "ISIS-4", , drop = FALSE]
  fe_pre <- fixed_effect_summary(pre$yi, pre$vi)
  fe_all <- fixed_effect_summary(magnesium$yi, magnesium$vi)

  if (abs(fe_pre$mu - (-0.20)) > 0.03 || abs(fe_pre$Q - 41.18) > 0.35) {
    stop("Pre-ISIS-4 equal-effects validation does not match the published dat.li2007 example.")
  }
  if (abs(fe_all$mu - (-0.01)) > 0.03 || abs(fe_all$Q - 57.72) > 0.35) {
    stop("All-trial equal-effects validation does not match the published dat.li2007 example.")
  }

  invisible(TRUE)
}

# ============================================================
# 11. Run analysis
# ============================================================

cat("--- Numerical self-tests and data validation ---\n")
run_self_tests()
cat("All numerical self-tests and source validations passed.\n\n")

pre_dat <- magnesium[magnesium$study != "ISIS-4", , drop = FALSE]
all_dat <- magnesium

cat("--- Numerical contact-order diagnostic ---\n")
contact_pre <- contact_diagnostic(pre_dat$vi, "Before ISIS-4 (21 trials)")
contact_all <- contact_diagnostic(all_dat$vi, "Including ISIS-4 (22 trials)")
contact_curves <- rbind(contact_pre$curves, contact_all$curves)
contact_slopes <- rbind(contact_pre$slopes, contact_all$slopes)
print(contact_slopes, row.names = FALSE)
write_csv(contact_curves, "Table_meta_contact_curves.csv")
write_csv(contact_slopes, "Table_meta_contact_slopes.csv")
plot_contact_orders(contact_curves)
cat("Contact-order diagnostic complete.\n\n")

cat("--- Primary analysis: before ISIS-4 ---\n")
stage_pre <- analyze_stage(pre_dat, "Before ISIS-4 (21 trials)", CAL_B, SEED_CAL_PRE)
cat("Selected state:", stage_pre$summary$selected, "-", stage_pre$summary$selected_name, "\n\n")

cat("--- Primary analysis: including ISIS-4 ---\n")
stage_all <- analyze_stage(all_dat, "Including ISIS-4 (22 trials)", CAL_B, SEED_CAL_ALL)
cat("Selected state:", stage_all$summary$selected, "-", stage_all$summary$selected_name, "\n\n")

primary_summary <- rbind(stage_pre$summary, stage_all$summary)
alpha_sensitivity <- rbind(stage_pre$sensitivity, stage_all$sensitivity)
candidate_calibration <- rbind(stage_pre$calibration$candidate, stage_all$calibration$candidate)
common_calibration <- rbind(stage_pre$calibration$common, stage_all$calibration$common)

write_csv(primary_summary, "Table_primary_structural_results.csv")
write_csv(alpha_sensitivity, "Table_alpha_sensitivity.csv")
write_csv(candidate_calibration, "Table_candidate_bootstrap_calibration.csv")
write_csv(common_calibration, "Table_common_bootstrap_calibration.csv")

cat("Primary structural summary:\n")
print(primary_summary[, c(
  "analysis", "K", "mu_EE", "p_effect_EE", "Q", "p_heterogeneity_Q",
  "mu_full_ML", "tau_full_ML", "D_N", "D_A", "D_H",
  "c_common", "tau_resolution", "selected"
)], row.names = FALSE)
cat("\n")

cat("--- Parametric structural stability ---\n")
stab_pre <- structural_stability(stage_pre, STABILITY_B, SEED_STAB_PRE,
                                 "Before ISIS-4 (21 trials)", verbose = TRUE)
stab_all <- structural_stability(stage_all, STABILITY_B, SEED_STAB_ALL,
                                 "Including ISIS-4 (22 trials)", verbose = TRUE)
stability_tab <- rbind(stab_pre, stab_all)
write_csv(stability_tab, "Table_parametric_structural_stability.csv")
print(stability_tab, row.names = FALSE)
cat("\n")

cat("--- Leave-one-study-out influence diagnostic ---\n")
loo <- leave_one_out_influence(all_dat, stage_all)
write_csv(loo, "Table_leave_one_out_influence.csv")
isis_loo <- loo[loo$omitted_study == "ISIS-4", , drop = FALSE]
cat("Omitting ISIS-4 gives selected state:", isis_loo$selected,
    "-", isis_loo$selected_name, "\n\n")

# Conventional summaries, separately paper-facing.
conventional <- primary_summary[, c(
  "analysis", "K", "mu_EE", "se_EE", "p_effect_EE", "OR_EE", "OR_EE_lb", "OR_EE_ub",
  "Q", "Q_df", "p_heterogeneity_Q", "I2_percent", "mu_full_ML", "tau_full_ML"
)]
write_csv(conventional, "Table_conventional_meta_analysis_comparison.csv")

# Figures.
plot_structural_transition(primary_summary)
plot_alpha_sensitivity(alpha_sensitivity)
plot_forest(all_dat)
plot_loo(loo)

# Run specification.
spec <- c(
  "Magnesium meta-analysis structural application (boundary-robust V2)",
  paste0("Master seed: ", MASTER_SEED),
  paste0("Primary alpha: ", PRIMARY_ALPHA),
  paste0("Calibration replicates per candidate/stage: ", CAL_B),
  paste0("Structural-stability replicates per stage: ", STABILITY_B),
  "Data: embedded copy of metadat::dat.li2007 (22 randomized trials)",
  "Primary contrast: before ISIS-4 (21 trials) versus including ISIS-4 (22 trials)",
  "Working model: yi ~ N(mu, vi + tau^2), conditioning on vi",
  "Structural states: N, A, H, F",
  "Primary threshold: least-favourable common restricted-bootstrap critical value",
  "Hellinger convention: H^2 = 2(1-rho), with normalized product affinity across studies"
)
writeLines(spec, file.path(OUTDIR, "run_specification.txt"))

capture.output(sessionInfo(), file = file.path(OUTDIR, "sessionInfo.txt"))

# Simple reproducibility manifest.
files_now <- list.files(OUTDIR, full.names = TRUE)
manifest <- data.frame(
  file = basename(files_now),
  bytes = file.info(files_now)$size,
  stringsAsFactors = FALSE
)
write_csv(manifest, "manifest.csv")

cat("============================================================\n")
cat("PROGRAM COMPLETE\n")
cat("Outputs saved to:\n")
cat(normalizePath(OUTDIR, mustWork = FALSE), "\n\n")
cat("MAIN PAPER-FACING OUTPUTS\n")
cat("  Table_primary_structural_results.csv\n")
cat("  Table_conventional_meta_analysis_comparison.csv\n")
cat("  Table_meta_contact_slopes.csv\n")
cat("  Table_common_bootstrap_calibration.csv\n")
cat("  Table_alpha_sensitivity.csv\n")
cat("  Table_parametric_structural_stability.csv\n")
cat("  Table_leave_one_out_influence.csv\n")
cat("  Figure1_meta_contact_orders.png\n")
cat("  Figure2_before_after_ISIS4_structural_transition.png\n")
cat("  Figure3_alpha_sensitivity.png\n")
cat("  Figure4_magnesium_forest_logOR.png\n")
cat("  Figure5_leave_one_out_influence.png\n\n")
cat("SUPPLEMENT / REPRODUCIBILITY OUTPUTS\n")
cat("  Table_data_audit_and_effect_sizes.csv\n")
cat("  Table_meta_contact_curves.csv\n")
cat("  Table_candidate_bootstrap_calibration.csv\n")
cat("  run_specification.txt\n")
cat("  sessionInfo.txt\n")
cat("  manifest.csv\n")
cat("============================================================\n")
