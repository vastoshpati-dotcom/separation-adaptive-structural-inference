# ============================================================
# Separation-Adaptive Structural Inference at Intersections of Statistical Models
# ADVERSARIAL FINAL SIMULATION PROGRAM
#
# This script substantially revises the previous simulation program.
#
# Main changes:
#   1. The former exact-kappa Gaussian construction is NOT used as the main
#      validation experiment.  It is retained only as an optional numerical
#      benchmark because its signal collapse is true largely by construction.
#   2. The principal experiment is a Gaussian random-intercept intersection:
#
#          Y_ij = mu + b_i + eps_ij,
#          b_i ~ N(0,tau^2), eps_ij ~ N(0,1).
#
#      The location branch mu != 0 has first-order Hellinger contact, while the
#      latent-heterogeneity branch tau > 0 has naturally second-order contact
#      because the marginal covariance changes through tau^2.  These orders are
#      estimated numerically from raw parameter grids; they are NOT supplied to
#      the data-generating mechanism.
#   3. Raw mu and tau grids are chosen independently of kappa.  Hellinger
#      separation and n*Delta^2 are computed only AFTER the DGP is specified.
#   4. The proposed Hellinger selector and a ONE-common-coordinate comparator
#      are both calibrated at an explicit error level alpha, allowing an
#      adversarial recovery comparison without tuning to force a desired map.
#   5. The generalized-gamma experiment is retained as a complementary
#      first-order realization.  Its primary finite-resolution threshold is now
#      obtained from a restricted parametric bootstrap at alpha = 0.05.
#   6. The Mayo Clinic PBC application remains deliberately excluded.  It must
#      be rerun independently after the simulation program is frozen.
#
# Base R only.  No package installation is attempted.
# ============================================================

rm(list = ls())
options(stringsAsFactors = FALSE, scipen = 6, digits = 7)

# ============================================================
# 0. Reproducibility and publication-facing controls
# ============================================================

MASTER_SEED <- 20260828L
set.seed(MASTER_SEED)

OUTDIR <- "Structural_Inference_simulation_output"
if (!dir.exists(OUTDIR)) dir.create(OUTDIR, recursive = TRUE)

PRIMARY_ALPHA <- 0.05
ALPHA_GRID <- c(0.01, 0.025, 0.05, 0.10, 0.20)

# Principal adversarial random-intercept experiment.
ADV_N_GRID <- c(75L, 150L, 300L, 600L)
ADV_Q_GRID <- c(3L, 5L, 8L)
ADV_MU_GRID <- c(0.02, 0.04, 0.06, 0.08, 0.12, 0.16, 0.24)
ADV_TAU_GRID <- c(0.05, 0.08, 0.12, 0.16, 0.22, 0.30, 0.40)
ADV_CONTACT_MU_GRID <- exp(seq(log(0.002), log(0.08), length.out = 20))
ADV_CONTACT_TAU_GRID <- exp(seq(log(0.015), log(0.25), length.out = 20))
ADV_CAL_TAU_GRID <- c(0, 0.15, 0.30, 0.50)
ADV_MC_B <- 5000L
ADV_CAL_B <- 20000L
ADV_FULL_N <- 300L
ADV_FULL_Q <- 5L
ADV_FULL_MU_GRID <- c(0.04, 0.08, 0.12, 0.18)
ADV_FULL_TAU_GRID <- c(0.12, 0.18, 0.25, 0.35)

# Optional exact-kappa benchmark: retained for Supplement/reproducibility only.
BENCH_N_GRID <- c(100L, 250L, 500L, 1000L)
BENCH_M_GRID <- c(1L, 2L, 3L)
BENCH_KAPPA_GRID <- c(0.10, 0.25, 0.50, 1, 2, 4, 8, 16)

# Controlled generalized-gamma experiment.
MGG_N <- 600L
MGG_RHO <- 0.40
MGG_CAL_B <- 500L
MGG_BOOT_B <- 500L
MGG_FIXED_C_GRID <- c(0.50, 0.75, 1.00, 1.25, 1.50)

# Compatibility aliases used by the inherited robust MGG engine.
PRIMARY_C_TAU <- 0.50       # secondary fixed-c reference only
C_TAU_GRID <- MGG_FIXED_C_GRID

# Numerical controls inherited from the previously validated MGG engine.
HELLINGER_EPS <- 1e-10
HELLINGER_RELTOL <- 1e-7
OPT_MAXIT <- 1200L
TIE_TOL <- 1e-10
ORDER_TOL <- 1e-6
PROJECTION_TOL <- 1e-6

# Independent random streams.
SEED_ADV_CAL <- MASTER_SEED + 101L
SEED_ADV_MC <- MASTER_SEED + 102L
SEED_ADV_FULL <- MASTER_SEED + 103L
SEED_MGG_DATA <- MASTER_SEED + 201L
SEED_MGG_CAL <- MASTER_SEED + 202L
SEED_MGG_BOOT <- MASTER_SEED + 203L

RUN_ADVERSARIAL_EXPERIMENT <- TRUE
RUN_EXACT_KAPPA_BENCHMARK <- TRUE
RUN_MGG_CONTACT_DIAGNOSTIC <- TRUE
RUN_MGG_CONTROLLED_EXPERIMENT <- TRUE

cat("============================================================\n")
cat("ADVERSARIAL FINAL SIMULATION PROGRAM\n")
cat("Master seed:", MASTER_SEED, "\n")
cat("Output directory:", normalizePath(OUTDIR, mustWork = FALSE), "\n")
cat("Primary error level alpha:", PRIMARY_ALPHA, "\n")
cat("Adversarial Monte Carlo replicates:", ADV_MC_B, "\n")
cat("Adversarial calibration replicates:", ADV_CAL_B, "\n")
cat("MGG restricted-bootstrap calibration replicates:", MGG_CAL_B, "\n")
cat("MGG joint-row bootstrap replicates:", MGG_BOOT_B, "\n")
cat("============================================================\n\n")

# ============================================================
# 1. Basic utilities
# ============================================================

clamp <- function(x, lo = 1e-12, hi = 1 - 1e-12) {
  pmin(pmax(x, lo), hi)
}

entropy_prob <- function(p) {
  p <- as.numeric(p)
  p <- p[is.finite(p) & p > 0]
  if (!length(p)) return(NA_real_)
  -sum(p * log(p))
}

ar1_cor <- function(q, rho = 0.4) {
  outer(seq_len(q), seq_len(q), function(i, j) rho^abs(i - j))
}

rmvnorm_base <- function(n, R) {
  stopifnot(is.matrix(R), nrow(R) == ncol(R))
  L <- chol(R)
  Z <- matrix(rnorm(n * nrow(R)), nrow = n, ncol = nrow(R))
  Z %*% L
}

write_csv <- function(x, filename, row.names = FALSE) {
  write.csv(x, file.path(OUTDIR, filename), row.names = row.names)
}

q_emp <- function(x, prob) {
  as.numeric(quantile(x[is.finite(x)], probs = prob, names = FALSE, type = 8))
}

# ============================================================
# 2. Principal adversarial model: Gaussian location x random-intercept variance
# ============================================================
#
# Cluster model with q observations per independent cluster:
#
#   Y_ij = mu + b_i + eps_ij,
#   b_i ~ N(0,tau^2), eps_ij ~ N(0,1).
#
# The transformed cluster mean
#
#   Z_i = sqrt(q) * mean_j(Y_ij)
#
# satisfies
#
#   Z_i ~ N(m, v),   m = sqrt(q) mu,   v = 1 + q tau^2.
#
# The orthogonal within-cluster contrasts are N(0,1) under every candidate
# state, so all structural Hellinger comparisons reduce exactly to this one
# Gaussian coordinate.
#
# Candidate model lattice:
#   M_0 : mu = 0, tau = 0
#   M_L : tau = 0                 (location branch)
#   M_H : mu = 0                  (latent-heterogeneity branch)
#   M_F : unrestricted mu, tau
#
# Hence M_0 = M_L intersect M_H.  The reported disjoint states are
# N0, L, H, F.
# ============================================================

normal_affinity_mv1 <- function(m1, v1, m2 = 0, v2 = 1) {
  if (any(!is.finite(c(m1, v1, m2, v2))) || any(v1 <= 0) || any(v2 <= 0)) {
    stop("Normal Hellinger arguments must be finite with positive variances.")
  }
  sqrt(2 * sqrt(v1 * v2) / (v1 + v2)) *
    exp(-(m1 - m2)^2 / (4 * (v1 + v2)))
}

normal_hellinger_mv1 <- function(m1, v1, m2 = 0, v2 = 1) {
  rho <- normal_affinity_mv1(m1, v1, m2, v2)
  sqrt(pmax(0, 2 * (1 - pmin(pmax(rho, 0), 1))))
}

ri_true_mv <- function(branch = c("N0", "L", "H", "F"), value1 = 0, value2 = 0, q) {
  branch <- match.arg(branch)
  if (branch == "N0") {
    mu <- 0
    tau <- 0
  } else if (branch == "L") {
    mu <- value1
    tau <- 0
  } else if (branch == "H") {
    mu <- 0
    tau <- value1
  } else {
    mu <- value1
    tau <- value2
  }
  if (!is.finite(mu) || !is.finite(tau) || tau < 0) stop("Invalid RI parameter.")
  c(mu = mu, tau = tau, m = sqrt(q) * mu, v = 1 + q * tau^2)
}

simulate_ri_sufficient <- function(B, n, m, v) {
  zbar <- rnorm(B, mean = m, sd = sqrt(v / n))
  s2_centered_mle <- v * rchisq(B, df = n - 1) / n
  list(zbar = zbar, s2 = s2_centered_mle)
}

ri_departures_from_sufficient <- function(zbar, s2, q) {
  m_hat <- as.numeric(zbar)
  v_hat <- pmax(as.numeric(s2), 1)

  D0 <- normal_hellinger_mv1(m_hat, v_hat, 0, 1)

  # Projection onto M_L: mean is unrestricted, variance is fixed at 1.
  DL <- normal_hellinger_mv1(m_hat, v_hat, m_hat, 1)

  # Projection onto M_H: mean is fixed at 0 and v0 >= 1 is optimized.
  # Maximizing the Gaussian affinity gives
  #   v0^2 - m_hat^2 v0 - v_hat^2 = 0.
  vH_proj <- (m_hat^2 + sqrt(m_hat^4 + 4 * v_hat^2)) / 2
  vH_proj <- pmax(vH_proj, 1)
  DH <- normal_hellinger_mv1(m_hat, v_hat, 0, vH_proj)

  mu_hat <- m_hat / sqrt(q)
  tau_hat <- sqrt(pmax(v_hat - 1, 0) / q)

  list(
    D0 = D0,
    DL = DL,
    DH = DH,
    m_hat = m_hat,
    v_hat = v_hat,
    mu_hat = mu_hat,
    tau_hat = tau_hat,
    vH_proj = vH_proj
  )
}

ri_classify_hellinger <- function(dep, n, c_common) {
  tau_H <- c_common / sqrt(n)
  D0 <- dep$D0
  DL <- dep$DL
  DH <- dep$DH
  out <- rep(NA_character_, length(D0))

  n0 <- D0 <= tau_H
  out[n0] <- "N0"

  rest <- !n0
  L_adm <- DL <= tau_H
  H_adm <- DH <= tau_H

  out[rest & L_adm & !H_adm] <- "L"
  out[rest & !L_adm & H_adm] <- "H"

  both <- rest & L_adm & H_adm
  out[both & (DL <= DH)] <- "L"
  out[both & (DL > DH)] <- "H"

  out[rest & !L_adm & !H_adm] <- "F"
  out
}

ri_classify_coordinate <- function(dep, b_common) {
  a_mu <- abs(dep$mu_hat)
  a_tau <- dep$tau_hat
  out <- rep(NA_character_, length(a_mu))
  mu_small <- a_mu <= b_common
  tau_small <- a_tau <= b_common
  out[mu_small & tau_small] <- "N0"
  out[!mu_small & tau_small] <- "L"
  out[mu_small & !tau_small] <- "H"
  out[!mu_small & !tau_small] <- "F"
  out
}

ri_true_distances <- function(branch = c("N0", "L", "H", "F"), value1 = 0, value2 = 0, q) {
  branch <- match.arg(branch)
  par <- ri_true_mv(branch, value1, value2, q)
  m <- par["m"]
  v <- par["v"]
  D0 <- normal_hellinger_mv1(m, v, 0, 1)
  DL <- normal_hellinger_mv1(m, v, m, 1)
  vH <- pmax(1, (m^2 + sqrt(m^4 + 4 * v^2)) / 2)
  DH <- normal_hellinger_mv1(m, v, 0, vH)

  G <- if (branch == "N0") {
    0
  } else if (branch == "L") {
    min(D0, DH)
  } else if (branch == "H") {
    min(D0, DL)
  } else {
    min(D0, DL, DH)
  }

  c(D_intersection = D0, G_wrong_model = G, D_to_L = DL, D_to_H = DH)
}

run_ri_self_tests <- function() {
  if (normal_hellinger_mv1(0, 1, 0, 1) > 1e-12) {
    stop("RI self-distance test failed.")
  }
  dep <- ri_departures_from_sufficient(c(0.2, 0), c(1.3, 1), q = 5)
  if (any(dep$D0 + 1e-10 < pmax(dep$DL, dep$DH))) {
    stop("RI candidate-model distance ordering failed.")
  }
  invisible(TRUE)
}

# ============================================================
# 3. Error calibration for the adversarial model
# ============================================================
# Calibration is performed on candidate-null simulations and is independent of
# the alternative raw grids.  The Hellinger selector uses the least-favourable
# maximum critical value.  The coordinate comparator is calibrated in parallel
# using ONE common raw-coordinate cutoff.
# ============================================================

ri_calibrate_one <- function(n, q, alpha_grid = ALPHA_GRID, B = ADV_CAL_B, seed) {
  set.seed(seed)
  records <- list()
  rr <- 1L

  add_scenario <- function(candidate, nuisance, m, v, distance_type, coordinate_type) {
    ss <- simulate_ri_sufficient(B, n, m, v)
    dep <- ri_departures_from_sufficient(ss$zbar, ss$s2, q)

    T_H <- switch(
      distance_type,
      D0 = sqrt(n) * dep$D0,
      DL = sqrt(n) * dep$DL,
      DH = sqrt(n) * dep$DH
    )

    T_C <- switch(
      coordinate_type,
      max = pmax(abs(dep$mu_hat), dep$tau_hat),
      mu = abs(dep$mu_hat),
      tau = dep$tau_hat
    )

    for (aa in alpha_grid) {
      records[[rr]] <<- data.frame(
        n = n,
        q = q,
        candidate = candidate,
        nuisance = nuisance,
        alpha = aa,
        c_candidate = q_emp(T_H, 1 - aa),
        b_candidate = q_emp(T_C, 1 - aa),
        stringsAsFactors = FALSE
      )
      rr <<- rr + 1L
    }
  }

  add_scenario("M0", "intersection", 0, 1, "D0", "max")

  # M_L: the null distribution of distance to M_L is shift invariant.
  add_scenario("M_L", "mu=0.25", sqrt(q) * 0.25, 1, "DL", "tau")

  # M_H: calibrate over a nuisance heterogeneity grid and take the maximum.
  for (tv in ADV_CAL_TAU_GRID) {
    add_scenario(
      "M_H",
      paste0("tau=", format(tv, trim = TRUE)),
      0,
      1 + q * tv^2,
      "DH",
      "mu"
    )
  }

  cand <- do.call(rbind, records)
  common <- do.call(
    rbind,
    lapply(alpha_grid, function(aa) {
      z <- cand[cand$alpha == aa, , drop = FALSE]
      data.frame(
        n = n,
        q = q,
        alpha = aa,
        c_common = max(z$c_candidate, na.rm = TRUE),
        b_common = max(z$b_candidate, na.rm = TRUE),
        stringsAsFactors = FALSE
      )
    })
  )

  list(candidate = cand, common = common)
}

ri_calibrate_grid <- function() {
  cand <- list()
  common <- list()
  rr <- 1L
  for (n in ADV_N_GRID) {
    for (q in ADV_Q_GRID) {
      ans <- ri_calibrate_one(
        n = n,
        q = q,
        alpha_grid = ALPHA_GRID,
        B = ADV_CAL_B,
        seed = SEED_ADV_CAL + 1000L * n + 10L * q
      )
      cand[[rr]] <- ans$candidate
      common[[rr]] <- ans$common
      rr <- rr + 1L
    }
  }
  list(candidate = do.call(rbind, cand), common = do.call(rbind, common))
}

# ============================================================
# 4. Natural contact-order diagnostic: raw grids, post-hoc Hellinger separation
# ============================================================

ri_contact_diagnostic <- function() {
  rows <- list()
  rr <- 1L

  for (q in ADV_Q_GRID) {
    for (mu in ADV_CONTACT_MU_GRID) {
      d <- ri_true_distances("L", value1 = mu, q = q)
      rows[[rr]] <- data.frame(
        branch = "Location",
        q = q,
        raw_scale = mu,
        Delta = d["D_intersection"],
        stringsAsFactors = FALSE
      )
      rr <- rr + 1L
    }

    for (tau in ADV_CONTACT_TAU_GRID) {
      d <- ri_true_distances("H", value1 = tau, q = q)
      rows[[rr]] <- data.frame(
        branch = "Heterogeneity",
        q = q,
        raw_scale = tau,
        Delta = d["D_intersection"],
        stringsAsFactors = FALSE
      )
      rr <- rr + 1L
    }
  }

  curves <- do.call(rbind, rows)
  slopes <- do.call(
    rbind,
    lapply(split(curves, interaction(curves$branch, curves$q, drop = TRUE)), function(z) {
      z <- z[order(z$raw_scale), , drop = FALSE]
      k <- max(6L, floor(nrow(z) / 2))
      z0 <- z[seq_len(k), , drop = FALSE]
      fit <- lm(log(Delta) ~ log(raw_scale), data = z0)
      data.frame(
        branch = z$branch[1],
        q = z$q[1],
        m_hat = unname(coef(fit)[2]),
        intercept = unname(coef(fit)[1]),
        R2 = summary(fit)$r.squared,
        raw_min = min(z0$raw_scale),
        raw_max = max(z0$raw_scale),
        n_local_points = nrow(z0),
        stringsAsFactors = FALSE
      )
    })
  )
  rownames(slopes) <- NULL
  list(curves = curves, slopes = slopes)
}

validate_ri_contact <- function(ans) {
  loc <- ans$slopes$m_hat[ans$slopes$branch == "Location"]
  het <- ans$slopes$m_hat[ans$slopes$branch == "Heterogeneity"]
  if (any(!is.finite(c(loc, het)))) stop("RI contact slopes are non-finite.")
  if (any(loc < 0.85 | loc > 1.15)) stop("Location branch is not numerically first order.")
  if (any(het < 1.70 | het > 2.20)) stop("Heterogeneity branch is not numerically second order.")
  invisible(TRUE)
}

plot_ri_contact <- function(ans, file = file.path(OUTDIR, "Figure1_adversarial_contact_orders.png")) {
  png(file, width = 1500, height = 800, res = 160)
  old <- par(no.readonly = TRUE)
  on.exit({par(old); dev.off()}, add = TRUE)
  par(mfrow = c(1, 2), mar = c(4.3, 4.5, 2.3, 1.0))
  pchs <- c(1, 2, 4)
  ltys <- c(1, 2, 3)

  for (bb in c("Location", "Heterogeneity")) {
    zall <- ans$curves[ans$curves$branch == bb, , drop = FALSE]
    plot(
      range(zall$raw_scale), range(zall$Delta), type = "n", log = "xy",
      xlab = if (bb == "Location") expression(abs(mu)) else expression(tau),
      ylab = expression(Delta(r)),
      main = paste(bb, "branch")
    )
    for (ii in seq_along(ADV_Q_GRID)) {
      qq <- ADV_Q_GRID[ii]
      z <- zall[zall$q == qq, , drop = FALSE]
      lines(z$raw_scale, z$Delta, type = "b", pch = pchs[ii], lty = ltys[ii])
    }
    legend("topleft", legend = paste0("q=", ADV_Q_GRID), pch = pchs, lty = ltys, bty = "n")
  }
}

# ============================================================
# 5. Adversarial repeated-sample recovery: raw parameter grids, not kappa grids
# ============================================================

state_frequency <- function(sel, state) mean(sel == state, na.rm = TRUE)

ri_run_configuration <- function(n, q, truth, value1, value2 = 0, c_common, b_common, B, seed) {
  set.seed(seed)
  par <- ri_true_mv(truth, value1, value2, q)
  ss <- simulate_ri_sufficient(B, n, par["m"], par["v"])
  dep <- ri_departures_from_sufficient(ss$zbar, ss$s2, q)

  sel_H <- ri_classify_hellinger(dep, n, c_common)
  sel_C <- ri_classify_coordinate(dep, b_common)
  td <- ri_true_distances(truth, value1, value2, q)

  states <- c("N0", "L", "H", "F")
  out <- data.frame(
    n = n,
    q = q,
    truth = truth,
    value1 = value1,
    value2 = value2,
    mu = par["mu"],
    tau = par["tau"],
    alpha = PRIMARY_ALPHA,
    c_common = c_common,
    tau_H = c_common / sqrt(n),
    b_common = b_common,
    Delta_intersection = td["D_intersection"],
    G_wrong_model = td["G_wrong_model"],
    kappa_posthoc = n * td["D_intersection"]^2,
    kappa_G_posthoc = n * td["G_wrong_model"]^2,
    B = B,
    success_hellinger = sum(sel_H == truth, na.rm = TRUE),
    success_coordinate = sum(sel_C == truth, na.rm = TRUE),
    recovery_hellinger = mean(sel_H == truth),
    recovery_coordinate = mean(sel_C == truth),
    stringsAsFactors = FALSE
  )

  for (s in states) {
    out[[paste0("pH_", s)]] <- state_frequency(sel_H, s)
    out[[paste0("pC_", s)]] <- state_frequency(sel_C, s)
  }

  # A regular estimation benchmark for the location coordinate.
  out$scaled_mu_mse <- n * q * mean((dep$mu_hat - par["mu"])^2)
  out
}

ri_run_adversarial_mc <- function(cal_common) {
  rows <- list()
  rr <- 1L

  for (n in ADV_N_GRID) {
    for (q in ADV_Q_GRID) {
      cal <- cal_common[
        cal_common$n == n & cal_common$q == q & abs(cal_common$alpha - PRIMARY_ALPHA) < 1e-12,
        , drop = FALSE
      ]
      if (nrow(cal) != 1L) stop("Missing adversarial calibration row.")

      # Null configuration verifies the declared finite-resolution error behavior.
      rows[[rr]] <- ri_run_configuration(
        n, q, "N0", 0, 0, cal$c_common, cal$b_common,
        B = ADV_MC_B,
        seed = SEED_ADV_MC + n * 1000L + q * 10L
      )
      rr <- rr + 1L

      for (mu in ADV_MU_GRID) {
        rows[[rr]] <- ri_run_configuration(
          n, q, "L", mu, 0, cal$c_common, cal$b_common,
          B = ADV_MC_B,
          seed = SEED_ADV_MC + n * 100000L + q * 1000L + as.integer(round(mu * 10000))
        )
        rr <- rr + 1L
      }

      for (tau in ADV_TAU_GRID) {
        rows[[rr]] <- ri_run_configuration(
          n, q, "H", tau, 0, cal$c_common, cal$b_common,
          B = ADV_MC_B,
          seed = SEED_ADV_MC + 50000000L + n * 100000L + q * 1000L + as.integer(round(tau * 10000))
        )
        rr <- rr + 1L
      }
    }
  }

  do.call(rbind, rows)
}

ri_run_full_state_stress <- function(cal_common) {
  n <- ADV_FULL_N
  q <- ADV_FULL_Q
  cal <- cal_common[
    cal_common$n == n & cal_common$q == q & abs(cal_common$alpha - PRIMARY_ALPHA) < 1e-12,
    , drop = FALSE
  ]
  if (nrow(cal) != 1L) stop("Missing full-state calibration row.")

  rows <- list()
  rr <- 1L
  for (mu in ADV_FULL_MU_GRID) {
    for (tau in ADV_FULL_TAU_GRID) {
      rows[[rr]] <- ri_run_configuration(
        n, q, "F", mu, tau, cal$c_common, cal$b_common,
        B = ADV_MC_B,
        seed = SEED_ADV_FULL + as.integer(round(mu * 10000)) * 100L + as.integer(round(tau * 10000))
      )
      rr <- rr + 1L
    }
  }
  do.call(rbind, rows)
}

ri_recovery_summary <- function(res) {
  z <- res[res$truth %in% c("L", "H"), , drop = FALSE]
  aggregate(
    cbind(recovery_hellinger, recovery_coordinate, scaled_mu_mse) ~ truth + n + q,
    data = z,
    FUN = mean
  )
}

plot_ri_recovery_kappa <- function(res, file = file.path(OUTDIR, "Figure2_adversarial_recovery_vs_posthoc_kappa.png")) {
  png(file, width = 1500, height = 800, res = 160)
  old <- par(no.readonly = TRUE)
  on.exit({par(old); dev.off()}, add = TRUE)
  par(mfrow = c(1, 2), mar = c(4.3, 4.5, 2.3, 1.0))

  for (truth in c("L", "H")) {
    z <- res[res$truth == truth & res$kappa_posthoc > 0, , drop = FALSE]
    x <- z$kappa_posthoc
    plot(
      range(x), c(0, 1), type = "n", log = "x",
      xlab = expression(n * Delta^2 ~ "(computed post hoc)"),
      ylab = "Structural recovery probability",
      main = if (truth == "L") "Location branch" else "Random-effect branch"
    )
    points(x, z$recovery_hellinger, pch = 1)
    points(x, z$recovery_coordinate, pch = 4)
    if (nrow(z) >= 5L) {
      lo1 <- lowess(log10(x), z$recovery_hellinger, f = 0.45)
      lo2 <- lowess(log10(x), z$recovery_coordinate, f = 0.45)
      lines(10^lo1$x, lo1$y, lty = 1)
      lines(10^lo2$x, lo2$y, lty = 2)
    }
    legend("bottomright", legend = c("Hellinger selector", "One common coordinate cutoff"), pch = c(1, 4), lty = c(1, 2), bty = "n")
  }
}

plot_ri_recovery_raw <- function(res, q0 = 5L, file = file.path(OUTDIR, "Figure3_adversarial_recovery_raw_scale.png")) {
  png(file, width = 1500, height = 800, res = 160)
  old <- par(no.readonly = TRUE)
  on.exit({par(old); dev.off()}, add = TRUE)
  par(mfrow = c(1, 2), mar = c(4.3, 4.5, 2.3, 1.0))
  pchs <- c(1, 2, 4, 5)

  for (truth in c("L", "H")) {
    zall <- res[res$truth == truth & res$q == q0, , drop = FALSE]
    xname <- if (truth == "L") "mu" else "tau"
    xr <- range(zall[[xname]])
    plot(xr, c(0, 1), type = "n",
         xlab = if (truth == "L") expression(abs(mu)) else expression(tau),
         ylab = "Recovery probability",
         main = paste(if (truth == "L") "Location" else "Random-effect", "branch, q =", q0))
    for (ii in seq_along(ADV_N_GRID)) {
      nn <- ADV_N_GRID[ii]
      z <- zall[zall$n == nn, , drop = FALSE]
      ord <- order(z[[xname]])
      z <- z[ord, , drop = FALSE]
      lines(z[[xname]], z$recovery_hellinger, type = "b", pch = pchs[ii], lty = 1)
      lines(z[[xname]], z$recovery_coordinate, type = "b", pch = pchs[ii], lty = 2)
    }
    legend("bottomright", legend = c("Hellinger", "common coordinate"), lty = c(1, 2), bty = "n")
    legend("topleft", legend = paste0("n=", ADV_N_GRID), pch = pchs, lty = 0, bty = "n", ncol = 2)
  }
}

solve_raw_thresholds <- function(n, q, c_common) {
  target <- c_common / sqrt(n)
  f_mu <- function(mu) normal_hellinger_mv1(sqrt(q) * mu, 1, 0, 1) - target
  f_tau <- function(tau) normal_hellinger_mv1(0, 1 + q * tau^2, 0, 1) - target

  up_mu <- 0.1
  while (f_mu(up_mu) < 0 && up_mu < 10) up_mu <- up_mu * 2
  up_tau <- 0.1
  while (f_tau(up_tau) < 0 && up_tau < 10) up_tau <- up_tau * 2

  c(
    mu_star = uniroot(f_mu, c(0, up_mu), tol = 1e-10)$root,
    tau_star = uniroot(f_tau, c(0, up_tau), tol = 1e-10)$root
  )
}

ri_threshold_geometry <- function(cal_common) {
  rows <- list()
  rr <- 1L
  for (n in ADV_N_GRID) {
    for (q in ADV_Q_GRID) {
      z <- cal_common[
        cal_common$n == n & cal_common$q == q & abs(cal_common$alpha - PRIMARY_ALPHA) < 1e-12,
        , drop = FALSE
      ]
      th <- solve_raw_thresholds(n, q, z$c_common)
      rows[[rr]] <- data.frame(
        n = n, q = q, alpha = PRIMARY_ALPHA,
        c_common = z$c_common, b_common = z$b_common,
        mu_star = th["mu_star"], tau_star = th["tau_star"],
        b_over_mu_star = z$b_common / th["mu_star"],
        b_over_tau_star = z$b_common / th["tau_star"],
        stringsAsFactors = FALSE
      )
      rr <- rr + 1L
    }
  }
  do.call(rbind, rows)
}

ri_threshold_rate_summary <- function(tab) {
  rows <- list()
  rr <- 1L
  for (q in sort(unique(tab$q))) {
    z <- tab[tab$q == q, , drop = FALSE]
    z <- z[order(z$n), , drop = FALSE]
    fits <- list(
      location = lm(log(mu_star) ~ log(n), data = z),
      heterogeneity = lm(log(tau_star) ~ log(n), data = z),
      common_coordinate = lm(log(b_common) ~ log(n), data = z)
    )
    for (nm in names(fits)) {
      ff <- fits[[nm]]
      rows[[rr]] <- data.frame(
        q = q,
        threshold = nm,
        n_rate = unname(coef(ff)[2]),
        R2 = summary(ff)$r.squared,
        stringsAsFactors = FALSE
      )
      rr <- rr + 1L
    }
  }
  do.call(rbind, rows)
}

plot_ri_threshold_geometry <- function(tab, q0 = 5L, file = file.path(OUTDIR, "Figure4_coordinate_nonadaptation_natural_model.png")) {
  z <- tab[tab$q == q0, , drop = FALSE]
  z <- z[order(z$n), , drop = FALSE]
  png(file, width = 1250, height = 850, res = 160)
  old <- par(no.readonly = TRUE)
  on.exit({par(old); dev.off()}, add = TRUE)
  yr <- range(c(z$mu_star, z$tau_star, z$b_common))
  plot(z$n, z$mu_star, type = "b", pch = 1, lty = 1, log = "xy",
       ylim = yr, xlab = "Number of independent clusters n", ylab = "Raw structural threshold",
       main = paste("Natural coordinate nonadaptation, q =", q0))
  lines(z$n, z$tau_star, type = "b", pch = 2, lty = 2)
  lines(z$n, z$b_common, type = "b", pch = 4, lty = 3)
  legend("topright", legend = c("Hellinger-equivalent location threshold", "Hellinger-equivalent random-effect threshold", "one calibrated coordinate threshold"),
         pch = c(1, 2, 4), lty = c(1, 2, 3), bty = "n")
}

# ============================================================
# 6. Optional exact-kappa benchmark -- validation only, not main evidence
# ============================================================

normal_hellinger_sq_equalvar <- function(delta) {
  2 * (-expm1(-(delta^2) / 8))
}

delta_from_exact_kappa <- function(kappa, n) {
  if (!is.finite(kappa) || kappa < 0 || kappa >= 2 * n) stop("Invalid kappa.")
  if (kappa == 0) return(0)
  sqrt(-8 * log1p(-kappa / (2 * n)))
}

exact_kappa_benchmark <- function() {
  rows <- list()
  rr <- 1L
  for (n in BENCH_N_GRID) {
    for (m in BENCH_M_GRID) {
      for (kap in BENCH_KAPPA_GRID) {
        delta <- delta_from_exact_kappa(kap, n)
        rows[[rr]] <- data.frame(
          n = n,
          m = m,
          kappa_target = kap,
          delta = delta,
          t = delta^(1 / m),
          kappa_check = n * normal_hellinger_sq_equalvar(delta),
          stringsAsFactors = FALSE
        )
        rr <- rr + 1L
      }
    }
  }
  do.call(rbind, rows)
}


# 4. Generalized-gamma distribution and Gaussian-copula simulator
# ============================================================

# Stacy parameterization:
#
# f(x;a,d,p)
#   = p / {a^d Gamma(d/p)}
#     x^(d-1) exp[-(x/a)^p], x>0.
#
# Candidate models:
#
#   M_E  : d = 1, p = 1
#   M_G  : p = 1
#   M_W  : d = p
#   M_GG : unrestricted
#
# Reported disjoint structural labels are E, G, W, GG.
#
dgg <- function(x, a, d, p, log = FALSE) {
  if (length(a) != 1L ||
      length(d) != 1L ||
      length(p) != 1L ||
      !is.finite(a) ||
      !is.finite(d) ||
      !is.finite(p) ||
      a <= 0 ||
      d <= 0 ||
      p <= 0) {

    if (log) return(rep(-Inf, length(x)))
    return(rep(0, length(x)))
  }

  lx <- rep(-Inf, length(x))
  ok <- is.finite(x) & x > 0

  if (any(ok)) {
    z <- p * (log(x[ok]) - log(a))
    pow <- exp(pmin(z, 709))
    pow[z > 709] <- Inf

    lx[ok] <-
      log(p) -
      d * log(a) -
      lgamma(d / p) +
      (d - 1) * log(x[ok]) -
      pow
  }

  if (log) lx else exp(lx)
}

pgg <- function(q, a, d, p) {
  out <- numeric(length(q))

  ok <- is.finite(q) & q > 0

  out[ok] <- pgamma(
    (q[ok] / a)^p,
    shape = d / p,
    scale = 1
  )

  out[q == Inf] <- 1

  clamp(out, 0, 1)
}

qgg <- function(prob, a, d, p) {
  prob <- clamp(prob)

  a * qgamma(
    prob,
    shape = d / p,
    scale = 1
  )^(1 / p)
}

simulate_mgg <- function(n, pars, R) {
  q <- nrow(pars)

  stopifnot(
    all(c("a", "d", "p") %in% colnames(pars)),
    nrow(R) == q,
    ncol(R) == q
  )

  Z <- rmvnorm_base(n, R)
  U <- clamp(pnorm(Z))

  X <- matrix(
    NA_real_,
    nrow = n,
    ncol = q
  )

  for (j in seq_len(q)) {
    X[, j] <- qgg(
      U[, j],
      pars[j, "a"],
      pars[j, "d"],
      pars[j, "p"]
    )
  }

  colnames(X) <- paste0("X", seq_len(q))
  X
}


# ============================================================
# 5. Robust marginal maximum-likelihood fitting
#
# This is the same multi-start BFGS/Nelder-Mead engine that previously
# completed the 500-bootstrap PBC application successfully.
# ============================================================

unpack_margin <- function(
    eta,
    model = c("E", "G", "W", "GG")) {

  model <- match.arg(model)
  eta <- as.numeric(eta)

  if (model == "E") {
    a <- exp(eta[1])
    d <- 1
    p <- 1

  } else if (model == "G") {
    a <- exp(eta[1])
    d <- exp(eta[2])
    p <- 1

  } else if (model == "W") {
    a <- exp(eta[1])
    p <- exp(eta[2])
    d <- p

  } else {
    a <- exp(eta[1])
    d <- exp(eta[2])
    p <- exp(eta[3])
  }

  c(
    a = as.numeric(a),
    d = as.numeric(d),
    p = as.numeric(p)
  )
}

nll_margin_eta <- function(eta, x, model) {
  par <- unpack_margin(eta, model)

  ll <- dgg(
    x,
    a = par["a"],
    d = par["d"],
    p = par["p"],
    log = TRUE
  )

  if (any(!is.finite(ll))) return(1e100)

  val <- -sum(ll)

  if (!is.finite(val)) 1e100 else val
}

default_starts <- function(x, model) {
  x <- x[is.finite(x) & x > 0]

  med <- max(median(x), .Machine$double.eps)
  mn <- max(mean(x), .Machine$double.eps)

  cv <- sd(x) / mn

  if (!is.finite(cv) || cv <= 0) {
    cv <- 1
  }

  if (model == "E") {
    return(list(log(mn)))
  }

  if (model == "G") {
    d0 <- min(max(1 / cv^2, 0.15), 20)
    a0 <- mn / d0

    return(
      list(
        log(c(a0, d0)),
        log(c(med, 1)),
        log(c(med, 2))
      )
    )
  }

  if (model == "W") {
    return(
      list(
        log(c(med, 0.75)),
        log(c(med, 1.00)),
        log(c(med, 1.50)),
        log(c(med, 2.00))
      )
    )
  }

  list(
    log(c(med, 1.00, 1.00)),
    log(c(mn, 1.00, 1.00)),
    log(c(med, 2.00, 1.00)),
    log(c(med, 1.00, 1.50)),
    log(c(med, 2.00, 1.50)),
    log(c(med, 0.75, 0.75))
  )
}

fit_margin <- function(
    x,
    model = c("E", "G", "W", "GG"),
    start_eta = NULL,
    fast = FALSE) {

  model <- match.arg(model)

  x <- as.numeric(x)
  x <- x[is.finite(x) & x > 0]

  if (length(x) < 20L) {
    stop("At least 20 positive observations are required.")
  }

  starts <- if (!is.null(start_eta)) {
    s0 <- as.numeric(start_eta)

    if (fast) {
      list(
        s0,
        s0 + rep(log(1.03), length(s0)),
        s0 - rep(log(1.03), length(s0))
      )
    } else {
      c(
        list(s0),
        default_starts(x, model)
      )
    }
  } else {
    default_starts(x, model)
  }

  fits <- vector(
    "list",
    length(starts)
  )

  for (i in seq_along(starts)) {
    st <- as.numeric(starts[[i]])

    fit_i <- tryCatch(
      optim(
        par = st,
        fn = nll_margin_eta,
        x = x,
        model = model,
        method = "BFGS",
        control = list(
          maxit = if (fast) 500L else OPT_MAXIT,
          reltol = 1e-10
        ),
        hessian = !fast
      ),
      error = function(e) NULL
    )

    if (is.null(fit_i) ||
        !is.finite(fit_i$value) ||
        fit_i$value >= 1e90) {

      fit_i <- tryCatch(
        optim(
          par = st,
          fn = nll_margin_eta,
          x = x,
          model = model,
          method = "Nelder-Mead",
          control = list(
            maxit = if (fast) 700L else OPT_MAXIT
          ),
          hessian = FALSE
        ),
        error = function(e) NULL
      )
    }

    fits[[i]] <- fit_i
  }

  ok <- vapply(
    fits,
    function(z) {
      !is.null(z) &&
        is.finite(z$value) &&
        z$value < 1e90
    },
    logical(1)
  )

  if (!any(ok)) {
    stop(
      "All optimization attempts failed for model ",
      model,
      "."
    )
  }

  vals <- vapply(
    fits[ok],
    function(z) z$value,
    numeric(1)
  )

  best <-
    fits[ok][[which.min(vals)]]

  par_hat <-
    unpack_margin(best$par, model)

  if (any(!is.finite(par_hat)) ||
      any(par_hat <= 0)) {
    stop(
      "Invalid fitted parameters for model ",
      model,
      "."
    )
  }

  k <- length(best$par)
  logLik <- -best$value

  list(
    model = model,
    par = par_hat,
    eta = as.numeric(best$par),
    logLik = logLik,
    AIC = -2 * logLik + 2 * k,
    BIC = -2 * logLik + log(length(x)) * k,
    convergence = best$convergence
  )
}

fit_all_models <- function(x) {
  mods <- c("E", "G", "W", "GG")

  out <- lapply(
    mods,
    function(m) fit_margin(x, m)
  )

  names(out) <- mods
  out
}

fit_all_models_bootstrap <- function(
    x,
    point_allfits) {

  mods <- c("E", "G", "W", "GG")

  out <- lapply(
    mods,
    function(m) {
      fit_margin(
        x,
        model = m,
        start_eta = point_allfits[[m]]$eta,
        fast = TRUE
      )
    }
  )

  names(out) <- mods
  out
}


# ============================================================
# 6. Numerical Hellinger distance and robust projections
# ============================================================

hellinger_gg <- function(
    par1,
    par2,
    eps = HELLINGER_EPS,
    rel.tol = HELLINGER_RELTOL,
    subdivisions = 1200L) {

  par1 <- c(
    a = as.numeric(par1["a"]),
    d = as.numeric(par1["d"]),
    p = as.numeric(par1["p"])
  )

  par2 <- c(
    a = as.numeric(par2["a"]),
    d = as.numeric(par2["d"]),
    p = as.numeric(par2["p"])
  )

  if (any(!is.finite(c(par1, par2))) ||
      any(c(par1, par2) <= 0)) {

    stop(
      "Invalid generalized-gamma parameter in Hellinger calculation."
    )
  }

  lo <- min(
    qgg(
      eps,
      par1["a"],
      par1["d"],
      par1["p"]
    ),
    qgg(
      eps,
      par2["a"],
      par2["d"],
      par2["p"]
    )
  )

  hi <- max(
    qgg(
      1 - eps,
      par1["a"],
      par1["d"],
      par1["p"]
    ),
    qgg(
      1 - eps,
      par2["a"],
      par2["d"],
      par2["p"]
    )
  )

  lo <- max(
    lo,
    .Machine$double.xmin
  )

  if (!is.finite(hi) || hi <= lo) {
    stop(
      "Invalid Hellinger integration bounds."
    )
  }

  integrand <- function(y) {
    x <- exp(y)

    l1 <- dgg(
      x,
      par1["a"],
      par1["d"],
      par1["p"],
      log = TRUE
    )

    l2 <- dgg(
      x,
      par2["a"],
      par2["d"],
      par2["p"],
      log = TRUE
    )

    val <- exp(
      0.5 * (l1 + l2) + y
    )

    val[!is.finite(val)] <- 0
    val
  }

  ans <- integrate(
    integrand,
    lower = log(lo),
    upper = log(hi),
    rel.tol = rel.tol,
    subdivisions = subdivisions,
    stop.on.error = FALSE
  )

  BC <- ans$value

  if (!is.finite(BC)) {
    stop(
      "Hellinger integration returned a non-finite value."
    )
  }

  BC <- min(
    max(BC, 0),
    1
  )

  H <- sqrt(
    max(
      0,
      2 - 2 * BC
    )
  )

  if (!is.finite(H) ||
      H > sqrt(2) + 1e-6) {

    stop(
      "Numerically invalid Hellinger distance."
    )
  }

  as.numeric(H)
}


projection_starts <- function(
    full_par,
    target,
    restricted_par = NULL) {

  full_par <- c(
    a = as.numeric(full_par["a"]),
    d = as.numeric(full_par["d"]),
    p = as.numeric(full_par["p"])
  )

  if (!is.null(restricted_par)) {
    restricted_par <- c(
      a = as.numeric(restricted_par["a"]),
      d = as.numeric(restricted_par["d"]),
      p = as.numeric(restricted_par["p"])
    )
  }

  if (target == "E") {
    if (!is.null(restricted_par)) {
      return(
        log(
          as.numeric(
            restricted_par["a"]
          )
        )
      )
    }

    return(
      log(
        max(
          as.numeric(full_par["a"]),
          .Machine$double.eps
        )
      )
    )
  }

  starts <- list()

  if (!is.null(restricted_par)) {
    if (target == "G") {
      starts[[length(starts) + 1L]] <-
        log(
          c(
            restricted_par["a"],
            restricted_par["d"]
          )
        )
    } else if (target == "W") {
      starts[[length(starts) + 1L]] <-
        log(
          c(
            restricted_par["a"],
            restricted_par["p"]
          )
        )
    }
  }

  if (target == "G") {
    starts[[length(starts) + 1L]] <-
      log(
        c(
          max(
            full_par["a"],
            .Machine$double.eps
          ),
          max(
            full_par["d"],
            0.25
          )
        )
      )

    starts[[length(starts) + 1L]] <-
      log(c(1, 1))

  } else {
    starts[[length(starts) + 1L]] <-
      log(
        c(
          max(
            full_par["a"],
            .Machine$double.eps
          ),
          max(
            full_par["p"],
            0.25
          )
        )
      )

    starts[[length(starts) + 1L]] <-
      log(c(1, 1))
  }

  lapply(
    starts,
    as.numeric
  )
}


project_hellinger <- function(
    full_par,
    target = c("E", "G", "W"),
    restricted_par = NULL,
    fast = FALSE) {

  target <- match.arg(target)

  full_par <- c(
    a = as.numeric(full_par["a"]),
    d = as.numeric(full_par["d"]),
    p = as.numeric(full_par["p"])
  )

  if (any(!is.finite(full_par)) ||
      any(full_par <= 0)) {

    stop(
      "Invalid unrestricted GG parameter vector."
    )
  }

  if (!is.null(restricted_par)) {
    restricted_par <- c(
      a = as.numeric(restricted_par["a"]),
      d = as.numeric(restricted_par["d"]),
      p = as.numeric(restricted_par["p"])
    )
  }

  raw_objective <- function(eta) {
    cand <-
      unpack_margin(
        eta,
        target
      )

    h <- suppressWarnings(
      try(
        hellinger_gg(
          full_par,
          cand
        ),
        silent = TRUE
      )
    )

    if (inherits(h, "try-error") ||
        length(h) != 1L ||
        !is.finite(h)) {

      return(NA_real_)
    }

    as.numeric(h)
  }

  objective <- function(eta) {
    h <- raw_objective(eta)

    if (!is.finite(h)) {
      1e4
    } else {
      h
    }
  }

  # The restricted MLE is a valid point in the target candidate model and
  # therefore gives a rigorous numerical upper bound for the projection.
  candidate_distance <- NA_real_
  candidate_eta <- NULL

  if (!is.null(restricted_par)) {
    candidate_distance <-
      hellinger_gg(
        full_par,
        restricted_par
      )

    if (target == "E") {
      candidate_eta <-
        log(
          as.numeric(
            restricted_par["a"]
          )
        )

    } else if (target == "G") {
      candidate_eta <-
        log(
          c(
            as.numeric(
              restricted_par["a"]
            ),
            as.numeric(
              restricted_par["d"]
            )
          )
        )

    } else {
      candidate_eta <-
        log(
          c(
            as.numeric(
              restricted_par["a"]
            ),
            as.numeric(
              restricted_par["p"]
            )
          )
        )
    }
  }

  if (target == "E") {
    st <- as.numeric(
      projection_starts(
        full_par,
        "E",
        restricted_par = restricted_par
      )
    )

    op <- optimize(
      f = objective,
      interval = c(
        st - 8,
        st + 8
      ),
      tol = if (fast) 1e-6 else 1e-9
    )

    distance_hat <- op$objective
    eta_hat <- op$minimum
    convergence <- 0L

  } else {
    starts <- projection_starts(
      full_par,
      target,
      restricted_par = restricted_par
    )

    base <- starts[[1L]]

    perturb <- if (fast) {
      c(
        0,
        log(1.10),
        -log(1.10)
      )
    } else {
      c(
        0,
        log(1.05),
        -log(1.05),
        log(1.25),
        -log(1.25)
      )
    }

    expanded <- list()

    for (pp in perturb) {
      expanded[[length(expanded) + 1L]] <-
        base + pp
    }

    if (length(starts) > 1L) {
      expanded <-
        c(
          expanded,
          starts[-1L]
        )
    }

    ops <- lapply(
      expanded,
      function(st) {
        tryCatch(
          optim(
            par = as.numeric(st),
            fn = objective,
            method = "Nelder-Mead",
            control = list(
              maxit = if (fast) 500L else 1500L,
              reltol = if (fast) 1e-8 else 1e-10
            )
          ),
          error = function(e) NULL
        )
      }
    )

    ok <- vapply(
      ops,
      function(z) {
        !is.null(z) &&
          is.finite(z$value) &&
          z$value < 1e3
      },
      logical(1)
    )

    if (!any(ok)) {
      if (!is.finite(candidate_distance)) {
        stop(
          "Hellinger projection failed for target ",
          target,
          "."
        )
      }

      distance_hat <- candidate_distance
      eta_hat <- candidate_eta
      convergence <- 99L

    } else {
      vals <- vapply(
        ops[ok],
        function(z) z$value,
        numeric(1)
      )

      best <-
        ops[ok][[which.min(vals)]]

      distance_hat <- best$value
      eta_hat <- best$par
      convergence <- best$convergence
    }
  }

  used_candidate_bound <- FALSE

  if (is.finite(candidate_distance) &&
      (
        !is.finite(distance_hat) ||
        distance_hat >
          candidate_distance + 1e-8
      )) {

    distance_hat <- candidate_distance
    eta_hat <- candidate_eta
    used_candidate_bound <- TRUE
  }

  if (!is.finite(distance_hat) ||
      distance_hat < -1e-10 ||
      distance_hat >
        sqrt(2) + 1e-6) {

    stop(
      "Invalid Hellinger projection for target ",
      target,
      ": ",
      distance_hat
    )
  }

  list(
    target = target,
    distance =
      max(
        0,
        min(
          as.numeric(distance_hat),
          sqrt(2)
        )
      ),
    candidate_distance =
      as.numeric(
        candidate_distance
      ),
    projected_par =
      unpack_margin(
        eta_hat,
        target
      ),
    convergence = convergence,
    used_candidate_bound =
      used_candidate_bound
  )
}


departure_from_allfits <- function(
    allfits,
    fast = FALSE) {

  stopifnot(
    all(
      c("E", "G", "W", "GG") %in%
        names(allfits)
    )
  )

  full <- allfits$GG

  pE <- project_hellinger(
    full$par,
    "E",
    restricted_par = allfits$E$par,
    fast = fast
  )

  pG <- project_hellinger(
    full$par,
    "G",
    restricted_par = allfits$G$par,
    fast = fast
  )

  pW <- project_hellinger(
    full$par,
    "W",
    restricted_par = allfits$W$par,
    fast = fast
  )

  D <- c(
    E = pE$distance,
    G = pG$distance,
    W = pW$distance
  )

  upper <- c(
    E = pE$candidate_distance,
    G = pG$candidate_distance,
    W = pW$candidate_distance
  )

  if (any(
    D >
      upper + PROJECTION_TOL,
    na.rm = TRUE
  )) {

    stop(
      "Projection upper-bound invariant failed."
    )
  }

  if (any(!is.finite(D)) ||
      any(D < 0) ||
      any(D >
        sqrt(2) + 1e-6)) {

    stop(
      "Invalid Hellinger departure vector."
    )
  }

  list(
    D = D,
    candidate_upper_bound = upper,
    projections =
      list(
        E = pE,
        G = pG,
        W = pW
      )
  )
}


# ============================================================
# 7. Separation-threshold selector for the generalized-gamma lattice
# ============================================================

classify_from_distances <- function(
    D,
    n,
    c_tau,
    tie_order = c("G", "W")) {

  D <- c(
    E = as.numeric(D["E"]),
    G = as.numeric(D["G"]),
    W = as.numeric(D["W"])
  )

  if (any(!is.finite(D))) {
    stop(
      "Non-finite Hellinger departure."
    )
  }

  tau <- c_tau / sqrt(n)

  if (D["E"] <= tau) {
    selected <- "E"

  } else {
    g_admissible <-
      D["G"] <= tau

    w_admissible <-
      D["W"] <= tau

    if (!g_admissible &&
        !w_admissible) {

      selected <- "GG"

    } else if (
      g_admissible &&
      !w_admissible
    ) {

      selected <- "G"

    } else if (
      !g_admissible &&
      w_admissible
    ) {

      selected <- "W"

    } else {
      if (
        abs(
          D["G"] -
            D["W"]
        ) <= TIE_TOL
      ) {

        selected <-
          tie_order[1]

      } else {
        selected <-
          if (
            D["G"] <
              D["W"]
          ) {
            "G"
          } else {
            "W"
          }
      }
    }
  }

  list(
    selected = selected,
    tau = tau
  )
}

check_departure_order <- function(
    D,
    tol = ORDER_TOL) {

  # M_E subset M_G and M_E subset M_W imply
  # D_E >= max(D_G,D_W).
  gap <-
    as.numeric(
      D["E"] -
        max(
          D[
            c(
              "G",
              "W"
            )
          ]
        )
    )

  list(
    ok = gap >= -tol,
    gap = gap
  )
}


# ============================================================
# 8. Numerical self-tests
# ============================================================

run_numerical_self_tests <- function() {
  E <- c(
    a = 1,
    d = 1,
    p = 1
  )

  G <- c(
    a = 0.9,
    d = 2,
    p = 1
  )

  W <- c(
    a = 1.1,
    d = 1.5,
    p = 1.5
  )

  self_E <-
    hellinger_gg(
      E,
      E
    )

  if (!is.finite(self_E) ||
      self_E > 1e-3) {

    stop(
      "Hellinger self-distance test failed."
    )
  }

  pE <- project_hellinger(
    E,
    "E",
    restricted_par = E
  )

  pG <- project_hellinger(
    G,
    "G",
    restricted_par = G
  )

  pW <- project_hellinger(
    W,
    "W",
    restricted_par = W
  )

  if (
    max(
      pE$distance,
      pG$distance,
      pW$distance
    ) >
      1e-3
  ) {

    stop(
      "Exact-restriction Hellinger projection test failed."
    )
  }

  # Tiny E-G perturbation must be close to E and must not saturate.
  r <- 0.01

  h_local <- hellinger_gg(
    E,
    c(
      a = 1,
      d = 1 + r,
      p = 1
    )
  )

  if (!is.finite(h_local) ||
      h_local <= 0 ||
      h_local >= 0.05) {

    stop(
      "Local Hellinger perturbation test failed."
    )
  }

  invisible(TRUE)
}


# ============================================================
# 9. Profiled MGG local-contact diagnostic
#
# Structural coordinates are u=p-1 and v=d-p.
# Scale a is nuisance.  The first law is fixed at a=1 and the scale of the
# second law is profiled numerically at each structural scale r.
#
# The diagnostic is descriptive: it estimates the log-log order of the
# chosen localized paths.  It does not redefine the theoretical Delta(r).
# ============================================================

profile_scale_distance <- function(
    par1,
    shape2,
    loga_center = 0) {

  objective <- function(loga2) {
    par2 <- c(
      a = exp(loga2),
      d = as.numeric(shape2["d"]),
      p = as.numeric(shape2["p"])
    )

    h <- suppressWarnings(
      try(
        hellinger_gg(
          par1,
          par2
        ),
        silent = TRUE
      )
    )

    if (
      inherits(
        h,
        "try-error"
      ) ||
      !is.finite(h)
    ) {
      1e4
    } else {
      h
    }
  }

  op <- optimize(
    objective,
    interval = c(
      loga_center - 3,
      loga_center + 3
    ),
    tol = 1e-8
  )

  list(
    distance = op$objective,
    a2 = exp(op$minimum)
  )
}


mgg_contact_diagnostic <- function(
    r_grid = exp(
      seq(
        log(0.003),
        log(0.20),
        length.out = 20
      )
    )) {

  rows <- list()
  rr <- 1L

  for (r in r_grid) {
    E <- c(
      a = 1,
      d = 1,
      p = 1
    )

    # E-G:
    # E: (u,v)=(0,0)
    # G path: (u,v)=(0,r), hence d=1+r,p=1.
    EG <- profile_scale_distance(
      E,
      c(
        d = 1 + r,
        p = 1
      )
    )

    # E-W:
    # W path: (u,v)=(r,0), hence p=d=1+r.
    EW <- profile_scale_distance(
      E,
      c(
        d = 1 + r,
        p = 1 + r
      )
    )

    # G-W at comparable structural scale.
    G <- c(
      a = 1,
      d = 1 + r,
      p = 1
    )

    GW <- profile_scale_distance(
      G,
      c(
        d = 1 + r,
        p = 1 + r
      )
    )

    rows[[rr]] <- data.frame(
      pair = "E-G",
      r = r,
      Delta = EG$distance,
      profiled_scale = EG$a2,
      stringsAsFactors = FALSE
    )
    rr <- rr + 1L

    rows[[rr]] <- data.frame(
      pair = "E-W",
      r = r,
      Delta = EW$distance,
      profiled_scale = EW$a2,
      stringsAsFactors = FALSE
    )
    rr <- rr + 1L

    rows[[rr]] <- data.frame(
      pair = "G-W",
      r = r,
      Delta = GW$distance,
      profiled_scale = GW$a2,
      stringsAsFactors = FALSE
    )
    rr <- rr + 1L
  }

  tab <- do.call(
    rbind,
    rows
  )

  slopes <- do.call(
    rbind,
    lapply(
      split(
        tab,
        tab$pair
      ),
      function(z) {
        z <- z[
          order(z$r),
          ,
          drop = FALSE
        ]

        # Smallest half of the radii emphasize local behavior.
        k <- max(
          6L,
          floor(
            nrow(z) / 2
          )
        )

        z0 <- z[
          seq_len(k),
          ,
          drop = FALSE
        ]

        fit <- lm(
          log(Delta) ~ log(r),
          data = z0
        )

        data.frame(
          pair = unique(z$pair),
          m_hat =
            unname(
              coef(fit)[2]
            ),
          intercept =
            unname(
              coef(fit)[1]
            ),
          R2 =
            summary(fit)$r.squared,
          r_min = min(z0$r),
          r_max = max(z0$r),
          n_local_points =
            nrow(z0),
          stringsAsFactors = FALSE
        )
      }
    )
  )

  rownames(slopes) <- NULL

  list(
    curves = tab,
    slopes = slopes
  )
}


validate_contact_diagnostic <- function(ans) {
  if (
    any(!is.finite(ans$curves$Delta)) ||
    any(ans$curves$Delta <= 0) ||
    any(
      ans$curves$Delta >=
        sqrt(2) - 1e-6
    )
  ) {

    stop(
      "MGG contact diagnostic failed: invalid or saturated Hellinger separation."
    )
  }

  if (
    any(
      !is.finite(
        ans$slopes$m_hat
      )
    ) ||
    any(
      ans$slopes$m_hat <
        0.5 |
        ans$slopes$m_hat >
        1.5
    )
  ) {

    stop(
      "MGG contact diagnostic failed: fitted local slopes are not compatible with first-order contact."
    )
  }

  invisible(TRUE)
}


plot_contact_diagnostic <- function(
    diag,
    file = file.path(
      OUTDIR,
      "Figure3_MGG_contact_orders.png"
    )) {

  png(
    file,
    width = 1200,
    height = 850,
    res = 160
  )

  old <- par(no.readonly = TRUE)

  on.exit({
    par(old)
    dev.off()
  }, add = TRUE)

  pairs <- unique(
    diag$curves$pair
  )

  plot(
    range(
      diag$curves$r
    ),
    range(
      diag$curves$Delta
    ),
    type = "n",
    log = "xy",
    xlab = "Structural localization scale r",
    ylab = expression(Delta(r)),
    main = "Profiled generalized-gamma separation curves"
  )

  pchs <- c(1, 2, 4)
  ltys <- c(1, 2, 3)

  for (
    i in seq_along(pairs)
  ) {
    z <- diag$curves[
      diag$curves$pair ==
        pairs[i],
      ,
      drop = FALSE
    ]

    lines(
      z$r,
      z$Delta,
      type = "b",
      pch = pchs[i],
      lty = ltys[i]
    )
  }

  legend(
    "topleft",
    legend = pairs,
    pch = pchs,
    lty = ltys,
    bty = "n"
  )
}


# ============================================================
# 10. Controlled Gaussian-copula MGG experiment
# ============================================================

make_demo_parameters <- function() {
  rbind(
    E = c(
      a = 1.00,
      d = 1.00,
      p = 1.00
    ),
    G = c(
      a = 0.85,
      d = 2.00,
      p = 1.00
    ),
    W = c(
      a = 1.10,
      d = 1.55,
      p = 1.55
    ),
    GG = c(
      a = 0.95,
      d = 2.10,
      p = 1.35
    )
  )
}


point_mgg_analysis <- function(
    X,
    c_grid = C_TAU_GRID,
    truth = NULL,
    verbose = TRUE) {

  X <- as.matrix(X)

  n <- nrow(X)
  q <- ncol(X)

  if (is.null(colnames(X))) {
    colnames(X) <-
      paste0(
        "X",
        seq_len(q)
      )
  }

  if (!is.null(truth) &&
      length(truth) != q) {
    stop(
      "truth must have length ncol(X)."
    )
  }

  base <- vector(
    "list",
    q
  )

  diagnostic_rows <- vector(
    "list",
    q
  )

  for (
    j in seq_len(q)
  ) {
    if (verbose) {
      cat(
        "  Point fit: margin",
        j,
        "of",
        q,
        "-",
        colnames(X)[j],
        "\n"
      )
    }

    fits <-
      fit_all_models(
        X[, j]
      )

    dep <-
      departure_from_allfits(
        fits,
        fast = FALSE
      )

    D <- dep$D

    ord <-
      check_departure_order(
        D
      )

    self_H <-
      hellinger_gg(
        fits$GG$par,
        fits$GG$par
      )

    upper <-
      dep$candidate_upper_bound

    projection_bound_ok <-
      all(
        D <=
          upper +
            PROJECTION_TOL
      )

    diagnostic_rows[[j]] <-
      data.frame(
        margin =
          colnames(X)[j],
        truth =
          if (is.null(truth)) {
            NA_character_
          } else {
            truth[j]
          },
        H_self = self_H,
        D_E =
          as.numeric(
            D["E"]
          ),
        H_full_to_E_MLE =
          as.numeric(
            upper["E"]
          ),
        D_G =
          as.numeric(
            D["G"]
          ),
        H_full_to_G_MLE =
          as.numeric(
            upper["G"]
          ),
        D_W =
          as.numeric(
            D["W"]
          ),
        H_full_to_W_MLE =
          as.numeric(
            upper["W"]
          ),
        model_order_gap =
          ord$gap,
        model_order_ok =
          ord$ok,
        projection_bound_ok =
          projection_bound_ok,
        E_fit_convergence =
          fits$E$convergence,
        G_fit_convergence =
          fits$G$convergence,
        W_fit_convergence =
          fits$W$convergence,
        GG_fit_convergence =
          fits$GG$convergence,
        stringsAsFactors = FALSE
      )

    base[[j]] <-
      list(
        margin =
          colnames(X)[j],
        truth =
          if (is.null(truth)) {
            NA_character_
          } else {
            truth[j]
          },
        fits = fits,
        D = D
      )
  }

  point_rows <- list()
  rr <- 1L

  for (
    cc in seq_along(c_grid)
  ) {
    ct <- c_grid[cc]

    for (
      j in seq_len(q)
    ) {
      cls <-
        classify_from_distances(
          base[[j]]$D,
          n = n,
          c_tau = ct
        )

      D <-
        base[[j]]$D

      D_near <-
        min(D)

      point_rows[[rr]] <-
        data.frame(
          c_tau = ct,
          tau_n =
            cls$tau,
          margin =
            base[[j]]$margin,
          truth =
            base[[j]]$truth,
          selected =
            cls$selected,
          D_E =
            as.numeric(
              D["E"]
            ),
          D_G =
            as.numeric(
              D["G"]
            ),
          D_W =
            as.numeric(
              D["W"]
            ),
          D_near =
            D_near,
          fitted_resolvability =
            n * D_near^2,
          stringsAsFactors = FALSE
        )

      rr <- rr + 1L
    }
  }

  list(
    base = base,
    point =
      do.call(
        rbind,
        point_rows
      ),
    diagnostics =
      do.call(
        rbind,
        diagnostic_rows
      )
  )
}


validate_mgg_point_diagnostics <- function(
    diag_tab) {

  if (
    any(!is.finite(diag_tab$H_self)) ||
    any(
      diag_tab$H_self >
        1e-3
    )
  ) {

    stop(
      "Controlled MGG: Hellinger self-distance validation failed."
    )
  }

  if (
    any(
      !diag_tab$model_order_ok
    )
  ) {

    stop(
      "Controlled MGG: departure monotonicity violation detected."
    )
  }

  if (
    any(
      !diag_tab$projection_bound_ok
    )
  ) {

    stop(
      "Controlled MGG: a Hellinger projection exceeded the restricted-MLE upper bound."
    )
  }

  invisible(TRUE)
}


joint_row_bootstrap_mgg <- function(
    X,
    point_base,
    c_grid = C_TAU_GRID,
    B = MGG_BOOT_B,
    seed = SEED_MGG_BOOT,
    verbose = TRUE) {

  X <- as.matrix(X)

  n <- nrow(X)
  q <- ncol(X)

  states <-
    c(
      "E",
      "G",
      "W",
      "GG"
    )

  set.seed(seed)

  counts <- array(
    0L,
    dim = c(
      length(c_grid),
      q,
      length(states)
    ),
    dimnames = list(
      c_tau =
        format(
          c_grid,
          nsmall = 2
        ),
      margin =
        colnames(X),
      state =
        states
    )
  )

  failures <- matrix(
    0L,
    nrow =
      length(c_grid),
    ncol = q,
    dimnames = list(
      c_tau =
        format(
          c_grid,
          nsmall = 2
        ),
      margin =
        colnames(X)
    )
  )

  failure_messages <- character(0)

  for (
    b in seq_len(B)
  ) {
    idx <-
      sample.int(
        n,
        n,
        replace = TRUE
      )

    Xb <-
      X[
        idx,
        ,
        drop = FALSE
      ]

    for (
      j in seq_len(q)
    ) {
      result <- tryCatch(
        {
          fits_b <-
            fit_all_models_bootstrap(
              Xb[, j],
              point_allfits =
                point_base[[j]]$fits
            )

          dep_b <-
            departure_from_allfits(
              fits_b,
              fast = TRUE
            )

          list(
            fits = fits_b,
            D = dep_b$D
          )
        },
        error = function(e) e
      )

      if (
        inherits(
          result,
          "error"
        )
      ) {
        failures[, j] <-
          failures[, j] + 1L

        if (
          length(
            failure_messages
          ) < 20L
        ) {
          failure_messages <-
            c(
              failure_messages,
              paste0(
                "replicate ",
                b,
                ", margin ",
                colnames(X)[j],
                ": ",
                conditionMessage(
                  result
                )
              )
            )
        }

        next
      }

      for (
        cc in seq_along(
          c_grid
        )
      ) {
        cls <- tryCatch(
          classify_from_distances(
            result$D,
            n = n,
            c_tau =
              c_grid[cc]
          ),
          error = function(e) e
        )

        if (
          inherits(
            cls,
            "error"
          )
        ) {
          failures[cc, j] <-
            failures[cc, j] + 1L

        } else {
          counts[
            cc,
            j,
            cls$selected
          ] <-
            counts[
              cc,
              j,
              cls$selected
            ] + 1L
        }
      }
    }

    if (
      verbose &&
      (
        b %% 25L == 0L ||
        b == B
      )
    ) {
      cat(
        "  joint bootstrap",
        b,
        "of",
        B,
        "\n"
      )
    }
  }

  rows <- list()
  rr <- 1L

  for (
    cc in seq_along(c_grid)
  ) {
    for (
      j in seq_len(q)
    ) {
      cnt <-
        counts[
          cc,
          j,
          ]

      successful <-
        sum(cnt)

      qhat <-
        if (
          successful > 0L
        ) {
          cnt /
            successful
        } else {
          setNames(
            rep(
              NA_real_,
              length(states)
            ),
            states
          )
        }

      rows[[rr]] <-
        data.frame(
          c_tau =
            c_grid[cc],
          margin =
            colnames(X)[j],
          q_E =
            as.numeric(
              qhat["E"]
            ),
          q_G =
            as.numeric(
              qhat["G"]
            ),
          q_W =
            as.numeric(
              qhat["W"]
            ),
          q_GG =
            as.numeric(
              qhat["GG"]
            ),
          entropy =
            if (
              all(
                is.finite(
                  qhat
                )
              )
            ) {
              entropy_prob(
                qhat
              )
            } else {
              NA_real_
            },
          bootstrap_success =
            successful,
          bootstrap_failed =
            failures[cc, j],
          stringsAsFactors = FALSE
        )

      rr <- rr + 1L
    }
  }

  list(
    table =
      do.call(
        rbind,
        rows
      ),
    counts = counts,
    failures = failures,
    failure_messages =
      failure_messages
  )
}


merge_mgg_sensitivity <- function(
    point_tab,
    boot_tab) {

  merge(
    point_tab,
    boot_tab,
    by = c(
      "c_tau",
      "margin"
    ),
    all = TRUE,
    sort = FALSE
  )
}


make_primary_mgg_summary <- function(
    full_tab,
    primary_c = PRIMARY_C_TAU) {

  z <- full_tab[
    abs(
      full_tab$c_tau -
        primary_c
    ) <
      1e-12,
    ,
    drop = FALSE
  ]

  z <- z[
    order(
      match(
        z$margin,
        unique(
          full_tab$margin
        )
      )
    ),
    ,
    drop = FALSE
  ]

  z
}


make_threshold_stability_table <- function(
    full_tab) {

  margins <-
    unique(
      full_tab$margin
    )

  out <- do.call(
    rbind,
    lapply(
      margins,
      function(mg) {
        z <- full_tab[
          full_tab$margin ==
            mg,
          ,
          drop = FALSE
        ]

        z <-
          z[
            order(
              z$c_tau
            ),
            ,
            drop = FALSE
          ]

        data.frame(
          margin = mg,
          truth =
            unique(z$truth)[1],
          primary_selected =
            z$selected[
              which.min(
                abs(
                  z$c_tau -
                    PRIMARY_C_TAU
                )
              )
            ],
          selection_path =
            paste(
              sprintf(
                "%.2f:%s",
                z$c_tau,
                z$selected
              ),
              collapse =
                " -> "
            ),
          n_distinct_states =
            length(
              unique(
                z$selected
              )
            ),
          stable_across_grid =
            length(
              unique(
                z$selected
              )
            ) ==
              1L,
          stringsAsFactors = FALSE
        )
      }
    )
  )

  rownames(out) <- NULL
  out
}


plot_mgg_primary_stability <- function(
    primary_tab,
    file = file.path(
      OUTDIR,
      "Figure4_MGG_structural_stability_primary.png"
    )) {

  Q <-
    as.matrix(
      primary_tab[
        ,
        c(
          "q_E",
          "q_G",
          "q_W",
          "q_GG"
        )
      ]
    )

  rownames(Q) <-
    primary_tab$margin

  colnames(Q) <-
    c(
      "E",
      "G",
      "W",
      "GG"
    )

  png(
    file,
    width = 1300,
    height = 850,
    res = 160
  )

  old <-
    par(
      no.readonly = TRUE
    )

  on.exit({
    par(old)
    dev.off()
  }, add = TRUE)

  barplot(
    t(Q),
    beside = FALSE,
    ylim = c(0, 1),
    ylab =
      "Bootstrap structural stability frequency",
    xlab =
      "Margin",
    main =
      "Controlled MGG structural stability",
    legend.text =
      colnames(Q),
    args.legend =
      list(
        x = "topright",
        bty = "n"
      )
  )
}


plot_mgg_threshold_sensitivity <- function(
    full_tab,
    file = file.path(
      OUTDIR,
      "Figure5_MGG_threshold_sensitivity.png"
    )) {

  margins <-
    unique(
      full_tab$margin
    )

  states <-
    c(
      "E",
      "G",
      "W",
      "GG"
    )

  pchs <- c(1, 2, 4, 5)
  ltys <- c(1, 2, 3, 4)

  png(
    file,
    width = 1500,
    height = 1150,
    res = 160
  )

  old <-
    par(
      no.readonly = TRUE
    )

  on.exit({
    par(old)
    dev.off()
  }, add = TRUE)

  par(
    mfrow = c(2, 2),
    mar = c(
      4,
      4,
      2.5,
      1
    )
  )

  for (
    j in seq_along(
      margins
    )
  ) {
    z <- full_tab[
      full_tab$margin ==
        margins[j],
      ,
      drop = FALSE
    ]

    z <-
      z[
        order(
          z$c_tau
        ),
        ,
        drop = FALSE
      ]

    Q <-
      as.matrix(
        z[
          ,
          c(
            "q_E",
            "q_G",
            "q_W",
            "q_GG"
          )
        ]
      )

    matplot(
      z$c_tau,
      Q,
      type = "b",
      pch = pchs,
      lty = ltys,
      ylim = c(0, 1),
      xlab =
        expression(c[tau]),
      ylab =
        "Bootstrap structural stability frequency",
      main =
        paste(
          "Margin",
          margins[j]
        )
    )

    abline(
      v = PRIMARY_C_TAU,
      lty = 3
    )

    legend(
      "right",
      legend = states,
      pch = pchs,
      lty = ltys,
      bty = "n"
    )
  }
}





# ============================================================
# 11. Restricted-bootstrap alpha calibration for the controlled MGG experiment
# ============================================================

rgg_from_par <- function(n, par) {
  qgg(runif(n), par["a"], par["d"], par["p"])
}

mgg_calibrate_restricted_bootstrap <- function(
    point_base,
    n,
    alpha_grid = ALPHA_GRID,
    B = MGG_CAL_B,
    seed = SEED_MGG_CAL,
    verbose = TRUE) {

  set.seed(seed)
  candidates <- c("E", "G", "W")
  rows <- list()
  rr <- 1L
  failure_messages <- character(0)

  for (j in seq_along(point_base)) {
    margin <- point_base[[j]]$margin
    point_fits <- point_base[[j]]$fits

    for (cand in candidates) {
      Tvals <- rep(NA_real_, B)
      ref_par <- point_fits[[cand]]$par

      for (b in seq_len(B)) {
        xb <- rgg_from_par(n, ref_par)

        ans <- tryCatch({
          fit_cand <- fit_margin(
            xb,
            model = cand,
            start_eta = point_fits[[cand]]$eta,
            fast = TRUE
          )
          fit_full <- fit_margin(
            xb,
            model = "GG",
            start_eta = point_fits$GG$eta,
            fast = TRUE
          )
          proj <- project_hellinger(
            fit_full$par,
            target = cand,
            restricted_par = fit_cand$par,
            fast = TRUE
          )
          sqrt(n) * proj$distance
        }, error = function(e) e)

        if (inherits(ans, "error")) {
          if (length(failure_messages) < 30L) {
            failure_messages <- c(
              failure_messages,
              paste0("margin ", margin, ", candidate ", cand,
                     ", replicate ", b, ": ", conditionMessage(ans))
            )
          }
        } else {
          Tvals[b] <- as.numeric(ans)
        }
      }

      success <- sum(is.finite(Tvals))
      if (success < max(50L, floor(0.80 * B))) {
        stop("Too many MGG calibration failures for ", margin, " / ", cand, ".")
      }

      for (aa in alpha_grid) {
        rows[[rr]] <- data.frame(
          margin = margin,
          candidate = cand,
          alpha = aa,
          c_candidate = q_emp(Tvals, 1 - aa),
          bootstrap_success = success,
          bootstrap_failed = B - success,
          stringsAsFactors = FALSE
        )
        rr <- rr + 1L
      }

      if (verbose) {
        cat("  calibration:", margin, cand, "success", success, "of", B, "\n")
      }
    }
  }

  candidate_table <- do.call(rbind, rows)
  common_table <- do.call(
    rbind,
    lapply(alpha_grid, function(aa) {
      z <- candidate_table[candidate_table$alpha == aa, , drop = FALSE]
      data.frame(
        alpha = aa,
        c_common = max(z$c_candidate, na.rm = TRUE),
        tau_n = max(z$c_candidate, na.rm = TRUE) / sqrt(n),
        stringsAsFactors = FALSE
      )
    })
  )

  list(
    candidate = candidate_table,
    common = common_table,
    failure_messages = failure_messages
  )
}

mgg_make_point_table <- function(base, n, calibration_table) {
  rows <- list()
  rr <- 1L
  for (ii in seq_len(nrow(calibration_table))) {
    aa <- calibration_table$alpha[ii]
    cc <- calibration_table$c_common[ii]
    for (j in seq_along(base)) {
      cls <- classify_from_distances(base[[j]]$D, n = n, c_tau = cc)
      D <- base[[j]]$D
      rows[[rr]] <- data.frame(
        alpha = aa,
        c_common = cc,
        tau_n = cls$tau,
        margin = base[[j]]$margin,
        truth = base[[j]]$truth,
        selected = cls$selected,
        D_E = as.numeric(D["E"]),
        D_G = as.numeric(D["G"]),
        D_W = as.numeric(D["W"]),
        D_near = min(D),
        fitted_resolvability = n * min(D)^2,
        stringsAsFactors = FALSE
      )
      rr <- rr + 1L
    }
  }
  do.call(rbind, rows)
}

mgg_extract_boot_alpha <- function(boot_table, calibration_table) {
  rows <- list()
  rr <- 1L
  for (ii in seq_len(nrow(calibration_table))) {
    aa <- calibration_table$alpha[ii]
    cc <- calibration_table$c_common[ii]
    z <- boot_table[abs(boot_table$c_tau - cc) < 1e-10, , drop = FALSE]
    if (!nrow(z)) stop("Could not match MGG alpha calibration to bootstrap table.")
    z$alpha <- aa
    z$c_common <- cc
    rows[[rr]] <- z
    rr <- rr + 1L
  }
  do.call(rbind, rows)
}

mgg_merge_alpha <- function(point_alpha, boot_alpha) {
  merge(
    point_alpha,
    boot_alpha[, c("alpha", "c_common", "margin", "q_E", "q_G", "q_W", "q_GG", "entropy", "bootstrap_success", "bootstrap_failed")],
    by = c("alpha", "c_common", "margin"),
    all.x = TRUE,
    sort = FALSE
  )
}

mgg_primary_alpha <- function(full_alpha, alpha0 = PRIMARY_ALPHA) {
  z <- full_alpha[abs(full_alpha$alpha - alpha0) < 1e-12, , drop = FALSE]
  z <- z[order(match(z$margin, unique(full_alpha$margin))), , drop = FALSE]
  z
}

plot_mgg_alpha_sensitivity <- function(
    full_alpha,
    file = file.path(OUTDIR, "Figure7_MGG_alpha_sensitivity.png")) {

  margins <- unique(full_alpha$margin)
  states <- c("E", "G", "W", "GG")
  pchs <- c(1, 2, 4, 5)
  ltys <- c(1, 2, 3, 4)

  png(file, width = 1500, height = 1150, res = 160)
  old <- par(no.readonly = TRUE)
  on.exit({par(old); dev.off()}, add = TRUE)
  par(mfrow = c(2, 2), mar = c(4, 4, 2.5, 1))

  for (mg in margins) {
    z <- full_alpha[full_alpha$margin == mg, , drop = FALSE]
    z <- z[order(z$alpha), , drop = FALSE]
    Q <- as.matrix(z[, c("q_E", "q_G", "q_W", "q_GG")])
    matplot(
      z$alpha, Q, type = "b", pch = pchs, lty = ltys,
      ylim = c(0, 1), xlab = expression(alpha),
      ylab = "Bootstrap structural stability frequency",
      main = paste("Margin", mg)
    )
    abline(v = PRIMARY_ALPHA, lty = 3)
    legend("right", legend = states, pch = pchs, lty = ltys, bty = "n")
  }
}

# ============================================================
# 12. Run the revised simulation suite
# ============================================================

cat("--- Numerical self-tests ---\n")
run_ri_self_tests()
run_numerical_self_tests()
cat("All numerical self-tests passed.\n\n")

if (RUN_ADVERSARIAL_EXPERIMENT) {
  cat("--- Adversarial random-intercept structural experiment ---\n")

  adv_cal <- ri_calibrate_grid()
  write_csv(adv_cal$candidate, "Table_adversarial_candidate_calibration.csv")
  write_csv(adv_cal$common, "Table_adversarial_common_calibration.csv")

  contact_adv <- ri_contact_diagnostic()
  validate_ri_contact(contact_adv)
  write_csv(contact_adv$curves, "Table_adversarial_contact_curves.csv")
  write_csv(contact_adv$slopes, "Table_adversarial_contact_slopes.csv")
  plot_ri_contact(contact_adv)

  cat("Estimated natural contact orders:\n")
  print(contact_adv$slopes, row.names = FALSE)

  adv_res <- ri_run_adversarial_mc(adv_cal$common)
  adv_sum <- ri_recovery_summary(adv_res)
  adv_full <- ri_run_full_state_stress(adv_cal$common)
  adv_geom <- ri_threshold_geometry(adv_cal$common)
  adv_rates <- ri_threshold_rate_summary(adv_geom)

  write_csv(adv_res, "Table_adversarial_recovery_full.csv")
  write_csv(adv_sum, "Table_adversarial_recovery_summary.csv")
  write_csv(adv_full, "Table_adversarial_full_state_stress.csv")
  write_csv(adv_geom, "Table_adversarial_threshold_geometry.csv")
  write_csv(adv_rates, "Table_adversarial_threshold_rate_summary.csv")

  cat("Estimated raw-threshold rates versus n:\n")
  print(adv_rates, row.names = FALSE)

  plot_ri_recovery_kappa(adv_res)
  plot_ri_recovery_raw(adv_res)
  plot_ri_threshold_geometry(adv_geom)

  cat("Adversarial experiment complete.  Raw DGP grids were not chosen from kappa.\n\n")
}

if (RUN_EXACT_KAPPA_BENCHMARK) {
  cat("--- Exact-kappa benchmark (Supplement only) ---\n")
  bench <- exact_kappa_benchmark()
  err <- max(abs(bench$kappa_target - bench$kappa_check), na.rm = TRUE)
  write_csv(bench, "Supplement_Table_exact_kappa_benchmark.csv")
  cat("Exact-kappa identity check: max absolute error =", format(err, scientific = TRUE), "\n\n")
}

if (RUN_MGG_CONTACT_DIAGNOSTIC) {
  cat("--- Complementary first-order MGG contact diagnostic ---\n")
  contact_mgg <- mgg_contact_diagnostic()
  validate_contact_diagnostic(contact_mgg)
  print(contact_mgg$slopes, row.names = FALSE)
  write_csv(contact_mgg$curves, "Table_MGG_separation_curves.csv")
  write_csv(contact_mgg$slopes, "Table_MGG_contact_slopes.csv")
  plot_contact_diagnostic(
    contact_mgg,
    file = file.path(OUTDIR, "Figure5_MGG_contact_orders.png")
  )
  cat("MGG first-order diagnostic complete.\n\n")
}

if (RUN_MGG_CONTROLLED_EXPERIMENT) {
  cat("--- Controlled MGG experiment with alpha calibration ---\n")

  set.seed(SEED_MGG_DATA)
  true_pars <- make_demo_parameters()
  truth <- rownames(true_pars)
  R_true <- ar1_cor(nrow(true_pars), rho = MGG_RHO)
  X_demo <- simulate_mgg(n = MGG_N, pars = true_pars, R = R_true)

  write_csv(X_demo, "MGG_demo_data.csv")
  write_csv(
    data.frame(margin = rownames(true_pars), true_pars, row.names = NULL, check.names = FALSE),
    "Table_MGG_true_parameters.csv"
  )
  write_csv(R_true, "Table_MGG_true_copula_correlation.csv", row.names = TRUE)

  # Initial point fits.  The fixed-c grid here is SECONDARY only; the fitted
  # objects are then used for restricted-bootstrap alpha calibration.
  point0 <- point_mgg_analysis(
    X_demo,
    c_grid = MGG_FIXED_C_GRID,
    truth = truth,
    verbose = TRUE
  )
  validate_mgg_point_diagnostics(point0$diagnostics)
  write_csv(point0$diagnostics, "Table_MGG_numerical_diagnostics.csv")

  cal_mgg <- mgg_calibrate_restricted_bootstrap(
    point_base = point0$base,
    n = MGG_N,
    alpha_grid = ALPHA_GRID,
    B = MGG_CAL_B,
    seed = SEED_MGG_CAL,
    verbose = TRUE
  )
  write_csv(cal_mgg$candidate, "Table_MGG_restricted_bootstrap_calibration.csv")
  write_csv(cal_mgg$common, "Table_MGG_common_alpha_calibration.csv")

  if (length(cal_mgg$failure_messages)) {
    writeLines(cal_mgg$failure_messages, file.path(OUTDIR, "MGG_calibration_failure_log.txt"))
  } else {
    writeLines("none", file.path(OUTDIR, "MGG_calibration_failure_log.txt"))
  }

  # Run ONE joint-row bootstrap over both the alpha-calibrated c-values and the
  # old fixed-c sensitivity grid, avoiding a second expensive refit loop.
  all_c <- sort(unique(c(cal_mgg$common$c_common, MGG_FIXED_C_GRID)))
  boot_all <- joint_row_bootstrap_mgg(
    X_demo,
    point_base = point0$base,
    c_grid = all_c,
    B = MGG_BOOT_B,
    seed = SEED_MGG_BOOT,
    verbose = TRUE
  )

  point_alpha <- mgg_make_point_table(point0$base, MGG_N, cal_mgg$common)
  boot_alpha <- mgg_extract_boot_alpha(boot_all$table, cal_mgg$common)
  full_alpha <- mgg_merge_alpha(point_alpha, boot_alpha)
  primary_mgg <- mgg_primary_alpha(full_alpha, PRIMARY_ALPHA)

  write_csv(point_alpha, "Table_MGG_point_alpha_sensitivity.csv")
  write_csv(boot_alpha, "Table_MGG_bootstrap_alpha_sensitivity.csv")
  write_csv(full_alpha, "Table_MGG_alpha_sensitivity_full.csv")
  write_csv(primary_mgg, "Table_MGG_primary_alpha005.csv")

  # Secondary fixed-c resolution path from the same bootstrap run.
  point_fixed <- point_mgg_analysis(
    X_demo,
    c_grid = MGG_FIXED_C_GRID,
    truth = truth,
    verbose = FALSE
  )$point
  boot_fixed <- boot_all$table[boot_all$table$c_tau %in% MGG_FIXED_C_GRID, , drop = FALSE]
  fixed_full <- merge_mgg_sensitivity(point_fixed, boot_fixed)
  write_csv(fixed_full, "Supplement_Table_MGG_fixed_c_sensitivity.csv")

  plot_mgg_primary_stability(
    primary_mgg,
    file = file.path(OUTDIR, "Figure6_MGG_structural_stability_alpha005.png")
  )
  plot_mgg_alpha_sensitivity(full_alpha)

  if (sum(boot_all$failures) > 0L) {
    warning("Controlled MGG joint-row bootstrap had failures; inspect logs/tables.")
  } else {
    cat("All controlled MGG joint-row bootstrap fits completed successfully.\n")
  }

  cat("\nPrimary alpha=0.05 MGG structural map:\n")
  print(
    primary_mgg[, c("margin", "truth", "selected", "c_common", "tau_n", "D_E", "D_G", "D_W", "q_E", "q_G", "q_W", "q_GG", "entropy")],
    row.names = FALSE
  )
  cat("\nControlled MGG alpha-calibrated analysis complete.\n\n")
}

# ============================================================
# 13. Reproducibility record and output guide
# ============================================================

capture.output(sessionInfo(), file = file.path(OUTDIR, "sessionInfo.txt"))

manifest <- data.frame(
  file = list.files(OUTDIR),
  generated = as.character(Sys.time()),
  stringsAsFactors = FALSE
)
write_csv(manifest, "manifest.csv")

cat("============================================================\n")
cat("PROGRAM COMPLETE\n")
cat("Outputs saved to:\n")
cat(normalizePath(OUTDIR), "\n\n")

cat("MAIN PAPER-FACING OUTPUTS\n")
cat("  Figure1_adversarial_contact_orders.png\n")
cat("  Figure2_adversarial_recovery_vs_posthoc_kappa.png\n")
cat("  Figure3_adversarial_recovery_raw_scale.png\n")
cat("  Figure4_coordinate_nonadaptation_natural_model.png\n")
cat("  Figure5_MGG_contact_orders.png\n")
cat("  Figure6_MGG_structural_stability_alpha005.png\n")
cat("  Figure7_MGG_alpha_sensitivity.png\n")
cat("  Table_adversarial_contact_slopes.csv\n")
cat("  Table_adversarial_common_calibration.csv\n")
cat("  Table_adversarial_recovery_summary.csv\n")
cat("  Table_adversarial_full_state_stress.csv\n")
cat("  Table_adversarial_threshold_geometry.csv\n")
cat("  Table_adversarial_threshold_rate_summary.csv\n")
cat("  Table_MGG_contact_slopes.csv\n")
cat("  Table_MGG_common_alpha_calibration.csv\n")
cat("  Table_MGG_primary_alpha005.csv\n")
cat("  Table_MGG_alpha_sensitivity_full.csv\n\n")

cat("SUPPLEMENT / REPRODUCIBILITY OUTPUTS\n")
cat("  Supplement_Table_exact_kappa_benchmark.csv\n")
cat("  Table_adversarial_candidate_calibration.csv\n")
cat("  Table_adversarial_contact_curves.csv\n")
cat("  Table_adversarial_recovery_full.csv\n")
cat("  Table_MGG_separation_curves.csv\n")
cat("  Table_MGG_restricted_bootstrap_calibration.csv\n")
cat("  Supplement_Table_MGG_fixed_c_sensitivity.csv\n")
cat("  Table_MGG_numerical_diagnostics.csv\n")
cat("  MGG_demo_data.csv\n")
cat("  MGG_calibration_failure_log.txt\n")
cat("  sessionInfo.txt\n")
cat("  manifest.csv\n")
cat("============================================================\n")
