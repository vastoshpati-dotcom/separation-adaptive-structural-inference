# ============================================================
# Separation-Adaptive Structural Inference
# FINAL CONSOLIDATED COSMETIC REPLOT PROGRAM
#
# PURPOSE
#   Replace the four temporary cosmetic-replot scripts with ONE
#   reproducibility script for all final manuscript-facing cosmetic
#   figure corrections.
#
# THIS SCRIPT REGENERATES ONLY THESE FIVE FIGURES
#
# Main paper:
#   1. Magnesium contact orders
#      Magnesium_meta_structural_output/
#      Figure1_meta_contact_orders.png
#
#   2. Magnesium structural transition
#      Magnesium_meta_structural_output/
#      Figure2_before_after_ISIS4_structural_transition.png
#
# Supplement S.7:
#   3. Coordinate nonadaptation threshold geometry
#      Structural_Inference_simulation_output/
#      Figure4_coordinate_nonadaptation_natural_model.png
#
#   4. Magnesium alpha sensitivity
#      Magnesium_meta_structural_output/
#      Figure3_alpha_sensitivity.png
#
#   5. Magnesium leave-one-study-out influence
#      Magnesium_meta_structural_output/
#      Figure5_leave_one_out_influence.png
#
# IMPORTANT
#   - NO Monte Carlo simulation is rerun.
#   - NO restricted bootstrap is rerun.
#   - NO parametric stability experiment is rerun.
#   - NO meta-analysis model is refitted.
#   - NO calibration is recomputed.
#   - NO random numbers are generated.
#   - NO CSV result file is modified.
#   - Existing numerical results and inference remain unchanged.
#
# FINAL COSMETIC STANDARDIZATION
#   * "Before ISIS-4" -> "Excluding ISIS-4"
#   * "Including ISIS-4" retained
#   * Selected state is read as character: F, not FALSE
#   * Structural-transition y-axis:
#       "Normalized Hellinger departure"
#   * Structural-transition panels use common y-axis 0--0.70
#   * "Heterogeneity" label restored
#   * Supplementary Figure 4 uses:
#       Hellinger-equivalent location threshold
#       Hellinger-equivalent heterogeneity threshold
#       One common coordinate threshold
#   * Supplementary state codes standardized to:
#       N, A, Het, F
#
# EXPECTED PROJECT STRUCTURE
#
#   JASA_Adaptive/
#     Structural_Inference_simulation_output/
#       Table_adversarial_threshold_geometry.csv
#
#     Magnesium_meta_structural_output/
#       Table_meta_contact_curves.csv
#       Table_primary_structural_results.csv
#       Table_alpha_sensitivity.csv
#       Table_leave_one_out_influence.csv
#
# Base R only.
# ============================================================

options(stringsAsFactors = FALSE, scipen = 6, digits = 7)

# ============================================================
# 0. PATHS
# ============================================================

SIM_DIR  <- "Structural_Inference_simulation_output"
META_DIR <- "Magnesium_meta_structural_output"

# Existing numerical inputs
CONTACT_CSV <- file.path(
  META_DIR,
  "Table_meta_contact_curves.csv"
)

SUMMARY_CSV <- file.path(
  META_DIR,
  "Table_primary_structural_results.csv"
)

THRESHOLD_CSV <- file.path(
  SIM_DIR,
  "Table_adversarial_threshold_geometry.csv"
)

ALPHA_CSV <- file.path(
  META_DIR,
  "Table_alpha_sensitivity.csv"
)

LOO_CSV <- file.path(
  META_DIR,
  "Table_leave_one_out_influence.csv"
)

# Final PNG outputs
CONTACT_PNG <- file.path(
  META_DIR,
  "Figure1_meta_contact_orders.png"
)

TRANSITION_PNG <- file.path(
  META_DIR,
  "Figure2_before_after_ISIS4_structural_transition.png"
)

SUPP_THRESHOLD_PNG <- file.path(
  SIM_DIR,
  "Figure4_coordinate_nonadaptation_natural_model.png"
)

SUPP_ALPHA_PNG <- file.path(
  META_DIR,
  "Figure3_alpha_sensitivity.png"
)

SUPP_LOO_PNG <- file.path(
  META_DIR,
  "Figure5_leave_one_out_influence.png"
)

# ============================================================
# 1. HELPERS
# ============================================================

locate_existing <- function(path, basename_only = basename(path)) {
  if (file.exists(path)) return(path)
  if (file.exists(basename_only)) return(basename_only)

  stop(
    paste0(
      "Required existing result file was not found:\n  ",
      path,
      "\n\nRun this script from the JASA_Adaptive project root after ",
      "the final numerical analyses have already been completed."
    ),
    call. = FALSE
  )
}

as_num <- function(x) {
  suppressWarnings(as.numeric(as.character(x)))
}

pick_col <- function(dat,
                     exact = character(),
                     regex = character(),
                     required = TRUE,
                     label = "column") {

  nm <- names(dat)
  nm_lower <- tolower(nm)

  for (x in exact) {
    hit <- which(nm_lower == tolower(x))
    if (length(hit) >= 1L) return(nm[hit[1L]])
  }

  for (rx in regex) {
    hit <- grep(rx, nm, ignore.case = TRUE)
    if (length(hit) >= 1L) return(nm[hit[1L]])
  }

  if (required) {
    stop(
      paste0(
        "Could not identify ", label, ".\n",
        "Available columns are:\n  ",
        paste(nm, collapse = ", ")
      ),
      call. = FALSE
    )
  }

  NULL
}

display_analysis_title <- function(x) {

  z <- as.character(x)

  z[grepl("^Before ISIS-4", z, ignore.case = TRUE)] <-
    "Excluding ISIS-4 (21 trials)"

  z[grepl("^Excluding ISIS-4", z, ignore.case = TRUE)] <-
    "Excluding ISIS-4 (21 trials)"

  z[grepl("^Including ISIS-4", z, ignore.case = TRUE)] <-
    "Including ISIS-4 (22 trials)"

  z
}

state_to_code <- function(x) {

  z <- trimws(as.character(x))
  z_low <- tolower(z)

  out <- z

  out[z_low %in% c(
    "n", "null"
  )] <- "N"

  out[z_low %in% c(
    "a",
    "average effect",
    "average effect only",
    "average-effect-only"
  )] <- "A"

  out[z_low %in% c(
    "h",
    "het",
    "heterogeneity",
    "heterogeneity only",
    "heterogeneity-only",
    "heterogeneity around zero",
    "heterogeneity around zero average effect"
  )] <- "Het"

  out[z_low %in% c(
    "f",
    "full",
    "average effect + heterogeneity",
    "average effect plus heterogeneity",
    "average-effect-plus-heterogeneity"
  )] <- "F"

  out
}

# ============================================================
# 2. CHECK ALL REQUIRED INPUT FILES BEFORE PLOTTING
# ============================================================

CONTACT_CSV   <- locate_existing(CONTACT_CSV)
SUMMARY_CSV   <- locate_existing(SUMMARY_CSV)
THRESHOLD_CSV <- locate_existing(THRESHOLD_CSV)
ALPHA_CSV     <- locate_existing(ALPHA_CSV)
LOO_CSV       <- locate_existing(LOO_CSV)

# If the script is run from inside one output directory, preserve
# local-file behavior for the corresponding outputs.
if (dirname(CONTACT_CSV) == ".") {
  CONTACT_PNG    <- "Figure1_meta_contact_orders.png"
  TRANSITION_PNG <- "Figure2_before_after_ISIS4_structural_transition.png"
  SUPP_ALPHA_PNG <- "Figure3_alpha_sensitivity.png"
  SUPP_LOO_PNG   <- "Figure5_leave_one_out_influence.png"
}

if (dirname(THRESHOLD_CSV) == ".") {
  SUPP_THRESHOLD_PNG <- "Figure4_coordinate_nonadaptation_natural_model.png"
}

# ============================================================
# 3. MAIN PAPER FIGURE: MAGNESIUM CONTACT ORDERS
# ============================================================

contact_all <- read.csv(
  CONTACT_CSV,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

required_contact <- c(
  "analysis",
  "branch",
  "r",
  "Delta"
)

missing_contact <- setdiff(
  required_contact,
  names(contact_all)
)

if (length(missing_contact) > 0L) {
  stop(
    paste0(
      "Contact-order table is missing required columns:\n  ",
      paste(missing_contact, collapse = ", ")
    ),
    call. = FALSE
  )
}

contact_all$r     <- as_num(contact_all$r)
contact_all$Delta <- as_num(contact_all$Delta)

plot_contact_orders <- function(
    contact_all,
    file = CONTACT_PNG
) {

  png(
    file,
    width = 1500,
    height = 900,
    res = 160
  )

  old <- par(no.readonly = TRUE)
  on.exit(
    {
      par(old)
      dev.off()
    },
    add = TRUE
  )

  analyses <- unique(contact_all$analysis)

  pchs <- c(1, 4)
  ltys <- c(1, 2)

  par(
    mfrow = c(1, length(analyses)),
    mar = c(4.8, 4.8, 3.0, 1.3)
  )

  for (aa in seq_along(analyses)) {

    z <- contact_all[
      contact_all$analysis == analyses[aa] &
        is.finite(contact_all$r) &
        contact_all$r > 0 &
        is.finite(contact_all$Delta) &
        contact_all$Delta > 0,
      ,
      drop = FALSE
    ]

    if (nrow(z) == 0L) {
      stop(
        paste(
          "No usable contact-order rows for",
          analyses[aa]
        ),
        call. = FALSE
      )
    }

    display_title <- display_analysis_title(
      analyses[aa]
    )

    plot(
      range(z$r),
      range(z$Delta),
      type = "n",
      log = "xy",
      xlab = "Raw structural departure r",
      ylab = expression(Delta(r)),
      main = display_title
    )

    branches <- c(
      "Location",
      "Heterogeneity"
    )

    for (j in seq_along(branches)) {

      zz <- z[
        z$branch == branches[j],
        ,
        drop = FALSE
      ]

      zz <- zz[
        order(zz$r),
        ,
        drop = FALSE
      ]

      lines(
        zz$r,
        zz$Delta,
        type = "b",
        pch = pchs[j],
        lty = ltys[j]
      )
    }

    legend(
      "topleft",
      legend = branches,
      pch = pchs,
      lty = ltys,
      bty = "n"
    )
  }

  invisible(file)
}

plot_contact_orders(contact_all)

# ============================================================
# 4. MAIN PAPER FIGURE: MAGNESIUM STRUCTURAL TRANSITION
# ============================================================

summary_tab <- read.csv(
  SUMMARY_CSV,
  check.names = FALSE,
  colClasses = "character",
  stringsAsFactors = FALSE
)

required_summary <- c(
  "analysis",
  "D_N",
  "D_A",
  "D_H",
  "tau_resolution",
  "selected"
)

missing_summary <- setdiff(
  required_summary,
  names(summary_tab)
)

if (length(missing_summary) > 0L) {
  stop(
    paste0(
      "Primary structural table is missing required columns:\n  ",
      paste(missing_summary, collapse = ", ")
    ),
    call. = FALSE
  )
}

numeric_summary_cols <- intersect(
  c(
    "K",
    "mu_EE",
    "p_effect_EE",
    "Q",
    "p_heterogeneity_Q",
    "mu_full_ML",
    "tau_full_ML",
    "D_N",
    "D_A",
    "D_H",
    "c_common",
    "tau_resolution"
  ),
  names(summary_tab)
)

summary_tab[numeric_summary_cols] <-
  lapply(
    summary_tab[numeric_summary_cols],
    as_num
  )

# Critical safeguard: preserve F as a character state label.
summary_tab$selected <- as.character(
  summary_tab$selected
)

plot_structural_transition <- function(
    summary_tab,
    file = TRANSITION_PNG
) {

  png(
    file,
    width = 1550,
    height = 900,
    res = 160
  )

  old <- par(no.readonly = TRUE)
  on.exit(
    {
      par(old)
      dev.off()
    },
    add = TRUE
  )

  par(
    mfrow = c(1, 2),
    mar = c(6.2, 5.0, 3.2, 1.4)
  )

  # Common axis for direct Excluding-vs-Including comparison.
  common_ymax <- 0.70

  for (i in seq_len(nrow(summary_tab))) {

    D <- as.numeric(
      summary_tab[
        i,
        c("D_N", "D_A", "D_H")
      ]
    )

    if (any(!is.finite(D))) {
      stop(
        paste(
          "Non-finite structural departure in row",
          i
        ),
        call. = FALSE
      )
    }

    display_title <- display_analysis_title(
      summary_tab$analysis[i]
    )

    bp <- barplot(
      D,
      names.arg = rep("", length(D)),
      ylim = c(0, common_ymax),
      ylab = "Normalized Hellinger departure",
      main = paste0(
        display_title,
        "\nSelected: ",
        summary_tab$selected[i]
      )
    )

    axis(
      1,
      at = bp,
      labels = c(
        "Null",
        "Average effect",
        "Heterogeneity"
      ),
      tick = FALSE,
      cex.axis = 0.78,
      line = -0.4
    )

    abline(
      h = summary_tab$tau_resolution[i],
      lty = 2
    )

    text(
      bp,
      D,
      labels = formatC(
        D,
        digits = 3,
        format = "f"
      ),
      pos = 3,
      cex = 0.85
    )

    legend(
      "topright",
      legend = "Calibrated threshold",
      lty = 2,
      bty = "n",
      inset = c(0.01, 0.00)
    )
  }

  invisible(file)
}

plot_structural_transition(summary_tab)

# ============================================================
# 5. SUPPLEMENT S.7 FIGURE 4:
#    COORDINATE NONADAPTATION THRESHOLD GEOMETRY
# ============================================================

thr <- read.csv(
  THRESHOLD_CSV,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

required_thr_cols <- c(
  "n",
  "q",
  "alpha",
  "b_common",
  "mu_star",
  "tau_star"
)

missing_thr <- setdiff(
  required_thr_cols,
  names(thr)
)

if (length(missing_thr) > 0L) {
  stop(
    paste0(
      "Threshold-geometry table is missing required columns:\n  ",
      paste(missing_thr, collapse = ", "),
      "\n\nAvailable columns are:\n  ",
      paste(names(thr), collapse = ", ")
    ),
    call. = FALSE
  )
}

thr$n        <- as_num(thr$n)
thr$q        <- as_num(thr$q)
thr$alpha    <- as_num(thr$alpha)
thr$b_common <- as_num(thr$b_common)
thr$mu_star  <- as_num(thr$mu_star)
thr$tau_star <- as_num(thr$tau_star)

# Figure 4 uses q = 5 and alpha = 0.05.
z4 <- thr[
  is.finite(thr$n) &
    is.finite(thr$q) &
    is.finite(thr$alpha) &
    abs(thr$q - 5) < 1e-10 &
    abs(thr$alpha - 0.05) < 1e-10 &
    is.finite(thr$mu_star) &
    is.finite(thr$tau_star) &
    is.finite(thr$b_common),
  ,
  drop = FALSE
]

if (nrow(z4) == 0L) {
  stop(
    paste0(
      "No usable q=5, alpha=0.05 rows found for ",
      "Supplementary Figure 4."
    ),
    call. = FALSE
  )
}

z4 <- z4[
  order(z4$n),
  ,
  drop = FALSE
]

png(
  SUPP_THRESHOLD_PNG,
  width = 1500,
  height = 900,
  res = 160
)

old <- par(no.readonly = TRUE)

par(
  mar = c(5.0, 5.2, 3.4, 1.4)
)

yr <- range(
  c(
    z4$mu_star,
    z4$tau_star,
    z4$b_common
  ),
  finite = TRUE
)

plot(
  z4$n,
  z4$mu_star,
  type = "b",
  pch = 1,
  lty = 1,
  ylim = yr,
  xlab = "Number of independent clusters n",
  ylab = "Raw structural threshold",
  main = "Natural coordinate nonadaptation, q = 5"
)

lines(
  z4$n,
  z4$tau_star,
  type = "b",
  pch = 2,
  lty = 2
)

lines(
  z4$n,
  z4$b_common,
  type = "b",
  pch = 4,
  lty = 3
)

legend(
  "topright",
  legend = c(
    "Hellinger-equivalent location threshold",
    "Hellinger-equivalent heterogeneity threshold",
    "One common coordinate threshold"
  ),
  pch = c(1, 2, 4),
  lty = c(1, 2, 3),
  bty = "n",
  cex = 0.86
)

par(old)
dev.off()

# ============================================================
# 6. SUPPLEMENT S.7 FIGURE 6:
#    MAGNESIUM ALPHA SENSITIVITY
# ============================================================

alp <- read.csv(
  ALPHA_CSV,
  check.names = FALSE,
  colClasses = "character",
  stringsAsFactors = FALSE
)

alpha_col <- pick_col(
  alp,
  exact = c("alpha"),
  regex = c("^alpha$", "error.*level"),
  label = "alpha column"
)

analysis_col <- pick_col(
  alp,
  exact = c("analysis"),
  regex = c("analysis", "scenario"),
  label = "analysis-label column"
)

state_col <- pick_col(
  alp,
  exact = c(
    "selected",
    "state",
    "selected_state"
  ),
  regex = c(
    "selected",
    "^state$"
  ),
  label = "selected-state column"
)

alp[[alpha_col]] <- as_num(
  alp[[alpha_col]]
)

alp[[analysis_col]] <- display_analysis_title(
  alp[[analysis_col]]
)

alp[[state_col]] <- state_to_code(
  alp[[state_col]]
)

wanted_analyses <- c(
  "Excluding ISIS-4 (21 trials)",
  "Including ISIS-4 (22 trials)"
)

z6 <- alp[
  is.finite(alp[[alpha_col]]) &
    alp[[analysis_col]] %in% wanted_analyses &
    alp[[state_col]] %in% c(
      "N", "A", "Het", "F"
    ),
  ,
  drop = FALSE
]

if (nrow(z6) == 0L) {
  stop(
    "No usable rows found for Supplementary Figure 6.",
    call. = FALSE
  )
}

state_y <- c(
  N = 1,
  A = 2,
  Het = 3,
  F = 4
)

png(
  SUPP_ALPHA_PNG,
  width = 1450,
  height = 900,
  res = 160
)

old <- par(no.readonly = TRUE)

par(
  mar = c(5.2, 7.2, 3.4, 1.5)
)

plot(
  range(
    z6[[alpha_col]],
    finite = TRUE
  ),
  c(0.7, 4.3),
  type = "n",
  xlab = expression(alpha),
  ylab = "Selected structural state",
  yaxt = "n",
  main = "Error-level sensitivity of structural selection"
)

axis(
  2,
  at = c(1, 2, 3, 4),
  labels = c(
    "N",
    "A",
    "Het",
    "F"
  ),
  las = 1
)

abline(
  v = 0.05,
  lty = 3
)

for (aa in seq_along(wanted_analyses)) {

  a_name <- wanted_analyses[aa]

  zz <- z6[
    z6[[analysis_col]] == a_name,
    ,
    drop = FALSE
  ]

  zz <- zz[
    order(zz[[alpha_col]]),
    ,
    drop = FALSE
  ]

  yy <- unname(
    state_y[
      zz[[state_col]]
    ]
  )

  lines(
    zz[[alpha_col]],
    yy,
    type = "b",
    pch = if (aa == 1L) 1 else 16,
    lty = if (aa == 1L) 1 else 2
  )
}

legend(
  "bottomright",
  legend = wanted_analyses,
  pch = c(1, 16),
  lty = c(1, 2),
  bty = "n",
  cex = 0.88
)

par(old)
dev.off()

# ============================================================
# 7. SUPPLEMENT S.7 FIGURE 7:
#    LEAVE-ONE-STUDY-OUT STRUCTURAL INFLUENCE
# ============================================================

loo <- read.csv(
  LOO_CSV,
  check.names = FALSE,
  colClasses = "character",
  stringsAsFactors = FALSE
)

study_col <- pick_col(
  loo,
  exact = c(
    "omitted_study",
    "omitted",
    "study",
    "study_label",
    "trial"
  ),
  regex = c(
    "omitt.*study",
    "^omitt",
    "study.*name",
    "^study$",
    "^trial$"
  ),
  label = "omitted-study column"
)

loo_state_col <- pick_col(
  loo,
  exact = c(
    "selected",
    "state",
    "selected_state"
  ),
  regex = c(
    "selected",
    "^state$"
  ),
  label = "leave-one-out selected-state column"
)

loo[[study_col]] <- as.character(
  loo[[study_col]]
)

loo[[loo_state_col]] <- state_to_code(
  loo[[loo_state_col]]
)

z7 <- loo[
  !is.na(loo[[study_col]]) &
    nzchar(trimws(loo[[study_col]])) &
    loo[[loo_state_col]] %in% c(
      "N", "A", "Het", "F"
    ),
  ,
  drop = FALSE
]

if (nrow(z7) == 0L) {
  stop(
    "No usable rows found for Supplementary Figure 7.",
    call. = FALSE
  )
}

x7 <- seq_len(nrow(z7))

y7 <- unname(
  state_y[
    z7[[loo_state_col]]
  ]
)

isis_idx <- grep(
  "ISIS[- ]?4",
  z7[[study_col]],
  ignore.case = TRUE
)

png(
  SUPP_LOO_PNG,
  width = 1550,
  height = 950,
  res = 160
)

old <- par(no.readonly = TRUE)

par(
  mar = c(9.0, 5.8, 3.4, 1.2)
)

plot(
  x7,
  y7,
  type = "n",
  ylim = c(0.7, 4.3),
  xaxt = "n",
  yaxt = "n",
  xlab = "Omitted study",
  ylab = "Selected state",
  main = "Leave-one-study-out structural influence"
)

axis(
  2,
  at = c(1, 2, 3, 4),
  labels = c(
    "N",
    "A",
    "Het",
    "F"
  ),
  las = 1
)

axis(
  1,
  at = x7,
  labels = z7[[study_col]],
  las = 2,
  cex.axis = 0.65
)

if (length(isis_idx) >= 1L) {
  abline(
    v = isis_idx[1L],
    lty = 3
  )
}

points(
  x7,
  y7,
  pch = 1
)

if (length(isis_idx) >= 1L) {
  points(
    x7[isis_idx[1L]],
    y7[isis_idx[1L]],
    pch = 16
  )
}

par(old)
dev.off()

# ============================================================
# 8. FINAL CONFIRMATION
# ============================================================

cat("============================================================\n")
cat("FINAL CONSOLIDATED COSMETIC REPLOT COMPLETE\n")
cat("No simulation, bootstrap, fitting, calibration, or random-number\n")
cat("generation was performed.\n\n")

cat("Existing numerical inputs used:\n")
cat(" ", normalizePath(CONTACT_CSV, mustWork = TRUE), "\n")
cat(" ", normalizePath(SUMMARY_CSV, mustWork = TRUE), "\n")
cat(" ", normalizePath(THRESHOLD_CSV, mustWork = TRUE), "\n")
cat(" ", normalizePath(ALPHA_CSV, mustWork = TRUE), "\n")
cat(" ", normalizePath(LOO_CSV, mustWork = TRUE), "\n\n")

cat("Five rewritten manuscript-facing figures:\n")
cat(" 1. ", normalizePath(CONTACT_PNG, mustWork = TRUE), "\n", sep = "")
cat(" 2. ", normalizePath(TRANSITION_PNG, mustWork = TRUE), "\n", sep = "")
cat(" 3. ", normalizePath(SUPP_THRESHOLD_PNG, mustWork = TRUE), "\n", sep = "")
cat(" 4. ", normalizePath(SUPP_ALPHA_PNG, mustWork = TRUE), "\n", sep = "")
cat(" 5. ", normalizePath(SUPP_LOO_PNG, mustWork = TRUE), "\n\n", sep = "")

cat("Final cosmetic standardization applied:\n")
cat("  * Before ISIS-4 -> Excluding ISIS-4\n")
cat("  * Including ISIS-4 retained\n")
cat("  * Selected state preserved as character: F, not FALSE\n")
cat("  * Main structural-transition y-axis normalized\n")
cat("  * Common 0--0.70 y-axis in both transition panels\n")
cat("  * Heterogeneity category restored\n")
cat("  * Supplementary Figure 4 uses heterogeneity/common-coordinate wording\n")
cat("  * Supplementary state codes standardized to N, A, Het, F\n")
cat("============================================================\n")
