#!/usr/bin/env Rscript
# September low flows in the Goat River, British Columbia
#
# Run get_data.R once to populate study_inputs. Reuse the same files for later runs.
#
#   Rscript analysis.R --self-test
#   Rscript analysis.R
#   Rscript analysis.R --paper-figures=completed_results.zip
#
# Start with run_analysis() below. The section headings appear in RStudio's
# document outline. source("analysis.R") loads the functions without starting a run.
#
# Statistics: lmomco, Lmoments, lmomRFA, MBC, goftest and FNN
# Data and figures: jsonlite, ncdf4, sf, png and qpdf

# Study settings and ensemble membership ----

GOAT_RATIO_COVARIANCE_POLICY <- "admissible_triplets_only_nonnegative_bounds_v2"

# Bootstrap draws and simulations per regional test.
GOAT_RESAMPLES <- 2000L

production_resamples <- function(value = NULL, label = "simulation count") {
  if (is.null(value)) {
    return(GOAT_RESAMPLES)
  }
  n <- suppressWarnings(as.numeric(value))
  if (length(n) != 1L || !is.finite(n) || n != GOAT_RESAMPLES) {
    stop(label, " must be ", GOAT_RESAMPLES, ".", call. = FALSE)
  }
  GOAT_RESAMPLES
}
ARCHIVE_MODELS <- c(
  "CNRM-ESM2-1",
  "FGOALS-g3",
  "IPSL-CM6A-LR",
  "MIROC-ES2L",
  "MPI-ESM1-2-HR",
  "MRI-ESM2-0",
  "NorESM2-LM",
  "TaiESM1",
  "UKESM1-0-LL"
)

model_state <- new.env(parent = emptyenv())
model_state$models <- ARCHIVE_MODELS
model_state$screened <- FALSE

retained_models <- function() model_state$models

excluded_model_names <- function() setdiff(ARCHIVE_MODELS, retained_models())

set_retained_models <- function(models) {
  models <- as.character(models)
  if (!length(models) || anyNA(models) || anyDuplicated(models) || !all(models %in% ARCHIVE_MODELS)) {
    stop("Invalid set of retained climate models.")
  }
  model_state$models <- ARCHIVE_MODELS[ARCHIVE_MODELS %in% models]
  model_state$screened <- TRUE
  invisible(retained_models())
}

reset_model_selection <- function() {
  model_state$models <- ARCHIVE_MODELS
  model_state$screened <- FALSE
  invisible(retained_models())
}

keep_retained_models <- function(d) {
  if (!"Model" %in% names(d)) {
    stop("The data need a Model column.")
  }
  d[is.na(d$Model) | !(as.character(d$Model) %in% excluded_model_names()), , drop = FALSE]
}

check_model_roster <- function(d, expected = retained_models()) {
  stopifnot(all(c("Model", "Scenario") %in% names(d)))
  pairs <- unique(d[c("Model", "Scenario")])
  if (
    !setequal(pairs$Model, expected) ||
      !setequal(pairs$Scenario, c("ssp245", "ssp585")) ||
      nrow(pairs) != 2L * length(expected)
  ) {
    stop("Expected one series per model in each SSP archive.")
  }
  invisible(TRUE)
}

historical_caption_note <- paste(
  "The 1974–1994 comparison uses the 1950–1973 reference and 1914–1957 coefficients.",
  "The later record informed predictor selection. PNWNAmet is evaluated separately.",
  "See Tables/QDM_HW_benchmark for model estimates, covariance and regional tests."
)

archive_palette <- c(
  "CNRM-ESM2-1" = "#32678A",
  "FGOALS-g3" = "#B47B39",
  "IPSL-CM6A-LR" = "#79618F",
  "MIROC-ES2L" = "#557C45",
  "MPI-ESM1-2-HR" = "#9B484B",
  "MRI-ESM2-0" = "#6595AC",
  "NorESM2-LM" = "#A49842",
  "TaiESM1" = "#9B7396",
  "UKESM1-0-LL" = "#805C43"
)
model_colours <- function() archive_palette[retained_models()]

transfer_state <- new.env(parent = emptyenv())

window_length <- function() {
  w <- transfer_state$width
  if (length(w) != 1L || !is.finite(w) || w < 4L || w != as.integer(w)) {
    stop("The paired chronological calibration must be initialized before rolling analysis.")
  }
  as.integer(w)
}

rolling_sample_label <- function() paste("Rolling", window_length(), "seasons")

projection_coefficients <- function(day = 5L) {
  fit <- transfer_state$fits[[as.character(day)]]
  if (is.null(fit) || length(fit$beta) != 3L || any(!is.finite(fit$beta))) {
    stop("Missing selected regularized coefficient for the ", day, "-day metric.")
  }
  as.numeric(fit$beta)
}

# The additive VIC control appears in the tables only.
BENCHMARK_METHODS <- c(
  'Raw VIC flow',
  'QDM VIC flow',
  'GCM precipitation transfer',
  'Anchored VIC ratio changes'
)
MAIN_METHODS <- BENCHMARK_METHODS[1:3]
METHOD_LABELS <- setNames(c('Raw VIC', 'QDM', 'Training-only tau', 'Anchored VIC'), BENCHMARK_METHODS)
METHOD_COLOURS <- setNames(c('#345c9a', '#B46A37', '#13776C', '#75618D'), BENCHMARK_METHODS)
REGIONAL_FAMILIES <- c('GLO', 'GEV', 'GNO', 'PE3', 'GPA')

# Run the analysis ----

run_analysis <- function(
  input_dir = NULL,
  output_dir = NULL,
  flow_bootstraps = NULL,
  flow_seed = NULL,
  flow_cores = NULL,
  homogeneity_sims = NULL
) {
  message("Goat River low-flow analysis")
  reset_model_selection()
  flow_settings <- flow_settings_for_run(flow_bootstraps, flow_seed, flow_cores)
  homogeneity_settings <- homogeneity_settings_for_run(homogeneity_sims)
  check_dependencies()
  root <- locate_study_inputs(input_dir)

  managed_results <- is.null(output_dir)
  results_root <- if (managed_results) results_init(file.path(script_directory(), "Results")) else NULL
  if (managed_results) {
    output_dir <- next_results_path(results_root)
  }
  if (length(output_dir) != 1L || is.na(output_dir) || !nzchar(output_dir)) {
    stop("Output must be a single nonempty folder path.")
  }
  output_dir <- path.expand(output_dir)
  dir.create(dirname(output_dir), recursive = TRUE, showWarnings = FALSE)
  parent <- normalizePath(dirname(output_dir), mustWork = TRUE)
  output_dir <- file.path(parent, basename(output_dir))
  if (file.exists(output_dir)) {
    stop("Refusing to overwrite existing results: ", output_dir)
  }
  stage <- tempfile(".Results_staging_", tmpdir = parent)
  if (!dir.create(stage)) {
    stop("Cannot create results directory.")
  }
  on.exit(preserve_interrupted_run(stage, output_dir, results_root), add = TRUE)

  data_dir <- file.path(stage, "Tables", "Historical_validation")
  dir.create(data_dir, recursive = TRUE)
  exclusion_dir <- file.path(stage, "Tables", "Model_exclusion")
  catalog <- figure_catalog(stage)
  fig <- setNames(as.list(catalog$file), catalog$id)

  # Use identical water years for the predictor screen. The selected predictor
  # then uses its full paired record to estimate the projection coefficients.
  screen_dir <- file.path(data_dir, "Climate_predictor_screen")
  screen <- predictor_screen_data(root, screen_dir, flow_settings)
  initialize_transfer(root, flow_settings)
  screen_assert_full_record(screen, transfer_state$annual, screen_dir)
  inputs <- prepare_inputs(root, data_dir, exclusion_dir)
  annual_minima <- observed_annual_minima(root)
  theory <- read_results_csv(file.path(data_dir, "Ellipsoids", "Population_3D_family_surfaces.csv"))

  # The retrospective comparison estimates beta from the early block only.
  report_observations(root, data_dir, fig, theory, annual_minima, screen)
  run_benchmark(
    data_dir,
    dirname(fig$historical),
    dirname(fig$individual_historical),
    B = flow_settings$B,
    nsim = homogeneity_settings$nsim,
    seed = flow_settings$seed,
    cores = flow_settings$cores
  )
  report_precipitation(root, data_dir, fig, theory, inputs, flow_settings, exclusion_dir)
  inputs <- select_projection_models(root, data_dir, fig, theory, inputs, exclusion_dir)

  message("Projecting low flows with ", length(retained_models()), " models.")
  projection_dir <- file.path(stage, "Tables", "Projection")
  production <- run_projections(root, data_dir, inputs, projection_dir, flow_settings)
  report_projections(data_dir, fig, production, annual_minima, theory)

  pages <- write_figure_books(stage, catalog)
  write_figure_notes(stage, production, screen)
  writeLines(capture.output(utils::sessionInfo()), file.path(stage, "R_session.txt"))
  if (managed_results) {
    results_lock(results_root, {
      # A second process may have finished while this run was computing.
      output_dir <- next_results_path(results_root)
      results_move(stage, output_dir)
      output_dir <- results_keep_latest(results_root, output_dir)
    })
  } else {
    results_move(stage, output_dir)
  }
  message(
    "Saved ",
    pages$manuscript,
    " manuscript pages and ",
    pages$diagnostic,
    " diagnostic pages in ",
    output_dir
  )
  archive_results(output_dir)
  invisible(normalizePath(output_dir))
}

check_dependencies <- function() {
  deps <- c(
    "MBC",
    "lmomco",
    "Lmoments",
    "goftest",
    "FNN",
    "lmomRFA",
    "sf",
    "qpdf",
    "jsonlite",
    "ncdf4",
    "png"
  )
  missing <- deps[!vapply(deps, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) {
    stop(
      "Install required R packages with: install.packages(c(",
      paste(sprintf("\"%s\"", missing), collapse = ", "),
      "))"
    )
  }
  check_qdm_package()
}

# Command line ----

print_usage <- function() {
  cat(
    "Goat River low flows\n",
    "  Rscript analysis.R [study_inputs] [--out=folder] [--flow-cores=2]\n",
    "                     [--flow-seed=20261209] [--flow-bootstrap=2000] [--homogeneity-sims=2000]\n\n",
    "Use one of these options on its own with an existing run:\n",
    "  --paper-figures=folder_or_zip    Redraw the paper and supplementary plots\n",
    "  --replot-figures=folder_or_zip   Redraw the regional comparison figures\n",
    "  --replot-map=folder              Redraw the study area\n",
    "  --replot-ensemble=folder         Redraw the ensemble plots\n",
    "  --replot-observed=folder         Redraw the observed diagnostics\n",
    "  --benchmark-only=folder_or_zip   Recalculate the benchmark from annual samples\n",
    "  --replot-historical=folder       Same calculation as --benchmark-only\n\n",
    "Checks without study inputs:\n",
    "  --self-test (all checks)    --lmoments-self-test\n",
    "  --qdm-self-test    --tau-self-test    --predictor-self-test    --covariance-self-test\n\n",
    "Run get_data.R first if study_inputs is missing. A full run writes to Results/New\n",
    "unless you supply --out. The results ZIP goes to ~/Downloads.\n",
    sep = ""
  )
  invisible(NULL)
}

run_cli <- function(args = commandArgs(trailingOnly = TRUE)) {
  if (any(args %in% c("--help", "-h"))) {
    return(print_usage())
  }
  checks <- list(
    "--lmoments-self-test" = test_lmoments,
    "--covariance-self-test" = test_covariance,
    "--predictor-self-test" = test_predictors,
    "--qdm-self-test" = test_qdm,
    "--tau-self-test" = test_transfer
  )
  if (identical(args, "--self-test")) {
    for (check in checks) {
      check()
    }
    return(invisible(TRUE))
  }
  if (length(args) == 1L && args %in% names(checks)) {
    return(checks[[args]]())
  }

  actions <- list(
    "--paper-figures" = redraw_paper_figures,
    "--replot-figures" = redraw_comparison_figures,
    "--benchmark-only" = benchmark_from_archive,
    "--replot-historical" = benchmark_from_archive,
    "--replot-observed" = redraw_observed,
    "--replot-map" = replot_map,
    "--replot-ensemble" = replot_ensemble
  )
  action <- intersect(sub("=.*", "", args), names(actions))
  if (length(action)) {
    if (length(args) != 1L || !grepl("=.+", args)) {
      stop("Use ", action[1L], "=path by itself.", call. = FALSE)
    }
    return(actions[[action]](sub("^[^=]+=", "", args)))
  }

  if (any(args == "--fresh")) {
    stop("To refresh inputs, run Rscript get_data.R --refresh.")
  }
  prefixes <- c(
    out = "--out=",
    boot = "--flow-bootstrap=",
    seed = "--flow-seed=",
    cores = "--flow-cores=",
    homogeneity = "--homogeneity-sims="
  )
  marked <- rep(FALSE, length(args))
  value <- setNames(vector("list", length(prefixes)), names(prefixes))
  for (nm in names(prefixes)) {
    hit <- startsWith(args, prefixes[[nm]])
    if (sum(hit) > 1L) {
      stop("Repeated ", prefixes[[nm]], " argument.")
    }
    if (any(hit)) {
      value[[nm]] <- substring(args[hit], nchar(prefixes[[nm]]) + 1L)
      if (!nzchar(value[[nm]])) stop("Empty ", prefixes[[nm]], " argument.")
    }
    marked <- marked | hit
  }
  path <- args[!marked]
  if (length(path) > 1L || any(startsWith(path, "--"))) {
    stop("Invalid arguments; use Rscript analysis.R --help.")
  }
  run_analysis(
    if (length(path)) path else NULL,
    value$out,
    flow_bootstraps = value$boot,
    flow_seed = value$seed,
    flow_cores = value$cores,
    homogeneity_sims = value$homogeneity
  )
}

# Sample L-moments, admissibility and family fitting ----

# The order breaks ties in the minimum-distance fit.
FAMILIES <- c("GEV", "GLO", "GNO", "PE3", "GPA")
RATIO_NAMES <- c("LCV", "Lskewness", "Lkurtosis")

# Population bounds for nonnegative discharge. Keep the original estimates for diagnostics.
ratio_violations <- function(x) {
  if (is.null(dim(x))) {
    x <- matrix(as.numeric(x), nrow = 1L)
  }
  x <- as.matrix(x)
  stopifnot(is.numeric(x), ncol(x) == 3L)
  cv <- x[, 1L]
  skew <- x[, 2L]
  kurt <- x[, 3L]
  tol <- 1e-12
  cbind(
    "Undefined L-moment ratio" = rowSums(!is.finite(x)) > 0,
    "L-CV outside (0,1)" = cv <= 0 | cv >= 1,
    "L-skewness outside (-1,1)" = abs(skew) >= 1,
    "L-skewness below nonnegative L-CV bound" = skew < 2 * cv - 1 - tol,
    "L-kurtosis >= 1" = kurt >= 1,
    "L-kurtosis below L-skewness bound" = kurt < (5 * skew^2 - 1) / 4 - tol
  )
}

valid_ratios <- function(x) rowSums(ratio_violations(x), na.rm = TRUE) == 0L

lm_ratio_issue <- function(x) {
  x <- as.numeric(x)
  if (length(x) != 3L || any(!is.finite(x))) {
    return("Undefined L-moment ratio")
  }
  problems <- ratio_violations(x)
  paste(colnames(problems)[problems[1L, ]], collapse = "; ")
}

lm_ratio_audit <- function(d, cols = RATIO_NAMES) {
  stopifnot(all(cols %in% names(d)))
  d$LMRatioIssue <- vapply(
    seq_len(nrow(d)),
    function(i) {
      lm_ratio_issue(unlist(d[i, cols, drop = FALSE], use.names = FALSE))
    },
    character(1L)
  )
  d$ValidLMRatios <- !nzchar(d$LMRatioIssue)
  d
}

# lmomco reports L-CV in ratios[2], followed by L-skewness and L-kurtosis.
sample_lmoments <- function(x) {
  if (!is.numeric(x) || length(x) < 4L || any(!is.finite(x))) {
    stop("At least four finite observations are required.")
  }
  # Constant bootstrap samples have no defined shape.
  if (diff(range(x)) == 0) {
    L <- c(x[1L], 0, 0, 0)
    ratios <- c(if (x[1L] != 0) 0 else NA_real_, NA_real_, NA_real_)
  } else {
    fit <- lmomco::lmoms(as.numeric(x), nmom = 4L)
    L <- fit$lambdas
    ratios <- fit$ratios[2:4]
    ratios[!is.finite(ratios)] <- NA_real_
  }
  list(L = as.numeric(L), tau = setNames(as.numeric(ratios), RATIO_NAMES))
}

# One bootstrap draw per row. Lmoments takes samples in columns and returns the
# unstandardized L1 to L4, so L-CV and the two shape ratios have different divisors.
row_lmoments <- function(x) {
  x <- as.matrix(x)
  if (!is.numeric(x) || ncol(x) < 4L || nrow(x) == 0L || any(!is.finite(x))) {
    stop("Each sample must contain at least four finite observations.")
  }
  L <- unname(Lmoments::Lmoments(t(x), rmax = 4L))
  # Roundoff can leave tiny nonzero L2 values in constant samples.
  near_zero <- which(abs(L[, 2L]) <= 64 * .Machine$double.eps * pmax(1, abs(L[, 1L])))
  for (i in near_zero) {
    if (all(x[i, ] == x[i, 1L])) L[i, ] <- c(x[i, 1L], 0, 0, 0)
  }
  tau <- L[, 2:4, drop = FALSE] / L[, c(1, 2, 2), drop = FALSE]
  tau[!is.finite(tau)] <- NA_real_
  colnames(tau) <- RATIO_NAMES
  list(L = L, L1 = L[, 1L], tau = tau)
}

fit_family <- function(L, family) {
  if (!family %in% FAMILIES) {
    stop("Unknown distribution family: ", family, call. = FALSE)
  }
  L <- as.numeric(L[c("L1", "L2", "L3")])
  if (any(!is.finite(L)) || L[2L] <= 0 || abs(L[3L] / L[2L]) >= 1) {
    return(NULL)
  }
  # vec2lmom expects L-skewness as its third entry.
  p <- tryCatch(
    {
      moments <- lmomco::vec2lmom(c(L[1L], L[2L], L[3L] / L[2L]), checklmom = TRUE)
      suppressWarnings(lmomco::lmom2par(moments, type = tolower(family)))
    },
    error = function(e) NULL
  )
  if (length(p$para) != 3L || any(!is.finite(p$para)) || p$para[2L] <= 0) {
    return(NULL)
  }
  p
}

# These nodes span the signed L-skewness range for each candidate distribution.
family_nodes <- function(step = .001) {
  stopifnot(length(step) == 1L, is.finite(step), step > 0, step < 1)
  target <- sort(unique(c(seq(-1 + 1e-7, 1 - 1e-7, length.out = ceiling((2 - 2e-7) / step) + 1L), 0)))
  make <- function(f) {
    at <- function(t3) {
      p <- fit_family(c(L1 = 10, L2 = 1, L3 = t3), f)
      if (is.null(p)) {
        return(c(NA_real_, NA_real_))
      }
      m <- suppressWarnings(tryCatch(lmomco::par2lmom(p), error = function(e) NULL))
      if (is.null(m) || length(m$ratios) < 4L) {
        return(c(NA_real_, NA_real_))
      }
      as.numeric(m$ratios[3:4])
    }
    v <- t(vapply(target, at, numeric(2L)))
    colnames(v) <- c("t3", "t4")
    v <- unique(v[apply(v, 1L, function(x) all(is.finite(x))), , drop = FALSE])
    if (!nrow(v)) {
      stop("No estimable theoretical L-moment nodes for ", f)
    }
    list(v = v[order(v[, "t3"]), , drop = FALSE])
  }
  stats::setNames(lapply(FAMILIES, make), FAMILIES)
}

# Minimize over L-CV analytically. Only the marginal shape covariance
# enters the distance, while the full matrix locates the nearest point.
distance_to_families <- function(mu, S, nodes) {
  stopifnot(length(mu) == 3L, all(is.finite(mu)), all(dim(S) == c(3L, 3L)))
  P <- chol2inv(chol(S))
  K <- chol2inv(chol(S[2:3, 2:3]))
  slope <- as.numeric(K %*% S[2:3, 1])
  lapply(nodes, function(node) {
    d2 <- stats::mahalanobis(node$v, mu[2:3], K, inverted = TRUE)
    j <- which.min(d2)
    delta <- node$v[j, ] - mu[2:3]
    point <- c(mu[1] + sum(delta * slope), node$v[j, ])
    direct <- as.numeric(stats::mahalanobis(point, mu, P, inverted = TRUE))

    stopifnot(abs(direct - d2[j]) <= 1e-8 * max(1, abs(direct)))
    list(D = sqrt(max(0, d2[j])), point = unname(point))
  })
}

window_moments <- function(x) {
  if (length(x) != window_length()) {
    stop("Expected ", window_length(), " complete seasons.")
  }
  fit <- sample_lmoments(x)
  if (any(fit$L[1:2] <= 0)) {
    stop("Undefined sample L-moment ratio.")
  }
  c(setNames(fit$L, paste0("L", 1:4)), fit$tau)
}

row_ratios <- function(x) row_lmoments(x)$tau

sample_ratios <- function(x) unname(sample_lmoments(x)$tau)

# Bootstrap covariance and joint regions ----

# Wang and Hutson (2013), equations 18 and 20. The empirical bootstrap
# covariance is a quadratic form in spacings between consecutive order statistics.
bootstrap_lmoment_covariance <- function(x) {
  spacings <- matrix(diff(sort(as.numeric(x))), ncol = 1L)
  G <- kronecker(spacings, diag(4L))
  C <- crossprod(G, spacing_covariance(length(x)) %*% G)
  (C + t(C)) / 2
}

spacing_covariance <- local({
  cache <- new.env(parent = emptyenv())
  function(n) {
    key <- as.character(n)
    if (exists(key, cache, inherits = FALSE)) {
      return(cache[[key]])
    }
    if (n < 4L) {
      stop('At least four observations required')
    }
    counts <- 0:n
    cuts <- seq_len(n - 1L)
    # For a cut with k values below it the sample is k zeros followed by n-k ones.
    # The same step functions apply to every record of length n.
    steps <- 1 * outer(seq_len(n), counts, ">")
    step_lmoments <- unname(Lmoments::Lmoments(steps, rmax = 4L))

    mass <- vapply(cuts, function(j) stats::dbinom(counts, n, j / n), numeric(n + 1L))
    centered <- lapply(cuts, function(j) {
      expected <- drop(crossprod(mass[, j], step_lmoments))
      sweep(step_lmoments, 2L, expected, "-")
    })
    # If there are b resampled observations at or below rank k, the number
    # at or below an earlier rank j follows Binomial(b, j/k).
    C <- matrix(0, 4L * (n - 1L), 4L * (n - 1L))
    for (k in cuts) {
      kk <- 4L * (k - 1L) + 1:4
      wk <- mass[, k] * centered[[k]]
      C[kk, kk] <- crossprod(centered[[k]], wk)
      for (j in seq_len(k - 1L)) {
        jj <- 4L * (j - 1L) + 1:4
        cond <- outer(counts, counts, function(a, b) stats::dbinom(a, b, j / k))
        block <- crossprod(centered[[j]], cond %*% wk)
        C[jj, kk] <- block
        C[kk, jj] <- t(block)
      }
    }
    cache[[key]] <- C
    C
  }
})

ratio_covariance <- function(x, moments) {
  L <- moments$L
  tau <- moments$tau
  J <- rbind(
    c(-tau[1L], 1, 0, 0) / L[1L],
    c(0, -tau[2L], 1, 0) / L[2L],
    c(0, -tau[3L], 0, 1) / L[2L]
  )
  dimnames(J) <- NULL
  S <- J %*% bootstrap_lmoment_covariance(x) %*% t(J)
  S <- (S + t(S)) / 2
  chol(S)
  S
}

flow_ratio_statistics <- function(x) {
  if (length(x) < 4L || any(!is.finite(x)) || any(x < 0) || diff(range(x)) <= 0) {
    stop("Joint L-moment ratios require four or more finite, nonconstant, nonnegative values.")
  }
  fit <- sample_lmoments(x)
  if (any(fit$L[1:2] <= 0)) {
    stop("Undefined L-moment denominator")
  }
  tau <- setNames(fit$tau, paste0("tau", 2:4))
  issue <- lm_ratio_issue(tau)
  list(
    L = fit$L,
    tau = tau,
    S = ratio_covariance(x, fit),
    LMRatioIssue = issue,
    ValidLMRatios = !nzchar(issue)
  )
}

region_overlap <- function(observed, other, directions) {
  # x = center + sqrt(chi-squared cutoff) * transform * u, for ||u|| <= 1.
  # Start in the observed unit sphere and clip each outward ray to both regions.
  levels <- c(0.50, 0.95)
  radius <- sqrt(stats::qchisq(levels, df = 3L))
  common <- (4 * pi / 3) * radius^3
  obs_volume <- common * prod(diag(observed$transform))
  other_volume <- common * prod(diag(other$transform))
  if (
    identical(observed$center, other$center) &&
      identical(observed$transform, other$transform)
  ) {
    intersection <- obs_volume
  } else {
    map <- forwardsolve(other$transform, observed$transform)
    w <- directions %*% t(map)
    a <- rowSums(w^2)
    displacement <- forwardsolve(other$transform, observed$center - other$center)
    proj <- drop(w %*% displacement)
    fraction <- vapply(
      radius,
      function(r) {
        b <- proj / r
        constant <- sum((displacement / r)^2) - 1
        discriminant <- b^2 - a * constant
        half <- sqrt(pmax(0, discriminant))
        low <- pmax(0, (-b - half) / a)
        high <- pmin(1, (-b + half) / a)
        mean(ifelse(discriminant > 0 & high > low, high^3 - low^3, 0))
      },
      numeric(1)
    )
    intersection <- pmin(obs_volume * fraction, obs_volume, other_volume)
  }
  union_volume <- obs_volume + other_volume - intersection
  list(
    jaccard = 100 * (intersection / union_volume),
    observed_volume = obs_volume,
    other_volume = other_volume,
    intersection = intersection,
    union = union_volume
  )
}

integration_directions <- function() {
  nz <- 512L
  nphi <- 2L * nz
  z <- rep(-1 + (seq_len(nz) - 0.5) * 2 / nz, each = nphi)
  phi <- rep((seq_len(nphi) - 0.5) * 2 * pi / nphi, times = nz)
  radius <- sqrt(1 - z^2)
  cbind(radius * cos(phi), radius * sin(phi), z)
}

ratio_region <- function(center, cov) {
  if (any(!is.finite(center)) || any(!is.finite(cov))) {
    return(NULL)
  }
  root <- tryCatch(unname(t(chol(cov))), error = function(e) NULL)
  if (is.null(root)) {
    return(NULL)
  }
  list(center = unname(center), transform = root)
}

# Some candidate predictors have no variation in a particular window.
# Keep their place in the screening table even if no region can be estimated.
predictor_ratio_statistics <- function(x) {
  missing_cov <- matrix(NA_real_, 3L, 3L)
  missing_result <- list(center = rep(NA_real_, 3L), cov = missing_cov)
  if (length(x) < 5L || any(!is.finite(x)) || diff(range(x)) == 0) {
    return(missing_result)
  }
  fit <- sample_lmoments(x)
  tol <- 64 * .Machine$double.eps * max(1, abs(x))
  if (fit$L[2L] <= 0 || abs(fit$L[1L]) <= tol) {
    return(missing_result)
  }
  S <- tryCatch(
    {
      S <- ratio_covariance(x, fit)
      dimnames(S) <- list(paste0("tau", 2:4), paste0("tau", 2:4))
      S
    },
    error = function(e) missing_cov
  )
  list(center = unname(fit$tau), cov = S)
}

check_joint_covariance <- function(S, n, label) {
  S <- as.matrix(S)
  if (!identical(dim(S), c(as.integer(n), as.integer(n))) || any(!is.finite(S))) {
    stop(label, ": expected a finite ", n, " x ", n, " covariance matrix")
  }
  scale <- max(abs(S), .Machine$double.eps)
  if (max(abs(S - t(S))) > 1e-9 * scale) {
    stop(label, ": covariance is not symmetric")
  }
  S <- (S + t(S)) / 2
  ev <- eigen(S, symmetric = TRUE, only.values = TRUE)$values
  if (min(ev) <= 1e-12 * max(ev)) {
    stop(label, ": covariance is singular or not positive definite")
  }
  S
}

covariance_fields <- function(S, prefix = "Cov") {
  indices <- cbind(c(1, 1, 1, 2, 2, 3), c(1, 2, 3, 2, 3, 3))
  names <- paste0(prefix, c("22", "23", "24", "33", "34", "44"))
  setNames(as.list(as.numeric(S[indices])), names)
}

covariance_row <- function(S) t(as.matrix(unlist(covariance_fields(S))))

# Each training draw has its own sampling variance for the regularization penalty.
bootstrap_ratio_variances <- function(samples) {
  samples <- as.matrix(samples)
  n <- ncol(samples)
  stopifnot(n >= 4L, all(is.finite(samples)))
  x <- t(vapply(
    seq_len(nrow(samples)),
    function(i) {
      sort.int(samples[i, ], method = "quick")
    },
    numeric(n)
  ))
  k <- spacing_covariance(n)
  moments <- row_lmoments(samples)
  L <- moments$L
  tau <- moments$tau

  delta <- x[, -1L, drop = FALSE] - x[, -n, drop = FALSE]
  ii <- lapply(1:4, function(i) seq.int(i, 4L * (n - 1L), by = 4L))
  cross <- function(i, j) rowSums((delta %*% k[ii[[i]], ii[[j]], drop = FALSE]) * delta)
  c11 <- cross(1, 1)
  c12 <- cross(1, 2)
  c22 <- cross(2, 2)
  c23 <- cross(2, 3)
  c33 <- cross(3, 3)
  c24 <- cross(2, 4)
  c44 <- cross(4, 4)
  # Variances of L2/L1, L3/L2 and L4/L2. Algebraically diag(J C J').
  variance <- cbind(
    (tau[, 1]^2 * c11 - 2 * tau[, 1] * c12 + c22) / L[, 1]^2,
    (tau[, 2]^2 * c22 - 2 * tau[, 2] * c23 + c33) / L[, 2]^2,
    (tau[, 3]^2 * c22 - 2 * tau[, 3] * c24 + c44) / L[, 2]^2
  )
  tau[!is.finite(tau)] <- NA_real_
  variance[!is.finite(variance) | variance < 0] <- NA_real_
  colnames(tau) <- colnames(variance) <- RATIO_NAMES
  list(tau = tau, variance = variance)
}

# Streamflow and climate records ----

script_directory <- function() {
  files <- unlist(
    lapply(sys.frames(), function(x) if (!is.null(x$ofile)) as.character(x$ofile)),
    use.names = FALSE
  )
  args <- commandArgs(FALSE)
  cmdfile <- sub("^--file=", "", grep("^--file=", args, value = TRUE))
  actual <- c(files, cmdfile)
  spaced <- !file.exists(actual)
  actual[spaced] <- gsub("~+~", " ", actual[spaced], fixed = TRUE)
  actual <- actual[file.exists(actual)]
  if (length(actual)) dirname(normalizePath(tail(actual, 1L))) else getwd()
}

# Complete Septembers only. A moving mean never crosses a month boundary.
september_low_flow <- function(q, days = 5L) {
  if (length(q) != 30L || any(!is.finite(q))) {
    return(NA_real_)
  }
  if (days == 1L) {
    return(min(q))
  }
  min(rowMeans(stats::embed(as.numeric(q), days)))
}

september_low_flows <- function(q) {
  stopifnot(length(q) %% 30L == 0L)
  apply(matrix(q, ncol = 30L, byrow = TRUE), 1L, september_low_flow)
}

read_routed_flows <- function(archive_dir, observed_annual) {
  index <- utils::read.csv(file.path(archive_dir, "matched_runs.csv"), stringsAsFactors = FALSE)
  required <- c(
    "Series",
    "Model",
    "Scenario",
    "FlowRealization",
    "FlowReach",
    "FlowFile",
    "HistoricalThroughYear"
  )
  stopifnot(
    all(required %in% names(index)),
    nrow(index) == 18L,
    !anyDuplicated(index$Series),
    all(index$FlowReach == 5025197),
    all(index$HistoricalThroughYear == 2014),
    all(index$FlowRealization == index$ClimateRealization),
    length(unique(index$FlowFile)) == 1L
  )
  file <- file.path(archive_dir, unique(index$FlowFile))
  ff <- utils::read.csv(file, stringsAsFactors = FALSE)
  trg <- observed_annual
  yy <- trg$Year[trg$Year >= 1950L & trg$Year <= 2014L & is.finite(trg$Goat)]
  if (!length(yy)) {
    stop("No overlapping observed Goat and simulated VIC seasons.")
  }
  dates <- as.vector(t(outer(as.character(yy), sprintf("%02d", 1:30), function(y, d) {
    paste0(y, "-09-", d)
  })))
  ff <- ff[ff$Date %in% dates, , drop = FALSE]
  if (!setequal(unique(ff$Series), index$Series)) {
    stop("Routed series do not match the verified member manifest.")
  }
  by_series <- split(ff, ff$Series)
  series <- list()
  audit <- list()
  series[[1L]] <- data.frame(
    Year = yy,
    Series = "Observed",
    Model = "Observed",
    Scenario = "Observed",
    Realization = "",
    Value = trg$Goat[match(yy, trg$Year)],
    stringsAsFactors = FALSE
  )
  for (model in unique(index$Model)) {
    f <- index[index$Model == model, ]
    f <- f[match(c("ssp245", "ssp585"), f$Scenario), ]
    stopifnot(!anyNA(f$Series), length(unique(f$FlowRealization)) == 1L)
    get_flow <- function(j) {
      d <- by_series[[f$Series[j]]]
      stopifnot(
        nrow(d) == length(dates),
        !anyDuplicated(d$Date),
        all(d$Model == model),
        all(d$Scenario == f$Scenario[j])
      )
      d <- d[match(dates, d$Date), ]
      if (anyNA(d$Date) || any(!is.finite(d$Flow)) || any(d$Flow < 0)) {
        stop("Invalid complete September routed series.")
      }
      unname(d$Flow)
    }
    a <- get_flow(1)
    b <- get_flow(2)
    av <- september_low_flows(a)
    bv <- september_low_flows(b)

    identical_seasons <- identical(av, bv)
    # Even if seasonal summaries match, distinct source histories stay traceable in the audit.
    audit[[model]] <- data.frame(
      Model = model,
      Realization = f$FlowRealization[1],
      StartYear = min(yy),
      EndYear = max(yy),
      Years = length(yy),
      ComparedSeptemberDays = length(a),
      DistinctDailyValues = sum(a != b),
      MaxDailyDifference_m3s = max(abs(a - b)),
      DistinctAnnualMinima = sum(av != bv),
      MaxAnnualDifference_m3s = max(abs(av - bv))
    )
    for (j in if (identical_seasons) 1L else 1:2) {
      series[[length(series) + 1L]] <- data.frame(
        Year = yy,
        Series = if (identical_seasons) model else f$Series[j],
        Model = model,
        Scenario = if (identical_seasons) "historical" else f$Scenario[j],
        Realization = f$FlowRealization[j],
        Value = list(av, bv)[[j]]
      )
    }
  }
  ans <- pooled_annual_records(do.call(rbind, series), yy)
  ans$audit <- do.call(rbind, audit)
  ans$manifest <- index
  ans
}

pooled_annual_records <- function(annual, years) {
  years <- sort(unique(as.integer(years)))
  stopifnot(
    !anyDuplicated(annual[c("Series", "Year")]),
    !anyNA(annual$Value),
    all(is.finite(annual$Value)),
    all(annual$Value >= 0),
    all(vapply(
      split(annual$Year, annual$Series),
      function(y) identical(sort(as.integer(y)), years),
      logical(1)
    ))
  )
  rownames(annual) <- NULL
  list(annual = annual, years = years)
}

climate_dates <- function(calendar) {
  if (calendar == "360_day") {
    return(sprintf(
      "%04d-%02d-%02d",
      rep(1950:2100, each = 360),
      rep(rep(1:12, each = 30), times = 151),
      rep(1:30, times = 151 * 12)
    ))
  }
  gregorian <- seq.Date(as.Date("1950-01-01"), as.Date("2100-12-31"), by = "day")
  if (calendar %in% c("noleap", "365_day")) {
    gregorian <- gregorian[format(gregorian, "%m-%d") != "02-29"]
  } else if (!calendar %in% c("standard", "gregorian", "proleptic_gregorian")) {
    stop("Unsupported source calendar: ", calendar)
  }
  as.character(gregorian)
}

check_climate_target <- function(climate, target) {
  fields <- c(
    "TargetClimateID",
    "TargetStationID",
    "RequestedLatitude",
    "RequestedLongitude",
    "GridLatitude",
    "GridLongitude",
    "GridLatitudeOrigin",
    "GridLongitudeOrigin",
    "GridLatitudeStep",
    "GridLongitudeStep"
  )
  err <- function() {
    stop(
      "The climate inputs must use the nearest CanDCS-M6 cell to ECCC Creston 1142160. Run Rscript get_data.R --refresh."
    )
  }
  if (!all(fields %in% names(climate)) || !nrow(climate)) {
    err()
  }
  if (
    !all(is.finite(as.matrix(climate[fields[-(1:2)]]))) ||
      anyNA(climate[fields[1:2]]) ||
      any(as.character(climate$TargetClimateID) != target$ClimateID) ||
      any(as.character(climate$TargetStationID) != target$StationID) ||
      any(abs(climate$RequestedLatitude - target$Latitude) > 1e-8) ||
      any(abs(climate$RequestedLongitude - target$Longitude) > 1e-8)
  ) {
    err()
  }
  for (axis in c("Latitude", "Longitude")) {
    at <- climate[[paste0("Grid", axis, "Origin")]]
    step <- climate[[paste0("Grid", axis, "Step")]]
    if (any(step <= 0)) {
      err()
    }
    expected <- at + round((target[[axis]] - at) / step) * step
    center <- climate[[paste0("Grid", axis)]]
    if (any(abs(center - expected) > 0.000006) || diff(range(center)) > 0.00001) err()
  }
  invisible(TRUE)
}

# GeoMet x/y are decimal degrees. The named latitude and longitude fields use degrees, minutes and seconds.
creston_target <- function(observed_dir) {
  path <- file.path(observed_dir, "Creston", "source", "stations", "1142160.csv")
  if (!file.exists(path)) {
    stop("Missing downloaded ECCC Creston station metadata: ", path)
  }
  station <- utils::read.csv(
    path,
    colClasses = "character",
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  fields <- c("CLIMATE_IDENTIFIER", "STN_ID", "STATION_NAME", "x", "y")
  if (
    !all(fields %in% names(station)) ||
      nrow(station) != 1L ||
      !identical(station$CLIMATE_IDENTIFIER, "1142160") ||
      !identical(station$STN_ID, "1111") ||
      !identical(toupper(trimws(station$STATION_NAME)), "CRESTON")
  ) {
    stop("Invalid primary Creston station metadata.")
  }
  lat <- as.numeric(station$y)
  lon <- as.numeric(station$x)
  if (!is.finite(lat) || !is.finite(lon) || lat < -90 || lat > 90 || lon < -180 || lon > 180) {
    stop("Invalid ECCC decimal geographic coordinates for Creston.")
  }
  data.frame(
    ClimateID = station$CLIMATE_IDENTIFIER,
    StationID = station$STN_ID,
    StationName = station$STATION_NAME,
    Latitude = lat,
    Longitude = lon,
    stringsAsFactors = FALSE
  )
}

read_climate_series <- function(
  run_dir,
  climate_dir = file.path(run_dir, "Goat_CMIP6_Inputs"),
  subset_years = NULL
) {
  obsdir <- file.path(run_dir, "Fresh_Observations")
  obsfile <- file.path(obsdir, "Creston", "daily", "1142160.csv.gz")
  index <- utils::read.csv(file.path(climate_dir, "matched_runs.csv"), stringsAsFactors = FALSE)
  manifest <- utils::read.csv(
    file.path(climate_dir, "Climate", "Climate_manifest.csv"),
    stringsAsFactors = FALSE
  )
  target <- creston_target(obsdir)
  check_climate_target(manifest, target)
  models <- ARCHIVE_MODELS
  scenarios <- c("ssp245", "ssp585")
  wanted <- as.vector(outer(models, scenarios, paste, sep = "_"))
  stopifnot(
    setequal(index$Series, wanted),
    !anyDuplicated(index$Series),
    setequal(manifest$Series, wanted),
    !anyDuplicated(manifest$Series)
  )
  index <- index[match(wanted, index$Series), , drop = FALSE]
  manifest <- manifest[match(wanted, manifest$Series), , drop = FALSE]
  paths <- file.path(climate_dir, index$ClimateFile)
  stopifnot(
    all(file.exists(paths)),
    all(index$ClimateFile == manifest$DailyFile),
    all(index$HistoricalThroughYear == 2014L),
    all(index$ScenarioFromYear == 2015L),
    all(index$FlowRealization == index$ClimateRealization),
    all(index$ClimateRealization == manifest$Realization),
    all(index$Model == manifest$Model),
    all(index$Scenario == manifest$Scenario),
    all(index$ClimateCalendar == manifest$Calendar),
    all(index$ClimateGridLatitude == manifest$GridLatitude),
    all(index$ClimateGridLongitude == manifest$GridLongitude),
    all(index$ClimateTargetID == target$ClimateID),
    all(index$ClimateTargetName == target$StationName),
    all(index$Series == paste(index$Model, index$Scenario, sep = "_")),
    all(unname(tools::md5sum(paths)) == manifest$MD5)
  )
  full_years <- 1950:2014
  station <- utils::read.csv(
    obsfile,
    stringsAsFactors = FALSE,
    colClasses = c(Date = "character", ClimateID = "character", StationID = "character")
  )
  stopifnot(
    !anyDuplicated(station$Date),
    all(station$ClimateID == target$ClimateID),
    all(station$StationID == target$StationID)
  )
  # A missing day invalidates the precipitation total for that season.

  dates <- as.vector(t(outer(
    full_years,
    c(sprintf("08-%02d", 1:31), sprintf("09-%02d", 1:30)),
    paste,
    sep = "-"
  )))
  x <- station$Precip_mm[match(dates, station$Date)]
  if (any(x < 0, na.rm = TRUE)) {
    stop("Negative daily precipitation in the Creston observations.")
  }
  rain <- matrix(x, nrow = length(full_years), byrow = TRUE)
  total <- rowSums(rain)
  available <- rowSums(is.finite(rain))
  year_table <- data.frame(
    Year = full_years,
    CrestonExpectedDays = 61L,
    CrestonCompleteDays = available,
    CrestonAugSep_mm = total,
    Used = is.finite(total)
  )
  if (!is.null(subset_years)) {
    year_table$Used <- year_table$Used & full_years %in% subset_years
  }
  years <- year_table$Year[year_table$Used]
  station_annual <- data.frame(
    Year = years,
    Series = "Observed",
    Model = "Observed",
    Scenario = "Observed",
    Realization = NA_character_,
    Value = total[match(years, full_years)]
  )
  series <- list(Observed = station_annual)
  audit <- list()
  full_sums <- list()
  for (model in models) {
    ix <- which(index$Model == model)
    ix <- ix[match(scenarios, index$Scenario[ix])]
    stopifnot(
      length(ix) == 2L,
      length(unique(index$ClimateRealization[ix])) == 1L,
      length(unique(index$ClimateCalendar[ix])) == 1L
    )
    calendar <- index$ClimateCalendar[ix[1]]
    expected <- climate_dates(calendar)
    expected <- expected[substr(expected, 1, 4) <= "2014"]
    is_summer <- substr(expected, 6, 7) %in% c("08", "09")
    summer_year <- as.integer(substr(expected[is_summer], 1, 4))
    per_season <- if (calendar == "360_day") 60L else 61L
    stopifnot(all(table(summer_year) == per_season))
    precip <- lapply(ix, function(i) {
      # Only load the two dataset columns used in this comparison.
      cols <- names(utils::read.csv(paths[i], nrows = 0L))
      if (!all(c("Date", "Precip_mm") %in% cols)) {
        stop("Missing daily climate fields: ", model)
      }
      classes <- ifelse(cols == "Date", "character", ifelse(cols == "Precip_mm", "numeric", "NULL"))
      z <- utils::read.csv(paths[i], colClasses = classes, stringsAsFactors = FALSE)
      z <- z[substr(z$Date, 1, 4) <= "2014", , drop = FALSE]
      if (!identical(z$Date, expected) || any(!is.finite(z$Precip_mm)) || any(z$Precip_mm < 0)) {
        stop("Incomplete model-calendar history or invalid precipitation: ", index$Series[i])
      }
      z$Precip_mm
    })
    totals <- lapply(precip, function(x) {
      z <- rowsum(x[is_summer], summer_year, reorder = TRUE)
      stopifnot(identical(as.integer(rownames(z)), full_years))
      as.numeric(z)
    })
    daily_diff <- abs(precip[[1]] - precip[[2]])
    sum_diff <- abs(totals[[1]] - totals[[2]])
    common <- full_years %in% years
    use_both <- any(sum_diff[common] > 0)
    audit[[model]] <- data.frame(
      Model = model,
      Realization = index$ClimateRealization[ix[1]],
      ClimateCalendar = calendar,
      Start = 1950L,
      End = 2014L,
      CompleteCommonSeasons = length(years),
      AugSepCalendarDays = per_season,
      HistoricalDays = length(daily_diff),
      DifferingHistoricalDailyPrecip = sum(daily_diff > 0),
      MaxHistoricalDailyDifference_mm = max(daily_diff),
      DifferingHistoricalAugSepDailyPrecip = sum(daily_diff[is_summer] > 0),
      MaxHistoricalAugSepDailyDifference_mm = max(daily_diff[is_summer]),
      DifferingCommonAugSepTotals = sum(sum_diff[common] > 0),
      MaxCommonAugSepTotalDifference_mm = max(sum_diff[common]),
      PlottedBranches = if (use_both) 2L else 1L
    )
    for (j in 1:2) {
      i <- ix[j]
      id <- if (use_both) index$Series[i] else model
      row <- data.frame(
        Year = full_years,
        Series = index$Series[i],
        Model = model,
        Scenario = scenarios[j],
        Realization = index$ClimateRealization[i],
        Value = totals[[j]]
      )
      full_sums[[index$Series[i]]] <- row
      if (!use_both && j == 2L) {
        next
      }
      row$Series <- id
      if (!use_both) {
        row$Scenario <- "historical"
      }
      series[[id]] <- row[common, ]
    }
  }
  out <- pooled_annual_records(do.call(rbind, series), years)
  out$audit <- do.call(rbind, audit)
  rownames(out$audit) <- NULL
  out$manifest <- index
  out$manifest$ClimateUnits <- "mm/day"
  out$manifest$DailyFileMD5 <- manifest$MD5
  out$manifest$CrestonClimateID <- target$ClimateID
  out$year_table <- year_table
  out$all_historical_sums <- do.call(rbind, full_sums)
  out
}

wsc_read_historical <- function(path, station) {
  x <- utils::read.csv(
    path,
    check.names = FALSE,
    stringsAsFactors = FALSE,
    colClasses = "character",
    fileEncoding = "UTF-8-BOM",
    na.strings = character(0)
  )
  names(x) <- trimws(names(x))
  if (
    ncol(x) != 5L ||
      !identical(names(x)[1:2], c("ID", "Date")) ||
      !startsWith(names(x)[3], "Parameter/") ||
      !startsWith(names(x)[4], "Value/") ||
      !startsWith(names(x)[5], "Symbol/") ||
      nrow(x) == 0L ||
      any(x[[1]] != station) ||
      !all(startsWith(x[[3]], "discharge/"))
  ) {
    stop("Unexpected WSC data response for ", station)
  }
  dates <- as.Date(x[[2]], format = "%Y-%m-%d")
  val <- suppressWarnings(as.numeric(x[[4]]))
  if (
    anyNA(dates) ||
      any(x[[2]] != format(dates, "%Y-%m-%d")) ||
      anyDuplicated(dates) ||
      any(!is.finite(val)) ||
      any(val < 0)
  ) {
    stop("Invalid date or daily mean discharge for ", station)
  }
  data.frame(
    Date = x[[2]],
    Flow = val,
    Status = "Approved",
    Flag = x[[5]],
    Grade = "",
    Qualifiers = "",
    Qualifier = "",
    SourceApproval = "",
    Source = "Historical",
    stringsAsFactors = FALSE
  )[order(dates), ]
}

september_minima <- function(daily) {
  q <- as.numeric(daily$Flow)
  if (anyDuplicated(daily$Date) || any(is.finite(q) & q < 0)) {
    stop("Invalid daily flow record.")
  }
  use <- substr(daily$Date, 6, 7) == "09" & is.finite(q)
  if ("Status" %in% names(daily)) {
    use <- use & daily$Status %in% "Approved"
  }
  v <- stats::setNames(q[use], daily$Date[use])
  v <- v[order(names(v))]
  vapply(
    split(v, substr(names(v), 1, 4)),
    function(x) {
      if (!identical(substr(names(x), 9, 10), sprintf("%02d", 1:30))) {
        return(NA_real_)
      }
      september_low_flow(x)
    },
    numeric(1)
  )
}

read_pcic_flow <- function(file, row) {
  header <- readLines(file, n = 7L, warn = FALSE)
  expected_header <- c(
    "Attribute, Value",
    "Variable, streamflow",
    paste("Outlet,", row$Reach),
    paste("Scenario,", row$CatalogScenario),
    paste("Model,", row$Model),
    "",
    "Time, streamflow (m**3 s**-1)"
  )
  if (!identical(trimws(header), expected_header)) {
    stop("Wrong reach, scenario, model, variable or units in CSV preamble.")
  }
  values <- utils::read.csv(
    file,
    skip = 7L,
    header = FALSE,
    col.names = c("datetime", "Flow"),
    colClasses = c("character", "character"),
    strip.white = TRUE
  )
  dates <- seq.Date(as.Date(row$Start), as.Date(row$End), by = "day")
  if (nrow(values) != row$Days || !identical(values$datetime, paste(dates, "00:00:00"))) {
    stop("Daily timestamps do not match the complete catalog interval.")
  }
  # Validate numerically, then write PCIC's original decimals without rounding.
  q <- suppressWarnings(as.numeric(values$Flow))
  if (any(!is.finite(q)) || any(q < 0)) {
    stop("Invalid or missing daily streamflow.")
  }
  data.frame(
    Model = row$Model,
    Scenario = row$Scenario,
    Series = row$Series,
    Date = as.character(dates),
    Flow = values$Flow,
    stringsAsFactors = FALSE
  )
}

read_pcic_catalogue <- function(path, reach) {
  catalog <- jsonlite::fromJSON(path)
  x <- catalog$timeseries
  if (
    !identical(as.character(catalog$id), reach) ||
      !is.data.frame(x) ||
      !all(
        c("variable", "model", "scenario", "start_time", "end_time", "num_times", "id", "data_uri") %in%
          names(x)
      )
  ) {
    stop("Unexpected PCIC reach catalogue.")
  }
  x <- x[x$variable == "streamflow" & x$model == "PNWNAmet" & x$scenario == "historical", , drop = FALSE]
  if (nrow(x) != 1L) {
    stop("Expected one PNWNAmet historical streamflow series.")
  }
  uri <- paste0("/outlets/", reach, "/timeseries/", x$id, "/data")
  day_count <- as.integer(as.Date(x$end_time) - as.Date(x$start_time)) + 1L
  if (
    !identical(as.character(x$data_uri), uri) || !grepl("^[0-9]+$", x$id) || x$num_times != day_count
  ) {
    stop("Invalid PCIC reference time-series metadata.")
  }
  data.frame(
    Reach = reach,
    Model = x$model,
    CatalogScenario = x$scenario,
    Scenario = x$scenario,
    Series = "PNWNAmet_historical",
    ID = x$id,
    Start = x$start_time,
    End = x$end_time,
    Days = day_count,
    URL = paste0("https://services.pacificclimate.org/hydromosaic", uri, "?format=csv")
  )
}

# Prefer the downloaded record and use the local cache as a fallback.
historical_flow_inputs <- function(run_dir, cache_dir) {
  roots <- run_dir
  reach <- "5025197"
  files_used <- list()
  choose_source <- function(paths, default) {
    candidates <- c(paths, file.path(cache_dir, default))
    available <- candidates[file.exists(candidates)]
    if (!length(available)) {
      stop("Missing ", default, ". Run get_data.R first.", call. = FALSE)
    }
    available[1L]
  }

  flow_raw <- file.path(
    unique(c(file.path(roots, "Goat_CMIP6_Inputs", "Flow"), file.path(roots, "Flow"), roots)),
    "raw",
    reach
  )
  catalog_url <- paste0("https://services.pacificclimate.org/hydromosaic/outlets/", reach)
  catalog_file <- choose_source(file.path(flow_raw, "catalog.json"), "PCIC_Goat_catalog.json")
  row <- read_pcic_catalogue(catalog_file, reach)
  raw_name <- paste0(row$Series, "_", row$ID, ".csv")
  pcic_file <- choose_source(file.path(flow_raw, raw_name), raw_name)
  vic <- read_pcic_flow(pcic_file, row)
  ledger <- function(source, id, url, path, first, last, n) {
    data.frame(
      Source = source,
      ID = id,
      SourceURL = url,
      Path = normalizePath(path),
      FirstDate = first,
      LastDate = last,
      Rows = n,
      MD5 = unname(tools::md5sum(path)),
      stringsAsFactors = FALSE
    )
  }
  files_used[[1]] <- ledger(
    "PCIC channel-scale reach catalogue",
    reach,
    catalog_url,
    catalog_file,
    row$Start,
    row$End,
    NA_integer_
  )
  files_used[[2]] <- ledger(
    "PCIC observation-weather-driven VIC-GL–Raven",
    as.character(row$ID),
    row$URL,
    pcic_file,
    min(vic$Date),
    max(vic$Date),
    nrow(vic)
  )
  series <- list(VIC = september_minima(vic))
  stations <- c(Goat = "08NH004", Arrow = "08NH084")
  for (site in names(stations)) {
    id <- unname(stations[site])
    raw_name <- paste0(id, "_WSC_historical_daily.csv")
    obs_dirs <- unique(c(file.path(roots, "Fresh_Observations"), roots))
    previous <- c(
      file.path(obs_dirs, "WSC_raw", raw_name),
      file.path(obs_dirs, paste0("daily_", id, ".csv"))
    )
    path <- choose_source(previous, raw_name)
    url <- paste0(
      "https://wateroffice.ec.gc.ca/services/daily_data/csv/inline?stations%5B%5D=",
      id,
      "&parameters%5B%5D=flow&start_date=1900-01-01&end_date=",
      row$End
    )
    # The local download can extend beyond the comparison period.
    for (m in file.path(obs_dirs, "WSC_download_manifest.csv")) {
      if (!file.exists(m) || !path %in% previous) {
        next
      }
      archive <- utils::read.csv(m, stringsAsFactors = FALSE)
      historical <- if ("Source" %in% names(archive)) {
        archive$Source == "historical"
      } else {
        rep(TRUE, nrow(archive))
      }
      hit <- which(archive$Station == id & historical)
      if (length(hit) == 1L) {
        url <- archive$SourceURL[hit]
        break
      }
    }
    if (identical(basename(path), paste0("daily_", id, ".csv"))) {
      d <- utils::read.csv(path, stringsAsFactors = FALSE)
      if (!all(c("Date", "Flow", "Status", "Source") %in% names(d))) {
        stop("Unexpected normalized WSC file.")
      }
      d <- d[d$Source == "Historical" & d$Status == "Approved", ]
    } else {
      d <- wsc_read_historical(path, id)
    }
    files_used[[length(files_used) + 1L]] <- ledger(
      paste("WSC", site, "daily discharge"),
      id,
      url,
      path,
      min(d$Date),
      max(d$Date),
      nrow(d)
    )
    series[[site]] <- september_minima(d[d$Date <= row$End, , drop = FALSE])
  }
  first <- min(as.integer(unlist(lapply(series, names), use.names = FALSE)))
  years <- seq.int(first, as.integer(substr(row$End, 1, 4)))
  annual <- data.frame(Year = years)
  for (site in c("Goat", "Arrow", "VIC")) {
    annual[[site]] <- unname(series[[site]][as.character(years)])
  }
  list(annual = annual, manifest = do.call(rbind, files_used))
}

obs_three_rolling_data <- function(run_dir) {
  obs <- file.path(run_dir, "Fresh_Observations")
  flow <- utils::read.csv(file.path(obs, "daily_08NH004.csv"), stringsAsFactors = FALSE)
  rain <- utils::read.csv(file.path(obs, "Creston", "daily", "1142160.csv.gz"), stringsAsFactors = FALSE)
  stopifnot(
    !anyDuplicated(flow$Date),
    !anyDuplicated(rain$Date),
    all(as.character(rain$ClimateID) == "1142160")
  )

  flow <- flow[substr(flow$Date, 6L, 7L) == "09" & flow$Status %in% "Approved", ]
  flow <- flow[order(flow$Date), ]
  minimum <- function(d) {
    if (
      !identical(substr(d$Date, 9L, 10L), sprintf("%02d", 1:30)) ||
        any(!is.finite(d$Flow))
    ) {
      return(NA_real_)
    }
    september_low_flow(d$Flow)
  }
  goat <- vapply(split(flow, substr(flow$Date, 1L, 4L)), minimum, numeric(1))
  rain <- rain[substr(rain$Date, 6L, 7L) %in% c("08", "09"), ]
  required_days <- c(sprintf("08-%02d", 1:31), sprintf("09-%02d", 1:30))
  rain <- rain[order(rain$Date), ]
  total <- function(d) {
    if (
      !identical(substr(d$Date, 6L, 10L), required_days) ||
        any(!is.finite(d$Precip_mm))
    ) {
      return(NA_real_)
    }
    sum(d$Precip_mm)
  }
  creston <- vapply(split(rain, substr(rain$Date, 1L, 4L)), total, numeric(1))
  years <- sort(as.integer(intersect(names(goat)[is.finite(goat)], names(creston)[is.finite(creston)])))
  n <- window_length()
  if (length(years) < n) {
    stop("Fewer than ", n, " paired seasons are available.")
  }
  ratios <- function(x) unname(sample_lmoments(x)$tau)
  windows <- lapply(seq_len(length(years) - n + 1L), function(i) {
    y <- years[i:(i + n - 1L)]
    q <- ratios(goat[as.character(y)])
    p <- ratios(creston[as.character(y)])
    data.frame(
      StartYear = y[1],
      EndYear = y[n],
      WindowN = n,
      Years = paste(y, collapse = " "),
      Goat_LCV = q[1],
      Goat_Lskewness = q[2],
      Goat_Lkurtosis = q[3],
      Creston_LCV = p[1],
      Creston_Lskewness = p[2],
      Creston_Lkurtosis = p[3],
      Goat_ValidLMRatios = !nzchar(lm_ratio_issue(q)),
      Goat_LMRatioIssue = lm_ratio_issue(q),
      Creston_ValidLMRatios = !nzchar(lm_ratio_issue(p)),
      Creston_LMRatioIssue = lm_ratio_issue(p)
    )
  })
  do.call(rbind, windows)
}

future_inputs <- function(input_dir) {
  archive <- file.path(input_dir, "Goat_CMIP6_Inputs")
  index <- utils::read.csv(file.path(archive, "matched_runs.csv"), stringsAsFactors = FALSE)
  ids <- index$Series
  stopifnot(
    nrow(index) == 18L,
    !anyDuplicated(ids),
    all(table(index$Scenario) == 9L),
    all(index$FlowReach == 5025197),
    all(index$ClimateRealization == index$FlowRealization),
    all(index$HistoricalThroughYear == 2014),
    all(index$ScenarioFromYear == 2015),
    length(unique(index$FlowFile)) == 1L
  )
  cols <- function(path, keep) {
    hdr <- names(utils::read.csv(path, nrows = 0L))
    if (!all(names(keep) %in% hdr)) {
      stop("Missing required fields in ", path)
    }
    classes <- setNames(rep("NULL", length(hdr)), hdr)
    classes[names(keep)] <- keep
    utils::read.csv(path, colClasses = classes, stringsAsFactors = FALSE)
  }
  daily <- cols(
    file.path(archive, index$FlowFile[1]),
    c(Date = "character", Series = "character", Flow = "numeric")
  )
  daily <- daily[substr(daily$Date, 6L, 7L) == "09", ]
  flow <- split(daily, daily$Series)
  rm(daily)
  if (!setequal(names(flow), ids)) {
    stop("Routed series mismatch.")
  }
  years <- 1950:2100
  date_grid <- function(years, md) as.vector(t(outer(years, md, paste, sep = "-")))
  sept <- date_grid(years, sprintf("09-%02d", 1:30))

  parts <- vector("list", length(ids))
  for (i in seq_along(ids)) {
    m <- flow[[ids[i]]]
    if (anyDuplicated(m$Date) || !setequal(m$Date, sept)) {
      stop("Incomplete routed September in ", ids[i])
    }
    v <- m$Flow[match(sept, m$Date)]
    if (any(!is.finite(v)) || any(v <= 0)) {
      stop("Nonpositive/nonfinite routed daily flow in ", ids[i])
    }
    august_days <- if (index$ClimateCalendar[i] == "360_day") 30L else 31L
    should <- date_grid(years, c(sprintf("08-%02d", seq_len(august_days)), sprintf("09-%02d", 1:30)))
    rain <- cols(file.path(archive, index$ClimateFile[i]), c(Date = "character", Precip_mm = "numeric"))
    rain <- rain[substr(rain$Date, 6L, 7L) %in% c("08", "09"), ]
    if (anyDuplicated(rain$Date) || !setequal(rain$Date, should)) {
      stop("Incomplete model-calendar Aug–Sep in ", ids[i])
    }
    mm <- rain$Precip_mm[match(should, rain$Date)]
    stopifnot(all(is.finite(mm)), all(mm >= 0))
    parts[[i]] <- data.frame(
      Series = ids[i],
      Model = index$Model[i],
      Scenario = index$Scenario[i],
      Realization = index$FlowRealization[i],
      Year = years,
      RawVIC = september_low_flows(v),
      AugSep_mm = rowSums(matrix(mm, nrow = length(years), byrow = TRUE))
    )
  }
  obs_file <- file.path(input_dir, "Fresh_Observations", "daily_08NH004.csv")
  obs <- cols(obs_file, c(Date = "character", Flow = "numeric", Status = "character"))
  stopifnot(!anyDuplicated(obs$Date))
  obs <- obs[obs$Status == "Approved", ]
  gauge <- september_low_flows(obs$Flow[match(sept, obs$Date)])
  common <- years[is.finite(gauge) & years <= 2014L]
  train <- head(common, length(common) %/% 2L)
  stopifnot(length(train) >= 5L, length(common) > length(train), all(gauge[match(train, years)] > 0))

  f <- transfer_state$fits[["5"]]
  list(
    annual = do.call(rbind, parts),
    index = index,
    gauge = data.frame(Year = years, Goat = gauge),
    common = common,
    train = train,
    shape = data.frame(
      Year = f$train_years,
      Goat = f$annual$Goat[f$train_indices],
      P = f$annual$P_08_09[f$train_indices],
      Period = "Early"
    ),
    coef = as.numeric(f$beta),
    shape_Goat_issue = lm_ratio_issue(f$point$q_train),
    shape_Precip_issue = lm_ratio_issue(f$point$p_train),
    tau_Q_reference = as.numeric(f$point$q_train),
    tau_P_reference = as.numeric(f$point$p_train)
  )
}

read_pnwnamet <- function(input_root, out, fetch = NULL) {
  cache <- file.path(input_root, "Historical_Flow_Inputs", "PNWNAmet_precip")
  dir.create(cache, recursive = TRUE, showWarnings = FALSE)
  base <- "https://services.pacificclimate.org/data/gridded_observations/PNWNAmet_pr.nc"
  get_file <- function(url, path, check) {
    if (file.exists(path) && isTRUE(tryCatch(check(path), error = function(e) FALSE))) {
      return(path)
    }
    if (is.null(fetch)) {
      stop("Missing or invalid PNWNAmet file ", path, ". Run Rscript get_data.R first.")
    }
    fetch(url, path, check)
  }
  coordinate_url <- paste0(base, ".ascii?lat,lon")
  axes_path <- get_file(coordinate_url, file.path(cache, "axes.txt"), function(p) {
    x <- readLines(p, warn = FALSE)
    length(x) == 4L && identical(trimws(x[c(1L, 3L)]), c("lat", "lon"))
  })
  axes <- readLines(axes_path, warn = FALSE)
  numbers <- function(s) scan(text = gsub("\\[|\\]", "", s), sep = ",", quiet = TRUE)
  lat <- numbers(axes[2])
  lon <- numbers(axes[4])
  target <- utils::read.csv(file.path(input_root, "Goat_CMIP6_Inputs", "matched_runs.csv"))[1, ]
  y <- which.min(abs(lat - target$ClimateStationLatitude))
  x <- which.min(abs(lon - target$ClimateStationLongitude))
  stopifnot(length(lat) == 512L, length(lon) == 1088L, all(diff(lat) < 0), all(diff(lon) > 0))
  days <- seq(as.Date("1945-01-01"), as.Date("2012-12-31"), by = "day")
  cell <- sprintf("pr[0:1:%d][%d][%d]", length(days) - 1L, y - 1L, x - 1L)
  query <- paste0(base, ".nc?", gsub("]", "%5D", gsub("[", "%5B", cell, fixed = TRUE), fixed = TRUE))
  read_daily <- function(p) {
    nc <- ncdf4::nc_open(p)
    on.exit(ncdf4::nc_close(nc))
    d <- ncdf4::ncvar_get(nc, "pr")
    when <- ncdf4::ncvar_get(nc, "time")
    stopifnot(
      identical(nc$var$pr$units, "mm/day"),
      startsWith(nc$dim$time$units, "days since 1945-01-01"),
      length(d) == length(days),
      all(when == seq_along(days) - 1L),
      all(is.finite(d)),
      all(d >= 0),
      abs(ncdf4::ncvar_get(nc, "lat") - lat[y]) < 1e-8,
      abs(ncdf4::ncvar_get(nc, "lon") - lon[x]) < 1e-8
    )
    data.frame(Date = days, Precip_mm = as.numeric(d))
  }
  file <- get_file(
    query,
    file.path(cache, sprintf("PNWNAmet_pr_y%d_x%d.nc", y - 1L, x - 1L)),
    function(p) {
      read_daily(p)
      TRUE
    }
  )
  d <- read_daily(file)
  chosen <- format(d$Date, "%m") %in% c("08", "09")
  by_year <- split(d$Precip_mm[chosen], format(d$Date[chosen], "%Y"))
  stopifnot(length(by_year) == 68L, all(lengths(by_year) == 61L))
  annual <- data.frame(
    Year = as.integer(names(by_year)),
    Value = unname(vapply(by_year, sum, numeric(1)))
  )
  utils::write.csv(annual, file.path(out, "PNWNAmet_AugSep.csv"), row.names = FALSE)
  utils::write.csv(
    data.frame(
      Product = "PCIC PNWNAmet",
      Variable = "Daily total precipitation",
      Units = "mm/day",
      Station = target$ClimateTargetID,
      StationLatitude = target$ClimateStationLatitude,
      StationLongitude = target$ClimateStationLongitude,
      GridLatitude = lat[y],
      GridLongitude = lon[x],
      ZeroBasedLatitudeIndex = y - 1L,
      ZeroBasedLongitudeIndex = x - 1L,
      First = as.character(days[1]),
      Last = as.character(tail(days, 1)),
      Days = length(days),
      SourceURL = query,
      MD5 = unname(tools::md5sum(file))
    ),
    file.path(out, "PNWNAmet_precipitation_source.csv"),
    row.names = FALSE
  )
  annual
}

locate_study_inputs <- function(input_dir = NULL) {
  root <- if (is.null(input_dir)) {
    file.path(script_directory(), "study_inputs")
  } else {
    path.expand(input_dir)
  }
  if (dir.exists(file.path(root, "study_inputs"))) {
    root <- file.path(root, "study_inputs")
  }
  if (!dir.exists(root)) {
    stop("Missing study inputs: ", root, "\nRun Rscript get_data.R first.", call. = FALSE)
  }
  root <- normalizePath(root, mustWork = TRUE)
  required <- c(
    "Fresh_Observations/Creston/daily/1142160.csv.gz",
    "Fresh_Observations/daily_08NH004.csv",
    "Fresh_Observations/daily_08NH084.csv",
    "Fresh_Observations/daily_08NH115.csv",
    "Goat_CMIP6_Inputs/matched_runs.csv",
    "Goat_CMIP6_Inputs/Flow/streamflow_reference.csv.gz",
    "Goat_CMIP6_Inputs/Flow/streamflow_scenarios.csv.gz",
    "Historical_Flow_Inputs/PNWNAmet_precip/axes.txt",
    "Hydrofabric/CLRH_08NH004.zip"
  )
  missing <- required[!file.exists(file.path(root, required))]
  if (length(missing)) {
    stop(
      "Incomplete cached study inputs:\n  ",
      paste(missing, collapse = "\n  "),
      "\nRun Rscript get_data.R to fetch the missing sources.",
      call. = FALSE
    )
  }
  index <- utils::read.csv(
    file.path(root, "Goat_CMIP6_Inputs", "matched_runs.csv"),
    stringsAsFactors = FALSE
  )
  if (
    nrow(index) != 18L ||
      !all(c("ClimateFile", "FlowFile", "Series", "Model", "Scenario") %in% names(index)) ||
      anyDuplicated(index$Series)
  ) {
    stop("Invalid GCM manifest; rerun get_data.R.")
  }
  more <- file.path("Goat_CMIP6_Inputs", unique(c(index$ClimateFile, index$FlowFile)))
  absent <- more[!file.exists(file.path(root, more))]
  if (length(absent)) {
    stop(
      "Incomplete model cache:\n  ",
      paste(absent, collapse = "\n  "),
      "\nRun Rscript get_data.R.",
      call. = FALSE
    )
  }
  weather <- list.files(
    file.path(root, "Historical_Flow_Inputs", "PNWNAmet_precip"),
    pattern = "^PNWNAmet_pr_y[0-9]+_x[0-9]+[.]nc$",
    full.names = TRUE
  )
  if (!length(weather)) {
    stop("Missing cached PNWNAmet precipitation NetCDF. Run get_data.R.")
  }
  message("Using cached manuscript inputs (no downloading): ", root)
  root
}

read_station_years <- function(root) {
  f <- file.path(root, "Fresh_Observations", "Creston", "daily", "1142160.csv.gz")
  daily <- utils::read.csv(f, stringsAsFactors = FALSE)
  stopifnot(!anyDuplicated(daily$Date), all(daily$ClimateID == "1142160"))
  daily <- daily[substr(daily$Date, 6, 7) %in% c("08", "09"), ]
  annual <- lapply(split(daily, substr(daily$Date, 1, 4)), function(a) {
    y <- as.integer(substr(a$Date[1], 1, 4))
    dates <- seq(as.Date(paste0(y, "-08-01")), by = "day", length.out = 61)
    x <- a$Precip_mm[match(as.character(dates), a$Date)]
    data.frame(
      Year = y,
      Predictor = "P_08_09",
      Unit = "mm",
      Series = "Creston",
      Value = sum(x),
      CommonComplete = all(is.finite(x))
    )
  })
  do.call(rbind, annual)
}

qdm_l1_windows <- function(dat) {
  ref <- dat$gauge$Goat[match(dat$train, dat$gauge$Year)]
  per_model <- function(m) {
    m <- m[order(m$Year), ]
    fit <- m$RawVIC[match(dat$train, m$Year)]
    stopifnot(all(fit > 0), all(ref > 0), all(diff(m$Year) == 1L))
    point <- function(j) {
      i <- (j - (window_length() - 1L)):j
      mean_flow <- mean(qdm_values(m$RawVIC[i], ref, fit))
      data.frame(
        Series = m$Series[j],
        Model = m$Model[j],
        Scenario = m$Scenario[j],
        Realization = m$Realization[j],
        StartYear = m$Year[i[1]],
        EndYear = m$Year[j],
        N = window_length(),
        L1 = mean_flow
      )
    }
    do.call(rbind, lapply(window_length():nrow(m), point))
  }
  ans <- do.call(rbind, lapply(split(dat$annual, dat$annual$Series), per_model))
  rownames(ans) <- NULL
  check_model_roster(ans)
  expected <- table(dat$annual$Series) - window_length() + 1L
  actual <- table(ans$Series)
  stopifnot(
    all(expected > 0L),
    setequal(names(expected), names(actual)),
    nrow(ans) == sum(expected),
    all(ans$EndYear - ans$StartYear == window_length() - 1L),
    all(as.integer(actual[names(expected)]) == as.integer(expected))
  )
  ans
}

read_september_flows <- function(root, id) {
  d <- utils::read.csv(
    file.path(root, "Fresh_Observations", paste0("daily_", id, ".csv")),
    stringsAsFactors = FALSE
  )
  stopifnot(!anyDuplicated(d$Date))
  good <- d$Status == "Approved" & substr(d$Date, 6, 7) == "09" & is.finite(d$Flow)
  if ("Source" %in% names(d)) {
    good <- good & d$Source == "Historical"
  }
  d <- d[which(good), ]
  d <- d[order(d$Date), ]
  annual <- lapply(split(d, substr(d$Date, 1, 4)), function(z) {
    if (!identical(substr(z$Date, 9, 10), sprintf("%02d", 1:30)) || any(z$Flow < 0)) {
      return(NULL)
    }
    m <- vapply(c(1L, 5L, 7L), function(days) september_low_flow(z$Flow, days), numeric(1))
    data.frame(Year = as.integer(substr(z$Date[1], 1, 4)), Min1 = m[1], Min5 = m[2], Min7 = m[3])
  })
  a <- do.call(rbind, annual)
  a[order(a$Year), , drop = FALSE]
}

observed_paired_seasons <- function(run_dir) {
  root <- file.path(run_dir, "Fresh_Observations")
  station <- utils::read.csv(
    file.path(root, "Creston", "daily", "1142160.csv.gz"),
    colClasses = c(Date = "character"),
    stringsAsFactors = FALSE
  )
  flow <- utils::read.csv(
    file.path(root, "daily_08NH004.csv"),
    colClasses = c(Date = "character"),
    stringsAsFactors = FALSE
  )
  stopifnot(all(station$ClimateID == "1142160"), !anyDuplicated(station$Date), !anyDuplicated(flow$Date))
  flow <- flow[flow$Status %in% "Approved" & substr(flow$Date, 6L, 7L) == "09", c("Date", "Flow")]
  station <- station[substr(station$Date, 6L, 7L) %in% c("08", "09"), c("Date", "Precip_mm")]
  years <- sort(as.integer(intersect(substr(flow$Date, 1L, 4L), substr(station$Date, 1L, 4L))))
  precip <- setNames(station$Precip_mm, station$Date)
  discharge <- setNames(flow$Flow, flow$Date)
  sept <- sprintf("09-%02d", seq_len(30L))
  aug_sept <- c(sprintf("08-%02d", seq_len(31L)), sept)
  out <- lapply(years, function(year) {
    q <- unname(discharge[paste(year, sept, sep = "-")])
    p <- unname(precip[paste(year, aug_sept, sep = "-")])
    if (any(!is.finite(q)) || any(!is.finite(p))) {
      return(NULL)
    }
    stopifnot(all(q >= 0), all(p >= 0))
    low <- september_low_flow(q)
    data.frame(Year = year, Goat = low, P_08_09 = sum(p))
  })
  annual <- do.call(rbind, out)
  stopifnot(nrow(annual) >= 10L, !anyDuplicated(annual$Year), !is.unsorted(annual$Year))
  annual
}

observed_annual_minima <- function(root) {
  a <- read_september_flows(root, "08NH004")
  stopifnot(nrow(a) >= window_length(), all(diff(a$Year) > 0L), all(is.finite(a$Min5)), all(a$Min5 >= 0))
  data.frame(Year = a$Year, SepMin5_m3s = a$Min5)
}

# Assemble matched annual records for all archived runs ----

prepare_inputs <- function(
  root,
  data_dir,
  exclusion_dir = file.path(dirname(data_dir), "Model_exclusion")
) {
  dir.create(exclusion_dir, recursive = TRUE, showWarnings = FALSE)
  pieces <- c("Observed", "Ellipsoids", "Future", "SourceAnalysis/Rolling")
  for (p in pieces) {
    dir.create(file.path(data_dir, p), recursive = TRUE, showWarnings = FALSE)
  }
  write <- function(d, p) utils::write.csv(d, file.path(data_dir, p), row.names = FALSE, na = "")
  observed <- obs_three_rolling_data(root)
  write(observed, "Observed/Observed_calibration_window_rolling_ratios.csv")
  station <- read_station_years(root)
  conn <- gzfile(
    file.path(data_dir, "SourceAnalysis/Rolling/Direct_climate_seasonal_values.csv.gz"),
    "wt"
  )
  tryCatch(utils::write.csv(station, conn, row.names = FALSE, na = ""), finally = close(conn))
  weather_p <- read_pnwnamet(root, file.path(data_dir, "Ellipsoids"))
  hyd <- historical_flow_inputs(root, cache_dir = file.path(root, "Historical_Flow_Inputs"))
  write(hyd$annual, "Observed/Annual_observed_and_weather_driven_minima.csv")
  write(hyd$manifest, "Observed/Observed_and_weather_sources.csv")
  archive <- file.path(root, "Goat_CMIP6_Inputs")
  p <- read_climate_series(root, archive)$annual
  q <- read_routed_flows(archive, hyd$annual)$annual
  fits <- ratio3d_data(p, q, hyd$annual[c("Year", "VIC")])
  names6 <- c("Year", "Value", "Series", "Model", "Scenario", "Realization")
  weather <- function(y, v) {
    data.frame(
      Year = y,
      Value = v,
      Series = "PNWNAmet",
      Model = "PNWNAmet",
      Scenario = "weather",
      Realization = ""
    )
  }
  wetp <- rbind(p[p$Series == "Observed", names6], weather(weather_p$Year, weather_p$Value))
  wetq <- rbind(
    q[q$Series == "Observed", names6],
    weather(hyd$annual$Year[is.finite(hyd$annual$VIC)], stats::na.omit(hyd$annual$VIC))
  )
  scores <- fits$scores
  scores$Period[scores$Comparison == "Held_out_Goat"] <- "Late"
  for (period in c("Early", "Late")) {
    chosen <- fits$years$Year[fits$years$Period == period]
    w <- regions_from_annual_data(wetp, chosen)$scores
    w <- w[w$Series == "PNWNAmet", ]
    w$Comparison <- "Climate_common"
    w$Column <- w$Period <- period
    scores <- rbind(scores, w[names(scores)])
  }
  weather_fit <- cross_period_transfer(wetp, wetq)
  stopifnot(isTRUE(all.equal(weather_fit$coefficients, fits$transfer$coefficients, tolerance = 1e-12)))
  transfer <- weather_fit$scores
  transfer <- transfer[transfer$Model == "PNWNAmet" & transfer$Method == "GCM precipitation transfer", ]
  stopifnot(nrow(transfer) == 1L)
  transfer$Method <- "PNWNAmet precipitation transfer"
  held <- rbind(fits$transfer$scores, transfer)
  scores <- lm_ratio_audit(scores, c("LCV", "Lskew", "Lkurt"))
  utils::write.csv(
    scores,
    file.path(exclusion_dir, "All_models_historical_ratio_scores.csv"),
    row.names = FALSE,
    na = ""
  )
  utils::write.csv(
    held,
    file.path(exclusion_dir, "All_models_historical_transfer_scores.csv"),
    row.names = FALSE,
    na = ""
  )
  write(scores, "Ellipsoids/Ellipsoid_centres_covariances_and_scores.csv")
  write(held, "Ellipsoids/Held_out_transfer_scores.csv")
  if (any(!held$Admissible)) {
    warning(
      "Historical transfer diagnostics include ",
      sum(!held$Admissible),
      " ratio triplets outside the requested bounds; see Held_out_transfer_scores.csv.",
      call. = FALSE
    )
  }
  write(fits$years, "Ellipsoids/Common_seasons.csv")
  write(fits$transfer$coefficients, "Ellipsoids/Early_transfer_coefficients.csv")
  write(full3d_theory_surfaces(), "Ellipsoids/Population_3D_family_surfaces.csv")
  message("Computing annual minima, model-calendar precipitation totals and rolling corrected flows.")
  annual <- future_inputs(root)
  check_model_roster(annual$annual, ARCHIVE_MODELS)
  annual$archive_annual <- annual$annual
  annual$archive_index <- annual$index
  utils::write.csv(
    annual$archive_index,
    file.path(exclusion_dir, "Original_nine_model_manifest.csv"),
    row.names = FALSE
  )
  utils::write.csv(
    annual$archive_annual,
    file.path(exclusion_dir, "All_models_annual_source_values.csv"),
    row.names = FALSE,
    na = ""
  )

  check_model_roster(annual$annual, ARCHIVE_MODELS)
  check_model_roster(annual$index, ARCHIVE_MODELS)
  write(annual$index, "Future/Matched_model_runs.csv")
  write(annual$annual, "Future/Future_annual_source_values.csv")
  write(
    data.frame(
      Ratio = RATIO_NAMES,
      Multiplier = annual$coef,
      TrainingYears = paste(annual$shape$Year, collapse = " "),
      SelectionYears = paste(transfer_state$fits[["5"]]$test_years, collapse = " "),
      Transfer = "Calibrated precipitation transfer",
      IndependentValidation = FALSE,
      FitGoatLMRatioIssue = annual$shape_Goat_issue,
      FitPrecipLMRatioIssue = annual$shape_Precip_issue
    ),
    "Future/Future_precip_shape_coefficients.csv"
  )
  write(
    data.frame(
      Year = annual$common,
      Period = ifelse(annual$common %in% annual$train, "Fit", "Held out")
    ),
    "Future/QDM_training_years.csv"
  )
  write(qdm_l1_windows(annual), "Future/QDM_L1_windows.csv")
  invisible(annual)
}

# Quantile delta mapping and historical mean flow ----

# Correction is applied to annual low flows, separately for each model and window.
check_qdm_package <- function() {
  if (!requireNamespace("MBC", quietly = TRUE)) {
    stop("QDM requires the MBC package. Run install.packages('MBC') in R.", call. = FALSE)
  }
  if (
    !all(
      c(
        "o.c",
        "m.c",
        "m.p",
        "ratio",
        "pp.type",
        "n.tau",
        "trace",
        "trace.calc",
        "ratio.max",
        "ratio.max.trace"
      ) %in%
        names(formals(MBC::QDM))
    )
  ) {
    stop("Update MBC with install.packages('MBC') before running QDM.", call. = FALSE)
  }
  invisible(TRUE)
}

qdm_method_note <- function() {
  paste0(
    "MBC::QDM (MBC ",
    utils::packageDescription("MBC")$Version,
    ") adjusts September minima in m^3/s. We use ratio=TRUE, pp.type=7, ",
    "n.tau=NULL (target length), trace=0.05, trace.calc=0.025, ratio.max=2 and ",
    "ratio.max.trace=0.5. Remaining arguments retain package defaults. ",
    "Each bootstrap row is corrected separately. The package handles ties. ",
    "The adjusted target sample is mhat.p. The projection reference is corrected ",
    "by passing the model reference as the target in a separate call."
  )
}

qdm_values <- function(target, observed_reference, model_reference, return_details = FALSE) {
  if (
    !is.numeric(target) ||
      !is.numeric(observed_reference) ||
      !is.numeric(model_reference) ||
      length(target) < 2L ||
      !length(observed_reference) ||
      !length(model_reference) ||
      any(!is.finite(c(target, observed_reference, model_reference))) ||
      any(model_reference <= 0) ||
      any(observed_reference < 0) ||
      any(target < 0)
  ) {
    stop(
      "MBC QDM needs finite nonnegative discharges, a positive model reference and at least two target seasons."
    )
  }
  adjusted <- MBC::QDM(
    o.c = as.numeric(observed_reference),
    m.c = as.numeric(model_reference),
    m.p = as.numeric(target),
    ratio = TRUE,
    pp.type = 7L,
    n.tau = NULL,
    trace = 0.05,
    trace.calc = 0.025,
    ratio.max = 2,
    ratio.max.trace = 0.5
  )$mhat.p
  if (length(adjusted) != length(target) || any(!is.finite(adjusted))) {
    stop("MBC::QDM returned an incomplete or nonfinite target sample.")
  }
  adjusted <- as.numeric(adjusted)
  if (!return_details) {
    return(adjusted)
  }
  # Arrow Creek tables also show the interpolation grid. Leave it blank
  # for censored or constant samples because MBC can randomize those values.
  p <- oq <- mq <- rep(NA_real_, length(target))
  samples <- list(target, observed_reference, model_reference)
  if (all(vapply(samples, function(x) min(x) >= 0.025 && length(unique(x)) > 1L, logical(1)))) {
    grid <- seq(0, 1, length.out = length(target))
    grid_values <- function(x) stats::quantile(x, grid, type = 7L, names = FALSE)
    p <- stats::approx(grid_values(target), grid, target, rule = 2, ties = "ordered")$y
    at_p <- function(x) stats::approx(grid, grid_values(x), p, rule = 2, ties = "ordered")$y
    oq <- at_p(observed_reference)
    mq <- at_p(model_reference)
  }
  data.frame(
    Raw = as.numeric(target),
    Probability = p,
    ObservedReference = oq,
    ModelReference = mq,
    Corrected = adjusted
  )
}

arrow_qdm_values <- function(raw_target, obs_ref, model_ref) {
  qdm_values(raw_target, obs_ref, model_ref, return_details = TRUE)
}

arrow_qdm_reference <- function(annual) {
  annual <- annual[order(annual$Year), ]
  if (anyDuplicated(annual$Year)) {
    stop("Duplicate Arrow annual years.")
  }
  paired <- which(is.finite(annual$Goat) & is.finite(annual$Arrow))
  if (length(paired) < 8L) {
    stop("Insufficient common seasons for Arrow QDM.")
  }
  fitting <- head(paired, length(paired) %/% 2L)
  heldout <- setdiff(paired, fitting)
  if (max(annual$Year[fitting]) >= min(annual$Year[heldout])) {
    stop("Arrow QDM fitting and holdout samples overlap in time.")
  }
  list(
    years = annual$Year[fitting],
    test_years = annual$Year[heldout],
    goat = annual$Goat[fitting],
    arrow = annual$Arrow[fitting]
  )
}

arrow_qdm_benchmark <- function(annual, years, reference = NULL, last_goat = 1994L) {
  years <- as.integer(years)
  if (!length(years) || anyDuplicated(years) || anyDuplicated(annual$Year)) {
    stop("A benchmark must have unique, nonempty annual keys.")
  }
  if (is.null(reference)) {
    reference <- arrow_qdm_reference(annual)
  }
  d <- annual[match(years, annual$Year), ]
  if (anyNA(d$Year)) {
    stop("Missing Arrow benchmark year.")
  }
  measured <- years <= last_goat
  if (any(!is.finite(d$Goat[measured])) || any(!is.finite(d$Arrow[!measured]))) {
    stop("Missing measured Goat or post-gauge Arrow value in a benchmark window.")
  }
  target <- which(is.finite(d$Arrow))
  corrected <- probability <- rep(NA_real_, length(years))
  if (length(target)) {
    q <- arrow_qdm_values(d$Arrow[target], reference$goat, reference$arrow)
    corrected[target] <- q$Corrected
    probability[target] <- q$Probability
  }
  values <- ifelse(measured, d$Goat, corrected)
  if (any(!is.finite(values))) {
    stop("Non-finite Arrow-QDM benchmark estimate.")
  }
  annual_values <- data.frame(
    Year = years,
    MeasuredGoat = d$Goat,
    RawArrow = d$Arrow,
    QDMTargetProbability = probability,
    ArrowQDM = corrected,
    Benchmark = values,
    BenchmarkSource = ifelse(measured, "Measured Goat", "Arrow QDM")
  )
  list(
    L1 = mean(values),
    values = annual_values,
    target_years = years[target],
    target_n = length(target),
    measured_n = sum(measured),
    arrow_n = sum(!measured)
  )
}

arrow_qdm_build_tables <- function(a, history, target, last_goat = 1994L) {
  a <- a[order(a$Year), ]
  reference <- arrow_qdm_reference(a)
  train <- match(reference$years, a$Year)
  test <- match(reference$test_years, a$Year)

  a$FitRole <- "Outside paired split"
  a$FitRole[train] <- "Fitting"
  a$FitRole[test] <- "Held out"
  a$BenchmarkSource <- "Missing"
  measured <- is.finite(a$Goat) & a$Year <= last_goat
  extension <- which(a$Year > last_goat & is.finite(a$Arrow))
  if (!length(extension)) {
    stop("No approved Arrow September after Goat gauge closure.")
  }
  a$BenchmarkSource[measured] <- "Measured Goat"
  a$BenchmarkSource[extension] <- "Arrow QDM (window-specific)"
  # Arrow Creek corrections depend on the reference and target windows.
  a$Benchmark <- ifelse(measured, a$Goat, NA_real_)
  a$BenchmarkAvailable <- measured | seq_len(nrow(a)) %in% extension
  str_years <- function(x) paste(x, collapse = " ")
  available_years <- a$Year[a$BenchmarkAvailable]
  endpoints <- seq.int(window_length(), length(available_years))
  endpoints <- endpoints[available_years[endpoints] >= last_goat]
  ledgers <- vector("list", length(endpoints))
  windows <- lapply(seq_along(endpoints), function(j) {
    i <- endpoints[j]
    years <- available_years[seq.int(i - (window_length() - 1L), i)]
    z <- arrow_qdm_benchmark(a, years, reference, last_goat)
    ledgers[[j]] <<- cbind(StartYear = years[1L], EndYear = tail(years, 1L), z$values)
    data.frame(
      Series = "Goat extended from Arrow Creek",
      Model = "WSC 08NH084",
      Scenario = "benchmark",
      Segment = "Measured Goat then Arrow QDM",
      StartYear = years[1L],
      EndYear = tail(years, 1L),
      N = length(years),
      Years = str_years(years),
      L1 = z$L1,
      NMeasuredGoat = z$measured_n,
      NArrowPredicted = z$arrow_n,
      MeasuredYears = str_years(years[years <= last_goat]),
      PredictedYears = str_years(years[years > last_goat]),
      ArrowQDMTargetN = z$target_n,
      ArrowQDMTargetYears = str_years(z$target_years),
      QDMFitN = length(reference$years),
      QDMFitYears = str_years(reference$years)
    )
  })
  b <- do.call(rbind, windows)
  stopifnot(
    b$EndYear[1L] == last_goat,
    b$NMeasuredGoat[1L] == window_length(),
    abs(b$L1[1L] - mean(tail(a$Goat[measured], window_length()))) < 1e-10,
    all(b$NMeasuredGoat + b$NArrowPredicted == window_length()),
    identical(as.integer(b$EndYear[-1L]), as.integer(a$Year[extension]))
  )
  years_in_weather <- history$Year[is.finite(history$VIC)]
  periods <- list(
    "Arrow fitting" = train,
    "Arrow holdout" = test,
    "Post-1994 weather overlap" = intersect(extension, which(a$Year %in% years_in_weather)),
    "Post-1994 CMIP6 historical" = extension[a$Year[extension] <= 2014L],
    "Post-1994 CMIP6 scenario" = extension[a$Year[extension] > 2014L],
    "Full Arrow extension" = extension
  )
  period_values <- list()
  describe <- function(period, id) {
    if (!length(id)) {
      return(NULL)
    }
    corrected <- arrow_qdm_values(a$Arrow[id], reference$goat, reference$arrow)
    bm <- arrow_qdm_benchmark(a, a$Year[id], reference, last_goat)
    period_values[[period]] <<- data.frame(
      Period = period,
      Year = a$Year[id],
      RawArrow = a$Arrow[id],
      MeasuredGoat = a$Goat[id],
      corrected,
      Benchmark = bm$values$Benchmark,
      BenchmarkSource = bm$values$BenchmarkSource
    )
    data.frame(
      Period = period,
      First = min(a$Year[id]),
      Last = max(a$Year[id]),
      N = length(id),
      Years = str_years(a$Year[id]),
      ArrowQDML1 = mean(corrected$Corrected),
      RawArrowL1 = mean(a$Arrow[id]),
      MeasuredGoatL1 = if (all(is.finite(a$Goat[id]))) mean(a$Goat[id]) else NA_real_,
      BenchmarkL1 = bm$L1,
      StationaryTrainingGoatL1 = mean(reference$goat)
    )
  }
  period_scores <- do.call(rbind, Map(describe, names(periods), periods))
  calibration <- data.frame(
    Method = "Multiplicative QDM",
    FittingSeasons = length(train),
    FitFrom = min(a$Year[train]),
    FitTo = max(a$Year[train]),
    FittingYears = str_years(a$Year[train]),
    HoldoutSeasons = length(test),
    HoldoutYears = str_years(a$Year[test]),
    TrainingGoatL1 = mean(reference$goat),
    TrainingArrowL1 = mean(reference$arrow),
    Engine = "MBC::QDM",
    MBCVersion = utils::packageDescription("MBC")$Version,
    QuantileType = 7L,
    TargetRanks = "MBC target CDF, n.tau = target sample size",
    GoatGauge = "08NH004",
    ArrowGauge = "08NH084"
  )
  files <- list(
    Arrow_extension_annual = a,
    Arrow_extension_calibration = calibration,
    Arrow_extension_periods = period_scores,
    Arrow_extension_calibration_window_L1 = b,
    Arrow_QDM_rolling_window_values = do.call(rbind, ledgers),
    Arrow_QDM_period_values = do.call(rbind, period_values)
  )
  dir.create(target, recursive = TRUE, showWarnings = FALSE)
  for (nm in names(files)) {
    utils::write.csv(files[[nm]], file.path(target, paste0(nm, ".csv")), row.names = FALSE, na = "")
  }
  writeLines(
    c(
      "Arrow-to-Goat correction: multiplicative QDM followed by a period/window mean.",
      "Calibration uses the chronological first half of all complete matched measured-Goat/Arrow seasons; the later half is held out.",
      qdm_method_note(),
      "There is no subsequent correction of L1 and no global corrected annual Arrow series.",
      "A rolling benchmark keeps measured Goat values through 1994, and uses corrected Arrow estimates for later seasons.",
      "For each selected benchmark window, its QDM target comprises every available Arrow value on that exact window's selected years. The exported target count can be below the window length when earlier Arrow data are missing.",
      "Post-gauge comparisons recompute both Arrow and model QDM on the exact compared period, with their own frozen observed/source calibration samples.",
      "Arrow is a proxy after gauge closure, not an independent measured-Goat validation record."
    ),
    file.path(target, "Arrow_QDM_methods.txt")
  )
  b
}

l1_evaluation_tables <- function(
  data_dir,
  out_dir,
  B = GOAT_RESAMPLES,
  members_all = NULL,
  exclusion_dir = NULL
) {
  read_table <- function(name) utils::read.csv(file.path(data_dir, name), stringsAsFactors = FALSE)
  flow <- read_table("Observed/Annual_observed_and_weather_driven_minima.csv")
  members <- if (is.null(members_all)) {
    read_table("Future/Future_annual_source_values.csv")
  } else {
    members_all
  }
  split <- read_table("Future/QDM_training_years.csv")
  arrow <- read_table("Observed/Arrow_extension_annual.csv")
  traces <- read_table("Goat_flow_calibration_window_traces.csv")
  extension <- read_table("Observed/Arrow_extension_calibration_window_L1.csv")
  fit_years <- split$Year[split$Period == "Fit"]
  target_years <- split$Year[split$Period == "Held out"]
  stopifnot(
    !length(intersect(fit_years, target_years)),
    max(fit_years) < min(target_years),
    !anyDuplicated(split$Year)
  )
  extract <- function(years, values, available) {
    v <- values[match(years, available)]
    if (any(!is.finite(v))) {
      stop("Missing annual minimum in the L1 evaluation.")
    }
    v
  }
  obs_fit <- extract(fit_years, flow$Goat, flow$Year)
  obs <- extract(target_years, flow$Goat, flow$Year)
  qdm_mean <- function(raw, calibration) mean(qdm_values(raw, obs_fit, calibration))
  set_seed <- exists(".Random.seed", .GlobalEnv, inherits = FALSE)
  if (set_seed) {
    prior_seed <- get(".Random.seed", .GlobalEnv)
  }
  old_kind <- RNGkind()
  on.exit(
    {
      do.call(RNGkind, as.list(old_kind))
      if (set_seed) {
        assign(".Random.seed", prior_seed, .GlobalEnv)
      } else if (exists(".Random.seed", .GlobalEnv, inherits = FALSE)) {
        rm(".Random.seed", envir = .GlobalEnv)
      }
    },
    add = TRUE
  )
  set.seed(526104L, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
  n <- length(target_years)
  obs_idx <- matrix(sample.int(n, n * B, replace = TRUE), nrow = n)
  obs_draw <- colMeans(matrix(obs[obs_idx], nrow = n))
  measured <- mean(obs)
  ci <- function(v) as.numeric(stats::quantile(v, c(.025, .975), names = FALSE))
  records <- split(members, members$Series)
  records <- c(
    list(data.frame(
      Series = "PNWNAmet VIC",
      Model = "PNWNAmet",
      Scenario = "weather",
      Year = flow$Year,
      RawVIC = flow$VIC
    )),
    records
  )
  results <- do.call(
    rbind,
    lapply(records, function(d) {
      calibration <- extract(fit_years, d$RawVIC, d$Year)
      v <- extract(target_years, d$RawVIC, d$Year)
      is_weather <- identical(d$Scenario[1L], "weather")
      idx <- if (is_weather) obs_idx else matrix(sample.int(n, n * B, replace = TRUE), nrow = n)
      resampled <- apply(idx, 2, function(i) qdm_mean(v[i], calibration))
      adj <- qdm_mean(v, calibration)
      limits <- ci(resampled)
      diff_limits <- ci(resampled - obs_draw)
      data.frame(
        Series = d$Series[1],
        Model = d$Model[1],
        Scenario = d$Scenario[1],
        TrainingN = length(fit_years),
        TrainingYears = paste(fit_years, collapse = " "),
        TestN = n,
        TestYears = paste(target_years, collapse = " "),
        MeasuredL1 = measured,
        RawL1 = mean(v),
        QDML1 = adj,
        RawBias = mean(v) - measured,
        QDMBias = adj - measured,
        RawBiasPct = 100 * (mean(v) / measured - 1),
        QDMBiasPct = 100 * (adj / measured - 1),
        QDMLower95 = limits[1],
        QDMUpper95 = limits[2],
        BiasLower95 = diff_limits[1],
        BiasUpper95 = diff_limits[2],
        ObservedLower95 = ci(obs_draw)[1],
        ObservedUpper95 = ci(obs_draw)[2],
        BootstrapDraws = B,
        Closer = abs(adj - measured) < abs(mean(v) - measured)
      )
    })
  )
  # Evaluate Arrow QDM and weather QDM on the exact shared held-out years.
  ay <- intersect(arrow$Year[arrow$FitRole == "Held out"], target_years)
  v <- extract(ay, flow$VIC, flow$Year)
  arrow_ref <- arrow_qdm_reference(arrow)
  arrow_target <- extract(ay, arrow$Arrow, arrow$Year)
  a <- arrow_qdm_values(arrow_target, arrow_ref$goat, arrow_ref$arrow)$Corrected
  m <- extract(ay, flow$Goat, flow$Year)
  weather_fit <- extract(fit_years, flow$VIC, flow$Year)
  # Arrow's target seasons are bootstrapped with its own QDM calibration fixed.
  # Retain the shared-period PNWNAmet point estimates for numerical comparison;
  # its plotted bootstrap interval is already calculated in the VIC evaluation.
  arrow_idx <- matrix(sample.int(length(ay), length(ay) * B, replace = TRUE), nrow = length(ay))
  arrow_limits <- ci(apply(arrow_idx, 2L, function(i) {
    mean(qdm_values(arrow_target[i], arrow_ref$goat, arrow_ref$arrow))
  }))
  comparison <- data.frame(
    Years = paste(ay, collapse = " "),
    N = length(ay),
    First = min(ay),
    Last = max(ay),
    MeasuredL1 = mean(m),
    RawArrowL1 = mean(arrow_target),
    ArrowL1 = mean(a),
    RawVICL1 = mean(v),
    QDMVICL1 = qdm_mean(v, weather_fit),
    ArrowQDMLower95 = arrow_limits[1L],
    ArrowQDMUpper95 = arrow_limits[2L],
    BootstrapDraws = B
  )
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  if (!is.null(exclusion_dir)) {
    dir.create(exclusion_dir, recursive = TRUE, showWarnings = FALSE)
    utils::write.csv(
      results,
      file.path(exclusion_dir, "All_models_Historical_heldout_L1.csv"),
      row.names = FALSE
    )
  }
  utils::write.csv(results, file.path(out_dir, "Historical_heldout_L1.csv"), row.names = FALSE)
  changes <- do.call(
    rbind,
    lapply(records, function(d) {
      raw_fit <- extract(fit_years, d$RawVIC, d$Year)
      target <- results[results$Series == d$Series[1], ]
      fitted <- qdm_mean(raw_fit, raw_fit)
      data.frame(
        Series = target$Series,
        Model = target$Model,
        Scenario = target$Scenario,
        MeasuredFitL1 = mean(obs_fit),
        MeasuredHeldoutL1 = measured,
        QDMFitL1 = fitted,
        QDMHeldoutL1 = target$QDML1,
        ObservedChange = measured - mean(obs_fit),
        QDMChange = target$QDML1 - fitted
      )
    })
  )
  utils::write.csv(
    changes,
    file.path(out_dir, "L1_calibration_to_holdout_change.csv"),
    row.names = FALSE
  )
  utils::write.csv(
    comparison,
    file.path(out_dir, "Shared_Arrow_weather_heldout_L1.csv"),
    row.names = FALSE
  )
  l1 <- rbind(
    traces[c("Series", "Model", "Scenario", "StartYear", "EndYear", "Years", "L1")],
    extension[c("Series", "Model", "Scenario", "StartYear", "EndYear", "Years", "L1")]
  )
  utils::write.csv(l1, file.path(out_dir, "Full_record_rolling_L1.csv"), row.names = FALSE)
  invisible(l1)
}

# QDM correction and held-out L1 skill use matched seasons in each design.
arrow_baseline <- function(data_dir, out_dir) {
  rd <- function(path) utils::read.csv(file.path(data_dir, path), stringsAsFactors = FALSE)
  annual <- rd("Observed/Arrow_extension_annual.csv")
  calibration <- rd("Observed/Arrow_extension_calibration.csv")
  vic_scores <- utils::read.csv(
    file.path(out_dir, "Historical_heldout_L1.csv"),
    stringsAsFactors = FALSE
  )
  common <- utils::read.csv(
    file.path(out_dir, "Shared_Arrow_weather_heldout_L1.csv"),
    stringsAsFactors = FALSE
  )
  flow <- rd("Observed/Annual_observed_and_weather_driven_minima.csv")
  reference <- arrow_qdm_reference(annual)
  pairs <- annual[
    annual$Year %in% c(reference$years, reference$test_years),
    c("Year", "FitRole", "Goat", "Arrow")
  ]
  pairs <- pairs[order(pairs$Year), ]
  train <- pairs[pairs$FitRole == "Fitting", ]
  test <- pairs[pairs$FitRole == "Held out", ]
  stopifnot(
    !anyDuplicated(pairs$Year),
    all(is.finite(c(pairs$Goat, pairs$Arrow))),
    max(train$Year) < min(test$Year),
    nrow(calibration) == 1L,
    nrow(common) == 1L,
    identical(as.integer(train$Year), as.integer(reference$years)),
    calibration$Method == "Multiplicative QDM"
  )
  pairs$ArrowQDM <- pairs$QDMTargetProbability <- NA_real_
  for (block in c("Fitting", "Held out")) {
    id <- which(pairs$FitRole == block)
    corrected <- arrow_qdm_values(pairs$Arrow[id], reference$goat, reference$arrow)
    pairs$ArrowQDM[id] <- corrected$Corrected
    pairs$QDMTargetProbability[id] <- corrected$Probability
  }
  test <- pairs[pairs$FitRole == "Held out", ]
  read_years <- function(x) as.integer(strsplit(x, " ", fixed = TRUE)[[1L]])
  measured <- function(years) {
    x <- flow$Goat[match(years, flow$Year)]
    if (any(!is.finite(x))) {
      stop("Missing measured Goat minimum in the stationary comparison.")
    }
    mean(x)
  }
  score <- function(model, scenario, method, design, fit_years, years, estimate) {
    target <- measured(years)
    baseline <- measured(fit_years)
    base_bias <- baseline - target
    bias <- estimate - target
    data.frame(
      Model = model,
      Scenario = scenario,
      Method = method,
      Evaluation = design,
      FitN = length(fit_years),
      FitStart = min(fit_years),
      FitEnd = max(fit_years),
      FitYears = paste(fit_years, collapse = " "),
      N = length(years),
      Start = min(years),
      End = max(years),
      Years = paste(years, collapse = " "),
      MeasuredL1 = target,
      StationaryL1 = baseline,
      PredictedL1 = estimate,
      Bias = bias,
      PercentBias = 100 * bias / target,
      StationaryBias = base_bias,
      AbsoluteBiasReduction = abs(base_bias) - abs(bias),
      PercentAbsoluteBiasReduction = if (abs(base_bias) > 0) {
        100 * (1 - abs(bias / base_bias))
      } else {
        NA_real_
      },
      CloserThanStationary = abs(bias) < abs(base_bias),
      stringsAsFactors = FALSE
    )
  }
  arrow_score <- score(
    "Arrow Creek",
    "arrow",
    "QDM",
    "Arrow holdout",
    train$Year,
    test$Year,
    mean(test$ArrowQDM)
  )
  vic <- do.call(
    rbind,
    lapply(seq_len(nrow(vic_scores)), function(i) {
      z <- vic_scores[i, ]
      fit_years <- read_years(z$TrainingYears)
      years <- read_years(z$TestYears)
      stopifnot(
        !length(intersect(fit_years, years)),
        max(fit_years) < min(years),
        abs(measured(years) - z$MeasuredL1) < 1e-8
      )
      rbind(
        score(z$Model, z$Scenario, "QDM", "VIC holdout", fit_years, years, z$QDML1),
        score(z$Model, z$Scenario, "Raw VIC", "VIC holdout", fit_years, years, z$RawL1)
      )
    })
  )
  weather <- vic[vic$Scenario == "weather" & vic$Method == "QDM", ]
  shared_years <- read_years(common$Years)
  arrow_shared <- arrow_qdm_values(
    test$Arrow[match(shared_years, test$Year)],
    reference$goat,
    reference$arrow
  )$Corrected
  shared_arrow <- score(
    "Arrow Creek",
    "arrow",
    "QDM",
    "Shared holdout",
    train$Year,
    shared_years,
    mean(arrow_shared)
  )
  shared_weather <- score(
    "PNWNAmet",
    "weather",
    "QDM",
    "Shared holdout",
    read_years(weather$FitYears),
    shared_years,
    common$QDMVICL1
  )
  raw_shared <- score(
    "PNWNAmet",
    "weather",
    "Raw VIC",
    "Shared holdout",
    read_years(weather$FitYears),
    shared_years,
    common$RawVICL1
  )
  stopifnot(
    all(shared_years %in% test$Year),
    all(shared_years %in% read_years(weather$Years)),
    "RawArrowL1" %in% names(common),
    is.finite(common$RawArrowL1),
    abs(mean(test$Arrow[match(shared_years, test$Year)]) - common$RawArrowL1) < 1e-8,
    abs(shared_arrow$PredictedL1 - common$ArrowL1) < 1e-8,
    abs(shared_arrow$MeasuredL1 - common$MeasuredL1) < 1e-8
  )
  # Ensemble error is the error of the mean member estimate, not the mean of
  # absolute member errors. Export both without replacing individual records.
  ensemble <- do.call(
    rbind,
    lapply(c("ssp245", "ssp585"), function(s) {
      g <- vic[vic$Scenario == s & vic$Method == "QDM", ]
      stopifnot(length(unique(g$Years)) == 1L, length(unique(g$FitYears)) == 1L)
      z <- score(
        "Ensemble",
        s,
        "QDM",
        "VIC holdout",
        read_years(g$FitYears[1L]),
        read_years(g$Years[1L]),
        mean(g$PredictedL1)
      )
      z
    })
  )
  scores <- rbind(arrow_score, vic, ensemble, shared_arrow, shared_weather, raw_shared)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(
    scores,
    file.path(out_dir, "L1_stationary_baseline_scores.csv"),
    row.names = FALSE,
    na = ""
  )
  utils::write.csv(pairs, file.path(out_dir, "Arrow_Goat_annual_QDM_pairs.csv"), row.names = FALSE)
  utils::write.csv(calibration, file.path(out_dir, "Arrow_Goat_QDM_calibration.csv"), row.names = FALSE)

  gcm <- scores[scores$Scenario %in% c("ssp245", "ssp585") & scores$Method == "QDM", ]
  stopifnot(nrow(gcm) > 0L, length(unique(gcm$Years)) == 1L, length(unique(gcm$FitYears)) == 1L)
  invisible(list(scores = scores, calibration = calibration, pairs = pairs))
}

benchmark_means <- function(input, data_dir, figdir, B) {
  station <- file.path("SourceAnalysis", "Rolling", "Direct_climate_seasonal_values.csv.gz")
  arrow <- file.path("Observed", "Arrow_extension_annual.csv")
  if (!all(file.exists(file.path(input, c(station, arrow))))) {
    message(
      "The input omits Arrow or Creston annual data. Running the ratio benchmark without the additional L1 figure."
    )
    return(invisible(FALSE))
  }
  old_width <- transfer_state$width
  on.exit(transfer_state$width <- old_width, add = TRUE)
  rd <- function(x) utils::read.csv(file.path(data_dir, x), stringsAsFactors = FALSE)
  split <- rd("Observed/Paired_50_50_annual_inputs_and_splits.csv")
  transfer_state$width <- sum(split$Block == "Training")
  stopifnot(window_length() == 36L)
  dir.create(dirname(file.path(data_dir, station)), recursive = TRUE, showWarnings = FALSE)
  if (!file.copy(file.path(input, station), file.path(data_dir, station), overwrite = TRUE)) {
    stop("Cannot stage Creston data for the benchmark.")
  }
  flow <- rd("Observed/Annual_observed_and_weather_driven_minima.csv")
  a <- utils::read.csv(file.path(input, arrow), stringsAsFactors = FALSE)
  arrow_qdm_build_tables(a, flow, file.path(data_dir, "Observed"))
  years <- rd("Future/QDM_training_years.csv")
  inputs <- list(
    gauge = flow,
    train = years$Year[years$Period == "Fit"],
    annual = rd("Future/Future_annual_source_values.csv")
  )
  write_results_csv(qdm_l1_windows(inputs), file.path(data_dir, "Future", "QDM_L1_windows.csv"))
  write_results_csv(
    trace_inputs(data_dir)$flow,
    file.path(data_dir, "Goat_flow_calibration_window_traces.csv")
  )
  dest <- file.path(data_dir, "L1_evaluation")
  l1_evaluation_tables(data_dir, dest, B = B)
  arrow_baseline(data_dir, dest)
  dir.create(figdir, recursive = TRUE, showWarnings = FALSE)
  plot_historical_means(data_dir, file.path(figdir, "04a_QDM_L1_evaluation.pdf"))
  invisible(TRUE)
}

# Precipitation transfer and calibration ----

# Resample paired years together and restore the caller’s random-number state.
bootstrap_indices <- function(n, B, seed) {
  stopifnot(
    length(n) == 1L,
    n >= 4L,
    length(B) == 1L,
    B >= 1L,
    is.finite(seed),
    seed >= 0,
    seed < .Machine$integer.max
  )
  had <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had) {
    old <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  }
  on.exit(
    if (had) {
      assign(".Random.seed", old, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    },
    add = TRUE
  )
  set.seed(as.integer(seed))
  matrix(sample.int(n, n * B, replace = TRUE), nrow = B, byrow = TRUE)
}

flow_ratio_region <- function(x) {
  out <- flow_ratio_statistics(as.numeric(x))
  list(center = stats::setNames(as.numeric(out$tau), RATIO_NAMES), cov = unname(out$S))
}

# The penalty is proportional to the sampling variance of each precipitation ratio.
regularized_beta <- function(q, p, variance, lambda = 1) {
  q <- as.matrix(q)
  p <- as.matrix(p)
  stopifnot(
    identical(dim(q), dim(p)),
    ncol(p) == 3L,
    length(lambda) == 1L,
    is.finite(lambda),
    lambda > 0
  )

  # Projection candidates share one penalty. The historical comparison
  # estimates a separate penalty for every resampled set of training years.
  if (is.matrix(variance)) {
    stopifnot(identical(dim(variance), dim(p)))
    denominator <- p^2 + lambda * variance
  } else {
    stopifnot(length(variance) == 3L, all(is.finite(variance)), all(variance >= 0))
    denominator <- sweep(p^2, 2L, lambda * variance, "+")
  }
  out <- q * p / denominator
  out[!is.finite(out)] <- NA_real_
  colnames(out) <- RATIO_NAMES
  out
}

covariance_of_draws <- function(x, allowed, minimum = 4L) {
  x <- as.matrix(x)
  stopifnot(is.numeric(x), is.logical(allowed), length(allowed) == nrow(x))
  good <- !is.na(allowed) & allowed & rowSums(is.finite(x)) == ncol(x)
  missing <- matrix(NA_real_, ncol(x), ncol(x))
  if (sum(good) < minimum) {
    return(missing)
  }
  S <- stats::cov(x[good, , drop = FALSE])
  if (any(!is.finite(S))) missing else (S + t(S)) / 2
}

# Choose the coefficient triplet as a unit. This fit is for the projections.
select_coefficients <- function(
  p_train,
  q_train,
  p_late,
  q_late,
  candidates = GOAT_RESAMPLES,
  lambda = 1,
  seed = 20261211L,
  candidate_indices = NULL,
  keep_candidates = TRUE
) {
  p_train <- as.numeric(p_train)
  q_train <- as.numeric(q_train)
  p_late <- as.numeric(p_late)
  q_late <- as.numeric(q_late)
  if (
    length(p_train) != length(q_train) ||
      length(p_late) != length(q_late) ||
      min(length(p_train), length(p_late)) < 4L ||
      any(!is.finite(c(p_train, q_train, p_late, q_late))) ||
      any(c(p_train, q_train, p_late, q_late) < 0)
  ) {
    stop("Coefficient selection needs paired, complete, nonnegative annual samples in each half.")
  }
  candidates <- as.integer(candidates)
  if (length(candidates) != 1L || is.na(candidates) || candidates < 1L) {
    stop("At least one bootstrap coefficient candidate is required.")
  }
  p0 <- flow_ratio_region(p_train)
  q0 <- sample_lmoments(q_train)$tau
  p1 <- sample_lmoments(p_late)$tau
  q1 <- flow_ratio_region(q_late)
  if (any(!is.finite(c(q0, p1)))) {
    stop("Undefined calibration L-moment ratio.")
  }
  metric <- chol(q1$cov)
  if (is.null(candidate_indices)) {
    indices <- bootstrap_indices(length(p_train), candidates, seed)
  } else {
    indices <- as.matrix(candidate_indices)
    if (
      !identical(dim(indices), c(candidates, length(p_train))) ||
        anyNA(indices) ||
        any(indices != as.integer(indices)) ||
        any(indices < 1L | indices > length(p_train))
    ) {
      stop("Invalid paired bootstrap candidate indices.")
    }
  }
  ps <- row_lmoments(matrix(p_train[indices], nrow = candidates))$tau
  qs <- row_lmoments(matrix(q_train[indices], nrow = candidates))$tau
  variance <- diag(p0$cov)
  beta <- regularized_beta(qs, ps, variance, lambda)
  prediction <- sweep(sweep(beta, 2L, p1 - p0$center, "*"), 2L, q0, "+")
  finite <- rowSums(is.finite(beta)) == 3L & rowSums(is.finite(prediction)) == 3L
  admissible <- finite & valid_ratios(prediction)
  issue <- NULL
  if (keep_candidates) {
    issue <- rep("Undefined regularized coefficient or prediction", candidates)
    if (any(finite)) issue[finite] <- apply(prediction[finite, , drop = FALSE], 1L, lm_ratio_issue)
  }
  distance2 <- rep(NA_real_, candidates)
  if (any(admissible)) {
    difference <- sweep(prediction[admissible, , drop = FALSE], 2L, q1$center, "-")
    standardized <- backsolve(metric, t(difference), transpose = TRUE)
    distance2[admissible] <- colSums(standardized * standardized)
  }
  eligible <- admissible & is.finite(distance2)
  if (!any(eligible)) {
    stop("No finite admissible regularized bootstrap candidate was available.")
  }
  eligible_ids <- which(eligible)
  best <- eligible_ids[which.min(distance2[eligible_ids])]
  central_beta <- regularized_beta(
    matrix(q0, nrow = 1L),
    matrix(p0$center, nrow = 1L),
    variance,
    lambda
  )[1L, ]
  audit <- if (keep_candidates) {
    data.frame(
      Candidate = seq_len(candidates),
      BootstrapP2 = ps[, 1L],
      BootstrapP3 = ps[, 2L],
      BootstrapP4 = ps[, 3L],
      BootstrapQ2 = qs[, 1L],
      BootstrapQ3 = qs[, 2L],
      BootstrapQ4 = qs[, 3L],
      Beta2 = beta[, 1L],
      Beta3 = beta[, 2L],
      Beta4 = beta[, 3L],
      Pred2 = prediction[, 1L],
      Pred3 = prediction[, 2L],
      Pred4 = prediction[, 3L],
      MahalanobisSquared = distance2,
      Mahalanobis = sqrt(distance2),
      Finite = finite,
      Admissible = admissible,
      LMRatioIssue = issue,
      Selected = seq_len(candidates) == best
    )
  } else {
    NULL
  }
  list(
    beta = stats::setNames(beta[best, ], RATIO_NAMES),
    prediction = stats::setNames(prediction[best, ], RATIO_NAMES),
    q_train = stats::setNames(q0, RATIO_NAMES),
    p_train = p0$center,
    p_late = stats::setNames(p1, RATIO_NAMES),
    q_late = q1$center,
    train_p_variance = stats::setNames(variance, RATIO_NAMES),
    metric_cov = q1$cov,
    selected_index = best,
    distance = sqrt(distance2[best]),
    central_beta = central_beta,
    lambda = lambda,
    candidate_count = candidates,
    finite_candidates = sum(finite),
    admissible_candidates = sum(eligible),
    candidates = audit,
    selected_training_indices = as.integer(indices[best, ])
  )
}

evaluate_transfer <- function(
  annual,
  B = GOAT_RESAMPLES,
  candidates = GOAT_RESAMPLES,
  lambda = 1,
  seed = 20261211L,
  outer_indices = NULL,
  progress = TRUE
) {
  annual <- as.data.frame(annual)
  needed <- c("Year", "Goat", "P_08_09")
  if (!all(needed %in% names(annual))) {
    stop("Paired calibration requires Year, Goat and P_08_09.")
  }
  annual <- annual[order(annual$Year), needed, drop = FALSE]
  rownames(annual) <- NULL
  if (
    anyDuplicated(annual$Year) ||
      anyNA(annual$Year) ||
      nrow(annual) < 10L ||
      any(!is.finite(as.matrix(annual))) ||
      any(annual$Goat < 0) ||
      any(annual$P_08_09 < 0)
  ) {
    stop("Invalid complete paired annual calibration record.")
  }
  B <- as.integer(B)
  candidates <- as.integer(candidates)
  if (
    length(B) != 1L ||
      is.na(B) ||
      B < 4L ||
      length(candidates) != 1L ||
      is.na(candidates) ||
      candidates < 1L
  ) {
    stop("Invalid nested bootstrap counts.")
  }
  ntrain <- as.integer(ceiling(nrow(annual) / 2))
  train <- seq_len(ntrain)
  late <- seq.int(ntrain + 1L, nrow(annual))
  nlate <- length(late)
  if (max(annual$Year[train]) >= min(annual$Year[late])) {
    stop("Nonchronological calibration split.")
  }
  p0 <- annual$P_08_09[train]
  q0 <- annual$Goat[train]
  p1 <- annual$P_08_09[late]
  q1 <- annual$Goat[late]
  point <- select_coefficients(p0, q0, p1, q1, candidates, lambda, seed, keep_candidates = TRUE)
  if (is.null(outer_indices)) {
    ti <- bootstrap_indices(ntrain, B, seed + 101L)
    li <- bootstrap_indices(nlate, B, seed + 211L)
    bootstrap_design <- "Paired annual resampling independently within each chronological half"
  } else {
    ti <- as.matrix(outer_indices$train)
    li <- as.matrix(outer_indices$test)
    check <- function(x, n) {
      identical(dim(x), c(B, n)) && !anyNA(x) && all(x == as.integer(x)) && all(x >= 1L & x <= n)
    }
    if (!check(ti, ntrain) || !check(li, nlate)) {
      stop("Invalid outer paired calibration indices.")
    }
    bootstrap_design <- if (!is.null(outer_indices$description)) {
      as.character(outer_indices$description)
    } else {
      "Caller-supplied paired annual resampling within each half"
    }
  }
  new_matrix <- function() matrix(NA_real_, B, 3L, dimnames = list(NULL, RATIO_NAMES))
  draw_ratios <- function(values, indices) {
    row_lmoments(matrix(values[indices], nrow = B))$tau
  }
  stationary <- draw_ratios(q0, ti)
  observed <- draw_ratios(q1, li)
  train_precip <- draw_ratios(p0, ti)
  late_precip <- draw_ratios(p1, li)
  beta <- prediction <- new_matrix()
  selected <- rep(NA_integer_, B)
  distance <- rep(NA_real_, B)
  finite_candidates <- admissible_candidates <- rep(NA_integer_, B)
  failure <- rep("", B)
  variances <- new_matrix()
  selected_training_indices <- matrix(NA_integer_, B, ntrain)
  started <- proc.time()[3L]
  last_update <- started
  for (b in seq_len(B)) {
    # The same year indices resample precipitation and discharge within a half.
    pt <- p0[ti[b, ]]
    qt <- q0[ti[b, ]]
    pl <- p1[li[b, ]]
    ql <- q1[li[b, ]]

    fitted <- tryCatch(
      select_coefficients(
        pt,
        qt,
        pl,
        ql,
        candidates,
        lambda,
        seed = seed + 1009L + b * 7919L,
        keep_candidates = FALSE
      ),
      error = function(e) e
    )
    if (inherits(fitted, "error")) {
      failure[b] <- conditionMessage(fitted)
    } else {
      beta[b, ] <- fitted$beta
      prediction[b, ] <- fitted$prediction
      variances[b, ] <- fitted$train_p_variance
      selected[b] <- fitted$selected_index
      distance[b] <- fitted$distance
      finite_candidates[b] <- fitted$finite_candidates
      admissible_candidates[b] <- fitted$admissible_candidates
      selected_training_indices[b, ] <- ti[b, fitted$selected_training_indices]
    }
    now <- proc.time()[3L]
    if (progress && (b == B || now - last_update >= 30)) {
      message(
        "Regularized split-period bootstrap: ",
        b,
        "/",
        B,
        " outer samples; ",
        sum(nzchar(failure[seq_len(b)])),
        " failed selections."
      )
      last_update <- now
    }
  }
  finite <- rowSums(is.finite(prediction)) == 3L
  issue <- rep("Estimator failed", B)
  if (any(finite)) {
    issue[finite] <- apply(prediction[finite, , drop = FALSE], 1L, lm_ratio_issue)
  }
  admissible <- finite & !nzchar(issue)
  diagnostics <- data.frame(
    Bootstrap = seq_len(B),
    SelectedCandidate = selected,
    Distance = distance,
    CandidateCount = candidates,
    FiniteCandidates = finite_candidates,
    AdmissibleCandidates = admissible_candidates,
    FinitePrediction = finite,
    AdmissiblePrediction = admissible,
    Failure = failure,
    LMRatioIssue = issue
  )
  # All transferred-ratio uncertainty uses the same admissible prediction rows.
  # The two comparison samples retain their own ratio eligibility; the paired
  # residual also requires an admissible observed triplet.
  observed_ok <- valid_ratios(observed)
  stationary_ok <- valid_ratios(stationary)
  covariance <- list(
    prediction = covariance_of_draws(prediction, admissible),
    observed = point$metric_cov,
    observed_empirical = covariance_of_draws(observed, observed_ok),
    stationary = covariance_of_draws(stationary, stationary_ok),
    coefficient = covariance_of_draws(beta, admissible),
    residual = covariance_of_draws(prediction - observed, admissible & observed_ok)
  )
  list(
    point = point,
    beta = point$beta,
    beta_draws = beta,
    prediction_draws = prediction,
    observed_draws = observed,
    stationary_draws = stationary,
    train_precip_draws = train_precip,
    late_precip_draws = late_precip,
    variance_draws = variances,
    covariance = covariance,
    diagnostics = diagnostics,
    annual = annual,
    train_indices = train,
    test_indices = late,
    train_years = annual$Year[train],
    test_years = annual$Year[late],
    train_year_draws = matrix(annual$Year[train][ti], nrow = B),
    test_year_draws = matrix(annual$Year[late][li], nrow = B),
    train_position_draws = ti,
    test_position_draws = li,
    year_draws = list(
      train = rbind(annual$Year[train], matrix(annual$Year[train][ti], nrow = B)),
      late = rbind(annual$Year[late], matrix(annual$Year[late][li], nrow = B))
    ),
    selected_training_year_draws = matrix(annual$Year[train][selected_training_indices], nrow = B),
    ntrain = ntrain,
    ntest = nlate,
    settings = list(
      B = B,
      candidates = candidates,
      lambda = lambda,
      seed = seed,
      ratio_covariance_policy = GOAT_RATIO_COVARIANCE_POLICY,
      bootstrap_design = bootstrap_design,
      selection_metric = "Observed later-half exact empirical-bootstrap/delta covariance",
      uncertainty_scope = "Nested sampling and bootstrap coefficient selection; later-period calibration fit",
      independent_validation = FALSE
    ),
    elapsed_seconds = unname(proc.time()[3L] - started)
  )
}

cached_transfer <- function(
  annual,
  B = GOAT_RESAMPLES,
  candidates = GOAT_RESAMPLES,
  lambda = 1,
  seed = 20261211L,
  progress = TRUE
) {
  settings <- list(
    B = as.integer(B),
    candidates = as.integer(candidates),
    lambda = lambda,
    seed = seed,
    ratio_covariance_policy = GOAT_RATIO_COVARIANCE_POLICY
  )
  if (
    exists("fit", transfer_state, inherits = FALSE) &&
      identical(transfer_state$fit$annual, annual[c("Year", "Goat", "P_08_09")]) &&
      identical(transfer_state$cache_settings, settings) &&
      identical(transfer_state$fit$settings[names(settings)], settings)
  ) {
    return(transfer_state$fit)
  }
  fit <- evaluate_transfer(annual, B, candidates, lambda, seed, progress = progress)
  transfer_state$fit <- fit
  transfer_state$cache_settings <- settings
  fit
}

transfer_scores <- function(fit, directions = integration_directions()) {
  point <- fit$point
  reference <- ratio_region(point$q_late, fit$covariance$observed)
  if (is.null(reference)) {
    stop("Observed later-period covariance is not positive definite.")
  }
  centres <- list(point$q_late, point$prediction, point$q_train)
  covariances <- list(fit$covariance$observed, fit$covariance$prediction, fit$covariance$stationary)
  ids <- c("GOAT_OBS", "P_08_09", "GOAT_STATIONARY")
  labels <- c("Observed Goat", "Aug–Sep precipitation transfer", "Stationary early Goat")
  types <- c("observed", "climate", "stationary")
  rows <- lapply(seq_along(ids), function(i) {
    centre <- centres[[i]]
    S <- covariances[[i]]
    region <- ratio_region(centre, S)
    if (is.null(region)) {
      stop("Insufficient nonsingular bootstrap uncertainty for ", labels[i], ".")
    }
    geom <- region_overlap(reference, region, directions)
    distance <- sqrt(stats::mahalanobis(centre, point$q_late, fit$covariance$observed))
    k <- if (i == 2L) point$beta else rep(NA_real_, 3L)
    data.frame(
      Stage = "Later-period calibration",
      PredictorID = ids[i],
      Predictor = labels[i],
      Type = types[i],
      Variable = if (i == 2L) "P" else NA_character_,
      NTrain = if (i == 1L) NA_integer_ else fit$ntrain,
      NTarget = fit$ntest,
      NEstimate = if (i == 3L) fit$ntrain else fit$ntest,
      Rho2 = k[1L],
      Rho3 = k[2L],
      Rho4 = k[3L],
      Pred2 = centre[1L],
      Pred3 = centre[2L],
      Pred4 = centre[3L],
      Obs2 = point$q_late[1L],
      Obs3 = point$q_late[2L],
      Obs4 = point$q_late[3L],
      Cov22 = S[1L, 1L],
      Cov23 = S[1L, 2L],
      Cov24 = S[1L, 3L],
      Cov33 = S[2L, 2L],
      Cov34 = S[2L, 3L],
      Cov44 = S[3L, 3L],
      PassBasicDischargeBounds = !nzchar(lm_ratio_issue(centre)),
      LMRatioIssue = lm_ratio_issue(centre),
      SourceLMRatioIssue = if (i == 2L) lm_ratio_issue(point$p_late) else "",
      Distance = distance,
      Jaccard50 = geom$jaccard[1L],
      Jaccard95 = geom$jaccard[2L],
      TargetMeasure50 = geom$observed_volume[1L],
      TargetMeasure95 = geom$observed_volume[2L],
      EstimateMeasure50 = geom$other_volume[1L],
      EstimateMeasure95 = geom$other_volume[2L],
      Intersection50 = geom$intersection[1L],
      Intersection95 = geom$intersection[2L],
      Union50 = geom$union[1L],
      Union95 = geom$union[2L],
      IndependentValidation = FALSE,
      BootstrapSelections = fit$settings$B,
      AdmissibleBootstrapDraws = if (i == 2L) {
        sum(fit$diagnostics$AdmissiblePrediction)
      } else if (i == 3L) {
        sum(valid_ratios(fit$stationary_draws))
      } else {
        NA_integer_
      },
      RejectedBootstrapDraws = if (i == 2L) {
        sum(!fit$diagnostics$AdmissiblePrediction)
      } else if (i == 3L) {
        sum(!valid_ratios(fit$stationary_draws))
      } else {
        NA_integer_
      },
      FailedBootstrapSelections = sum(nzchar(fit$diagnostics$Failure)),
      row.names = NULL
    )
  })
  out <- do.call(rbind, rows)
  stationary <- out[out$Type == "stationary", ]
  out$GainVsStationaryJ50 <- out$Jaccard50 - stationary$Jaccard50
  out$GainVsStationaryJ95 <- out$Jaccard95 - stationary$Jaccard95
  out$GainVsStationaryDistance <- stationary$Distance - out$Distance
  out$StartYear <- min(fit$test_years)
  out$EndYear <- max(fit$test_years)
  out
}

write_transfer_results <- function(fit, out) {
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  write <- function(x, name) utils::write.csv(x, file.path(out, name), row.names = FALSE, na = "")
  point <- fit$point
  selected <- data.frame(
    Ratio = RATIO_NAMES,
    Multiplier = point$beta,
    UnselectedRegularized = point$central_beta,
    TrainGoat = point$q_train,
    TrainPrecip = point$p_train,
    LaterGoat = point$q_late,
    LaterPrecip = point$p_late,
    Prediction = point$prediction,
    PrecipVariance = point$train_p_variance,
    Lambda = fit$settings$lambda,
    SelectedBootstrap = point$selected_index,
    SelectionDistance = point$distance,
    CandidateCount = point$candidate_count,
    FiniteCandidates = point$finite_candidates,
    AdmissibleCandidates = point$admissible_candidates,
    FitN = fit$ntrain,
    TestN = fit$ntest,
    FitYears = paste(fit$train_years, collapse = " "),
    SelectionYears = paste(fit$test_years, collapse = " "),
    IndependentValidation = FALSE
  )
  write(selected, "Regularized_tau_selected_coefficients.csv")
  write(point$candidates, "Regularized_tau_coefficient_candidates.csv")
  write(fit$diagnostics, "Regularized_tau_bootstrap_selection_diagnostics.csv")
  draw_names <- function(x, prefix) {
    x <- as.data.frame(x)
    names(x) <- paste0(prefix, 2:4)
    x
  }
  draws <- cbind(
    fit$diagnostics,
    draw_names(fit$beta_draws, "Beta"),
    draw_names(fit$prediction_draws, "Prediction"),
    draw_names(fit$observed_draws, "Observed"),
    draw_names(fit$stationary_draws, "Stationary"),
    draw_names(fit$train_precip_draws, "TrainPrecip"),
    draw_names(fit$late_precip_draws, "LaterPrecip"),
    draw_names(fit$variance_draws, "PrecipVariance")
  )
  connection <- gzfile(file.path(out, "Regularized_tau_bootstrap_draws.csv.gz"), "wt")
  tryCatch(utils::write.csv(draws, connection, row.names = FALSE, na = ""), finally = close(connection))
  covariance <- do.call(
    rbind,
    lapply(names(fit$covariance), function(name) {
      S <- fit$covariance[[name]]
      data.frame(
        Estimate = name,
        Row = rep(RATIO_NAMES, each = 3L),
        Column = rep(RATIO_NAMES, 3L),
        Covariance = as.vector(t(S))
      )
    })
  )
  write(covariance, "Regularized_tau_covariances.csv")
  ledger <- rbind(
    data.frame(
      Bootstrap = rep(seq_len(fit$settings$B), each = fit$ntrain),
      Half = "Training",
      Position = rep(seq_len(fit$ntrain), fit$settings$B),
      Year = as.vector(t(fit$train_year_draws))
    ),
    data.frame(
      Bootstrap = rep(seq_len(fit$settings$B), each = fit$ntest),
      Half = "Selection",
      Position = rep(seq_len(fit$ntest), fit$settings$B),
      Year = as.vector(t(fit$test_year_draws))
    )
  )
  connection <- gzfile(file.path(out, "Regularized_tau_bootstrap_years.csv.gz"), "wt")
  tryCatch(utils::write.csv(ledger, connection, row.names = FALSE), finally = close(connection))
  saveRDS(fit, file.path(out, "Regularized_tau_bootstrap.rds"), compress = "gzip")
  writeLines(
    c(
      "REGULARIZED TAU TRANSFER AND SPLIT-PERIOD CALIBRATION",
      sprintf(
        "Complete paired seasons are split chronologically into %d training and %d selection seasons. The main rolling-window size is the training sample size, counted in complete seasons.",
        fit$ntrain,
        fit$ntest
      ),
      "For each ratio r, beta_r = tau_Q,training,r * tau_P,training,r / (tau_P,training,r^2 + lambda * Var_bootstrap(tau_P,training,r)). Lambda is fixed at 1; it is not chosen on the later half.",
      "The precipitation variance is the existing exact empirical-bootstrap L-moment covariance transformed to ratios by the delta method. It is recomputed inside each outer bootstrap sample.",
      "Paired training-year bootstrap samples produce joint coefficient triplets. Candidate predictions retain the empirical training anchors: tau_Q,predicted = tau_Q,training + beta * (tau_P,later - tau_P,training).",
      "The final coefficient triplet is the single admissible bootstrap candidate with minimum 3D Mahalanobis distance to the observed later-half triplet. Every candidate uses the same observed later-half covariance. Ties use the first candidate in reproducible generation order.",
      "The later observed discharge selects the coefficient. The resulting later-period fit is calibration and must not be described as independent held-out validation.",
      "Outer bootstraps resample precipitation and discharge together within each half, repeat candidate generation and selection, and recompute the predicted triplet. This includes training-anchor, precipitation, coefficient-selection and later-period sampling uncertainty without adding covariance matrices.",
      fit$settings$bootstrap_design,
      "Predictive and coefficient covariance use only admissible selected-estimator triplets. Rejected draws are counted and not replaced. Failure rates and all candidate admissibility flags are exported; no numerical denominator floor, covariance jitter, or clipped ratio is used.",
      "Observed comparison ellipsoids and the selection metric use the same exact empirical-bootstrap/delta covariance. Empirical outer-bootstrap observed and paired residual covariance use their corresponding admissibility masks and are exported for audit.",
      "Nominal 50% and 95% ellipsoids use chi-squared quantiles with three degrees of freedom. Nested bootstrap resampling does not establish exact coverage or independent predictive performance.",
      sprintf(
        "Outer bootstrap samples: %d; candidates per selection: %d; seed: %d; failed outer selections: %d.",
        fit$settings$B,
        fit$settings$candidates,
        fit$settings$seed,
        sum(nzchar(fit$diagnostics$Failure))
      )
    ),
    file.path(out, "Regularized_tau_methods.txt")
  )
  invisible(selected)
}

initialize_transfer <- function(root, settings, candidates = GOAT_RESAMPLES) {
  stopifnot(isTRUE(settings$B == GOAT_RESAMPLES))
  candidates <- production_resamples(candidates, "Coefficient candidate count")
  a <- observed_paired_seasons(root)
  duration <- read_september_flows(root, "08NH004")
  i <- match(a$Year, duration$Year)
  if (anyNA(i) || max(abs(a$Goat - duration$Min5[i])) > 1e-9) {
    stop("The paired calibration and approved September-duration records disagree.")
  }
  duration <- duration[i, , drop = FALSE]
  duration$P_08_09 <- a$P_08_09
  transfer_state$annual <- a
  transfer_state$duration_annual <- duration
  transfer_state$width <- as.integer(ceiling(nrow(a) / 2))
  transfer_state$settings <- c(settings, list(candidates = as.integer(candidates), lambda = 1))
  # All durations use exactly the same outer paired years. Inner candidate
  # generation is reproducible and has the same fixed size in every fit.
  message(
    "Regularized tau calibration: ",
    nrow(a),
    " paired seasons; ",
    window_length(),
    " training and ",
    nrow(a) - window_length(),
    " selection seasons. Main rolling width: ",
    window_length(),
    " complete seasons."
  )
  main <- evaluate_transfer(
    a,
    B = settings$B,
    candidates = candidates,
    lambda = 1,
    seed = settings$seed,
    progress = TRUE
  )
  outer <- list(train = main$train_position_draws, test = main$test_position_draws)
  fits <- list(`5` = main)
  for (day in c(1L, 7L)) {
    message("Regularized coefficient selection for ", day, "-day minima.")
    d <- data.frame(Year = a$Year, Goat = duration[[paste0("Min", day)]], P_08_09 = a$P_08_09)
    fits[[as.character(day)]] <- evaluate_transfer(
      d,
      B = settings$B,
      candidates = candidates,
      lambda = 1,
      seed = settings$seed,
      outer_indices = outer,
      progress = TRUE
    )
  }
  transfer_state$fits <- fits
  transfer_state$fit <- main
  transfer_state$cache_settings <- list(
    B = as.integer(settings$B),
    candidates = as.integer(candidates),
    lambda = 1,
    seed = settings$seed,
    ratio_covariance_policy = GOAT_RATIO_COVARIANCE_POLICY
  )
  invisible(main)
}

# The first row holds the point estimate. The remaining rows use paired
# early/later observed draws. Restricting the same multiplicities to overlapping
# windows gives variable counts; padding is explicit and is never source data.
align_projection_draws <- function(ledgers, B, seed) {
  fit <- transfer_state$fits[["5"]]
  if (is.null(fit) || fit$settings$B != B) {
    stop("Projection and calibration bootstrap counts differ.")
  }
  core <- cbind(fit$year_draws$train, fit$year_draws$late)
  if (nrow(core) != B + 1L) {
    stop("Misaligned calibration bootstrap bank.")
  }
  core_years <- sort(unique(c(fit$train_years, fit$test_years)))
  extra <- lapply(ledgers, function(y) as.integer(y[!y %in% core_years]))
  nonempty <- lengths(extra) > 0L
  extra_ix <- if (any(nonempty)) projection_draws(extra[nonempty], B, seed) else list()
  result <- lapply(names(ledgers), function(id) {
    years <- as.integer(ledgers[[id]])
    if (!length(years) || anyNA(years) || anyDuplicated(years)) {
      stop("Invalid projection year ledger: ", id)
    }
    rows <- lapply(seq_len(B + 1L), function(b) {
      if (b == 1L) {
        return(years)
      }
      observed <- core[b, core[b, ] %in% years]
      more <- if (id %in% names(extra_ix)) extra_ix[[id]][b, ] else integer()
      c(observed, more)
    })
    N <- lengths(rows)
    z <- matrix(NA_integer_, nrow = B + 1L, ncol = max(1L, N))
    for (b in seq_along(rows)) {
      if (N[b]) z[b, seq_len(N[b])] <- rows[[b]]
    }
    z
  })
  names(result) <- names(ledgers)
  result
}

samples_by_year <- function(v, year_matrix) {
  y <- as.matrix(year_matrix)
  if (!is.numeric(y) || any(!is.na(y) & (!is.finite(y) | y != as.integer(y)))) {
    stop("Invalid resampled year matrix.")
  }
  z <- matrix(NA_real_, nrow = nrow(y), ncol = ncol(y))
  used <- !is.na(y)
  values <- as.numeric(v[as.character(y[used])])
  if (any(!is.finite(values))) {
    stop("A real year in the projection ledger has missing source data.")
  }
  z[used] <- values
  z
}

moments_by_sample_size <- function(x) {
  x <- as.matrix(x)
  if (!is.numeric(x) || any(is.infinite(x))) {
    stop("Invalid padded annual sample.")
  }
  n <- rowSums(!is.na(x))
  L1 <- rep(NA_real_, nrow(x))
  tau <- matrix(NA_real_, nrow(x), 3L, dimnames = list(NULL, RATIO_NAMES))
  # Group equal counts to retain the fast vectorized moment calculation.
  for (k in unique(n[n >= 4L])) {
    at <- which(n == k)
    complete <- t(vapply(at, function(i) x[i, !is.na(x[i, ])], numeric(k)))
    m <- row_lmoments(complete)
    L1[at] <- m$L1
    tau[at, ] <- m$tau
  }
  list(L1 = L1, tau = tau, N = n)
}

# NA pads the shorter rows. Correct each resample before taking its mean.
qdm_draw_means <- function(target, observed_reference, model_reference) {
  a <- as.matrix(target)
  b <- as.matrix(observed_reference)
  m <- as.matrix(model_reference)
  if (nrow(a) != nrow(b) || nrow(a) != nrow(m)) {
    stop("QDM bootstrap rows are not aligned.")
  }
  padded <- anyNA(a) || anyNA(b) || anyNA(m)
  vapply(
    seq_len(nrow(a)),
    function(i) {
      x <- a[i, ]
      o <- b[i, ]
      h <- m[i, ]
      if (padded) {
        x <- x[!is.na(x)]
        o <- o[!is.na(o)]
        h <- h[!is.na(h)]
      }
      if (min(length(x), length(o), length(h)) < 4L) {
        return(NA_real_)
      }
      mean(qdm_values(x, o, h))
    },
    numeric(1)
  )
}

coefficient_draws <- function(day, settings) {
  fit <- transfer_state$fits[[as.character(day)]]
  if (is.null(fit) || fit$settings$B != settings$B) {
    stop("Selected coefficient bank is missing or has a different bootstrap size.")
  }
  rbind(as.numeric(fit$beta), fit$beta_draws)
}

# Retrospective diagnostics estimate beta from early observations only.
# Predictor selection remains retrospective.
cross_period_transfer <- function(precip, flow, weather = NULL) {
  common <- sort(intersect(
    flow$Year[flow$Series == "Observed"],
    precip$Year[precip$Series == "Observed"]
  ))
  mid <- length(common) %/% 2L
  if (mid < 5L) {
    stop("Insufficient common seasons for the retrospective comparison.")
  }
  early <- head(common, mid)
  late <- tail(common, length(common) - mid)
  value <- function(d, id, y) {
    z <- d[d$Series == id, , drop = FALSE]
    if (anyDuplicated(z$Year)) {
      stop("Duplicate annual source years.")
    }
    x <- setNames(as.numeric(z$Value), z$Year)
    if (any(!is.finite(x[as.character(y)]))) {
      stop("Incomplete retrospective source.")
    }
    x
  }
  fit <- transfer_state$fits[["5"]]
  B <- fit$settings$B
  bank <- train_historical_transfer(
    fit$annual,
    fit$train_years,
    early,
    early,
    B,
    benchmark_seed(fit$settings$seed, 1)
  )
  stopifnot(max(fit$train_years) < min(late))
  ix <- list(
    early = bank$ix$ref,
    late = projection_draws(list(late = late), B, benchmark_seed(fit$settings$seed, 2))$late
  )
  q <- value(flow, "Observed", common)
  p <- value(precip, "Observed", common)
  q0 <- list(tau = bank$anchor)
  reference <- predictor_ratio_statistics(values_for_years(q, late))
  target <- ratio_region(reference$center, reference$cov)
  dirs <- integration_directions()
  beta <- bank$beta
  score <- function(method, series, model, scenario, member, tau, S, n = length(late), draws = NULL) {
    region <- ratio_region(tau, S)
    J <- if (is.null(region)) {
      c(NA_real_, NA_real_)
    } else {
      region_overlap(target, region, dirs)$jaccard
    }
    data.frame(
      Series = series,
      Model = model,
      Scenario = scenario,
      Realization = member,
      Method = method,
      N = length(late),
      First = min(late),
      Last = max(late),
      SourceN = n,
      LCV = tau[1],
      Lskew = tau[2],
      Lkurt = tau[3],
      Cov22 = S[1, 1],
      Cov23 = S[1, 2],
      Cov24 = S[1, 3],
      Cov33 = S[2, 2],
      Cov34 = S[2, 3],
      Cov44 = S[3, 3],
      Admissible = !nzchar(lm_ratio_issue(tau)),
      LMRatioIssue = lm_ratio_issue(tau),
      BootstrapRequested = if (is.null(draws)) NA_integer_ else nrow(draws) - 1L,
      BootstrapAdmissible = if (is.null(draws)) {
        NA_integer_
      } else {
        sum(valid_ratios(draws[-1L, , drop = FALSE]))
      },
      BootstrapRejected = if (is.null(draws)) {
        NA_integer_
      } else {
        sum(!valid_ratios(draws[-1L, , drop = FALSE]))
      },
      J50 = J[1],
      J95 = J[2],
      D = sqrt(stats::mahalanobis(tau, reference$center, reference$cov)),
      Evaluation = "Earlier-period regularized coefficients; predictor selected retrospectively",
      IndependentValidation = FALSE,
      row.names = NULL
    )
  }
  transfer <- function(v, indices) {
    p0 <- moments_by_sample_size(samples_by_year(v, indices$early))$tau
    p1 <- moments_by_sample_size(samples_by_year(v, indices$late))$tau
    q0$tau + beta * (p1 - p0)
  }
  predicted <- transfer(p, ix)
  rows <- list(
    score("Observed Goat", "Observed", "Observed", "Observed", "", reference$center, reference$cov),
    score(
      "Stationary Goat",
      "Stationary",
      "Stationary",
      "historical",
      "",
      q0$tau[1, ],
      projection_ratio_covariance(q0$tau),
      length(early),
      draws = q0$tau
    ),
    score(
      "Observed precipitation transfer",
      "Creston",
      "Creston",
      "Observed",
      "",
      predicted[1, ],
      projection_ratio_covariance(predicted),
      draws = predicted
    )
  )
  if (!is.null(weather)) {
    if (anyDuplicated(weather$Year)) {
      stop("Duplicate weather-driven annual source years.")
    }
    w <- setNames(weather$VIC, weather$Year)
    raw_stats <- predictor_ratio_statistics(values_for_years(w, late))
    rows[[length(rows) + 1L]] <- score(
      "PNWNAmet VIC",
      "PNWNAmet",
      "PNWNAmet",
      "weather",
      "",
      raw_stats$center,
      raw_stats$cov
    )
  }
  ids <- sort(unique(precip$Series[precip$Series != "Observed"]))
  qids <- unique(flow$Series[flow$Series != "Observed"])
  if (!setequal(ids, qids)) {
    stop("Precipitation and flow model identifiers differ.")
  }
  for (j in seq_along(ids)) {
    id <- ids[j]
    key <- unique(precip[precip$Series == id, c("Model", "Scenario", "Realization")])
    qkey <- unique(flow[flow$Series == id, c("Model", "Scenario", "Realization")])
    if (
      nrow(key) != 1L ||
        nrow(qkey) != 1L ||
        !identical(as.character(unlist(key)), as.character(unlist(qkey)))
    ) {
      stop("Mismatched climate and flow identity for ", id)
    }
    v <- value(precip, id, common)
    coeval <- as.character(key$Model) %in% c("PNWNAmet", "Creston", "Arrow Creek")
    source_ix <- if (coeval) {
      ix
    } else {
      projection_draws(
        list(early = early, late = late),
        B,
        benchmark_seed(fit$settings$seed, 100 + match(as.character(key$Model), ARCHIVE_MODELS))
      )
    }
    m <- transfer(v, source_ix)
    if (id %in% flow$Series) {
      vq <- value(flow, id, late)
      # Raw-flow panels retain the same exact empirical-bootstrap/delta
      # covariance as their identical historical raw-flow counterparts.
      raw_stats <- predictor_ratio_statistics(values_for_years(vq, late))
      rows[[length(rows) + 1L]] <- score(
        "Raw VIC flow",
        id,
        key$Model,
        key$Scenario,
        key$Realization,
        raw_stats$center,
        raw_stats$cov
      )
    }
    rows[[length(rows) + 1L]] <- score(
      "GCM precipitation transfer",
      id,
      key$Model,
      key$Scenario,
      key$Realization,
      m[1, ],
      projection_ratio_covariance(m),
      draws = m
    )
  }
  coefficients <- data.frame(
    Ratio = c("LCV", "Lskew", "Lkurt"),
    EarlyGoat = bank$qtrain[1, ],
    EarlyPrecip = bank$ptrain[1, ],
    Multiplier = bank$beta[1, ],
    EarlyN = fit$ntrain,
    EarlyFirst = min(fit$train_years),
    EarlyLast = max(fit$train_years),
    SelectedBootstrap = NA_integer_,
    SelectionDistance = NA_real_
  )
  list(scores = do.call(rbind, rows), coefficients = coefficients, sensitivity = data.frame())
}

restore_transfer <- function(results_dir) {
  root <- file.path(results_dir, "Tables", "Historical_validation")
  read_fit <- function(folder) {
    path <- file.path(root, folder, "Regularized_tau_bootstrap.rds")
    if (!file.exists(path)) stop("Missing saved transfer estimates in ", path)
    fit <- readRDS(path)
    settings <- fit$settings
    if (!identical(settings$ratio_covariance_policy, GOAT_RATIO_COVARIANCE_POLICY)) {
      stop("Unexpected admissibility rule in ", path)
    }
    if (!isTRUE(settings$B == GOAT_RESAMPLES) || !isTRUE(settings$candidates == GOAT_RESAMPLES)) {
      stop("Expected ", GOAT_RESAMPLES, " bootstrap draws and coefficient candidates in ", path)
    }
    fit
  }
  main <- read_fit("Observed")
  if (is.null(main$point$beta) || is.null(main$year_draws) || !isTRUE(main$settings$lambda == 1)) {
    stop("The saved five-day calibration is incomplete.")
  }
  fits <- list(
    `5` = main,
    `1` = read_fit("Duration_tau_transfer/1_day"),
    `7` = read_fit("Duration_tau_transfer/7_day")
  )
  transfer_state$fits <- fits
  transfer_state$fit <- main
  transfer_state$annual <- main$annual
  transfer_state$width <- as.integer(main$ntrain)
  transfer_state$settings <- main$settings
  transfer_state$cache_settings <- main$settings[c(
    "B",
    "candidates",
    "lambda",
    "seed",
    "ratio_covariance_policy"
  )]
  invisible(main)
}

duration_tau_transfer <- function(data_dir, out_pdf) {
  if (
    !exists("fits", transfer_state, inherits = FALSE) ||
      !all(c("1", "5", "7") %in% names(transfer_state$fits))
  ) {
    stop("Regularized duration calibration must be initialized before its evaluation.")
  }
  fits <- transfer_state$fits[c("1", "5", "7")]
  reference <- fits[["5"]]
  for (fit in fits) {
    stopifnot(
      identical(fit$train_years, reference$train_years),
      identical(fit$test_years, reference$test_years),
      identical(fit$year_draws$train, reference$year_draws$train),
      identical(fit$year_draws$late, reference$year_draws$late)
    )
  }
  out <- file.path(data_dir, "Duration_tau_transfer")
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  write <- function(x, name) utils::write.csv(x, file.path(out, name), row.names = FALSE, na = "")
  directions <- integration_directions()
  score_rows <- covariance_rows <- coefficient_rows <- list()
  for (day in c(1L, 5L, 7L)) {
    fit <- fits[[as.character(day)]]
    s <- transfer_scores(fit, directions)
    method <- c(observed = "Measured", climate = "Transfer", stationary = "Stationary")[s$Type]
    meta <- data.frame(
      Design = "Paired Aug–Sep split-period calibration",
      Days = day,
      FitN = fit$ntrain,
      TestN = fit$ntest,
      FitFirst = min(fit$train_years),
      FitLast = max(fit$train_years),
      TestFirst = min(fit$test_years),
      TestLast = max(fit$test_years),
      FitYears = paste(fit$train_years, collapse = " "),
      TestYears = paste(fit$test_years, collapse = " ")
    )
    score_rows[[as.character(day)]] <- cbind(
      meta[rep(1L, nrow(s)), , drop = FALSE],
      data.frame(
        Method = unname(method),
        LCV = s$Pred2,
        Lskewness = s$Pred3,
        Lkurtosis = s$Pred4,
        ObservedLCV = s$Obs2,
        ObservedLskewness = s$Obs3,
        ObservedLkurtosis = s$Obs4,
        ValidLMRatios = s$PassBasicDischargeBounds,
        LMRatioIssue = s$LMRatioIssue,
        ScoreDefined = is.finite(s$Distance) & is.finite(s$Jaccard50) & is.finite(s$Jaccard95),
        ScoreIssue = "",
        J50 = s$Jaccard50,
        J95 = s$Jaccard95,
        D = s$Distance,
        IndependentValidation = FALSE,
        OuterBootstrap = fit$settings$B,
        CoefficientCandidates = fit$settings$candidates,
        FailedBootstrapSelections = sum(nzchar(fit$diagnostics$Failure))
      )
    )
    covariance_rows[[as.character(day)]] <- cbind(
      meta[rep(1L, nrow(s)), , drop = FALSE],
      Method = unname(method),
      s[c("Cov22", "Cov23", "Cov24", "Cov33", "Cov34", "Cov44")]
    )
    coefficient_rows[[as.character(day)]] <- cbind(
      meta[rep(1L, 3L), , drop = FALSE],
      Ratio = RATIO_NAMES,
      GoatFitRatio = as.numeric(fit$point$q_train),
      PrecipFitRatio = as.numeric(fit$point$p_train),
      Multiplier = as.numeric(fit$beta),
      PrecipVariance = as.numeric(fit$point$train_p_variance),
      Lambda = fit$settings$lambda,
      SelectedBootstrap = fit$point$selected_index,
      IndependentValidation = FALSE
    )
    if (day != 5L) write_transfer_results(fit, file.path(out, paste0(day, "_day")))
  }
  scores <- do.call(rbind, score_rows)
  coefficients <- do.call(rbind, coefficient_rows)
  covariance <- do.call(rbind, covariance_rows)
  annual <- if (exists("duration_annual", transfer_state, inherits = FALSE)) {
    transfer_state$duration_annual
  } else {
    data.frame(
      Year = reference$annual$Year,
      Min1 = fits[["1"]]$annual$Goat,
      Min5 = reference$annual$Goat,
      Min7 = fits[["7"]]$annual$Goat,
      P_08_09 = reference$annual$P_08_09
    )
  }
  years <- data.frame(
    Design = "Paired Aug–Sep split-period calibration",
    Year = reference$annual$Year,
    Block = ifelse(reference$annual$Year %in% reference$train_years, "Training", "Selection")
  )
  write(annual, "Annual_paired_1_5_7_day_minima.csv")
  write(years, "Calibration_evaluation_years.csv")
  write(coefficients, "Duration_scaling_coefficients.csv")
  write(scores, "Duration_transfer_scores.csv")
  write(covariance, "Duration_ratio_covariances.csv")
  if (!is.null(out_pdf)) {
    s <- scores[scores$Method %in% c("Transfer", "Stationary"), , drop = FALSE]
    durations <- c(1L, 5L, 7L)
    methods <- c("Transfer", "Stationary")
    colors <- c("#315B76", "#8C4E43")
    paper_pdf(out_pdf, width = 9.4, height = 3.7)
    tryCatch(
      {
        graphics::par(
          mfrow = c(1L, 3L),
          mar = c(4.1, 3.8, 2.3, .7),
          oma = rep(0, 4L),
          mgp = c(2.25, .65, 0),
          tcl = -.22,
          bty = "l"
        )
        labs <- c(J50 = "J50 (%)", J95 = "J95 (%)", D = "Mahalanobis distance")
        for (metric in names(labs)) {
          values <- vapply(
            durations,
            function(day) {
              z <- s[s$Days == day, , drop = FALSE]
              z[[metric]][match(methods, z$Method)]
            },
            numeric(2L)
          )
          top <- if (metric != "D") 100 else max(1, pretty(c(0, values[is.finite(values)]), n = 4L))
          plotted <- values
          plotted[!is.finite(plotted)] <- 0
          centres <- graphics::barplot(
            plotted,
            beside = TRUE,
            col = colors,
            border = NA,
            names.arg = paste0(durations, "-day"),
            ylim = c(0, top * 1.10),
            ylab = labs[[metric]],
            cex.names = .85,
            las = 1,
            main = paste0("(", letters[match(metric, names(labs))], ")")
          )
          graphics::text(
            centres,
            ifelse(is.finite(values), plotted, 0) + top * .035,
            labels = ifelse(
              is.finite(values),
              sprintf(if (metric == "D") "%.2f" else "%.1f", values),
              "NA"
            ),
            cex = .76
          )
          if (metric == "J50") {
            graphics::legend(
              "topright",
              legend = methods,
              fill = colors,
              border = NA,
              bty = "n",
              cex = .79
            )
          }
        }
      },
      finally = grDevices::dev.off()
    )
  }
  writeLines(
    c(
      "REGULARIZED DURATION-SPECIFIC SPLIT-PERIOD CALIBRATION",
      sprintf(
        "All three durations use the same paired August–September record, %d training seasons and %d later selection seasons, and identical outer bootstrap year draws.",
        reference$ntrain,
        reference$ntest
      ),
      "Each duration selects its own joint L-CV, L-skewness and L-kurtosis coefficient triplet by minimum Mahalanobis distance. No component-wise combination of different winning bootstrap samples is used.",
      "Outer resampling repeats coefficient selection and propagates training-anchor, coefficient and precipitation uncertainty. The common bootstrap indices preserve dependence between duration-specific estimates.",
      "The later observed discharge selects the coefficients, so these scores describe calibration rather than independent held-out performance.",
      "The five-day full bootstrap audit is in ../Observed/Regularized_tau_*; the one- and seven-day audits are in the corresponding subdirectories.",
      "No probability distribution is fitted in this ratio-transfer comparison."
    ),
    file.path(out, "Methods.txt")
  )
  message(
    "Regularized duration comparisons use the common ",
    reference$ntrain,
    "/",
    reference$ntest,
    " split and shared outer bootstrap years."
  )
  print(
    scores[scores$Method != "Measured", c("Days", "Method", "FitN", "TestN", "J50", "J95", "D")],
    row.names = FALSE
  )
  invisible(list(scores = scores, coefficients = coefficients, covariance = covariance, years = years))
}

write_duration_coefficients <- function(validation) {
  if (
    !exists("fits", transfer_state, inherits = FALSE) ||
      !all(c("1", "5", "7") %in% names(transfer_state$fits))
  ) {
    stop("Regularized duration calibration must be initialized before coefficient export.")
  }
  out <- do.call(
    rbind,
    lapply(c(1L, 5L, 7L), function(day) {
      fit <- transfer_state$fits[[as.character(day)]]
      data.frame(
        Days = day,
        Ratio = RATIO_NAMES,
        Multiplier = as.numeric(fit$beta),
        N = fit$ntrain,
        First = min(fit$train_years),
        Last = max(fit$train_years),
        TrainingYears = paste(fit$train_years, collapse = " "),
        SelectionN = fit$ntest,
        SelectionYears = paste(fit$test_years, collapse = " "),
        TrainGoat = as.numeric(fit$point$q_train),
        TrainPrecip = as.numeric(fit$point$p_train),
        PrecipVariance = as.numeric(fit$point$train_p_variance),
        Lambda = fit$settings$lambda,
        SelectedBootstrap = fit$point$selected_index,
        SelectionDistance = fit$point$distance,
        CoefficientMethod = "Regularized, joint bootstrap minimum Mahalanobis",
        IndependentValidation = FALSE
      )
    })
  )
  dir.create(file.path(validation, "Duration"), recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(
    out,
    file.path(validation, "Duration", "Duration_shape_coefficients.csv"),
    row.names = FALSE,
    na = ""
  )
  invisible(out)
}

# Climate predictors and the historical comparison ----

screen_catalog <- function(input_root) {
  daily <- utils::read.csv(
    file.path(input_root, "Fresh_Observations/Creston/daily/1142160.csv.gz"),
    colClasses = c(Date = "character")
  )
  if (!all(as.character(daily$ClimateID) == "1142160")) {
    stop("Unexpected station identifier.")
  }
  flow <- read_september_flows(input_root, "08NH004")
  annual <- data.frame(Year = flow$Year, Goat = flow$Min5)
  build_predictors(daily, annual)
}

# Historical screen: four predictor families using the same daily input
# variables as CanDCS-M6. Convert Tmin and Tmax to Kelvin and calculate
# daily mean temperature as (Tmin + Tmax)/2. Sum precipitation and average
# daily temperatures over each consecutive-month interval.
predictor_specification <- function() {
  data.frame(
    Family = c("P", "Tmin", "Tmax", "T"),
    Label = c(
      "total precipitation",
      "mean minimum temperature",
      "mean maximum temperature",
      "mean temperature"
    ),
    PlotLabel = c(
      "Precipitation",
      "Mean minimum temperature (K)",
      "Mean maximum temperature (K)",
      "Mean temperature (K)"
    ),
    Column = c("Precip_mm", "Tmin_C", "Tmax_C", "(Tmin_C + Tmax_C)/2"),
    Aggregation = c("sum", "mean", "mean", "mean"),
    Unit = c("mm", rep("K", 3L)),
    stringsAsFactors = FALSE
  )
}

predictor_count <- function() 78L * nrow(predictor_specification())

predictor_file <- function(kind) {
  suffix <- switch(
    kind,
    scores = "candidate_scores.csv",
    draws = "bootstrap_draws.rds",
    stop("Unknown predictor output kind.")
  )
  paste("Common_record", predictor_count(), suffix, sep = "_")
}
PREDICTOR_SCREEN <- "Climate predictors on the common record"

build_predictors <- function(daily, annual) {
  months <- c(10:12, 1:9)
  spec <- predictor_specification()
  climate_columns <- c(P = "Precip_mm", Tmin = "Tmin_C", Tmax = "Tmax_C")
  stopifnot(
    all(c("Date", unname(climate_columns)) %in% names(daily)),
    all(vapply(daily[unname(climate_columns)], is.numeric, logical(1L))),
    !anyDuplicated(daily$Date),
    !is.unsorted(daily$Date),
    !is.unsorted(annual$Year, strictly = TRUE)
  )
  # Weather records must include every day of a selected calendar month.
  dates <- as.Date(daily$Date)
  monthly_key <- format(dates, "%Y-%m")
  group <- match(monthly_key, unique(monthly_key))
  first <- as.Date(paste0(unique(monthly_key), "-01"))
  next_first <- as.Date(format(first + 32L, "%Y-%m-01"))
  required <- as.integer(next_first - first)
  x <- as.matrix(daily[unname(climate_columns)])
  colnames(x) <- names(climate_columns)
  # Use the same temperature inputs as the CMIP6 archive (tasmin and tasmax).
  # Preserve missing observations: daily mean temperature requires both Tmin and Tmax.
  # Kelvin conversion is applied once, before aggregation and L-moments.
  x[, c("Tmin", "Tmax")] <- x[, c("Tmin", "Tmax"), drop = FALSE] + 273.15
  stopifnot(
    !anyNA(dates),
    !any(is.finite(x[, "P"]) & x[, "P"] < 0),
    !any(is.finite(x[, c("Tmin", "Tmax")]) & x[, c("Tmin", "Tmax")] <= 0),
    !any(is.finite(x[, "Tmin"]) & is.finite(x[, "Tmax"]) & x[, "Tmin"] > x[, "Tmax"])
  )
  x <- cbind(x, T = (x[, "Tmin"] + x[, "Tmax"]) / 2)
  finite <- is.finite(x)
  observed <- rowsum(finite * 1L, group, reorder = FALSE)
  summed <- rowsum(replace(x, !finite, 0), group, reorder = FALSE)
  summed[observed != required] <- NA_real_
  ix <- vapply(
    months,
    function(m) {
      match(sprintf("%04d-%02d", annual$Year - as.integer(m >= 10L), m), unique(monthly_key))
    },
    integer(nrow(annual))
  )
  as_month_matrix <- function(z) {
    matrix(z[ix], nrow = nrow(annual), dimnames = list(annual$Year, month.abb[months]))
  }
  daily_counts <- as_month_matrix(required)
  monthly <- lapply(colnames(x), function(id) as_month_matrix(summed[, id]))
  names(monthly) <- colnames(x)
  # All climate variables and windows compete on identical September flow years.
  common <- Reduce(`&`, lapply(monthly, function(z) rowSums(!is.finite(z)) == 0L))
  common <- common & is.finite(annual$Goat)
  yr <- annual$Year[common]
  if (length(yr) < 10L) {
    stop("Too few complete Goat and Creston water years for chronological halves.")
  }
  windows <- do.call(
    rbind,
    lapply(seq_along(months), function(start) {
      data.frame(StartWY = start, EndWY = seq.int(start, length(months)))
    })
  )
  families <- spec$Family
  pools <- expand.grid(Window = seq_len(nrow(windows)), Family = families, stringsAsFactors = FALSE)
  meta <- data.frame(Family = pools$Family, windows[pools$Window, ], row.names = NULL)
  meta$Duration <- meta$EndWY - meta$StartWY + 1L
  meta$EndsSeptember <- meta$EndWY == length(months)
  meta$StartMonth <- months[meta$StartWY]
  meta$EndMonth <- months[meta$EndWY]
  meta$Predictor <- sprintf("%s_%02d_%02d", meta$Family, meta$StartMonth, meta$EndMonth)
  mon_label <- month.abb[meta$StartMonth]
  multi <- meta$Duration > 1L
  mon_label[multi] <- paste0(mon_label[multi], "–", month.abb[meta$EndMonth[multi]])
  ii <- match(meta$Family, spec$Family)
  meta$Label <- paste(mon_label, spec$Label[ii])
  meta$Unit <- spec$Unit[ii]
  meta$Aggregation <- spec$Aggregation[ii]
  meta$SourceField <- spec$Column[ii]
  # A mask supports month filters in the viewer. Only contiguous masks are built.
  bits <- bitwShiftL(1L, seq_along(months) - 1L)
  meta$Months <- vapply(
    seq_len(nrow(meta)),
    function(i) {
      paste(month.abb[months[meta$StartWY[i]:meta$EndWY[i]]], collapse = ",")
    },
    character(1)
  )
  meta$MonthMask <- vapply(
    seq_len(nrow(meta)),
    function(i) sum(bits[meta$StartWY[i]:meta$EndWY[i]]),
    integer(1)
  )
  meta$Contiguous <- TRUE
  selected <- vapply(
    seq_len(nrow(meta)),
    function(i) {
      mons <- seq.int(meta$StartWY[i], meta$EndWY[i])
      fam <- meta$Family[i]
      z <- monthly[[fam]][common, mons, drop = FALSE]
      aggregation <- meta$Aggregation[i]
      total <- rowSums(z)
      if (aggregation == "sum") {
        return(total)
      }
      if (aggregation != "mean") {
        stop("Unknown predictor aggregation: ", aggregation)
      }
      total / rowSums(daily_counts[common, mons, drop = FALSE])
    },
    numeric(length(yr))
  )
  dimnames(selected) <- list(as.character(yr), meta$Predictor)
  meta <- meta[c(
    "Predictor",
    "Label",
    "Family",
    "Unit",
    "Aggregation",
    "SourceField",
    "MonthMask",
    "Months",
    "StartWY",
    "EndWY",
    "StartMonth",
    "EndMonth",
    "Duration",
    "Contiguous",
    "EndsSeptember"
  )]
  annual <- annual[common, , drop = FALSE]
  n <- nrow(annual)
  half <- ceiling(n / 2L)
  splits <- data.frame(Year = annual$Year, Block = rep(c("Training", "Test"), c(half, n - half)))
  stopifnot(
    identical(rownames(selected), as.character(splits$Year)),
    identical(splits$Year, annual$Year),
    max(splits$Year[splits$Block == "Training"]) < min(splits$Year[splits$Block == "Test"])
  )
  stopifnot(
    nrow(meta) == predictor_count(),
    sum(meta$EndsSeptember) == 12L * nrow(spec),
    all(table(meta$Family) == 78L),
    !anyDuplicated(meta$Predictor),
    all(is.finite(selected)),
    all(selected[, meta$Unit == "K", drop = FALSE] > 0),
    all(selected[, meta$Unit == "mm", drop = FALSE] >= 0)
  )
  list(X = selected, meta = meta, annual = annual, splits = splits)
}

screen_rank <- function(s) {
  for (metric in c("Jaccard50", "Jaccard95", "DistanceToObserved")) {
    value <- if (metric == "DistanceToObserved") s[[metric]] else -s[[metric]]
    suffix <- switch(metric, Jaccard50 = "J50", Jaccard95 = "J95", DistanceToObserved = "Distance")
    ok <- s$Predictor != "GOAT_STATIONARY" & screen_eligible(s)
    r <- rep(NA_integer_, nrow(s))
    r[ok] <- as.integer(rank(value[ok], ties.method = "min"))
    s[[paste0("Rank", suffix, "Admissible")]] <- r
  }
  s
}

screen_eligible <- function(scores) {
  with(
    scores,
    BasicBounds %in% TRUE & is.finite(Jaccard50) & is.finite(Jaccard95) & is.finite(DistanceToObserved)
  )
}

screen_winner <- function(scores) {
  d <- scores[screen_eligible(scores), , drop = FALSE]
  if (!nrow(d)) {
    stop("No theoretically admissible predictor with finite scores on the common record.")
  }
  d[
    order(-d$Jaccard50, -d$Jaccard95, d$DistanceToObserved, d$Predictor, method = "radix")[1L],
    ,
    drop = FALSE
  ]
}

screen_require_precip <- function(winner) {
  if (nrow(winner) != 1L || !identical(as.character(winner$Predictor), "P_08_09")) {
    stop(
      "Common-record Jaccard selection favours ",
      paste(winner$Label, collapse = ", "),
      ". Review the precipitation-specific production model before calibration; no automatic switch.",
      call. = FALSE
    )
  }
  message(
    "Selected predictor on identical common years: ",
    winner$Label,
    ". Full paired record is reserved for subsequent calibration."
  )
  invisible(TRUE)
}

# Verify that Figure 02d(b) is an exact view of the same comparison as 02d(a).
screen_assert_comparison <- function(screen, paired) {
  d <- screen$scores
  w <- screen_winner(d)
  screen_require_precip(w)
  stopifnot(
    nrow(d) == predictor_count(),
    !anyDuplicated(d$Predictor),
    setequal(d$Predictor, screen$meta$Predictor),
    all(d$CoefficientTestDischargeUsed %in% FALSE),
    identical(as.integer(paired$splits$Year), as.integer(screen$splits$Year)),
    identical(as.character(paired$splits$Block), as.character(screen$splits$Block)),
    identical(as.character(paired$held$PredictorID), c("GOAT_OBS", "P_08_09", "GOAT_STATIONARY"))
  )
  tr <- screen$splits$Year[screen$splits$Block == "Training"]
  te <- screen$splits$Year[screen$splits$Block == "Test"]
  stopifnot(
    !anyDuplicated(c(tr, te)),
    max(tr) < min(te),
    all(d$FitN == length(tr)),
    all(d$EvaluateN == length(te)),
    all(d$FitStartYear == min(tr)),
    all(d$FitEndYear == max(tr)),
    all(d$StartYear == min(te)),
    all(d$EndYear == max(te)),
    all(paired$held$NTarget == length(te)),
    all(paired$held$NTrain[2:3] == length(tr))
  )
  same <- function(x, y) {
    isTRUE(all.equal(as.numeric(unlist(x)), as.numeric(unlist(y)), tolerance = 1e-10))
  }
  cov <- c("Cov22", "Cov23", "Cov24", "Cov33", "Cov34", "Cov44")
  p <- paired$held[2L, , drop = FALSE]
  b <- paired$held[3L, , drop = FALSE]
  o <- paired$held[1L, , drop = FALSE]
  stopifnot(
    same(
      p[c("Jaccard50", "Jaccard95", "Distance")],
      w[c("Jaccard50", "Jaccard95", "DistanceToObserved")]
    ),
    same(p[c("Pred2", "Pred3", "Pred4", cov)], w[c("Pred_tau2", "Pred_tau3", "Pred_tau4", cov)]),
    same(o[c("Pred2", "Pred3", "Pred4")], w[c("Obs_tau2", "Obs_tau3", "Obs_tau4")]),
    same(
      b[c("Jaccard50", "Jaccard95", "Distance")],
      screen$stationary[c("Jaccard50", "Jaccard95", "DistanceToObserved")]
    )
  )
  invisible(TRUE)
}

# Verify that the subsequent selected-predictor calibration uses the full paired
# record and does not change the observed precipitation or flow on common years.
screen_assert_full_record <- function(screen, full, screen_dir) {
  common <- utils::read.csv(file.path(screen_dir, "Common_annual_predictor_inputs.csv"))
  i <- match(common$Year, full$Year)
  stopifnot(
    identical(as.integer(common$Year), as.integer(screen$splits$Year)),
    !anyNA(i),
    nrow(full) >= nrow(common),
    isTRUE(all.equal(common$Goat, full$Goat[i], tolerance = 1e-10)),
    isTRUE(all.equal(common$P_08_09, full$P_08_09[i], tolerance = 1e-10))
  )
  invisible(TRUE)
}

predictor_screen_data <- function(input_root, out_dir, settings) {
  dat <- screen_catalog(input_root)
  annual <- dat$annual
  splits <- dat$splits
  meta <- dat$meta
  B <- as.integer(settings$B)
  seed <- as.integer(settings$seed)
  lambda <- 1
  if (!is.null(settings$lambda)) {
    stopifnot(settings$lambda == lambda)
  }
  directions <- integration_directions()
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  write_table <- function(x, name) {
    utils::write.csv(x, file.path(out_dir, paste0(name, ".csv")), row.names = FALSE, na = "")
  }
  train <- which(splits$Block == "Training")
  target <- which(splits$Block == "Test")
  stage <- "Common record"
  stopifnot(identical(c(train, target), seq_len(nrow(annual))))
  bank <- training_bootstrap(annual$Goat[train], annual$Goat[target], B, seed)
  baseline <- training_region(bank$q0[1L, ], bank$stationary_cov, bank, directions)
  rows <- draws <- vector("list", nrow(meta))
  names(draws) <- meta$Predictor
  chosen_transfer <- chosen_geometry <- NULL
  for (j in seq_len(nrow(meta))) {
    id <- meta$Predictor[j]
    a <- training_transfer(dat$X[train, j], dat$X[target, j], bank$q0, bank$train, bank$test, lambda)
    pred <- a$predicted[1L, ]
    beta <- a$beta[1L, ]
    p0 <- a$p0[1L, ]
    # Inadmissible point estimates remain identifiable in the audit/heatmap,
    # but receive no comparison scores and cannot enter the ranking.
    g <- training_region(
      if (a$admissible[1L]) pred else rep(NA_real_, 3L),
      a$covariance,
      bank,
      directions
    )
    if (id == "P_08_09") {
      chosen_transfer <- a
      chosen_geometry <- g
    }
    cov_ok <- !is.null(ratio_region(pred, a$covariance))
    finite <- a$finite[-1L]
    admiss <- a$admissible[-1L]
    issue <- a$issue[1L]
    d <- data.frame(
      Predictor = id,
      FitN = length(train),
      EvaluateN = length(target),
      FitFiniteN = length(train),
      EvalFiniteN = length(target),
      FitStartYear = min(annual$Year[train]),
      FitEndYear = max(annual$Year[train]),
      FitPredictor_tau2 = p0[1],
      FitPredictor_tau3 = p0[2],
      FitPredictor_tau4 = p0[3],
      Rho2 = beta[1],
      Rho3 = beta[2],
      Rho4 = beta[3],
      Pred_tau2 = pred[1],
      Pred_tau3 = pred[2],
      Pred_tau4 = pred[3],
      Obs_tau2 = bank$q1[1, 1],
      Obs_tau3 = bank$q1[1, 2],
      Obs_tau4 = bank$q1[1, 3],
      BasicBounds = !nzchar(issue),
      Jaccard50 = g$jaccard[1],
      Jaccard95 = g$jaccard[2],
      DistanceToObserved = g$distance,
      covariance_fields(a$covariance),
      covariance_fields(a$coefficient_covariance, "BetaCov"),
      FitPredictorLMRatioIssue = lm_ratio_issue(p0),
      EvalPredictorLMRatioIssue = lm_ratio_issue(a$p1[1L, ]),
      LMRatioIssue = issue,
      Reason = if (nzchar(issue)) {
        issue
      } else if (!cov_ok) {
        "Undefined score or singular covariance"
      } else {
        ""
      },
      BootstrapDraws = B,
      FiniteBootstrapDraws = sum(finite),
      AdmissibleBootstrapDraws = sum(admiss),
      RejectedBootstrapDraws = B - sum(admiss),
      CovarianceDraws = sum(admiss),
      FiniteBootstrapPercent = 100 * mean(finite),
      AdmissibleBootstrapPercent = 100 * mean(admiss),
      CoefficientTestDischargeUsed = FALSE,
      TransferMethod = "Training-only regularized anchored difference",
      Lambda = lambda,
      AngularDirections = nrow(directions),
      Stage = stage,
      StartYear = min(annual$Year[target]),
      EndYear = max(annual$Year[target]),
      row.names = NULL
    )
    for (r in 1:3) {
      k <- r + 1L
      b <- a$beta[-1L, r]
      v <- a$variance[1L, r]
      good <- admiss & is.finite(b)
      ci <- if (any(good)) stats::quantile(b[good], c(.025, .975), names = FALSE) else rep(NA_real_, 2L)
      d[[paste0("PrecipOrTemperaturePenaltyVariance", k)]] <- v
      d[[paste0("UncertainDenominator", k)]] <- abs(p0[r]) <= stats::qnorm(.975) * sqrt(v)
      d[[paste0("BetaLower95_", k)]] <- ci[1L]
      d[[paste0("BetaUpper95_", k)]] <- ci[2L]
    }
    rows[[j]] <- d
    draws[[j]] <- list(
      beta = a$beta,
      predicted = a$predicted,
      finite = a$finite,
      admissible = a$admissible
    )
    if (j %% 26L == 0L || j == nrow(meta)) {
      message(
        "Regularized predictor screen (",
        stage,
        "): ",
        j,
        "/",
        nrow(meta),
        " predictors, ",
        B,
        " paired bootstrap draws each."
      )
    }
  }
  z <- do.call(rbind, rows)
  vals <- as.list(as.data.frame(dat$X[c(train, target), , drop = FALSE]))
  z$StageAliasID <- meta$Predictor[match(vals, vals)]
  z <- screen_rank(z)
  reference <- data.frame(
    Stage = stage,
    Jaccard50 = baseline$jaccard[1],
    Jaccard95 = baseline$jaccard[2],
    DistanceToObserved = baseline$distance,
    FitN = length(train),
    EvaluateN = length(target),
    FitStartYear = min(annual$Year[train]),
    FitEndYear = max(annual$Year[train]),
    StartYear = min(annual$Year[target]),
    EndYear = max(annual$Year[target])
  )
  saveRDS(
    list(
      train_years = annual$Year[train],
      test_years = annual$Year[target],
      bank = bank,
      draws = draws,
      lambda = lambda,
      seed = seed,
      screen_id = PREDICTOR_SCREEN,
      ratio_covariance_policy = GOAT_RATIO_COVARIANCE_POLICY
    ),
    file.path(out_dir, predictor_file("draws")),
    compress = "gzip"
  )
  scores <- cbind(z, meta[setdiff(names(meta), "Predictor")], row.names = NULL)
  stationary <- reference
  winner <- screen_winner(scores)
  for (metric in c("Jaccard50", "Jaccard95", "DistanceToObserved")) {
    eligible <- scores[screen_eligible(scores), , drop = FALSE]
    best <- if (metric == "DistanceToObserved") {
      which.min(eligible[[metric]])
    } else {
      which.max(eligible[[metric]])
    }
    message(
      "Common-record screen best by ",
      metric,
      ": ",
      eligible$Label[best],
      " (",
      format(eligible[[metric]][best], digits = 5),
      ")."
    )
  }
  write_table(stationary, "Stationary_reference_scores")
  write_table(meta, "Consecutive_climate_predictors")
  write_table(splits, "Observation_split_years")
  write_table(cbind(annual, as.data.frame(dat$X, check.names = FALSE)), "Common_annual_predictor_inputs")
  utils::write.csv(scores, file.path(out_dir, predictor_file("scores")), row.names = FALSE, na = "")
  write_table(winner, "Selected_predictor")
  # The calibration below assumes that August–September precipitation ranked first.
  screen_require_precip(winner)
  stopifnot(!is.null(chosen_transfer), !is.null(chosen_geometry))
  paired <- screen_comparison(
    annual,
    train,
    target,
    bank,
    chosen_transfer,
    chosen_geometry,
    baseline,
    directions
  )
  write_table(paired$held, "Selected_predictor_common_record_scores")
  screen <- list(
    meta = meta,
    splits = splits,
    scores = scores,
    stationary = stationary,
    winner = winner,
    paired = paired
  )
  screen_assert_comparison(screen, paired)
  writeLines(
    c(
      PREDICTOR_SCREEN,
      sprintf(
        "All %d predictors (78 consecutive monthly intervals for each of four variables) use exactly the same complete water years, chronological halves and paired bootstrap year draws. Both panels of Figure 02d use this identical record and shared uncertainty estimates.",
        predictor_count()
      ),
      "Predictors: total precipitation, mean minimum temperature, mean maximum temperature and mean temperature. Daily precipitation and daily minimum and maximum air temperatures match the available CanDCS-M6 inputs. Daily mean temperature is calculated as (Tmin + Tmax)/2. Temperatures are converted to Kelvin (Celsius + 273.15) before aggregation and estimation of L-moments. Precipitation is summed and each temperature metric is averaged over all days in the selected interval.",
      "All coefficients use early discharge and predictor only; beta=Q0*P0/(P0^2+Var_bootstrap(P0)), lambda=1. Recompute beta and its exact empirical-bootstrap/delta penalty variance in each paired training resample. Transfer=Q0+beta*(P1-P0); resample later predictor ratios without using later discharge in the coefficient or prediction.",
      "Observed later discharge determines the common comparison covariance and scores only. Covariance of predictions and transfer coefficients uses only complete admissible transferred ratio triplets. Inadmissible central predictions are not scored. Rejected draws are counted and are not replaced. No denominator floor, covariance jitter or ratio clipping.",
      "Jaccard compares nominal 50% and 95% joint ellipsoids; Mahalanobis distance uses the same observed covariance for every predictor and stationarity. Temperature L-CV is defined on the Kelvin scale.",
      "Select among admissible candidates with finite scores by maximum J50, then maximum J95, then minimum Mahalanobis distance (predictor ID resolves any remaining exact tie). The selected predictor panel reuses the screen's exact point estimates, covariance and scores. These are coefficient-held-out comparisons, not independent validation after predictor selection.",
      "After selection, August–September precipitation alone uses its complete paired record for split-optimized calibration (Figure 02e) and subsequent projections. The common-record selection results do not use the extra paired years. The rolling width remains half of the full paired precipitation record, not half of the common predictor record."
    ),
    file.path(out_dir, "Discovery_screen_methods.txt")
  )
  screen
}

training_bootstrap <- function(q_train, q_late, B = GOAT_RESAMPLES, seed = 20261211L, indices = NULL) {
  q_train <- as.numeric(q_train)
  q_late <- as.numeric(q_late)
  stopifnot(length(q_train) >= 4L, length(q_late) >= 4L, B >= 4L, all(is.finite(c(q_train, q_late))))
  if (is.null(indices)) {
    indices <- list(
      train = bootstrap_indices(length(q_train), B, seed + 101L),
      test = bootstrap_indices(length(q_late), B, seed + 211L)
    )
  }
  ti <- as.matrix(indices$train)
  li <- as.matrix(indices$test)
  check <- function(x, n) {
    identical(dim(x), c(as.integer(B), as.integer(n))) &&
      !anyNA(x) &&
      all(x == as.integer(x)) &&
      all(x >= 1L & x <= n)
  }
  stopifnot(check(ti, length(q_train)), check(li, length(q_late)))
  q0 <- row_lmoments(rbind(q_train, matrix(q_train[ti], nrow = B)))$tau
  q1 <- row_lmoments(rbind(q_late, matrix(q_late[li], nrow = B)))$tau
  list(
    B = as.integer(B),
    train = ti,
    test = li,
    q0 = q0,
    q1 = q1,
    observed_cov = flow_ratio_region(q_late)$cov,
    stationary_cov = projection_ratio_covariance(q0)
  )
}

# The early discharge and precipitation samples share the same year draws.
# Later discharge is reserved for scoring the predictions.
training_transfer <- function(p_train, p_late, q0, ti, li, lambda = 1) {
  p_train <- as.numeric(p_train)
  p_late <- as.numeric(p_late)
  B <- nrow(ti)
  stopifnot(
    nrow(q0) == B + 1L,
    nrow(li) == B,
    ncol(ti) == length(p_train),
    ncol(li) == length(p_late),
    is.finite(lambda),
    lambda > 0
  )
  training <- bootstrap_ratio_variances(rbind(p_train, matrix(p_train[ti], nrow = B)))
  p0 <- training$tau
  p1 <- row_lmoments(rbind(p_late, matrix(p_late[li], nrow = B)))$tau
  beta <- regularized_beta(q0, p0, training$variance, lambda)
  predicted <- q0 + beta * (p1 - p0)
  predicted[!is.finite(predicted)] <- NA_real_
  finite <- rowSums(is.finite(predicted)) == 3L
  issue <- apply(predicted, 1L, lm_ratio_issue)
  admissible <- finite & !nzchar(issue)
  list(
    beta = beta,
    predicted = predicted,
    p0 = p0,
    p1 = p1,
    variance = training$variance,
    finite = finite,
    admissible = admissible,
    issue = issue,
    covariance = projection_ratio_covariance(predicted, admissible),
    coefficient_covariance = covariance_of_draws(beta[-1L, , drop = FALSE], admissible[-1L])
  )
}

training_region <- function(centre, S, bank, directions) {
  ref <- ratio_region(bank$q1[1L, ], bank$observed_cov)
  if (is.null(ref)) {
    stop("Observed test covariance is not positive definite.")
  }
  region <- ratio_region(centre, S)
  d <- if (all(is.finite(centre))) {
    sqrt(stats::mahalanobis(centre, bank$q1[1L, ], bank$observed_cov))
  } else {
    NA_real_
  }
  if (is.null(region)) {
    return(list(
      distance = d,
      jaccard = rep(NA_real_, 2L),
      observed_volume = rep(NA_real_, 2L),
      other_volume = rep(NA_real_, 2L),
      intersection = rep(NA_real_, 2L),
      union = rep(NA_real_, 2L)
    ))
  }
  c(list(distance = d), region_overlap(ref, region, directions))
}

# Extract selected predictor estimates directly from the shared screen bank.
# No second fit or resampling is performed for Figure 02d(b).
screen_comparison <- function(annual, train, test, bank, t, transfer_geometry, baseline, directions) {
  stopifnot(
    identical(c(train, test), seq_len(nrow(annual))),
    ncol(bank$train) == length(train),
    ncol(bank$test) == length(test)
  )
  centres <- list(bank$q1[1L, ], t$predicted[1L, ], bank$q0[1L, ])
  covs <- list(bank$observed_cov, t$covariance, bank$stationary_cov)
  ids <- c("GOAT_OBS", "P_08_09", "GOAT_STATIONARY")
  labels <- c("Observed Goat", "Aug–Sep precipitation transfer", "Stationary early Goat")
  types <- c("observed", "climate", "stationary")
  held <- do.call(
    rbind,
    lapply(1:3, function(i) {
      centre <- centres[[i]]
      S <- covs[[i]]
      g <- if (i == 2L) {
        transfer_geometry
      } else if (i == 3L) {
        baseline
      } else {
        training_region(centre, S, bank, directions)
      }
      b <- if (i == 2L) t$beta[1L, ] else rep(NA_real_, 3L)
      data.frame(
        Stage = "Common-record predictor evaluation",
        PredictorID = ids[i],
        Predictor = labels[i],
        Type = types[i],
        Variable = if (i == 2L) "P" else NA_character_,
        NTrain = if (i == 1L) NA_integer_ else length(train),
        NTarget = length(test),
        NEstimate = if (i == 3L) length(train) else length(test),
        Rho2 = b[1],
        Rho3 = b[2],
        Rho4 = b[3],
        Pred2 = centre[1],
        Pred3 = centre[2],
        Pred4 = centre[3],
        Obs2 = bank$q1[1, 1],
        Obs3 = bank$q1[1, 2],
        Obs4 = bank$q1[1, 3],
        covariance_fields(S),
        PassBasicDischargeBounds = !nzchar(lm_ratio_issue(centre)),
        LMRatioIssue = lm_ratio_issue(centre),
        SourceLMRatioIssue = if (i == 2L) lm_ratio_issue(t$p1[1, ]) else "",
        Distance = g$distance,
        Jaccard50 = g$jaccard[1],
        Jaccard95 = g$jaccard[2],
        TargetMeasure50 = g$observed_volume[1],
        TargetMeasure95 = g$observed_volume[2],
        EstimateMeasure50 = g$other_volume[1],
        EstimateMeasure95 = g$other_volume[2],
        Intersection50 = g$intersection[1],
        Intersection95 = g$intersection[2],
        Union50 = g$union[1],
        Union95 = g$union[2],
        CoefficientTestDischargeUsed = FALSE,
        BootstrapDraws = bank$B,
        FiniteBootstrapDraws = if (i == 2L) {
          sum(t$finite[-1L])
        } else {
          sum(
            rowSums(is.finite(
              if (i == 1L) bank$q1[-1L, , drop = FALSE] else bank$q0[-1L, , drop = FALSE]
            )) ==
              3L
          )
        },
        AdmissibleBootstrapDraws = if (i == 2L) {
          sum(t$admissible[-1L])
        } else {
          sum(
            !nzchar(apply(
              if (i == 1L) bank$q1[-1L, , drop = FALSE] else bank$q0[-1L, , drop = FALSE],
              1L,
              lm_ratio_issue
            ))
          )
        },
        StartYear = min(annual$Year[test]),
        EndYear = max(annual$Year[test]),
        row.names = NULL
      )
    })
  )
  s <- held[3L, ]
  held$GainVsStationaryJ50 <- held$Jaccard50 - s$Jaccard50
  held$GainVsStationaryJ95 <- held$Jaccard95 - s$Jaccard95
  held$GainVsStationaryDistance <- s$Distance - held$Distance
  splits <- data.frame(
    Year = annual$Year,
    Block = ifelse(seq_len(nrow(annual)) %in% train, "Training", "Test")
  )
  list(held = held, splits = splits)
}

observed_transfer <- function(data_dir, input_root) {
  theory <- utils::read.csv(
    file.path(data_dir, "Ellipsoids", "Population_3D_family_surfaces.csv"),
    stringsAsFactors = FALSE
  )
  annual <- observed_paired_seasons(input_root)
  settings <- if (exists("settings", transfer_state, inherits = FALSE)) {
    transfer_state$settings
  } else {
    list(B = GOAT_RESAMPLES, candidates = GOAT_RESAMPLES, lambda = 1, seed = 20261211L)
  }
  if (
    exists("fits", transfer_state, inherits = FALSE) &&
      !is.null(transfer_state$fits[["5"]])
  ) {
    fit <- transfer_state$fits[["5"]]
    stopifnot(isTRUE(all.equal(
      fit$annual[c("Year", "Goat", "P_08_09")],
      annual[c("Year", "Goat", "P_08_09")],
      check.attributes = FALSE
    )))
  } else {
    fit <- cached_transfer(
      annual,
      B = settings$B,
      candidates = settings$candidates,
      lambda = if (is.null(settings$lambda)) 1 else settings$lambda,
      seed = settings$seed
    )
  }
  held <- transfer_scores(fit)
  splits <- data.frame(
    Year = annual$Year,
    Block = ifelse(annual$Year %in% fit$train_years, "Training", "Selection")
  )
  out <- file.path(data_dir, "Observed")
  selected <- write_transfer_results(fit, out)
  utils::write.csv(held, file.path(out, "Paired_50_50_reference_scores.csv"), row.names = FALSE, na = "")
  co <- data.frame(
    Design = "Paired chronological 50/50 selection",
    PredictorID = "P_08_09",
    Predictor = "Aug–Sep total precipitation",
    Variable = "P",
    StartMonth = 8L,
    EndMonth = 9L,
    NTrain = fit$ntrain,
    StartYear = min(fit$train_years),
    EndYear = max(fit$train_years),
    PredictorTau2 = fit$point$p_train[1L],
    PredictorTau3 = fit$point$p_train[2L],
    PredictorTau4 = fit$point$p_train[3L],
    GoatTau2 = fit$point$q_train[1L],
    GoatTau3 = fit$point$q_train[2L],
    GoatTau4 = fit$point$q_train[3L],
    Rho2 = fit$beta[1L],
    Rho3 = fit$beta[2L],
    Rho4 = fit$beta[3L],
    Estimable = TRUE,
    Lambda = fit$settings$lambda,
    SelectedBootstrap = fit$point$selected_index,
    SelectionDistance = fit$point$distance,
    IndependentValidation = FALSE
  )
  utils::write.csv(
    co,
    file.path(out, "Paired_50_50_precipitation_transfer_coefficients.csv"),
    row.names = FALSE,
    na = ""
  )
  utils::write.csv(
    cbind(annual, Block = splits$Block),
    file.path(out, "Paired_50_50_annual_inputs_and_splits.csv"),
    row.names = FALSE,
    na = ""
  )
  list(held = held, splits = splits, theory = theory, fit = fit, coefficients = selected)
}

regions_from_annual_data <- function(annual, years) {
  needed <- c("Year", "Series", "Model", "Scenario", "Realization", "Value")
  stopifnot(
    all(needed %in% names(annual)),
    !anyDuplicated(annual[c("Year", "Series")]),
    !anyNA(annual$Year),
    !anyNA(annual$Series)
  )
  years <- sort(unique(as.integer(years)))
  if (length(years) < 5L || anyNA(years)) {
    stop("Insufficient shared seasons.")
  }
  ids <- unique(as.character(annual$Series))
  if (!"Observed" %in% ids) {
    stop('The measured reference must have Series="Observed".')
  }
  ids <- c("Observed", setdiff(ids, "Observed"))
  annual <- annual[annual$Year %in% years, , drop = FALSE]
  parts <- lapply(ids, function(id) {
    x <- annual[annual$Series == id, , drop = FALSE]
    if (!identical(sort(as.integer(x$Year)), years) || !all(is.finite(x$Value))) {
      stop("Incomplete common-year comparison for ", id)
    }
    if (nrow(unique(x[c("Model", "Scenario", "Realization")])) != 1L) {
      stop("Conflicting model/realization identity for ", id)
    }
    x[match(years, x$Year), , drop = FALSE]
  })
  names(parts) <- ids
  regions <- lapply(parts, function(x) predictor_ratio_statistics(x$Value))
  observed <- regions[["Observed"]]
  ellipsoids <- lapply(regions, function(r) ratio_region(r$center, r$cov))
  if (any(vapply(ellipsoids, is.null, logical(1)))) {
    stop("Non-estimable L-ratio sampling covariance.")
  }
  directions <- integration_directions()
  scores <- do.call(
    rbind,
    lapply(ids, function(id) {
      r <- regions[[id]]
      x <- parts[[id]]
      c3 <- r$center
      S <- r$cov
      ov <- region_overlap(ellipsoids[["Observed"]], ellipsoids[[id]], directions)
      distance <- sqrt(stats::mahalanobis(c3, observed$center, observed$cov))
      data.frame(
        Series = id,
        Model = x$Model[1],
        Scenario = x$Scenario[1],
        Realization = x$Realization[1],
        N = length(years),
        First = min(years),
        Last = max(years),
        L1 = mean(x$Value),
        LCV = c3[1],
        Lskew = c3[2],
        Lkurt = c3[3],
        Cov22 = S[1, 1],
        Cov23 = S[1, 2],
        Cov24 = S[1, 3],
        Cov33 = S[2, 2],
        Cov34 = S[2, 3],
        Cov44 = S[3, 3],
        J50 = ov$jaccard[1],
        J95 = ov$jaccard[2],
        D = unname(distance),
        ValidLMRatios = valid_ratios(c3),
        LMRatioIssue = lm_ratio_issue(c3),
        row.names = NULL
      )
    })
  )
  annual <- do.call(rbind, parts)
  rownames(annual) <- rownames(scores) <- NULL
  list(annual = annual, years = years, regions = regions, scores = scores)
}

ratio3d_data <- function(precip, flow, weather) {
  compare <- function(x, z, comp, period) {
    stats <- regions_from_annual_data(x, z)$scores
    data.frame(Comparison = comp, Period = period, stats, check.names = FALSE)
  }
  climate_years <- precip$Year[precip$Series == "Observed" & is.finite(precip$Value)]
  flow_years <- flow$Year[flow$Series == "Observed" & is.finite(flow$Value)]
  years <- sort(intersect(climate_years, flow_years))
  if (length(years) < 10L || anyDuplicated(weather$Year)) {
    stop("Insufficient common seasons or duplicate weather-driven years.")
  }
  mid <- length(years) %/% 2L
  periods <- list(Early = head(years, mid), Late = tail(years, length(years) - mid))
  weather_min <- weather$VIC[match(years, weather$Year)]
  if (any(!is.finite(weather_min) | weather_min < 0)) {
    stop("Incomplete weather-driven VIC record.")
  }
  vars <- c("Year", "Series", "Model", "Scenario", "Realization", "Value")
  flow_with_weather <- rbind(
    flow[vars],
    data.frame(
      Year = years,
      Series = "PNWNAmet",
      Model = "PNWNAmet",
      Scenario = "weather",
      Realization = "",
      Value = weather_min
    )
  )
  climate_scores <- do.call(
    rbind,
    lapply(names(periods), function(p) compare(precip, periods[[p]], "Climate_common", p))
  )
  flow_scores <- do.call(
    rbind,
    lapply(names(periods), function(p) compare(flow_with_weather, periods[[p]], "Flow_common", p))
  )
  transfer <- cross_period_transfer(precip, flow, weather)
  display <- function(method, column) {
    ref <- transfer$scores[transfer$scores$Method == "Observed Goat", ]
    model <- transfer$scores[transfer$scores$Method == method, ]
    stopifnot(nrow(ref) == 1L, nrow(model) == 18L, all(ref$N == length(periods$Late)))
    r <- rbind(ref, model)
    data.frame(Comparison = "Held_out_Goat", Period = column, r, check.names = FALSE)
  }
  methods <- rbind(display("Raw VIC flow", "Early"), display("GCM precipitation transfer", "Late"))
  plotcols <- c(
    "Comparison",
    "Period",
    "Series",
    "Model",
    "Scenario",
    "Realization",
    "N",
    "First",
    "Last",
    "LCV",
    "Lskew",
    "Lkurt",
    "Cov22",
    "Cov23",
    "Cov24",
    "Cov33",
    "Cov34",
    "Cov44",
    "J50",
    "J95",
    "D"
  )
  scores <- rbind(climate_scores[plotcols], flow_scores[plotcols], methods[plotcols])
  scores$Column <- ifelse(
    scores$Comparison == "Held_out_Goat",
    ifelse(scores$Period == "Early", "Raw VIC", "Precipitation transfer"),
    scores$Period
  )
  stopifnot(!anyDuplicated(scores[c("Comparison", "Column", "Series")]))
  list(
    scores = scores,
    years = data.frame(
      Period = rep(names(periods), lengths(periods)),
      Year = unlist(periods, use.names = FALSE)
    ),
    transfer = transfer,
    raw_scores = rbind(climate_scores, flow_scores)
  )
}

# Goodness of fit and observed shortfall frequencies ----

PD <- c("GEV", "GNO", "GPA", "GLO", "PE3")
GOF <- c("KS", "ChiSquare", "CvM", "AD", "ADL", "Low_D6", "LogLik")
GOF_LABEL <- c(
  KS = "KS",
  ChiSquare = "Chi-square",
  CvM = "CvM",
  AD = "AD",
  ADL = "Lower-tail AD",
  Low_D6 = "Lower-tail D6",
  LogLik = "Log-likelihood"
)
CDF_EPS <- 1e-5 # Das (2026), Section 2.2. Only CvM/AD/ADL use the clipping.
SHORTFALL <- 2.7 # m³/s, used for the fitted shortfall probability

make_surfaces <- function(o) family_nodes(step = o$curve_step)[PD]

# Bounds apply when evaluating the fitted distribution at each observation.
fit_bounds <- function(p, family) {
  a <- as.numeric(p$para)
  loc <- a[1]
  scale <- a[2]
  k <- a[3]
  lo <- -Inf
  hi <- Inf
  if (family == "GPA") {
    lo <- loc
  }
  if (family == "PE3" && k > 0) {
    lo <- loc - 2 * scale / k
  }
  if (family %in% c("GEV", "GNO", "GLO") && k < 0) {
    lo <- loc + scale / k
  }
  if (family %in% c("GEV", "GNO", "GLO", "GPA") && k > 0) {
    hi <- loc + scale / k
  }
  if (family == "PE3" && k < 0) {
    hi <- loc - 2 * scale / k
  }
  c(lo, hi)
}

# For KS and chi-square, observations outside the support have CDF 0 or 1.
fit_cdf <- function(x, p, bounds) {
  u <- suppressWarnings(tryCatch(as.numeric(lmomco::par2cdf(x, p)), error = function(e) {
    rep(NA_real_, length(x))
  }))
  if (length(u) != length(x)) {
    u <- rep(NA_real_, length(x))
  }
  u[x <= bounds[1]] <- 0
  u[x >= bounds[2]] <- 1
  if (any(!is.finite(u)) || any(u < -1e-10 | u > 1 + 1e-10)) {
    return(rep(NA_real_, length(x)))
  }
  pmin(1, pmax(0, u))
}

# EDF criteria: Das (2026), eqs. 1 and 3; ADL is the reflected form of
# his upper-tail eq. 2, equivalent to Luceno (2006), Table 2, ADL.
# KS is the standard two-sided supremum (Vivekanandan 2025, section 2.2).
# Pearson chi-square uses floor(n/5) equal-probability bins (7 at n=36),
# chosen in advance; every bin has expected count n/k, at least 5.
edf_scores <- function(u) {
  n <- length(u)
  if (n < 5L || any(!is.finite(u)) || any(u < 0 | u > 1) || any(diff(u) < -1e-12)) {
    return(setNames(rep(NA_real_, 5L), GOF[1:5]))
  }
  u <- sort(u)
  # Only the statistics enter the rankings. Ties affect the KS p-value.
  ks <- suppressWarnings(stats::ks.test(u, "punif", exact = FALSE)$statistic)
  k <- n %/% 5L
  bins <- findInterval(u, seq(0, 1, length.out = k + 1L), all.inside = TRUE)
  counts <- tabulate(bins, nbins = k)
  chi <- if (k == 1L) 0 else stats::chisq.test(counts)$statistic

  v <- pmax(CDF_EPS, pmin(1 - CDF_EPS, u))
  cvm <- goftest::cvm.test(v)$statistic
  ad <- goftest::ad.test(v)$statistic
  # Lower-tail Anderson–Darling, Luceno (2006), Table 2.
  w <- (2 * seq_len(n) - 1) / n
  adl <- -1.5 * n + 2 * sum(v) - sum(w * log(v))
  setNames(as.numeric(c(ks, chi, cvm, max(0, ad), max(0, adl))), GOF[1:5])
}

# Vivekanandan (2025), eq. 5, adapted from six largest to six smallest
# observations; observed order statistics and Weibull positions i/(n+1).
low_d6_stat <- function(x, p) {
  n <- length(x)
  m <- min(n, 6L)
  q <- suppressWarnings(tryCatch(
    as.numeric(lmomco::par2qua(seq_len(m) / (n + 1), p)),
    error = function(e) numeric()
  ))
  if (length(q) != m || any(!is.finite(q)) || mean(x) <= 0) {
    return(NA_real_)
  }
  sum(abs(sort(x)[seq_len(m)] - q)) / mean(x)
}

# Das (2026), eq. 4. Evaluate the log likelihood at the L-moment fit.
# estimation, AIC, or BIC. A zero density is a genuine worst likelihood (-Inf),
# not a missing score. A singular infinite density or failed computation is NA.
loglik_stat <- function(x, p, bounds) {
  if (any(x < bounds[1] | x > bounds[2])) {
    return(list(value = -Inf, status = "Outside fitted support"))
  }
  v <- suppressWarnings(tryCatch(as.numeric(lmomco::par2pdf(x, p)), error = function(e) numeric()))
  if (length(v) != length(x) || anyNA(v) || any(v < 0)) {
    return(list(value = NA_real_, status = "Density calculation failed"))
  }
  if (any(is.infinite(v))) {
    return(list(value = NA_real_, status = "Singular endpoint density"))
  }
  if (any(v == 0)) {
    return(list(value = -Inf, status = "Zero density"))
  }
  list(value = sum(log(v)), status = "Finite")
}

# Compare the fit statistics. The same observations were used to estimate the parameters.

score_fit <- function(x, p, family) {
  if (is.null(p)) {
    return(c(
      as.list(stats::setNames(rep(NA_real_, length(GOF)), GOF)),
      list(
        OutsideSupport = NA_integer_,
        CDFClipped = NA_integer_,
        LogLikStatus = "Fit failed",
        F_2p7 = NA_real_
      )
    ))
  }
  x <- sort(x)
  bounds <- fit_bounds(p, family)
  u <- fit_cdf(x, p, bounds)
  ll <- loglik_stat(x, p, bounds)
  metrics <- c(edf_scores(u), Low_D6 = low_d6_stat(x, p), LogLik = ll$value)
  c(
    as.list(metrics),
    list(
      OutsideSupport = sum(x < bounds[1] | x > bounds[2]),
      CDFClipped = if (anyNA(u)) NA_integer_ else sum(u < CDF_EPS | u > 1 - CDF_EPS),
      LogLikStatus = ll$status,
      F_2p7 = fit_cdf(SHORTFALL, p, bounds)
    )
  )
}

# Compare scores without subtracting two infinities. A score of -Inf for
# LogLik remains evaluable against any finite likelihood. Return -1 when B is
# preferred, +1 when A is preferred, 0 for ties, NA for numerical failures.
loss_score <- function(x, metric) if (metric == "LogLik") -x else x

valid_score <- function(x, metric) !is.na(x) & (is.finite(x) | (metric == "LogLik" & x == -Inf))

compare_score <- function(a, b, metric, tol) {
  if (!valid_score(a, metric) || !valid_score(b, metric)) {
    return(NA_integer_)
  }
  a <- loss_score(a, metric)
  b <- loss_score(b, metric)
  if (a == b || (is.finite(a) && is.finite(b) && abs(b - a) <= tol)) {
    return(0L)
  }
  if (b > a) 1L else -1L
}

# Mahalanobis distance selects the family. The other statistics assess agreement.
score_observed_window <- function(a, idx, o, surfaces) {
  d <- a[idx, , drop = FALSE]
  stopifnot(nrow(d) == o$window, all(diff(d$Year) > 0))
  x <- as.numeric(d$SepMin5_m3s)
  stat <- flow_ratio_statistics(x)
  issue <- lm_ratio_issue(stat$tau)
  # Sampling error can place observed ratios outside the population bounds.

  if (nzchar(issue)) {
    warning(
      "Observed GOF window ",
      min(d$Year),
      "-",
      max(d$Year),
      ": ",
      issue,
      "; retaining the empirical estimate for comparison.",
      call. = FALSE
    )
  }
  prof <- distance_to_families(unname(stat$tau), stat$S, surfaces)
  dd <- vapply(prof, `[[`, numeric(1), "D")
  critical <- stats::qchisq(c(.5, .95), df = 3)
  selected <- PD[which.min(dd)]
  touch50 <- dd^2 <= critical[1L] + 1e-10
  touch95 <- dd^2 <= critical[2L] + 1e-10
  status <- if (any(touch50)) {
    "Intersects nominal 50% joint region"
  } else {
    "Nearest; outside nominal 50% joint region"
  }
  L <- stats::setNames(stat$L, paste0("L", 1:4))
  pp <- stats::setNames(lapply(PD, function(f) fit_family(L, f)), PD)
  diagnostics <- do.call(
    rbind,
    lapply(PD, function(f) as.data.frame(score_fit(x, pp[[f]], f), stringsAsFactors = FALSE))
  )
  fitted_params <- t(vapply(
    pp,
    function(p) if (is.null(p)) rep(NA_real_, 3L) else as.numeric(p$para),
    numeric(3L)
  ))
  bounds <- t(vapply(
    PD,
    function(f) if (is.null(pp[[f]])) c(NA_real_, NA_real_) else fit_bounds(pp[[f]], f),
    numeric(2L)
  ))
  fit_ok <- vapply(pp, function(p) !is.null(p), logical(1))
  nearest <- t(vapply(prof, `[[`, numeric(3L), "point"))
  fam <- data.frame(
    FirstYear = min(d$Year),
    LastYear = max(d$Year),
    n = nrow(d),
    Years = paste(d$Year, collapse = " "),
    Family = PD,
    FitMethod = "Conventional L-moments",
    D = unname(dd),
    D2 = unname(dd^2),
    Intersects50 = unname(touch50),
    Intersects95 = unname(touch95),
    FitValid = unname(fit_ok),
    Selected = PD == selected,
    ValidLMRatios = !nzchar(issue),
    LMRatioIssue = issue,
    diagnostics,
    EmpiricalF_2p7 = mean(x < SHORTFALL),
    tau2 = unname(stat$tau[1L]),
    tau3 = unname(stat$tau[2L]),
    tau4 = unname(stat$tau[3L]),
    L1 = unname(L[1L]),
    NearestTau2 = nearest[, 1L],
    NearestTau3 = nearest[, 2L],
    NearestTau4 = nearest[, 3L],
    Location = fitted_params[, 1L],
    Scale = fitted_params[, 2L],
    Shape = fitted_params[, 3L],
    LowerSupport = bounds[, 1L],
    UpperSupport = bounds[, 2L],
    SelectionStatus = status,
    row.names = NULL
  )
  list(families = fam, cov = stat$S, annual = d, selected = selected)
}

# Every unordered family pair in each window; each metric retains its own
# denominator, ties, invalid fits, and the correct orientation for likelihood.
comparison_pairs <- function(fam, o) {
  all_pairs <- utils::combn(PD, 2L, simplify = FALSE)
  windows <- sort(unique(fam$FirstYear))
  out <- vector("list", length(windows) * length(all_pairs) * length(GOF))
  k <- 0L
  for (w in windows) {
    z <- fam[fam$FirstYear == w, , drop = FALSE]
    for (p in all_pairs) {
      a <- z[z$Family == p[1L], , drop = FALSE]
      b <- z[z$Family == p[2L], , drop = FALSE]
      for (metric in GOF) {
        k <- k + 1L
        delta_d <- b$D - a$D
        direction <- compare_score(a[[metric]], b[[metric]], metric, o$tie_tol)
        comparable <- is.finite(delta_d) && !is.na(direction)
        d_tied <- comparable && abs(delta_d) <= o$tie_tol
        g_tied <- comparable && direction == 0L
        agree <- if (!comparable || d_tied || g_tied) NA else sign(delta_d) == direction
        out[[k]] <- data.frame(
          FirstYear = w,
          LastYear = a$LastYear,
          n = a$n,
          FamilyA = p[1L],
          FamilyB = p[2L],
          Metric = metric,
          D_A = a$D,
          D_B = b$D,
          GOF_A = a[[metric]],
          GOF_B = b[[metric]],
          DeltaD_B_minus_A = delta_d,
          AbsoluteDistanceGap = abs(delta_d),
          DeltaGOF_B_minus_A = b[[metric]] - a[[metric]],
          DeltaLoss_B_minus_A = loss_score(b[[metric]], metric) - loss_score(a[[metric]], metric),
          Comparable = comparable,
          DistanceTie = d_tied,
          GOFTie = g_tied,
          Agree = agree
        )
      }
    }
  }
  do.call(rbind, out)
}

summarize_concordance <- function(pairs) {
  do.call(
    rbind,
    lapply(GOF, function(metric) {
      z <- pairs[pairs$Metric == metric, , drop = FALSE]
      usable <- !is.na(z$Agree)
      wins <- sum(z$Agree[usable])
      losses <- sum(!z$Agree[usable])
      data.frame(
        Metric = metric,
        TotalPairs = nrow(z),
        Evaluated = sum(usable),
        Agreement = wins,
        Disagreement = losses,
        Ties = sum(z$Comparable & (z$DistanceTie | z$GOFTie)),
        Invalid = sum(!z$Comparable),
        AgreementPct = if (any(usable)) 100 * wins / sum(usable) else NA_real_
      )
    })
  )
}

summarize_by_gap <- function(pairs) {
  bins <- c("<0.3", "0.3-0.7", ">=0.7")
  pairs$GapBin <- cut(
    pairs$AbsoluteDistanceGap,
    breaks = c(-Inf, .3, .7, Inf),
    labels = bins,
    right = FALSE
  )
  do.call(
    rbind,
    lapply(GOF, function(metric) {
      do.call(
        rbind,
        lapply(bins, function(g) {
          z <- pairs[pairs$Metric == metric & !is.na(pairs$GapBin) & pairs$GapBin == g, , drop = FALSE]
          ok <- !is.na(z$Agree)
          data.frame(
            Metric = metric,
            DistanceGap = g,
            Total = nrow(z),
            Evaluated = sum(ok),
            Agreed = sum(z$Agree[ok]),
            AgreementPct = if (any(ok)) 100 * mean(z$Agree[ok]) else NA_real_
          )
        })
      )
    })
  )
}

# All eight criteria have equal status. Rank each family on each window.
# Average ranks for ties, including tied -Inf log likelihoods (worst).
# Complete five-family windows only; missing fits are not promoted to good ranks.
CRITERIA <- c("D", GOF)
CRITERION_LABEL <- c(D = "Mahalanobis", GOF_LABEL)
CRITERION_SHORT <- c(
  D = "Mahal.",
  KS = "KS",
  ChiSquare = "Chi-sq.",
  CvM = "CvM",
  AD = "AD",
  ADL = "ADL",
  Low_D6 = "D6",
  LogLik = "LogLik"
)

rank_comparison <- function(fam, o) {
  rows <- list()
  pair_rows <- list()
  family_pairs <- utils::combn(PD, 2L, simplify = FALSE)
  for (yr in sort(unique(fam$FirstYear))) {
    z <- fam[fam$FirstYear == yr, , drop = FALSE]
    stopifnot(nrow(z) == length(PD), setequal(z$Family, PD), !anyDuplicated(z$Family))
    z <- z[match(PD, z$Family), , drop = FALSE]
    for (m in CRITERIA) {
      sc <- z[[m]]
      complete <- all(valid_score(sc, m))
      ranks <- rep(NA_real_, length(PD))
      if (complete) {
        for (i in seq_along(PD)) {
          direction <- vapply(
            seq_along(PD),
            function(j) compare_score(sc[i], sc[j], m, o$tie_tol),
            integer(1)
          )
          ranks[i] <- 1 + sum(direction == -1L) + .5 * (sum(direction == 0L) - 1L)
        }
        stopifnot(abs(sum(ranks) - sum(seq_along(PD))) < 1e-8)
      }
      rows[[length(rows) + 1L]] <- data.frame(
        FirstYear = yr,
        LastYear = z$LastYear[1],
        Family = PD,
        Criterion = m,
        Score = sc,
        Rank = ranks,
        Complete = complete,
        stringsAsFactors = FALSE
      )
    }
    for (p in family_pairs) {
      a <- z[match(p[1], z$Family), ]
      b <- z[match(p[2], z$Family), ]
      signs <- vapply(CRITERIA, function(m) compare_score(a[[m]], b[[m]], m, o$tie_tol), integer(1))
      pair_rows[[length(pair_rows) + 1L]] <- data.frame(
        FirstYear = yr,
        LastYear = z$LastYear[1],
        FamilyA = p[1],
        FamilyB = p[2],
        as.list(signs),
        check.names = FALSE
      )
    }
  }
  ranks <- do.call(rbind, rows)
  rownames(ranks) <- NULL
  directions <- do.call(rbind, pair_rows)
  rownames(directions) <- NULL
  # Use the same set of complete windows for all aggregate mean ranks.
  complete_years <- sort(unique(ranks$FirstYear))
  complete_years <- complete_years[vapply(
    complete_years,
    function(y) all(ranks$Complete[ranks$FirstYear == y]),
    logical(1)
  )]
  use <- ranks[ranks$FirstYear %in% complete_years, , drop = FALSE]
  M <- matrix(NA_real_, length(CRITERIA), length(PD), dimnames = list(CRITERIA, PD))
  mean_rows <- list()
  for (m in CRITERIA) {
    for (f in PD) {
      v <- use$Rank[use$Criterion == m & use$Family == f]
      if (length(v)) {
        M[m, f] <- mean(v)
      }
      mean_rows[[length(mean_rows) + 1L]] <- data.frame(
        Criterion = m,
        Family = f,
        MeanRank = M[m, f],
        CompleteWindows = length(v)
      )
    }
  }
  mean_rank <- do.call(rbind, mean_rows)
  mean_rank$OverallRank <- ave(mean_rank$MeanRank, mean_rank$Criterion, FUN = function(v) {
    rank(v, ties.method = "average", na.last = "keep")
  })
  # Symmetric rank concordance: each family pair is compared under two criteria.
  # Skip pairs that are tied or missing in either ranking.
  A <- N <- matrix(NA_real_, length(CRITERIA), length(CRITERIA), dimnames = list(CRITERIA, CRITERIA))
  summary <- list()
  for (m in CRITERIA) {
    for (k in CRITERIA) {
      a <- directions[[m]]
      b <- directions[[k]]
      comparable <- !is.na(a) & !is.na(b)
      evaluated <- comparable & a != 0L & b != 0L
      total <- sum(evaluated)
      agreed <- sum(a[evaluated] == b[evaluated])
      N[m, k] <- total
      A[m, k] <- if (total > 0) 100 * agreed / total else NA_real_
      summary[[length(summary) + 1L]] <- data.frame(
        CriterionA = m,
        CriterionB = k,
        TotalPairs = length(a),
        Evaluated = total,
        Agreement = agreed,
        Disagreement = total - agreed,
        Ties = sum(comparable & (a == 0L | b == 0L)),
        Invalid = sum(!comparable),
        AgreementPct = A[m, k]
      )
    }
  }
  stopifnot(isTRUE(all.equal(A, t(A))), isTRUE(all.equal(N, t(N))))
  list(
    ranks = ranks,
    mean_rank = mean_rank,
    mean_matrix = M,
    agreement = A,
    evaluated = N,
    agreement_summary = do.call(rbind, summary),
    directions = directions,
    complete_years = complete_years
  )
}

# Monochrome publication-style table panels. Each cell gives the underlying
# statistic rather than an inferred accuracy or percentage loss.
plot_gof_comparison <- function(rank_result, gap_sum, rank_pdf, distance_gap_pdf) {
  pdf <- rank_pdf
  paper_pdf(pdf, width = 13.0, height = 6.7, pointsize = 12)
  tryCatch(
    {
      graphics::layout(matrix(c(1, 2), 1L, 2L), widths = c(1, 1.32))
      graphics::par(
        mar = c(1.8, 8.3, 4.5, 1.0),
        family = paper_font(),
        las = 1,
        mgp = c(1.5, .35, 0),
        tcl = 0,
        xaxs = "i",
        yaxs = "i"
      )
      draw_matrix <- function(M, row_labels, col_labels, title, rank = FALSE) {
        nr <- nrow(M)
        nc <- ncol(M)
        graphics::plot.new()
        graphics::plot.window(xlim = c(.5, nc + .5), ylim = c(nr + .5, .5), xaxs = "i", yaxs = "i")
        for (i in seq_len(nr)) {
          for (j in seq_len(nc)) {
            v <- M[i, j]
            # Darker cells: smaller mean ranks, or higher agreement.
            shade <- if (!is.finite(v)) {
              1
            } else if (rank) {
              .25 + .73 * (v - 1) / 4
            } else {
              .98 - .67 * pmax(0, pmin(1, (v - 50) / 50))
            }
            shade <- max(.20, min(1, shade))
            graphics::rect(
              j - .5,
              i - .5,
              j + .5,
              i + .5,
              col = grDevices::gray(shade),
              border = "gray72",
              lwd = .55
            )
            label <- if (!is.finite(v)) {
              "NA"
            } else if (rank) {
              sprintf("%.2f", v)
            } else {
              sprintf("%.1f", v)
            }
            winner <- rank && is.finite(v) && v <= min(M[i, ], na.rm = TRUE) + 1e-10
            graphics::text(
              j,
              i,
              label,
              cex = .91,
              col = if (shade < .56) "white" else "black",
              font = if (winner) 2L else 1L
            )
          }
        }
        graphics::axis(
          2,
          at = seq_len(nr),
          labels = row_labels,
          las = 1,
          tick = FALSE,
          cex.axis = .90,
          line = 0
        )
        graphics::axis(
          3,
          at = seq_len(nc),
          labels = col_labels,
          las = 1,
          tick = FALSE,
          cex.axis = .88,
          line = 0
        )
        graphics::mtext(title, 3, line = 2.3, cex = 1.10, font = 2)
        graphics::box(lwd = .65)
      }
      draw_matrix(
        rank_result$mean_matrix,
        unname(CRITERION_LABEL[CRITERIA]),
        PD,
        "(a) Mean family rank",
        rank = TRUE
      )
      graphics::mtext(
        sprintf("%d common windows; 1 = highest ranked", length(rank_result$complete_years)),
        1,
        line = .75,
        cex = .79
      )
      draw_matrix(
        rank_result$agreement,
        unname(CRITERION_LABEL[CRITERIA]),
        unname(CRITERION_SHORT[CRITERIA]),
        "(b) Pairwise rank agreement (%)"
      )
      graphics::mtext("Ties and invalid pairs excluded", 1, line = .75, cex = .79)
    },
    finally = grDevices::dev.off()
  )

  # Distance categories and direct percentages for the paper.
  paper_gap_figure(gap_sum, distance_gap_pdf)
  invisible(pdf)
}

write_gof_comparison <- function(fam, o, out, rank_pdf, distance_gap_pdf) {
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  pairs <- comparison_pairs(fam, o)
  pair_sum <- summarize_concordance(pairs)
  gap_sum <- summarize_by_gap(pairs)
  ranks <- rank_comparison(fam, o)

  stopifnot(
    isTRUE(all.equal(unname(ranks$agreement["D", GOF]), pair_sum$AgreementPct, tolerance = 1e-10)),
    all(ranks$evaluated["D", GOF] == pair_sum$Evaluated)
  )
  utils::write.csv(
    fam,
    file.path(out, "Rolling_calibration_window_Family_Metrics.csv"),
    row.names = FALSE
  )
  utils::write.csv(pairs, file.path(out, "Pairwise_Mahalanobis_GOF.csv"), row.names = FALSE)
  utils::write.csv(pair_sum, file.path(out, "Pairwise_Concordance_Summary.csv"), row.names = FALSE)
  utils::write.csv(gap_sum, file.path(out, "Concordance_by_Distance_Gap.csv"), row.names = FALSE)
  utils::write.csv(
    ranks$ranks,
    file.path(out, "Window_Family_Ranks_All_Criteria.csv"),
    row.names = FALSE
  )
  utils::write.csv(
    ranks$mean_rank,
    file.path(out, "Mean_Family_Ranks_All_Criteria.csv"),
    row.names = FALSE
  )
  utils::write.csv(ranks$mean_matrix, file.path(out, "Mean_Rank_Matrix.csv"))
  utils::write.csv(ranks$agreement, file.path(out, "Criterion_Rank_Agreement_Matrix.csv"))
  utils::write.csv(ranks$evaluated, file.path(out, "Criterion_Rank_Agreement_Denominators.csv"))
  utils::write.csv(
    ranks$agreement_summary,
    file.path(out, "Criterion_Rank_Agreement_Summary.csv"),
    row.names = FALSE
  )
  utils::write.csv(
    ranks$directions,
    file.path(out, "Window_Family_Pair_Preferences.csv"),
    row.names = FALSE
  )
  utils::write.csv(
    data.frame(FirstYear = ranks$complete_years),
    file.path(out, "Mean_Rank_Common_Windows.csv"),
    row.names = FALSE
  )
  report <- plot_gof_comparison(ranks, gap_sum, rank_pdf, distance_gap_pdf)
  message("Mean family ranks (", length(ranks$complete_years), " common complete windows):")
  print(round(ranks$mean_matrix, 2))
  message("Pairwise rank agreement (%):")
  print(round(ranks$agreement, 1))
  invisible(report)
}

observed_gof <- function(annual, out, rank_pdf, distance_gap_pdf) {
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  a <- annual
  o <- list(window = window_length(), curve_step = .001, tie_tol = 1e-10)
  surfaces <- make_surfaces(o)
  starts <- seq_len(nrow(a) - o$window + 1L)
  results <- lapply(starts, function(i) {
    score_observed_window(a, seq.int(i, i + (window_length() - 1L)), o, surfaces)
  })
  fam <- do.call(rbind, lapply(results, `[[`, "families"))
  stopifnot(
    nrow(fam) == length(starts) * length(PD),
    all(fam$n == window_length()),
    all(table(fam$LastYear) == length(PD))
  )
  utils::write.csv(a, file.path(out, "Annual_September_5Day_Minima.csv"), row.names = FALSE)
  cov_rows <- do.call(
    rbind,
    lapply(results, function(r) {
      V <- r$cov
      z <- r$annual
      data.frame(
        FirstYear = min(z$Year),
        LastYear = max(z$Year),
        n = nrow(z),
        Years = paste(z$Year, collapse = " "),
        Cov_tau2_tau2 = V[1, 1],
        Cov_tau2_tau3 = V[1, 2],
        Cov_tau2_tau4 = V[1, 3],
        Cov_tau3_tau3 = V[2, 2],
        Cov_tau3_tau4 = V[2, 3],
        Cov_tau4_tau4 = V[3, 3]
      )
    })
  )
  utils::write.csv(cov_rows, file.path(out, "Window_Covariance_3D.csv"), row.names = FALSE)
  write_gof_comparison(fam, o, out, rank_pdf, distance_gap_pdf)
  writeLines(
    c(
      "Observed Goat River: Mahalanobis distance versus seven conventional GOF criteria.",
      sprintf(
        "%d overlapping windows of %d complete approved September seasons.",
        length(starts),
        window_length()
      ),
      "Mahalanobis: Wang and Hutson (2013), section 3.1, exact empirical-bootstrap covariance of L-moments plus ratio delta method, extended to three ratios. Unrestricted minimum over theoretical family nodes, with free L-CV profiled out; equivalent marginal 2D distance. Nominal region intersection is descriptive, not an acceptance gate.",
      sprintf(
        "The same five L1/L2/L3 fits are scored on the same observed samples with KS, Pearson chi-square (%d equiprobable bins; expected count %.6g per bin), CvM, AD, lower-tail AD, lower-tail D6 and log likelihood. PIT clipping 1e-5 only for CvM/AD/ADL. No fitted-sample p-values.",
        floor(o$window / 5),
        o$window / floor(o$window / 5)
      ),
      "Low_D6 retains the six-observation definition: six smallest observed flows versus quantiles at i/(n+1), normalized by observed mean. The separate threshold return-period figure uses Gringorten; the GOF benchmark is intentionally unchanged.",
      "Log likelihood at L-moment fits is maximized; -Inf for zero density is worst, not missing. All eight ranking criteria have equal status. Mean ranks use windows complete for all criteria. Pairwise agreement excludes ties (absolute tolerance 1e-10) and invalid comparisons separately; denominators exported.",
      "This is a same-sample comparison of alternative criteria. Close rankings do not identify the true family. Overlapping windows and family pairs are dependent; do not treat agreement as independent validation or a formal significance test. This diagnostic does not select production models or modify production covariance/family selection.",
      "Vivekanandan (2025), Natural Hazards 121:19097-19116. https://doi.org/10.1007/s11069-025-07558-9",
      "Das (2026), Stochastic Environmental Research and Risk Assessment 40:270. https://doi.org/10.1007/s00477-026-03402-z",
      "Luceno (2006), Computational Statistics & Data Analysis 51:904-917. https://doi.org/10.1016/j.csda.2005.09.011",
      "Shin et al. (2012), Stochastic Environmental Research and Risk Assessment. https://doi.org/10.1007/s00477-011-0463-y"
    ),
    file.path(out, "README_methods.txt")
  )
  invisible(list(families = fam, rankings = rank_pdf, distance_gap = distance_gap_pdf))
}

# Gringorten plotting positions (1963); Hewa et al. (2007), section 3.2,
# equation (2), applied to minima. The observed event proportion is kept
# separately. A plotting position is not an empirical event fraction.
gringorten_positions <- function(q) {
  stopifnot(length(q) > 0L, all(is.finite(q)), all(q >= 0))
  q <- sort(as.numeric(q))
  n <- length(q)
  p <- (rank(q, ties.method = "average") - .44) / (n + .12)
  data.frame(
    Discharge = q,
    Rank = rank(q, ties.method = "average"),
    N = n,
    GringortenProbability = p,
    GringortenReturnPeriod = 1 / p
  )
}

observed_threshold_frequency <- function(q, threshold) {
  stopifnot(length(threshold) == 1L, is.finite(threshold), length(q) > 0L)
  a <- gringorten_positions(q)
  n <- nrow(a)
  k <- sum(q < threshold)
  limits <- as.numeric(stats::binom.test(k, n, conf.level = .95)$conf.int)
  # Midranks for ties; interpolate within the observed range only.
  # A threshold below the sample minimum is not assigned a pseudo-event.
  pp <- NA_real_
  if (threshold >= min(a$Discharge) && threshold <= max(a$Discharge)) {
    b <- a[!duplicated(a$Discharge), , drop = FALSE]
    if (nrow(b) == 1L) {
      if (threshold == b$Discharge[1L]) pp <- b$GringortenProbability[1L]
    } else {
      pp <- stats::approx(
        b$Discharge,
        b$GringortenProbability,
        xout = threshold,
        method = "linear",
        rule = 1,
        ties = "ordered"
      )$y
    }
  }
  data.frame(
    N = n,
    Threshold_m3s = threshold,
    Shortfalls = k,
    Empirical_probability = k / n,
    Empirical_probability_lower95 = limits[1L],
    Empirical_probability_upper95 = limits[2L],
    Empirical_return_period_years = if (k > 0L) n / k else NA_real_,
    Empirical_status = if (k > 0L) "Finite" else "No observed shortfalls",
    Gringorten_probability = pp,
    Gringorten_return_period_years = if (is.finite(pp) && pp > 0) 1 / pp else NA_real_,
    Gringorten_status = if (is.finite(pp)) {
      "Within observed range"
    } else if (threshold < min(a$Discharge)) {
      "Below sample minimum"
    } else {
      "Above sample maximum"
    }
  )
}

observed_thresholds <- function(annual, scores, out, pdf) {
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  a <- annual
  thresholds <- c(2.7, 3.7)
  n <- nrow(a)
  win <- scores[
    scores$Source == "Observed" &
      scores$Case == "Observed" &
      scores$Metric %in% c("P_lt_2.7", "P_lt_3.7"),
    ,
    drop = FALSE
  ]
  stopifnot(
    nrow(win) == 2L * (n - (window_length() - 1L)),
    !anyDuplicated(win[c("EndYear", "Metric")]),
    setequal(win$EndYear, a$Year[window_length():n]),
    all(win$FlowN == window_length())
  )
  rows <- list()
  pos <- list()
  add <- function(sample, idx, fitted = NULL) {
    z <- a[idx, , drop = FALSE]
    yr <- z$Year
    q <- z$SepMin5_m3s
    p <- gringorten_positions(q)
    pos[[length(pos) + 1L]] <<- cbind(Sample = sample, StartYear = min(yr), EndYear = max(yr), p)
    for (th in thresholds) {
      r <- observed_threshold_frequency(q, th)
      f <- if (is.null(fitted)) NULL else fitted[fitted$Metric == paste0("P_lt_", th), , drop = FALSE]
      if (!is.null(fitted)) {
        stopifnot(
          nrow(f) == 1L,
          identical(as.integer(strsplit(trimws(f$FlowYears), "[[:space:]]+")[[1L]]), as.integer(yr))
        )
      }
      prob <- if (is.null(f)) NA_real_ else f$Estimate
      rows[[length(rows) + 1L]] <<- cbind(
        Sample = sample,
        StartYear = min(yr),
        EndYear = max(yr),
        Years = source_years(yr),
        r,
        Shortfall_years = source_years(yr[q < th]),
        Fitted_family = if (is.null(f)) NA_character_ else as.character(f$Family),
        Fitted_probability = prob,
        Fitted_return_period_years = if (is.finite(prob) && prob > 0) {
          1 / prob
        } else if (is.finite(prob) && prob == 0) {
          Inf
        } else {
          NA_real_
        },
        Fitted_probability_lower95 = if (is.null(f)) NA_real_ else f$Lower95,
        Fitted_probability_upper95 = if (is.null(f)) NA_real_ else f$Upper95,
        Fitted_band_available = if (is.null(f)) NA_integer_ else f$BandAvailable
      )
    }
  }
  add("Full record", seq_len(n))
  for (i in seq_len(n - (window_length() - 1L))) {
    idx <- seq.int(i, i + (window_length() - 1L))
    end <- a$Year[tail(idx, 1L)]
    add(rolling_sample_label(), idx, win[win$EndYear == end, , drop = FALSE])
  }
  d <- do.call(rbind, rows)
  rownames(d) <- NULL
  utils::write.csv(
    d,
    file.path(out, "Observed_threshold_return_periods.csv"),
    row.names = FALSE,
    na = ""
  )
  utils::write.csv(
    do.call(rbind, pos),
    file.path(out, "Observed_Gringorten_plotting_positions.csv"),
    row.names = FALSE,
    na = ""
  )
  utils::write.csv(a, file.path(out, "Annual_September_5Day_Minima.csv"), row.names = FALSE)
  writeLines(
    c(
      "Threshold comparison for the observed Goat River record (WSC 08NH004).",
      paste("Each sample contains", window_length(), "complete Septembers. Missing years are skipped."),
      "Observed counts: k=sum(Q<q); p_emp=k/n; T_emp=n/k. Zero events: no finite count-based return period is estimable.",
      "Empirical probability limits are two-sided 95% Clopper-Pearson exact binomial intervals from stats::binom.test(k,n,conf.level=.95), assuming independent annual events with constant probability within the sample. Empirical_probability and its lower95/upper95 limits are stored as probabilities from 0 to 1; multiply by 100 for percentages.",
      "Gringorten (1963): F_i=(i-0.44)/(n+0.12), i=ascending rank (midranks for tied observations); T_i=1/F_i. Linear interpolation in discharge within the observed range, never extrapolation. T_G(q)=1/F_G(q). A plotting position is not an event proportion.",
      "Fitted probability/return period: F(q; estimated family parameters), T_fit=1/F(q). Observed point-selected production fits are reused without refitting. A fitted F=0 gives infinite return period; not drawn as a finite value. No full-record parametric fit is added; the full record is an empirical reference.",
      "Gringorten, I.I. (1963). A plotting rule for extreme probability paper. Journal of Geophysical Research 68(3), 813-814. https://doi.org/10.1029/JZ068i003p00813",
      "Hewa, G.A.; Wang, Q.J.; McMahon, T.A.; Nathan, R.J.; Peel, M.C. (2007). Generalized extreme value distribution fitted by LH moments for low-flow frequency analysis. Water Resources Research 43, W06301. Section 3.2, equation (2). https://doi.org/10.1029/2006WR004913"
    ),
    file.path(out, "README_methods.txt")
  )
  observed_threshold_summary(d, out)
  plot_observed_thresholds(d, pdf)
  invisible(d)
}

plot_observed_thresholds <- function(d, pdf) {
  paper_pdf(pdf, width = 13, height = 5.7, pointsize = 12)
  on.exit(grDevices::dev.off(), add = TRUE)
  graphics::layout(matrix(c(1L, 2L, 3L, 3L), ncol = 2L, byrow = TRUE), heights = c(4.4, 1.0))
  graphics::par(oma = c(.1, .1, .2, .1), family = paper_font(), mgp = c(2.2, .65, 0), tcl = -.25)
  draw <- function(x, y, col, lty = 1, pch = NA_integer_, lwd = 1.5) {
    at <- which(is.finite(y) & y > 0)
    if (!length(at)) {
      return(invisible(NULL))
    }
    for (ii in split(at, cumsum(c(TRUE, diff(at) != 1L | diff(x[at]) != 1L)))) {
      graphics::lines(x[ii], y[ii], col = col, lty = lty, lwd = lwd)
      if (!is.na(pch) || length(ii) == 1L) {
        graphics::points(x[ii], y[ii], col = col, pch = if (is.na(pch)) 16L else pch, cex = .63)
      }
    }
  }
  for (j in seq_along(c(2.7, 3.7))) {
    th <- c(2.7, 3.7)[j]
    z <- d[d$Sample == rolling_sample_label() & d$Threshold_m3s == th, , drop = FALSE]
    z <- z[order(z$EndYear), ]
    all <- d[d$Sample == "Full record" & d$Threshold_m3s == th, , drop = FALSE]
    x <- z$EndYear
    v <- c(
      z$Empirical_return_period_years,
      z$Gringorten_return_period_years,
      z$Fitted_return_period_years,
      all$Empirical_return_period_years,
      all$Gringorten_return_period_years
    )
    v <- v[is.finite(v) & v > 0]
    logaxis <- max(v) / min(v) > 4
    lim <- range(v)
    if (diff(lim) == 0) {
      lim <- lim * c(.9, 1.1)
    }
    zero_y <- if (logaxis) max(v) * 1.22 else max(v) + .13 * diff(lim)
    ylim <- if (logaxis) {
      c(lim[1] * .88, zero_y * 1.13)
    } else {
      c(
        max(0, lim[1] - .08 * diff(lim)),
        if (any(z$Shortfalls == 0L)) zero_y + .10 * diff(lim) else lim[2] + .10 * diff(lim)
      )
    }
    graphics::par(mar = c(3.3, 4.4, 2.4, 1.1))
    graphics::plot(
      NA,
      NA,
      xlim = range(x) + c(-.8, .8),
      ylim = ylim,
      log = if (logaxis) "y" else "",
      axes = FALSE,
      xlab = "Window end year",
      ylab = "Return period (years)",
      xaxs = "i",
      yaxs = "i"
    )
    ticks <- if (logaxis) pretty(log10(v), n = 5) else pretty(lim, n = 5)
    if (logaxis) {
      ticks <- sort(unique(c(10^ticks, 10^floor(log10(min(v))) * c(2, 3, 4, 5, 6, 8))))
    }
    ticks <- ticks[ticks >= ylim[1] & ticks <= ylim[2]]
    graphics::abline(h = ticks, col = "#E8E8E8", lwd = .7)
    graphics::axis(
      1,
      at = sort(unique(c(
        min(x),
        seq(ceiling(min(x) / 10) * 10, floor(max(x) / 10) * 10, by = 10),
        max(x)
      )))
    )
    graphics::axis(
      2,
      at = ticks,
      labels = format(ticks, digits = 3, trim = TRUE, scientific = FALSE),
      las = 1
    )
    graphics::box(bty = "l")
    graphics::title(
      main = paste0("(", letters[j], ")  Q < ", th, " m³/s"),
      adj = 0,
      font.main = 2,
      cex.main = 1.0
    )
    if (is.finite(all$Empirical_return_period_years)) {
      graphics::abline(h = all$Empirical_return_period_years, col = "gray48", lty = 2, lwd = 1.2)
    }
    if (is.finite(all$Gringorten_return_period_years)) {
      graphics::abline(h = all$Gringorten_return_period_years, col = "#A46731", lty = 3, lwd = 1.2)
    }
    draw(x, z$Fitted_return_period_years, "#32678A", lwd = 2)
    draw(x, z$Empirical_return_period_years, "#222222", pch = 16L)
    draw(x, z$Gringorten_return_period_years, "#A46731", lty = 1, pch = 1L)
    if (any(z$Shortfalls == 0L)) {
      graphics::points(
        x[z$Shortfalls == 0L],
        rep(zero_y, sum(z$Shortfalls == 0L)),
        pch = 4,
        col = "#222222",
        cex = .8
      )
      # Crosses are identified in the legend; interpretation belongs in the text.
    }
    # Full-record counts are in the summary CSV, not in the panel footer.
  }
  paper_legend_panel()
  graphics::legend(
    .5,
    .50,
    legend = c(
      "Observed count-based",
      "Gringorten-interpolated",
      "Fitted rolling window",
      "Count-based full record",
      "Gringorten full record",
      "No observed shortfalls"
    ),
    col = c("#222222", "#A46731", "#32678A", "gray48", "#A46731", "#222222"),
    lty = c(1, 1, 1, 2, 3, NA),
    pch = c(16, 1, NA, NA, NA, 4),
    lwd = c(1.5, 1.5, 2, 1.2, 1.2, 1),
    bty = "n",
    ncol = 3L,
    xjust = .5,
    yjust = .5,
    cex = .84
  )
  # Explanatory notes and citations belong in README_methods.txt and the text.
  invisible(pdf)
}

# Optional fast regeneration from the saved production results, without rerunning
# climate/hydrology/bootstrap calculations or modifying an archived PDF book.
redraw_observed <- function(results_dir) {
  results_dir <- normalizePath(results_dir, mustWork = TRUE)
  restore_transfer(results_dir)
  # Use the observations from this run even if the provider has since revised the daily archive.
  annual <- file.path(results_dir, "Tables", "Historical_validation", "Mahalanobis_GOF",
                      "Annual_September_5Day_Minima.csv")
  a <- read_results_csv(annual)
  stopifnot(all(c("Year", "SepMin5_m3s") %in% names(a)), all(diff(a$Year) > 0L))
  src <- file.path(results_dir, "Tables", "Projection", "Rolling_anchored_estimates.csv")
  if (!file.exists(src)) {
    stop("Saved observed fit table missing: ", src)
  }
  scores <- utils::read.csv(src, stringsAsFactors = FALSE, check.names = FALSE)
  out <- file.path(results_dir, "Figures", "Replotted_Observed_Review")
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  g <- file.path(out, "02b_GoF_Distribution_Rankings.pdf")
  t <- file.path(out, "09b_Observed_threshold_return_periods.pdf")
  observed_gof(a, file.path(out, "GOF_tables"), g, file.path(out, "02c_GoF_Distance_gap.pdf"))
  observed_thresholds(a, scores, file.path(out, "Threshold_tables"), t)
  message("Redrew observed goodness of fit and return periods in ", out)
  invisible(c(g, t))
}

observed_threshold_summary <- function(d, out) {
  end <- max(d$EndYear[d$Sample == rolling_sample_label()])
  a <- d[
    d$Sample == "Full record" | (d$Sample == rolling_sample_label() & d$EndYear == end),
    ,
    drop = FALSE
  ]
  a$Sample[a$Sample == rolling_sample_label()] <- paste0("Final observed ", window_length(), " seasons")
  keep <- c(
    "Sample",
    "StartYear",
    "EndYear",
    "N",
    "Threshold_m3s",
    "Shortfalls",
    "Empirical_probability",
    "Empirical_probability_lower95",
    "Empirical_probability_upper95",
    "Empirical_return_period_years",
    "Gringorten_probability",
    "Gringorten_return_period_years",
    "Fitted_family",
    "Fitted_probability",
    "Fitted_return_period_years",
    "Fitted_probability_lower95",
    "Fitted_probability_upper95",
    "Empirical_status",
    "Gringorten_status"
  )
  stopifnot(nrow(a) == 4L, all(keep %in% names(a)))
  utils::write.csv(a[keep], file.path(out, "Observed_threshold_summary.csv"), row.names = FALSE, na = "")
  invisible(a)
}

# Ensemble projections and the mean-only comparison ----

flow_settings_for_run <- function(B = NULL, seed = NULL, cores = NULL) {
  integer_setting <- function(value, env, default, minimum) {
    if (is.null(value)) {
      value <- Sys.getenv(env, unset = as.character(default))
    }
    x <- suppressWarnings(as.numeric(value))
    if (
      length(x) != 1L ||
        !is.finite(x) ||
        x != floor(x) ||
        x < minimum ||
        x > .Machine$integer.max - 1000000L
    ) {
      stop("Invalid ", env, ": expected an integer >= ", minimum, ".")
    }
    as.integer(x)
  }
  list(
    B = production_resamples(
      if (is.null(B)) Sys.getenv("GOAT_FLOW_BOOTSTRAPS", unset = as.character(GOAT_RESAMPLES)) else B,
      "GOAT_FLOW_BOOTSTRAPS"
    ),
    seed = integer_setting(seed, "GOAT_FLOW_SEED", 20261209L, 1L),
    cores = integer_setting(cores, "GOAT_FLOW_CORES", 2L, 1L),
    confidence = .95,
    min_valid_fraction = .95,
    min_valid_draws = 400L
  )
}

# A unit-mean fit can be rescaled without changing its family or ratios.
# This saves repeated fitting of the fixed historical shape. No flow is clipped.
fit_unit_distributions <- function(tau, family, allowed = NULL) {
  tau <- as.matrix(tau)
  stopifnot(ncol(tau) == 3L, length(family) == nrow(tau))
  n <- nrow(tau)
  if (is.null(allowed)) {
    allowed <- rep(TRUE, n)
  }
  stopifnot(length(allowed) == n)
  ok <- !is.na(allowed) & allowed & valid_ratios(tau) & !is.na(family) & family %in% FAMILIES
  objects <- vector("list", n)
  q <- matrix(NA_real_, n, 3L, dimnames = list(NULL, c("Q05", "Q50", "Q95")))
  pars <- matrix(NA_real_, n, 3L, dimnames = list(NULL, c("Location", "Scale", "Shape")))
  issue <- ifelse(ok, "", "Invalid target ratios or undefined selected family")

  for (i in which(ok)) {
    L <- stats::setNames(c(1, unname(tau[i, 1L]), unname(tau[i, 1L] * tau[i, 2L])), c("L1", "L2", "L3"))
    p <- fit_family(L, family[i])
    if (is.null(p)) {
      issue[i] <- "lmomco parameter fit failed"
      next
    }
    qq <- suppressWarnings(tryCatch(lmomco::par2qua(c(.05, .5, .95), p), error = function(e) NULL))
    if (length(qq) != 3L || any(!is.finite(qq)) || any(diff(qq) < 0)) {
      issue[i] <- "Fitted quantiles undefined or unordered"
      next
    }
    objects[[i]] <- p
    q[i, ] <- as.numeric(qq)
    pars[i, ] <- unname(p$para)
    issue[i] <- ""
  }
  list(
    objects = objects,
    quantiles = q,
    parameters = pars,
    issue = issue,
    valid = !nzchar(issue),
    family = as.character(family)
  )
}

evaluate_flows <- function(L1, fits) {
  n <- length(L1)
  stopifnot(length(fits$objects) == n, nrow(fits$quantiles) == n)
  values <- matrix(
    NA_real_,
    n,
    6L,
    dimnames = list(NULL, c("P_lt_0", "P_lt_2.7", "P_lt_3.7", "Q05", "Q50", "Q95"))
  )
  pars <- fits$parameters
  pars[, 1:2] <- pars[, 1:2, drop = FALSE] * L1
  issue <- fits$issue
  bad_mean <- !is.finite(L1) | L1 <= 0
  issue[bad_mean] <- "Undefined or nonpositive ensemble L1 for unit-mean rescaling"

  for (i in which(fits$valid & !bad_mean)) {
    p <- suppressWarnings(tryCatch(
      lmomco::par2cdf(c(0, 2.7, 3.7) / L1[i], fits$objects[[i]]),
      error = function(e) NULL
    ))
    qq <- fits$quantiles[i, ] * L1[i]
    if (
      length(p) != 3L ||
        any(!is.finite(p)) ||
        any(p < 0 | p > 1) ||
        any(diff(p) < 0) ||
        any(!is.finite(qq))
    ) {
      issue[i] <- "Fitted CDF or flow quantile evaluation failed"
      next
    }
    values[i, ] <- c(as.numeric(p), as.numeric(qq))
    issue[i] <- ""
  }
  list(values = values, parameters = pars, issue = issue, valid = !nzchar(issue))
}

projection_inputs <- function(
  root,
  validation,
  inputs,
  expected_models = retained_models(),
  width = window_length()
) {
  stopifnot(length(width) == 1L, is.finite(width), width == as.integer(width), width >= 4L)
  check_model_roster(inputs$annual, expected_models)
  obs <- read_september_flows(root, "08NH004")
  arr <- read_september_flows(root, "08NH084")
  if (nrow(obs) < width) {
    stop("Fewer than ", width, " complete approved Goat seasons")
  }
  years <- tail(obs$Year, width)
  end <- max(years)
  hyd <- utils::read.csv(file.path(
    validation,
    "Observed",
    "Annual_observed_and_weather_driven_minima.csv"
  ))
  pnw <- utils::read.csv(file.path(validation, "Ellipsoids", "PNWNAmet_AugSep.csv"))
  st <- read_station_years(root)
  st <- st[which(st$CommonComplete & is.finite(st$Value)), ]
  source <- function(id, model, scenario, kind, fy, f, py, p) {
    ff <- is.finite(f) & f >= 0
    pp <- is.finite(p) & p >= 0
    stopifnot(!anyDuplicated(fy), !anyDuplicated(py))
    list(
      Series = id,
      Model = model,
      Scenario = scenario,
      Source = kind,
      flow = setNames(as.numeric(f[ff]), fy[ff]),
      precip = setNames(as.numeric(p[pp]), py[pp])
    )
  }
  sources <- c(
    list(
      Arrow = source(
        "Arrow + Creston",
        "Arrow Creek",
        "station",
        "Arrow",
        arr$Year,
        arr$Min5,
        st$Year,
        st$Value
      ),
      Weather = source(
        "PNWNAmet VIC",
        "PNWNAmet",
        "weather",
        "Weather",
        hyd$Year,
        hyd$VIC,
        pnw$Year,
        pnw$Value
      )
    ),
    lapply(split(inputs$annual, inputs$annual$Series), function(d) {
      source(
        as.character(d$Series[1]),
        as.character(d$Model[1]),
        as.character(d$Scenario[1]),
        "GCM",
        d$Year,
        d$RawVIC,
        d$Year,
        d$AugSep_mm
      )
    })
  )
  yy <- function(v) as.integer(names(v))
  sources <- lapply(sources, function(s) {
    s$fy <- sort(intersect(years, yy(s$flow)))
    s$py <- sort(intersect(years, yy(s$precip)))
    if (length(s$fy) < 4L || length(s$py) < 4L) {
      stop("Insufficient projection calibration overlap: ", s$Series)
    }
    s$future_f <- sort(yy(s$flow)[yy(s$flow) > end])
    s$future_p <- sort(yy(s$precip)[yy(s$precip) > end])
    s$ends <- c(end, intersect(s$future_f, s$future_p))
    s
  })
  stopifnot(
    sum(vapply(sources, function(s) s$Source == "GCM", logical(1))) == 2L * length(expected_models)
  )
  # Compare the two historical archives before pooling within each scenario.
  checks <- list()
  for (m in unique(vapply(sources, function(s) s$Model, character(1)))) {
    a <- Filter(function(s) s$Model == m && s$Scenario == "ssp245", sources)
    b <- Filter(function(s) s$Model == m && s$Scenario == "ssp585", sources)
    if (length(a) == 1L && length(b) == 1L) {
      for (k in c("flow", "precip")) {
        aa <- a[[1]][[k]]
        bb <- b[[1]][[k]]
        y <- intersect(names(aa), names(bb))
        y <- y[as.integer(y) <= 2014L]
        delta <- if (length(y)) max(abs(aa[y] - bb[y])) else NA_real_
        checks[[length(checks) + 1L]] <- data.frame(
          Model = m,
          Variable = k,
          N = length(y),
          MaxHistoricalDifference = delta,
          Identical = is.finite(delta) && delta == 0
        )
        if (!is.finite(delta) || delta > 1e-10) {
          warning(
            "Historical SSP source discrepancy: ",
            m,
            " ",
            k,
            ". Retaining original inputs.",
            call. = FALSE
          )
        }
      }
    }
  }
  list(
    obs = obs,
    years = years,
    end = end,
    width = width,
    sources = sources,
    history_checks = do.call(rbind, checks)
  )
}

source_years <- function(y) paste(as.integer(y), collapse = " ")

values_for_years <- function(v, y) {
  x <- as.numeric(v[as.character(y)])
  if (any(!is.finite(x))) {
    stop("Missing source season in explicit ledger")
  }
  x
}

reference_window <- function(reference, future, end, width = window_length()) {
  tail(c(reference, future[future <= end]), width)
}
# Joint nonparametric bootstrap conditional on sample sizes and observed year
# availability: identical ledgers share draws; shared-year strata are sampled
# once and reused. A different endpoint is a separate pointwise experiment.
projection_draws <- function(ledgers, B, seed) {
  keys <- vapply(ledgers, source_years, character(1))
  unique_ledgers <- ledgers[!duplicated(keys)]
  uk <- unique(keys)
  years <- sort(unique(unlist(unique_ledgers, use.names = FALSE)))
  membership <- vapply(unique_ledgers, function(y) years %in% y, logical(length(years)))
  if (is.null(dim(membership))) {
    membership <- matrix(membership, ncol = 1L)
  }
  strata <- split(years, apply(membership, 1L, paste0, collapse = ""))
  set.seed(seed)
  res <- lapply(strata, function(y) {
    matrix(y[sample.int(length(y), length(y) * B, replace = TRUE)], nrow = B, byrow = TRUE)
  })
  indices <- lapply(unique_ledgers, function(y) {
    include <- vapply(strata, function(s) all(s %in% y), logical(1))
    z <- do.call(cbind, res[include])
    stopifnot(ncol(z) == length(y))
    rbind(y, z)
  })
  names(indices) <- uk
  setNames(lapply(keys, function(key) indices[[key]]), names(ledgers))
}
# Row 1 is the central estimate; subsequent rows are aligned bootstrap draws.
# All empirical ratio covariance calculations condition on complete admissible
# triplets. An optional additional mask imposes shared regional eligibility.
projection_ratio_covariance <- function(tau, allowed = NULL) {
  tau <- as.matrix(tau)
  stopifnot(is.numeric(tau), ncol(tau) == 3L, nrow(tau) >= 1L)
  if (is.null(allowed)) {
    allowed <- rep(TRUE, nrow(tau))
  }
  stopifnot(length(allowed) == nrow(tau))
  good <- !is.na(allowed) & as.logical(allowed) & valid_ratios(tau)
  good[1L] <- FALSE
  covariance_of_draws(tau, good)
}

# Shape distances require a positive definite 2 × 2 submatrix.
# Ellipsoids require the full 3 × 3 covariance.
positive_definite <- function(S, dims = seq_len(nrow(S))) {
  if (!is.matrix(S) || !is.numeric(S) || nrow(S) != ncol(S)) {
    return(FALSE)
  }
  if (
    !length(dims) ||
      anyNA(dims) ||
      any(dims != as.integer(dims)) ||
      any(dims < 1L | dims > nrow(S)) ||
      anyDuplicated(dims)
  ) {
    return(FALSE)
  }
  C <- S[dims, dims, drop = FALSE]
  if (any(!is.finite(C))) {
    return(FALSE)
  }
  scale <- max(abs(C))
  if (!is.finite(scale) || scale <= 0 || max(abs(C - t(C))) > 1e-10 * scale) {
    return(FALSE)
  }
  !inherits(try(chol((C + t(C)) / 2), silent = TRUE), "try-error")
}

projection_covariance_entries <- function(S, prefix = "") {
  stopifnot(is.matrix(S), identical(dim(S), c(3L, 3L)))
  unlist(covariance_fields(S, paste0(prefix, "Cov")))
}

# Preserve the analytical empirical-bootstrap/delta covariance at the observed
# anchor. At other endpoints, sample covariance uses only admissible triplets
# satisfying the applicable member or common regional eligibility mask.
projection_covariance_state <- function(meta, duration, tau, allowed, observed, at_anchor, base_cov) {
  tau <- as.matrix(tau)
  stopifnot(
    is.data.frame(meta),
    nrow(meta) == 1L,
    is.numeric(tau),
    ncol(tau) == 3L,
    nrow(tau) >= 1L,
    length(allowed) == nrow(tau),
    length(observed) == 1L,
    !is.na(observed),
    length(at_anchor) == 1L,
    !is.na(at_anchor)
  )
  finite <- rowSums(is.finite(tau)) == 3L
  eligible <- finite & !is.na(allowed) & as.logical(allowed) & valid_ratios(tau)
  finite[1L] <- eligible[1L] <- FALSE
  if (isTRUE(at_anchor)) {
    stopifnot(is.matrix(base_cov), identical(dim(base_cov), c(3L, 3L)))
    S <- base_cov
    method <- "Observed_anchor_exact_bootstrap_delta"
    used_draws <- NA_integer_
  } else {
    S <- projection_ratio_covariance(tau, eligible)
    method <- if (isTRUE(observed)) "Observed_admissible_bootstrap" else "Projected_admissible_bootstrap"
    used_draws <- sum(eligible)
  }
  requested <- nrow(tau) - 1L
  audit <- cbind(
    meta,
    data.frame(
      Days = as.integer(duration),
      CovarianceMethod = method,
      RequestedDraws = requested,
      FiniteDraws = sum(finite),
      AdmissibleDraws = sum(eligible),
      NonfiniteDraws = requested - sum(finite),
      InvalidFiniteDraws = sum(finite & !eligible),
      RejectedDraws = requested - sum(eligible),
      UsedDraws = used_draws,
      AdmissibleFraction = if (requested > 0L) sum(eligible) / requested else NA_real_,
      Full3DPositiveDefinite = positive_definite(S),
      Metric2DPositiveDefinite = positive_definite(S, 2:3),
      stringsAsFactors = FALSE
    ),
    as.data.frame(as.list(projection_covariance_entries(S)), optional = TRUE)
  )
  rownames(audit) <- NULL
  list(S = S, audit = audit)
}

# Check the regional covariance two ways, using one complete-case row mask for
# every diagonal and cross-member block. Standalone member covariances can have
# different eligibility masks and must not be substituted into this identity.
# All nine entries of each i,j cross block are retained: C_ij need not be
# symmetric, whereas C_ji = t(C_ij).
audit_regional_covariance <- function(
  member_tau,
  weights,
  regional_tau,
  common_allowed,
  meta,
  duration
) {
  stopifnot(
    is.list(member_tau),
    length(member_tau) > 0L,
    !is.null(names(member_tau)),
    !anyNA(names(member_tau)),
    all(nzchar(names(member_tau))),
    !anyDuplicated(names(member_tau)),
    is.data.frame(meta),
    nrow(meta) == 1L
  )
  ids <- names(member_tau)
  M <- length(member_tau)
  member_tau <- lapply(member_tau, as.matrix)
  n <- nrow(member_tau[[1L]])
  stopifnot(
    n >= 1L,
    all(vapply(
      member_tau,
      function(x) {
        is.numeric(x) && identical(dim(x), c(n, 3L))
      },
      logical(1L)
    ))
  )
  stopifnot(
    is.numeric(weights),
    length(weights) == M,
    all(is.finite(weights)),
    all(weights >= 0),
    abs(sum(weights) - 1) <= 1e-12
  )
  if (!is.null(names(weights))) {
    stopifnot(!anyDuplicated(names(weights)), setequal(names(weights), ids))
    weights <- weights[ids]
  }
  weights <- as.numeric(weights)
  regional_tau <- as.matrix(regional_tau)
  stopifnot(
    is.numeric(regional_tau),
    identical(dim(regional_tau), c(n, 3L)),
    length(common_allowed) == n
  )
  X <- do.call(cbind, member_tau)
  weighted_means <- Reduce(`+`, Map(function(x, w) x * w, member_tau, weights))
  finite <- rowSums(is.finite(X)) == ncol(X) &
    rowSums(is.finite(regional_tau)) == 3L &
    rowSums(is.finite(weighted_means)) == 3L
  finite[1L] <- FALSE
  member_admissible <- Reduce(`&`, lapply(member_tau, valid_ratios)) &
    valid_ratios(regional_tau)
  if (any(!is.na(common_allowed) & as.logical(common_allowed) & !member_admissible)) {
    stop(
      "Regional admissibility must require every retained member; invalid members cannot cancel in an average."
    )
  }
  admissible <- finite & member_admissible & !is.na(common_allowed) & as.logical(common_allowed)
  A <- kronecker(matrix(weights, nrow = 1L), diag(3L))
  missing <- matrix(NA_real_, 3L, 3L)
  block_names <- paste0("Cov", rep(2:4, each = 3L), rep(2:4, times = 3L))
  keep <- admissible
  count <- sum(keep)
  within <- cross <- direct <- reconstructed <- missing
  Omega <- NULL
  maximum_error <- relative_error <- mean_error <- assembly_error <- NA_real_
  identity_pass <- mean_pass <- NA
  status <- "Insufficient_common_draws"
  if (count >= 4L) {
    Omega <- stats::cov(X[keep, , drop = FALSE])
    direct <- stats::cov(regional_tau[keep, , drop = FALSE])
    reconstructed <- A %*% Omega %*% t(A)
    within <- cross <- matrix(0, 3L, 3L)
    for (i in seq_len(M)) {
      ii <- (3L * (i - 1L) + 1L):(3L * i)
      within <- within + weights[i]^2 * Omega[ii, ii, drop = FALSE]
      if (i < M) {
        for (j in seq.int(i + 1L, M)) {
          jj <- (3L * (j - 1L) + 1L):(3L * j)
          Cij <- Omega[ii, jj, drop = FALSE]
          cross <- cross + weights[i] * weights[j] * (Cij + t(Cij))
        }
      }
    }
    if (all(is.finite(Omega)) && all(is.finite(direct)) && all(is.finite(reconstructed))) {
      mean_error <- max(abs(
        weighted_means[keep, , drop = FALSE] -
          regional_tau[keep, , drop = FALSE]
      ))
      mean_scale <- max(
        1,
        abs(weighted_means[keep, , drop = FALSE]),
        abs(regional_tau[keep, , drop = FALSE])
      )
      mean_pass <- mean_error <= 1e-10 * mean_scale
      assembly_error <- max(abs(within + cross - reconstructed))
      maximum_error <- max(abs(reconstructed - direct), assembly_error)
      # Include the component scale so harmless rounding under cancellation
      # is not mistaken for an identity failure when the mean has tiny variance.
      covariance_scale <- max(
        abs(direct),
        abs(reconstructed),
        abs(within),
        abs(cross),
        .Machine$double.eps
      )
      relative_error <- maximum_error / covariance_scale
      identity_pass <- relative_error <= 1e-10
      if (!isTRUE(mean_pass) || !isTRUE(identity_pass)) {
        stop(
          "Regional covariance identity failed on common admissible draws",
          ": aligned member draws, weights or regional averages are inconsistent."
        )
      }
      status <- "Verified"
    } else {
      status <- "Nonfinite_covariance"
    }
  }
  checks <- cbind(
    meta,
    data.frame(
      Days = as.integer(duration),
      CovarianceScope = "Common_admissible",
      Members = M,
      RequestedDraws = n - 1L,
      Draws = count,
      ExcludedDraws = n - 1L - count,
      WeightSum = sum(weights),
      Status = status,
      CovarianceIdentityPass = identity_pass,
      RegionalMeanPass = mean_pass,
      MaxAbsError = maximum_error,
      RelativeError = relative_error,
      MeanMaxAbsError = mean_error,
      AssemblyMaxAbsError = assembly_error,
      Full3DPositiveDefinite = positive_definite(direct),
      Metric2DPositiveDefinite = positive_definite(direct, 2:3),
      stringsAsFactors = FALSE
    ),
    as.data.frame(
      as.list(c(
        projection_covariance_entries(within, "Within"),
        projection_covariance_entries(cross, "Cross"),
        projection_covariance_entries(direct, "Regional")
      )),
      optional = TRUE
    )
  )
  pairs <- list()
  for (i in seq_len(M)) {
    for (j in seq.int(i, M)) {
      Cij <- missing
      if (!is.null(Omega)) {
        ii <- (3L * (i - 1L) + 1L):(3L * i)
        jj <- (3L * (j - 1L) + 1L):(3L * j)
        Cij <- Omega[ii, jj, drop = FALSE]
      }
      fields <- stats::setNames(as.numeric(t(Cij)), block_names)
      pairs[[length(pairs) + 1L]] <- cbind(
        meta,
        data.frame(
          Days = as.integer(duration),
          CovarianceScope = "Common_admissible",
          MemberI = ids[i],
          MemberJ = ids[j],
          WeightI = weights[i],
          WeightJ = weights[j],
          PairWeight = weights[i] * weights[j],
          Draws = count,
          Status = status,
          stringsAsFactors = FALSE
        ),
        as.data.frame(as.list(fields), optional = TRUE)
      )
    }
  }
  blocks <- do.call(rbind, pairs)
  rownames(checks) <- rownames(blocks) <- NULL
  list(checks = checks, blocks = blocks)
}

# With L-CV free, the shortest distance depends only on L-skewness and L-kurtosis.
# Whitening turns the shape covariance into the identity, so a Euclidean
# nearest-neighbour search on each family gives the Mahalanobis distance.
select_projection_family <- function(tau, S, nodes, allow = rep(TRUE, nrow(tau))) {
  n <- nrow(tau)
  stopifnot(is.matrix(tau), ncol(tau) == 3L, is.matrix(S), all(dim(S) == c(3L, 3L)), length(allow) == n)
  result <- list(
    family = rep(NA_character_, n),
    D = rep(NA_real_, n),
    ties = rep(NA_character_, n),
    distances = setNames(rep(NA_real_, length(nodes)), names(nodes))
  )
  valid <- which(!is.na(allow) & allow & valid_ratios(tau))
  if (!length(valid) || !positive_definite(S, 2:3)) {
    return(result)
  }

  transform <- solve(chol(S[2:3, 2:3]))
  query <- tau[valid, 2:3, drop = FALSE] %*% transform
  distances <- matrix(NA_real_, nrow(query), length(nodes), dimnames = list(NULL, names(nodes)))
  for (family in names(nodes)) {
    grid <- nodes[[family]]$v %*% transform
    closest <- FNN::get.knnx(grid, query, k = 1L, algorithm = "kd_tree")
    distances[, family] <- closest$nn.dist[, 1L]
  }
  winner <- max.col(-distances, ties.method = "first")
  result$family[valid] <- names(nodes)[winner]
  result$D[valid] <- distances[cbind(seq_along(valid), winner)]
  result$ties[valid] <- apply(distances, 1L, function(d) paste(names(d)[d == min(d)], collapse = "; "))
  # Row one is the point estimate. The other rows are bootstrap draws.
  if (valid[1L] == 1L) {
    result$distances[] <- distances[1L, ]
  }
  result
}

quantile_interval <- function(x, settings) {
  v <- x[-1L]
  v <- v[is.finite(v)]
  n <- length(v)
  q <- if (n >= 2L) {
    as.numeric(stats::quantile(v, c(.025, .975), type = 7, names = FALSE))
  } else {
    c(NA_real_, NA_real_)
  }
  c(
    Estimate = unname(x[1]),
    Lower95 = q[1],
    Upper95 = q[2],
    ValidDraws = n,
    RequestedDraws = settings$B,
    BandAvailable = as.integer(is.finite(x[1]) && n >= settings$min_valid_draws),
    HighSuccess = as.integer(n / settings$B >= .95)
  )
}

projection_meta <- function(s, end, fy, py, ref_f, ref_p, anchor_end) {
  data.frame(
    Series = s$Series,
    Model = s$Model,
    Scenario = s$Scenario,
    Source = s$Source,
    EndYear = end,
    AnchorYear = anchor_end,
    FlowStart = min(fy),
    FlowN = length(fy),
    FlowYears = source_years(fy),
    PrecipStart = if (length(py)) min(py) else NA_integer_,
    PrecipN = length(py),
    PrecipYears = source_years(py),
    QDMFitN = length(ref_f),
    QDMFitYears = source_years(ref_f),
    PrecipFitN = length(ref_p),
    PrecipFitYears = source_years(ref_p),
    stringsAsFactors = FALSE
  )
}

duration_summary <- function(meta, duration, tau, S, sel, allowed, settings) {
  ok <- allowed & valid_ratios(tau)
  vals <- tau
  vals[!ok, ] <- NA_real_
  lim <- lapply(seq_len(3L), function(j) quantile_interval(vals[, j], settings))
  ci <- unlist(
    lapply(seq_len(3L), function(j) {
      setNames(
        lim[[j]][c("Lower95", "Upper95", "ValidDraws")],
        paste0(RATIO_NAMES[j], c("Lower95", "Upper95", "ValidDraws"))
      )
    }),
    use.names = TRUE
  )
  f <- table(factor(sel$family[-1L], levels = FAMILIES))
  freq <- setNames(as.numeric(f) / settings$B, paste0("SelectionFrequency_", names(f)))
  cbind(
    meta,
    Days = duration,
    Family = sel$family[1],
    Distance = sel$D[1],
    LCV = tau[1, 1],
    Lskewness = tau[1, 2],
    Lkurtosis = tau[1, 3],
    covariance_row(S),
    ValidDraws = sum(!is.na(sel$family[-1L])),
    as.data.frame(as.list(c(ci, freq)))
  )
}

projection_fitted_parameter_values <- function(parameters, family, valid) {
  parameters <- as.matrix(parameters)
  stopifnot(
    ncol(parameters) == 3L,
    length(family) == nrow(parameters),
    length(valid) == nrow(parameters)
  )
  same <- !is.na(family) & !is.na(family[1L]) & family == family[1L] & !is.na(valid) & valid
  same[is.na(same)] <- FALSE
  parameters[!same, ] <- NA_real_
  parameters
}

summarize_projections <- function(
  meta,
  L1,
  tau,
  base,
  nodes,
  settings,
  at_anchor = FALSE,
  observed = FALSE,
  allowed = NULL,
  base_cov = NULL,
  duration = 5L,
  fixed_fits = NULL
) {
  n <- length(L1)
  stopifnot(nrow(tau) == n, nrow(base) == n)
  if (is.null(allowed)) {
    allowed <- rep(TRUE, n)
  }
  covariance <- projection_covariance_state(meta, duration, tau, allowed, observed, at_anchor, base_cov)
  S <- covariance$S
  # Keep the analytical observed-anchor metric. All other bootstrap ratio
  # metrics condition on admissibility, before distribution fit failures.
  # This is covariance-weighted ranking; no nominal family acceptance test is added.
  changed <- select_projection_family(tau, S, nodes, allowed)
  if (duration != 5L) {
    return(list(
      duration = duration_summary(meta, duration, tau, S, changed, allowed, settings),
      covariance = covariance$audit
    ))
  }
  base_sel <- if (observed) {
    changed
  } else {
    select_projection_family(base[1, , drop = FALSE], base_cov, nodes)
  }
  # At the common anchor both cases have the same centre, covariance, selection
  # and bootstrap outcomes. Fixed family is held at the anchor point family.
  fixed_family <- rep(base_sel$family[1], n)
  if (at_anchor && !observed) {
    changed <- list(
      family = fixed_family,
      D = rep(base_sel$D[1], n),
      ties = rep(base_sel$ties[1], n),
      distances = base_sel$distances
    )
  }
  if (observed && at_anchor) {
    changed$family <- rep(changed$family[1], n)
  }
  cases <- if (observed) {
    list(Observed = list(tau = tau, sel = changed, allowed = allowed))
  } else {
    list(
      Fixed = list(
        tau = base,
        sel = list(family = fixed_family, D = rep(base_sel$D[1], n), ties = rep(base_sel$ties[1], n)),
        allowed = rep(TRUE, n)
      ),
      Changing = list(tau = tau, sel = changed, allowed = allowed)
    )
  }
  rows <- list()
  freqs <- list()
  fits_meta <- list()
  paired_values <- list()
  for (case in names(cases)) {
    a <- cases[[case]]
    family <- a$sel$family
    fits <- if (case == "Fixed" && !is.null(fixed_fits)) {
      fixed_fits
    } else {
      fit_unit_distributions(a$tau, family, a$allowed)
    }
    out <- evaluate_flows(L1, fits)
    # Parameter meanings differ by family. Their intervals condition on
    # the point-selected family; probabilities and quantiles retain all valid families.
    fitted_params <- projection_fitted_parameter_values(out$parameters, family, out$valid)
    v <- cbind(L1 = L1, a$tau, fitted_params, out$values)
    ratio_ok <- a$allowed & valid_ratios(a$tau)
    # Show admissible estimates and keep the others in the diagnostic table.
    v[!ratio_ok, RATIO_NAMES] <- NA_real_
    paired_values[[case]] <- v
    # Retain L1 even when the transported shape or distribution fit fails.
    cmeta <- cbind(
      meta,
      Case = case,
      Family = family[1],
      Distance = a$sel$D[1],
      TiedFamilies = a$sel$ties[1],
      PointFitIssue = out$issue[1]
    )
    q <- t(vapply(seq_len(ncol(v)), function(j) quantile_interval(v[, j], settings), numeric(7)))
    interval_scope <- ifelse(
      colnames(v) %in% colnames(fitted_params),
      "Point-selected family and successful distribution fit",
      ifelse(
        colnames(v) == "L1",
        "Finite L1 draws",
        ifelse(
          colnames(v) %in% RATIO_NAMES,
          "Admissible ratio draws",
          "Successful distribution fits; family can vary"
        )
      )
    )
    rows[[case]] <- cbind(
      cmeta[rep(1L, nrow(q)), , drop = FALSE],
      Metric = colnames(v),
      as.data.frame(q),
      IntervalScope = interval_scope
    )
    ok <- !is.na(family[-1]) & out$valid[-1]
    count <- table(factor(family[-1][ok], levels = names(nodes)))
    freqs[[case]] <- cbind(
      cmeta[rep(1L, length(count)), , drop = FALSE],
      BootstrapFamily = names(count),
      Fits = as.integer(count),
      RequestedDraws = settings$B,
      ValidFits = sum(ok),
      Frequency = as.integer(count) / settings$B
    )
    issue <- table(out$issue[-1])
    fits_meta[[case]] <- cbind(
      cmeta[rep(1L, length(issue)), , drop = FALSE],
      Issue = names(issue),
      Draws = as.integer(issue)
    )
  }
  list(
    scores = do.call(rbind, rows),
    frequency = do.call(rbind, freqs),
    issues = do.call(rbind, fits_meta),
    covariance = covariance$audit,
    differences = if (observed) {
      NULL
    } else {
      compare_projection_cases(
        meta,
        paired_values,
        settings,
        c(Fixed = base_sel$family[1], Changing = changed$family[1])
      )
    },
    region = cbind(
      meta,
      LCV = tau[1, 1],
      Lskewness = tau[1, 2],
      Lkurtosis = tau[1, 3],
      covariance_row(S),
      ValidRatioDraws = sum(
        !is.na(allowed[-1L]) & allowed[-1L] & valid_ratios(tau[-1L, , drop = FALSE])
      ),
      ValidPoint = allowed[1] && valid_ratios(tau)[1]
    ),
    distances = cbind(
      meta[rep(1L, length(nodes)), , drop = FALSE],
      Family = names(nodes),
      Distance = as.numeric(changed$distances)
    ),
    duration = duration_summary(meta, 5L, tau, S, changed, allowed, settings)
  )
}

run_projections <- function(
  root,
  validation,
  inputs,
  out,
  settings,
  width = window_length(),
  return_endpoint = FALSE
) {
  stopifnot(length(width) == 1L, is.finite(width), width == as.integer(width), width >= 4L)
  if (width != window_length()) {
    stop("Production width must equal the chronological calibration sample size.")
  }
  if (!isTRUE(model_state$screened)) {
    stop("Production requires the automatic ratio screen before model selection.")
  }
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  if (!is.null(inputs$index)) {
    utils::write.csv(inputs$index, file.path(out, "Retained_model_manifest.csv"), row.names = FALSE)
  }
  utils::write.csv(
    data.frame(
      Model = retained_models(),
      Scenarios = "ssp245; ssp585",
      WeightPerScenario = 1 / length(retained_models())
    ),
    file.path(out, "Retained_model_weights.csv"),
    row.names = FALSE
  )
  z <- projection_inputs(root, validation, inputs, width = width)
  obs <- z$obs
  ay <- z$years
  t0 <- z$end
  ss <- z$sources
  utils::write.csv(
    z$history_checks,
    file.path(out, "Historical_SSP_source_checks.csv"),
    row.names = FALSE
  )
  days <- c(1L, 5L, 7L)
  n <- settings$B + 1L
  ov <- lapply(days, function(k) setNames(obs[[paste0("Min", k)]], obs$Year))
  names(ov) <- as.character(days)
  if (any(values_for_years(ov[["5"]], ay) <= 0)) {
    stop("Nonpositive Goat calibration flow cannot support multiplicative QDM")
  }
  base_point <- lapply(ov, function(v) flow_ratio_statistics(values_for_years(v, ay)))
  nodes <- family_nodes(step = .001)
  base_family <- select_projection_family(
    matrix(base_point[["5"]]$tau, nrow = 1),
    base_point[["5"]]$S,
    nodes
  )$family[1]
  if (is.na(base_family)) {
    stop("Could not fit a valid final observed anchor family")
  }
  calibration <- do.call(
    rbind,
    lapply(ss, function(s) {
      q <- values_for_years(s$flow, s$fy)
      g <- values_for_years(ov[["5"]], s$fy)
      p <- values_for_years(s$precip, s$py)
      if (any(q <= 0)) {
        stop("Nonpositive QDM source-reference minimum: ", s$Series)
      }
      tau <- sample_lmoments(p)$tau
      if (any(!is.finite(tau))) {
        warning("Undefined precipitation ratios in ", s$Series)
      }
      data.frame(
        Series = s$Series,
        Model = s$Model,
        Scenario = s$Scenario,
        Source = s$Source,
        AnchorYear = t0,
        AnchorStart = min(ay),
        AnchorN = width,
        AnchorYears = source_years(ay),
        QDMFitN = length(s$fy),
        QDMFitYears = source_years(s$fy),
        PrecipFitN = length(s$py),
        PrecipFitYears = source_years(s$py),
        AnchorL1 = mean(values_for_years(ov[["5"]], ay)),
        QDMReferenceMean = mean(qdm_values(q, g, q)),
        AnchorFamily = base_family,
        Ratio = RATIO_NAMES,
        ObservedRatio = as.numeric(base_point[["5"]]$tau),
        SourcePrecipRatio = as.numeric(tau),
        Multiplier = as.numeric(projection_coefficients(5L)),
        Transfer = "Calibrated precipitation transfer",
        stringsAsFactors = FALSE,
        row.names = NULL
      )
    })
  )
  utils::write.csv(
    calibration,
    file.path(out, "Projection_source_calibration.csv"),
    row.names = FALSE,
    na = ""
  )
  coverage <- do.call(
    rbind,
    lapply(ss, function(s) {
      data.frame(
        Series = s$Series,
        Source = s$Source,
        Scenario = s$Scenario,
        AnchorYear = t0,
        QDMFitN = length(s$fy),
        PrecipFitN = length(s$py),
        LastFlowYear = max(as.integer(names(s$flow))),
        LastPrecipYear = max(as.integer(names(s$precip))),
        LastCombinedEndpoint = max(s$ends),
        CombinedEndpoints = length(s$ends)
      )
    })
  )
  utils::write.csv(coverage, file.path(out, "Projection_source_coverage.csv"), row.names = FALSE)
  utils::write.csv(
    obs[match(ay, obs$Year), ],
    file.path(out, sprintf("Projection_anchor_%d_observed_seasons.csv", width)),
    row.names = FALSE
  )
  raw_ledger <- do.call(
    rbind,
    lapply(ss, function(s) {
      y <- sort(unique(c(s$fy, s$py)))
      data.frame(
        Series = s$Series,
        Year = y,
        Goat = ov[["5"]][as.character(y)],
        RawFlow = s$flow[as.character(y)],
        Precip = s$precip[as.character(y)],
        UsedQDM = y %in% s$fy,
        UsedPrecip = y %in% s$py,
        row.names = NULL
      )
    })
  )
  utils::write.csv(
    raw_ledger,
    file.path(out, "Projection_calibration_annual_pairs.csv"),
    row.names = FALSE,
    na = ""
  )
  message(
    "Production anchor: ",
    min(ay),
    "–",
    t0,
    " (",
    width,
    " complete seasons); L1=",
    round(mean(values_for_years(ov[["5"]], ay)), 4),
    "; family ",
    base_family
  )
  early <- obs$Year[seq.int(width, nrow(obs))]
  endpoints <- sort(unique(c(early, unlist(lapply(ss, `[[`, "ends")))))
  one <- function(e) {
    active <- Filter(function(s) e %in% s$ends, ss)
    # No simulated production values prior to the common observed endpoint.
    if (e < t0) {
      active <- list()
    }
    ledger <- list(anchor = ay)
    oy <- tail(obs$Year[obs$Year <= e], width)
    if (e <= t0) {
      ledger$observed <- oy
    }
    windows <- lapply(active, function(s) {
      list(
        f = reference_window(s$fy, s$future_f, e, width),
        p = reference_window(s$py, s$future_p, e, width)
      )
    })
    model_ledgers <- list()
    for (id in names(active)) {
      s <- active[[id]]
      w <- windows[[id]]
      # Share the observed QDM reference across models. Resample each GCM separately.
      ledger[[paste0(id, "_gr")]] <- s$fy
      part <- setNames(list(s$fy, s$py, w$f, w$p), paste0(id, c("_fr", "_pr", "_ft", "_pt")))
      if (s$Source == "GCM") {
        model_ledgers[[s$Model]] <- c(model_ledgers[[s$Model]], part)
      } else {
        ledger <- c(ledger, part)
      }
    }
    ix <- align_projection_draws(ledger, settings$B, as.integer(settings$seed + e))
    for (j in seq_along(model_ledgers)) {
      # The two SSPs of a GCM use the same draw indices on their shared years.
      ix <- c(
        ix,
        projection_draws(
          model_ledgers[[j]],
          settings$B,
          as.integer(settings$seed + e + 10000L * match(names(model_ledgers)[j], ARCHIVE_MODELS))
        )
      )
    }
    baseline <- lapply(ov, function(v) moments_by_sample_size(samples_by_year(v, ix$anchor)))
    beta_draws <- setNames(lapply(days, function(k) coefficient_draws(k, settings)), as.character(days))
    stopifnot(all(vapply(
      beta_draws,
      function(b) is.matrix(b) && identical(dim(b), c(n, 3L)),
      logical(1)
    )))
    sample_counts <- do.call(
      rbind,
      lapply(names(ix), function(id) {
        data.frame(
          EndYear = e,
          Ledger = id,
          Draw = 0:settings$B,
          N = rowSums(!is.na(ix[[id]])),
          OriginalN = sum(!is.na(ix[[id]][1L, ]))
        )
      })
    )
    # Use one exact empirical-bootstrap covariance for the anchor family metric.
    output <- list()
    changes <- list()
    fixed_fits <- if (length(active)) {
      fit_unit_distributions(baseline[["5"]]$tau, rep(base_family, n))
    } else {
      NULL
    }
    add <- function(id, meta, L1, taus, allowed, observed = FALSE) {
      output[[id]] <<- summarize_projections(
        meta,
        L1,
        taus[["5"]],
        baseline[["5"]]$tau,
        nodes,
        settings,
        at_anchor = e == t0,
        observed = observed,
        allowed = allowed[["5"]],
        base_cov = base_point[["5"]]$S,
        fixed_fits = fixed_fits
      )
      for (k in c("1", "7")) {
        a <- summarize_projections(
          meta,
          L1,
          taus[[k]],
          baseline[[k]]$tau,
          nodes,
          settings,
          at_anchor = e == t0,
          observed = observed,
          allowed = allowed[[k]],
          base_cov = base_point[[k]]$S,
          duration = as.integer(k)
        )
        output[[id]]$duration <<- rbind(output[[id]]$duration, a$duration)
        output[[id]]$covariance <<- rbind(output[[id]]$covariance, a$covariance)
      }
    }
    if (e <= t0) {
      o <- lapply(ov, function(v) moments_by_sample_size(samples_by_year(v, ix$observed)))
      os <- list(
        Series = "Measured Goat",
        Model = "WSC 08NH004",
        Scenario = "observed",
        Source = "Observed"
      )
      meta <- projection_meta(os, e, oy, integer(), ay, integer(), t0)
      add(
        "Observed",
        meta,
        o[["5"]]$L1,
        lapply(o, `[[`, "tau"),
        lapply(o, function(x) rep(TRUE, n)),
        TRUE
      )
    }
    for (id in names(active)) {
      s <- active[[id]]
      w <- windows[[id]]
      getix <- function(x) ix[[paste0(id, "_", x)]]
      # Refits QDM in every draw on the available matched final-anchor years.
      fref <- samples_by_year(s$flow, getix("fr"))
      gref <- samples_by_year(ov[["5"]], getix("gr"))
      ft <- samples_by_year(s$flow, getix("ft"))
      q0 <- qdm_draw_means(fref, gref, fref)
      qt <- qdm_draw_means(ft, gref, fref)
      L1 <- baseline[["5"]]$L1 * qt / q0
      pr <- moments_by_sample_size(samples_by_year(s$precip, getix("pr")))$tau
      pt <- moments_by_sample_size(samples_by_year(s$precip, getix("pt")))$tau
      delta <- pt - pr
      delta[!is.finite(delta)] <- NA_real_
      # The shared observed anchor is preserved exactly in every draw.
      if (e == t0) {
        L1 <- baseline[["5"]]$L1
        delta[,] <- 0
      }
      taus <- setNames(
        lapply(names(baseline), function(k) baseline[[k]]$tau + beta_draws[[k]] * delta),
        names(baseline)
      )
      if (e == t0) {
        taus <- lapply(baseline, `[[`, "tau")
      }
      allowed <- lapply(taus, valid_ratios)
      meta <- projection_meta(s, e, w$f, w$p, s$fy, s$py, t0)
      changes[[id]] <- list(L1 = L1, tau = taus, valid = allowed, meta = meta)
      add(id, meta, L1, taus, allowed)
    }
    for (sc in c("ssp245", "ssp585")) {
      a <- Filter(function(x) x$meta$Scenario == sc, changes)
      if (!length(a)) {
        next
      }
      if (
        length(a) != length(retained_models()) ||
          !setequal(vapply(a, function(x) as.character(x$meta$Model), character(1)), retained_models())
      ) {
        stop(
          "Expected all ",
          length(retained_models()),
          " automatically retained members for ensemble ",
          sc,
          " in ",
          e
        )
      }
      mu <- Reduce(`+`, lapply(a, `[[`, "L1")) / length(a)
      tau <- setNames(
        lapply(as.character(days), function(k) {
          Reduce(`+`, lapply(a, function(x) x$tau[[k]])) / length(a)
        }),
        as.character(days)
      )
      valid <- setNames(
        lapply(as.character(days), function(k) {
          Reduce(`&`, lapply(a, function(x) x$valid[[k]])) & valid_ratios(tau[[k]])
        }),
        as.character(days)
      )
      meta <- a[[1]]$meta
      meta$Series <- paste("Ensemble", sc)
      meta$Model <- "Ensemble"
      meta$Source <- "Ensemble"
      # Exact member ledgers are exported individually. GCMs normally match.
      for (k in c("FlowYears", "PrecipYears", "QDMFitYears", "PrecipFitYears")) {
        if (length(unique(vapply(a, function(x) as.character(x$meta[[k]]), character(1)))) != 1L) {
          meta[[k]] <- "See individual member ledgers"
        }
      }
      id <- paste0("Ensemble_", sc)
      add(id, meta, mu, tau, valid)
      # The individual blocks below are recomputed on ONE regional draw set.
      # Standalone member covariances can use different admissibility subsets
      # and therefore must not be combined with these regional cross blocks.
      joint <- lapply(as.character(days), function(k) {
        member_tau <- setNames(
          lapply(a, function(x) x$tau[[k]]),
          vapply(a, function(x) as.character(x$meta$Model), character(1))
        )
        audit_regional_covariance(
          member_tau,
          rep(1 / length(a), length(a)),
          tau[[k]],
          valid[[k]],
          meta,
          as.integer(k)
        )
      })
      output[[id]]$regional_checks <- do.call(rbind, lapply(joint, `[[`, "checks"))
      output[[id]]$regional_blocks <- do.call(rbind, lapply(joint, `[[`, "blocks"))
    }
    if (e == t0) {
      # All point fits and every valid bootstrap draw at the anchor share the
      # same observed distribution. Compare reported intervals numerically.
      ref <- output$Observed$scores
      ref <- ref[
        match(c("L1", RATIO_NAMES, "Q05", "Q50", "Q95", "P_lt_0", "P_lt_2.7", "P_lt_3.7"), ref$Metric),
      ]
      for (id in setdiff(names(output), "Observed")) {
        for (case in c("Fixed", "Changing")) {
          v <- output[[id]]$scores
          v <- v[v$Case == case, ]
          v <- v[match(ref$Metric, v$Metric), ]
          stopifnot(isTRUE(all.equal(
            unname(as.matrix(v[c("Estimate", "Lower95", "Upper95")])),
            unname(as.matrix(ref[c("Estimate", "Lower95", "Upper95")])),
            tolerance = 1e-10,
            check.attributes = FALSE
          )))
        }
      }
    }
    if (length(output)) {
      output[[1L]]$sample_counts <- sample_counts
    }
    if (e %% 10L == 0L || e == t0) {
      message("Anchored projection window ending ", e)
    }
    output
  }
  # Optional entry point for a selected-year table check from annual inputs.
  if (isTRUE(return_endpoint)) {
    return(one)
  }
  # Run endpoint-level jobs in parallel on Unix; preserve deterministic seeds.
  workers <- if (.Platform$OS.type == "windows") 1L else min(settings$cores, length(endpoints))
  ans <- if (workers > 1L) {
    parallel::mclapply(endpoints, one, mc.cores = workers, mc.preschedule = TRUE)
  } else {
    lapply(endpoints, one)
  }
  if (any(vapply(ans, inherits, logical(1), "try-error"))) {
    stop(
      "Anchored projection worker failed: ",
      paste(ans[vapply(ans, inherits, logical(1), "try-error")], collapse = "\n")
    )
  }
  records <- do.call(c, ans)
  combine <- function(k) {
    a <- do.call(rbind, lapply(records, `[[`, k))
    rownames(a) <- NULL
    a
  }
  sample_counts <- combine("sample_counts")
  count_connection <- gzfile(file.path(out, "Projection_bootstrap_sample_counts.csv.gz"), "wt")
  tryCatch(
    utils::write.csv(sample_counts, count_connection, row.names = FALSE, na = ""),
    finally = close(count_connection)
  )
  tables <- list(
    scores = combine("scores"),
    frequency = combine("frequency"),
    issues = combine("issues"),
    region = combine("region"),
    distances = combine("distances"),
    duration = combine("duration"),
    differences = combine("differences"),
    covariance = combine("covariance"),
    regional_checks = combine("regional_checks"),
    regional_blocks = combine("regional_blocks")
  )
  a <- tables$scores[tables$scores$Metric == "L1" & tables$scores$Case == "Fixed", ]
  b <- tables$scores[tables$scores$Metric == "L1" & tables$scores$Case == "Changing", ]
  k <- function(d) paste(d$Series, d$EndYear, sep = "|")
  stopifnot(!anyDuplicated(k(a)), setequal(k(a), k(b)))
  b <- b[match(k(a), k(b)), ]
  stopifnot(isTRUE(all.equal(
    unname(as.matrix(a[c("Estimate", "Lower95", "Upper95")])),
    unname(as.matrix(b[c("Estimate", "Lower95", "Upper95")])),
    tolerance = 1e-12,
    check.attributes = FALSE
  )))
  writeLines(
    c(
      "Anchor: all observed, Arrow, PNWNAmet, member and ensemble point estimates and bands agree at final observed window.",
      "All fixed/changing L1 traces and bands agree.",
      paste0(
        "Automatically retained GCMs in each ensemble: ",
        length(retained_models()),
        "; excluded after ratio screening: ",
        if (length(excluded_model_names())) paste(excluded_model_names(), collapse = ", ") else "none",
        "."
      )
    ),
    file.path(out, "Projection_integration_checks.txt")
  )
  names_out <- c(
    scores = "Rolling_anchored_estimates.csv",
    frequency = "Bootstrap_family_frequencies.csv",
    issues = "Bootstrap_fit_issues.csv",
    region = "Joint_ratio_centres_covariance.csv",
    distances = "Family_Mahalanobis_distances.csv",
    duration = "Duration_family_chronology.csv",
    differences = "Rolling_anchored_case_differences.csv",
    covariance = "Covariance_audit.csv",
    regional_checks = "Regional_covariance_checks.csv",
    regional_blocks = "Regional_covariance_blocks.csv"
  )
  for (k in names(tables)) {
    utils::write.csv(tables[[k]], file.path(out, names_out[k]), row.names = FALSE, na = "")
  }
  writeLines(
    c(
      "PRODUCTION PROJECTIONS — regularized split-selected precipitation transfer",
      paste0(
        "Common anchor: last ",
        width,
        " complete approved Goat seasons; width equals the early-half paired calibration sample size: ",
        source_years(ay)
      ),
      paste0(
        "Observed anchor L1: ",
        mean(values_for_years(ov[["5"]], ay)),
        "; fixed point family: ",
        base_family
      ),
      "For each source, QDM is fitted on its available matched years within this anchor (no earlier years).",
      "L1(t)=Goat anchor L1 * mean(QDM source target)/mean(QDM source anchor).",
      qdm_method_note(),
      "tau_r(t)=Goat anchor tau_r + selected beta_r * (source precipitation target tau_r-source precipitation anchor tau_r), with August–September totals. Each duration uses its jointly selected regularized three-coefficient vector from the observed chronological 50/50 split.",
      "Arrow uses observed Creston precipitation; PNWNAmet and each GCM use their own precipitation and routed discharge.",
      paste0(
        "Separate explicit flow and precipitation ledgers start from available anchor years and append complete post-anchor seasons, retaining the latest at most ",
        width,
        "; shorter source overlap grows to that width. Report only endpoints with both sources available. No values are invented."
      ),
      "Source years before the anchor not in the observed ledger are excluded. No production forecast is drawn before gauge closure.",
      "Both fixed and changing shape cases have identical L1. Fixed family is selected at the observed anchor and held fixed; fixed ratios are resampled but do not change within a draw. Changing family is reselected in each valid draw after the anchor. All cases coincide at the anchor.",
      "Equal-weight GCM ensemble averages member L1 and ratios within each draw, retaining common anchor uncertainty; all automatically retained members must have valid target ratios for changing-shape fits. The central-target screen determines membership before production averaging, under the same rule for every candidate. A failure in either SSP excludes that model under both SSPs. No further member is silently dropped.",
      paste0(
        settings$B,
        " bootstrap replicates. The selected-coefficient bootstrap bank and observed/coeval historical source samples share the same paired annual multiplicities. Restricting a full paired-record draw to an overlapping subset produces variable bootstrap sample sizes; these are reported in Projection_bootstrap_sample_counts.csv.gz. Extra coeval years are resampled in shared membership strata. Free-running GCMs remain independently resampled by model, matching SSPs share year indices, and each uses the common observed QDM reference resample."
      ),
      "Paired annual seasons are assumed exchangeable within the early and later chronological blocks. The original sample sizes and exact year ledgers define every point estimate. Bootstrap subsets may have different counts after restriction; fewer than four seasons produce an undefined L-moment estimate, retained as a failed draw. GCM source/target shared-year strata preserve their fixed counts. Bands are pointwise; no simultaneous coverage is asserted.",
      "For projected transferred targets after the anchor, the family-ranking covariance uses admissible bootstrap ratio draws. Individual sources use their own admissibility event; ensembles use the common event that every retained member and the ensemble average are admissible. The same event is passed to family fitting. This is explicit conditional inference, not a correction that restores unconditional coverage.",
      "Covariance_audit.csv reports the single covariance used, admissible and rejected draw counts, and separate 2D/3D positive-definiteness flags. Rejected triplets are not clipped or replaced.",
      "Regional_covariance_blocks.csv contains full within-member and cross-member 3x3 blocks on identical joint draws. Off-diagonal blocks are not symmetric individually. On the common admissible draw set, Regional_covariance_checks.csv verifies covariance of the regional average equals A Omega A-transpose. The diagonal blocks on a regional mask need not equal standalone member covariance calculated on a member-specific mask.",
      "The observed anchor keeps the original exact empirical-bootstrap covariance of L-moments plus the first-order ratio delta method. Other observed windows use sample covariance of admissible ratio triplets. Anchor family selection and year-stratified bootstrap outcome intervals are distinct calculations. At the anchor the two production options still coincide exactly.",
      "The family metric is estimated once per endpoint and held fixed for bootstrap reselection (no nested bootstrap); the covariance estimate itself is not independently re-estimated in each draw.",
      "Unrestricted theoretical family grid: GEV, GLO, GNO, GPA, PE3. Profile over unrestricted L-CV using marginal 2D covariance. Only the L-skewness/L-kurtosis covariance must be positive definite for this ranking; full 3D region validity is reported separately. This is an adaptation of covariance-weighted family ranking, not the full bias-corrected 2015 acceptance procedure. No ratio clipping, denominator floor, fallback family or flow-support truncation. Negative modelled flow quantiles remain diagnostic.",
      "95% percentile limits are conditional on finite/successful draws, with valid/requested counts and failure reasons. Figures draw bands only for finite point estimates with at least 400 successful draws; HighSuccess flags >=95% success.",
      "Uncertainty is conditional on model ensemble, selected predictor, annual exchangeability, source availability and successful admissible fits. Shared-anchor and within-source dependence are preserved by aligned draws, including dependence between L1 and shape in fitted outcomes. Additional structural dependence between climate models and model-selection uncertainty are not estimated.",
      "Parameter intervals condition on the point-selected family and successful fitting. They never pool incompatible parameter meanings across families; diagnostic traces and ribbons break at family changes. Quantiles and shortfall probabilities retain all successfully fitted bootstrap families.",
      "Annual shortfall probability F(q) for thresholds 0, 2.7 and 3.7 m3/s; Q05/Q50/Q95 are fitted five-day September minima quantiles. Distribution parameter fits and 1-,5-,7-day shape/family chronology are exported.",
      "The selected regularized coefficient vectors are calibrated using both halves of the paired record. Their split-period scores are apparent calibration performance, not independent held-out validation. Selected coefficients and complete bootstrap selection audits are under Tables/Historical_validation/Observed."
    ),
    file.path(out, "Projection_methods.txt")
  )
  tables$anchor <- list(years = ay, end = t0, family = base_family)
  check_projection_differences(tables)
  writeLines(projection_comparison_method_lines(), file.path(out, "Comparison_methods.txt"))
  key <- data.frame(
    Family = c("GEV", "GLO", "GNO", "GPA", "PE3"),
    Parameter1 = c(rep("Location", 4), "Mean"),
    Parameter2 = c(rep("Scale", 4), "Standard deviation"),
    Parameter3 = c(rep("Shape", 4), "Skew"),
    SlotsInEstimateCSV = c(rep("Location; Scale; Shape", 5)),
    Interpretation = "lmomco parameterization; consult Family before comparing parameter slots"
  )
  utils::write.csv(key, file.path(out, "Fitted_parameter_key.csv"), row.names = FALSE)
  # The scientific outcomes are fitted probabilities and quantiles. Fitted
  # parameter names are family-specific, especially mean/SD/skew for PE3.
  labels <- tables$scores[tables$scores$Metric %in% c("Location", "Scale", "Shape"), ]
  j <- match(labels$Family, key$Family)
  col <- match(labels$Metric, c("Location", "Scale", "Shape"))
  labels$FittedParameterName <- as.matrix(key[c("Parameter1", "Parameter2", "Parameter3")])[cbind(
    j,
    col
  )]
  utils::write.csv(labels, file.path(out, "Rolling_fitted_parameters.csv"), row.names = FALSE, na = "")
  tables
}

compare_projection_cases <- function(
  meta,
  values,
  settings,
  families = c(Fixed = NA_character_, Changing = NA_character_)
) {
  stopifnot(all(c("Fixed", "Changing") %in% names(values)))
  a <- as.matrix(values$Fixed)
  b <- as.matrix(values$Changing)
  stopifnot(
    nrow(a) == settings$B + 1L,
    identical(dim(a), dim(b)),
    identical(colnames(a), colnames(b)),
    isTRUE(all.equal(a[, "L1"], b[, "L1"], tolerance = 1e-12, check.attributes = FALSE))
  )
  # Parameter differences are not pooled: parameter meanings can change
  # when the selected family changes. Compare probabilities, quantiles and
  # dimensionless ratio targets, which have common meanings across families.
  metrics <- intersect(
    c("L1", RATIO_NAMES, "P_lt_0", "P_lt_2.7", "P_lt_3.7", "Q05", "Q50", "Q95"),
    colnames(a)
  )
  do.call(
    rbind,
    lapply(metrics, function(metric) {
      paired <- is.finite(a[, metric]) & is.finite(b[, metric])
      delta <- rep(NA_real_, nrow(a))
      delta[paired] <- b[paired, metric] - a[paired, metric]
      q <- quantile_interval(delta, settings)
      boot <- delta[-1L]
      boot <- boot[is.finite(boot)]
      unit <- if (startsWith(metric, "P_lt_")) {
        "probability difference"
      } else if (metric %in% c("L1", "Q05", "Q50", "Q95")) {
        "m3/s"
      } else {
        "ratio difference"
      }
      cbind(
        meta,
        Difference = "Changing minus Fixed (L1 only)",
        Metric = metric,
        Unit = unit,
        FixedFamily = unname(families["Fixed"]),
        ChangingFamily = unname(families["Changing"]),
        FixedEstimate = a[1L, metric],
        ChangingEstimate = b[1L, metric],
        as.data.frame(as.list(q)),
        PairedValidDraws = length(boot),
        FixedValidDraws = sum(is.finite(a[-1L, metric])),
        ChangingValidDraws = sum(is.finite(b[-1L, metric])),
        ValidFraction = length(boot) / settings$B,
        ConditionalOnValidPairs = length(boot) < settings$B,
        BootstrapFractionPositive = if (length(boot)) mean(boot > 0) else NA_real_,
        BootstrapFractionNegative = if (length(boot)) mean(boot < 0) else NA_real_,
        IntervalExcludesZero = if (q["BandAvailable"] == 1L) {
          q["Lower95"] > 0 || q["Upper95"] < 0
        } else {
          NA
        },
        row.names = NULL
      )
    })
  )
}

# Integrity checks specific to the scientific comparison. These are structural
# identities, not a test that either scientific model is preferred by the data.
check_projection_differences <- function(tables) {
  d <- tables$differences
  stopifnot(
    is.data.frame(d),
    nrow(d) > 0L,
    all(d$PairedValidDraws <= d$FixedValidDraws),
    all(d$PairedValidDraws <= d$ChangingValidDraws),
    all(d$PairedValidDraws <= d$RequestedDraws)
  )
  zero <- d$Metric == "L1" | d$EndYear == tables$anchor$end
  z <- unlist(d[zero, c("Estimate", "Lower95", "Upper95")], use.names = FALSE)
  stopifnot(all(abs(z[is.finite(z)]) < 1e-10))
  invisible(TRUE)
}

projection_comparison_method_lines <- function() {
  c(
    "FULLY CHANGING DISTRIBUTION VERSUS L1-ONLY CHANGE",
    "Both options share the identical QDM-derived L1 in each source/window and each bootstrap replicate.",
    "Fixed (L1-only): the final observed calibration-sized family and unit-mean fitted distribution are retained. Location and scale in discharge units are multiplied by the changing L1; dimensionless shape and family do not evolve.",
    "Changing: current precipitation-transferred L-moment ratios and admissibility-conditional joint covariance rank theoretical families after the anchor; distribution parameters are fitted anew with the same changing L1. Bootstrap draws reselect the family using the fixed endpoint metric. Only admissibility-conditional ratio covariance is used.",
    "At the observed anchor the point-selected family is shared and held in both cases, including bootstrap draws, so the two options coincide exactly there. Anchor parameter uncertainty is included in both options.",
    "The transferred L-kurtosis informs closest-family selection; the selected three-parameter distribution is fitted from L1, L2 and L3. A generic transferred ratio triplet need not lie exactly on any theoretical family curve.",
    "Fitted parameter slots differ by family: PE3 uses mean, standard deviation and skew; GEV/GLO/GNO/GPA use their lmomco location, scale and shape parameterizations. Parameter intervals condition on the point-selected family; cross-family parameter-slot differences are not pooled as a scientific outcome. Common probability and quantile outcomes retain all valid selected families.",
    "Rolling_anchored_case_differences.csv subtracts Fixed from Changing within the same bootstrap replicate before computing percentile limits. This preserves the shared L1 and anchor covariance; it is not subtraction of independent marginal limits.",
    "Probability differences are stored on the probability scale and shown in percentage points. Quantile differences are in m3/s. Positive shortfall differences indicate greater shortfall probability under the fully changing option.",
    "Differences use draws on which both fits are valid; paired successful counts, each option's successful counts and conditionality are exported. Fewer than 400 valid pairs suppress figure bands. The pointwise intervals do not provide a simultaneous test across all overlapping windows.",
    "The fraction of paired bootstrap differences above zero is descriptive resampling evidence, not a posterior probability or a calibrated multiple-window significance test."
  )
}

# Projection membership and diagnostics ----

# Screen the central five-day ratios for projection. The historical comparison uses all models.

screen_projection_models <- function(anchor_data = NULL, out_dir, centres = NULL) {
  archived <- ARCHIVE_MODELS
  scenarios <- c("ssp245", "ssp585")
  ratios <- RATIO_NAMES
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  if (!length(archived) || anyNA(archived) || anyDuplicated(archived)) {
    stop("The archived model roster is undefined or duplicated.")
  }

  # Every archived model must have both scenarios and all expected windows.
  check_roster <- function(d) {
    stopifnot(all(c("Model", "Scenario") %in% names(d)))
    keys <- unique(d[c("Model", "Scenario")])
    if (
      anyNA(keys) ||
        !setequal(as.character(keys$Model), archived) ||
        !setequal(as.character(keys$Scenario), scenarios) ||
        nrow(keys) != length(archived) * length(scenarios) ||
        any(
          table(factor(keys$Model, levels = archived), factor(keys$Scenario, levels = scenarios)) != 1L
        )
    ) {
      stop("Cannot screen an incomplete archived model/scenario roster.")
    }
    invisible(TRUE)
  }
  if (is.null(centres)) {
    if (is.null(anchor_data)) {
      stop("Projection screening requires archived anchor inputs or raw central ratios.")
    }
    z <- anchor_data
    ay <- as.integer(z$years)
    t0 <- as.integer(z$end)
    if (length(ay) != window_length() || anyNA(ay) || anyDuplicated(ay) || max(ay) != t0) {
      stop("Projection screening requires the final calibration-sized observed anchor ledger.")
    }
    sources <- Filter(function(s) identical(s$Source, "GCM"), z$sources)
    if (!length(sources)) {
      stop("No archived GCMs available for the production screen.")
    }
    keys <- do.call(
      rbind,
      lapply(sources, function(s) {
        data.frame(Series = s$Series, Model = s$Model, Scenario = s$Scenario, stringsAsFactors = FALSE)
      })
    )
    check_roster(keys)
    if (anyDuplicated(keys$Series) || anyDuplicated(keys[c("Model", "Scenario")])) {
      stop("More than one archived source exists for a model/scenario in the production screen.")
    }
    base <- sample_lmoments(z$obs$Min5[match(ay, z$obs$Year)])$tau
    centres <- do.call(
      rbind,
      lapply(sources, function(s) {
        if (!length(s$ends) || anyNA(s$ends) || anyDuplicated(s$ends)) {
          stop("Undefined or duplicate projection endpoints for ", s$Series)
        }
        reference <- sample_lmoments(values_for_years(s$precip, s$py))$tau
        do.call(
          rbind,
          lapply(sort(s$ends), function(e) {
            years <- reference_window(s$py, s$future_p, e)
            current <- sample_lmoments(values_for_years(s$precip, years))$tau
            delta <- current - reference
            delta[!is.finite(delta)] <- NA_real_
            # Match the production central-point convention at the shared anchor.
            if (e == t0) {
              delta[] <- 0
            }
            beta <- projection_coefficients(5L)
            target <- base + beta * delta
            data.frame(
              Series = s$Series,
              Model = s$Model,
              Scenario = s$Scenario,
              Source = "GCM",
              Days = 5L,
              EndYear = as.integer(e),
              AnchorYear = t0,
              PrecipStart = min(years),
              PrecipN = length(years),
              PrecipYears = source_years(years),
              PrecipFitN = length(s$py),
              PrecipFitYears = source_years(s$py),
              LCV = unname(target[1]),
              Lskewness = unname(target[2]),
              Lkurtosis = unname(target[3]),
              AnchorLCV = unname(base[1]),
              AnchorLskewness = unname(base[2]),
              AnchorLkurtosis = unname(base[3]),
              SourceReferenceLCV = unname(reference[1]),
              SourceReferenceLskewness = unname(reference[2]),
              SourceReferenceLkurtosis = unname(reference[3]),
              SourceTargetLCV = unname(current[1]),
              SourceTargetLskewness = unname(current[2]),
              SourceTargetLkurtosis = unname(current[3]),
              PrecipChangeLCV = unname(delta[1]),
              PrecipChangeLskewness = unname(delta[2]),
              PrecipChangeLkurtosis = unname(delta[3]),
              CoefficientLCV = unname(beta[1]),
              CoefficientLskewness = unname(beta[2]),
              CoefficientLkurtosis = unname(beta[3]),
              Transfer = "Calibrated precipitation transfer",
              stringsAsFactors = FALSE
            )
          })
        )
      })
    )
  } else {
    if (is.character(centres) && length(centres) == 1L) {
      centres <- utils::read.csv(centres, stringsAsFactors = FALSE)
    }
    if (!is.data.frame(centres)) {
      stop("Expected a table of raw central projection ratios.")
    }
    if ("Source" %in% names(centres)) {
      centres <- centres[which(centres$Source == "GCM"), , drop = FALSE]
    }
    if ("Days" %in% names(centres)) {
      centres <- centres[which(centres$Days == 5L), , drop = FALSE]
    }
    if (!all(c("Model", "Scenario", "EndYear", "AnchorYear", ratios) %in% names(centres))) {
      stop("Raw screening centres are missing model identity, endpoints, anchor or ratio columns.")
    }
    centres <- centres[which(centres$Scenario %in% scenarios), , drop = FALSE]
    if (!"Series" %in% names(centres)) {
      centres$Series <- paste(centres$Model, centres$Scenario)
    }
    centres$Source <- "GCM"
    centres$Days <- 5L
  }
  check_roster(centres)
  if (
    anyNA(centres[c("Series", "Model", "Scenario", "EndYear", "AnchorYear")]) ||
      anyDuplicated(centres[c("Model", "Scenario", "EndYear")]) ||
      any(centres$EndYear != as.integer(centres$EndYear)) ||
      any(centres$AnchorYear != as.integer(centres$AnchorYear)) ||
      length(unique(centres$AnchorYear)) != 1L
  ) {
    stop("Missing or inconsistent identity/endpoint values in the production screen.")
  }
  t0 <- as.integer(unique(centres$AnchorYear))
  if (any(centres$EndYear < t0)) {
    stop("A production-screen endpoint precedes the observed anchor.")
  }
  expected_years <- seq.int(t0, max(centres$EndYear))
  group_key <- paste(centres$Model, centres$Scenario, sep = "|")
  groups <- split(seq_len(nrow(centres)), group_key)
  complete <- vapply(
    groups,
    function(i) {
      identical(sort(as.integer(centres$EndYear[i])), as.integer(expected_years)) &&
        length(unique(centres$Series[i])) == 1L
    },
    logical(1)
  )
  if (any(!complete)) {
    stop(
      "Cannot screen incomplete or inconsistent projection endpoint coverage: ",
      paste(names(groups)[!complete], collapse = ", "),
      ". Every archived run must have all endpoints ",
      min(expected_years),
      "-",
      max(expected_years),
      "."
    )
  }
  centres <- centres[
    order(match(centres$Model, archived), match(centres$Scenario, scenarios), centres$EndYear),
    ,
    drop = FALSE
  ]
  rownames(centres) <- NULL
  # Score each central estimate against the population bounds.
  centres <- lm_ratio_audit(centres, ratios)
  codes <- c(
    UNDEFINED_RATIO = "Undefined L-moment ratio",
    LCV_OUTSIDE_OPEN_UNIT_INTERVAL = "L-CV outside (0,1)",
    LSKEWNESS_OUTSIDE_OPEN_UNIT_INTERVAL = "L-skewness outside (-1,1)",
    LSKEWNESS_BELOW_LCV_BOUND = "L-skewness below nonnegative L-CV bound",
    LKURTOSIS_AT_OR_ABOVE_ONE = "L-kurtosis >= 1",
    LKURTOSIS_BELOW_SKEWNESS_BOUND = "L-kurtosis below L-skewness bound"
  )
  issue_codes <- function(issue) {
    if (!nzchar(issue)) {
      return("")
    }
    parts <- strsplit(issue, "; ", fixed = TRUE)[[1L]]
    i <- match(parts, unname(codes))
    if (anyNA(i)) {
      stop("Unrecognized L-moment screening reason: ", paste(parts[is.na(i)], collapse = "; "))
    }
    paste(names(codes)[i], collapse = "; ")
  }
  centres$FailureReasonCodes <- vapply(centres$LMRatioIssue, issue_codes, character(1))
  centres$SkewnessLowerBound <- 2 * centres$LCV - 1
  centres$SkewnessBoundMargin <- centres$Lskewness - centres$SkewnessLowerBound
  centres$KurtosisLowerBound <- (5 * centres$Lskewness^2 - 1) / 4
  centres$KurtosisBoundMargin <- centres$Lkurtosis - centres$KurtosisLowerBound
  year_ranges <- function(y) {
    y <- sort(unique(as.integer(y)))
    if (!length(y)) {
      return("")
    }
    blocks <- split(y, cumsum(c(TRUE, diff(y) != 1L)))
    paste(
      vapply(
        blocks,
        function(v) {
          if (length(v) == 1L) {
            as.character(v)
          } else {
            paste0(min(v), "-", max(v))
          }
        },
        character(1)
      ),
      collapse = "; "
    )
  }
  combined <- function(x) {
    x <- x[nzchar(x)]
    if (!length(x)) {
      return("")
    }
    paste(unique(unlist(strsplit(x, "; ", fixed = TRUE), use.names = FALSE)), collapse = "; ")
  }
  summary <- do.call(
    rbind,
    lapply(archived, function(model) {
      do.call(
        rbind,
        lapply(scenarios, function(sc) {
          a <- centres[centres$Model == model & centres$Scenario == sc, , drop = FALSE]
          bad <- !a$ValidLMRatios
          data.frame(
            Model = model,
            Scenario = sc,
            Series = a$Series[1L],
            Days = 5L,
            AnchorYear = t0,
            FirstEndpoint = min(a$EndYear),
            LastEndpoint = max(a$EndYear),
            ExpectedWindows = length(expected_years),
            Windows = nrow(a),
            ValidWindows = sum(!bad),
            InvalidWindows = sum(bad),
            PassedThisScenario = !any(bad),
            InvalidEndingYears = year_ranges(a$EndYear[bad]),
            ReasonCodes = combined(a$FailureReasonCodes[bad]),
            Reasons = combined(a$LMRatioIssue[bad]),
            stringsAsFactors = FALSE
          )
        })
      )
    })
  )
  passed <- vapply(
    archived,
    function(model) all(summary$PassedThisScenario[summary$Model == model]),
    logical(1)
  )
  retained <- archived[passed]
  excluded <- archived[!passed]
  count <- length(retained)
  membership <- do.call(
    rbind,
    lapply(archived, function(model) {
      a <- summary[summary$Model == model, , drop = FALSE]
      failed <- a[!a$PassedThisScenario, , drop = FALSE]
      include <- model %in% retained
      data.frame(
        Model = model,
        Included = include,
        IncludedInProduction = include,
        Scenarios = paste(scenarios, collapse = "; "),
        Decision = if (include) "PASS" else "FAIL",
        WeightPerScenario = if (include && count > 0L) 1 / count else 0,
        ScreenedWindows = sum(a$Windows),
        InvalidWindows = sum(a$InvalidWindows),
        TriggerScenarios = paste(failed$Scenario, collapse = "; "),
        InvalidEndingYears = if (nrow(failed)) {
          paste(paste0(failed$Scenario, ": ", failed$InvalidEndingYears), collapse = " | ")
        } else {
          ""
        },
        ReasonCodes = combined(failed$ReasonCodes),
        Reasons = combined(failed$Reasons),
        stringsAsFactors = FALSE
      )
    })
  )
  centres$IncludedInProduction <- centres$Model %in% retained
  summary$IncludedInProduction <- summary$Model %in% retained
  summary$WeightPerScenario <- membership$WeightPerScenario[match(summary$Model, membership$Model)]
  status <- if (count) "OK" else "NO_RETAINED_MODELS"
  write <- function(x, name) utils::write.csv(x, file.path(out_dir, name), row.names = FALSE, na = "")
  write(membership, "Model_membership.csv")
  write(summary, "Model_screen_summary.csv")
  write(centres, "Model_screen_windows.csv")
  write(centres[!centres$ValidLMRatios, , drop = FALSE], "Model_screen_failures.csv")
  write(
    data.frame(
      Status = status,
      ArchivedModels = length(archived),
      RetainedModels = count,
      ExcludedModels = length(excluded),
      Scenarios = length(scenarios),
      Days = 5L,
      AnchorYear = t0,
      FirstEndpoint = min(expected_years),
      LastEndpoint = max(expected_years),
      ExpectedWindowsPerScenario = length(expected_years)
    ),
    "Model_screen_status.csv"
  )
  writeLines(
    c(
      "AUTOMATIC PRODUCTION MODEL SCREEN",
      "Every archived model remains in historical performance evaluation. This gate applies to subsequent production projections only.",
      "For every original GCM and both SSP scenarios, recompute the central five-day transported L-CV, L-skewness and L-kurtosis at every anchored projection endpoint.",
      "Use the same calibration-sized observed anchor, precipitation reference/target ledgers, selected regularized coefficient and anchored-difference formula as anchor_run. At the observed anchor the precipitation-ratio change is exactly zero.",
      "The lm_ratio_issue() function is the sole ratio-validity rule. Necessary nonnegative-population constraints include L-skewness >= 2*L-CV - 1 and the general L-skewness/L-kurtosis bound, with tolerance 1e-12 on those lower bounds. Raw finite target ratios are retained; no clipping, epsilon floor or fallback family is used.",
      "If any central target fails in either scenario, exclude that entire model from both SSP production ensembles. Every surviving model receives equal weight 1/M. No model name is privileged.",
      "The original archived model/scenario roster and complete shared projection-endpoint calendar are required. An incomplete scoring domain is an explicit input error; an untested model cannot silently pass.",
      "Bootstrap draw failure, historical held-out L1 rank and proximity to a particular candidate family curve are not screening criteria. Bootstrap uncertainty is calculated only after this central-target gate.",
      "This is a framework-specific admissibility screen applied across the full projection horizon, not independent historical skill validation or a finding about general climate-model quality.",
      paste0("Models retained: ", if (count) paste(retained, collapse = "; ") else "none"),
      paste0("Models excluded: ", if (length(excluded)) paste(excluded, collapse = "; ") else "none"),
      paste0("Status: ", status)
    ),
    file.path(out_dir, "Model_screen_methods.txt")
  )
  message(
    "Automatic production ratio screen: ",
    count,
    "/",
    length(archived),
    " archived models retained; ",
    length(excluded),
    " excluded under both SSPs."
  )
  list(
    retained = retained,
    excluded = excluded,
    summary = summary,
    windows = centres,
    membership = membership,
    status = status
  )
}

exclusion_ratio_diagnostics <- function(
  anchor_data = NULL,
  theory,
  out_dir,
  pdf,
  png = NULL,
  centres = NULL,
  screen = NULL
) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  ratios <- RATIO_NAMES
  if (!is.null(screen)) {
    if (!all(c("excluded", "windows") %in% names(screen))) {
      stop("Malformed automatic-screen result")
    }
    centres <- screen$windows
  }
  if (is.null(centres)) {
    if (is.null(anchor_data)) {
      stop("Diagnostics require archived anchor inputs or audited ratio centres")
    }
    z <- anchor_data
    ay <- z$years
    t0 <- z$end
    base <- sample_lmoments(z$obs$Min5[match(ay, z$obs$Year)])$tau
    sources <- Filter(function(s) s$Source == "GCM", z$sources)
    centres <- do.call(
      rbind,
      lapply(sources, function(s) {
        ref <- sample_lmoments(values_for_years(s$precip, s$py))$tau
        do.call(
          rbind,
          lapply(s$ends, function(e) {
            py <- reference_window(s$py, s$future_p, e)
            pt <- sample_lmoments(values_for_years(s$precip, py))$tau
            factor <- pt / ref
            factor[!is.finite(factor)] <- NA_real_
            tau <- if (e == t0) base else base * factor
            data.frame(
              Series = s$Series,
              Model = s$Model,
              Scenario = s$Scenario,
              Source = s$Source,
              EndYear = e,
              AnchorYear = t0,
              PrecipN = length(py),
              PrecipYears = source_years(py),
              LCV = unname(tau[1]),
              Lskewness = unname(tau[2]),
              Lkurtosis = unname(tau[3]),
              stringsAsFactors = FALSE
            )
          })
        )
      })
    )
  }
  if (is.character(centres) && length(centres) == 1L) {
    centres <- utils::read.csv(centres, stringsAsFactors = FALSE)
  }
  required <- c("Model", "Scenario", "EndYear", "AnchorYear", ratios)
  if (!all(required %in% names(centres))) {
    stop(
      "Missing five-day ratio-screen columns: ",
      paste(setdiff(required, names(centres)), collapse = ", ")
    )
  }
  if ("Source" %in% names(centres)) {
    centres <- centres[centres$Source == "GCM", , drop = FALSE]
  }
  centres <- centres[centres$Scenario %in% c("ssp245", "ssp585"), , drop = FALSE]
  if (!nrow(centres) || anyDuplicated(centres[c("Model", "Scenario", "EndYear")])) {
    stop("Empty or duplicate archived five-day targets")
  }
  centres <- centres[order(centres$Model, centres$Scenario, centres$EndYear), , drop = FALSE]
  centres <- lm_ratio_audit(centres, ratios)
  if (!is.null(screen)) {
    excluded <- as.character(screen$excluded)
  } else {
    excluded <- sort(unique(as.character(centres$Model[!centres$ValidLMRatios])))
  }
  if (any(!excluded %in% centres$Model)) {
    stop("Screen rejects a model absent from its diagnostic windows")
  }
  centres$KurtosisLowerBound <- (5 * centres$Lskewness^2 - 1) / 4
  centres$KurtosisBoundMargin <- centres$Lkurtosis - centres$KurtosisLowerBound
  centres$IncludedInProduction <- !(centres$Model %in% excluded)
  ranges <- function(y) {
    y <- sort(unique(as.integer(y)))
    if (!length(y)) {
      return("")
    }
    blocks <- split(y, cumsum(c(TRUE, diff(y) != 1L)))
    paste(
      vapply(
        blocks,
        function(v) if (length(v) == 1L) as.character(v) else paste0(min(v), "-", max(v)),
        character(1)
      ),
      collapse = "; "
    )
  }
  groups <- split(centres, paste(centres$Model, centres$Scenario, sep = " / "))
  summary <- do.call(
    rbind,
    lapply(groups, function(a) {
      bad <- !a$ValidLMRatios
      data.frame(
        Model = a$Model[1],
        Scenario = a$Scenario[1],
        Windows = nrow(a),
        InvalidWindows = sum(bad),
        InvalidPct = 100 * mean(bad),
        InvalidEndingYears = ranges(a$EndYear[bad]),
        BelowKurtosisBound = sum(is.finite(a$KurtosisBoundMargin) & a$KurtosisBoundMargin < -1e-12),
        MinimumKurtosisBoundMargin = if (any(is.finite(a$KurtosisBoundMargin))) {
          min(a$KurtosisBoundMargin, na.rm = TRUE)
        } else {
          NA_real_
        },
        IncludedInProduction = a$IncludedInProduction[1],
        stringsAsFactors = FALSE
      )
    })
  )
  utils::write.csv(
    centres,
    file.path(out_dir, "Archived_GCM_ratio_bounds.csv"),
    row.names = FALSE,
    na = ""
  )
  utils::write.csv(
    summary,
    file.path(out_dir, "Archived_GCM_invalid_window_summary.csv"),
    row.names = FALSE,
    na = ""
  )
  utils::write.csv(
    centres[centres$Model %in% excluded, , drop = FALSE],
    file.path(out_dir, "Automatically_excluded_ratio_bounds.csv"),
    row.names = FALSE,
    na = ""
  )
  utils::write.csv(
    centres[!centres$ValidLMRatios, , drop = FALSE],
    file.path(out_dir, "Automatically_failed_ratio_windows.csv"),
    row.names = FALSE,
    na = ""
  )
  if (!all(c("Family", "Lskew", "Lkurt") %in% names(theory))) {
    stop("Missing theoretical curve columns")
  }
  families <- names(theory_surface_style$colours)
  fc <- theory_surface_style$colours
  if (!all(families %in% theory$Family)) {
    stop("Every diagnostic must retain all five theoretical family curves")
  }
  scenario_label <- function(sc) if (sc == "ssp245") "SSP2-4.5" else "SSP5-8.5"
  draw <- function(model = NULL) {
    if (is.null(model)) {
      graphics::par(mfrow = c(1, 1), mar = c(2, 2, 2, 2), oma = rep(0, 4), family = paper_font())
      graphics::plot.new()
      graphics::text(
        .5,
        .68,
        "All archived models passed the projection admissibility screen",
        font = 2,
        cex = 1.25
      )
      graphics::text(
        .5,
        .53,
        sprintf(
          "%d models; both SSP scenarios; %d central five-day target windows checked.",
          length(unique(centres$Model)),
          nrow(centres)
        ),
        cex = 1
      )
      graphics::text(.5, .42, "No model was removed from the production ensemble.", cex = 1)
      graphics::text(
        .5,
        .28,
        "The screen uses population admissibility of the transported L-moment ratios.\nHistorical L1 performance and bootstrap fit failures do not determine the roster.",
        cex = .9
      )
      return(invisible(NULL))
    }
    selected <- centres[centres$Model == model, , drop = FALSE]
    if (!setequal(unique(selected$Scenario), c("ssp245", "ssp585"))) {
      stop("Rejected model is missing a scenario in the diagnostic")
    }
    good <- is.finite(selected$Lskewness) & is.finite(selected$Lkurtosis)
    xr <- range(c(-.10, .65, selected$Lskewness[good]))
    xr <- xr + c(-1, 1) * max(.035, diff(xr) * .04)
    visible <- theory$Lskew >= xr[1] & theory$Lskew <= xr[2] & is.finite(theory$Lkurt)
    boundary_x <- seq(max(-1, xr[1]), min(1, xr[2]), length.out = 1001L)
    boundary_y <- (5 * boundary_x^2 - 1) / 4
    yr <- range(c(-.05, selected$Lkurtosis[good], theory$Lkurt[visible], boundary_y), finite = TRUE)
    yr <- yr + c(-1, 1) * max(.025, diff(yr) * .035)
    paper_panel_layout(1L, legend_height = .22, mar = c(3.6, 4, 2.5, 1.1))
    for (sc in c("ssp245", "ssp585")) {
      a <- selected[selected$Scenario == sc, ]
      a <- a[order(a$EndYear), ]
      graphics::plot(
        NA,
        xlim = xr,
        ylim = yr,
        xlab = "L-skewness",
        ylab = "L-kurtosis",
        main = sprintf(
          "(%s) %s: %d / %d inadmissible windows",
          if (sc == "ssp245") "a" else "b",
          scenario_label(sc),
          sum(!a$ValidLMRatios),
          nrow(a)
        ),
        cex.main = .95
      )
      graphics::polygon(
        c(boundary_x, rev(boundary_x)),
        c(boundary_y, rep(yr[1], length(boundary_x))),
        col = "gray94",
        border = NA
      )
      if (xr[1] < -1) {
        graphics::rect(xr[1], yr[1], -1, yr[2], col = "gray94", border = NA)
      }
      if (xr[2] > 1) {
        graphics::rect(1, yr[1], xr[2], yr[2], col = "gray94", border = NA)
      }
      if (yr[2] > 1) {
        graphics::rect(xr[1], 1, xr[2], yr[2], col = "gray94", border = NA)
      }
      graphics::lines(boundary_x, boundary_y, col = "gray25", lty = 2, lwd = 1.3)
      for (f in families) {
        v <- unique(theory[theory$Family == f, c("Lskew", "Lkurt")])
        v <- v[order(v$Lskew), ]
        graphics::lines(v$Lskew, v$Lkurt, col = fc[f], lty = paper_family_lty[f], lwd = 1)
      }
      graphics::lines(a$Lskewness, a$Lkurtosis, col = "gray55", lwd = .75)
      ok <- a$ValidLMRatios
      graphics::points(a$Lskewness[ok], a$Lkurtosis[ok], pch = 16, col = "#32678A", cex = .53)
      graphics::points(
        a$Lskewness[!ok],
        a$Lkurtosis[!ok],
        pch = 4,
        col = "#AD3632",
        cex = .85,
        lwd = 1.15
      )
      anchor <- which(a$EndYear == a$AnchorYear)
      if (length(anchor)) {
        graphics::points(
          a$Lskewness[anchor],
          a$Lkurtosis[anchor],
          pch = 21,
          bg = "white",
          col = "black",
          cex = 1.15,
          lwd = 1.25
        )
      }
      finite <- which(is.finite(a$Lskewness) & is.finite(a$Lkurtosis))
      if (length(finite)) {
        last <- tail(finite, 1L)
        graphics::points(
          a$Lskewness[last],
          a$Lkurtosis[last],
          pch = 22,
          col = "black",
          bg = "white",
          cex = .8
        )
        graphics::text(
          a$Lskewness[last],
          a$Lkurtosis[last],
          labels = a$EndYear[last],
          pos = 3,
          cex = .72,
          offset = .5
        )
      }
      bad <- which(!ok & is.finite(a$KurtosisBoundMargin))
      if (length(bad)) {
        worst <- bad[which.min(a$KurtosisBoundMargin[bad])]
        graphics::text(
          a$Lskewness[worst],
          a$Lkurtosis[worst],
          labels = a$EndYear[worst],
          pos = 4,
          cex = .73,
          col = "#AD3632",
          offset = .45
        )
      }
      missing <- sum(!is.finite(a$Lskewness) | !is.finite(a$Lkurtosis))
      if (missing) {
        graphics::mtext(
          sprintf("%d undefined ratio pairs recorded in the audit CSV", missing),
          side = 3,
          line = .25,
          cex = .7,
          col = "#AD3632"
        )
      }
    }
    paper_legend_panel()
    graphics::legend(
      .5,
      .76,
      legend = c(families, "Population lower bound"),
      col = c(unname(fc), "gray25"),
      lty = c(unname(paper_family_lty[families]), 2),
      lwd = 1.1,
      xjust = .5,
      yjust = .5,
      ncol = 6,
      bty = "n",
      cex = .96
    )
    graphics::legend(
      .5,
      .28,
      legend = c(
        "Admissible ratios",
        "Inadmissible ratios",
        "Observed reference",
        "Last endpoint",
        "Inadmissible region"
      ),
      col = c("#32678A", "#AD3632", "black", "black", "gray80"),
      pch = c(16, 4, 21, 22, 15),
      pt.bg = "white",
      pt.cex = 1.3,
      xjust = .5,
      yjust = .5,
      ncol = 5,
      bty = "n",
      cex = .93
    )
    graphics::mtext(
      paste(model, "— automatic projection-screen failure"),
      3,
      outer = TRUE,
      line = .75,
      font = 2,
      cex = 1.15
    )
  }
  pages <- if (length(excluded)) as.list(excluded) else list(NULL)
  paper_export(
    function() {
      for (model in pages) {
        draw(model)
      }
    },
    pdf,
    NULL,
    width = 13.8,
    height = 8.3
  )
  png_files <- character()
  if (!is.null(png)) {
    for (i in seq_along(pages)) {
      name <- if (i == 1L) {
        png
      } else {
        paste0(
          sub("[.]png$", "", png, ignore.case = TRUE),
          "_",
          gsub("[^A-Za-z0-9_-]", "_", pages[[i]]),
          ".png"
        )
      }
      paper_export(function() draw(pages[[i]]), NULL, name, width = 13.8, height = 8.3)
      png_files <- c(png_files, name)
    }
  }
  notes <- c(
    "AUTOMATIC PROJECTION ADMISSIBILITY DIAGNOSTIC",
    "All archived models remain in historical evaluation before this production screen.",
    "The production screen checks central five-day September L-moment ratio targets under both scenarios from the common observed anchor.",
    "Targets are not clipped. Failure in either scenario rejects that model from both production scenarios.",
    "Historical L1 ranks and bootstrap fit failures do not determine which models pass this screen.",
    if (length(excluded)) {
      paste("Automatically excluded models:", paste(excluded, collapse = ", "))
    } else {
      "No models excluded."
    },
    vapply(
      which(summary$Model %in% excluded),
      function(i) {
        sprintf(
          "%s %s: %d of %d central targets invalid; ending years: %s.",
          summary$Model[i],
          summary$Scenario[i],
          summary$InvalidWindows[i],
          summary$Windows[i],
          if (nzchar(summary$InvalidEndingYears[i])) summary$InvalidEndingYears[i] else "none"
        )
      },
      character(1)
    )
  )
  writeLines(notes, file.path(out_dir, "Automatic_exclusion_methods.txt"))
  invisible(list(
    centres = centres,
    summary = summary,
    excluded = excluded,
    figures = data.frame(
      Page = seq_along(pages),
      Model = if (length(excluded)) excluded else "All pass",
      PNG = if (length(png_files)) png_files else NA_character_
    )
  ))
}

exclusion_l1_ranking <- function(
  heldout,
  out_dir,
  pdf,
  png = NULL,
  excluded_models = excluded_model_names()
) {
  if (is.character(heldout) && length(heldout) == 1L) {
    heldout <- utils::read.csv(heldout, stringsAsFactors = FALSE)
  }
  required <- c(
    "Series",
    "Model",
    "Scenario",
    "TrainingYears",
    "TestYears",
    "MeasuredL1",
    "RawBiasPct",
    "QDMBiasPct"
  )
  if (!all(required %in% names(heldout))) {
    stop("Ranking requires the complete historical held-out L1 table")
  }
  a <- heldout[heldout$Scenario %in% c("ssp245", "ssp585"), , drop = FALSE]
  if (anyDuplicated(a[c("Model", "Scenario")])) {
    stop("Duplicate model/scenario L1 results")
  }
  check_model_roster(a, expected = ARCHIVE_MODELS)
  if (
    length(unique(a$TrainingYears)) != 1L ||
      length(unique(a$TestYears)) != 1L ||
      length(unique(a$MeasuredL1)) != 1L
  ) {
    stop("Every L1 ranking must compare the same calibration/test ledgers and observed mean")
  }
  if (any(!is.finite(a$QDMBiasPct)) || any(!is.finite(a$RawBiasPct))) {
    stop("Nonfinite L1 bias cannot be ranked")
  }
  excluded_models <- unique(as.character(excluded_models))
  if (any(!excluded_models %in% ARCHIVE_MODELS)) {
    stop("Unknown excluded model in L1 diagnostic")
  }
  a$RawAbsBiasPct <- abs(a$RawBiasPct)
  a$QDMAbsBiasPct <- abs(a$QDMBiasPct)
  a$RawWorstRank <- NA_integer_
  a$QDMWorstRank <- NA_integer_
  a$QDMWorstTied <- FALSE
  for (sc in c("ssp245", "ssp585")) {
    i <- which(a$Scenario == sc)
    a$RawWorstRank[i] <- rank(-a$RawAbsBiasPct[i], ties.method = "min")
    a$QDMWorstRank[i] <- rank(-a$QDMAbsBiasPct[i], ties.method = "min")
    a$QDMWorstTied[i] <- sum(a$QDMWorstRank[i] == 1L) > 1L
  }
  a$IncludedInProduction <- !(a$Model %in% excluded_models)
  a <- a[order(a$Scenario, a$QDMWorstRank, a$Model), , drop = FALSE]
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(
    heldout,
    file.path(out_dir, "Historical_heldout_L1_all_archived_models.csv"),
    row.names = FALSE
  )
  utils::write.csv(a, file.path(out_dir, "Historical_heldout_L1_rankings.csv"), row.names = FALSE)
  rejected <- a[a$Model %in% excluded_models, , drop = FALSE]
  M <- length(ARCHIVE_MODELS)
  verdict <- if (nrow(rejected)) {
    vapply(
      seq_len(nrow(rejected)),
      function(i) {
        m <- rejected[i, ]
        status <- if (m$QDMWorstRank == 1L) {
          if (m$QDMWorstTied) "tied for the largest" else "the largest"
        } else {
          sprintf("rank %d of %d (1 = largest)", m$QDMWorstRank, M)
        }
        sprintf(
          "%s %s: corrected held-out absolute L1 bias %.3f%%; %s. Raw absolute bias %.3f%% (raw rank %d).",
          m$Model,
          m$Scenario,
          m$QDMAbsBiasPct,
          status,
          m$RawAbsBiasPct,
          m$RawWorstRank
        )
      },
      character(1)
    )
  } else {
    "No models were rejected by the projection admissibility screen; all historical L1 ranks remain reported."
  }
  writeLines(
    c(
      "HISTORICAL BLOCKED L1 PERFORMANCE FOR ALL ARCHIVED GCMS",
      "Rank uses absolute percentage bias of held-out period L1. Rank 1 is the largest error; smaller error is better.",
      "This historical test is independent of the projection admissibility decision. L1 rank is not an exclusion criterion.",
      "The two SSP archives share historical observations. Projections use the final observed window.",
      verdict
    ),
    file.path(out_dir, "Historical_heldout_L1_ranking_notes.txt")
  )
  draw <- function() {
    paper_panel_layout(2L, legend_height = .18, mar = c(3.3, 8.8, 2.8, 1.1))
    panel <- 0L
    for (method in c("QDM", "Raw")) {
      for (sc in c("ssp245", "ssp585")) {
        panel <- panel + 1L
        s <- a[a$Scenario == sc, ]
        s <- s[order(s$QDMWorstRank, s$Model), ]
        yy <- rev(seq_len(nrow(s)))
        value <- s[[paste0(method, "AbsBiasPct")]]
        lim <- c(0, max(value) * 1.21)
        if (lim[2] <= 0) {
          lim[2] <- 1
        }
        graphics::plot(
          NA,
          xlim = lim,
          ylim = c(.5, nrow(s) + .5),
          yaxt = "n",
          ylab = "",
          xlab = "Absolute held-out L1 bias (%)",
          main = sprintf(
            "(%s) %s - %s",
            letters[panel],
            if (sc == "ssp245") "SSP2-4.5" else "SSP5-8.5",
            if (method == "QDM") "QDM corrected" else "Raw VIC"
          ),
          cex.main = .95
        )
        graphics::axis(2, at = yy, labels = s$Model, las = 1, tick = FALSE, cex.axis = .79)
        rejected_row <- s$Model %in% excluded_models
        colour <- ifelse(rejected_row, "#AD3632", if (method == "QDM") "#32678A" else "gray50")
        graphics::segments(
          0,
          yy,
          value,
          yy,
          col = grDevices::adjustcolor(colour, alpha.f = .55),
          lwd = 2
        )
        graphics::points(value, yy, pch = ifelse(rejected_row, 17, 16), col = colour, cex = .9)
        graphics::text(
          value,
          yy,
          labels = sprintf("%.1f", value),
          pos = 4,
          offset = .4,
          cex = .73,
          col = colour
        )
      }
    }
    paper_legend_panel()
    graphics::legend(
      "center",
      legend = c("QDM corrected", "Raw VIC", "Excluded by ratio screen"),
      col = c("#32678A", "gray50", "#AD3632"),
      pch = c(16, 16, 17),
      pt.cex = 1.2,
      horiz = TRUE,
      bty = "n",
      cex = 1.0
    )
    graphics::mtext(
      "Historical held-out L1 performance: all archived GCMs",
      side = 3,
      outer = TRUE,
      line = .75,
      font = 2,
      cex = 1.15
    )
  }
  paper_export(draw, pdf, png, width = 14.2, height = 10.6)
  message(paste(verdict, collapse = "\n"))
  invisible(list(ranking = a, excluded = rejected, verdict = verdict))
}

capture_regional_tests <- function(fun) {
  w <- character()
  value <- tryCatch(
    withCallingHandlers(fun(), warning = function(cnd) {
      w <<- c(w, conditionMessage(cnd))
      invokeRestart("muffleWarning")
    }),
    error = function(cnd) structure(list(message = conditionMessage(cnd)), class = "goat_hw_error")
  )
  list(value = value, warnings = unique(w))
}

homogeneity_settings_for_run <- function(nsim = NULL) {
  if (is.null(nsim)) {
    nsim <- Sys.getenv("GOAT_HOMOGENEITY_SIMS", unset = as.character(GOAT_RESAMPLES))
  }
  list(nsim = production_resamples(nsim, "GOAT_HOMOGENEITY_SIMS"))
}

# Regional estimates and Hosking–Wallis statistics ----

read_results_csv <- function(path) utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)

write_results_csv <- function(x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(x, path, row.names = FALSE, na = '')
}

bind_rows_nonempty <- function(x) {
  x <- Filter(function(z) is.data.frame(z) && nrow(z) > 0L, x)
  if (length(x)) do.call(rbind, x) else data.frame()
}

benchmark_seed <- function(seed, k) as.integer((as.double(seed) + as.double(k) * 7919) %% 2147483646 + 1)

samples_for_years <- function(v, y) {
  stopifnot(is.matrix(y), all(is.finite(y)), all(y == as.integer(y)))
  z <- matrix(unname(v)[match(y, as.integer(names(v)))], nrow(y), ncol(y))
  if (any(!is.finite(z))) {
    stop("Incomplete annual sample in benchmark ledger.")
  }
  z
}

annual_series <- function(d, column) {
  if (anyDuplicated(d$Year)) {
    stop("Duplicate source years.")
  }
  setNames(as.numeric(d[[column]]), d$Year)
}

# Historical coefficients use the early years, before the retrospective comparison.
train_historical_transfer <- function(annual, train, anchor, ref, B, seed) {
  stopifnot(
    all(c('Year', 'Goat', 'P_08_09') %in% names(annual)),
    !anyDuplicated(annual$Year),
    length(train) >= 4L,
    length(anchor) >= 4L,
    length(ref) >= 4L,
    all(c(train, anchor, ref) %in% annual$Year)
  )
  # Shared years receive the same draw wherever the three periods overlap.
  ix <- projection_draws(list(train = train, anchor = anchor, ref = ref), B, seed)
  q <- annual_series(annual, 'Goat')
  p <- annual_series(annual, 'P_08_09')
  qtrain <- row_ratios(samples_for_years(q, ix$train))
  ptr <- bootstrap_ratio_variances(samples_for_years(p, ix$train))
  beta <- regularized_beta(qtrain, ptr$tau, ptr$variance)
  stopifnot(all(is.finite(beta[1L, ])))
  reference <- row_lmoments(samples_for_years(q, ix$anchor))
  list(
    beta = beta,
    qtrain = qtrain,
    ptrain = ptr$tau,
    variance = ptr$variance,
    anchor = reference$tau,
    Oref = samples_for_years(q, ix$ref),
    anchor_L = reference$L,
    ix = ix,
    train = train,
    ref = ref,
    anchor_years = anchor,
    B = B
  )
}
# One independent package fit per row, preserving the original year order.
qdm_draws <- function(target, obs, model) {
  target <- as.matrix(target)
  obs <- as.matrix(obs)
  model <- as.matrix(model)
  B <- nrow(target)
  if (!B || nrow(obs) != B || nrow(model) != B || ncol(target) < 2L) {
    stop("QDM bootstrap rows or target seasons are missing or misaligned.")
  }
  t(vapply(
    seq_len(B),
    function(i) {
      qdm_values(target[i, ], obs[i, ], model[i, ])
    },
    numeric(ncol(target))
  ))
}

member_estimates <- function(q, p, ref, target, obsbank, seed, weather = FALSE) {
  B <- obsbank$B
  ix <- projection_draws(list(ref = ref, target = target), B, seed)
  # For a free-running GCM, resample model years independently of gauge years;
  # precipitation and VIC share the model year draws. SSP branches of the same
  # GCM use the same seed, but different GCMs have independent source banks.
  # PNWNAmet is coeval: its reference-year draws use the gauge reference draws.
  if (weather) {
    ix$ref <- obsbank$ix$ref
    ix$target <- projection_draws(list(late = target), B, seed)$late
  }
  h <- samples_for_years(q, ix$ref)
  f <- samples_for_years(q, ix$target)
  p0 <- row_ratios(samples_for_years(p, ix$ref))
  p1 <- row_ratios(samples_for_years(p, ix$target))
  raw <- row_ratios(f)
  qdm <- qdm_draws(f, obsbank$Oref, h)
  a <- setNames(
    list(
      raw,
      row_ratios(qdm),
      obsbank$anchor + obsbank$beta * (p1 - p0),
      obsbank$anchor + raw - row_ratios(h)
    ),
    BENCHMARK_METHODS
  )
  list(
    draws = a,
    qdm = as.numeric(qdm[1L, ]),
    raw = values_for_years(q, target),
    source_ref = ref,
    target = target
  )
}

benchmark_region <- function(tau, S, ref, dirs) {
  D <- if (all(is.finite(tau))) sqrt(stats::mahalanobis(tau, ref$center, ref$cov)) else NA_real_
  r <- ratio_region(tau, S)
  if (is.null(r)) {
    return(list(
      D = D,
      J50 = NA_real_,
      J95 = NA_real_,
      Intersection50 = NA_real_,
      Intersection95 = NA_real_,
      Union50 = NA_real_,
      Union95 = NA_real_,
      Volume50 = NA_real_,
      Volume95 = NA_real_
    ))
  }
  v <- region_overlap(ratio_region(ref$center, ref$cov), r, dirs)
  list(
    D = D,
    J50 = v$jaccard[1],
    J95 = v$jaccard[2],
    Intersection50 = v$intersection[1],
    Intersection95 = v$intersection[2],
    Union50 = v$union[1],
    Union95 = v$union[2],
    Volume50 = v$other_volume[1],
    Volume95 = v$other_volume[2]
  )
}

score_region <- function(
  tau,
  S,
  ref,
  dirs,
  meta,
  method,
  B,
  valid,
  sourceN = meta$N,
  member_ok = valid_ratios(tau)
) {
  usable <- all(member_ok) && valid_ratios(tau)
  g <- if (usable) {
    benchmark_region(tau, S, ref, dirs)
  } else {
    list(D = NA_real_, J50 = NA_real_, J95 = NA_real_)
  }
  data.frame(
    meta,
    Method = method,
    SourceN = sourceN,
    LCV = tau[1],
    Lskew = tau[2],
    Lkurt = tau[3],
    covariance_fields(S),
    Admissible = valid_ratios(tau),
    Members = length(member_ok),
    AdmissibleMembers = sum(member_ok),
    ScoreEligible = usable,
    LMRatioIssue = lm_ratio_issue(tau),
    BootstrapRequested = B,
    BootstrapAdmissible = valid,
    BootstrapRejected = B - valid,
    J50 = g$J50,
    J95 = g$J95,
    D = g$D,
    Evaluation = 'Earlier-period regularized coefficients; selected predictor evaluated retrospectively',
    IndependentValidation = FALSE,
    CoefficientTargetDischargeUsed = FALSE,
    row.names = NULL,
    check.names = FALSE
  )
}

pool_members <- function(members, method) {
  x <- lapply(members, function(m) m$draws[[method]])
  M <- length(x)
  pooled <- Reduce(`+`, x) / M
  keep <- Reduce(`&`, lapply(x, valid_ratios)) & valid_ratios(pooled)
  keep[1] <- FALSE
  S <- projection_ratio_covariance(pooled, keep)
  Omega <- matrix(NA_real_, 3 * M, 3 * M)
  within <- between <- matrix(NA_real_, 3, 3)
  if (sum(keep) >= 4L) {
    Omega <- stats::cov(do.call(cbind, lapply(x, function(y) y[keep, , drop = FALSE])))
    A <- do.call(cbind, rep(list(diag(3) / M), M))
    stopifnot(isTRUE(all.equal(unname(S), unname(A %*% Omega %*% t(A)), tolerance = 1e-9)))
    within <- Reduce(
      `+`,
      lapply(seq_len(M), function(i) Omega[(3 * i - 2):(3 * i), (3 * i - 2):(3 * i), drop = FALSE])
    ) /
      M^2
    between <- S - within
  }
  labels <- as.vector(t(outer(names(members), c('LCV', 'Lskew', 'Lkurt'), paste, sep = ':')))
  dimnames(Omega) <- list(labels, labels)
  point <- t(vapply(x, function(y) as.numeric(y[1, ]), numeric(3)))
  colnames(point) <- c('LCV', 'Lskew', 'Lkurt')
  list(
    tau = pooled[1, ],
    S = S,
    draws = pooled,
    keep = keep,
    point = point,
    Omega = Omega,
    Within = within,
    Between = between
  )
}

# Each climate model represents the same number of seasons.
# The standardized means keep the regional fit independent of discharge scale.
regional_data <- function(ratios, seasons) {
  lmomRFA::as.regdata(data.frame(
    name = rownames(ratios),
    n = seasons,
    mean = 1,
    t = ratios[, 1L],
    t_3 = ratios[, 2L],
    t_4 = ratios[, 3L],
    row.names = NULL
  ))
}

regional_tests <- function(regional, meta, n, nsim, seed, nodes) {
  r <- regional
  pt <- r$point
  roster <- rownames(pt)
  h <- data.frame(
    meta,
    Status = 'Not estimable',
    Issue = '',
    H1 = NA_real_,
    H2 = NA_real_,
    H3 = NA_real_,
    V1 = NA_real_,
    NullMeanV1 = NA_real_,
    NullSDV1 = NA_real_,
    RegionalLCV = r$tau[1],
    RegionalLskew = r$tau[2],
    RegionalLkurt = r$tau[3],
    Simulations = nsim,
    Seed = seed,
    ValidDraws = sum(r$keep),
    Engine = '',
    NullH = NA_real_,
    stringsAsFactors = FALSE
  )
  z <- data.frame(
    meta,
    Family = REGIONAL_FAMILIES,
    Z = NA_real_,
    AbsZ = NA_real_,
    TheoreticalTau4 = NA_real_,
    Mahalanobis = NA_real_,
    NominalZAccept = NA,
    stringsAsFactors = FALSE
  )
  di <- data.frame(
    meta,
    Model = roster,
    D_i = NA_real_,
    Dcrit10 = NA_real_,
    Dcrit05 = NA_real_,
    stringsAsFactors = FALSE
  )
  h$AdmissibleMembers <- sum(valid_ratios(pt))
  h$RequestedDraws <- length(r$keep) - 1L
  di$RatioIssue <- apply(pt, 1L, lm_ratio_issue)
  if (!all(valid_ratios(pt)) || !valid_ratios(r$tau)) {
    h$Issue <- 'Inadmissible central member or pooled ratio. No member excluded.'
    return(list(H = h, Z = z, D = di))
  }
  # Eq. 7 profiles over unrestricted L-CV. Only the marginal 2D
  # covariance is needed, even if the full 3D matrix is singular.
  if (positive_definite(r$S, 2:3)) {
    covariance <- r$S[2:3, 2:3, drop = FALSE]
    z$Mahalanobis <- vapply(
      z$Family,
      function(f) {
        d2 <- stats::mahalanobis(nodes[[f]]$v, r$tau[2:3], covariance)
        sqrt(max(0, min(d2)))
      },
      numeric(1)
    )
  }
  reg <- tryCatch(regional_data(pt, n), error = identity)
  if (inherits(reg, 'error')) {
    h$Issue <- conditionMessage(reg)
    return(list(H = h, Z = z, D = di))
  }
  rank <- qr(scale(pt, center = TRUE, scale = FALSE), tol = 1e-10)$rank
  engine <- 'regtst'
  set.seed(seed)
  w <- capture_regional_tests(function() lmomRFA::regtst(reg, nsim = nsim))
  a <- w$value
  if (inherits(a, 'goat_hw_error') || length(a$Z) != 5L || length(a$H) != 3L) {
    engine <- 'regtst.s'
    set.seed(seed)
    w2 <- capture_regional_tests(function() lmomRFA::regtst.s(reg, nsim = nsim))
    a <- w2$value
    w$warnings <- c(w$warnings, w2$warnings)
  }
  h$Engine <- paste0('lmomRFA::', engine)
  if (rank < 3L) {
    w$warnings <- c(w$warnings, 'Rank-deficient member scatter. Discordancy unavailable.')
  }
  if (inherits(a, 'goat_hw_error') || length(a$Z) != 5L || length(a$H) != 3L) {
    h$Issue <- paste(
      c(if (inherits(a, 'goat_hw_error')) a$message else 'Missing H/Z outputs', w$warnings),
      collapse = ' | '
    )
    return(list(H = h, Z = z, D = di))
  }
  stopifnot(max(abs(as.numeric(a$rmom[2:4]) - as.numeric(r$tau))) < 1e-8)
  h$Status <- if (all(is.finite(a$H)) && all(is.finite(a$Z))) 'OK' else 'Partial'
  h$Issue <- paste(unique(w$warnings), collapse = ' | ')
  h[c('H1', 'H2', 'H3', 'V1', 'NullMeanV1', 'NullSDV1', 'NullH')] <- as.list(c(
    a$H,
    a$vobs[1],
    a$vbar[1],
    a$vsd[1],
    a$rpara[4]
  ))
  # Unnamed vectors follow the family order in lmomRFA.
  named <- function(x) {
    nm <- toupper(names(x))
    if (length(nm) == 5L && setequal(nm, REGIONAL_FAMILIES)) {
      as.numeric(x[match(REGIONAL_FAMILIES, nm)])
    } else {
      as.numeric(x)
    }
  }
  z$Z <- named(a$Z)
  z$AbsZ <- abs(z$Z)
  z$TheoreticalTau4 <- named(a$t4fit)
  z$NominalZAccept <- abs(z$Z) <= stats::qnorm(.95)
  if (rank == 3L && length(a$D) == nrow(pt) && all(is.finite(a$D))) {
    di$D_i <- as.numeric(a$D)
    di$Dcrit10 <- a$Dcrit[1]
    di$Dcrit05 <- a$Dcrit[2]
  }
  list(H = h, Z = z, D = di)
}

compare_family_rankings <- function(Z) {
  keys <- c('Stage', 'Scenario', 'Method', 'EndYear')
  bind_rows_nonempty(lapply(split(Z, interaction(Z[keys], drop = TRUE)), function(z) {
    ok <- is.finite(z$AbsZ) & is.finite(z$Mahalanobis)
    a <- z[ok, ]
    n <- nrow(a)
    if (n != length(REGIONAL_FAMILIES)) {
      return(data.frame(
        z[1, keys, drop = FALSE],
        N = n,
        Pairs = 0L,
        Agree = NA_real_,
        Spearman = NA_real_,
        BestZ = '',
        BestMahalanobis = '',
        SameBest = NA
      ))
    }
    pairs <- combn(n, 2)
    d <- a$AbsZ[pairs[1, ]] - a$AbsZ[pairs[2, ]]
    e <- a$Mahalanobis[pairs[1, ]] - a$Mahalanobis[pairs[2, ]]
    valid <- abs(d) > 1e-10 & abs(e) > 1e-10
    bz <- a$Family[abs(a$AbsZ - min(a$AbsZ)) < 1e-10]
    bm <- a$Family[abs(a$Mahalanobis - min(a$Mahalanobis)) < 1e-10]
    data.frame(
      z[1, keys, drop = FALSE],
      N = n,
      Pairs = sum(valid),
      Agree = if (any(valid)) 100 * mean(sign(d[valid]) == sign(e[valid])) else NA_real_,
      Spearman = if (length(unique(a$AbsZ)) > 1 && length(unique(a$Mahalanobis)) > 1) {
        cor(a$AbsZ, a$Mahalanobis, method = 'spearman')
      } else {
        NA_real_
      },
      BestZ = paste(bz, collapse = ';'),
      BestMahalanobis = paste(bm, collapse = ';'),
      SameBest = if (n == 5L && length(bz) == 1L && length(bm) == 1L) identical(bz, bm) else NA
    )
  }))
}

benchmark_inputs <- function(data_dir) {
  f <- file.path(dirname(data_dir), 'Model_exclusion', 'All_models_annual_source_values.csv')
  if (!file.exists(f)) {
    f <- file.path(data_dir, 'Future', 'Future_annual_source_values.csv')
  }
  a <- read_results_csv(f)
  o <- read_results_csv(file.path(data_dir, 'Observed', 'Paired_50_50_annual_inputs_and_splits.csv'))
  g <- read_results_csv(file.path(data_dir, 'Observed', 'Annual_observed_and_weather_driven_minima.csv'))
  sp <- read_results_csv(file.path(data_dir, 'Future', 'QDM_training_years.csv'))
  wp <- read_results_csv(file.path(data_dir, 'Ellipsoids', 'PNWNAmet_AugSep.csv'))
  stopifnot(
    !anyDuplicated(a[c('Series', 'Year')]),
    !anyDuplicated(o$Year),
    !anyDuplicated(sp$Year),
    setequal(o$Block, c('Training', 'Selection')) || setequal(o$Block, c('Training', 'Test'))
  )
  check_model_roster(a, ARCHIVE_MODELS)
  early <- sort(sp$Year[sp$Period == "Fit"])
  late <- sort(sp$Year[sp$Period == "Held out"])
  tr <- sort(o$Year[o$Block == "Training"])
  an <- sort(o$Year[o$Block != "Training"])
  stopifnot(
    !anyDuplicated(g$Year),
    !anyDuplicated(wp$Year),
    !anyDuplicated(a[c("Model", "Scenario", "Year")]),
    nrow(unique(a[c("Model", "Scenario", "Series", "Realization")])) == 18L,
    length(tr) == 36L,
    length(an) == 36L,
    all(range(tr) == c(1914, 1957)),
    all(range(an) == c(1958, 1994)),
    length(early) == 20L,
    all(range(early) == c(1950, 1973)),
    identical(as.integer(late), 1974:1994),
    nrow(sp) == 41L,
    all(sp$Year %in% o$Year),
    all(is.finite(o$P_08_09)),
    all(is.finite(o$Goat)),
    all(abs(o$Goat - g$Goat[match(o$Year, g$Year)]) < 1e-8)
  )
  list(a = a, o = o, g = g, sp = sp, wp = wp)
}

historical_benchmark <- function(dat, B, nsim, seed, out, nodes) {
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  tr <- sort(dat$o$Year[dat$o$Block == 'Training'])
  early <- sort(dat$sp$Year[dat$sp$Period == 'Fit'])
  late <- sort(dat$sp$Year[dat$sp$Period == 'Held out'])
  stopifnot(max(tr) < min(late), max(early) < min(late), length(early) == 20L, length(late) == 21L)
  bank <- train_historical_transfer(dat$o, tr, early, early, B, benchmark_seed(seed, 1))
  reference <- predictor_ratio_statistics(values_for_years(annual_series(dat$g, 'Goat'), late))
  dirs <- integration_directions()
  meta <- function(id, model, ssp, real = '') {
    data.frame(
      Series = id,
      Model = model,
      Scenario = ssp,
      Realization = real,
      N = length(late),
      First = min(late),
      Last = max(late),
      stringsAsFactors = FALSE
    )
  }
  obs <- score_region(
    reference$center,
    reference$cov,
    reference,
    dirs,
    meta('Observed', 'Observed', 'Observed'),
    'Observed Goat',
    NA_integer_,
    NA_integer_
  )
  st <- score_region(
    bank$anchor[1, ],
    projection_ratio_covariance(bank$anchor),
    reference,
    dirs,
    meta('Stationary', 'Stationary', 'historical'),
    'Stationary Goat',
    B,
    sum(valid_ratios(bank$anchor[-1, , drop = FALSE])),
    length(early)
  )
  outm <- outR <- H <- Z <- D <- Q <- Cov <- Geom <- list()
  rawbanks <- list()
  for (ssp in c('ssp245', 'ssp585')) {
    members <- setNames(
      lapply(seq_along(ARCHIVE_MODELS), function(i) {
        m <- ARCHIVE_MODELS[i]
        d <- dat$a[dat$a$Model == m & dat$a$Scenario == ssp, ]
        stopifnot(nrow(d) > 0)
        v <- member_estimates(
          annual_series(d, 'RawVIC'),
          annual_series(d, 'AugSep_mm'),
          early,
          late,
          bank,
          benchmark_seed(seed, 100 + i)
        )
        id <- d$Series[1]
        for (method in BENCHMARK_METHODS) {
          x <- v$draws[[method]]
          S <- if (method == 'Raw VIC flow') {
            predictor_ratio_statistics(v$raw)$cov
          } else {
            projection_ratio_covariance(x)
          }
          outm[[length(outm) + 1L]] <<- score_region(
            x[1, ],
            S,
            reference,
            dirs,
            meta(id, m, ssp, d$Realization[1]),
            method,
            B,
            sum(valid_ratios(x[-1, , drop = FALSE]))
          )
        }
        Q[[length(Q) + 1L]] <<- data.frame(
          Series = id,
          Model = m,
          Scenario = ssp,
          Year = late,
          RawVIC = v$raw,
          QDM = v$qdm
        )
        v
      }),
      ARCHIVE_MODELS
    )
    rawbanks[[ssp]] <- members
    for (method in BENCHMARK_METHODS) {
      r <- pool_members(members, method)
      m <- meta(paste('RFA', ssp, method, sep = '_'), 'RFA ensemble', ssp)
      s <- score_region(
        r$tau,
        r$S,
        reference,
        dirs,
        m,
        method,
        B,
        sum(r$keep),
        member_ok = valid_ratios(r$point)
      )
      outR[[length(outR) + 1L]] <- s
      geo <- benchmark_region(r$tau, r$S, reference, dirs)
      if (!s$ScoreEligible) {
        geo[] <- NA_real_
      }
      Geom[[length(Geom) + 1L]] <- data.frame(
        s[c('Scenario', 'Method')],
        as.data.frame(geo),
        row.names = NULL
      )
      h <- regional_tests(
        r,
        data.frame(Stage = 'Historical', Scenario = ssp, Method = method, EndYear = max(late)),
        length(late),
        nsim,
        benchmark_seed(seed, 200),
        nodes
      )
      H[[length(H) + 1L]] <- h$H
      Z[[length(Z) + 1L]] <- h$Z
      D[[length(D) + 1L]] <- h$D
      Cov[[paste(ssp, method)]] <- r[c('S', 'Omega', 'Within', 'Between', 'keep')]
    }
  }
  weather <- member_estimates(
    annual_series(dat$g, 'VIC'),
    annual_series(dat$wp, 'Value'),
    early,
    late,
    bank,
    benchmark_seed(seed, 2),
    weather = TRUE
  )
  for (method in BENCHMARK_METHODS) {
    x <- weather$draws[[method]]
    S <- if (method == 'Raw VIC flow') {
      predictor_ratio_statistics(weather$raw)$cov
    } else {
      projection_ratio_covariance(x)
    }
    outm[[length(outm) + 1L]] <- score_region(
      x[1, ],
      S,
      reference,
      dirs,
      meta('PNWNAmet', 'PNWNAmet', 'weather'),
      method,
      B,
      sum(valid_ratios(x[-1, , drop = FALSE]))
    )
  }
  Q[[length(Q) + 1L]] <- data.frame(
    Series = 'PNWNAmet',
    Model = 'PNWNAmet',
    Scenario = 'weather',
    Year = late,
    RawVIC = weather$raw,
    QDM = weather$qdm
  )
  members <- bind_rows_nonempty(outm)
  regions <- bind_rows_nonempty(outR)
  hs <- bind_rows_nonempty(H)
  zs <- bind_rows_nonempty(Z)
  di <- bind_rows_nonempty(D)
  co <- data.frame(
    Ratio = c('LCV', 'Lskew', 'Lkurt'),
    Beta = bank$beta[1, ],
    Lower95 = apply(bank$beta[-1, , drop = FALSE], 2, quantile, .025, na.rm = TRUE),
    Upper95 = apply(bank$beta[-1, , drop = FALSE], 2, quantile, .975, na.rm = TRUE),
    TrainingYears = paste(tr, collapse = ' ')
  )
  for (i in seq_along(Cov)) {
    for (k in c('S', 'Omega', 'Within', 'Between')) {
      utils::write.csv(
        Cov[[i]][[k]],
        file.path(out, paste0(gsub('[^A-Za-z0-9]+', '_', names(Cov)[i]), '_', k, '.csv'))
      )
    }
  }
  write_results_csv(co, file.path(out, 'Training_only_beta.csv'))
  write_results_csv(
    data.frame(
      Year = c(tr, early, late),
      Role = rep(
        c('Beta training', 'Anchor/QDM fit', 'Evaluation'),
        c(length(tr), length(early), length(late))
      )
    ),
    file.path(out, 'Historical_years.csv')
  )
  write_results_csv(
    bind_rows_nonempty(list(obs, st, members)),
    file.path(out, 'Historical_member_scores.csv')
  )
  write_results_csv(
    bind_rows_nonempty(list(obs, st, regions)),
    file.path(out, 'Historical_RFA_ensemble_scores.csv')
  )
  write_results_csv(hs, file.path(out, 'Historical_RFA_H1.csv'))
  write_results_csv(zs, file.path(out, 'Historical_RFA_Z.csv'))
  write_results_csv(di, file.path(out, 'Historical_RFA_discordancy.csv'))
  write_results_csv(bind_rows_nonempty(Geom), file.path(out, 'Historical_region_volumes.csv'))
  write_results_csv(bind_rows_nonempty(Q), file.path(out, 'Historical_QDM_samples.csv'))
  write_results_csv(
    compare_family_rankings(zs),
    file.path(out, 'Historical_Z_Mahalanobis_agreement.csv')
  )
  saveRDS(
    list(
      beta = bank$beta,
      year_draws = bank$ix,
      member_draws = rawbanks,
      covariance = Cov,
      weather = weather
    ),
    file.path(out, 'Historical_joint_bootstrap.rds'),
    compress = 'gzip'
  )
  list(
    obs = obs,
    st = st,
    members = members,
    regions = regions,
    H = hs,
    Z = zs,
    D = di,
    coef = co,
    early = early,
    late = late
  )
}

rolling_benchmark <- function(dat, B, nsim, seed, out, nodes, width = NULL, cores = 1L) {
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  tr <- sort(dat$o$Year[dat$o$Block == 'Training'])
  anchor <- sort(dat$o$Year[dat$o$Block != 'Training'])
  if (is.null(width)) {
    width <- length(anchor)
  }
  stopifnot(max(tr) < min(anchor), width >= 4L, length(anchor) == width)
  ref <- intersect(anchor, sort(unique(dat$a$Year)))
  stopifnot(length(ref) >= 4L, all(ref %in% anchor))
  roster <- ARCHIVE_MODELS
  # Benchmark all nine models before applying the projection screen.
  a <- lapply(c('ssp245', 'ssp585'), function(ssp) {
    setNames(lapply(roster, function(m) dat$a[dat$a$Model == m & dat$a$Scenario == ssp, ]), roster)
  })
  names(a) <- c('ssp245', 'ssp585')
  yrs <- Reduce(
    intersect,
    lapply(unlist(a, recursive = FALSE), function(d) {
      d$Year[is.finite(d$RawVIC) & is.finite(d$AugSep_mm)]
    })
  )
  stopifnot(all(ref %in% yrs))
  yrs <- sort(yrs[yrs > max(anchor)])
  ends <- yrs[vapply(yrs, function(y) all(seq.int(y - width + 1L, y) %in% yrs), logical(1))]
  if (!length(ends)) {
    stop('No complete post-anchor common windows.')
  }
  if (!identical(as.integer(ends), 2030:2100)) {
    stop('Expected 71 complete post-anchor windows ending 2030–2100. Check the annual source data.')
  }
  bank <- train_historical_transfer(dat$o, tr, anchor, ref, B, benchmark_seed(seed, 20))
  # Hold these early-period coefficients fixed for the rolling control.
  write_results_csv(
    data.frame(
      Year = c(tr, anchor, ref),
      Role = rep(
        c('Beta training', 'Observed anchor', 'Model/QDM reference'),
        c(length(tr), length(anchor), length(ref))
      )
    ),
    file.path(out, 'Rolling_reference_years.csv')
  )
  write_results_csv(
    data.frame(
      Ratio = c('LCV', 'Lskew', 'Lkurt'),
      Beta = bank$beta[1, ],
      Lower95 = apply(bank$beta[-1, , drop = FALSE], 2, quantile, .025, na.rm = TRUE),
      Upper95 = apply(bank$beta[-1, , drop = FALSE], 2, quantile, .975, na.rm = TRUE)
    ),
    file.path(out, 'Rolling_training_only_beta.csv')
  )
  saveRDS(bank, file.path(out, 'Rolling_training_bootstrap.rds'), compress = 'gzip')
  endpoint <- function(y) {
    H <- Z <- D <- rat <- status <- list()
    target <- seq.int(y - width + 1L, y)
    for (ssp in names(a)) {
      members <- setNames(
        lapply(seq_along(roster), function(i) {
          d <- a[[ssp]][[roster[i]]]
          member_estimates(
            annual_series(d, 'RawVIC'),
            annual_series(d, 'AugSep_mm'),
            ref,
            target,
            bank,
            benchmark_seed(seed, 1000 + y * 11 + i)
          )
        }),
        roster
      )
      for (method in BENCHMARK_METHODS) {
        r <- pool_members(members, method)
        meta <- data.frame(
          Stage = 'Rolling',
          Scenario = ssp,
          Method = method,
          EndYear = y,
          FirstYear = min(target),
          N = width,
          Members = length(roster),
          stringsAsFactors = FALSE
        )
        test <- regional_tests(r, meta, width, nsim, benchmark_seed(seed, y), nodes)
        H[[length(H) + 1L]] <- test$H
        Z[[length(Z) + 1L]] <- test$Z
        D[[length(D) + 1L]] <- test$D
        rat[[length(rat) + 1L]] <- data.frame(
          meta,
          LCV = r$tau[1],
          Lskew = r$tau[2],
          Lkurt = r$tau[3],
          covariance_fields(r$S),
          ValidDraws = sum(r$keep),
          RequestedDraws = B,
          AdmissibleCentral = valid_ratios(r$tau),
          AdmissibleMembers = sum(valid_ratios(r$point)),
          AllMembersAdmissible = all(valid_ratios(r$point)),
          row.names = NULL
        )
        status[[length(status) + 1L]] <- data.frame(
          meta,
          Model = rownames(r$point),
          LCV = r$point[, 1],
          Lskew = r$point[, 2],
          Lkurt = r$point[, 3],
          Admissible = valid_ratios(r$point),
          row.names = NULL
        )
        # Save the within-model and cross-model covariance separately.
        dest <- file.path(out, 'Covariance', ssp, gsub('[^A-Za-z0-9]+', '_', method))
        dir.create(dest, recursive = TRUE, showWarnings = FALSE)
        saveRDS(
          r[c('S', 'Omega', 'Within', 'Between', 'keep', 'draws')],
          file.path(dest, paste0(y, '.rds')),
          compress = 'gzip'
        )
      }
    }
    list(H = H, Z = Z, D = D, rat = rat, status = status)
  }
  # Accumulate results across batches. Each endpoint has its own local lists.
  H <- Z <- D <- rat <- status <- list()
  workers <- if (.Platform$OS.type == "windows" || interactive()) 1L else min(cores, length(ends))
  for (block in split(ends, ceiling(seq_along(ends) / workers))) {
    batch <- if (workers == 1L) {
      lapply(block, endpoint)
    } else {
      parallel::mclapply(block, endpoint, mc.cores = workers, mc.set.seed = FALSE)
    }
    for (v in batch) {
      if (!is.list(v) || is.null(v$H)) {
        stop("Rolling calculation failed: ", paste(v, collapse = " "))
      }
      H <- c(H, v$H)
      Z <- c(Z, v$Z)
      D <- c(D, v$D)
      rat <- c(rat, v$rat)
      status <- c(status, v$status)
    }
    message(
      "Regional diagnostics through ",
      max(block),
      " (",
      match(max(block), ends),
      "/",
      length(ends),
      ")"
    )
    write_results_csv(bind_rows_nonempty(H), file.path(out, 'Rolling_HW_H.csv'))
    write_results_csv(bind_rows_nonempty(Z), file.path(out, 'Rolling_HW_Z_and_Mahalanobis.csv'))
    write_results_csv(bind_rows_nonempty(D), file.path(out, 'Rolling_HW_discordancy.csv'))
    write_results_csv(bind_rows_nonempty(rat), file.path(out, 'Rolling_regional_ratios_covariance.csv'))
    write_results_csv(bind_rows_nonempty(status), file.path(out, 'Rolling_member_ratios.csv'))
  }
  h <- bind_rows_nonempty(H)
  z <- bind_rows_nonempty(Z)
  di <- bind_rows_nonempty(D)
  agree <- compare_family_rankings(z)
  write_results_csv(agree, file.path(out, 'Rolling_Z_Mahalanobis_agreement.csv'))
  write_results_csv(
    data.frame(EndYear = ends, FirstYear = ends - width + 1L, N = width),
    file.path(out, 'Rolling_windows.csv')
  )
  summ <- bind_rows_nonempty(lapply(
    split(agree, interaction(agree$Scenario, agree$Method, drop = TRUE)),
    function(d) {
      data.frame(
        Scenario = d$Scenario[1],
        Method = d$Method[1],
        Windows = nrow(d),
        CompleteFiveFamilyWindows = sum(d$N == 5),
        ComparablePairs = sum(d$Pairs),
        MeanAgreement = if (any(is.finite(d$Agree))) mean(d$Agree, na.rm = TRUE) else NA_real_,
        MeanSpearman = if (any(is.finite(d$Spearman))) mean(d$Spearman, na.rm = TRUE) else NA_real_,
        SameBest = sum(d$SameBest %in% TRUE),
        BestComparable = sum(!is.na(d$SameBest)),
        SameBestFraction = if (any(!is.na(d$SameBest))) mean(d$SameBest, na.rm = TRUE) else NA_real_
      )
    }
  ))
  write_results_csv(summ, file.path(out, 'Rolling_Z_Mahalanobis_summary.csv'))
  list(H = h, Z = z, D = di, agreement = agree, summary = summ)
}

regional_seed <- function(seed, endpoint, variable) {
  # Use shared seeds so identical inputs have identical simulation results.
  x <- as.double(seed)
  for (ch in utf8ToInt(paste(endpoint, variable, sep = "|"))) {
    x <- (x * 131 + ch) %% 2147483646
  }
  as.integer(x + 1)
}

projection_fit <- function(annual, seed) {
  fit <- transfer_state$fits[["5"]]
  if (is.null(fit)) {
    # A benchmark based on annual data alone needs its own fit.
    fit <- evaluate_transfer(annual, B = GOAT_RESAMPLES, candidates = GOAT_RESAMPLES, seed = seed)
  }
  stopifnot(
    fit$settings$seed == seed,
    fit$settings$B == GOAT_RESAMPLES,
    nrow(fit$annual) == nrow(annual),
    all(fit$annual$Year == annual$Year),
    max(abs(fit$annual$Goat - annual$Goat)) < 1e-8,
    max(abs(fit$annual$P_08_09 - annual$P_08_09)) < 1e-8,
    all(fit$test_years == annual$Year[annual$Block != "Training"])
  )
  fit
}

calibrated_family_scores <- function(dat, roll, out, seed, nsim, cores, fit, nodes) {
  a <- fit$annual
  ref <- fit$test_years
  base <- rbind(sample_ratios(a$Goat[a$Year %in% ref]), fit$observed_draws)
  beta <- rbind(fit$beta, fit$beta_draws)
  roster <- ARCHIVE_MODELS

  write_results_csv(
    data.frame(
      Ratio = names(fit$beta),
      Beta = fit$beta,
      CalibrationSeed = seed,
      TrainingYears = paste(fit$train_years, collapse = " "),
      SelectionAndAnchorYears = paste(ref, collapse = " ")
    ),
    file.path(out, "Projection_beta.csv")
  )

  # Use the same simulations for H, Z and member discordancy.
  main <- expand.grid(EndYear = 2030:2100, Scenario = c("ssp245", "ssp585"), stringsAsFactors = FALSE)
  width <- length(ref)
  stopifnot(width == 36L, max(ref) == 1994L)
  precipitation <- lapply(split(dat$a, dat$a$Scenario), function(scenario) {
    lapply(split(scenario, scenario$Model), annual_series, column = "AugSep_mm")
  })
  dir.create(file.path(out, "Covariance"), recursive = TRUE, showWarnings = FALSE)
  saveRDS(
    list(beta = beta, anchor = base, pairedYears = fit$year_draws),
    file.path(out, "Selected_beta_and_anchor.rds")
  )
  one <- function(k) {
    h <- main[k, ]
    y <- h$EndYear
    ssp <- h$Scenario
    years <- seq.int(y - width + 1L, y)
    simseed <- regional_seed(seed, y, "Tau_scaled_discharge")
    members <- setNames(
      lapply(seq_along(roster), function(i) {
        p <- precipitation[[ssp]][[roster[i]]]
        ix <- projection_draws(
          list(ref = ref, target = years),
          GOAT_RESAMPLES,
          as.integer(seed + y + 10000L * i)
        )
        x <- base +
          beta * (row_ratios(samples_for_years(p, ix$target)) - row_ratios(samples_for_years(p, ix$ref)))
        list(draws = setNames(list(x), MAIN_METHODS[3]))
      }),
      roster
    )
    r <- pool_members(members, MAIN_METHODS[3])
    meta <- data.frame(
      Stage = "Rolling",
      Scenario = ssp,
      Method = MAIN_METHODS[3],
      EndYear = y,
      FirstYear = min(years),
      N = width,
      Members = length(roster)
    )
    ans <- regional_tests(r, meta, width, nsim, simseed, nodes)
    hw <- ans$H
    if (hw$Status != "OK" || any(!is.finite(ans$Z$Mahalanobis))) {
      stop("Regional fit failed for ", ssp, " in ", y, ". ", hw$Issue)
    }
    window <- data.frame(
      Scenario = ssp,
      FirstYear = min(years),
      EndYear = y,
      Method = "Calibrated projection",
      Members = length(roster),
      H1 = hw$H1,
      H2 = hw$H2,
      H3 = hw$H3,
      V1 = hw$V1,
      NullMean = hw$NullMeanV1,
      NullSD = hw$NullSDV1,
      Seed = simseed,
      Simulations = nsim,
      ValidJointDraws = sum(r$keep)
    )
    members <- data.frame(
      Scenario = ssp,
      EndYear = y,
      Model = roster,
      LCV = r$point[, 1L],
      Lskew = r$point[, 2L],
      Lkurt = r$point[, 3L],
      Discordancy = ans$D$D_i,
      row.names = NULL
    )
    saveRDS(
      r[c("S", "Omega", "Within", "Between", "keep", "draws")],
      file.path(out, "Covariance", paste0(ssp, "_", y, ".rds"))
    )
    list(z = ans$Z, window = window, members = members)
  }
  keys <- seq_len(nrow(main))
  res <- if (interactive() || .Platform$OS.type == "windows" || cores == 1L) {
    lapply(keys, one)
  } else {
    parallel::mclapply(keys, one, mc.cores = cores, mc.set.seed = FALSE)
  }
  stopifnot(all(vapply(res, is.list, logical(1))))
  z <- bind_rows_nonempty(lapply(res, '[[', 'z'))
  h <- bind_rows_nonempty(lapply(res, "[[", "window"))
  write_results_csv(h, file.path(out, "Projection_H.csv"))
  write_results_csv(
    bind_rows_nonempty(lapply(res, "[[", "members")),
    file.path(out, "Projection_members.csv")
  )
  summ <- bind_rows_nonempty(lapply(split(h, h$Scenario), function(d) {
    data.frame(
      Scenario = d$Scenario[1],
      Windows = nrow(d),
      MedianH1 = median(d$H1),
      Below1 = sum(d$H1 < 1),
      From1Below2 = sum(d$H1 >= 1 & d$H1 < 2),
      AtLeast2 = sum(d$H1 >= 2)
    )
  }))
  write_results_csv(summ, file.path(out, "Projection_H_summary.csv"))

  z <- rbind(roll$Z[roll$Z$Method %in% MAIN_METHODS[1:2], ], z)
  z$Stage <- "Projection"
  z$Calibration <- ifelse(z$Method == MAIN_METHODS[3], "Full paired record", "No tau coefficient")
  ag <- compare_family_rankings(z)
  stopifnot(nrow(z) == 2130L, nrow(ag) == 426L)
  write_results_csv(z, file.path(out, "Figure_15d_scores.csv"))
  write_results_csv(ag, file.path(out, "Figure_15c_agreement.csv"))
  list(H = h, Z = z, agreement = ag)
}

# Historical and rolling comparisons ----

check_benchmark <- function(hist, roll, out) {
  stopifnot(
    nrow(hist$regions) == 8L,
    nrow(roll$H) == 568L,
    nrow(roll$Z) == 5L * nrow(roll$H),
    nrow(roll$D) == 9L * nrow(roll$H),
    nrow(roll$agreement) == nrow(roll$H)
  )
  samples <- read_results_csv(file.path(out, "Historical", "Historical_QDM_samples.csv"))
  checks <- list()
  for (ssp in c("ssp245", "ssp585")) {
    for (k in 1:2) {
      m <- MAIN_METHODS[k]
      d <- samples[samples$Scenario == ssp, ]
      x <- setNames(
        lapply(ARCHIVE_MODELS, function(id) {
          d[[c("RawVIC", "QDM")[k]]][d$Model == id]
        }),
        ARCHIVE_MODELS
      )
      stopifnot(all(lengths(x) == length(hist$late)))
      h <- hist$H[hist$H$Method == m & hist$H$Scenario == ssp, ]
      z <- hist$Z[hist$Z$Method == m & hist$Z$Scenario == ssp, ]
      di <- hist$D[hist$D$Method == m & hist$D$Scenario == ssp, ]
      stopifnot(nrow(h) == 1L, nrow(di) == 9L, setequal(z$Family, REGIONAL_FAMILIES))
      if (h$Status != "OK") {
        next
      }
      reg <- lmomRFA::regsamlmu(x, nmom = 4L)
      set.seed(h$Seed)
      f <- if (h$Engine == "lmomRFA::regtst") lmomRFA::regtst else lmomRFA::regtst.s
      a <- f(reg, nsim = h$Simulations)
      hz <- match(z$Family, toupper(names(a$Z)))
      hd <- match(di$Model, names(a$D))
      stopifnot(!anyNA(hz), !anyNA(hd))
      err <- c(
        H = max(abs(a$H - c(h$H1, h$H2, h$H3))),
        Z = max(abs(a$Z[hz] - z$Z)),
        Discordancy = max(abs(a$D[hd] - di$D_i))
      )
      checks[[length(checks) + 1L]] <- data.frame(
        Scenario = ssp,
        Method = m,
        Statistic = names(err),
        MaxAbsoluteDifference = as.numeric(err),
        WithinTolerance = err < 1e-5
      )
    }
  }
  check <- bind_rows_nonempty(checks)
  write_results_csv(check, file.path(out, "Historical", "Package_crosscheck.csv"))
  if (nrow(check) && !isTRUE(all(check$WithinTolerance))) {
    stop("Historical package cross-check failed. Inspect Package_crosscheck.csv.")
  }
  # Keep rank agreement separate from whether any family meets the reference cutoff.
  by_window <- function(h, z, a) {
    key <- function(x) paste(x$Scenario, x$Method, x$EndYear, sep = "|")
    idx <- match(key(h), key(a))
    stopifnot(!anyNA(idx), !anyDuplicated(key(a)), !anyDuplicated(key(h)))
    groups <- split(z, key(z))
    hits <- vapply(
      groups,
      function(g) {
        stopifnot(nrow(g) == 5L, setequal(g$Family, REGIONAL_FAMILIES))
        if (anyNA(g$NominalZAccept)) NA_integer_ else sum(g$NominalZAccept)
      },
      integer(1)
    )
    h$NominalFamilyCount <- unname(hits[key(h)])
    h$GLOReference <- h$NullH == -1
    h$FullyRanked <- a$N[idx] == 5L
    cbind(h, a[idx, c("Pairs", "Agree", "Spearman", "BestZ", "BestMahalanobis", "SameBest")])
  }
  hh <- by_window(hist$H, hist$Z, compare_family_rankings(hist$Z))
  rr <- by_window(roll$H, roll$Z, roll$agreement)
  write_results_csv(hh, file.path(out, "Historical", "Historical_diagnostics.csv"))
  write_results_csv(rr, file.path(out, "Rolling", "Rolling_diagnostics.csv"))
  group <- split(rr, interaction(rr$Method, rr$Scenario, drop = TRUE))
  summary <- bind_rows_nonempty(lapply(group, function(d) {
    med <- function(x) if (any(is.finite(x))) median(x, na.rm = TRUE) else NA_real_
    data.frame(
      Scenario = d$Scenario[1],
      Method = d$Method[1],
      Windows = nrow(d),
      H1Available = sum(is.finite(d$H1)),
      MedianH1 = med(d$H1),
      H1Below1 = sum(d$H1 < 1, na.rm = TRUE),
      H1From1Below2 = sum(d$H1 >= 1 & d$H1 < 2, na.rm = TRUE),
      H1AtLeast2 = sum(d$H1 >= 2, na.rm = TRUE),
      ZAvailable = sum(is.finite(d$NominalFamilyCount)),
      AnyWithinNominalZ = sum(d$NominalFamilyCount > 0, na.rm = TRUE),
      NoneWithinNominalZ = sum(d$NominalFamilyCount == 0, na.rm = TRUE),
      GLOReference = sum(d$GLOReference, na.rm = TRUE),
      MeanPairAgreementPct = if (any(is.finite(d$Agree))) mean(d$Agree, na.rm = TRUE) else NA_real_,
      BestComparable = sum(!is.na(d$SameBest)),
      SameBest = sum(d$SameBest %in% TRUE),
      MinValidDraws = min(d$ValidDraws),
      MaxValidDraws = max(d$ValidDraws)
    )
  }))
  write_results_csv(summary, file.path(out, "Rolling", "Rolling_diagnostics_summary.csv"))
  good <- function(d) {
    with(
      d[d$Method %in% MAIN_METHODS, , drop = FALSE],
      all(Status == "OK" & FullyRanked & AdmissibleMembers == 9L)
    )
  }
  ok <- nrow(check) == 12L && good(hh) && good(rr)
  if (!ok) {
    warning("Some main results are unavailable. See the diagnostics tables.")
  }
  ok
}

# Summarize the four reported historical comparisons. A single stationary
# gauge record has no between-member dispersion and therefore no H1.
check_historical_qdm <- function(dat, hist, out) {
  scores <- hist$regions[hist$regions$Method %in% MAIN_METHODS, ]
  key <- function(x) paste(x$Scenario, x$Method)
  idx <- match(key(scores), key(hist$H))
  stopifnot(!anyNA(idx), length(idx) == 6L, nrow(hist$st) == 1L)
  fields <- c("Scenario", "Method", "Members", "D", "J50", "J95")
  summary <- rbind(cbind(hist$st[fields], H1 = NA_real_), cbind(scores[fields], H1 = hist$H$H1[idx]))
  summary$H1Scope <- ifelse(summary$Members == 1L, "Not applicable to a single gauge", "Nine GCMs")
  write_results_csv(summary, file.path(out, "Historical_comparison.csv"))
  # Validate exported order, annual matching and calibration against MBC
  # directly. This check is independent of the script's row dispatch.
  samples <- read_results_csv(file.path(out, "Historical_QDM_samples.csv"))
  o <- dat$g$Goat[match(hist$early, dat$g$Year)]
  check <- bind_rows_nonempty(lapply(split(samples, samples$Series), function(d) {
    if (d$Scenario[1] == "weather") {
      model <- annual_series(dat$g, "VIC")
    } else {
      model <- annual_series(dat$a[dat$a$Series == d$Series[1], ], "RawVIC")
    }
    m <- values_for_years(model, hist$early)
    x <- values_for_years(model, hist$late)
    expected <- MBC::QDM(o.c = o, m.c = m, m.p = x, ratio = TRUE)$mhat.p
    stopifnot(identical(as.integer(d$Year), as.integer(hist$late)), max(abs(d$RawVIC - x)) < 1e-10)
    err <- max(abs(expected - d$QDM))
    data.frame(
      Series = d$Series[1],
      FitN = length(m),
      TargetN = length(x),
      MaxAbsoluteDifference = err,
      WithinTolerance = err < 1e-9
    )
  }))
  write_results_csv(check, file.path(out, "MBC_crosscheck.csv"))
  stopifnot(nrow(check) == 19L, all(check$WithinTolerance))
  invisible(summary)
}

# Compare the package's homogeneous-region scale with the joint bootstrap
# on the same calibrated transfer windows. Keep the package H and Z intact.
check_kurtosis_scale <- function(out) {
  z <- read_results_csv(file.path(out, "Figure_15d_scores.csv"))
  z <- z[z$Method == MAIN_METHODS[3] & z$Calibration == "Full paired record", ]
  h <- read_results_csv(file.path(out, "Projection_H.csv"))
  base <- readRDS(file.path(out, "Selected_beta_and_anchor.rds"))$anchor
  stopifnot(nrow(z) == 5L * nrow(h), !anyDuplicated(h[c("Scenario", "EndYear")]))
  results <- bind_rows_nonempty(lapply(seq_len(nrow(h)), function(i) {
    sc <- h$Scenario[i]
    y <- h$EndYear[i]
    g <- z[z$Scenario == sc & z$EndYear == y, ]
    r <- readRDS(file.path(out, "Covariance", paste0(sc, "_", y, ".rds")))
    keep <- r$keep
    stopifnot(
      nrow(g) == 5L,
      all(is.finite(g$Z)),
      all(is.finite(g$TheoreticalTau4)),
      !keep[1],
      length(keep) == nrow(base),
      sum(keep) == h$ValidJointDraws[i]
    )
    # regtst exposes the five t4fit and Z values but not their common s4.
    # Differencing two families cancels the common bias and centre.
    pair <- c(which.min(g$TheoreticalTau4), which.max(g$TheoreticalTau4))
    s4 <- diff(g$TheoreticalTau4[pair]) / diff(g$Z[pair])
    intercept <- g$TheoreticalTau4 - s4 * g$Z
    a <- base[keep, 3L]
    q <- r$draws[keep, 3L]
    change <- q - a
    vt <- stats::var(q)
    stopifnot(
      is.finite(s4),
      s4 > 0,
      diff(range(intercept)) < 1e-9,
      abs(vt - r$S[3L, 3L]) < 1e-10,
      abs(vt - stats::var(a) - stats::var(change) - 2 * stats::cov(a, change)) < 1e-10
    )
    data.frame(
      Scenario = sc,
      EndYear = y,
      AdmissibleDraws = sum(keep),
      H1 = h$H1[i],
      HW_s4 = s4,
      JointBootstrapSD = sqrt(vt),
      BootstrapToHW = sqrt(vt) / s4,
      AnchorSD = stats::sd(a),
      TransferChangeSD = stats::sd(change),
      TwiceAnchorChangeCov = 2 * stats::cov(a, change)
    )
  }))
  write_results_csv(results, file.path(out, "Calibrated_tau4_scales.csv"))
  summary <- bind_rows_nonempty(lapply(split(results, results$Scenario), function(g) {
    data.frame(
      Scenario = g$Scenario[1],
      Windows = nrow(g),
      NegativeH1 = sum(g$H1 < 0),
      MedianHW_s4 = median(g$HW_s4),
      MedianJointSD = median(g$JointBootstrapSD),
      MinRatio = min(g$BootstrapToHW),
      MedianRatio = median(g$BootstrapToHW),
      MaxRatio = max(g$BootstrapToHW),
      JointBelowAnchor = sum(g$JointBootstrapSD < g$AnchorSD)
    )
  }))
  write_results_csv(summary, file.path(out, "Calibrated_tau4_scale_summary.csv"))
  invisible(summary)
}

write_benchmark_notes <- function(out) {
  packages <- c("lmomco", "Lmoments", "lmomRFA", "MBC", "FNN", "goftest")
  versions <- vapply(packages, function(pkg) paste(pkg, utils::packageVersion(pkg)), "")
  writeLines(
    c(
      "Goat River regional frequency analysis",
      "",
      "Historical comparison",
      "Beta uses the 1914–1957 paired years. Each resample has its own regularization penalty.",
      "The reference contains 20 complete seasons in 1950–1973. The 1974–1994 target contains 21.",
      "Later observations informed predictor selection. The comparison is retrospective.",
      "The two SSP labels distinguish archived historical series. They share much of their input.",
      "D measures distance to the observed ratios using the 1974–1994 covariance.",
      "J50 and J95 measure overlap of the nominal joint regions. H1 is undefined for a single gauge.",
      "The additive VIC control transfers raw ratio differences to the observed reference.",
      "Multiplicative QDM follows Cannon et al. (2015), doi:10.1175/JCLI-D-14-00754.1.",
      qdm_method_note(),
      "",
      "Regional estimates",
      "All nine models have equal record lengths. Precipitation and VIC share each model's year draws.",
      "The models share the observed reference and beta. Model-year resampling is independent across models.",
      "Corresponding historical series in the two SSP archives use the same resampling seeds.",
      "Individual raw-flow regions use empirical bootstrap covariance and the delta method.",
      "Regional covariance uses the draws admissible for all members, retaining cross-model covariance.",
      "Admissibility conditions the intervals and can reduce their width.",
      "The family distance profiles over L-CV and uses the regional shape covariance.",
      "lmomRFA estimates H, Z and discordancy using standardized means and 2,000 simulated regions.",
      "A common reference can reduce L-CV dispersion. H1 alone cannot establish independence.",
      "Family ranking uses absolute Z. A leading family can still exceed the nominal 1.645 threshold.",
      "See Hosking and Wallis (1997), chapters 3–5.",
      "",
      "Projection windows",
      "The calibrated projection uses 1958–1994 as the observed reference.",
      "The rolling control uses the early-period beta. Both cover windows ending in 2030–2100.",
      "The H1 and family plots use the same calibrated transfer and regional simulation.",
      "The projection scores table includes signed Z and absolute Z for each family.",
      "Calibrated_tau4_scales.csv compares the joint bootstrap spread with the regional test scale.",
      "",
      R.version.string,
      versions
    ),
    file.path(out, "Methods.txt")
  )
}

archive_results <- function(
  results_dir,
  destination = file.path(path.expand('~/Downloads'), 'Goat_River_Manuscript_Figures_and_Results.zip')
) {
  results_dir <- normalizePath(results_dir, mustWork = TRUE)
  dir.create(dirname(destination), recursive = TRUE, showWarnings = FALSE)
  files <- list.files(results_dir, recursive = TRUE, all.files = FALSE, include.dirs = FALSE)
  # Archive numerical results and figures separately from the daily data.
  files <- files[
    grepl(
      '(^Figures/|^Tables/|^Figure_|^R_session|^Methods|^Historical/|^Rolling/|^Run_|^Source_|^Goat_River_)',
      files
    ) &
      !grepl('[.]zip$', files, ignore.case = TRUE)
  ]
  stopifnot(length(files) > 0, any(grepl('[.]pdf$', files)), any(grepl('[.]csv$', files)))
  prev <- getwd()
  on.exit(setwd(prev), add = TRUE)
  setwd(results_dir)
  stage <- tempfile('.Goat_results_', tmpdir = dirname(destination), fileext = '.zip')
  on.exit(unlink(stage), add = TRUE)
  z <- Sys.which('zip')
  if (!nzchar(z)) {
    stop('zip utility required (included on macOS).')
  }
  # Feed manageable batches to zip even when the full run contains many files.
  for (batch in split(files, ceiling(seq_along(files) / 150L))) {
    st <- utils::zip(stage, batch, flags = '-q9X', zip = z)
    if (!isTRUE(st == 0L) || !file.exists(stage)) stop('ZIP creation failed.')
  }
  stopifnot(identical(sort(utils::unzip(stage, list = TRUE)$Name), sort(files)))
  if (!file.rename(stage, destination)) {
    stop('Unable to publish ZIP: ', destination)
  }
  message('Verified figures and numerical results archive: ', destination)
  invisible(destination)
}

run_benchmark <- function(
  data_dir,
  figdir,
  diagdir = figdir,
  B = GOAT_RESAMPLES,
  nsim = GOAT_RESAMPLES,
  seed = 20261209L,
  cores = flow_settings_for_run()$cores
) {
  dir.create(figdir, recursive = TRUE, showWarnings = FALSE)
  dir.create(diagdir, recursive = TRUE, showWarnings = FALSE)
  if (!requireNamespace('lmomRFA', quietly = TRUE) || !requireNamespace('lmomco', quietly = TRUE)) {
    stop('Install lmomRFA and lmomco before running.')
  }
  check_qdm_package()
  dat <- benchmark_inputs(data_dir)
  out <- file.path(dirname(data_dir), 'QDM_HW_benchmark')
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  write_benchmark_notes(out)
  message(qdm_method_note())
  message(
    'Comparing nine models in each historical branch. Bootstrap draws = ',
    B,
    ', simulations = ',
    nsim
  )
  nodes <- family_nodes()
  hist <- historical_benchmark(dat, B, nsim, seed, file.path(out, "Historical"), nodes)
  check_historical_qdm(dat, hist, file.path(out, "Historical"))
  message('Historical scores and package diagnostics computed. Generating comparison figures.')
  plot_historical_comparison(hist, file.path(figdir, '03_Historical_ellipsoid_traces.pdf'))
  plot_historical_members(hist, file.path(diagdir, '03b_Historical_individual_GCM_QDM_tau.pdf'))
  roll <- rolling_benchmark(dat, B, nsim, seed, file.path(out, "Rolling"), nodes, cores = cores)
  plot_h1_comparison(roll, hist, file.path(diagdir, "15b_Training_only_H1_comparison.pdf"))

  # H1 and both family rankings use the same calibrated five-day transfer.
  fit <- projection_fit(dat$o[order(dat$o$Year), ], seed)
  projection_dir <- file.path(out, "Projection")
  projection_scores <- calibrated_family_scores(dat, roll, projection_dir, seed, nsim, cores, fit, nodes)
  plot_heterogeneity(projection_scores$H, roll$H, file.path(figdir, "15a_Ensemble_H1.pdf"))
  check_kurtosis_scale(file.path(out, "Projection"))
  plot_family_agreement(projection_scores, file.path(figdir, '15c_Regional_Z_Mahalanobis_agreement.pdf'))
  plot_family_scores(projection_scores, file.path(diagdir, '15d_Regional_family_Z_and_Mahalanobis.pdf'))
  ok <- check_benchmark(hist, roll, out)
  writeLines(capture.output(sessionInfo()), file.path(out, 'R_session.txt'))
  writeLines(
    c(
      if (ok) {
        'All three main methods have complete historical and rolling H and family ranks. Historical package checks passed.'
      } else {
        'INCOMPLETE DIAGNOSTICS. Inspect status and cross-check tables.'
      },
      paste('Master seed', seed, '| bootstrap draws', B, '| simulations per estimable group', nsim),
      'The additive anchored VIC control is audit-only. See AdmissibleMembers for failed groups.'
    ),
    file.path(out, 'Run_status.txt')
  )
  invisible(list(hist = hist, rolling = roll, projection_scores = projection_scores))
}
# Read only the plotting inputs from the completed run, including a zipped run.
# No calibration, resampling or model selection is performed here.
redraw_comparison_figures <- function(path) {
  message(
    "Redrawing existing scores only. Use --benchmark-only or a full run to recompute QDM with MBC."
  )
  if (!nzchar(path)) {
    stop("Specify the results directory or ZIP after --replot-figures=")
  }
  path <- normalizePath(path.expand(path), mustWork = TRUE)
  if (dir.exists(path)) {
    bases <- c(file.path(path, "Tables", "QDM_HW_benchmark"), file.path(path, "QDM_HW_benchmark"), path)
    root <- bases[file.exists(file.path(bases, "Historical", "Historical_RFA_ensemble_scores.csv"))]
    if (length(root) != 1L) {
      stop("Expected one QDM_HW_benchmark results directory.")
    }
    read_table <- function(name) read_results_csv(file.path(root, paste0(name, ".csv")))
  } else {
    entries <- utils::unzip(path, list = TRUE)$Name
    suffix <- "Historical/Historical_RFA_ensemble_scores.csv"
    hit <- entries[endsWith(entries, suffix)]
    if (length(hit) != 1L) {
      stop("Expected one historical ensemble table in the results ZIP.")
    }
    prefix <- substr(hit, 1L, nchar(hit) - nchar(suffix))
    read_table <- function(name) {
      entry <- paste0(prefix, name, ".csv")
      if (sum(entries == entry) != 1L) {
        stop("Missing or duplicate results table in ZIP: ", entry)
      }
      src <- unz(path, entry, open = "rb")
      on.exit(close(src))
      utils::read.csv(text = readLines(src, warn = FALSE), stringsAsFactors = FALSE, check.names = FALSE)
    }
  }
  years <- read_table("Historical/Historical_years")
  stopifnot(
    identical(as.integer(years$Year[years$Role == "Evaluation"]), 1974:1994),
    all(range(years$Year[years$Role == "Beta training"]) == c(1914, 1957)),
    all(range(years$Year[years$Role == "Anchor/QDM fit"]) == c(1950, 1973))
  )
  hist <- read_table("Historical/Historical_RFA_ensemble_scores")
  inputs <- list(
    obs = hist[hist$Method == "Observed Goat", ],
    st = hist[hist$Method == "Stationary Goat", ],
    regions = hist[hist$Scenario %in% c("ssp245", "ssp585"), ],
    members = read_table("Historical/Historical_member_scores")
  )
  h <- read_table("Projection/Projection_H")
  raw <- read_table("Rolling/Rolling_HW_H")
  scores <- list(
    agreement = read_table("Projection/Figure_15c_agreement"),
    Z = read_table("Projection/Figure_15d_scores")
  )
  # Ensure the saved ranks describe these scores, including every scenario and year.
  check <- compare_family_rankings(scores$Z)
  key <- function(x) paste(x$Method, x$Scenario, x$EndYear)
  a <- scores$agreement
  stopifnot(!anyDuplicated(key(a)), setequal(key(a), key(check)))
  check <- check[match(key(a), key(check)), ]
  for (field in c("BestZ", "BestMahalanobis", "SameBest", "Pairs", "Agree")) {
    if (!isTRUE(all.equal(a[[field]], check[[field]], check.attributes = FALSE))) {
      stop("Agreement table and family scores differ for ", field)
    }
  }
  out <- file.path(
    path.expand("~/Downloads"),
    paste0("Goat_River_Figures_", format(Sys.time(), "%Y%m%d_%H%M%S"))
  )
  if (!dir.create(out, recursive = TRUE, showWarnings = FALSE)) {
    stop("Cannot create new output directory: ", out)
  }
  files <- c(
    "03_Historical_ellipsoid_traces.pdf",
    "15a_Ensemble_H1.pdf",
    "15c_Regional_Z_Mahalanobis_agreement.pdf"
  )
  plot_historical_comparison(inputs, file.path(out, files[1]))
  plot_heterogeneity(h, raw, file.path(out, files[2]))
  plot_family_agreement(scores, file.path(out, files[3]))
  stopifnot(all(file.size(file.path(out, files)) > 0))
  message("Three manuscript PDFs saved in ", out)
  invisible(out)
}

benchmark_from_archive <- function(path) {
  check_qdm_package()
  path <- normalizePath(path.expand(path), mustWork = TRUE)
  root <- if (dir.exists(path)) {
    path
  } else {
    d <- tempfile('Goat_annual_')
    dir.create(d)
    utils::unzip(path, exdir = d)
    d
  }
  candidates <- c(
    file.path(root, 'Tables', 'Historical_validation'),
    file.path(root, 'Supporting_Data', 'Historical_validation'),
    file.path(root, 'Supporting_Data', 'Sample_Audit'),
    root
  )
  hit <- candidates[vapply(
    candidates,
    function(f) {
      all(file.exists(file.path(
        f,
        c(
          "Observed/Paired_50_50_annual_inputs_and_splits.csv",
          "Observed/Annual_observed_and_weather_driven_minima.csv",
          "Future/QDM_training_years.csv",
          "Future/Future_annual_source_values.csv",
          "Ellipsoids/PNWNAmet_AugSep.csv"
        )
      )))
    },
    logical(1)
  )]
  if (!length(hit)) {
    stop(
      'Cannot find annual inputs: supply manuscript ZIP with Supporting_Data/Sample_Audit, or completed Results folder.'
    )
  }
  # Work on a copy of the annual inputs so the original run stays intact.
  base <- file.path(
    path.expand('~/Downloads'),
    paste0('Goat_QDM_HW_', format(Sys.time(), '%Y%m%d_%H%M%S'))
  )
  if (file.exists(base)) {
    stop('Output folder exists: ', base)
  }
  dir.create(file.path(base, 'Tables'), recursive = TRUE)
  data_dir <- file.path(base, 'Tables', 'Historical_validation')
  dir.create(data_dir)
  for (f in c('Observed', 'Future', 'Ellipsoids')) {
    dir.create(file.path(data_dir, f))
    files <- switch(
      f,
      Observed = c(
        'Paired_50_50_annual_inputs_and_splits.csv',
        'Annual_observed_and_weather_driven_minima.csv'
      ),
      Future = c('Future_annual_source_values.csv', 'QDM_training_years.csv'),
      Ellipsoids = 'PNWNAmet_AugSep.csv'
    )
    for (n in files) {
      from <- file.path(hit[1], f, n)
      if (
        n == 'Future_annual_source_values.csv' &&
          file.exists(file.path(
            dirname(hit[1]),
            'Model_exclusion',
            'All_models_annual_source_values.csv'
          ))
      ) {
        from <- file.path(dirname(hit[1]), 'Model_exclusion', 'All_models_annual_source_values.csv')
      }
      if (!file.exists(from) || !file.copy(from, file.path(data_dir, f, n))) {
        stop('Missing/cannot copy required input: ', from)
      }
    }
  }
  settings <- flow_settings_for_run()
  run_benchmark(
    data_dir,
    file.path(base, 'Figures', 'Manuscript_Figures'),
    file.path(base, 'Figures', 'Diagnostic_Figures'),
    B = settings$B,
    nsim = homogeneity_settings_for_run()$nsim,
    seed = settings$seed,
    cores = settings$cores
  )
  benchmark_means(hit[1], data_dir, file.path(base, "Figures", "Manuscript_Figures"), settings$B)
  archive_results(base, file.path(path.expand('~/Downloads'), 'Goat_River_QDM_HW_Benchmark.zip'))
  invisible(base)
}

# Observed and projected results ----

report_observations <- function(root, data_dir, fig, theory, annual_minima, screen) {
  manuscript_plates <- dirname(fig$map)
  plot_study_area(root, data_dir, fig$map, table_dir = file.path(data_dir, "Map"))
  rolling <- utils::read.csv(file.path(
    data_dir,
    "Observed",
    "Observed_calibration_window_rolling_ratios.csv"
  ))
  curves <- unique(theory[c("Family", "Lskew", "Lkurt")])
  write_rolling_comparison(goat_rolling_long(rolling), curves, "goat", sub("\\.pdf$", "", fig$observed))
  message("Comparing the distribution rankings for the observed windows.")
  observed_gof(annual_minima, file.path(data_dir, "Mahalanobis_GOF"), fig$gof, fig$gof_gap)
  station_weather_rolling(data_dir)
  message("Comparing the stationary reference and calibrated transfer.")
  paired_transfer <- observed_transfer(data_dir, root)
  paired_test <- screen$paired
  paired_test$theory <- paired_transfer$theory
  screen_and_transfer_figure(
    screen,
    paired_test,
    fig$predictors,
    out_png = file.path(manuscript_plates, "02d_Climate_screen_and_precipitation_transfer.png")
  )
  screen_and_transfer_figure(
    NULL,
    paired_transfer,
    fig$calibration,
    out_png = file.path(manuscript_plates, "02e_Optimized_precipitation_transfer.png"),
    optimized = TRUE
  )
  gcm_points <- gcm_point_data(data_dir)
  utils::write.csv(
    gcm_points,
    file.path(data_dir, "GCM_AugSep_precipitation_ratio_points.csv"),
    row.names = FALSE,
    na = ""
  )
}

report_precipitation <- function(root, data_dir, fig, theory, inputs, flow_settings, exclusion_dir) {
  diagnostic_plates <- dirname(fig$precip)
  trace_tables(data_dir, fig$precip, input_root = root)
  message("Checking raw and corrected mean discharge.")
  l1_evaluation_tables(
    data_dir,
    file.path(data_dir, "L1_evaluation"),
    B = flow_settings$B,
    members_all = inputs$archive_annual,
    exclusion_dir = exclusion_dir
  )
  arrow_baseline(data_dir, file.path(data_dir, "L1_evaluation"))
  plot_historical_means(data_dir, fig$means)
  message("Plotting Creston precipitation ratios.")
  precip_trace <- utils::read.csv(
    file.path(data_dir, "Creston_precipitation_calibration_window_traces.csv"),
    stringsAsFactors = FALSE
  )
  trace_lmrd_png <- file.path(diagnostic_plates, "06a_Creston_precipitation_LMRD.png")
  trace_lmrd_plot(precip_trace, theory, fig$trace_lmrd, trace_lmrd_png)
  trace_lmrd_html <- file.path(diagnostic_plates, "06a_Creston_precipitation_LMRD.html")
  trace_lmrd_viewer(precip_trace, theory, trace_lmrd_html)
  if (!all(file.exists(c(trace_lmrd_png, trace_lmrd_html)))) {
    stop("Missing standalone precipitation LMRD export.")
  }
  message("Comparing precipitation sources over the last ", window_length(), " shared Creston seasons.")
  holdout <- precipitation_comparison(data_dir, file.path(data_dir, "Creston_calibration_window"))
  plot_precipitation_comparison(
    holdout,
    theory,
    fig$holdout,
    out_png = file.path(diagnostic_plates, "06b_Creston_calibration_window_historical_comparison.png")
  )
  precip_holdout_viewer(
    holdout,
    theory,
    file.path(diagnostic_plates, "06b_Creston_calibration_window_historical_comparison.html")
  )
  message("Evaluating historical precipitation agreement at different sample lengths.")
  size_tables <- file.path(data_dir, "Window_sensitivity")
  creston_size(data_dir, size_tables)
  write_duration_coefficients(data_dir)
  duration_tau_transfer(data_dir, fig$duration_transfer)
}

select_projection_models <- function(root, data_dir, fig, theory, inputs, exclusion_dir) {
  diagnostic_plates <- dirname(fig$exclusion_ratio)
  tables_root <- dirname(data_dir)
  archive_inputs <- inputs
  archive_inputs$annual <- inputs$archive_annual
  archive_anchor <- projection_inputs(root, data_dir, archive_inputs, expected_models = ARCHIVE_MODELS)
  model_screen <- screen_projection_models(archive_anchor, exclusion_dir)
  exclusion_ratio_diagnostics(
    archive_anchor,
    theory,
    exclusion_dir,
    fig$exclusion_ratio,
    file.path(diagnostic_plates, "14a_Automatic_Lmoment_ratio_screen.png"),
    screen = model_screen
  )
  exclusion_l1_ranking(
    file.path(exclusion_dir, "All_models_Historical_heldout_L1.csv"),
    exclusion_dir,
    fig$exclusion_l1,
    file.path(diagnostic_plates, "14b_All_model_heldout_L1_ranking.png"),
    excluded_models = model_screen$excluded
  )
  if (!length(model_screen$retained)) {
    stop(
      "No models passed the automatic ratio screen. See Tables/Model_exclusion for every failed check; production projections were not fitted."
    )
  }
  set_retained_models(model_screen$retained)
  inputs$annual <- keep_retained_models(inputs$archive_annual)
  inputs$index <- keep_retained_models(inputs$archive_index)
  check_model_roster(inputs$annual)
  check_model_roster(inputs$index)
  stopifnot(setequal(retained_models(), model_screen$retained))
  message("Checking sensitivity to the number of seasons.")
  fit_window_widths(
    archive_anchor,
    file.path(tables_root, "Rolling_window_sensitivity"),
    fig$sensitivity,
    individual_pdf = fig$sensitivity_member
  )
  inputs
}

report_projections <- function(data_dir, fig, production, annual_minima, theory) {
  observed_thresholds(
    annual_minima,
    production$scores,
    file.path(data_dir, "Observed_threshold_frequency"),
    fig$empirical
  )
  plot_panels(
    production,
    fig$trace,
    c("L1", "LCV", "Lskewness", "Lkurtosis"),
    c("L1 (m³/s)", "L-CV", "L-skewness", "L-kurtosis"),
    "Anchored low-flow L-moment traces",
    "overview",
    cases = c("Fixed", "Changing")
  )
  plot_panels(
    production,
    fig$moment_members,
    c("L1", "LCV", "Lskewness", "Lkurtosis"),
    c("L1 (m³/s)", "L-CV", "L-skewness", "L-kurtosis"),
    "Anchored individual model L-moments",
    "member",
    cases = c("Fixed", "Changing")
  )
  plot_panels(
    production,
    fig$parameter,
    c("Location", "Scale", "Shape"),
    c("Parameter 1", "Parameter 2", "Parameter 3"),
    "Parameters (family-specific; see parameter key)",
    "traces"
  )
  plot_duration(production, fig$duration)
  aep_metrics <- c("P_lt_0", "P_lt_2.7", "P_lt_3.7")
  aep_labels <- c("P(Q < 0)", "P(Q < 2.7)", "P(Q < 3.7)")
  flow_metrics <- c("Q05", "Q50", "Q95")
  flow_labels <- c("5th percentile (m³/s)", "Median (m³/s)", "95th percentile (m³/s)")
  plot_ensemble_overview(production, fig$shortfall, aep_metrics)
  plot_ensemble_overview(production, fig$flow, flow_metrics)

  plot_panels(
    production,
    fig$individual_shortfall,
    aep_metrics,
    aep_labels,
    "Individual model annual shortfall probabilities",
    "member"
  )
  plot_panels(
    production,
    fig$individual_flow,
    flow_metrics,
    flow_labels,
    "Individual model low-flow quantiles",
    "member"
  )
  plot_lmrd(production, theory, fig$projection_lmrd)
  plot_projection_differences(production, fig$comparison)
}

# Each book follows the order of the entries below.
figure_catalog <- function(stage) {
  paper <- list(
    map = c("01_Watershed_and_hydrograph.pdf", "Watershed and monthly discharge"),
    observed = c(
      "02_Observed_rolling_ratio_points.pdf",
      "Observed L-moment ratios and candidate families"
    ),
    predictors = c(
      "02d_Climate_screen_and_precipitation_transfer.pdf",
      "Comparison of climatic predictors"
    ),
    calibration = c(
      "02e_Optimized_precipitation_transfer.pdf",
      "Calibration of precipitation-based τ-scaling"
    ),
    means = c("04a_QDM_L1_evaluation.pdf", "Mean September five-day minimum discharge"),
    historical = c(
      "03_Historical_ellipsoid_traces.pdf",
      "Historical comparison of raw VIC, QDM and τ-scaling"
    ),
    gof_gap = c(
      "02c_GoF_Distance_gap.pdf",
      "Agreement between distribution rankings by distance difference"
    ),
    homogeneity = c("15a_Ensemble_H1.pdf", "Ensemble heterogeneity"),
    regional_gof = c(
      "15c_Regional_Z_Mahalanobis_agreement.pdf",
      "Hosking–Wallis and Mahalanobis rankings"
    ),
    flow = c("10_Rolling_flow_quantiles.pdf", "September five-day low-flow quantiles"),
    sensitivity = c(
      "16b_Fitted_low_flow_parameters.pdf",
      "Sensitivity of GEV parameters to window length"
    ),
    duration = c("07_Duration_family_Mahalanobis.pdf", "Distribution families by low-flow duration"),
    shortfall = c("09_Rolling_shortfall_AEP.pdf", "September five-day low-flow probabilities")
  )
  diagnostics <- list(
    gof = c(
      "02b_GoF_Distribution_Rankings.pdf",
      "Observed Mahalanobis and conventional GoF: mean ranks and pairwise rank agreement"
    ),
    trace = c("04_Goat_flow_and_ratios.pdf", "Anchored ensemble, observed and proxy L-moment traces"),
    moment_members = c(
      "04b_Individual_moment_traces.pdf",
      "Individual retained GCM L-moment uncertainty"
    ),
    precip = c("06_Creston_precipitation.pdf", "Raw August–September precipitation traces"),
    trace_lmrd = c("06a_Creston_precipitation_LMRD.pdf", "Raw precipitation L-moment ratio diagrams"),
    holdout = c(
      "06b_Creston_calibration_window_historical_comparison.pdf",
      "Historical precipitation comparison on shared seasons"
    ),
    projection_lmrd = c(
      "06c_Anchored_flow_LMRD.pdf",
      "Anchored low-flow ratio trajectories and all theoretical curves"
    ),
    parameter = c("06e_Anchored_parameters.pdf", "Fitted distribution parameter traces"),
    duration_transfer = c(
      "08_Duration_tau_transfer.pdf",
      "Optimized projection coefficient calibration by low-flow duration"
    ),
    empirical = c(
      "09b_Observed_threshold_return_periods.pdf",
      "Observed threshold return periods: count-based, Gringorten and fitted (2.7 and 3.7 m3/s)"
    ),
    individual_shortfall = c(
      "11_Individual_shortfall_traces.pdf",
      "Individual retained GCM shortfall uncertainty"
    ),
    individual_flow = c("12_Individual_flow_traces.pdf", "Individual retained GCM quantile uncertainty"),
    comparison = c(
      "13_Changing_vs_L1_only_effect.pdf",
      "Paired effect of changing family and shape beyond L1-only change"
    ),
    exclusion_ratio = c(
      "14a_Automatic_Lmoment_ratio_screen.pdf",
      "Automatic projection ratio screening and theoretical families"
    ),
    exclusion_l1 = c(
      "14b_All_model_heldout_L1_ranking.pdf",
      "All-model held-out L1 ranking and ratio-screen exclusions"
    ),
    benchmark_h = c(
      "15b_Training_only_H1_comparison.pdf",
      "Historical and rolling H1 benchmark with training-only transfer"
    ),
    homogeneity_detail = c(
      "15d_Regional_family_Z_and_Mahalanobis.pdf",
      "Rolling regional distribution-specific Z and Mahalanobis scores"
    ),
    individual_historical = c(
      "03b_Historical_individual_GCM_QDM_tau.pdf",
      "Historical 3D joint regions for individual GCMs and PNWNAmet"
    ),
    sensitivity_member = c(
      "16b_Individual_GCM_parameters.pdf",
      "Individual GCM fitted low-flow parameters by rolling-window length"
    ),
    supplement_1 = c("02d_Precipitation_projections.pdf", "S1 Precipitation transfer in two planes"),
    supplement_2 = c("02e_Calibration_projections.pdf", "S2 Calibrated transfer in two planes"),
    supplement_3 = c("03_Historical_projections.pdf", "S3 Historical comparison in two planes"),
    supplement_4 = c("16b_All_families_and_widths.pdf", "S4 All families and window lengths")
  )
  entries <- function(items, category) {
    folder <- file.path(stage, "Figures", paste0(category, "_Figures"))
    dir.create(folder, recursive = TRUE, showWarnings = FALSE)
    data.frame(
      id = names(items),
      category = category,
      file = file.path(folder, vapply(items, "[[", "", 1L)),
      title = vapply(items, "[[", "", 2L),
      row.names = NULL
    )
  }
  rbind(entries(paper, "Manuscript"), entries(diagnostics, "Diagnostic"))
}

write_figure_books <- function(stage, catalog) {
  stopifnot(!anyDuplicated(catalog$file), !anyDuplicated(catalog$id))
  missing <- !file.exists(catalog$file)
  if (any(missing)) {
    stop("Missing figures: ", paste(basename(catalog$file[missing]), collapse = ", "))
  }
  catalog$pages <- vapply(catalog$file, qpdf::pdf_length, integer(1L))
  pages <- setNames(catalog$pages, catalog$id)
  stopifnot(
    all(pages > 0L),
    pages["comparison"] == 2L,
    pages["individual_historical"] == 3L,
    pages["sensitivity_member"] == length(ARCHIVE_MODELS),
    all(pages[c("homogeneity", "regional_gof", "homogeneity_detail", "sensitivity")] == 1L),
    all(
      pages[c("moment_members", "individual_shortfall", "individual_flow")] == length(retained_models())
    )
  )

  relative <- function(x) substring(x, nchar(stage) + 2L)
  combine <- function(category, filename) {
    d <- catalog[catalog$category == category, ]
    book <- file.path(stage, filename)
    qpdf::pdf_combine(d$file, output = book)
    ends <- cumsum(d$pages)
    stopifnot(sum(d$pages) == qpdf::pdf_length(book))
    index <- data.frame(
      Figure = seq_len(nrow(d)),
      Category = category,
      Topic = d$title,
      FirstPage = ends - d$pages + 1L,
      LastPage = ends,
      File = relative(d$file),
      Book = relative(book)
    )
    write_results_csv(index, file.path(dirname(d$file[1L]), "Figure_index.csv"))
    index
  }
  paper <- combine("Manuscript", "Goat_River_Focused_Figures.pdf")
  diagnostics <- combine("Diagnostic", "Goat_River_Diagnostic_Figures.pdf")
  write_results_csv(rbind(paper, diagnostics), file.path(stage, "Figure_index.csv"))
  list(manuscript = max(paper$LastPage), diagnostic = max(diagnostics$LastPage))
}

write_figure_notes <- function(stage, production, screen) {
  writeLines(
    c(
      "FIGURE CAPTION NOTES",
      historical_caption_note,
      paste0(
        "Figure 02d common-record predictor screen: ",
        screen_split_label(screen),
        ". ",
        predictor_count(),
        " predictors; all temperatures in Kelvin, daily mean calculated from Tmin/Tmax. Both panels use identical years, bootstrap draws and comparison covariance."
      ),
      "Figure 02d uses the same complete years for all predictors. Figure 02e uses the full paired precipitation and discharge record to calibrate the projection.",
      "The projection bootstrap repeats coefficient selection in each draw. Discharge in the second block contributes to that selection.",
      sprintf(
        "Production anchor: %d complete observed Goat seasons, %d–%d; fixed family %s.",
        length(production$anchor$years),
        min(production$anchor$years),
        production$anchor$end,
        production$anchor$family
      ),
      "Years on rolling plots are the final years of the sampling windows, not individual-year distributions. See the actual annual year ledgers.",
      "Figure 02b compares mean family ranks and pairwise agreement on the observed windows.",
      "Figure 09b compares observed and fitted return periods. See Tables/Historical_validation/Observed_threshold_frequency for event counts and window years.",
      "The hydrograph compares observed mean monthly discharge with raw PNWNAmet-driven VIC discharge.",
      "Observed discharge is black, the Arrow–Creston proxy is ochre and PNWNAmet-driven VIC is green. Individual changing-distribution GCM estimates are grey.",
      "The solid red and dashed blue ensemble estimates use the same evolving mean. The solid curve allows the distribution to change. The dashed curve retains the reference family and standardized shape.",
      "Shading represents pointwise bootstrap limits conditional on at least 400 successful fits. The detailed member intervals are in the numerical tables and individual diagnostics. Missing window endpoints and failed fits are gaps.",
      "Selected families for the three durations are shown together in the duration figure.",
      "Missing line segments or uncoloured family tiles denote unavailable or invalid estimates. Consult the fit and bootstrap audit tables.",
      "Figure 13 shows Changing minus Fixed, with bootstrap limits calculated from paired differences. Probabilities are expressed as percentage-point differences; quantile differences are in m3/s. The zero line indicates no incremental effect of changing shape or family.",
      "Family chronology records covariance-weighted nearest-family ranking for the changing distribution (1-, 5- and 7-day minima). The theory curves are preserved. Historical and future bootstrap ratio covariance is conditional on admissibility; accepted and rejected draw counts are exported. This is not a formal acceptance test or proof of true family changes.",
      "Parameter ribbons in the diagnostic book condition on the point-selected family. They and their traces break where the family changes, because parameter slots have family-specific meanings. Probability and flow-quantile ribbons retain all successfully fitted bootstrap families.",
      "Historical held-out QDM and Arrow validation is separate from production calibration. The shared Arrow/weather validation values are in Tables/Historical_validation/L1_evaluation/Shared_Arrow_weather_heldout_L1.csv.",
      "The automatic ratio screen checks all candidate models, both scenarios and all central projection windows; a failure under either scenario excludes the model from both production ensembles. L1 ranking and H/D are descriptive, not exclusion criteria.",
      "In diagnostic Figure 14a, grey shading denotes the population-inadmissible region; the dashed boundary is the general lower L-kurtosis bound. The full ratio triplet is checked. See Tables/Model_exclusion for all failure reasons.",
      "Figure 15a compares raw VIC with the calibrated five-day precipitation transfer for the projection windows. Diagnostic Figure 15b shows historical and rolling H1 for raw VIC, QDM and training-only tau, with no optimization on later observed discharge. The conventional reference values 1 and 2 are descriptive for dependent GCMs.",
      "Figures 15c and 15d use calibrated projection coefficients for tau. Figure 15c compares rankings by absolute Z and minimum covariance-scaled distance. Triangles mark different top-ranked families. An underline marks windows where all five absolute Z scores exceed the conventional cutoff. Figure 15d shows individual family scores. All package H, Z and discordancy results and covariance banks are in Tables/QDM_HW_benchmark; no member is excluded based on these diagnostics.",
      "Figure 16b shows GEV location, scale and shape for observed discharge and each pooled ensemble for 15, 36 and 55 seasons. See diagnostics for all families and window lengths.",
      "The diagnostic book includes the calibration, observed return periods, individual models and supplements S1–S4."
    ),
    file.path(stage, "Figure_caption_notes.txt")
  )
}

# Redraw figures from a saved run ----

redraw_paper_figures <- function(path, out = NULL) {
  path <- normalizePath(path.expand(path), mustWork = TRUE)
  if (!dir.exists(path)) {
    tmp <- tempfile("goat_paper_")
    dir.create(tmp)
    on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
    paths <- utils::unzip(path, list = TRUE)$Name
    files <- paths[grepl("^Tables/", paths) & !grepl("[.][.]/", paths, fixed = FALSE)]
    if (!length(files)) {
      stop("Choose an unmodified analysis ZIP or the directory containing Tables.")
    }
    utils::unzip(path, files = files, exdir = tmp)
    path <- tmp
  }
  t <- file.path(path, "Tables")
  h <- file.path(t, "Historical_validation")
  b <- file.path(t, "QDM_HW_benchmark")
  if (is.null(out)) {
    out <- file.path(
      path.expand("~/Downloads"),
      paste0("Goat_River_Manuscript_Figures_", format(Sys.time(), "%Y%m%d_%H%M%S"))
    )
  }
  dir.create(out, showWarnings = FALSE, recursive = TRUE)
  fig <- function(f) file.path(out, f)
  go <- function(name) file.path(h, "Climate_predictor_screen", paste0(name, ".csv"))
  f <- function(s) utils::read.csv(s, stringsAsFactors = FALSE, check.names = FALSE)
  restore_transfer(path)
  w <- f(file.path(t, "Projection/Retained_model_weights.csv"))
  set_retained_models(w$Model)
  theory <- f(file.path(h, "Ellipsoids/Population_3D_family_surfaces.csv"))
  screen <- list(
    scores = f(go("Common_record_312_candidate_scores")),
    meta = f(go("Consecutive_climate_predictors")),
    stationary = f(go("Stationary_reference_scores")),
    splits = f(go("Observation_split_years"))
  )
  a <- list(
    held = f(go("Selected_predictor_common_record_scores")),
    splits = screen$splits,
    theory = theory
  )
  paired <- list(
    held = f(file.path(h, "Observed/Paired_50_50_reference_scores.csv")),
    splits = f(file.path(h, "Observed/Paired_50_50_annual_inputs_and_splits.csv")),
    theory = theory
  )
  screen_and_transfer_figure(screen, a, fig("02d_Climate_screen_and_precipitation_transfer.pdf"))
  screen_and_transfer_figure(
    NULL,
    paired,
    fig("02e_Optimized_precipitation_transfer.pdf"),
    optimized = TRUE
  )
  plot_historical_means(h, fig("04a_QDM_L1_evaluation.pdf"))
  paper_gap_figure(
    f(file.path(h, "Mahalanobis_GOF/Concordance_by_Distance_Gap.csv")),
    fig("02c_GoF_Distance_gap.pdf")
  )
  hist <- f(file.path(b, "Historical/Historical_RFA_ensemble_scores.csv"))
  hdata <- list(
    obs = hist[hist$Method == "Observed Goat", ],
    st = hist[hist$Method == "Stationary Goat", ],
    regions = hist[hist$Scenario %in% c("ssp245", "ssp585"), ],
    members = f(file.path(b, "Historical/Historical_member_scores.csv"))
  )
  plot_historical_comparison(hdata, fig("03_Historical_ellipsoid_traces.pdf"))
  plot_heterogeneity(
    f(file.path(b, "Projection/Projection_H.csv")),
    f(file.path(b, "Rolling/Rolling_HW_H.csv")),
    fig("15a_Ensemble_H1.pdf")
  )
  plot_family_agreement(
    list(
      agreement = f(file.path(b, "Projection/Figure_15c_agreement.csv")),
      Z = f(file.path(b, "Projection/Figure_15d_scores.csv"))
    ),
    fig("15c_Regional_Z_Mahalanobis_agreement.pdf")
  )
  a <- f(file.path(t, "Projection/Rolling_anchored_estimates.csv"))
  yy <- unique(a$AnchorYear)
  stopifnot(length(yy) == 1L)
  tables <- list(
    scores = a,
    anchor = list(end = yy),
    duration = f(file.path(t, "Projection/Duration_family_chronology.csv"))
  )
  plot_ensemble_overview(
    tables,
    fig("09_Rolling_shortfall_AEP.pdf"),
    c("P_lt_0", "P_lt_2.7", "P_lt_3.7")
  )
  plot_ensemble_overview(tables, fig("10_Rolling_flow_quantiles.pdf"), c("Q05", "Q50", "Q95"))
  plot_duration(tables, fig("07_Duration_family_Mahalanobis.pdf"))
  m <- f(file.path(t, "Rolling_window_sensitivity/Rolling_parameter_moments.csv"))
  fits <- f(file.path(t, "Rolling_window_sensitivity/Rolling_parameter_fits.csv"))
  fp <- fig("16b_Fitted_low_flow_parameters.pdf")
  plot_gev_by_width(m, fits, fp, paper_extra(fp, "16b_GEV_pooled_by_width.csv"))
  plot_parameter_sensitivity(fits, paper_extra(fp, "16b_All_families_and_widths.pdf"))
  message("Redrew manuscript and supplementary figures from existing scores in ", out)
  invisible(out)
}

# Figure styles and L-moment surfaces ----

paper_font <- local({
  chosen <- NULL
  function(device = TRUE) {
    # Base pdf() only accepts registered PDF families. The fallback device uses
    # Times, so the generic serif alias is appropriate there.
    if (device && identical(names(grDevices::dev.cur()), "pdf")) {
      return("serif")
    }
    if (!is.null(chosen)) {
      return(chosen)
    }
    preferred <- Sys.getenv("GOAT_PAPER_FONT", unset = "")
    if (nzchar(preferred)) {
      chosen <<- preferred
      message("Manuscript figure font (override): ", chosen)
      return(chosen)
    }
    fonts <- character()
    fc <- Sys.which("fc-list")
    if (nzchar(fc)) {
      listed <- tryCatch(
        system2(fc, c(":", "family"), stdout = TRUE, stderr = FALSE),
        error = function(e) character()
      )
      fonts <- c(fonts, trimws(unlist(strsplit(listed, ",", fixed = TRUE))))
    }
    if (requireNamespace("systemfonts", quietly = TRUE)) {
      fonts <- c(
        fonts,
        tryCatch(as.character(systemfonts::system_fonts()$family), error = function(e) character())
      )
    }
    fonts <- unique(fonts[!is.na(fonts) & nzchar(fonts)])
    # Fontconfig/TeX Type 1, macOS OpenType and other local naming conventions.
    candidates <- c(
      "LMRoman10",
      "Latin Modern Roman 10",
      "LM Roman 10",
      "Latin Modern Roman",
      "CMU Serif",
      "Computer Modern Roman",
      "Computer Modern",
      "New Computer Modern",
      "Times New Roman"
    )
    hit <- match(tolower(candidates), tolower(fonts))
    hit <- hit[!is.na(hit)]
    chosen <<- if (length(hit)) fonts[hit[1L]] else "serif"
    if (!tolower(chosen) %in% tolower(candidates[1:4])) {
      warning(
        "Latin Modern Roman 10 not detected; using ",
        chosen,
        ". Install Latin Modern or set GOAT_PAPER_FONT for an exact match.",
        call. = FALSE
      )
    }
    message("Manuscript figure font: ", chosen)
    chosen
  }
})

paper_pdf <- function(
  file,
  width,
  height,
  pointsize = 12,
  onefile = TRUE,
  bg = "white",
  family = paper_font(FALSE)
) {
  if (capabilities("cairo")) {
    grDevices::cairo_pdf(
      file,
      width = width,
      height = height,
      pointsize = pointsize,
      onefile = onefile,
      family = family,
      bg = bg
    )
  } else {
    warning("Cairo unavailable: PDF uses Times instead of Latin Modern Roman 10.", call. = FALSE)
    grDevices::pdf(
      file,
      width = width,
      height = height,
      pointsize = pointsize,
      onefile = onefile,
      family = "Times",
      useDingbats = FALSE,
      bg = bg
    )
  }
  graphics::par(family = if (capabilities("cairo")) family else "serif")
  invisible(grDevices::dev.cur())
}

paper_png <- function(
  filename,
  ...,
  type = if (capabilities("cairo")) "cairo" else getOption("bitmapType"),
  bg = "white"
) {
  grDevices::png(filename, ..., type = type, bg = bg)
  graphics::par(family = paper_font())
  invisible(grDevices::dev.cur())
}
paper_model_lty <- c("solid", "dashed", "dotted", "dotdash", "longdash", "twodash", "13", "31", "73")
paper_family_lty <- c(GEV = 1L, GNO = 2L, GPA = 3L, GLO = 4L, PE3 = 5L)

paper_year_palette <- function(n) {
  grDevices::colorRampPalette(c("#344A77", "#567D9C", "#709B8B", "#B2A05D", "#B56A43", "#8B3D39"))(n)
}
paper_score_palette <- grDevices::colorRampPalette(c(
  "#F5F2EA",
  "#C5D1DA",
  "#7C9CB6",
  "#355E85",
  "#233F62"
))(7L)

paper_export <- function(draw, pdf, png = NULL, width, height) {
  if (!is.null(pdf)) {
    paper_pdf(pdf, width = width, height = height, pointsize = 10)
    tryCatch(draw(), finally = grDevices::dev.off())
  }
  if (!is.null(png)) {
    paper_png(
      png,
      width = width,
      height = height,
      units = "in",
      res = 200,
      pointsize = 10,
      type = if (capabilities("cairo")) "cairo" else getOption("bitmapType")
    )
    tryCatch(draw(), finally = grDevices::dev.off())
  }
  invisible(pdf)
}

ratio_surface_styles <- function() {
  data.frame(
    Family = c("GEV", "GNO", "GPA", "GLO", "PE3"),
    Label = c(
      "Generalized extreme value",
      "Generalized normal",
      "Generalized Pareto",
      "Generalized logistic",
      "Pearson type III"
    ),
    Colour = c("#875A42", "#5C5686", "#9C6C27", "#346A80", "#55714A"),
    ParameterName = c(
      "Hosking GEV kappa",
      "Hosking GNO kappa",
      "Hosking GPA kappa",
      "Hosking GLO kappa",
      "Pearson III conventional skewness"
    ),
    stringsAsFactors = FALSE
  )
}

ratio_surface_loci <- function(n_shape = 181L) {
  if (
    !is.numeric(n_shape) ||
      length(n_shape) != 1L ||
      !is.finite(n_shape) ||
      n_shape != as.integer(n_shape) ||
      n_shape < 8L
  ) {
    stop("n_shape must be an integer of at least eight.")
  }
  if (!requireNamespace("lmomco", quietly = TRUE)) {
    stop("Install the R package lmomco to compute population L-moments.")
  }
  style <- ratio_surface_styles()
  family <- function(f, p, s, k, max_cv) {
    info <- style[style$Family == f, ]
    d <- data.frame(
      Family = f,
      Label = info$Label,
      ParameterName = info$ParameterName,
      Parameter = p,
      Lskew = s,
      Lkurt = k,
      MaxNonnegativeLCV = max_cv,
      stringsAsFactors = FALSE
    )
    d <- d[order(d$Lskew), , drop = FALSE]
    d$ShapeIndex <- seq_len(nrow(d))
    d
  }
  # The surfaces are for display. Fit and rank families on the full grid in family_nodes().
  target <- sort(unique(c(round(seq(-.9998, .9998, length.out = n_shape), 12), 0)))
  normal_kurt <- lmomco::lmomnor(lmomco::vec2par(c(0, 1), "nor"))$ratios[4L]
  theoretical <- function(type, shape) {
    parameters <- lmomco::vec2par(c(0, 1, shape), type)
    unname(lmomco::par2lmom(parameters)$ratios[3:4])
  }
  curve <- function(type, k, max_cv) {
    ratios <- vapply(k, function(shape) theoretical(type, shape), numeric(2L))
    family(toupper(type), k, ratios[1L, ], ratios[2L, ], max_cv)
  }
  # The upper edge of the surface is the L-CV at a zero lower endpoint,
  # where the distribution has a finite lower bound.
  gev_shape <- function(skew) {
    stats::uniroot(function(k) theoretical("gev", k)[1L] - skew, c(-.9999999, 22), tol = 1e-13)$root
  }
  k <- sort(unique(c(vapply(target, gev_shape, numeric(1)), 0)))
  gev <- curve("gev", k, ifelse(k < 0, expm1(-k * log(2)), NA_real_))
  glo <- curve("glo", -target, ifelse(target > 0, target, NA_real_))
  skew <- sort(unique(c(target, 1 / 3)))
  k <- (1 - 3 * skew) / (1 + skew)
  gpa <- curve("gpa", k, 1 / (2 + k))

  # Reflection changes the sign of L-skewness and leaves L-kurtosis unchanged.
  positive_target <- sort(unique(abs(target[target != 0])))
  pr <- function(a) {
    vapply(
      a,
      function(x) {
        unname(lmomco::lmomgam(lmomco::vec2par(c(x, 1), "gam"))$ratios[2:4])
      },
      numeric(3L)
    )
  }
  lr <- function(sigma) {
    vapply(
      sigma,
      function(x) {
        unname(lmomco::lmomln3(lmomco::vec2par(c(0, 0, x), "ln3"))$ratios[2:4])
      },
      numeric(3L)
    )
  }
  select_parameters <- function(p, ratios, extra) {
    proposed <- stats::approx(c(0, ratios[2, ]), c(0, p), positive_target, rule = 2)$y
    sort(unique(c(proposed[proposed > 0], extra)))
  }

  sigma_lookup <- seq(.002, 6.5, length.out = 301L)
  sig <- select_parameters(sigma_lookup, lr(sigma_lookup), 1)
  lognorm <- lr(sig)
  gno <- family(
    "GNO",
    c(sig, 0, -sig),
    c(-lognorm[2, ], 0, lognorm[2, ]),
    c(lognorm[3, ], normal_kurt, lognorm[3, ]),
    c(rep(NA_real_, length(sig)), NA_real_, lognorm[1, ])
  )

  # Gamma's shape a maps to the Pearson conventional skewness g=2/sqrt(a).
  g_lookup <- exp(seq(log(.002), log(360), length.out = 401L))
  g <- select_parameters(g_lookup, pr(4 / g_lookup^2), 2)
  gam <- pr(4 / g^2)
  gam[, g == 2] <- c(.5, 1 / 3, 1 / 6)
  pe3 <- family(
    "PE3",
    c(-g, 0, g),
    c(-gam[2, ], 0, gam[2, ]),
    c(gam[3, ], normal_kurt, gam[3, ]),
    c(rep(NA_real_, length(g)), NA_real_, gam[1, ])
  )
  d <- rbind(gev, gno, gpa, glo, pe3)
  rownames(d) <- NULL
  d
}

full3d_theory_surfaces <- function(lcv = seq(.005, 1, length.out = 25L), n_shape = 181L) {
  if (!is.numeric(lcv) || length(lcv) < 2L || any(!is.finite(lcv)) || any(lcv <= 0)) {
    stop("lcv must contain at least two distinct, positive, finite coordinates.")
  }
  lcv <- sort(unique(lcv))
  if (length(lcv) < 2L) {
    stop("lcv must contain at least two distinct coordinates.")
  }
  loci <- ratio_surface_loci(n_shape = n_shape)
  vertices <- loci[rep(seq_len(nrow(loci)), each = length(lcv)), , drop = FALSE]
  vertices$CVIndex <- rep(seq_along(lcv), nrow(loci))
  vertices$LCV <- lcv[vertices$CVIndex]
  tol <- 32 * .Machine$double.eps
  vertices$NonnegativeSupport <- is.finite(vertices$MaxNonnegativeLCV) &
    vertices$LCV <= vertices$MaxNonnegativeLCV + tol
  vars <- c(
    "Family",
    "Label",
    "ShapeIndex",
    "CVIndex",
    "ParameterName",
    "Parameter",
    "Lskew",
    "LCV",
    "Lkurt",
    "MaxNonnegativeLCV",
    "NonnegativeSupport"
  )
  vertices <- vertices[, vars]
  rownames(vertices) <- NULL
  vertices
}

orb_style <- function(roles, models = rep("", length(roles)), scenarios = rep("", length(roles))) {
  reference <- data.frame(
    role = c("observed", "baseline", "weather", "transfer", "model"),
    fill = c("#292929", "#8C645B", "#A27A36", "#3B7295", NA_character_),
    ink = c("#202020", "#8A493D", "#99651D", "#245780", NA_character_),
    pch = c(23L, 22L, 24L, 21L, 16L),
    rim_alpha = c(.92, .78, .78, .78, .46),
    rim_lwd = c(1.53, 1.10, 1.10, 1.10, .65),
    ring_front_alpha = c(.86, .69, .69, .69, .38),
    ring_back_alpha = c(.35, .28, .28, .28, .15),
    ring_lwd = c(.90, .80, .80, .80, .52),
    marker_cex = c(.87, .79, .79, .79, .43),
    marker_lwd = c(.63, .85, .67, .67, .52),
    stringsAsFactors = FALSE
  )
  stopifnot(
    length(models) == length(roles),
    length(scenarios) == length(roles),
    all(roles %in% reference$role)
  )
  style <- reference[match(roles, reference$role), , drop = FALSE]
  rownames(style) <- NULL
  members <- roles == "model"
  stopifnot(
    all(models[members] %in% names(model_colours())),
    all(scenarios[members] %in% c("ssp245", "ssp585"))
  )
  style$fill[members] <- unname(model_colours()[models[members]])
  style$ink[members] <- style$fill[members]
  style$ring_ink <- style$ink
  style$lty <- unname(c(observed = 1L, baseline = 2L, weather = 4L, transfer = 5L, model = 1L)[roles])
  style$rim_lwd <- ifelse(roles == "observed", 1.25, ifelse(members, .65, .9))
  style$ring_lwd <- ifelse(members, .48, .72)
  style$ring_front_alpha <- ifelse(members, .64, .95)
  style$ring_back_alpha <- ifelse(members, .35, .55)
  open <- members & scenarios == "ssp585"
  style$pch[open] <- 1L
  style$marker_cex[open] <- .65
  style$marker_bg <- style$ink
  style$marker_col <- style$ink
  early <- roles == "baseline"
  style$marker_bg[early] <- "white"
  style$marker_col[early | members] <- style$ink[early | members]
  style
}

# Coordinates and covariance matrices follow the order L-CV, L-skewness,
# L-kurtosis. The camera projects normalized ratios onto a y-down plane; map
# translates and scales that plane into the plotting coordinates for the panel.
orb_draw <- function(
  centres,
  covariances,
  level,
  roles,
  models,
  scenarios,
  lower,
  span,
  camera,
  map,
  w,
  h,
  style = NULL
) {
  centres <- as.matrix(centres)
  stopifnot(
    ncol(centres) == 3L,
    nrow(centres) == length(roles),
    length(roles) > 0L,
    length(covariances) == length(roles),
    length(level) == 1L,
    level > 0,
    level < 1,
    all(is.finite(centres)),
    length(lower) == 3L,
    all(is.finite(lower)),
    length(span) == 3L,
    all(is.finite(span)),
    all(span > 0),
    all(dim(camera) == c(2L, 3L)),
    w > 0,
    h > 0
  )
  if (is.null(style)) {
    style <- orb_style(roles, models, scenarios)
  }
  stopifnot(nrow(style) == length(roles))
  cross <- function(x, y) {
    c(x[2] * y[3] - x[3] * y[2], x[3] * y[1] - x[1] * y[3], x[1] * y[2] - x[2] * y[1])
  }
  unit <- function(x) x / sqrt(sum(x * x))
  view <- unit(cross(camera[1, ], camera[2, ]))
  radius <- sqrt(stats::qchisq(level, df = 3))
  angle <- seq(0, 2 * pi, length.out = 100L)
  circle <- cbind(cos(angle), sin(angle))
  regions <- lapply(seq_len(nrow(centres)), function(i) {
    center_normalized <- (centres[i, ] - lower) / span
    B <- sweep(radius * t(chol(covariances[[i]])), 1, span, "/")
    M <- camera %*% B
    position <- as.numeric(camera %*% center_normalized)
    rim_basis <- qr.Q(qr(t(M)))
    rim <- sweep(circle %*% t(rim_basis) %*% t(M), 2, position, "+")
    list(B = B, M = M, position = position, rim = rim)
  })
  # Paper rendering: vector outlines and principal sections, without a shaded raster.
  ordering <- order(match(roles, c("model", "baseline", "weather", "transfer", "observed")))
  # Three complete surface sections in the XY, XZ and YZ planes of the
  # unit sphere. The same Cholesky transform that defines the confidence
  # surface maps these circles to their correct ellipses on that surface.
  ring_planes <- list(c(1L, 2L), c(1L, 3L), c(2L, 3L))
  half_turn <- seq(-pi / 2, pi / 2, length.out = 65L)
  for (front in c(FALSE, TRUE)) {
    for (i in ordering) {
      if (style$ring_lwd[i] <= 0) {
        next
      }
      region <- regions[[i]]
      # The surface normal at B*u is proportional to B^{-T}*u. Its dot
      # product with the camera direction changes sign at the two joins.
      facing <- solve(region$B, view)
      opacity <- if (front) style$ring_front_alpha[i] else style$ring_back_alpha[i]
      colour <- grDevices::adjustcolor(style$ring_ink[i], alpha.f = opacity)
      for (axes in ring_planes) {
        angle <- atan2(facing[axes[2L]], facing[axes[1L]]) + half_turn
        if (!front) {
          angle <- angle + pi
        }
        section <- cbind(cos(angle), sin(angle)) %*% t(region$M[, axes, drop = FALSE])
        xy <- map(sweep(section, 2L, region$position, "+"))
        graphics::lines(
          xy[, 1],
          xy[, 2],
          col = colour,
          lwd = style$ring_lwd[i],
          lty = if (front) style$lty[i] else 3
        )
      }
    }
  }
  for (i in ordering) {
    rim <- map(regions[[i]]$rim)
    colour <- grDevices::adjustcolor(style$ink[i], alpha.f = style$rim_alpha[i])
    graphics::lines(rim[, 1], rim[, 2], col = colour, lwd = style$rim_lwd[i], lty = style$lty[i])
  }
  for (i in ordering) {
    position <- map(matrix(regions[[i]]$position, nrow = 1L))
    graphics::points(
      position[1],
      position[2],
      pch = style$pch[i],
      bg = style$marker_bg[i],
      col = style$marker_col[i],
      cex = style$marker_cex[i],
      lwd = style$marker_lwd[i]
    )
  }
  invisible(NULL)
}

# The common orthographic frame is expressed in (skewness, CV, kurtosis)
# order. Both historical and observed panels use this exact orientation.
paper_lmr_frame <- function() rbind(c(230, 85, 0), c(23, -72, -205))

# One unshaded wireframe for all static L-moment ellipsoid panels.
# project() maps normalized (L-CV, L-skewness, L-kurtosis) coordinates
# to the panel. The floor and walls deliberately have no polygon fill.
paper_lmr_box <- function(project) {
  vertices <- rbind(c(0, 0, 0), c(0, 1, 0), c(1, 0, 0), c(1, 1, 0), c(0, 0, 1), c(1, 0, 1), c(1, 1, 1))
  xy <- project(vertices)
  back <- rbind(c(6L, 7L), c(3L, 6L), c(4L, 7L), c(5L, 6L), c(3L, 4L), c(1L, 3L))
  axes <- rbind(c(1L, 2L), c(2L, 4L), c(1L, 5L))
  draw <- function(edges, col, lwd) {
    graphics::segments(
      xy[edges[, 1L], 1L],
      xy[edges[, 1L], 2L],
      xy[edges[, 2L], 1L],
      xy[edges[, 2L], 2L],
      col = col,
      lwd = lwd
    )
  }
  draw(back, "#E2E2E2", .8)
  draw(axes, "#858585", 1)
  invisible(NULL)
}

# Common translucent fills for the five population distribution surfaces.
theory_surface_style <- list(
  colours = c(GEV = "#963F39", GNO = "#755487", GPA = "#AA812B", GLO = "#3E6F90", PE3 = "#53783D"),
  alpha = .10
)

observed_family_colours <- theory_surface_style$colours

observed_population_sheets <- function(theory, lower, upper) {
  stopifnot(
    all(c("Family", "ShapeIndex", "Lskew", "Lkurt", "LCV") %in% names(theory)),
    setequal(names(observed_family_colours), theory$Family)
  )
  pieces <- list()
  for (f in names(observed_family_colours)) {
    grid <- theory[theory$Family == f, ]
    cap <- c(max(min(grid$LCV), lower[2]), min(max(grid$LCV), upper[2]))
    stopifnot(cap[1] < cap[2])
    v <- unique(grid[c("ShapeIndex", "Lskew", "Lkurt")])
    v <- v[order(v$Lskew), ]
    stopifnot(!anyDuplicated(v$ShapeIndex), !anyDuplicated(v$Lskew), all(is.finite(as.matrix(v))))
    xlim <- c(max(lower[1], min(v$Lskew)), min(upper[1], max(v$Lskew)))
    stopifnot(diff(xlim) > 0)
    x <- sort(unique(c(xlim, v$Lskew[v$Lskew > xlim[1] & v$Lskew < xlim[2]])))
    at <- function(xx) stats::approx(v$Lskew, v$Lkurt, xout = xx, ties = "ordered")$y
    z <- at(x)
    # Add exact crossings in the kurtosis dimension before clipping. Sweeping
    # each continuous curve along L-CV creates one uninterrupted surface.
    for (limit in c(lower[3], upper[3])) {
      a <- head(z, -1L)
      b <- tail(z, -1L)
      j <- which((a - limit) * (b - limit) < 0)
      if (length(j)) {
        x <- sort(c(x, x[j] + (x[j + 1L] - x[j]) * (limit - a[j]) / (b[j] - a[j])))
        z <- at(x)
      }
    }
    midpoint <- (head(z, -1L) + tail(z, -1L)) / 2
    use <- which(midpoint >= lower[3] & midpoint <= upper[3])
    if (!length(use)) {
      next
    }
    for (j in split(use, cumsum(c(TRUE, diff(use) != 1L)))) {
      j <- c(j, tail(j, 1L) + 1L)
      front <- cbind(x[j], cap[1], z[j])
      back <- cbind(x[j], cap[2], z[j])
      pieces[[length(pieces) + 1L]] <- list(
        family = f,
        xyz = rbind(front, back[nrow(back):1L, , drop = FALSE])
      )
    }
  }
  stopifnot(setequal(vapply(pieces, function(x) x$family, ""), names(observed_family_colours)))
  pieces
}

draw_joint_regions <- function(
  centers,
  covariance,
  roles,
  theory,
  heading = "",
  embedded = FALSE,
  panel_ids = NULL
) {
  covariance <- lapply(covariance, check_joint_covariance, n = 3L, label = "Three-ratio ellipsoid")
  half_width <- lapply(covariance, function(s) sqrt(stats::qchisq(.95, 3) * diag(s)))
  ranges <- rbind(
    do.call(rbind, Map(`-`, centers, half_width)),
    do.call(rbind, Map(`+`, centers, half_width))
  )
  lower <- apply(ranges, 2L, min)
  upper <- apply(ranges, 2L, max)
  margin <- .045 * (upper - lower)
  lower <- lower - margin
  upper <- upper + margin
  ticks <- Map(
    function(a, b) {
      v <- pretty(c(a, b), n = 4)
      v[v >= a & v <= b]
    },
    lower,
    upper
  )
  if (length(ticks[[2]]) >= 5L) {
    ticks[[2]] <- ticks[[2]][seq.int(1L, length(ticks[[2]]), 2L)]
  }
  # Identical axes, scale and camera on both panels. Columns describe the
  # on-page horizontal and vertical displacement along each data axis.
  frame <- paper_lmr_frame()
  camera <- sweep(frame, 2L, upper - lower, "/")
  # The page axes are skewness, CV and kurtosis. Pass the same projection and
  # covariance to the shared renderer in its expected order: CV, skewness, kurtosis.
  canonical <- c(2L, 1L, 3L)
  region_centres <- do.call(rbind, centers)[, canonical, drop = FALSE]
  region_covariances <- lapply(covariance, function(S) S[canonical, canonical, drop = FALSE])
  panel_size <- c(315, 277)
  region_camera <- sweep(frame[, canonical, drop = FALSE], 1L, panel_size, "/")
  planes <- observed_population_sheets(theory, lower, upper)
  # Order the translucent reference sheets along the viewing axis. Data
  # ellipsoids are drawn above this layer so their intersections stay legible.
  normal <- c(17425, -47150, 18515)
  depth <- vapply(
    planes,
    function(sheet) sum(normal * (colMeans(sheet$xyz) - lower) / (upper - lower)),
    numeric(1)
  )
  planes <- planes[order(depth)]
  ink <- "#313131"
  muted <- "#575757"
  grid <- "#E2E2E2"
  if (!embedded) {
    graphics::par(mfrow = c(1L, 1L), mar = rep(0, 4), oma = rep(0, 4))
  }
  graphics::par(
    family = paper_font(),
    ps = if (embedded) graphics::par("ps") else 12,
    cex = 1,
    xaxs = "i",
    yaxs = "i"
  )
  graphics::plot.new()
  graphics::plot.window(xlim = c(-30, 905), ylim = c(if (embedded) 420 else 720, 0))
  label <- function(x, y, value, size = 12, face = 1, color = ink, align = 0, angle = 0) {
    graphics::text(
      x,
      y,
      value,
      adj = c(align, .5),
      srt = angle,
      cex = size / 12,
      font = face,
      col = color
    )
  }
  if (nzchar(heading)) {
    label(33, 19, heading, 17, 2)
  }
  levels <- c(.50, .95)
  if (is.null(panel_ids)) {
    panel_ids <- if (embedded) c("i", "ii") else letters[1:2]
  }
  for (panel in seq_along(levels)) {
    level <- levels[panel]
    x0 <- c(80, 516)[panel]
    y0 <- 336
    panel_id <- panel_ids[panel]
    label(
      x0 - 43,
      if (nzchar(heading)) 48 else 35,
      sprintf("(%s)    %d%% joint regions", panel_id, round(100 * level)),
      17,
      2
    )
    project <- function(x) {
      scaled <- sweep(as.matrix(x), 2L, lower, "-")
      sweep(scaled %*% t(camera), 2L, c(x0, y0), "+")
    }
    cube <- function(x, y, z) c(x0, y0) + as.numeric(frame %*% c(x, y, z))
    line <- function(a, b, color, width = 1) {
      graphics::segments(a[1L], a[2L], b[1L], b[2L], col = color, lwd = width)
    }
    for (sheet in planes) {
      graphics::polygon(
        project(sheet$xyz),
        border = NA,
        col = grDevices::adjustcolor(
          observed_family_colours[sheet$family],
          alpha.f = theory_surface_style$alpha
        )
      )
    }
    num <- function(x) formatC(x, digits = 2, format = "f")
    for (i in 1:3) {
      for (value in ticks[[i]]) {
        f <- (value - lower[i]) / (upper[i] - lower[i])
        if (i == 1L) {
          a <- cube(f, 0, 0)
          line(a, a + c(0, 2), grid, .65)
          label(a[1], a[2] + 11, num(value), 10.5, color = muted, align = .5)
        } else if (i == 2L) {
          a <- cube(1, f, 0)
          line(a, a + c(2, 1), grid, .65)
          label(a[1] + 8, a[2] + 3, num(value), 10.5, color = muted)
        } else {
          a <- cube(0, 0, f)
          line(a, a + c(-2, 0), grid, .65)
          label(a[1] - 8, a[2], num(value), 10.5, color = muted, align = 1)
        }
      }
    }
    paper_lmr_box(function(v) {
      sweep(as.matrix(v) %*% t(frame[, canonical, drop = FALSE]), 2L, c(x0, y0), "+")
    })
    label(x0 + 120, y0 + 46, "L-skewness", 11.5, 2, align = .5)
    label(x0 + 308, y0 + 36, "L-CV", 11.5, 2, align = .5)
    label(x0 - 62, y0 - 96, "L-kurtosis", 12, 2, align = .5, angle = 90)
    map <- function(xy) sweep(sweep(xy, 2L, panel_size, "*"), 2L, c(x0, y0), "+")
    orb_draw(
      region_centres,
      region_covariances,
      level,
      roles,
      rep("", length(roles)),
      rep("", length(roles)),
      lower[canonical],
      (upper - lower)[canonical],
      region_camera,
      map,
      panel_size[1],
      panel_size[2]
    )
  }
  invisible(label)
}

plot_observed_transfer <- function(held_reference, theory, panel_ids = NULL) {
  ids <- c("GOAT_OBS", "P_08_09", "GOAT_STATIONARY")
  stopifnot(!anyDuplicated(held_reference$PredictorID), all(ids %in% held_reference$PredictorID))
  cols <- c(
    "Pred2",
    "Pred3",
    "Pred4",
    "Cov22",
    "Cov23",
    "Cov24",
    "Cov33",
    "Cov34",
    "Cov44",
    "Jaccard50",
    "Jaccard95",
    "Distance"
  )
  rows <- held_reference[match(ids, held_reference$PredictorID), cols, drop = FALSE]
  z <- lapply(seq_len(nrow(rows)), function(i) as.numeric(rows[i, c("Pred3", "Pred2", "Pred4")]))
  cov <- lapply(seq_len(nrow(rows)), function(i) {
    v <- as.numeric(rows[i, c("Cov22", "Cov23", "Cov24", "Cov33", "Cov34", "Cov44")])
    S <- matrix(v[c(1, 2, 3, 2, 4, 5, 3, 5, 6)], 3L)
    S[c(2, 1, 3), c(2, 1, 3)]
  })
  names(z) <- names(cov) <- ids
  D <- vapply(z, function(p) sqrt(stats::mahalanobis(p, z[[1]], cov[[1]])), 0.0)
  stopifnot(all(abs(D - rows$Distance) < 1e-8))
  roles <- c("observed", "transfer", "baseline")
  draw_joint_regions(z, cov, roles, theory, heading = "", embedded = TRUE, panel_ids = panel_ids)
  invisible(NULL)
}

# Project the 3D regions with their three-degree-of-freedom cutoffs.
paper_ratio_views <- function(rows, pdf, paired = FALSE, calibrated = FALSE) {
  if (paired) {
    rows <- rows[match(c("GOAT_OBS", "P_08_09", "GOAT_STATIONARY"), rows$PredictorID), ]
    rows$LCV <- rows$Pred2
    rows$Lskew <- rows$Pred3
    rows$Lkurt <- rows$Pred4
    groups <- list(rows)
    labels <- c(
      "Observed",
      if (calibrated) "Calibrated τ-scaling" else "τ-scaling",
      "Stationary reference"
    )
    inks <- c("#191919", "#275E86", "#974F40")
    subtitles <- c("50% joint region", "95% joint region")
  } else {
    v <- rows$regions
    groups <- lapply(names(ssp_label)[1:2], function(ss) {
      a <- v[v$Scenario == ss, ]
      bind_rows_nonempty(list(rows$obs, rows$st, a[match(MAIN_METHODS, a$Method), ]))
    })
    labels <- c("Observed", "Stationary reference", "Raw VIC", "QDM", "τ-scaling")
    inks <- unname(historical_colours)
    subtitles <- unname(ssp_label[1:2])
  }
  stopifnot(all(vapply(groups, nrow, integer(1)) == length(inks)))
  ang <- seq(0, 2 * pi, length.out = 301L)
  curve_xy <- function(z, j, p) {
    ix <- if (j == 1L) c(2, 1) else c(2, 3)
    m <- read_ratio_centre(z)[ix]
    S <- read_covariance(z)[ix, ix]
    stopifnot(all(is.finite(m)), isTRUE(all(eigen(S, symmetric = TRUE, only.values = TRUE)$values > 0)))
    xy <- cbind(cos(ang), sin(ang)) %*% chol(S) * sqrt(qchisq(p, df = 3))
    sweep(xy, 2, m, "+")
  }
  paper_pdf(pdf, 10.7, 7.7, pointsize = 12, family = comparison_font())
  on.exit(dev.off(), add = TRUE)
  layout(rbind(matrix(1:4, 2, 2, byrow = TRUE), c(5, 5)), heights = c(1, 1, if (paired) .19 else .28))
  par(
    las = 1,
    xaxs = "i",
    yaxs = "i",
    cex = 1,
    family = comparison_font(),
    mgp = c(2.45, .55, 0),
    tcl = -.18
  )
  for (i in 1:2) {
    for (j in 1:2) {
      g <- groups[[if (paired) 1L else i]]
      p <- if (paired) c(.50, .95)[i] else c(.95, .50)
      allpts <- do.call(
        rbind,
        lapply(groups, function(a) {
          do.call(rbind, lapply(seq_len(nrow(a)), function(k) curve_xy(a[k, ], j, .95)))
        })
      )
      pad <- function(v) range(v) + c(-.07, .07) * diff(range(v))
      par(mar = c(3.65, 4.0, 2, .85))
      plot.new()
      plot.window(pad(allpts[, 1]), pad(allpts[, 2]))
      abline(h = axTicks(2), v = axTicks(1), col = "#E5E7E8", lwd = .65)
      axis(1, lwd = .7, cex.axis = .90)
      axis(2, lwd = .7, cex.axis = .90)
      mtext("L-skewness", 1, line = 1.97, cex = .97)
      mtext(if (j == 1L) "L-CV" else "L-kurtosis", 2, line = 2.59, las = 0, cex = .97)
      mtext(
        sprintf("(%s)  %s", letters[2L * (i - 1L) + j], subtitles[i]),
        3,
        line = .5,
        adj = 0,
        font = 2,
        cex = 1.03
      )
      for (level in p) {
        for (k in rev(seq_len(nrow(g)))) {
          xy <- curve_xy(g[k, ], j, level)
          lines(
            xy,
            col = inks[k],
            lwd = if (level < .9 || paired) 1.8 else 1.13,
            lty = if (paired || level < .9) 1 else 2
          )
        }
      }
      points(
        g$Lskew,
        if (j == 1L) g$LCV else g$Lkurt,
        pch = c(18, rep(16, nrow(g) - 1L)),
        col = inks,
        cex = .88
      )
    }
  }
  par(mar = rep(0, 4))
  plot.new()
  legend(
    .5,
    if (paired) .57 else .77,
    xjust = .5,
    yjust = .5,
    legend = labels,
    bty = "n",
    lty = 1,
    lwd = 1.8,
    pch = c(18, rep(16, length(inks) - 1)),
    col = inks,
    horiz = TRUE,
    cex = .95,
    x.intersp = 1.5
  )
  if (!paired) {
    legend(
      .5,
      .25,
      xjust = .5,
      yjust = .5,
      legend = c("50% joint region", "95% joint region"),
      col = "#242424",
      lty = 1:2,
      lwd = c(1.8, 1.13),
      bty = "n",
      horiz = TRUE,
      cex = .95,
      x.intersp = 1.5
    )
  }
  invisible(pdf)
}

# Diagnostic paths for the same calculations in a production or replot run.
paper_extra <- function(path, name) {
  d <- if (basename(dirname(path)) == "Manuscript_Figures") {
    file.path(dirname(dirname(path)), "Diagnostic_Figures")
  } else {
    file.path(dirname(path), "Diagnostics")
  }
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
  file.path(d, name)
}

paper_panel_layout <- function(
  nrows,
  legend_height = .38,
  mar = c(2.4, 4.2, 1.9, 1),
  oma = c(.25, .25, 2.5, .25)
) {
  ids <- matrix(c(seq_len(2L * nrows), rep(2L * nrows + 1L, 2L)), ncol = 2L, byrow = TRUE)
  graphics::layout(ids, heights = c(rep(1, nrows), legend_height))
  graphics::par(mar = mar, oma = oma, mgp = c(2.3, .65, 0), tcl = -.2, bty = "l", family = paper_font())
}

paper_legend_panel <- function() {
  graphics::par(mar = rep(0, 4), xpd = FALSE)
  graphics::plot.new()
  graphics::plot.window(xlim = c(0, 1), ylim = c(0, 1), xaxs = "i", yaxs = "i")
}
paper_arrow_label <- "Arrow–Creston proxy"
paper_source_colours <- c(
  Observed = "#222222",
  Arrow = "#8060A0",
  Weather = "#AE6D31",
  Ensemble = "#32678A"
)

paper_source_legend <- function(y = .75, observed = TRUE, member = NULL, traces = FALSE, cex = .95) {
  labs <- c(
    Observed = "Observed",
    Arrow = paper_arrow_label,
    Weather = "PNWNAmet-driven VIC",
    Ensemble = "GCM ensemble"
  )
  cols <- paper_source_colours
  if (!observed) {
    labs <- labs[names(labs) != "Observed"]
    cols <- cols[names(cols) != "Observed"]
  }
  if (!is.null(member)) {
    labs <- c(labs, member)
    cols <- c(cols, unname(model_colours()[member]))
  }
  if (traces) {
    labs <- c(labs, "Individual GCMs")
    cols <- c(cols, "gray55")
  }
  graphics::legend(
    .5,
    y,
    legend = unname(labs),
    col = unname(cols),
    lty = 1,
    lwd = 1.65,
    xjust = .5,
    yjust = .5,
    ncol = length(labs),
    bty = "n",
    cex = cex,
    seg.len = 2,
    x.intersp = .7
  )
}

paper_case_legend <- function(y = .29, cex = .95) {
  # The line type identifies the distribution treatment; the colour identifies
  # the source. Both cases have separate pointwise conditional bootstrap bands.
  graphics::legend(
    .5,
    y,
    legend = c(
      "Changing family and shape",
      "Fixed family and shape (L1 only)",
      "95% bootstrap interval",
      "Observed reference"
    ),
    col = c("gray25", "gray25", "#B5C6D3", "gray55"),
    lty = c(1, 2, NA, 3),
    lwd = c(1.7, 1.7, NA, 1),
    pch = c(NA, NA, 15, NA),
    pt.cex = 2,
    xjust = .5,
    yjust = .5,
    ncol = 4L,
    bty = "n",
    cex = cex,
    seg.len = 2.2,
    x.intersp = .7
  )
}

# Study area and hydrograph ----

# Each Esri image is stored with its returned extent in BC Albers (EPSG 3005).
satellite_basemap <- function(ext, width, name, cache, fetch = NULL) {
  height <- max(100L, round(width * diff(ext[3:4]) / diff(ext[1:2])))
  query_bounds <- round(ext[c(1, 3, 2, 4)], 1)
  token <- paste(c(name, query_bounds, width, height), collapse = "_")
  cache_file <- file.path(cache, paste0("World_Imagery_", token, ".rds"))
  valid <- function(x) {
    is.list(x) &&
      identical(x$epsg, 3005L) &&
      length(x$extent) == 4L &&
      all(is.finite(x$extent)) &&
      is.raw(x$bytes) &&
      length(x$bytes) > 512L &&
      identical(as.integer(head(x$bytes, 8L)), c(137L, 80L, 78L, 71L, 13L, 10L, 26L, 10L))
  }
  img <- if (file.exists(cache_file)) tryCatch(readRDS(cache_file), error = function(e) NULL)
  if (!valid(img)) {
    if (is.null(fetch)) {
      stop("Missing ", basename(cache_file), ". Run Rscript get_data.R first.")
    }
    img <- fetch(ext, name, width, height, query_bounds, cache_file, valid)
  }
  img$raster <- png::readPNG(img$bytes, native = TRUE)
  img$bytes <- NULL
  img
}

# Pointwise 95% bootstrap percentile intervals for mean monthly discharge,
# based on paired calendar-year resampling shared by both series.
monthly_hydrograph <- function(z, B = GOAT_RESAMPLES, seed = 2680444L) {
  z <- z[is.finite(z$Flow) & is.finite(z$VIC), ]
  z$Year <- as.integer(substr(z$Date, 1, 4))
  z$Month <- as.integer(substr(z$Date, 6, 7))
  years <- sort(unique(z$Year))
  ny <- length(years)
  whole_years <- factor(z$Year, levels = years)
  months <- factor(z$Month, levels = 1:12)
  ns <- unclass(table(whole_years, months))
  sum_month <- function(x) {
    totals <- tapply(x, list(whole_years, months), sum)
    totals[is.na(totals)] <- 0
    totals
  }
  totals <- list(Measured = sum_month(z$Flow), Weather = sum_month(z$VIC))
  old_seed <- get0(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  on.exit(
    if (is.null(old_seed)) {
      if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
        rm(".Random.seed", envir = .GlobalEnv)
      }
    } else {
      assign(".Random.seed", old_seed, envir = .GlobalEnv)
    },
    add = TRUE
  )
  set.seed(seed)
  weights <- t(stats::rmultinom(B, size = ny, prob = rep(1 / ny, ny)))
  num_dates <- weights %*% ns
  result <- data.frame(
    Month = 1:12,
    BootstrapDraws = B,
    PairedDays = as.integer(colSums(ns)),
    YearsWithData = as.integer(colSums(ns > 0))
  )
  for (series in names(totals)) {
    boot_mean <- (weights %*% totals[[series]]) / num_dates
    quant <- apply(boot_mean, 2L, stats::quantile, probs = c(.025, .975), na.rm = TRUE, names = FALSE)
    result[[series]] <- as.numeric(colSums(totals[[series]]) / colSums(ns))
    result[[paste0(series, "Lo")]] <- quant[1L, ]
    result[[paste0(series, "Hi")]] <- quant[2L, ]
  }
  result$CalendarYearsWithData <- vapply(
    1:12,
    function(i) {
      paste(years[ns[, i] > 0], collapse = ", ")
    },
    ""
  )
  result
}

# Both archives supply regular geographical cell centres. Build the boundary
# halfway to neighbouring centres in the original longitude/latitude coordinates
# before transforming the boundary into the map's BC Albers projection.
map_climate_cells <- function(input_root, meta, weather, table_dir) {
  archive <- file.path(input_root, "Goat_CMIP6_Inputs")
  mf <- utils::read.csv(file.path(archive, "Climate", "Climate_manifest.csv"), stringsAsFactors = FALSE)
  geometry_fields <- c(
    "GridLongitude",
    "GridLatitude",
    "GridLongitudeStep",
    "GridLatitudeStep",
    "GridLongitudeOrigin",
    "GridLatitudeOrigin"
  )
  cell <- unique(mf[geometry_fields])
  stopifnot(
    nrow(cell) == 1L,
    length(unique(mf$Model)) == 9L,
    setequal(unique(mf$Scenario), c("ssp245", "ssp585")),
    all(is.finite(as.matrix(cell))),
    cell$GridLongitudeStep > 0,
    cell$GridLatitudeStep > 0,
    abs(cell$GridLongitude - meta$ClimateGridLongitude) < 1e-7,
    abs(cell$GridLatitude - meta$ClimateGridLatitude) < 1e-7
  )
  xy_station <- c(meta$ClimateStationLongitude, meta$ClimateStationLatitude)
  can_step <- c(cell$GridLongitudeStep, cell$GridLatitudeStep)
  can_origin <- c(cell$GridLongitudeOrigin, cell$GridLatitudeOrigin)
  can_center <- c(cell$GridLongitude, cell$GridLatitude)
  stopifnot(
    max(abs(can_origin + round((xy_station - can_origin) / can_step) * can_step - can_center)) < 1e-6
  )
  can <- c(can_center[1] + c(-1, 1) * can_step[1] / 2, can_center[2] + c(-1, 1) * can_step[2] / 2)
  axes_file <- file.path(input_root, "Historical_Flow_Inputs", "PNWNAmet_precip", "axes.txt")
  lines <- readLines(axes_file, warn = FALSE)
  stopifnot(length(lines) == 4L, identical(trimws(lines[c(1, 3)]), c("lat", "lon")))
  parse_axis <- function(line) scan(text = gsub("\\[|\\]", "", line), sep = ",", quiet = TRUE)
  lat <- parse_axis(lines[2L])
  lon <- parse_axis(lines[4L])
  i <- as.integer(weather$ZeroBasedLongitudeIndex) + 1L
  j <- as.integer(weather$ZeroBasedLatitudeIndex) + 1L
  stopifnot(
    all(diff(lon) > 0),
    all(diff(lat) < 0),
    i > 1L,
    i < length(lon),
    j > 1L,
    j < length(lat),
    which.min(abs(lon - xy_station[1L])) == i,
    which.min(abs(lat - xy_station[2L])) == j,
    abs(lon[i] - weather$GridLongitude) < 1e-8,
    abs(lat[j] - weather$GridLatitude) < 1e-8
  )
  middle <- function(axis, k) sort((axis[k] + axis[k + c(-1L, 1L)]) / 2)
  pnw <- c(middle(lon, i), middle(lat, j))
  boxes <- list("CanDCS-M6" = can, "PNWNAmet" = pnw)
  # Sample meridians and parallels at sixteen equal increments per
  # edge. Thus Albers receives the curved geographic edges as well as corners.
  rings <- lapply(boxes, function(bb) {
    u <- seq(0, 1, length.out = 17L)[-17L]
    corners <- rbind(bb[c(1L, 3L)], bb[c(2L, 3L)], bb[c(2L, 4L)], bb[c(1L, 4L)], bb[c(1L, 3L)])
    parts <- lapply(1:4, function(k) {
      matrix(corners[k, ], nrow = length(u), ncol = 2, byrow = TRUE) +
        u %o% (corners[k + 1L, ] - corners[k, ])
    })
    rbind(do.call(rbind, parts), corners[1L, ])
  })
  source_url <- c(
    mf$GridMetadataURL[1L],
    paste0(sub("\\.nc\\?.*$", "", weather$SourceURL), ".ascii?lat,lon")
  )
  geog <- sf::st_sfc(lapply(rings, function(r) sf::st_polygon(list(unname(r)))), crs = 4326)
  polys <- sf::st_sf(Product = names(boxes), geometry = sf::st_transform(geog, 3005))
  station <- sf::st_transform(sf::st_sfc(sf::st_point(xy_station), crs = 4326), 3005)
  contains <- as.logical(sf::st_within(station, polys, sparse = FALSE)[1L, ])
  station_to_edge <- as.numeric(sf::st_distance(station, sf::st_boundary(sf::st_geometry(polys))))
  stopifnot(all(contains), all(station_to_edge > 0), all(sf::st_is_valid(polys)))
  corner_tag <- rep("", 65L)
  corner_tag[c(1, 17, 33, 49, 65)] <- c("SW", "SE", "NE", "NW", "SW")
  audit <- lapply(1:2, function(k) {
    lonlat <- rings[[k]]
    xy <- sf::st_coordinates(polys[k, ])[, 1:2, drop = FALSE]
    bb <- boxes[[k]]
    data.frame(
      Product = names(boxes)[k],
      Vertex = seq_len(nrow(lonlat)),
      Corner = corner_tag,
      Longitude = lonlat[, 1],
      Latitude = lonlat[, 2],
      EastingEPSG3005_m = xy[, 1],
      NorthingEPSG3005_m = xy[, 2],
      West = bb[1],
      East = bb[2],
      South = bb[3],
      North = bb[4],
      CentreLongitude = mean(bb[1:2]),
      CentreLatitude = mean(bb[3:4]),
      StationID = weather$Station,
      StationLongitude = xy_station[1],
      StationLatitude = xy_station[2],
      StationInside = contains[k],
      StationToNearestEdge_m = station_to_edge[k],
      Boundary = "Halfway between grid longitude and latitude centres",
      GridMetadataURL = source_url[k]
    )
  })
  utils::write.csv(
    do.call(rbind, audit),
    file.path(table_dir, "Climate_cell_footprint_vertices.csv"),
    row.names = FALSE
  )
  polys
}

plot_study_area <- function(
  input_root,
  data_dir = NULL,
  out_pdf,
  table_dir = file.path(dirname(out_pdf), "Map_data"),
  fetch_map = NULL,
  fetch_network = NULL
) {
  for (pkg in c("sf", "png", "jsonlite")) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      stop("Install the R package ", pkg, " to produce the study map.")
    }
  }
  dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(dirname(out_pdf), recursive = TRUE, showWarnings = FALSE)
  archive <- file.path(input_root, "Goat_CMIP6_Inputs")
  meta <- unique(utils::read.csv(file.path(archive, "matched_runs.csv"))[
    c(
      "ClimateStationLongitude",
      "ClimateStationLatitude",
      "ClimateGridLongitude",
      "ClimateGridLatitude",
      "FlowReach"
    )
  ])
  stopifnot(nrow(meta) == 1L, meta$FlowReach == 5025197)
  cache <- file.path(input_root, "Hydrofabric")
  dir.create(cache, recursive = TRUE, showWarnings = FALSE)
  zipfile <- file.path(cache, "CLRH_08NH004.zip")
  source_url <- "https://hydrology.uwaterloo.ca/CLRH/data/08NH004.zip"
  layers <- c("CanHydroFabric_Watersheds", "finalcat_info_v1-1", "finalcat_info_riv_v1-1", "poi_v1-1")
  members <- as.vector(outer(layers, c(".dbf", ".shp", ".shx", ".prj"), paste0))
  valid_zip <- function(p) {
    file.exists(p) &&
      isTRUE(tryCatch(all(members %in% utils::unzip(p, list = TRUE)$Name), error = function(e) FALSE))
  }
  if (!valid_zip(zipfile)) {
    if (is.null(fetch_network)) {
      stop("Missing ", zipfile, ". Run Rscript get_data.R first.")
    }
    fetch_network(source_url, zipfile, valid_zip)
  }
  unpack <- tempfile("goat-shp-")
  dir.create(unpack)
  on.exit(unlink(unpack, recursive = TRUE), add = TRUE)
  utils::unzip(zipfile, files = members, exdir = unpack)
  read_layer <- function(n) {
    sf::st_transform(sf::st_read(file.path(unpack, paste0(n, ".shp")), quiet = TRUE), 3005)
  }
  basin <- read_layer(layers[1L])
  units <- read_layer(layers[2L])
  reaches <- read_layer(layers[3L])
  poi <- read_layer(layers[4L])
  g <- which(poi$Obs_NM == "08NH004")
  a <- which(poi$Obs_NM == "08NH084")
  stopifnot(
    length(g) == 1L,
    length(a) == 1L,
    poi$SubId[g] == meta$FlowReach,
    !anyDuplicated(units$SubId)
  )
  downstream <- setNames(units$DowSubId, units$SubId)
  steps <- function(id) {
    visited <- numeric()
    while (id != meta$FlowReach) {
      if (!as.character(id) %in% names(downstream) || id %in% visited) {
        stop("Disconnected upstream reach.")
      }
      visited <- c(visited, id)
      id <- unname(downstream[as.character(id)])
    }
    length(visited)
  }
  depth <- vapply(units$SubId, steps, integer(1))
  utils::write.csv(
    data.frame(
      SubId = units$SubId,
      Downstream = units$DowSubId,
      LinksToOutlet = depth,
      LocalArea_km2 = units$BasArea / 1e6
    ),
    file.path(table_dir, "CLRH_upstream_paths.csv"),
    row.names = FALSE
  )
  weather_cell_file <- file.path(data_dir, "Ellipsoids", "PNWNAmet_precipitation_source.csv")
  if (length(weather_cell_file) != 1L || !file.exists(weather_cell_file)) {
    stop("Build the PNWNAmet precipitation download and source table before drawing the map.")
  }
  weather_cell <- utils::read.csv(weather_cell_file)
  stopifnot(
    nrow(weather_cell) == 1L,
    weather_cell$Product == "PCIC PNWNAmet",
    weather_cell$Station == 1142160,
    is.finite(weather_cell$GridLongitude),
    is.finite(weather_cell$GridLatitude),
    abs(weather_cell$StationLongitude - meta$ClimateStationLongitude) < 1e-7,
    abs(weather_cell$StationLatitude - meta$ClimateStationLatitude) < 1e-7
  )
  cells <- map_climate_cells(input_root, meta, weather_cell, table_dir)
  stations <- sf::st_as_sf(
    data.frame(
      x = c(meta$ClimateStationLongitude, meta$ClimateGridLongitude, weather_cell$GridLongitude),
      y = c(meta$ClimateStationLatitude, meta$ClimateGridLatitude, weather_cell$GridLatitude)
    ),
    coords = c("x", "y"),
    crs = 4326
  )
  coord <- rbind(
    sf::st_coordinates(poi[c(g, a), ])[, 1:2],
    sf::st_coordinates(sf::st_transform(stations, 3005))[, 1:2]
  )
  obs <- utils::read.csv(file.path(input_root, "Fresh_Observations", "daily_08NH004.csv"))
  weather <- utils::read.csv(file.path(archive, "Flow", "streamflow_reference.csv.gz"))
  w <- weather[weather$Model == "PNWNAmet" & weather$Scenario == "historical", c("Date", "Flow")]
  stopifnot(nrow(w) > 0, !anyDuplicated(w$Date), !anyDuplicated(obs$Date))
  names(w)[2L] <- "VIC"
  z <- merge(obs[c("Date", "Flow")], w, by = "Date")
  z <- z[z$Date >= "1950-01-01" & z$Date <= "1994-12-31" & is.finite(z$Flow) & is.finite(z$VIC), ]
  stopifnot(nrow(z) > 2000L, all(z$Flow >= 0), all(z$VIC >= 0))
  m <- monthly_hydrograph(z)
  paired_years <- sort(unique(as.integer(substr(z$Date, 1, 4))))
  year_runs <- split(paired_years, cumsum(c(TRUE, diff(paired_years) > 1L)))
  paired_ranges <- paste(
    vapply(
      year_runs,
      function(y) {
        if (length(y) == 1L) as.character(y) else paste0(y[1], "–", tail(y, 1L))
      },
      ""
    ),
    collapse = ", "
  )
  utils::write.csv(m, file.path(table_dir, "Monthly_hydrograph_and_CIs.csv"), row.names = FALSE)
  utils::write.csv(
    data.frame(
      Source = source_url,
      MD5 = unname(tools::md5sum(zipfile)),
      Goat = poi$Obs_NM[g],
      Arrow = poi$Obs_NM[a],
      Reach = poi$SubId[g],
      Catchments = nrow(units),
      Area_km2 = sum(units$BasArea) / 1e6,
      MatchedDays = nrow(z),
      First = min(z$Date),
      Last = max(z$Date),
      Block = "calendar year, common paired daily data",
      BandMethod = "Pointwise 95% bootstrap percentile intervals for monthly means",
      BootstrapDraws = GOAT_RESAMPLES,
      MeanMethod = "Arithmetic mean monthly discharge",
      CalendarYearBlocks = length(paired_years),
      PairedYearRanges = paired_ranges
    ),
    file.path(table_dir, "Map_sources_and_hydrograph_method.csv"),
    row.names = FALSE
  )

  ink <- "#202020"
  weather_col <- "#32678A"
  measured_col <- "#262626"
  if (capabilities("cairo")) {
    grDevices::cairo_pdf(out_pdf, width = 12.7, height = 8.35)
  } else {
    grDevices::pdf(out_pdf, width = 12.7, height = 8.35, useDingbats = FALSE)
  }
  on.exit(grDevices::dev.off(), add = TRUE)
  graphics::layout(
    matrix(c(2, 1, 2, 3), 2, 2, byrow = TRUE),
    widths = c(1.08, 1),
    heights = c(1.06, .94)
  )
  graphics::par(
    oma = c(3.0, .4, 4.0, .5),
    mar = c(1.5, .8, 2.0, .8),
    family = "sans",
    fg = ink,
    col.lab = ink,
    col.axis = ink,
    xaxs = "i",
    yaxs = "i"
  )
  # Shared map symbols: draw these at the real station/grid coordinates and
  # repeat the same symbols in the external map legend, not over the imagery.
  sh <- c(23, 24, 21, 22, 25)
  cols <- c("#FFAA37", "#EB9DDC", "#FF6869", "#38D6D6", "#F9F487")
  edge_col <- c("#53EEEE", "#FFF180")
  # Compute both image extents on the same graphics device.
  map_font <- paper_font()
  # On a variable photographic background, a white halo makes labels, rivers
  # and the scale readable without changing the underlying RGB.
  contrast_text <- function(x, y, s, cex = .8, adj = .5, font = 1L) {
    hx <- graphics::xinch(.011)
    hy <- graphics::yinch(.011)
    for (th in seq(0, 2 * pi, length.out = 9L)[-9L]) {
      graphics::text(
        x + hx * cos(th),
        y + hy * sin(th),
        s,
        cex = cex,
        adj = adj,
        col = "black",
        font = font,
        family = map_font
      )
    }
    graphics::text(x, y, s, cex = cex, adj = adj, col = "white", font = font, family = map_font)
  }
  line_pair <- function(x0, y0, x1, y1, width) {
    graphics::segments(x0, y0, x1, y1, lwd = width + 1.8, col = "#18282B")
    graphics::segments(x0, y0, x1, y1, lwd = width, col = "white")
  }
  img_meta <- list()
  geo_panel <- function(xs, ys, inset, box_extent = NULL) {
    graphics::plot.new()
    graphics::plot.window(xs, ys, asp = 1)
    bounds <- graphics::par("usr")
    tag <- if (inset) "inset" else "watershed"
    im <- satellite_basemap(bounds, if (inset) 1100L else 1300L, tag, cache, fetch_map)
    e <- im$extent
    graphics::rasterImage(im$raster, e[1], e[3], e[2], e[4], interpolate = TRUE)
    if (inset) {
      # Satellite texture remains visible inside both cells. A dark underlay
      # preserves the coloured boundary strokes over snow, forests and fields.
      for (k in 1:2) {
        foot <- sf::st_geometry(cells[k, ])
        plot(foot, add = TRUE, col = grDevices::adjustcolor(edge_col[k], alpha.f = .15), border = NA)
      }
      # Their eastern meridians nearly coincide. Draw the halos first so
      # the solid cyan edge is visible in the gaps in the yellow dashes.
      plot(sf::st_geometry(cells), add = TRUE, col = NA, border = "#253738", lwd = 2.8, lty = 1)
      for (k in 1:2) {
        foot <- sf::st_geometry(cells[k, ])
        plot(
          foot,
          add = TRUE,
          col = NA,
          border = edge_col[k],
          lwd = if (k == 1L) 1.9 else 1.65,
          lty = if (k == 1L) 1 else "64"
        )
      }
    }
    ii <- if (inset) seq_len(nrow(reaches)) else which(reaches$Strahler >= 2)
    sr <- reaches$Strahler[ii]
    plot(sf::st_geometry(reaches[ii, ]), add = TRUE, col = "#4BBBE6", lwd = .30 + .20 * sr)
    plot(sf::st_geometry(basin), add = TRUE, col = NA, border = "#384249", lwd = 2.35)
    plot(sf::st_geometry(basin), add = TRUE, col = NA, border = "white", lwd = 1.12)
    if (!is.null(box_extent)) {
      graphics::rect(
        box_extent[1],
        box_extent[3],
        box_extent[2],
        box_extent[4],
        border = "#24292B",
        lwd = 1.8
      )
      graphics::rect(
        box_extent[1],
        box_extent[3],
        box_extent[2],
        box_extent[4],
        border = "#FFF2BA",
        lty = 2,
        lwd = 1.15
      )
    }
    for (i in seq_len(nrow(coord))) {
      graphics::points(
        coord[i, 1],
        coord[i, 2],
        pch = sh[i],
        bg = cols[i],
        col = "#18262A",
        cex = if (inset) 1.38 else .98,
        lwd = .9
      )
    }
    wd <- diff(bounds[1:2])
    ht <- diff(bounds[3:4])

    dist <- if (inset) 2000 else 10000
    lx <- bounds[1] + wd * .055
    ly <- bounds[3] + ht * (if (inset) .073 else .047)
    line_pair(lx, ly, lx + dist, ly, 1.9)
    contrast_text(lx + dist / 2, ly + .033 * ht, paste(dist / 1000, "km"), cex = .72)
    nx <- bounds[2] - .055 * wd
    by <- bounds[4] - .16 * ht
    ty <- bounds[4] - .072 * ht
    graphics::arrows(nx, by, nx, ty, length = .072, col = "black", lwd = 2.7)
    graphics::arrows(nx, by, nx, ty, length = .072, col = "white", lwd = 1.15)
    contrast_text(nx, bounds[4] - .045 * ht, "N", font = 2L, cex = .77)
    graphics::box(col = "#A5B3B2", lwd = .7)
    title <- if (inset) "(b)  Gauges and climate grids" else "(a)  Goat River watershed"
    graphics::title(title, adj = 0, col.main = ink, cex.main = 1.10, line = .60, family = map_font)
    img_meta[[tag]] <<- data.frame(
      Panel = tag,
      Source = im$source,
      ExportRequest = im$request,
      Retrieved = im$retrieved,
      EPSG = im$epsg,
      Xmin = e[1],
      Xmax = e[2],
      Ymin = e[3],
      Ymax = e[4],
      PixelWidth = im$width,
      PixelHeight = im$height,
      MD5 = im$md5
    )
    bounds
  }
  bb <- sf::st_bbox(cells)
  zoom <- geo_panel(
    range(c(bb[c("xmin", "xmax")], coord[, 1])) + c(-1900, 2000),
    range(c(bb[c("ymin", "ymax")], coord[, 2])) + c(-1350, 1700),
    TRUE
  )
  stopifnot(bb["xmin"] > zoom[1], bb["xmax"] < zoom[2], bb["ymin"] > zoom[3], bb["ymax"] < zoom[4])
  b <- sf::st_bbox(basin)
  geo_panel(
    range(c(b[c("xmin", "xmax")], coord[, 1], zoom[1:2])) + c(-2300, 1800),
    range(c(b[c("ymin", "ymax")], coord[, 2], zoom[3:4])) + c(-1100, 1400),
    FALSE,
    zoom
  )
  graphics::par(mar = c(3.05, 4.4, 2.0, .80), mgp = c(2.5, .63, 0), tcl = -.26, family = map_font)
  ycap <- max(20, ceiling(max(m$MeasuredHi, m$WeatherHi, na.rm = TRUE) / 20) * 20)
  graphics::plot(
    m$Month,
    m$Measured,
    type = "n",
    xlim = c(.8, 12.2),
    ylim = c(0, ycap),
    ylab = "Discharge (m³/s)",
    xlab = "",
    xaxt = "n",
    bty = "l",
    las = 1
  )
  graphics::abline(h = graphics::axTicks(2), lwd = .4, col = "#E6E6E6")
  # Show mean monthly discharge with pointwise 95% bootstrap percentile intervals.
  for (which in c("Measured", "Weather")) {
    fill <- if (which == "Weather") {
      grDevices::adjustcolor(weather_col, alpha.f = .17)
    } else {
      grDevices::adjustcolor("#66727B", alpha.f = .17)
    }
    graphics::polygon(
      c(m$Month, rev(m$Month)),
      c(m[[paste0(which, "Lo")]], rev(m[[paste0(which, "Hi")]])),
      border = NA,
      col = fill
    )
  }
  graphics::lines(m$Month, m$Measured, col = measured_col, lwd = 1.65)
  graphics::lines(m$Month, m$Weather, col = weather_col, lwd = 1.65, lty = 2)
  graphics::axis(1, 1:12, month.abb, cex.axis = .68, las = 1)
  # The monthly comparison uses raw VIC discharge.
  graphics::legend(
    "topright",
    c("Observed", "PNWNAmet-driven VIC", "95% bootstrap interval"),
    col = c(measured_col, weather_col, "#D0D4D8"),
    lty = c(1, 2, 0),
    lwd = c(1.8, 1.8, 1),
    pch = c(NA_integer_, NA_integer_, 15L),
    pt.cex = 1.5,
    text.col = ink,
    cex = .76,
    bty = "n",
    inset = c(.014, .012),
    seg.len = 1.8,
    x.intersp = .55,
    y.intersp = 1.02
  )
  graphics::title("(c)  Mean monthly discharge", adj = 0, cex.main = 1.06, col.main = ink, line = .48)
  # Use the existing outer bottom margin for the shared cartographic legend.
  # Device coordinates converted to the current user coordinates let the key
  # span both map panels without changing a single geographic plot extent.
  old_clip <- graphics::par(xpd = NA)
  X <- function(x) graphics::grconvertX(x, from = "ndc", to = "user")
  Y <- function(y) graphics::grconvertY(y, from = "ndc", to = "user")
  map_key <- function(x, y, label, kind, i = NA_integer_) {
    x0 <- X(x)
    x1 <- X(x + .036)
    xm <- X(x + .018)
    ym <- Y(y)
    if (kind == "point") {
      graphics::points(xm, ym, pch = sh[i], bg = cols[i], col = "#18262A", cex = 1.12, lwd = .8)
    } else if (kind == "boundary") {
      graphics::segments(x0, ym, x1, ym, col = "#384249", lwd = 2.35)
      graphics::segments(x0, ym, x1, ym, col = "white", lwd = 1.12)
    } else if (kind == "stream") {
      graphics::segments(x0, ym, x1, ym, col = "#4BBBE6", lwd = 1.35)
    } else if (kind == "cell") {
      # Dark backing matches the contrast of the footprints on satellite RGB.
      graphics::rect(x0, Y(y - .009), x1, Y(y + .009), col = "#354347", border = NA)
      graphics::rect(
        x0,
        Y(y - .009),
        x1,
        Y(y + .009),
        col = grDevices::adjustcolor(edge_col[i], alpha.f = .15),
        border = edge_col[i],
        lwd = if (i == 1L) 1.9 else 1.65,
        lty = if (i == 1L) 1 else "64"
      )
      graphics::points(xm, ym, pch = sh[3L + i], bg = cols[3L + i], col = "#18262A", cex = .8, lwd = .7)
    } else if (kind == "inset") {
      graphics::rect(x0, Y(y - .009), x1, Y(y + .009), col = "#354347", border = "#24292B", lwd = 1.8)
      graphics::rect(x0, Y(y - .009), x1, Y(y + .009), col = NA, border = "#FFF2BA", lty = 2, lwd = 1.15)
    }
    graphics::text(X(x + .044), ym, label, adj = c(0, .5), cex = .85, col = ink, family = map_font)
  }
  map_key(.025, .051, "Goat gauge / VIC outlet (08NH004)", "point", 1L)
  map_key(.275, .051, "Arrow Creek gauge (08NH084)", "point", 2L)
  map_key(.525, .051, "Creston climate station (1142160)", "point", 3L)
  map_key(.775, .051, "Watershed boundary", "boundary")
  map_key(.025, .022, "CanDCS-M6 cell and centre", "cell", 1L)
  map_key(.275, .022, "PNWNAmet cell and centre", "cell", 2L)
  map_key(.525, .022, "Stream network", "stream")
  map_key(.775, .022, "Inset extent", "inset")
  graphics::par(old_clip)
  # Keep the full source attribution with the figure in a separate caption file.
  writeLines(
    "Esri World Imagery © Esri, Vantor, Earthstar Geographics and the GIS User Community. Boundary and streams: Canadian Lake–River Hydrofabric v1.1.",
    file.path(dirname(out_pdf), "01_Watershed_and_hydrograph_attribution.txt"),
    useBytes = TRUE
  )
  utils::write.csv(
    do.call(rbind, img_meta),
    file.path(table_dir, "Map_satellite_imagery_sources.csv"),
    row.names = FALSE
  )
  invisible(out_pdf)
}

# Observed and modelled time series ----

rolling_traces <- function(year, value, series, model, scenario, segment, summarize = window_moments) {
  stopifnot(length(year) == length(value), !anyDuplicated(year))
  keep <- which(is.finite(value))
  keep <- keep[order(year[keep])]
  yrs <- year[keep]
  vals <- value[keep]
  if (length(yrs) < window_length()) {
    stop("Insufficient complete seasons for ", series, ".")
  }
  endpoints <- seq.int(window_length(), length(yrs))
  rows <- lapply(endpoints, function(i) {
    ix <- seq.int(i - (window_length() - 1L), i)
    ans <- summarize(vals[ix])
    cbind(
      data.frame(
        Series = series,
        Model = model,
        Scenario = scenario,
        Segment = segment,
        StartYear = yrs[ix[1L]],
        EndYear = yrs[i],
        N = length(ix),
        Years = paste(yrs[ix], collapse = " ")
      ),
      as.data.frame(as.list(ans), check.names = FALSE)
    )
  })
  do.call(rbind, rows)
}

trace_inputs <- function(data_dir) {
  rd <- function(f) {
    utils::read.csv(file.path(data_dir, f), stringsAsFactors = FALSE, check.names = FALSE)
  }
  w <- rd("Future/QDM_L1_windows.csv")
  source_annual <- rd("Future/Future_annual_source_values.csv")
  expected <- table(source_annual$Series) - window_length() + 1L
  actual <- table(w$Series)
  stopifnot(
    !anyDuplicated(w[c("Series", "EndYear")]),
    all(w$N == window_length()),
    all(w$EndYear - w$StartYear == window_length() - 1L),
    setequal(w$Model, names(model_colours())),
    all(expected > 0L),
    setequal(names(expected), names(actual)),
    all(as.integer(actual[names(expected)]) == as.integer(expected)),
    nrow(w) == sum(expected),
    all(c("ssp245", "ssp585") %in% w$Scenario)
  )
  w$Segment <- "Continuous model years"
  w$Years <- vapply(
    w$StartYear,
    function(y) paste(seq.int(y, y + (window_length() - 1L)), collapse = " "),
    character(1)
  )
  keep <- c("Series", "Model", "Scenario", "Segment", "StartYear", "EndYear", "N", "Years", "L1")
  w <- w[keep]
  flow <- rd("Observed/Annual_observed_and_weather_driven_minima.csv")
  obs <- rolling_traces(
    flow$Year,
    flow$Goat,
    "Measured Goat",
    "WSC 08NH004",
    "observed",
    "Complete measured seasons"
  )
  paired <- flow[is.finite(flow$VIC) & is.finite(flow$Goat), ]
  paired <- paired[order(paired$Year), ]
  train <- paired[seq_len(nrow(paired) %/% 2L), ]
  stopifnot(nrow(train) >= 5L, all(train$VIC > 0), all(train$Goat > 0))
  correct_mean <- function(x) c(L1 = mean(qdm_values(x, train$Goat, train$VIC)))
  weather <- rolling_traces(
    flow$Year,
    flow$VIC,
    "PNWNAmet VIC",
    "PNWNAmet",
    "weather",
    "Continuous PNWNAmet years",
    correct_mean
  )

  s <- rd("SourceAnalysis/Rolling/Direct_climate_seasonal_values.csv.gz")
  station <- s[
    s$Predictor == "P_08_09" & s$Series == "Creston" & is.finite(s$Value) & s$CommonComplete,
    c("Year", "Value")
  ]
  all_obs <- station[order(station$Year), ]
  first_model_year <- min(w$StartYear)
  station <- all_obs[all_obs$Year >= first_model_year, ]
  stopifnot(!anyDuplicated(station$Year), nrow(station) >= window_length())
  pc <- rolling_traces(
    all_obs$Year,
    all_obs$Value,
    "Measured Creston",
    "ECCC 1142160",
    "observed",
    "Complete measured seasons"
  )
  end <- max(station$Year)
  model <- rd("Future/Future_annual_source_values.csv")
  ids <- unique(model$Series)
  check_model_roster(model)
  stopifnot(
    length(ids) == 2L * length(retained_models()),
    setequal(ids, w$Series),
    !anyDuplicated(model[c("Series", "Year")])
  )
  parts <- lapply(ids, function(id) {
    z <- model[model$Series == id, ]
    z <- z[order(z$Year), ]
    stopifnot(all(diff(z$Year) == 1L), all(is.finite(z$AugSep_mm)))
    common <- z[match(station$Year, z$Year), ]
    stopifnot(identical(common$Year, station$Year))
    fit <- rolling_traces(
      common$Year,
      common$AugSep_mm,
      id,
      z$Model[1],
      z$Scenario[1],
      "Exact Creston years"
    )
    future <- rolling_traces(
      z$Year,
      z$AugSep_mm,
      id,
      z$Model[1],
      z$Scenario[1],
      "Continuous model years"
    )
    # The two definitions can have different sets of seasons immediately after
    # the station record ends. Plot them as two separate segments in every panel.
    rbind(fit, future[future$EndYear > end, ])
  })
  pweather <- NULL
  pnw_file <- file.path(data_dir, "Ellipsoids", "PNWNAmet_AugSep.csv")
  if (file.exists(pnw_file)) {
    pnw <- utils::read.csv(pnw_file)
    stopifnot(all(c("Year", "Value") %in% names(pnw)), !anyDuplicated(pnw$Year))
    available <- all_obs$Year[is.finite(all_obs$Value)]
    # Retain the actual station season set over the comparison period, including
    # every available pre-GCM weather year covered by the station.
    use <- c(available[available < min(station$Year)], station$Year)
    pnw <- pnw[pnw$Year %in% use, ]
    pweather <- rolling_traces(
      pnw$Year,
      pnw$Value,
      "PNWNAmet precipitation",
      "PNWNAmet",
      "weather",
      "Exact Creston years"
    )
  }
  flow_out <- rbind(obs[keep], weather[keep], w)
  px <- do.call(rbind, c(list(pc, pweather), parts))
  stopifnot(!anyDuplicated(px[c("Series", "EndYear")]), all(px$N == window_length()))
  list(flow = flow_out, precipitation = lm_ratio_audit(px))
}

trace_labels <- function(vals, yrange) {
  direction <- order(vals)
  spread <- diff(yrange)
  y <- vals[direction]
  sep <- spread * .056
  floor_y <- yrange[1L] + .031 * spread
  ceiling_y <- yrange[2L] - .035 * spread
  # Isotonic fit is the least-squares spacing of the endpoint labels.
  step <- (seq_along(y) - 1L) * sep
  centres <- stats::isoreg(seq_along(y), y - step)$yf
  y <- pmax(floor_y, pmin(ceiling_y - max(step), centres)) + step
  y[order(direction)]
}

precip_trace_page <- function(d, path) {
  topics <- RATIO_NAMES
  ink <- "#292929"
  obscol <- "#1B1B1B"
  wc <- "#6A6A6A"
  muted <- "#565656"
  labs <- c(LCV = "L-CV", Lskewness = "L-skewness", Lkurtosis = "L-kurtosis")
  title <- "August–September precipitation at Creston"
  height <- 9.95
  paper_pdf(path, width = 13.7, height = height, onefile = TRUE)
  on.exit(grDevices::dev.off())
  # The two SSP columns share a heading, a key and the same limits for each row.
  # Numbered terminal labels sit beyond the final window.
  panels <- seq_len(2L * length(topics)) + 1L
  key_panel <- tail(panels, 1L) + 1L
  graphics::layout(
    matrix(c(1L, 1L, panels, key_panel, key_panel), ncol = 2, byrow = TRUE),
    heights = c(.58, rep(2.12, length(topics) - 1L), 2.12, 1.20)
  )
  graphics::par(oma = c(.34, .38, .20, .34), family = paper_font(), las = 1, cex = 1)
  frame <- function() {
    graphics::par(mar = c(0, 0, 0, 0))
    graphics::plot.new()
    graphics::plot.window(xlim = c(0, 1), ylim = c(0, 1), xaxs = "i", yaxs = "i")
  }
  put <- function(x, y, label, ...) graphics::text(x, y, label, adj = c(0, .5), ...)
  frame()
  put(.019, .55, title, col = ink, cex = 1.10)
  ssps <- c("ssp245", "ssp585")
  for (i in seq_along(topics)) {
    key <- topics[i]
    finite <- d[is.finite(d[[key]]), ]
    vals <- finite[[key]]
    yr <- range(vals)
    yr <- yr + c(-.11, .13) * diff(yr)
    ab <- range(d$EndYear)
    x0 <- floor(ab[1L] / 5) * 5
    for (s in seq_along(ssps)) {
      bottom <- i == length(topics)
      graphics::par(
        mar = c(if (bottom) 2.7 else 1.12, 3.93, if (i == 1) 2.05 else 1.48, 1.40),
        mgp = c(1.85, .40, 0),
        tcl = -.19,
        col.axis = muted,
        cex.axis = .73
      )
      graphics::plot(
        NA,
        xlim = c(x0, ab[2L] + 8),
        ylim = yr,
        xaxs = "i",
        yaxs = "i",
        axes = FALSE,
        xlab = "",
        ylab = ""
      )
      yat <- pretty(yr, n = 4)
      yat <- yat[yat >= yr[1L] & yat <= yr[2L]]
      graphics::axis(2, at = yat, col = "black", col.ticks = "black", line = .1)
      ticks <- c(if (x0 <= 1952) 1951 else 1961, 1980, 2000, 2020, 2040, 2060, 2080, 2100)
      if (bottom) {
        graphics::axis(
          1,
          at = ticks,
          labels = ticks,
          col = "#9C9C9C",
          col.ticks = "#9C9C9C",
          cex.axis = .78
        )
        invisible(NULL)
      }
      block <- d[d$Scenario == ssps[s], ]
      modelnames <- names(model_colours())
      labels <- seq_along(modelnames)
      endvals <- rep(NA_real_, length(labels))
      for (j in seq_along(modelnames)) {
        z <- block[block$Model == modelnames[j], ]
        z <- z[order(z$EndYear), ]
        for (seg in unique(z$Segment)) {
          p <- z[z$Segment == seg, ]
          graphics::lines(
            p$EndYear,
            p[[key]],
            col = model_colours()[j],
            lwd = .85,
            lty = paper_model_lty[j]
          )
        }
        if (nrow(z) && tail(z$EndYear, 1L) == ab[2L]) endvals[j] <- tail(z[[key]], 1L)
      }
      end_ok <- which(is.finite(endvals))
      if (length(end_ok)) {
        ylab <- trace_labels(endvals[end_ok], yr)
        graphics::points(
          rep(ab[2L], length(end_ok)),
          endvals[end_ok],
          pch = 16,
          cex = .36,
          col = model_colours()[end_ok]
        )
        graphics::segments(
          ab[2L] + .62,
          endvals[end_ok],
          ab[2L] + 2.95,
          ylab,
          col = "#ADADAD",
          lwd = .55,
          lty = "22"
        )
        graphics::text(
          ab[2L] + 3.55,
          ylab,
          labels[end_ok],
          adj = c(0, .5),
          cex = .68,
          font = 2,
          col = model_colours()[end_ok]
        )
      }
      weather <- d[d$Scenario == "weather", ]
      if (nrow(weather)) {
        graphics::lines(weather$EndYear, weather[[key]], col = "white", lwd = 3.05)
        graphics::lines(weather$EndYear, weather[[key]], col = wc, lwd = 1.95, lty = "42")
        graphics::points(
          tail(weather$EndYear, 1L),
          tail(weather[[key]], 1L),
          pch = 17,
          cex = .72,
          col = wc
        )
      }
      observed <- finite[finite$Scenario == "observed", ]
      graphics::lines(observed$EndYear, observed[[key]], col = obscol, lwd = 2.9)
      graphics::points(
        tail(observed$EndYear, 1L),
        tail(observed[[key]], 1L),
        pch = 16,
        cex = .72,
        col = obscol
      )
      if (i == 1L) {
        graphics::mtext(
          c("SSP2-4.5", "SSP5-8.5")[s],
          side = 3,
          line = 1.15,
          adj = 0,
          cex = 1.1,
          col = ink,
          font = 2
        )
      }
      panel_letter <- letters[(i - 1L) * 2L + s]
      graphics::mtext(
        paste0("(", panel_letter, ")    ", labs[key]),
        side = 3,
        line = .13,
        adj = 0,
        font = 2,
        col = ink,
        cex = .89
      )
    }
  }
  frame()
  graphics::segments(.020, .94, .98, .94, col = "#DEDEDE", lwd = .8)
  key_line <- function(x, y, col, lty, label, symbol, lwd, fill = NA) {
    graphics::segments(x, y, x + .030, y, lwd = lwd, col = col, lty = lty)
    graphics::points(x + .030, y, pch = symbol, cex = .82, col = col, bg = fill)
    put(x + .041, y, label, cex = .79, col = ink, font = 2)
  }
  obs <- d[d$Scenario == "observed", ]
  w <- d[d$Scenario == "weather", ]
  key_line(
    .020,
    .765,
    obscol,
    1,
    sprintf("Measured Creston precipitation  (%d–%d)", min(obs$EndYear), max(obs$EndYear)),
    16,
    2.9
  )
  if (nrow(w)) {
    key_line(
      .47,
      .765,
      wc,
      "42",
      sprintf("PNWNAmet gridded precipitation  (%d–%d)", min(w$EndYear), max(w$EndYear)),
      17,
      1.95
    )
  }
  # Each terminal number is also printed alongside its model name in the key.
  for (j in seq_along(model_colours())) {
    x <- .022 + ((j - 1L) %% 5L) * .193
    y <- if (j <= 5L) .563 else .375
    col <- model_colours()[j]
    graphics::segments(x, y, x + .019, y, col = col, lwd = 1.05, lty = paper_model_lty[j])
    put(x + .024, y, paste0(j, "  ", names(model_colours())[j]), col = ink, cex = .78)
  }
  invisible(path)
}

trace_tables <- function(data_dir, precip_pdf, input_root = NULL) {
  x <- trace_inputs(data_dir)
  arrow_extension(data_dir, input_root)
  utils::write.csv(
    x$flow,
    file.path(data_dir, "Goat_flow_calibration_window_traces.csv"),
    row.names = FALSE,
    na = ""
  )
  utils::write.csv(
    x$precipitation,
    file.path(data_dir, "Creston_precipitation_calibration_window_traces.csv"),
    row.names = FALSE,
    na = ""
  )
  precip_trace_page(x$precipitation, precip_pdf)
  invisible(precip_pdf)
}

arrow_extension <- function(data_dir, input_root) {
  target <- file.path(data_dir, "Observed")
  history <- utils::read.csv(file.path(target, "Annual_observed_and_weather_driven_minima.csv"))
  last_goat <- 1994L
  station <- function(id) {
    path <- file.path(input_root, "Fresh_Observations", paste0("daily_", id, ".csv"))
    daily <- utils::read.csv(path, stringsAsFactors = FALSE)
    stopifnot(all(c("Date", "Flow", "Source", "Status") %in% names(daily)), !anyDuplicated(daily$Date))
    all_sept <- daily[substr(daily$Date, 6, 7) == "09", ]
    approved <- all_sept$Status %in%
      "Approved" &
      all_sept$Source %in% "Historical" &
      is.finite(all_sept$Flow)
    years <- as.integer(substr(all_sept$Date, 1, 4))
    list(
      minima = september_minima(all_sept[approved, ]),
      n_approved = table(years[approved]),
      n_provisional = table(years[all_sept$Status %in% "Provisional" & is.finite(all_sept$Flow)]),
      range = range(years)
    )
  }
  goat <- station("08NH004")
  arrow <- station("08NH084")
  years <- seq.int(min(goat$range, arrow$range), max(goat$range, arrow$range))
  get_year <- function(x) as.numeric(x[as.character(years)])
  count_year <- function(x) {
    n <- get_year(x)
    n[is.na(n)] <- 0L
    as.integer(n)
  }
  a <- data.frame(
    Year = years,
    Goat = get_year(goat$minima),
    Arrow = get_year(arrow$minima),
    GoatApprovedDays = count_year(goat$n_approved),
    ArrowApprovedDays = count_year(arrow$n_approved),
    ArrowProvisionalDays = count_year(arrow$n_provisional)
  )
  stopifnot(
    max(a$Year[is.finite(a$Goat)]) == last_goat,
    all(a$GoatApprovedDays[is.finite(a$Goat)] == 30L),
    all(a$ArrowApprovedDays[is.finite(a$Arrow)] == 30L)
  )
  # Check the station data against the daily records used for calibration.
  for (site in c("Goat", "Arrow")) {
    matched <- a[[site]][match(history$Year, a$Year)]
    stopifnot(isTRUE(all.equal(matched, history[[site]], tolerance = 1e-10)))
  }
  arrow_qdm_build_tables(a, history, target, last_goat)
}

# Ratios of uncorrected August–September precipitation totals at the grid cell.
# GaugeMatched compares precipitation and flow on identical observed seasons.
# StationMatched follows the station record. Continuous uses model calendar years.
# GaugeHistory retains the original Goat–Creston paired seasons before and
# during the climate archive. Only the measured Goat points use this set.
gcm_point_data <- function(data_dir) {
  read <- function(path) utils::read.csv(file.path(data_dir, path), stringsAsFactors = FALSE)
  climate <- read("Future/Future_annual_source_values.csv")
  runs <- read("Future/Matched_model_runs.csv")
  gauge <- read("Observed/Annual_observed_and_weather_driven_minima.csv")
  history <- read("Observed/Observed_calibration_window_rolling_ratios.csv")
  site <- read("SourceAnalysis/Rolling/Direct_climate_seasonal_values.csv.gz")
  met <- read("Ellipsoids/PNWNAmet_AugSep.csv")
  site <- site[site$Series == "Creston" & site$Predictor == "P_08_09" & site$CommonComplete, ]
  site <- site[is.finite(site$Value), ]
  gauge <- gauge[is.finite(gauge$Goat), ]
  stopifnot(
    !anyDuplicated(site$Year),
    !anyDuplicated(gauge$Year),
    !anyDuplicated(met$Year),
    all(is.finite(met$Value)),
    !anyDuplicated(climate[c("Series", "Year")]),
    !anyDuplicated(runs$Series),
    !anyDuplicated(runs[c("Model", "Scenario")]),
    setequal(runs$Scenario, c("ssp245", "ssp585")),
    setequal(unique(runs$Model), retained_models()),
    all(table(runs$Model) == 2L),
    setequal(climate$Series, runs$Series),
    all(runs$ClimateRealization == runs$FlowRealization),
    length(unique(runs$HistoricalThroughYear)) == 1L,
    all(runs$ScenarioFromYear == runs$HistoricalThroughYear + 1L)
  )
  last_historical <- unique(runs$HistoricalThroughYear)
  archives <- split(climate, climate$Series)
  model_years <- sort(archives[[1L]]$Year)
  stopifnot(
    all(diff(model_years) == 1L),
    all(vapply(archives, function(z) identical(sort(z$Year), model_years), logical(1)))
  )
  station_years <- sort(intersect(model_years, site$Year))
  gauge_years <- sort(intersect(station_years, gauge$Year))
  windows <- function(y) {
    if (length(y) < window_length()) {
      stop("Too few complete seasons to compare ratios.")
    }
    lapply(seq.int(window_length(), length(y)), function(i) y[(i - (window_length() - 1L)):i])
  }
  sets <- list(
    GaugeMatched = windows(gauge_years),
    StationMatched = windows(station_years),
    Continuous = windows(model_years)
  )
  archive_sets <- names(sets)
  sets$GaugeHistory <- lapply(strsplit(history$Years, " ", fixed = TRUE), as.integer)
  stopifnot(
    all(history$WindowN == window_length()),
    !anyDuplicated(history$EndYear),
    all(vapply(
      sets$GaugeHistory,
      function(y) {
        length(y) == window_length() && !is.unsorted(y, strictly = TRUE) && all(y %in% gauge$Year)
      },
      logical(1)
    ))
  )
  make <- function(source, model, series, scenario, realization, calendar, year, value, set) {
    selected <- sets[[set]]
    # PNWNAmet ends in 2012. Only include its points when every one of the
    # already selected years is present at the weather cell.
    if (source == "PNWNAmet") {
      selected <- Filter(function(y) all(y %in% year), selected)
      if (!length(selected)) return(NULL)
    }
    first <- vapply(selected, function(y) y[1L], integer(1))
    last <- vapply(selected, function(y) y[window_length()], integer(1))
    metrics <- t(vapply(
      selected,
      function(y) {
        x <- value[match(y, year)]
        window_moments(x)[c("L1", "LCV", "Lskewness", "Lkurtosis")]
      },
      c(L1 = 0, LCV = 0, Lskewness = 0, Lkurtosis = 0)
    ))
    phase <- if (source == "GCM") {
      ifelse(last <= last_historical, "Historical", ifelse(first > last_historical, "Scenario", "Mixed"))
    } else if (source == "PNWNAmet") {
      "Weather"
    } else {
      "Observed"
    }
    data.frame(
      WindowSet = set,
      Source = source,
      Series = series,
      Model = model,
      Scenario = scenario,
      Realization = realization,
      Calendar = calendar,
      StartYear = first,
      EndYear = last,
      N = window_length(),
      Years = vapply(selected, paste, collapse = " ", FUN.VALUE = character(1)),
      Phase = phase,
      L1Unit = if (source == "Goat") "m3/s" else "mm",
      metrics,
      check.names = FALSE
    )
  }
  station <- function(set) {
    make(
      "Creston",
      "ECCC 1142160",
      "Measured Creston",
      "observed",
      NA_character_,
      "gregorian",
      site$Year,
      site$Value,
      set
    )
  }
  weather <- function(set) {
    make(
      "PNWNAmet",
      "PNWNAmet",
      "PNWNAmet",
      "weather",
      NA_character_,
      "standard",
      met$Year,
      met$Value,
      set
    )
  }
  gauge_point <- make(
    "Goat",
    "WSC 08NH004",
    "Measured Goat",
    "observed",
    NA_character_,
    "gregorian",
    gauge$Year,
    gauge$Goat,
    "GaugeMatched"
  )
  records <- list(
    gauge_point,
    station("GaugeMatched"),
    weather("GaugeMatched"),
    station("StationMatched"),
    weather("StationMatched")
  )
  for (i in seq_len(nrow(runs))) {
    r <- runs[i, ]
    z <- archives[[r$Series]]
    stopifnot(
      all(z$Model == r$Model),
      all(z$Scenario == r$Scenario),
      all(z$Realization == r$ClimateRealization),
      all(is.finite(z$AugSep_mm)),
      all(z$AugSep_mm >= 0)
    )
    for (set in archive_sets) {
      records[[length(records) + 1L]] <- make(
        "GCM",
        r$Model,
        r$Series,
        r$Scenario,
        r$ClimateRealization,
        r$ClimateCalendar,
        z$Year,
        z$AugSep_mm,
        set
      )
    }
  }
  historic_goat <- make(
    "Goat",
    "WSC 08NH004",
    "Measured Goat",
    "observed",
    NA_character_,
    "gregorian",
    gauge$Year,
    gauge$Goat,
    "GaugeHistory"
  )
  ratio_names <- RATIO_NAMES
  stopifnot(
    identical(historic_goat$Years, history$Years),
    identical(historic_goat$StartYear, history$StartYear),
    identical(historic_goat$EndYear, history$EndYear),
    max(abs(as.matrix(historic_goat[ratio_names]) - as.matrix(history[paste0("Goat_", ratio_names)]))) <
      1e-10
  )
  records[[length(records) + 1L]] <- historic_goat
  out <- do.call(rbind, records)
  rownames(out) <- NULL
  stopifnot(
    !anyDuplicated(out[c("WindowSet", "Series", "EndYear")]),
    all(out$N == window_length()),
    all(out$EndYear - out$StartYear >= (window_length() - 1L))
  )
  lm_ratio_audit(out)
}

# Shared two-panel renderer for calibration-sized ratio diagrams.
# Year is the ending year. Each series must contain the same windows.
draw_rolling_comparison <- function(ratios, curves, kind = c("goat", "weather"), cell_label = NULL) {
  kind <- match.arg(kind)
  weather <- kind == "weather"
  series <- if (weather) c("Creston", "PNWNAmet") else c("Goat", "Creston")
  families <- c("GEV", "GNO", "GPA", "GLO", "PE3")
  if (
    !all(c("Year", "Series", "LCV", "Lskew", "Lkurt") %in% names(ratios)) ||
      !setequal(unique(ratios$Series), series) ||
      anyDuplicated(ratios[c("Year", "Series")]) ||
      !all(is.finite(as.matrix(ratios[c("Year", "LCV", "Lskew", "Lkurt")])))
  ) {
    stop("The two rolling series need one finite ratio triplet per shared ending year.")
  }
  split_series <- lapply(series, function(s) {
    d <- ratios[ratios$Series == s, , drop = FALSE]
    d[order(d$Year), , drop = FALSE]
  })
  a <- split_series[[1]]
  b <- split_series[[2]]
  if (
    nrow(a) < 2 ||
      !identical(a$Year, b$Year) ||
      ("Years" %in% names(ratios) && !identical(as.character(a$Years), as.character(b$Years))) ||
      ("StartYear" %in% names(ratios) && !identical(a$StartYear, b$StartYear))
  ) {
    stop("Each pair of points must use exactly the same window.")
  }
  if (
    !all(c("Family", "Lskew", "Lkurt") %in% names(curves)) ||
      !setequal(unique(curves$Family), families)
  ) {
    stop("Supply the five manuscript family curves.")
  }
  curve <- lapply(families, function(f) {
    z <- unique(curves[curves$Family == f, c("Lskew", "Lkurt")])
    z <- z[order(z$Lskew), ]
    if (nrow(z) < 3 || anyDuplicated(z$Lskew) || !all(is.finite(as.matrix(z)))) {
      stop("Expected a unique population L-kurtosis at each L-skewness for ", f)
    }
    z
  })
  # One colour scale based on actual calendar years, including gaps.
  years <- range(a$Year)
  palette <- paper_year_palette(237L)
  year_colour <- function(y) palette[1 + round((length(palette) - 1) * (y - years[1]) / diff(years))]
  ink <- "#2A2A2A"
  sub <- "#5B5B5B"
  faint <- "#E4E4E4"
  family_col <- unname(theory_surface_style$colours[families])
  gp <- grid::gpar
  tx <- function(x, y, txt, size = 10, col = ink, face = 1, just = "left", rot = 0) {
    grid::grid.text(
      txt,
      x = x,
      y = y,
      just = just,
      rot = rot,
      gp = gp(fontsize = size, col = col, fontface = face, fontfamily = paper_font())
    )
  }
  line <- function(x1, y1, x2, y2, col, width = 1, lty = 1) {
    grid::grid.lines(
      x = c(x1, x2),
      y = c(y1, y2),
      gp = gp(col = col, lwd = width, lty = lty, lineend = "butt")
    )
  }
  symbol <- function(x, y, s, yr, endpoint = FALSE) {
    if (s == "PNWNAmet") {
      # Larger open squares surround a coincident station diamond.
      grid::grid.points(
        x,
        y,
        default.units = "npc",
        pch = 22,
        size = grid::unit(ifelse(endpoint, 3.8, 3.25), "mm"),
        gp = gp(col = year_colour(yr), fill = NA, lwd = ifelse(endpoint, 1.85, 1.45))
      )
    } else {
      pch <- if (s == "Goat") {
        21
      } else if (weather) {
        23
      } else {
        24
      }
      grid::grid.points(
        x,
        y,
        default.units = "npc",
        pch = pch,
        size = grid::unit(ifelse(endpoint, 3.8, 3.05), "mm"),
        gp = gp(
          col = ifelse(endpoint, ink, if (weather) "#3B3B3B" else "#636363"),
          fill = year_colour(yr),
          lwd = ifelse(endpoint, 1.2, if (weather) .78 else .52)
        )
      )
    }
  }
  # Numeric axis limits are shared on x. The second y axis includes the full
  # visible horizontal extent of every family, including GPA at low skewness.
  pad <- function(x, frac = .075) {
    r <- range(x)
    span <- if (diff(r) > 0) diff(r) else max(abs(r[1]), .1)
    r + c(-1, 1) * span * frac
  }
  xl <- pad(ratios$Lskew, .08)
  shown <- lapply(curve, function(z) {
    if (min(z$Lskew) > xl[1] || max(z$Lskew) < xl[2]) {
      stop("Theory table does not span the data.")
    }
    x <- sort(unique(c(xl, z$Lskew[z$Lskew > xl[1] & z$Lskew < xl[2]])))
    data.frame(x = x, y = stats::approx(z$Lskew, z$Lkurt, xout = x)$y)
  })
  yl <- list(pad(ratios$LCV, .105), pad(c(ratios$Lkurt, unlist(lapply(shown, '[[', "y"))), .075))
  scale01 <- function(x, r) (x - r[1]) / diff(r)
  ticks <- function(lim, n) {
    v <- pretty(lim, n = n)
    v[v >= lim[1] - 1e-9 & v <= lim[2] + 1e-9]
  }
  tick_text <- function(x) formatC(ifelse(abs(x) < 1e-8, 0, x), format = "f", digits = 2)
  grid::grid.newpage()
  tx(
    .042,
    .953,
    if (weather) "Creston and PNWNAmet" else "Goat River and Creston Aug–Sep total precipitation",
    12,
    face = 2
  )
  line(.042, .873, .962, .873, faint, .8)
  bottom <- .302
  top <- .865
  left <- c(.092, .576)
  right <- c(.475, .959)
  panels <- c("(a)   L-CV and L-skewness", "(b)   L-kurtosis and L-skewness")
  fields <- c("LCV", "Lkurt")
  for (i in seq_len(2L)) {
    tx(left[i], .890, panels[i], 12.4, face = 2)
    xx <- function(v) left[i] + scale01(v, xl) * (right[i] - left[i])
    yy <- function(v) bottom + scale01(v, yl[[i]]) * (top - bottom)
    yt <- ticks(yl[[i]], 5L)
    for (v in yt) {
      line(left[i], yy(v), right[i], yy(v), faint, .62)
      line(left[i] - .003, yy(v), left[i], yy(v), sub, .7)
      tx(left[i] - .007, yy(v), tick_text(v), 8.7, sub, just = "right")
    }
    for (v in ticks(xl, 5L)) {
      line(xx(v), bottom, xx(v), bottom - .007, sub, .78)
      tx(xx(v), bottom - .026, tick_text(v), 8.7, sub, just = "centre")
    }
    line(left[i], bottom, right[i], bottom, "#919191", .85)
    line(left[i], bottom, left[i], top, "#919191", .85)
    tx((left[i] + right[i]) / 2, bottom - .072, "L-skewness", 10.6, just = "centre")
    tx(left[i] - .068, (bottom + top) / 2, c("L-CV", "L-kurtosis")[i], 10.6, just = "centre", rot = 90)
    if (i == 2L) {
      for (j in seq_along(shown)) {
        z <- shown[[j]]
        grid::grid.lines(
          xx(z$x),
          yy(z$y),
          gp = gp(col = family_col[j], lwd = 1.0, lty = paper_family_lty[families[j]], lineend = "butt")
        )
      }
    }
    field <- fields[i]
    # Plot the gridded series first. Station diamonds stay visible at crossings.
    for (d in list(b, a)) {
      n <- nrow(d)
      is_end <- seq_len(n) %in% c(1L, n)
      order <- order(is_end)
      symbol(
        xx(d$Lskew[order]),
        yy(d[[field]][order]),
        as.character(d$Series[1L]),
        d$Year[order],
        is_end[order]
      )
    }
    # Put the four endpoint years in open spaces beside their own symbols.
    # Labelling panel (a) keeps the population curves in (b) legible.
    if (i == 1L) {
      endpoints <- rbind(a[c(1L, nrow(a)), ], b[c(1L, nrow(b)), ])
      cloudx <- xx(ratios$Lskew)
      cloudy <- yy(ratios[[field]])
      offsets <- rbind(
        c(.019, .014),
        c(-.019, .014),
        c(.019, -.016),
        c(-.019, -.016),
        c(0, .031),
        c(0, -.031),
        c(.032, 0),
        c(-.032, 0)
      )
      used <- matrix(numeric(), 0, 2)
      for (k in seq_len(nrow(endpoints))) {
        positions <- sweep(offsets, 2, c(xx(endpoints$Lskew[k]), yy(endpoints[[field]][k])), "+")
        penalty <- apply(positions, 1, function(v) {
          dx <- abs(cloudx - v[1])
          dy <- abs(cloudy - v[2])
          npoint <- sum(dx < .020 & dy < .016)
          nlabel <- if (nrow(used)) {
            sum(abs(used[, 1] - v[1]) < .035 & abs(used[, 2] - v[2]) < .025)
          } else {
            0
          }
          outside <- v[1] < left[i] + .015 ||
            v[1] > right[i] - .015 ||
            v[2] < bottom + .017 ||
            v[2] > top - .017
          100 * outside + 10 * nlabel + npoint
        })
        v <- positions[which.min(penalty), ]
        tx(v[1], v[2], as.character(endpoints$Year[k]), 8, ink, face = 2, just = "centre")
        used <- rbind(used, v)
      }
    }
  }
  line(.042, .198, .962, .198, faint, .8)
  # Source legend and the time key occupy separate horizontal regions.
  legend_series <- if (weather) {
    c("Creston station (ECCC)", "PNWNAmet precipitation")
  } else {
    c("Goat River five-day minimum", "Creston Aug–Sep total precipitation")
  }
  for (j in 1:2) {
    lx <- c(.052, .260)[j]
    symbol(lx, .155, series[j], mean(years))
    tx(lx + .012, .155, legend_series[j], 9.8)
  }
  tx(.540, .156, "Year", 9.5, face = 2)
  x0 <- .681
  x1 <- .957
  mid <- .160
  grid::grid.raster(
    as.raster(matrix(palette, nrow = 1)),
    x = (x0 + x1) / 2,
    y = mid,
    width = x1 - x0,
    height = .014,
    interpolate = TRUE
  )
  labs <- sort(unique(c(years, ticks(years, 3L))))
  if (length(labs) > 2) {
    labs <- labs[
      labs %in% years | (labs > years[1] + diff(years) * .11 & labs < years[2] - diff(years) * .11)
    ]
  }
  for (v in labs) {
    x <- x0 + (x1 - x0) * scale01(v, years)
    line(x, mid - .009, x, mid - .013, sub, .6)
    tx(x, .125, as.character(v), 8.05, sub, just = "centre")
  }
  tx(.044, .098, "Theory in (b)", 9.3, face = 2)
  lx <- c(.160, .342, .515, .682, .855)
  for (j in seq_along(families)) {
    line(lx[j], .101, lx[j] + .021, .101, family_col[j], 1.0, paper_family_lty[families[j]])
    tx(lx[j] + .027, .102, families[j], 8.9, col = family_col[j], face = 2)
  }
  annotation <- if (weather) {
    if (is.null(cell_label)) "PNWNAmet precipitation at the nearest Creston cell" else cell_label
  } else {
    "Goat River gauge 08NH004  ·  Creston climate station 1142160"
  }
  if ("StartYear" %in% names(a)) {
    annotation <- sprintf(
      "%s  ·  First window %d–%d  ·  Last window %d–%d",
      annotation,
      a$StartYear[1],
      a$Year[1],
      tail(a$StartYear, 1),
      tail(a$Year, 1)
    )
  }
  invisible(NULL)
}

write_rolling_comparison <- function(ratios, curves, kind, base_path, cell_label = NULL) {
  dir.create(dirname(base_path), recursive = TRUE, showWarnings = FALSE)
  draw <- function() draw_rolling_comparison(ratios, curves, kind, cell_label)
  paper_pdf(paste0(base_path, ".pdf"), width = 12.8, height = 7.15)
  tryCatch(draw(), finally = grDevices::dev.off())
  paper_png(
    paste0(base_path, ".png"),
    width = 12.8,
    height = 7.15,
    units = "in",
    res = 175,
    type = if (capabilities("cairo")) "cairo" else getOption("bitmapType")
  )
  tryCatch(draw(), finally = grDevices::dev.off())
  invisible(paste0(base_path, c(".pdf", ".png")))
}

goat_rolling_long <- function(windows) {
  do.call(
    rbind,
    lapply(c("Goat", "Creston"), function(site) {
      data.frame(
        Series = site,
        StartYear = windows$StartYear,
        Year = windows$EndYear,
        N = windows$WindowN,
        Years = windows$Years,
        LCV = windows[[paste0(site, "_LCV")]],
        Lskew = windows[[paste0(site, "_Lskewness")]],
        Lkurt = windows[[paste0(site, "_Lkurtosis")]]
      )
    })
  )
}

precip_pair_ratios <- function(paired) {
  # These windows start at the first complete paired station/weather season,
  # independently of the GCM archives and Goat gauge coverage.
  stopifnot(
    all(c("Year", "Creston", "PNWNAmet") %in% names(paired)),
    !anyDuplicated(paired$Year),
    !is.unsorted(paired$Year, strictly = TRUE),
    all(is.finite(as.matrix(paired[c("Year", "Creston", "PNWNAmet")]))),
    all(as.matrix(paired[c("Creston", "PNWNAmet")]) >= 0)
  )
  series <- c("Creston", "PNWNAmet")
  rolls <- do.call(
    rbind,
    lapply(series, function(s) {
      d <- rolling_traces(paired$Year, paired[[s]], s, s, "observed", "Paired seasons")
      data.frame(
        Series = s,
        StartYear = d$StartYear,
        Year = d$EndYear,
        N = d$N,
        Years = d$Years,
        LCV = d$LCV,
        Lskew = d$Lskewness,
        Lkurt = d$Lkurtosis
      )
    })
  )
  a <- rolls[rolls$Series == "Creston", ]
  b <- rolls[rolls$Series == "PNWNAmet", ]
  stopifnot(
    identical(a$Years, b$Years),
    all(a$N == window_length()),
    nrow(a) == nrow(paired) - (window_length() - 1L)
  )
  lm_ratio_audit(rolls, c("LCV", "Lskew", "Lkurt"))
}

station_weather_rolling <- function(data_dir) {
  station <- utils::read.csv(file.path(
    data_dir,
    "SourceAnalysis",
    "Rolling",
    "Direct_climate_seasonal_values.csv.gz"
  ))
  station <- station[
    station$Series == "Creston" &
      station$Predictor == "P_08_09" &
      station$CommonComplete &
      is.finite(station$Value),
    c("Year", "Value")
  ]
  grid <- utils::read.csv(file.path(data_dir, "Ellipsoids", "PNWNAmet_AugSep.csv"))
  stopifnot(
    !anyDuplicated(station$Year),
    !anyDuplicated(grid$Year),
    all(is.finite(grid$Value)),
    all(station$Value >= 0),
    all(grid$Value >= 0)
  )
  paired <- merge(station, grid, by = "Year", suffixes = c("_Creston", "_PNWNAmet"))
  names(paired) <- c("Year", "Creston", "PNWNAmet")
  rolls <- precip_pair_ratios(paired)
  utils::write.csv(
    paired,
    file.path(data_dir, "Observed", "Paired_Creston_PNWNAmet_annual_precip_mm.csv"),
    row.names = FALSE
  )
  utils::write.csv(
    rolls,
    file.path(data_dir, "Observed", "Paired_Creston_PNWNAmet_calibration_window_ratios.csv"),
    row.names = FALSE
  )
  rolls
}

# Compare an early station baseline, gridded weather and individual model
# archives to a single later Creston target using raw August–September totals.
creston_precipitation_series <- function(data_dir) {
  read_input <- function(path) {
    utils::read.csv(file.path(data_dir, path), stringsAsFactors = FALSE)
  }
  station <- read_input("SourceAnalysis/Rolling/Direct_climate_seasonal_values.csv.gz")
  station <- subset(
    station,
    Series == "Creston" & Predictor == "P_08_09" & CommonComplete & is.finite(Value),
    select = c(Year, Value)
  )
  weather <- read_input("Ellipsoids/PNWNAmet_AugSep.csv")
  models <- read_input("Future/Future_annual_source_values.csv")
  models <- models[models$Scenario %in% c("ssp245", "ssp585"), ]
  keys <- unique(models[c("Series", "Model", "Scenario", "Realization")])
  keys <- keys[order(keys$Model, keys$Scenario), ]
  if (
    anyNA(keys) ||
      anyDuplicated(keys$Series) ||
      anyDuplicated(keys[c("Model", "Scenario")]) ||
      nrow(keys) != 2L * length(retained_models()) ||
      !setequal(unique(keys$Model), retained_models()) ||
      any(table(keys$Model, keys$Scenario) != 1L)
  ) {
    stop("Expected one realization per candidate model in each of the two archives.")
  }

  series <- function(x, id, source, model, scenario, realization = "") {
    if (anyNA(x$Year) || any(x$Year != floor(x$Year)) || anyDuplicated(x$Year)) {
      stop("Duplicated, missing or invalid season year in ", id)
    }
    x <- x[is.finite(x$Value), c("Year", "Value")]
    if (!nrow(x) || any(x$Value < 0)) {
      stop("Invalid precipitation totals for ", id)
    }
    x <- x[order(x$Year), ]
    data.frame(
      Series = id,
      Source = source,
      Model = model,
      Scenario = scenario,
      Realization = realization,
      Year = as.integer(x$Year),
      Value = x$Value,
      stringsAsFactors = FALSE
    )
  }
  observed <- series(station, "Observed", "Creston", "Creston", "observed")
  gridded <- series(weather, "Weather", "PNWNAmet", "PNWNAmet", "weather")
  candidates <- list(Observed = observed, Weather = gridded)
  for (i in seq_len(nrow(keys))) {
    key <- keys[i, ]
    x <- models[models$Series == key$Series, c("Year", "AugSep_mm")]
    names(x)[2L] <- "Value"
    candidates[[key$Series]] <- series(x, key$Series, "GCM", key$Model, key$Scenario, key$Realization)
  }
  candidates
}

# Include only complete seasons shared by the station, the weather cell and all GCMs.
creston_size_calendar <- function(candidates, n, end_year = 2012L) {
  common <- sort(Reduce(intersect, lapply(candidates, function(x) x$Year)))
  early <- head(candidates$Observed$Year, n)
  late <- tail(common[common <= end_year], n)
  if (length(early) != n || length(late) != n || max(late) != end_year) {
    stop("Insufficient complete seasons for a ", n, "-season comparison ending in ", end_year)
  }
  overlap <- intersect(early, late)
  design <- data.frame(
    N = n,
    EarlyFirst = min(early),
    EarlyLast = max(early),
    LateFirst = min(late),
    LateLast = max(late),
    SharedYears = length(overlap),
    OverlapYears = paste(overlap, collapse = " "),
    Eligible = max(early) < min(late)
  )
  list(early = early, late = late, design = design)
}

creston_size_score <- function(candidates, calendar, directions) {
  early <- calendar$early
  late <- calendar$late
  n <- length(early)
  observed <- candidates$Observed
  if (!calendar$design$Eligible) {
    stop("Early and late station samples must be disjoint.")
  }
  years <- data.frame(
    Period = rep(c("Early", "Late"), each = n),
    SeasonInPeriod = rep(seq_len(n), times = 2L),
    Year = c(early, late)
  )
  samples <- lapply(candidates, function(x) x[match(late, x$Year), , drop = FALSE])
  baseline <- observed[match(early, observed$Year), , drop = FALSE]
  baseline$Series <- "Baseline"
  baseline$Scenario <- "baseline"
  samples <- append(samples, list(Baseline = baseline), after = 1L)
  annual <- do.call(rbind, unname(samples))

  get_moments <- function(x) {
    m <- predictor_ratio_statistics(x$Value)
    m$geometry <- ratio_region(m$center, m$cov)
    if (is.null(m$geometry)) {
      stop("Non-estimable uncertainty region for ", x$Series[1L])
    }
    m
  }
  moments <- lapply(samples, get_moments)
  reference <- moments[["Observed"]]
  scores <- do.call(
    rbind,
    lapply(names(samples), function(id) {
      sample <- samples[[id]]
      m <- moments[[id]]
      S <- m$cov
      overlap <- region_overlap(reference$geometry, m$geometry, directions)
      distance <- sqrt(stats::mahalanobis(m$center, reference$center, reference$cov))
      data.frame(
        sample[1L, c("Series", "Source", "Model", "Scenario", "Realization")],
        First = min(sample$Year),
        Last = max(sample$Year),
        N = nrow(sample),
        L1 = mean(sample$Value),
        LCV = m$center[1L],
        Lskew = m$center[2L],
        Lkurt = m$center[3L],
        Cov22 = S[1L, 1L],
        Cov23 = S[1L, 2L],
        Cov24 = S[1L, 3L],
        Cov33 = S[2L, 2L],
        Cov34 = S[2L, 3L],
        Cov44 = S[3L, 3L],
        J50 = overlap$jaccard[1L],
        J95 = overlap$jaccard[2L],
        D = as.numeric(distance),
        row.names = NULL
      )
    })
  )
  row.names(scores) <- row.names(annual) <- NULL
  list(scores = scores, annual = annual, years = years)
}

write_creston_size_tables <- function(result, out_dir, prefix) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  for (name in names(result)) {
    utils::write.csv(
      result[[name]],
      file.path(out_dir, paste0(prefix, name, ".csv")),
      row.names = FALSE,
      na = ""
    )
  }
  invisible(result)
}

precipitation_comparison <- function(data_dir, out_dir) {
  candidates <- creston_precipitation_series(data_dir)
  calendar <- creston_size_calendar(candidates, window_length())
  result <- creston_size_score(candidates, calendar, integration_directions())
  write_creston_size_tables(result, out_dir, "Creston_calibration_window_")
}

creston_size <- function(data_dir, out_dir) {
  candidates <- creston_precipitation_series(data_dir)
  sizes <- sort(unique(c(20L, 25L, 30L, 35L, 40L, 45L, 49L, 50L, window_length())))
  calendars <- lapply(sizes, function(n) creston_size_calendar(candidates, n))
  design <- do.call(rbind, lapply(calendars, "[[", "design"))
  directions <- integration_directions()
  by_size <- lapply(calendars[design$Eligible], function(calendar) {
    x <- creston_size_score(candidates, calendar, directions)
    x$annual$N <- x$years$N <- calendar$design$N
    x
  })
  join <- function(name) do.call(rbind, lapply(by_size, "[[", name))
  result <- list(
    scores = join("scores"),
    annual = join("annual"),
    years = join("years"),
    design = design
  )
  write_creston_size_tables(result, out_dir, "Creston_size_")
}

# Precipitation comparisons ----

trace_lmrd_plot <- function(traces, theory, out_pdf, out_png = NULL) {
  required <- c(
    "Series",
    "Model",
    "Scenario",
    "StartYear",
    "EndYear",
    "N",
    "LCV",
    "Lskewness",
    "Lkurtosis"
  )
  scenarios <- c("ssp245", "ssp585")
  stopifnot(
    is.data.frame(traces),
    all(required %in% names(traces)),
    setequal(unique(traces$Scenario), c(scenarios, "weather", "observed")),
    !anyDuplicated(traces[c("Series", "EndYear")]),
    all(traces$N == window_length()),
    all(is.finite(as.matrix(traces[c("LCV", "Lskewness", "Lkurtosis", "EndYear")])))
  )
  models <- sort(unique(as.character(traces$Model[traces$Scenario %in% scenarios])), method = "radix")
  stopifnot(
    setequal(models, retained_models()),
    all(vapply(
      scenarios,
      function(s) {
        setequal(traces$Model[traces$Scenario == s], models)
      },
      logical(1)
    ))
  )
  shapes <- setNames(c(1L, 2L, 6L, 5L, 3L, 4L, 8L, 11L, 7L)[seq_along(models)], models)
  observed <- traces[traces$Scenario == "observed", ]
  weather <- traces[traces$Scenario == "weather", ]
  model_points <- traces[traces$Scenario %in% scenarios, ]
  stopifnot(length(unique(observed$Series)) == 1L, length(unique(weather$Series)) == 1L)
  family_colours <- theory_surface_style$colours
  stopifnot(
    all(c("Family", "Lskew", "Lkurt") %in% names(theory)),
    setequal(unique(theory$Family), names(family_colours))
  )
  yr <- range(traces$EndYear)
  pal <- paper_year_palette(234L)
  norm <- function(x, r) (x - r[1]) / diff(r)
  year_colour <- function(y) pal[1L + round(norm(y, yr) * (length(pal) - 1L))]
  pad <- function(x, frac) {
    r <- range(x)
    r + c(-1, 1) * max(diff(r), .03) * frac
  }
  xrange <- pad(traces$Lskewness, .05)
  curves <- lapply(names(family_colours), function(f) {
    v <- unique(theory[theory$Family == f, c("Lskew", "Lkurt")])
    v <- v[order(v$Lskew), ]
    stopifnot(
      !anyDuplicated(v$Lskew),
      all(is.finite(as.matrix(v))),
      min(v$Lskew) <= xrange[1L],
      max(v$Lskew) >= xrange[2L]
    )
    xx <- sort(unique(c(xrange, v$Lskew[v$Lskew > xrange[1] & v$Lskew < xrange[2]])))
    data.frame(x = xx, y = stats::approx(v$Lskew, v$Lkurt, xout = xx)$y)
  })
  names(curves) <- names(family_colours)
  y_ranges <- list(
    pad(traces$LCV, .065),
    pad(c(traces$Lkurtosis, unlist(lapply(curves, '[[', "y"))), .055)
  )
  ticks <- function(r, n) {
    b <- pretty(r, n)
    b[b >= r[1L] & b <= r[2L]]
  }
  gp <- grid::gpar
  ink <- "#292929"
  secondary <- "#5C5C5C"
  faint <- "#E5E5E5"
  tx <- function(x, y, s, size = 10, col = ink, bold = FALSE, just = "left", rot = 0) {
    grid::grid.text(
      s,
      x = x,
      y = y,
      just = just,
      rot = rot,
      gp = gp(fontfamily = paper_font(), fontsize = size, fontface = if (bold) 2L else 1L, col = col)
    )
  }
  line <- function(x, y, col, lwd = 1, lty = 1) {
    grid::grid.lines(
      x,
      y,
      default.units = "npc",
      gp = gp(col = col, lwd = lwd, lty = lty, lineend = "butt")
    )
  }
  point <- function(x, y, marker, sz, edge, bg = NA, lwd = 1) {
    grid::grid.points(
      x,
      y,
      pch = marker,
      size = grid::unit(sz, "mm"),
      default.units = "npc",
      gp = gp(col = edge, fill = bg, lwd = lwd, linejoin = "round", lineend = "round")
    )
  }
  reference <- function(x, y, kind, colour) {
    if (kind == "observed") {
      point(x, y, 23L, 2.72, "white", "white", 1.42)
      point(x, y, 23L, 2.58, ink, colour, .82)
    } else {
      point(x, y, 22L, 3.40, "white", NA, 2.65)
      point(x, y, 22L, 3.40, "#454545", NA, 1.97)
      point(x, y, 22L, 3.40, colour, NA, 1.05)
    }
  }
  span <- function(d) paste(range(d$EndYear), collapse = "–")
  fmt <- function(n) formatC(ifelse(abs(n) < 1e-10, 0, n), format = "f", digits = 2)
  draw <- function() {
    grid::grid.newpage()
    tx(.045, .959, "Creston precipitation", 12, bold = TRUE)
    line(c(.045, .963), c(.891, .891), faint, .85)
    left <- c(.081, .563)
    right <- c(.464, .946)
    bottom <- c(.554, .231)
    top <- c(.803, .480)
    sh <- c("SSP2–4.5", "SSP5–8.5")
    rows <- c("LCV", "Lkurtosis")
    for (j in 1:2) {
      tx(left[j], .856, sh[j], 15, bold = TRUE)
      d <- model_points[model_points$Scenario == scenarios[j], ]
      for (i in 1:2) {
        xx <- function(x) left[j] + norm(x, xrange) * (right[j] - left[j])
        yy <- function(y) bottom[i] + norm(y, y_ranges[[i]]) * (top[i] - bottom[i])
        field <- rows[i]
        ylab <- c("L-CV", "L-kurtosis")[i]
        panel_label <- sprintf("(%s)  %s", letters[2L * (i - 1L) + j], ylab)
        tx(left[j], top[i] + .019, panel_label, 10.5, bold = TRUE)
        for (v in ticks(y_ranges[[i]], 5)) {
          line(c(left[j], right[j]), rep(yy(v), 2), faint, .64)
          line(c(left[j] - .003, left[j]), rep(yy(v), 2), secondary, .67)
          tx(left[j] - .006, yy(v), fmt(v), 8.25, secondary, just = "right")
        }
        for (v in ticks(xrange, 8)) {
          line(rep(xx(v), 2), c(bottom[i] - .005, bottom[i]), secondary, .68)
          tx(xx(v), bottom[i] - .014, fmt(v), 8.0, secondary, just = "centre")
        }
        line(c(left[j], right[j]), rep(bottom[i], 2L), "#939393", .85)
        line(rep(left[j], 2L), c(bottom[i], top[i]), "#939393", .85)
        if (i == 2L) {
          tx(mean(c(left[j], right[j])), bottom[i] - .039, "L-skewness", 10.4, just = "centre")
          for (f in names(curves)) {
            z <- curves[[f]]
            line(xx(z$x), yy(z$y), family_colours[f], 1.0, paper_family_lty[f])
            tx(right[j] + .004, yy(tail(z$y, 1)), f, 7.65, family_colours[f], bold = TRUE)
          }
        }
        for (m in models) {
          v <- d[d$Model == m, ]
          edge <- grDevices::adjustcolor(year_colour(v$EndYear), alpha.f = .68)
          point(xx(v$Lskewness), yy(v[[field]]), shapes[[m]], 1.82, edge, NA, .91)
        }
        reference(xx(weather$Lskewness), yy(weather[[field]]), "weather", year_colour(weather$EndYear))
        reference(
          xx(observed$Lskewness),
          yy(observed[[field]]),
          "observed",
          year_colour(observed$EndYear)
        )
      }
    }
    line(c(.045, .962), c(.171, .171), faint, .85)
    # The reference series and year key serve both columns.
    reference(.052, .150, "observed", year_colour(mean(range(observed$EndYear))))
    tx(.063, .150, paste0("Creston station (ECCC)  ", span(observed)), 9.7, bold = TRUE)
    reference(.311, .150, "weather", year_colour(mean(range(weather$EndYear))))
    tx(.324, .150, paste0("PNWNAmet cell  ", span(weather)), 9.7, bold = TRUE)
    tx(.582, .150, "Year", 9.6, bold = TRUE)
    bar <- c(.707, .955)
    grid::grid.raster(
      as.raster(matrix(pal, nrow = 1)),
      x = mean(bar),
      y = .153,
      width = diff(bar),
      height = .010,
      interpolate = TRUE
    )
    yt <- sort(unique(c(yr, ticks(yr, 4L))))
    yt <- yt[yt %in% yr | (yt > yr[1] + diff(yr) * .11 & yt < yr[2] - diff(yr) * .11)]
    for (t in yt) {
      pos <- bar[1] + norm(t, yr) * diff(bar)
      line(rep(pos, 2), c(.147, .143), secondary, .6)
      tx(pos, .131, as.character(t), 7.9, secondary, just = "centre")
    }
    gx <- seq(.193, .905, length.out = 5)
    tx(.045, .111, "CanDCS-M6 model", 9.35, bold = TRUE)
    for (k in seq_along(models)) {
      x <- gx[(k - 1L) %% 5L + 1L]
      y <- .112 - ((k - 1L) %/% 5L) * .026
      point(x, y, shapes[[models[k]]], 2.75, "#5D5D5D", NA, 1.15)
      tx(x + .010, y, models[k], 8.85)
    }
    tx(.045, .052, "Distribution family", 9.35, bold = TRUE)
    fx <- c(.190, .391, .565, .696, .876)
    for (k in seq_along(family_colours)) {
      x <- fx[k]
      co <- family_colours[k]
      line(c(x, x + .017), c(.053, .053), co, 1.0, paper_family_lty[names(family_colours)[k]])
      tx(x + .022, .054, names(family_colours)[k], 8.65, co, bold = TRUE)
    }
  }
  export <- function(path, device) {
    dir.create(dirname(path), showWarnings = FALSE, recursive = TRUE)
    device(path)
    tryCatch(draw(), finally = grDevices::dev.off())
  }
  width <- 13.45
  height <- 10.3
  export(out_pdf, function(path) {
    paper_pdf(path, width = width, height = height)
  })
  if (!is.null(out_png)) {
    export(out_png, function(path) {
      paper_png(
        path,
        width = width,
        height = height,
        units = "in",
        res = 180,
        type = if (capabilities("cairo")) "cairo" else getOption("bitmapType")
      )
    })
  }
  invisible(out_pdf)
}

# Self-contained browser view of the same paired and projected seasonal ratio estimates.
plot_precipitation_comparison <- function(analysis, theory, out_pdf, out_png = NULL) {
  scores <- analysis$scores
  ratio <- c("LCV", "Lskew", "Lkurt")
  cov_names <- c("Cov22", "Cov23", "Cov24", "Cov33", "Cov34", "Cov44")
  reference_ids <- c("Observed", "Baseline", "Weather")
  stopifnot(
    all(
      c(
        "Series",
        "Source",
        "Model",
        "Scenario",
        "First",
        "Last",
        "N",
        ratio,
        cov_names,
        "J50",
        "J95",
        "D"
      ) %in%
        names(scores)
    ),
    all(scores$N == window_length()),
    !anyDuplicated(scores$Series)
  )
  references <- scores[scores$Source != "GCM", , drop = FALSE]
  stopifnot(nrow(references) == length(reference_ids), setequal(references$Series, reference_ids))
  check_model_roster(scores[scores$Source == "GCM", , drop = FALSE])
  palette <- model_colours()
  # Each scenario panel contains one row per retained model and the three
  # shared reference series. Derive this count from the validated roster.
  expected_panel_rows <- length(retained_models()) + length(reference_ids)
  families <- theory_surface_style$colours
  ink <- "#2B2B2B"
  quiet <- "#636363"
  fade <- function(col, opacity) grDevices::adjustcolor(unname(col), alpha.f = opacity)
  covariance <- function(row) {
    entries <- unlist(row[cov_names], use.names = FALSE)
    matrix(entries[c(1, 2, 3, 2, 4, 5, 3, 5, 6)], 3, 3)
  }
  tx <- function(x, y, s, sz = 10, col = ink, bold = FALSE, adj = 0, rot = 0) {
    graphics::text(
      x,
      y,
      s,
      cex = sz / 12,
      font = if (bold) 2 else 1,
      col = col,
      adj = c(adj, .5),
      srt = rot
    )
  }
  line <- function(x1, y1, x2, y2, col = "#DDDDDD", w = .7) {
    graphics::segments(x1, y1, x2, y2, col = col, lwd = w)
  }
  axis_limits <- function(rows) {
    m <- as.matrix(rows[ratio])
    extent <- sqrt(stats::qchisq(.95, 3) * as.matrix(rows[c("Cov22", "Cov33", "Cov44")]))
    l <- apply(m - extent, 2, min)
    h <- apply(m + extent, 2, max)
    rbind(l - .045 * (h - l), h + .045 * (h - l))
  }
  ssp <- c("ssp245", "ssp585")
  archive_names <- c("SSP2-4.5", "SSP5-8.5")
  camera <- rbind(c(.24, .65, 0), c(-.23, .06, -.64))
  theory_lines <- lapply(names(families), function(f) {
    k <- unique(theory[theory$Family == f, c("Lskew", "Lkurt")])
    stopifnot(nrow(k) > 20)
    k[order(k$Lskew), ]
  })
  names(theory_lines) <- names(families)

  plot_panel <- function(g, level, limits, x, y, w, h) {
    lower <- limits[1, ]
    span <- limits[2, ] - lower
    normalized <- function(v) sweep(sweep(as.matrix(v), 2, lower, "-"), 2, span, "/")
    map <- function(m) sweep(sweep(m, 2, c(w, h), "*"), 2, c(x + w * .09, y + h * .89), "+")
    project <- function(v) map(as.matrix(v) %*% t(camera))
    cv <- c(1, 0, 0)
    sk <- c(0, 1, 0)
    ku <- c(0, 0, 1)
    for (j in 1:3) {
      ticks <- pretty(limits[, j], n = if (j == 1L) 3L else 5L)
      for (tick in ticks[ticks > lower[j] & ticks < limits[2, j]]) {
        t <- (tick - lower[j]) / span[j]
        at <- switch(j, sk + cv * t, sk * t, ku * t)
        q <- project(matrix(at, 1))
        s <- sub("^-0.00$", "0.00", sprintf("%.2f", tick))
        if (j == 1) {
          tx(q[1] + 5, q[2] + 4, s, 8.1, quiet)
        }
        if (j == 2) {
          tx(q[1], q[2] + 10, s, 8.1, quiet, adj = .5)
        }
        if (j == 3) tx(q[1] - 6, q[2], s, 8.1, quiet, adj = 1)
      }
    }
    axis_name <- c("L-CV", "L-skewness", "L-kurtosis")
    p <- project(matrix(sk * .46, 1))
    tx(p[1], p[2] + 27, axis_name[2], 10.3, ink, TRUE, .5)
    p <- project(matrix(sk + cv * .56, 1))
    tx(p[1] + 20, p[2] + 27, axis_name[1], 10.0, ink, TRUE, .5)
    p <- project(matrix(ku * .46, 1))
    tx(p[1] - 53, p[2], axis_name[3], 10.1, ink, TRUE, .5, 90)
    for (f in names(families)) {
      v <- theory_lines[[f]]
      clip <- c(max(lower[2], min(v$Lskew)), min(limits[2, 2], max(v$Lskew)))
      if (clip[1] >= clip[2]) {
        next
      }
      skew <- sort(unique(c(clip, v$Lskew[v$Lskew > clip[1] & v$Lskew < clip[2]])))
      kurt <- approx(v$Lskew, v$Lkurt, xout = skew)$y
      for (bound in limits[, 3]) {
        lo <- head(kurt, -1)
        hi <- tail(kurt, -1)
        i <- which((lo - bound) * (hi - bound) < 0)
        if (length(i)) {
          skew <- sort(unique(c(
            skew,
            skew[i] + (skew[i + 1] - skew[i]) * (bound - lo[i]) / (hi[i] - lo[i])
          )))
          kurt <- approx(v$Lskew, v$Lkurt, xout = skew)$y
        }
      }
      mid <- (head(kurt, -1) + tail(kurt, -1)) / 2
      keep <- which(mid >= lower[3] & mid <= limits[2, 3])
      if (!length(keep)) {
        next
      }
      cv_range <- range(theory$LCV)
      for (k in split(keep, cumsum(c(TRUE, diff(keep) != 1)))) {
        k <- c(k, tail(k, 1) + 1)
        far <- rev(k)
        p <- rbind(
          cbind(max(cv_range[1], lower[1]), skew[k], kurt[k]),
          cbind(min(cv_range[2], limits[2, 1]), skew[far], kurt[far])
        )
        graphics::polygon(
          project(normalized(p)),
          col = fade(families[f], theory_surface_style$alpha),
          border = NA
        )
      }
    }
    paper_lmr_box(project)
    roles <- ifelse(g$Source == "GCM", "model", tolower(g$Series))
    covariances <- lapply(seq_len(nrow(g)), function(i) covariance(g[i, , drop = FALSE]))
    orb_draw(
      as.matrix(g[ratio]),
      covariances,
      level,
      roles,
      g$Model,
      g$Scenario,
      lower,
      span,
      camera,
      map,
      w,
      h
    )
  }

  obs <- scores[scores$Series == "Observed", ]
  early <- scores[scores$Series == "Baseline", ]
  stopifnot(
    nrow(obs) == 1L,
    nrow(early) == 1L,
    early$Last < obs$First,
    all(scores$First[scores$Series != "Baseline"] == obs$First),
    all(scores$Last[scores$Series != "Baseline"] == obs$Last)
  )
  period <- function(s) sprintf("%d–%d", s$First, s$Last)
  shell_key <- function(x, y, key, label) {
    role <- tolower(key)
    style <- orb_style(role)
    graphics::segments(x, y, x + 27, y, col = style$ink, lwd = style$rim_lwd, lty = style$lty)
    graphics::points(
      x + 13.5,
      y,
      pch = style$pch,
      col = style$marker_col,
      bg = style$marker_bg,
      cex = style$marker_cex,
      lwd = style$marker_lwd
    )
    tx(x + 35, y, label, 11.1, ink, TRUE)
  }
  draw <- function() {
    graphics::par(
      mar = rep(0, 4),
      oma = rep(0, 4),
      family = paper_font(),
      cex = 1,
      xaxs = "i",
      yaxs = "i",
      xpd = FALSE,
      lend = "round",
      ljoin = "round"
    )
    graphics::plot.new()
    graphics::plot.window(c(0, 1540), c(960, 0))
    tx(32, 34, "Historical Creston precipitation", 14, ink, TRUE)
    line(32, 90, 1509, 90, "#D7D7D7", .9)
    limits <- axis_limits(scores)
    grid_x <- c(31, 477)
    for (j in seq_along(ssp)) {
      x <- grid_x[j]
      tx(x, 123, archive_names[j], 15.8, ink, TRUE)
      for (k in 1:2) {
        y <- c(159, 499)[k]
        lev <- c(.50, .95)[k]
        tx(
          x,
          y,
          sprintf("(%s)   %d%% joint ellipsoids", letters[2 * (k - 1) + j], round(100 * lev)),
          12.0,
          ink,
          TRUE
        )
        rows <- scores[scores$Source != "GCM" | scores$Scenario == ssp[j], ]
        stopifnot(
          nrow(rows) == expected_panel_rows,
          setequal(rows$Model[rows$Source == "GCM"], names(palette)),
          setequal(rows$Series[rows$Source != "GCM"], reference_ids)
        )
        plot_panel(rows, lev, limits, x + 18, y + 17, 410, 270)
      }
    }
    line(916, 111, 916, 805, "#E7E7E7", .7)
    tx(941, 123, "Agreement with late Creston", 14.5, ink, TRUE)
    axes <- list(c(1128, 1244), c(1256, 1372), c(1384, 1507))
    caps <- c(100, 100, max(1, max(pretty(c(0, max(scores$D)), n = 3L))))
    labels <- c("J50 (%)", "J95 (%)", "D")
    for (k in 1:3) {
      x <- axes[[k]]
      tx(mean(x), 157, labels[k], 10.7, ink, TRUE, .5)
      tx(mean(x), 178, paste0("0–", format(caps[k], trim = TRUE)), 8.4, quiet, adj = .5)
    }
    rows <- c("Baseline", "Weather", names(palette))
    for (i in seq_along(rows)) {
      id <- rows[i]
      y <- 213 + (i - 1L) * 50
      if (i <= 2L) {
        q <- scores[scores$Series == id, , drop = FALSE]
        col <- orb_style(tolower(id))$ink[1L]
        shell_key(944, y, id, c("Early Creston", "PNWNAmet")[i])
      } else {
        q <- scores[scores$Model == id & scores$Scenario %in% ssp, , drop = FALSE]
        q <- q[match(ssp, q$Scenario), , drop = FALSE]
        col <- palette[id]
        graphics::segments(944, y, 965, y, col = col, lwd = 1.3)
        tx(975, y, id, 10.4, ink)
      }
      stopifnot(nrow(q) == (if (i <= 2L) 1L else 2L))
      for (k in 1:3) {
        x <- axes[[k]]
        val <- q[[c("J50", "J95", "D")[k]]]
        line(x[1L], y, x[2L], y, "#E1E1E1", .55)
        for (h in seq_along(val)) {
          yy <- y + if (length(val) == 2L) c(-5, 5)[h] else 0
          end <- x[1L] + diff(x) * val[h] / caps[k]
          if (val[h] > 0) {
            graphics::rect(
              x[1L],
              yy - 2.5,
              end,
              yy + 2.5,
              col = if (h == 1L) col else "white",
              border = col,
              lwd = .7
            )
          } else {
            graphics::points(x[1L], yy, pch = if (h == 1L) 16L else 1L, col = col, cex = .36)
          }
        }
      }
    }
    graphics::rect(945, 780, 968, 789, col = "gray35", border = "gray35", lwd = .7)
    tx(977, 785, "SSP2-4.5", 10.4, ink)
    graphics::rect(1104, 780, 1127, 789, col = "white", border = "gray35", lwd = .7)
    tx(1136, 785, "SSP5-8.5", 10.4, ink)
    line(32, 821, 1508, 821)
    shell_key(33, 851, "Observed", paste("Late Creston", period(obs)))
    shell_key(367, 851, "Baseline", paste("Early Creston", period(early)))
    shell_key(714, 851, "Weather", "PNWNAmet")
    tx(33, 889, "Theoretical surfaces", 10.6, quiet, TRUE)
    for (i in seq_along(families)) {
      x <- 220 + (i - 1) * 91
      graphics::polygon(
        x + c(0, 6, 20, 14),
        889 + c(5, -5, -5, 5),
        border = NA,
        col = fade(families[i], .55)
      )
      tx(x + 25, 889, names(families)[i], 10.2, quiet, TRUE)
    }
    late_years <- sort(analysis$annual$Year[analysis$annual$Series == "Observed"])
    stopifnot(length(late_years) == window_length())
  }
  with_device <- function(open) {
    open()
    on.exit(grDevices::dev.off())
    draw()
  }
  with_device(function() {
    paper_pdf(out_pdf, width = 15.4, height = 9.6, onefile = TRUE)
  })
  if (!is.null(out_png)) {
    with_device(function() paper_png(out_png, width = 2772, height = 1728, res = 180))
  }
  invisible(out_pdf)
}

# Interactive companion to the station-referenced forty-season comparison.
# Predictor screen, calibration and historical comparison ----

predictor_screen_figure <- function(analysis, out_pdf = NULL, out_png = NULL, embedded = FALSE) {
  d <- analysis$scores
  meta <- analysis$meta[match(d$Predictor, analysis$meta$Predictor), ]
  ok <- with(
    d,
    BasicBounds %in% TRUE & is.finite(Jaccard50) & is.finite(Jaccard95) & is.finite(DistanceToObserved)
  )
  stopifnot(
    nrow(d) == predictor_count(),
    !anyNA(meta$Predictor),
    all(table(meta$Family) == 78L),
    all(meta$Unit == ifelse(meta$Family == "P", "mm", "K"))
  )
  metrics <- c("Jaccard50", "Jaccard95", "DistanceToObserved")
  spec <- predictor_specification()
  families <- stats::setNames(
    c("Precipitation (mm)", "Mean minimum (K)", "Mean maximum (K)", "Mean temperature (K)"),
    spec$Family
  )
  months <- month.abb[c(10:12, 1:9)]
  edges <- list(c(0, 1, 5, 10, 20, 35), c(0, 1, 5, 10, 20, 35), c(1, 2, 3, 5, 8, 12))
  keys <- list(
    c("0", ">0–1", "1–5", "5–10", "10–20", "20–35", ">35"),
    c("0", ">0–1", "1–5", "5–10", "10–20", "20–35", ">35"),
    c("≤1", "1–2", "2–3", "3–5", "5–8", "8–12", ">12")
  )
  base <- analysis$stationary
  stopifnot(nrow(base) == 1L)
  draw <- function() {
    if (!embedded) {
      graphics::par(mar = rep(0, 4), oma = rep(0, 4), family = paper_font(), xaxs = "i", yaxs = "i")
    }
    graphics::plot.new()
    graphics::plot.window(c(0, 1418), c(869, 0), xaxs = "i", yaxs = "i")
    tx <- function(x, y, txt, cex = .82, adj = 0, font = 1) {
      graphics::text(x, y, txt, adj = c(adj, .5), cex = cex, font = font, col = "black")
    }
    x0 <- 144 + 320 * (seq_along(families) - 1L)
    dx <- 21.6
    dy <- 15.7
    for (j in seq_along(families)) {
      tx(x0[j] + 6 * dx, 14, families[j], .9, .5, 2)
    }
    for (i in seq_along(metrics)) {
      top <- c(69, 325, 581)[i]
      metric <- metrics[i]
      pal <- paper_score_palette
      if (i == 3L) {
        pal <- rev(pal)
      }
      tx(8, top + 7, c("J50 (%)", "J95 (%)", "D")[i], .95, 0, 2)
      for (k in 1:7) {
        y <- top + 33 + (k - 1) * 22
        graphics::rect(9, y - 6, 25, y + 6, col = pal[k], border = "gray45", lwd = .55)
        tx(32, y, keys[[i]][k], .8)
      }
      for (j in seq_along(families)) {
        x <- x0[j]
        ids <- which(meta$Family == names(families)[j])
        for (k in 1:12) {
          # Vertical column labels keep all twelve months legible.
          graphics::text(
            x + (k - .5) * dx,
            top - 4,
            months[k],
            adj = c(0, .5),
            srt = 90,
            cex = .71,
            col = "black"
          )
          tx(x - 6, top + (k - .5) * dy, months[k], .71, 1)
        }
        for (k in ids) {
          xx <- x + (meta$EndWY[k] - 1) * dx
          yy <- top + (meta$StartWY[k] - 1) * dy
          fill <- if (ok[k]) {
            pal[cut(d[[metric]][k], c(-Inf, edges[[i]], Inf), labels = FALSE)]
          } else {
            "white"
          }
          graphics::rect(xx, yy, xx + dx, yy + dy, col = fill, border = "gray60", lwd = .45)
          if (!ok[k]) {
            graphics::segments(xx + 2, yy + dy - 2, xx + dx - 2, yy + 2, col = "gray50", lwd = .65)
          }
          if (d$Predictor[k] == "P_08_09") {
            graphics::rect(
              xx + .5,
              yy + .5,
              xx + dx - .5,
              yy + dy - .5,
              col = NA,
              border = "black",
              lwd = 1.8
            )
          }
        }
      }
    }
    graphics::rect(174, 791, 189, 804, border = "black", lwd = 1.5)
    tx(196, 798, "Aug–Sep precipitation", .84)
    graphics::rect(558, 791, 573, 804, border = "gray60")
    graphics::segments(560, 802, 571, 793, col = "gray50")
    # Distinguish the actual hatch reason in this run; retain an accurate
    # legend if a future dataset contains a non-finite score.
    undefined_scores <- any(
      d$BasicBounds %in%
        TRUE &
        (!is.finite(d$Jaccard50) |
          !is.finite(d$Jaccard95) |
          !is.finite(d$DistanceToObserved))
    )
    hatch_label <- if (undefined_scores) {
      "Inadmissible ratios / undefined scores"
    } else {
      "Inadmissible ratios"
    }
    tx(580, 798, hatch_label, .84)
  }
  if (embedded) {
    return(draw())
  }
  paper_export(draw, out_pdf, out_png, 14.18, 8.4)
}

screen_split_label <- function(screen) {
  b <- screen$stationary
  stopifnot(nrow(b) == 1L)
  sprintf(
    "Fit: %d–%d (n=%d); test: %d–%d (n=%d)",
    b$FitStartYear,
    b$FitEndYear,
    b$FitN,
    b$StartYear,
    b$EndYear,
    b$EvaluateN
  )
}

screen_and_transfer_figure <- function(screen, paired, out_pdf, out_png = NULL, optimized = FALSE) {
  standalone <- is.null(screen)
  stopifnot(standalone == optimized)
  if (!optimized) {
    screen_assert_comparison(screen, paired)
  }
  transfer_label <- if (optimized) "Calibrated" else "τ-scaling"
  ids <- c("GOAT_OBS", "P_08_09", "GOAT_STATIONARY")
  z <- paired$held[match(ids, paired$held$PredictorID), , drop = FALSE]
  stopifnot(identical(z$PredictorID, ids))
  # The non-optimized panel uses the exact common-record screen estimates.
  # The separate optimized figure uses the full selected-predictor record.
  m <- as.matrix(z[2:3, c("Jaccard50", "Jaccard95", "Distance"), drop = FALSE])
  stopifnot(identical(dim(m), c(2L, 3L)), all(is.finite(m)))
  roles <- c("observed", "transfer", "baseline")
  st <- orb_style(roles)
  draw <- function() {
    graphics::par(
      mar = rep(0, 4),
      oma = rep(0, 4),
      family = paper_font(),
      xaxs = "i",
      yaxs = "i",
      bg = "white"
    )
    graphics::plot.new()
    graphics::plot.window(if (standalone) c(.57, 1) else c(0, 1), c(0, 1))
    tx <- function(x, y, s, cex = .90, adj = 0, font = 1) {
      graphics::text(x, y, s, cex = cex, adj = c(adj, .5), font = font, col = "black")
    }
    if (!standalone) {
      tx(.025, .96, "(a) Climatic predictors", 1.14, 0, 2)
    }
    tx(
      .585,
      .96,
      if (optimized) {
        "Calibration of precipitation-based τ-scaling"
      } else {
        "(b) August–September precipitation"
      },
      1.12,
      0,
      2
    )
    # One key for both confidence levels, with line types and centre symbols.
    labels <- c("Observed", if (optimized) "Calibrated τ-scaling" else transfer_label, "Stationary")
    for (i in 1:3) {
      x <- c(.59, .707, .869)[i]
      graphics::segments(x, .47, x + .022, .47, col = st$ink[i], lty = st$lty[i], lwd = 1.2)
      graphics::points(
        x + .011,
        .47,
        pch = st$pch[i],
        col = st$marker_col[i],
        bg = st$marker_bg[i],
        cex = .76
      )
      tx(x + .027, .47, labels[i], .82)
    }
    # Three separate axes avoid mixing percentage and distance scales.
    # Dark blue = transfer, muted red = stationary; the same scores as the ellipsoids.
    plot_x <- c(.617, .746, .875)
    w <- .103
    baseline_y <- .195
    top_y <- .386
    score_labels <- c("J50 (%)", "J95 (%)", "D")
    if (standalone) {
      score_labels <- paste0("(", letters[3:5], ") ", score_labels)
    }
    limits <- c(100, 100, max(1, max(pretty(c(0, max(m[, 3L])), n = 3L))))
    for (j in 1:3) {
      x <- plot_x[j]
      cap <- limits[j]
      tx(x + w / 2, .422, score_labels[j], .91, .5, 2)
      ticks <- pretty(c(0, cap), n = 3L)
      ticks <- ticks[ticks >= 0 & ticks <= cap]
      yt <- function(v) baseline_y + (top_y - baseline_y) * v / cap
      for (t in ticks) {
        tx(x - .005, yt(t), format(t, trim = TRUE), if (standalone) .64 else .8, 1)
      }
      bx <- x + w * c(.25, .75)
      bw <- .024
      graphics::rect(
        bx - bw / 2,
        baseline_y,
        bx + bw / 2,
        yt(m[, j]),
        col = st$ink[c(2, 3)],
        border = NA
      )
      graphics::segments(x, baseline_y, x + w, baseline_y, col = "black", lwd = .65)
      tx(bx[1], .169, transfer_label, if (standalone) .68 else .76, .5)
      tx(bx[2], .169, "Stationary", if (standalone) .68 else .76, .5)
      for (k in 1:2) {
        tx(
          bx[k],
          yt(m[k, j]) + if (standalone) .010 else .013,
          sprintf(if (j == 3L || optimized) "%.2f" else "%.1f", m[k, j]),
          if (standalone) .68 else .82,
          .5
        )
      }
    }
    tx(.585, .112, "Family surfaces", .82)
    lighten_col <- function(col, mix = .58) {
      rgb <- grDevices::col2rgb(col) / 255
      out <- rgb * (1 - mix) + mix
      grDevices::rgb(out[1], out[2], out[3])
    }
    legend_family_cols <- vapply(theory_surface_style$colours, lighten_col, character(1))
    for (i in seq_along(legend_family_cols)) {
      x <- .694 + (i - 1) * .060
      graphics::rect(x, .103, x + .014, .120, col = legend_family_cols[i], border = "gray45", lwd = .5)
      tx(x + .017, .112, names(legend_family_cols)[i], if (standalone) .72 else .86)
    }
    if (!standalone) {
      graphics::par(fig = c(.018, .57, .030, .910), mar = rep(0, 4), new = TRUE, ps = 10, cex = 1)
      predictor_screen_figure(screen, embedded = TRUE)
    }
    graphics::par(
      fig = if (standalone) c(.023, .986, .505, .908) else c(.580, .994, .505, .908),
      mar = rep(0, 4),
      new = TRUE,
      ps = 10,
      cex = 1
    )
    plot_observed_transfer(
      paired$held,
      paired$theory,
      panel_ids = if (standalone) letters[1:2] else NULL
    )
  }
  paper_export(draw, out_pdf, out_png, if (standalone) 6.665 else 13.45, if (standalone) 8.6 else 7.24)
  if (!is.null(out_pdf)) {
    paper_ratio_views(
      z,
      paper_extra(
        out_pdf,
        if (optimized) {
          "02e_Calibration_projections.pdf"
        } else {
          "02d_Precipitation_projections.pdf"
        }
      ),
      paired = TRUE,
      calibrated = optimized
    )
  }
  invisible(out_pdf)
}

plot_historical_means <- function(validation, path) {
  a <- utils::read.csv(
    file.path(validation, "L1_evaluation", "Historical_heldout_L1.csv"),
    stringsAsFactors = FALSE
  )
  b <- utils::read.csv(
    file.path(validation, "L1_evaluation", "Shared_Arrow_weather_heldout_L1.csv"),
    stringsAsFactors = FALSE
  )
  st <- utils::read.csv(
    file.path(validation, "L1_evaluation", "L1_stationary_baseline_scores.csv"),
    stringsAsFactors = FALSE
  )
  stationary <- unique(st$StationaryL1[st$Evaluation == "VIC holdout" & st$Method == "QDM"])
  stopifnot(length(stationary) == 1L)
  arrow <- st[st$Evaluation == "Shared holdout" & st$Method == "QDM" & st$Model == "Arrow Creek", ]
  weather <- a[a$Scenario == "weather" & a$Model == "PNWNAmet", ]
  stopifnot(
    nrow(arrow) == 1L,
    nrow(weather) == 1L,
    nrow(b) == 1L,
    all(c("ArrowQDMLower95", "ArrowQDMUpper95", "ArrowL1", "MeasuredL1") %in% names(b)),
    all(c("RawArrowL1") %in% names(b)),
    all(is.finite(c(
      b$ArrowL1,
      b$RawArrowL1,
      b$ArrowQDMLower95,
      b$ArrowQDMUpper95,
      b$MeasuredL1,
      arrow$StationaryL1
    ))),
    b$ArrowQDMLower95 <= b$ArrowQDMUpper95,
    isTRUE(all.equal(arrow$PredictedL1, b$ArrowL1)),
    isTRUE(all.equal(arrow$MeasuredL1, b$MeasuredL1))
  )
  lim <- range(
    c(
      a$RawL1,
      a$QDML1,
      a$MeasuredL1,
      a$QDMLower95,
      a$QDMUpper95,
      stationary,
      b$MeasuredL1,
      b$RawArrowL1,
      b$ArrowL1,
      b$ArrowQDMLower95,
      b$ArrowQDMUpper95,
      arrow$StationaryL1
    ),
    finite = TRUE
  )
  pad <- 0.03 * diff(lim)
  if (!is.finite(pad) || pad <= 0) {
    pad <- 0.25
  }
  lim <- lim + c(-pad, pad)
  paper_pdf(path, width = 10.5, height = 6, pointsize = 12, family = comparison_font())
  on.exit(grDevices::dev.off(), add = TRUE)
  graphics::layout(rbind(1:2, 3:4, c(5, 5)), heights = c(3.5, 1.67, .72))
  par(
    mgp = c(2, .54, 0),
    tcl = -.2,
    las = 1,
    cex = 1,
    fg = "#424242",
    col.axis = "#202020",
    family = comparison_font(),
    xaxs = "i",
    yaxs = "i"
  )
  lim <- c(min(0, lim[1]) - .08, lim[2] + .2)
  ticks <- pretty(lim, n = 5)
  ticks <- ticks[ticks >= 0 & ticks <= lim[2]]
  colour <- "#275D82"
  panel <- function(z, head, obs, ref, arrow_row = FALSE, show_names = TRUE) {
    offset <- if (show_names) 9.6 else 1.25
    par(mar = c(if (arrow_row) 1.5 else 1.47, offset, if (arrow_row) 2.58 else 2, 1.12))
    y <- rev(seq_len(nrow(z)))
    plot.new()
    plot.window(lim, c(.4, nrow(z) + .6))
    abline(v = ticks, col = "#E0E5E6", lwd = .6)
    if (nrow(z) > 1) {
      abline(h = y, col = "#EDF0F1", lwd = .6)
    }
    abline(v = obs, lwd = 1.7, col = "#222222")
    abline(v = ref, lty = 2, lwd = 1.4, col = "#777777")
    segments(z$QDMLower95, y, z$QDMUpper95, y, col = colour, lwd = 1.5)
    for (x in list(z$QDMLower95, z$QDMUpper95)) {
      segments(x, y - .105, x, y + .105, col = colour, lwd = .95)
    }
    points(z$RawL1, y, pch = 21, col = "#50595F", bg = "white", lwd = 1.2, cex = .92)
    points(z$QDML1, y, pch = 16, col = colour, cex = 1.08)
    axis(1, at = ticks, cex.axis = .90, lwd = .65)
    if (show_names) {
      axis(2, at = y, labels = z$Model, tick = FALSE, cex.axis = .83, mgp = c(2, .48, 0))
    }
    mtext(head, 3, line = .57, font = 2, cex = 1.04, adj = 0)
  }
  for (sc in c("ssp245", "ssp585")) {
    z <- a[a$Scenario == sc, ]
    z <- z[order(z$Model), ]
    z <- rbind(z, weather)
    z$Model[z$Scenario == "weather"] <- "PNWNAmet-driven VIC"
    panel(z, if (sc == "ssp245") "(a) SSP2-4.5" else "(b) SSP5-8.5", unique(z$MeasuredL1), stationary)
  }
  proxy <- data.frame(
    Model = "Arrow Creek",
    QDMLower95 = b$ArrowQDMLower95,
    QDMUpper95 = b$ArrowQDMUpper95,
    QDML1 = b$ArrowL1,
    RawL1 = b$RawArrowL1
  )
  panel(proxy, "(c) Arrow Creek", b$MeasuredL1, arrow$StationaryL1, arrow_row = TRUE)
  par(mar = rep(0, 4))
  plot.new()
  legend(
    "left",
    legend = c("Observed", "Stationary reference", "Raw discharge", "QDM", "95% bootstrap interval"),
    col = c("#222222", "#777777", "#50595F", colour, colour),
    pch = c(NA, NA, 21, 16, NA),
    pt.bg = "white",
    pt.cex = 1,
    lty = c(1, 2, NA, NA, 1),
    lwd = c(1.7, 1.4, 1, 1, 1.5),
    ncol = 2,
    bty = "n",
    cex = .88,
    x.intersp = 1.3,
    y.intersp = 1.1
  )
  plot.new()
  text(.5, .52, "Mean September five-day minimum discharge (m³/s)", cex = 1.04)
  invisible(path)
}

region_rings <- function(tau, S, level) {
  e <- eigen(S, symmetric = TRUE)
  if (any(e$values <= 0)) {
    stop('Nonpositive ellipsoid covariance')
  }
  A <- e$vectors %*% diag(sqrt(e$values), 3)
  ang <- seq(0, 2 * pi, length.out = 181)
  lapply(list(c(1, 2), c(1, 3), c(2, 3)), function(i) {
    U <- matrix(0, length(ang), 3)
    U[, i] <- cbind(cos(ang), sin(ang))
    sweep(sqrt(qchisq(level, 3)) * U %*% t(A), 2, tau, '+')
  })
}

read_covariance <- function(d) {
  matrix(
    as.numeric(unlist(
      d[1, c('Cov22', 'Cov23', 'Cov24', 'Cov23', 'Cov33', 'Cov34', 'Cov24', 'Cov34', 'Cov44')],
      use.names = FALSE
    )),
    3,
    3
  )
}

read_ratio_centre <- function(d) as.numeric(unlist(d[1, c('LCV', 'Lskew', 'Lkurt')], use.names = FALSE))

has_valid_region <- function(d) {
  all(is.finite(read_ratio_centre(d))) && positive_definite(read_covariance(d))
}

ratio_limits <- function(d) {
  good <- vapply(seq_len(nrow(d)), function(i) has_valid_region(d[i, ]), logical(1))
  d <- d[good, ]
  stopifnot(nrow(d) > 0L)
  mu <- as.matrix(d[c('LCV', 'Lskew', 'Lkurt')])
  w <- sqrt(qchisq(.95, 3) * as.matrix(d[c('Cov22', 'Cov33', 'Cov44')]))
  lapply(seq_len(3), function(i) {
    r <- range(mu[, i] - w[, i], mu[, i] + w[, i])
    r + c(-1, 1) * max(.002, .05 * diff(r))
  })
}
ssp_label <- c(ssp245 = "SSP2-4.5", ssp585 = "SSP5-8.5", weather = "PNWNAmet")
historical_colours <- setNames(
  c("#181818", "#905343", "#878787", "#307B69", "#285B85"),
  c("Observed Goat", "Stationary Goat", MAIN_METHODS)
)
# Use the same orthographic projection for the pooled and individual sites.
# Input ratios and covariances are ordered L-CV, L-skewness, L-kurtosis.
plot_historical_panel <- function(lim) {
  cols <- historical_colours
  fam <- theory_surface_style$colours
  ord <- c(2, 1, 3)
  lo <- sapply(lim, min)
  width <- sapply(lim, diff)
  frame <- paper_lmr_frame()[, ord]
  planes <- observed_population_sheets(full3d_theory_surfaces(), lo[ord], (lo + width)[ord])
  norm <- function(M) sweep(sweep(as.matrix(M), 2, lo, "-"), 2, width, "/")
  function(a, x0, y0, m = NULL) {
    txt <- function(x, y, t, sz = 1, b = 1, ...) text(x, y, t, font = b, cex = sz, ...)
    pr <- function(M) sweep(as.matrix(M) %*% t(frame), 2, c(x0, y0), "+")
    proj <- function(M) pr(norm(M))
    for (sh in planes) {
      polygon(proj(sh$xyz[, ord]), border = NA, col = adjustcolor(fam[sh$family], alpha.f = .12))
    }
    paper_lmr_box(pr)
    for (k in 1:3) {
      tick <- pretty(lim[[k]], 4)
      tick <- tick[tick >= lo[k] & tick <= lo[k] + width[k]]
      u <- matrix(0, length(tick), 3)
      u[, k] <- (tick - lo[k]) / width[k]
      if (k == 1) {
        u[, 2] <- 1
      }
      pts <- pr(u)
      txt(
        pts[, 1] + c(7, 0, -7)[k],
        pts[, 2] + c(5, 11, 0)[k],
        sprintf("%.2f", tick),
        .90,
        adj = c(c(0, .5, 1)[k], .5)
      )
    }
    txt(x0 + 115, y0 + 45, "L-skewness", 1.04, 2)
    txt(x0 + 310, y0 + 33, "L-CV", 1.04, 2)
    txt(x0 - 60, y0 - 101, "L-kurtosis", 1.04, 2, srt = 90)
    if (!is.null(m) && nrow(m) > 0L) {
      points(
        proj(m[c("LCV", "Lskew", "Lkurt")]),
        pch = 1,
        col = adjustcolor(cols[m$Method], alpha.f = .65),
        cex = .56
      )
    }
    for (level in c(.95, .5)) {
      for (j in seq_len(nrow(a))) {
        row <- a[j, ]
        if (!has_valid_region(row)) {
          next
        }
        mu <- read_ratio_centre(row)
        co <- cols[row$Method]
        for (g in region_rings(mu, read_covariance(row), level)) {
          lines(
            proj(g),
            lwd = if (level == .95) .95 else 1.35,
            lty = if (level == .95) 2 else 1,
            col = adjustcolor(co, alpha.f = if (level == .95) .81 else 1)
          )
        }
        if (level == .5) {
          points(proj(t(mu)), pch = if (row$Method == "Observed Goat") 18 else 16, cex = .78, col = co)
        }
      }
    }
  }
}

comparison_font <- function() {
  override <- Sys.getenv("GOAT_PAPER_FONT", unset = "")
  if (nzchar(override)) {
    return(override)
  }
  if (Sys.info()[["sysname"]] == "Linux") "Liberation Serif" else "Times New Roman"
}

plot_historical_comparison <- function(r, pdf) {
  paper_ratio_views(r, paper_extra(pdf, "03_Historical_projections.pdf"))
  scenarios <- c("ssp245", "ssp585")
  z <- r$regions[r$regions$Method %in% MAIN_METHODS, ]
  mem <- r$members[r$members$Method %in% MAIN_METHODS & r$members$Scenario %in% scenarios, ]
  stopifnot(
    nrow(r$obs) == 1L,
    nrow(r$st) == 1L,
    nrow(z) == 6L,
    all(!z$CoefficientTargetDischargeUsed),
    all(z$First == 1974L),
    all(z$Last == 1994L),
    all(z$Members == 9L),
    all(table(z$Scenario, z$Method) == 1L),
    all(table(mem$Scenario, mem$Method) == 9L)
  )
  d <- bind_rows_nonempty(list(r$obs, r$st, z))
  lim <- ratio_limits(d)
  for (i in 1:3) {
    lim[[i]] <- range(lim[[i]], mem[[c("LCV", "Lskew", "Lkurt")[i]]], finite = TRUE)
  }
  cols <- historical_colours
  fam <- theory_surface_style$colours
  panel <- plot_historical_panel(lim)
  paper_pdf(pdf, 11.4, 8.5, pointsize = 12, family = comparison_font())
  on.exit(dev.off(), add = TRUE)
  par(mar = rep(0, 4), xaxs = "i", yaxs = "i", cex = 1)
  plot.new()
  plot.window(c(0, 1000), c(746, 0))
  txt <- function(x, y, t, sz = 1, b = 1, ...) text(x, y, t, font = b, cex = sz, ...)
  txt(500, 22, "September low flows, 1974–1994", 1.39, 2)
  for (i in 1:2) {
    ss <- scenarios[i]
    x0 <- 100 + (i - 1) * 490
    txt(x0 + 145, 55, paste0("(", letters[i], ")   ", ssp_label[ss]), 1.27, 2)
    panel(
      bind_rows_nonempty(list(z[z$Scenario == ss, ], r$st, r$obs)),
      x0,
      356,
      mem[mem$Scenario == ss, ]
    )
  }
  key <- function(x, y, labels, co, lt = 1, pt = NA) {
    legend(
      x,
      y,
      xjust = .5,
      yjust = .5,
      legend = labels,
      col = co,
      lty = lt,
      pch = pt,
      lwd = 1.65,
      bty = "n",
      horiz = TRUE,
      cex = 1.02,
      x.intersp = 1.14,
      seg.len = 2.25
    )
  }
  key(
    500,
    435,
    c("Observed", "Stationary", "Raw VIC", "QDM", "τ-scaling"),
    cols,
    1,
    c(18, 16, 16, 16, 16)
  )
  key(
    500,
    463,
    c("50% joint region", "95% joint region", "Individual GCMs"),
    c("#262626", "#262626", "#555555"),
    c(1, 2, NA),
    c(NA, NA, 1)
  )
  for (j in 1:3) {
    metric <- c("J50", "J95", "D")[j]
    x0 <- 58 + 324 * (j - 1)
    txt(x0 + 128, 511, c("(c)   J50 (%)", "(d)   J95 (%)", "(e)   Mahalanobis distance D")[j], 1.08, 2)
    at <- if (j == 3) pretty(c(0, 1.05 * max(z$D, r$st$D, na.rm = TRUE)), n = 3) else seq(0, 100, 25)
    maxy <- max(at)
    y <- function(v) 669 - 123 * v / maxy
    segments(x0, 669, x0 + 260, 669)
    txt(x0 - 10, y(at), at, .92, adj = c(1, .5))
    for (i in 1:2) {
      a <- z[z$Scenario == scenarios[i], ]
      v <- a[[metric]][match(MAIN_METHODS, a$Method)]
      mid <- x0 + c(64, 196)[i]
      xs <- mid + c(-34, 0, 34)
      rect(xs - 14, y(v), xs + 14, 669, col = cols[MAIN_METHODS], border = NA)
      yy <- y(v) - 10
      ref <- y(r$st[[metric]])
      yy[abs(yy - ref) < 8] <- ref - 10
      txt(xs, yy, sprintf(if (j == 3) "%.2f" else "%.1f", v), .89)
      txt(mid, 688, ssp_label[scenarios[i]], .95)
    }
    segments(x0, ref, x0 + 260, ref, col = cols[2], lty = 2, lwd = 1.3)
  }
  legend(
    500,
    725,
    xjust = .5,
    yjust = .5,
    legend = names(fam),
    fill = adjustcolor(fam, alpha.f = .39),
    border = "grey65",
    bty = "n",
    horiz = TRUE,
    cex = 1,
    x.intersp = .65
  )
  txt(219, 725, "Family surfaces", .98, 2)
}

plot_historical_members <- function(r, pdf) {
  paper_pdf(pdf, 12, 10, pointsize = 10)
  on.exit(dev.off(), add = TRUE)
  for (ssp in names(ssp_label)) {
    mem <- r$members[r$members$Scenario == ssp & r$members$Method %in% MAIN_METHODS, ]
    ids <- unique(mem$Model)
    lim <- ratio_limits(bind_rows_nonempty(list(r$obs, r$st, mem)))
    panel <- plot_historical_panel(lim)
    side <- if (ssp == "weather") 1L else 3L
    par(
      mfrow = c(side, side),
      mar = rep(0, 4),
      oma = c(3.3, .6, 2.2, .6),
      xaxs = "i",
      yaxs = "i",
      cex = if (side == 1L) 1.25 else .68
    )
    for (id in ids) {
      plot.new()
      plot.window(c(-85, 370), c(66, -325), asp = 1)
      if (side > 1L) {
        text(142, -302, id, font = 2, cex = 1.25)
      }
      panel(bind_rows_nonempty(list(mem[mem$Model == id, ], r$st, r$obs)), 0, 0)
    }
    mtext(ssp_label[ssp], outer = TRUE, side = 3, line = .45, font = 2, cex = 1.25)
    par(fig = c(0, 1, 0, .06), new = TRUE, mar = rep(0, 4), oma = rep(0, 4), cex = 1)
    plot.new()
    legend(
      "center",
      legend = c(
        "Observed",
        "Stationary",
        "Raw VIC",
        "QDM",
        "τ-scaling",
        "50% joint region",
        "95% joint region"
      ),
      col = c(historical_colours, "black", "black"),
      lty = c(rep(1, 6), 2),
      pch = c(18, 16, 16, 16, 16, NA, NA),
      lwd = 1.4,
      horiz = TRUE,
      bty = "n"
    )
  }
}

# Flow quantiles, shortfall and heterogeneity ----

plot_series <- function(z, colour, lty = 1, lwd = 1.25, band = TRUE, alpha = .13, line = TRUE) {
  z <- z[order(z$EndYear), , drop = FALSE]
  x <- z$EndYear
  y <- z$Estimate
  is_parameter <- "Metric" %in%
    names(z) &&
    nrow(z) > 0L &&
    all(z$Metric %in% c("Location", "Scale", "Shape"))
  runs <- if (nrow(z)) cumsum(c(TRUE, diff(x) != 1L)) else integer()
  if (is_parameter && nrow(z) > 1L) {
    f <- as.character(z$Family)
    f[is.na(f)] <- "Unavailable"
    runs <- cumsum(c(TRUE, f[-1L] != f[-length(f)] | diff(x) != 1L))
  }
  good <- is.finite(z$Lower95) & is.finite(z$Upper95) & !is.na(z$BandAvailable) & z$BandAvailable == 1
  if (band && any(good)) {
    at <- which(good)
    groups <- split(at, cumsum(c(TRUE, diff(at) != 1L | diff(runs[at]) != 0L)))
    fill <- grDevices::adjustcolor(colour, alpha.f = alpha)
    for (i in groups) {
      if (length(i) > 1L) {
        graphics::polygon(
          c(x[i], rev(x[i])),
          c(z$Lower95[i], rev(z$Upper95[i])),
          col = fill,
          border = NA
        )
      } else {
        graphics::segments(x[i], z$Lower95[i], x[i], z$Upper95[i], col = fill, lwd = 1.4)
      }
    }
  }
  if (line) {
    for (i in split(seq_along(x), runs)) {
      graphics::lines(x[i], y[i], col = colour, lty = lty, lwd = lwd)
      if (sum(is.finite(y[i])) == 1L) {
        j <- i[is.finite(y[i])]
        graphics::points(x[j], y[j], col = colour, pch = 16, cex = .5)
      }
    }
  }
}

plot_panels <- function(
  tables,
  path,
  metrics,
  labels,
  title,
  mode = "overview",
  cases = c("Fixed", "Changing")
) {
  d <- tables$scores
  t0 <- tables$anchor$end
  colors <- paper_source_colours
  scs <- c("ssp245", "ssp585")
  models <- sort(unique(d$Model[d$Source == "GCM"]))
  paper_pdf(path, width = 14, height = if (length(metrics) == 4L) 12.2 else 10.6, pointsize = 12)
  on.exit(grDevices::dev.off(), add = TRUE)
  groups <- if (mode == "member") as.list(models) else list(NULL)
  for (g in groups) {
    paper_panel_layout(length(metrics), legend_height = .43)
    for (j in seq_along(metrics)) {
      for (sc in scs) {
        z <- d[d$Metric == metrics[j] & d$Case %in% c("Observed", cases), ]
        if (mode == "overview") {
          z <- z[z$Source != "GCM", ]
        } else if (mode == "member") {
          z <- z[z$Source != "GCM" | z$Model == g, ]
        }
        show <- z$Source != "GCM" | mode == "member"
        lim <- c(
          z$Estimate,
          z$Lower95[show & z$BandAvailable == 1],
          z$Upper95[show & z$BandAvailable == 1]
        )
        lim <- lim[is.finite(lim)]
        yr <- if (startsWith(metrics[j], "P_lt")) {
          c(0, 1)
        } else if (length(lim)) {
          range(lim)
        } else {
          c(0, 1)
        }
        if (diff(yr) == 0) {
          yr <- yr + c(-.05, .05) * max(1, abs(yr[1]))
        }
        z <- z[z$Scenario %in% c(sc, "weather", "station", "observed"), ]
        graphics::plot(
          NA,
          xlim = range(d$EndYear),
          ylim = yr,
          xlab = "",
          ylab = labels[j],
          main = paste0(
            "(",
            letters[(j - 1L) * 2L + match(sc, scs)],
            ") ",
            if (sc == "ssp245") "SSP2-4.5" else "SSP5-8.5"
          ),
          cex.main = .96
        )
        # Draw lines over the uncertainty bands.
        for (draw_lines in c(FALSE, TRUE)) {
          if (draw_lines) {
            graphics::abline(v = t0, col = "gray55", lty = 3)
            if (mode == "traces") {
              for (m in models) {
                a <- z[z$Source == "GCM" & z$Model == m & z$Case == "Changing", ]
                if (nrow(a)) plot_series(a, model_colours()[m], band = FALSE, lwd = .65)
              }
            }
          }
          for (src in c("Ensemble", "Weather", "Arrow", "GCM", "Observed")) {
            for (case in c("Fixed", "Changing", "Observed")) {
              if (src == "GCM" && mode != "member") {
                next
              }
              a <- z[z$Source == src & z$Case == case, ]
              if (!nrow(a)) {
                next
              }
              col <- if (src == "GCM") model_colours()[g] else colors[src]
              plot_series(
                a,
                col,
                lty = if (case == "Fixed") 2 else 1,
                lwd = if (src == "Observed") {
                  1.7
                } else if (src %in% c("Ensemble", "GCM")) {
                  1.55
                } else {
                  1.3
                },
                band = !draw_lines,
                line = draw_lines,
                alpha = if (case == "Fixed") .10 else .17
              )
            }
          }
        }
      }
    }
    paper_legend_panel()
    paper_source_legend(member = if (mode == "member") g else NULL, traces = mode == "traces")
    paper_case_legend()
    graphics::mtext(
      paste(title, if (mode == "member") paste("—", g) else ""),
      3,
      outer = TRUE,
      line = .75,
      font = 2,
      cex = 1.15
    )
  }
  invisible(path)
}
# Use the stored production scores and intervals for both scenarios.
projection_ensemble_layer <- function(
  z,
  colour,
  lty = 1L,
  lwd = 1,
  alpha = .15,
  line = TRUE,
  band = TRUE,
  edge = FALSE,
  line_alpha = 1,
  calendar_gap = TRUE
) {
  if (!nrow(z)) {
    return(invisible(NULL))
  }
  z <- z[order(z$EndYear), , drop = FALSE]
  x <- z$EndYear
  stopifnot(!anyDuplicated(x))
  runs <- function(ok) {
    i <- which(!is.na(ok) & ok)
    if (!length(i)) {
      return(list())
    }
    split(i, cumsum(c(TRUE, diff(i) != 1L | (calendar_gap & diff(x[i]) != 1L))))
  }
  ink <- grDevices::adjustcolor(colour, alpha.f = line_alpha)
  if (band) {
    fill <- grDevices::adjustcolor(colour, alpha.f = alpha)
    ok <- !is.na(z$BandAvailable) &
      z$BandAvailable == 1L &
      is.finite(z$Lower95) &
      is.finite(z$Upper95) &
      is.finite(z$Estimate)
    for (i in runs(ok)) {
      if (length(i) > 1L) {
        graphics::polygon(
          c(x[i], rev(x[i])),
          c(z$Lower95[i], rev(z$Upper95[i])),
          col = fill,
          border = NA
        )
        if (edge) {
          e <- grDevices::adjustcolor(colour, alpha.f = .67)
          graphics::lines(x[i], z$Lower95[i], col = e, lty = lty, lwd = .55)
          graphics::lines(x[i], z$Upper95[i], col = e, lty = lty, lwd = .55)
        }
      } else {
        graphics::segments(x[i], z$Lower95[i], x[i], z$Upper95[i], col = fill, lwd = 1.4)
      }
    }
  }
  if (line) {
    for (i in runs(is.finite(z$Estimate))) {
      if (length(i) > 1L) {
        graphics::lines(x[i], z$Estimate[i], col = ink, lty = lty, lwd = lwd)
      } else {
        graphics::points(x[i], z$Estimate[i], col = ink, pch = 16, cex = .45)
      }
    }
  }
  invisible(NULL)
}

# Use point-selected families, not the modal family of the bootstrap draws.
# The Q50 row contains the same selected family as all other outcome rows.
# Three outcome rows, two scenarios. Keep the distribution chronology in the
# duration figure. Grey member traces and the two pooled estimates are distinct.
plot_ensemble_overview <- function(tables, path, metrics) {
  risk <- identical(metrics, c("P_lt_0", "P_lt_2.7", "P_lt_3.7"))
  stopifnot(risk || identical(metrics, c("Q05", "Q50", "Q95")))
  dat <- tables$scores
  dat <- dat[
    dat$Metric %in%
      metrics &
      ((dat$Source == "Observed" & dat$Case == "Observed") |
        (dat$Source == "Ensemble" & dat$Case %in% c("Changing", "Fixed")) |
        (dat$Source %in% c("Arrow", "Weather", "GCM") & dat$Case == "Changing")),
  ]
  stopifnot(
    nrow(dat) > 0L,
    !anyDuplicated(dat[c("Source", "Series", "Scenario", "Metric", "Case", "EndYear")]),
    setequal(unique(dat$Source), c("Observed", "Arrow", "Weather", "GCM", "Ensemble"))
  )
  dat$Trace <- ifelse(dat$Source == "Ensemble", dat$Case, dat$Source)
  if (risk) {
    for (k in c("Estimate", "Lower95", "Upper95")) {
      dat[[k]] <- dat[[k]] * 100
    }
  }
  scenarios <- c("ssp245", "ssp585")
  series <- c("Observed", "Weather", "Arrow", "Changing", "Fixed")
  pal <- c(
    Observed = "#151515",
    Weather = "#28765E",
    Arrow = "#95601F",
    Changing = "#9B463B",
    Fixed = "#2B5F85"
  )
  lt <- c(Observed = 1, Weather = 1, Arrow = 1, Changing = 1, Fixed = 2)
  member <- "#ADB2B5"
  yt <- if (risk) {
    c("Below 0 m³/s (%)", "Below 2.7 m³/s (%)", "Below 3.7 m³/s (%)")
  } else {
    c("5th percentile (m³/s)", "Median (m³/s)", "95th percentile (m³/s)")
  }
  xl <- range(dat$EndYear) + c(-2, 2)
  xt <- seq(ceiling(xl[1] / 20) * 20, floor(xl[2] / 20) * 20, 20)
  paper_pdf(path, 10.6, 8.6, pointsize = 12, family = comparison_font())
  on.exit(grDevices::dev.off(), add = TRUE)
  graphics::layout(rbind(matrix(1:6, 3, 2, byrow = TRUE), c(7, 7)), heights = c(1.08, 1, 1.06, .45))
  par(
    family = comparison_font(),
    xaxs = "i",
    yaxs = "i",
    las = 1,
    cex = 1,
    mgp = c(2.4, .57, 0),
    tcl = -.19,
    col.axis = "#303030",
    col.lab = "#202020",
    fg = "#474747"
  )
  for (i in 1:3) {
    a <- dat[dat$Metric == metrics[i], ]
    ci <- a$Source != "GCM" & a$BandAvailable %in% TRUE & is.finite(a$Estimate)
    vals <- c(a$Estimate, a$Lower95[ci], a$Upper95[ci])
    rg <- range(vals, finite = TRUE)
    if (risk) {
      rg <- c(0, min(100, max(rg)))
    }
    at <- pretty(rg, n = 4)
    if (risk) {
      at <- at[at >= 0 & at <= 100]
    }
    yl <- range(c(rg, at))
    if (!diff(yl)) {
      yl <- yl + c(0, .1)
    }
    yl <- yl + c(-.02, .055) * diff(yl)
    for (j in 1:2) {
      par(mar = c(if (i == 3) 1.9 else .6, 4.3, if (i == 1) 2.15 else 1.1, 1.1))
      z <- a[a$Scenario %in% c(scenarios[j], "observed", "weather", "station"), ]
      stopifnot(
        setequal(unique(z$Model[z$Source == "GCM"]), retained_models()),
        all(c("Fixed", "Changing") %in% z$Trace)
      )
      plot.new()
      plot.window(xl, yl)
      abline(h = at, col = "#E3E6E6", lwd = .65)
      get_trace <- function(k) z[z$Trace == k, , drop = FALSE]
      for (k in series) {
        projection_ensemble_layer(
          get_trace(k),
          pal[k],
          alpha = if (k %in% c("Fixed", "Changing")) .16 else .095,
          band = TRUE,
          line = FALSE,
          calendar_gap = TRUE
        )
      }
      for (v in split(get_trace("GCM"), get_trace("GCM")$Model)) {
        projection_ensemble_layer(v, member, lwd = .7, line_alpha = .7, band = FALSE)
      }
      for (k in c("Weather", "Arrow", "Observed", "Fixed", "Changing")) {
        a1 <- get_trace(k)
        projection_ensemble_layer(
          a1,
          pal[k],
          lty = lt[k],
          lwd = if (k %in% c("Fixed", "Changing")) 2.05 else 1.7,
          line = TRUE,
          band = FALSE,
          calendar_gap = TRUE
        )
      }
      axis(1, at = xt, labels = if (i == 3) xt else FALSE, cex.axis = .84, lwd = .7)
      axis(2, at = at, labels = format(at, trim = TRUE, scientific = FALSE), cex.axis = .85, lwd = .7)
      mtext(yt[i], 2, line = 2.72, las = 0, cex = .92)
      if (i == 1) {
        mtext(c("SSP2-4.5", "SSP5-8.5")[j], 3, line = .55, font = 2, cex = 1.11)
      }
      mtext(paste0("(", letters[(i - 1L) * 2L + j], ")"), 3, adj = 0, line = .15, font = 2, cex = .9)
    }
  }
  par(mar = rep(0, 4))
  plot.new()
  plot.window(c(0, 1), c(0, 1))
  text(.515, .85, "Window end year", cex = 1)
  # A shared legend for the six panels. Keep widths predictable in print.
  xx <- rep(c(.06, .34, .69), 2)
  yy <- rep(c(.49, .15), each = 3)
  k <- c("Observed", "Weather", "Arrow", "GCM", "Changing", "Fixed")
  lab <- c(
    "Observed",
    "PNWNAmet-driven VIC",
    "Arrow–Creston proxy",
    "Individual GCMs",
    "Ensemble, changing PD",
    "Ensemble, mean only"
  )
  segments(xx, yy, xx + .044, yy, col = c(pal, GCM = member)[k], lty = c(lt, GCM = 1)[k], lwd = 2.1)
  text(xx + .055, yy, lab, adj = c(0, .5), cex = .91)
  invisible(path)
}

# Replot from a completed run without recomputing hydrology or bootstraps.
# Write to a separate folder: the archived manuscript book is left untouched.
replot_map <- function(results_dir) {
  results_dir <- normalizePath(results_dir, mustWork = TRUE)
  data_dir <- file.path(results_dir, "Tables", "Historical_validation")
  if (!file.exists(file.path(data_dir, "Ellipsoids", "PNWNAmet_precipitation_source.csv"))) {
    stop("Saved PNWNAmet precipitation source table not found in: ", data_dir, call. = FALSE)
  }
  root <- locate_study_inputs()
  out <- file.path(results_dir, "Figures", "Replotted_Map")
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  path <- file.path(out, "01_Watershed_and_hydrograph.pdf")
  plot_study_area(root, data_dir, path, table_dir = file.path(out, "Map_data"))
  message("Replotted study map and monthly hydrograph: ", path)
  invisible(path)
}

replot_ensemble <- function(results_dir) {
  results_dir <- normalizePath(results_dir, mustWork = TRUE)
  restore_transfer(results_dir)
  weights <- read_results_csv(file.path(results_dir, "Tables", "Projection", "Retained_model_weights.csv"))
  set_retained_models(weights$Model)
  src <- file.path(results_dir, "Tables", "Projection", "Rolling_anchored_estimates.csv")
  if (!file.exists(src)) {
    stop("Completed projection score table not found: ", src, call. = FALSE)
  }
  d <- utils::read.csv(src, stringsAsFactors = FALSE, check.names = FALSE)
  t0 <- unique(d$AnchorYear[is.finite(d$AnchorYear)])
  fixed <- unique(as.character(d$Family[d$Case == "Fixed" & d$Metric == "Q50"]))
  stopifnot(length(t0) == 1L, length(fixed) == 1L, !is.na(fixed))
  production <- list(scores = d, anchor = list(end = t0, family = fixed))
  out <- file.path(results_dir, "Figures", "Replotted_Ensemble_Figures")
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  paths <- c(
    file.path(out, "09_Rolling_shortfall_AEP.pdf"),
    file.path(out, "10_Rolling_flow_quantiles.pdf")
  )
  plot_ensemble_overview(production, paths[1], c("P_lt_0", "P_lt_2.7", "P_lt_3.7"))
  plot_ensemble_overview(production, paths[2], c("Q05", "Q50", "Q95"))

  message("Replotted both figures using the saved estimates: ", out)
  invisible(paths)
}

plot_duration <- function(tables, path) {
  d <- tables$duration
  fc <- theory_surface_style$colours
  t0 <- tables$anchor$end
  paper_pdf(path, width = 11.15, height = 9.25, pointsize = 12)
  on.exit(grDevices::dev.off(), add = TRUE)
  paper_panel_layout(3L, legend_height = .32, mar = c(2, 9.1, 1.85, .5), oma = c(1.52, .1, .6, .1))
  graphics::par(cex = .92, mgp = c(2, .48, 0))
  for (k in c(1, 5, 7)) {
    for (sc in c("ssp245", "ssp585")) {
      z <- d[d$Days == k & d$Scenario %in% c(sc, "observed", "station", "weather"), ]
      ids <- c(
        "WSC 08NH004",
        "Arrow Creek",
        "PNWNAmet",
        sort(unique(z$Model[z$Source == "GCM"])),
        "Ensemble"
      )
      graphics::plot(
        NA,
        xlim = range(d$EndYear),
        ylim = c(.5, length(ids) + .5),
        axes = FALSE,
        xlab = "",
        ylab = "",
        main = paste0(
          "(",
          letters[2L * match(k, c(1, 5, 7)) - as.integer(sc == "ssp245")],
          ")   ",
          k,
          "-day minima     ",
          if (sc == "ssp245") "SSP2-4.5" else "SSP5-8.5"
        ),
        cex.main = 1.04
      )
      graphics::axis(1, at = c(1960, 1980, 2000, 2020, 2040, 2060, 2080, 2100), cex.axis = .85)
      graphics::axis(
        2,
        at = rev(seq_along(ids)),
        labels = c("Observed", "Arrow–Creston proxy", "PNWNAmet-driven VIC", ids[-(1:3)]),
        las = 1,
        tick = FALSE,
        cex.axis = .87
      )
      graphics::box(bty = "l")
      for (i in seq_along(ids)) {
        a <- z[z$Model == ids[i] & !is.na(z$Family), ]
        y <- length(ids) - i + 1L
        if (nrow(a)) {
          graphics::rect(
            a$EndYear - .48,
            y - .36,
            a$EndYear + .48,
            y + .36,
            col = fc[a$Family],
            border = NA
          )
        }
      }
    }
  }
  paper_legend_panel()
  graphics::legend(
    "center",
    legend = names(fc),
    fill = fc,
    border = NA,
    horiz = TRUE,
    bty = "n",
    cex = 1.0
  )
  graphics::mtext("Window end year", 1, outer = TRUE, line = .35, cex = .94)
  invisible(path)
}

plot_lmrd <- function(tables, theory, path) {
  d <- tables$region
  t0 <- tables$anchor$end
  colors <- paper_source_colours
  fc <- theory_surface_style$colours
  paper_pdf(path, width = 13, height = 9.5, pointsize = 12)
  on.exit(grDevices::dev.off(), add = TRUE)
  paper_panel_layout(2L, legend_height = .36, mar = c(3.7, 3.9, 2.0, 1.0))
  for (ycol in c("LCV", "Lkurtosis")) {
    for (sc in c("ssp245", "ssp585")) {
      z <- d[d$Scenario %in% c(sc, "observed", "weather", "station") & d$ValidPoint, ]
      good <- is.finite(z$Lskewness) & is.finite(z[[ycol]])
      xlim <- range(z$Lskewness[good])
      ylim <- range(z[[ycol]][good])
      if (diff(xlim) == 0) {
        xlim <- xlim + c(-.1, .1)
      }
      if (diff(ylim) == 0) {
        ylim <- ylim + c(-.1, .1)
      }
      if (ycol == "Lkurtosis") {
        r <- theory[theory$Lskew >= xlim[1] & theory$Lskew <= xlim[2], ]
        ylim <- range(c(ylim, r$Lkurt), finite = TRUE)
      }
      graphics::plot(
        NA,
        xlim = xlim,
        ylim = ylim,
        xlab = "L-skewness",
        ylab = if (ycol == "LCV") "L-CV" else "L-kurtosis",
        main = if (sc == "ssp245") "SSP2-4.5" else "SSP5-8.5",
        cex.main = .95
      )
      if (ycol == "Lkurtosis") {
        for (f in names(fc)) {
          a <- unique(theory[theory$Family == f, c("Lskew", "Lkurt")])
          a <- a[order(a$Lskew), ]
          graphics::lines(a$Lskew, a$Lkurt, col = fc[f], lty = paper_family_lty[f], lwd = .85)
        }
      }
      for (id in unique(z$Series)) {
        a <- z[z$Series == id, ]
        a <- a[order(a$EndYear), ]
        src <- a$Source[1]
        col <- if (src == "GCM") {
          grDevices::adjustcolor(model_colours()[a$Model[1]], alpha.f = .45)
        } else {
          colors[src]
        }
        graphics::lines(a$Lskewness, a[[ycol]], col = col, lwd = if (src == "GCM") .65 else 1.65)
        if (src != "GCM") {
          graphics::points(tail(a$Lskewness, 1), tail(a[[ycol]], 1), col = col, pch = 16, cex = .65)
        }
      }
      a <- z[z$Source == "Observed" & z$EndYear == t0, ]
      graphics::points(
        a$Lskewness,
        a[[ycol]],
        pch = 21,
        bg = "white",
        col = "black",
        cex = 1.2,
        lwd = 1.3
      )
    }
  }
  paper_legend_panel()
  paper_source_legend(traces = TRUE, cex = .9)
  graphics::legend(
    .5,
    .29,
    legend = c(names(fc), "Observed reference"),
    col = c(fc, "black"),
    lty = c(paper_family_lty[names(fc)], NA),
    pch = c(rep(NA, length(fc)), 21),
    pt.bg = "white",
    xjust = .5,
    yjust = .5,
    ncol = length(fc) + 1L,
    lwd = 1.2,
    bty = "n",
    cex = .95
  )
  graphics::mtext(
    "Production low-flow L-moment ratio trajectories",
    3,
    outer = TRUE,
    line = .75,
    font = 2,
    cex = 1.15
  )
  invisible(path)
}

plot_projection_differences <- function(tables, path, mode = "overview") {
  d <- tables$differences
  stopifnot(nrow(d) > 0L, mode %in% c("overview", "member"))
  scs <- c("ssp245", "ssp585")
  models <- sort(unique(d$Model[d$Source == "GCM"]))
  colors <- c(Ensemble = "#32678A", Weather = "#AE6D31", Arrow = "#8060A0")
  pages <- list(
    list(
      metrics = c("P_lt_0", "P_lt_2.7", "P_lt_3.7"),
      labels = c("Delta P(Q < 0) (pp)", "Delta P(Q < 2.7) (pp)", "Delta P(Q < 3.7) (pp)"),
      title = "Effect of changing shape and family on shortfall probability",
      factor = 100
    ),
    list(
      metrics = c("Q05", "Q50", "Q95"),
      labels = c("Delta 5th percentile (m³/s)", "Delta median (m³/s)", "Delta 95th percentile (m³/s)"),
      title = "Effect of changing shape and family on low-flow quantiles",
      factor = 1
    )
  )
  groups <- if (mode == "member") as.list(models) else list(NULL)
  paper_pdf(path, width = 14, height = 11, pointsize = 11)
  on.exit(grDevices::dev.off(), add = TRUE)
  for (g in groups) {
    for (page in pages) {
      paper_panel_layout(3L, legend_height = .4, mar = c(2.4, 5.0, 2.0, 1.0))
      graphics::par(mgp = c(3.1, .65, 0))
      for (j in seq_along(page$metrics)) {
        for (sc in scs) {
          z <- d[
            d$Metric == page$metrics[j] & d$Scenario %in% c(scs, "station", "weather"),
            ,
            drop = FALSE
          ]
          if (mode == "member") {
            z <- z[z$Source != "GCM" | z$Model == g, , drop = FALSE]
          } else {
            z <- z[z$Source != "GCM", , drop = FALSE]
          }
          z[c("Estimate", "Lower95", "Upper95")] <- z[c("Estimate", "Lower95", "Upper95")] * page$factor
          # The two scenarios share a y-axis range for each metric.
          band_rows <- z$Source != "GCM" | mode == "member"
          values <- c(
            0,
            z$Estimate,
            z$Lower95[band_rows & z$BandAvailable == 1L],
            z$Upper95[band_rows & z$BandAvailable == 1L]
          )
          z <- z[z$Scenario %in% c(sc, "station", "weather"), , drop = FALSE]
          values <- values[is.finite(values)]
          extent <- if (length(values)) max(abs(values)) else 0
          if (!is.finite(extent) || extent == 0) {
            extent <- if (page$factor == 100) 1 else .1
          }
          graphics::plot(
            NA,
            xlim = range(d$EndYear),
            ylim = c(-1, 1) * extent * 1.07,
            xlab = "",
            ylab = page$labels[j],
            main = paste0(
              "(",
              letters[(j - 1L) * 2L + match(sc, scs)],
              ") ",
              if (sc == "ssp245") "SSP2-4.5" else "SSP5-8.5"
            ),
            cex.main = .94
          )
          graphics::abline(h = 0, col = "gray35", lty = 2, lwd = .9)
          graphics::abline(v = tables$anchor$end, col = "gray55", lty = 3)
          for (model in models) {
            a <- z[z$Source == "GCM" & z$Model == model, , drop = FALSE]
            if (nrow(a)) {
              plot_series(
                a,
                model_colours()[model],
                lwd = if (mode == "member") 1.2 else .65,
                band = mode == "member",
                alpha = .12
              )
            }
          }
          for (src in c("Arrow", "Weather", "Ensemble")) {
            a <- z[z$Source == src, , drop = FALSE]
            if (nrow(a)) {
              plot_series(
                a,
                colors[src],
                lwd = if (src == "Ensemble") 1.6 else 1.2,
                band = TRUE,
                alpha = .12
              )
            }
          }
        }
      }
      paper_legend_panel()
      paper_source_legend(observed = FALSE, member = if (mode == "member") g else NULL)
      graphics::legend(
        .5,
        .29,
        legend = c(
          "Changing minus fixed",
          "95% paired bootstrap interval",
          "Zero difference",
          "Observed reference"
        ),
        col = c("gray25", "#B5C6D3", "gray35", "gray55"),
        lty = c(1, NA, 2, 3),
        pch = c(NA, 15, NA, NA),
        pt.cex = 2,
        lwd = 1.4,
        xjust = .5,
        yjust = .5,
        ncol = 4L,
        bty = "n",
        cex = .95
      )
      graphics::mtext(
        paste(page$title, if (mode == "member") paste("—", g) else ""),
        3,
        outer = TRUE,
        line = .75,
        font = 2,
        cex = 1.15
      )
    }
  }
  invisible(path)
}

# Direct labels show agreement for each criterion and each distance interval.
paper_gap_figure <- function(scores, path) {
  methods <- c("KS", "ChiSquare", "CvM", "AD", "ADL", "Low_D6", "LogLik")
  labels <- c(
    "Kolmogorov–Smirnov",
    "Pearson χ²",
    "Cramér–von Mises",
    "Anderson–Darling",
    "Lower-tail AD",
    "Lower-tail D6",
    "Log-likelihood"
  )
  bins <- c("<0.3", "0.3-0.7", ">=0.7")
  stopifnot(
    nrow(scores) == 21L,
    !anyDuplicated(scores[c("Metric", "DistanceGap")]),
    all(scores$Evaluated > 0),
    max(abs(scores$AgreementPct - 100 * scores$Agreed / scores$Evaluated)) < 1e-6
  )
  paper_pdf(path, 8.1, 4.32, pointsize = 12, family = comparison_font())
  on.exit(grDevices::dev.off(), add = TRUE)
  par(mar = rep(0, 4), family = comparison_font(), xaxs = "i", yaxs = "i", cex = 1)
  plot.new()
  plot.window(c(0, 8.1), c(0, 4.32))
  left <- 2.64
  cell <- 1.74
  xx <- left + cell * c(.5, 1.5, 2.5)
  text(left + 1.5 * cell, 4.04, "Difference in Mahalanobis distance", font = 2, cex = 1.04)
  text(xx, 3.57, c("< 0.3", "0.3 to < 0.7", "≥ 0.7"), font = 2, cex = 1)
  text(left - .21, 3.57, "Criterion", font = 2, adj = c(1, .5))
  pal <- colorRamp(c("#F1F5F5", "#B2D1DB", "#5A91AB", "#215371"), space = "Lab")
  for (i in seq_along(methods)) {
    a <- scores[scores$Metric == methods[i], ]
    v <- a$AgreementPct[match(bins, a$DistanceGap)]
    stopifnot(all(is.finite(v)))
    fill <- rgb(pal(v / 100), maxColorValue = 255)
    y <- 3.12 - .45 * (i - 1L)
    rect(xx - cell / 2 + .013, y - .215, xx + cell / 2 - .013, y + .215, col = fill, border = NA)
    text(left - .15, y, labels[i], adj = c(1, .5), cex = .98)
    text(xx, y, sprintf("%.1f%%", v), col = ifelse(v >= 68, "white", "#132F40"), cex = .99, font = 2)
  }
  invisible(path)
}

# Projection-only heterogeneity, separate from matched method comparisons.
plot_heterogeneity <- function(h, raw, pdf) {
  stopifnot(all(h$Method == "Calibrated projection"))
  raw <- raw[raw$Method == "Raw VIC flow", ]
  paper_pdf(pdf, 11.3, 3.94, pointsize = 12, family = comparison_font())
  on.exit(dev.off(), add = TRUE)
  par(mfrow = c(1, 2), mar = c(3, 4, 2.4, 1.2), oma = c(4.2, 0, .38, 0), cex = 1)
  pal <- c("#974F40", "#2C5C79", "grey45", "grey45")
  lim <- range(c(raw$H1, h$H1, -1, 2), finite = TRUE) + c(-.1, .22)
  for (ss in c("ssp245", "ssp585")) {
    sub <- function(x) {
      v <- x[x$Scenario == ss, ]
      v[order(v$EndYear), ]
    }
    a <- sub(h)
    b <- sub(raw)
    stopifnot(
      identical(as.integer(a$EndYear), 2030:2100),
      identical(as.integer(b$EndYear), 2030:2100),
      all(is.finite(a$H1)),
      all(is.finite(b$H1))
    )
    plot(
      a$EndYear,
      a$H1,
      type = "n",
      ylim = lim,
      xlab = "",
      ylab = expression(H[1]),
      bty = "l",
      xaxt = "n",
      mgp = c(2.4, .55, 0),
      tcl = -.23,
      cex.axis = .99,
      las = 1
    )
    axis(1, at = seq(2030, 2100, 10), mgp = c(2, .55, 0), tcl = -.23, cex.axis = .99, las = 1)
    title(paste0(if (ss == "ssp245") "(a) " else "(b) ", ssp_label[ss]), line = .5, cex.main = 1.06)
    abline(h = 1:2, col = pal[3:4], lty = c(3, 4))
    lines(b$EndYear, b$H1, lty = 2, lwd = 1.9, col = pal[2])
    lines(a$EndYear, a$H1, lwd = 2, col = pal[1])
  }
  mtext("Window end year", 1, outer = TRUE, line = .35, cex = 1.2)
  par(fig = c(0, 1, 0, .16), new = TRUE, mar = rep(0, 4), oma = rep(0, 4))
  plot.new()
  h_labels <- expression("τ-scaling", "Raw VIC", H[1] == 1, H[1] == 2)
  legend(
    "center",
    h_labels,
    lty = c(1, 2, 3, 4),
    col = pal,
    lwd = c(2, 2, 1, 1),
    horiz = TRUE,
    bty = "n",
    cex = 1.17
  )
}

plot_h1_comparison <- function(roll, hist, pdf) {
  paper_pdf(pdf, 11, 7.4, pointsize = 11)
  on.exit(dev.off(), add = TRUE)
  layout(matrix(1:4, 2, 2, byrow = TRUE), heights = c(1, 1.25))
  par(mar = c(4, 4, 3, 1), oma = c(2, 0, 2, 0), las = 1)
  hi <- hist$H[hist$H$Method %in% MAIN_METHODS, ]
  ro <- roll$H[roll$H$Method %in% MAIN_METHODS, ]
  ylim <- range(c(0, 2, hi$H1, ro$H1), finite = TRUE)
  ylim <- c(floor(ylim[1]), ceiling(ylim[2] + .5))
  for (ssp in c('ssp245', 'ssp585')) {
    h <- hi[hi$Scenario == ssp, ]
    v <- h$H1[match(MAIN_METHODS, h$Method)]
    at <- barplot(
      v,
      col = METHOD_COLOURS[MAIN_METHODS],
      names.arg = unname(METHOD_LABELS[MAIN_METHODS]),
      cex.names = .92,
      ylim = ylim,
      border = NA,
      main = paste(if (ssp == "ssp245") "(a)" else "(b)", ssp_label[ssp], "history, 1974–1994"),
      ylab = expression(H[1])
    )
    abline(h = c(1, 2), lty = c(2, 3), col = 'grey40')
    text(at, v, labels = sprintf("%.2f", v), pos = 3, offset = .25, cex = .88)
  }
  for (ssp in c('ssp245', 'ssp585')) {
    h <- ro[ro$Scenario == ssp, ]
    plot(
      range(h$EndYear),
      ylim,
      type = 'n',
      xlab = 'Window end year',
      ylab = expression(H[1]),
      main = paste(if (ssp == "ssp245") "(c)" else "(d)", ssp_label[ssp], "36-season windows"),
      bty = "l"
    )
    abline(h = c(0, 1, 2), col = 'grey55', lty = c(1, 2, 3))
    for (m in MAIN_METHODS) {
      d <- h[h$Method == m, ]
      lines(d$EndYear, d$H1, col = METHOD_COLOURS[m], lwd = 1.8)
    }
  }
  mtext(
    'Hosking–Wallis heterogeneity across nine climate models',
    outer = TRUE,
    side = 3,
    line = .5,
    font = 2
  )
  par(fig = c(0, 1, 0, .055), new = TRUE, mar = rep(0, 4), oma = rep(0, 4))
  plot.new()
  legend(
    "center",
    c(unname(METHOD_LABELS[MAIN_METHODS]), "H1 = 1", "H1 = 2"),
    col = c(METHOD_COLOURS[MAIN_METHODS], "grey40", "grey40"),
    lty = c(1, 1, 1, 2, 3),
    lwd = c(1.8, 1.8, 1.8, 1, 1),
    bty = "n",
    horiz = TRUE
  )
}

plot_family_agreement <- function(roll, pdf) {
  a <- roll$agreement
  scores <- roll$Z
  stopifnot(
    nrow(scores) == 2130L,
    all(scores$Stage == "Projection"),
    all(scores$Calibration[scores$Method == MAIN_METHODS[3]] == "Full paired record"),
    !anyDuplicated(scores[c("Method", "Scenario", "EndYear", "Family")])
  )
  paper_pdf(pdf, 12, 7.7, pointsize = 11, family = comparison_font())
  on.exit(dev.off(), add = TRUE)
  fam <- theory_surface_style$colours
  gr <- c("100" = "#dceee7", "90" = "#d29e48", "80" = "#aa463c")
  layout(rbind(matrix(1:6, 3, 2, byrow = TRUE), c(7, 7)), heights = c(1, 1, 1, .65))
  par(mar = c(2.6, 6.2, 2.55, 1.4), oma = c(0, 0, .32, 0), las = 1)
  j <- 0L
  for (m in MAIN_METHODS) {
    for (ssp in c("ssp245", "ssp585")) {
      j <- j + 1L
      d <- a[a$Method == m & a$Scenario == ssp, ]
      d <- d[order(d$EndYear), ]
      x <- d$EndYear
      stopifnot(identical(as.integer(x), 2030:2100))
      plot(
        range(x) + c(-.5, .5),
        c(.35, 3.65),
        type = "n",
        axes = FALSE,
        xlab = "",
        ylab = "",
        xaxs = "i",
        yaxs = "i",
        main = sprintf(
          "(%s)  %s     %s",
          letters[j],
          ssp_label[ssp],
          if (m == MAIN_METHODS[3]) "Calibrated τ-scaling" else METHOD_LABELS[m]
        ),
        cex.main = 1.35
      )
      axis(1, at = seq(2030, 2100, 10), cex.axis = 1.20, mgp = c(2, .45, 0), tck = -.03)
      axis(
        2,
        at = 3:1,
        labels = c("Best by Z", "Best by D", "Pairs"),
        tick = FALSE,
        cex.axis = 1.20,
        mgp = c(2, .4, 0)
      )
      strip <- function(y, col) {
        col[is.na(col)] <- "#eeeeee"
        runs <- rle(unname(col))
        last <- cumsum(runs$lengths)
        first <- last - runs$lengths + 1L
        rect(x[first] - .5, y - .43, x[last] + .5, y + .43, col = runs$values, border = NA)
      }
      strip(3, fam[d$BestZ])
      strip(2, fam[d$BestMahalanobis])
      strip(1, gr[as.character(pmax(80, round(d$Agree)))])
      z <- roll$Z[roll$Z$Method == m & roll$Z$Scenario == ssp, ]
      none <- tapply(z$NominalZAccept, z$EndYear, function(v) length(v) == 5L && !anyNA(v) && !any(v))
      xx <- x[which(none[as.character(x)])]
      if (length(xx)) {
        segments(xx - .5, 2.58, xx + .5, 2.58, lwd = 2, col = "#232323")
      }
      miss <- which(d$SameBest %in% FALSE)
      if (length(miss)) points(x[miss], rep(3.51, length(miss)), pch = 25, bg = "#222222", cex = .82)
    }
  }
  par(mar = rep(0, 4))
  plot.new()
  legend(
    .5,
    .74,
    xjust = .5,
    yjust = .5,
    legend = c(REGIONAL_FAMILIES, "100%", "90%", "80% or less"),
    fill = c(fam[REGIONAL_FAMILIES], gr),
    border = NA,
    bty = "n",
    horiz = TRUE,
    cex = 1.39
  )
  legend(
    .5,
    .28,
    xjust = .5,
    yjust = .5,
    legend = c("Different top-ranked families", "All five absolute Z scores exceed 1.645"),
    col = "black",
    pt.bg = "black",
    pch = c(25, NA),
    lty = c(NA, 1),
    lwd = c(NA, 2),
    horiz = TRUE,
    bty = "n",
    cex = 1.36
  )
}

plot_family_scores <- function(roll, pdf) {
  stopifnot(all(roll$Z$Stage == "Projection"))
  paper_pdf(pdf, 15.3, 9.5, pointsize = 12)
  on.exit(dev.off(), add = TRUE)
  pal <- theory_surface_style$colours
  layout(rbind(matrix(1:12, 3, 4, byrow = TRUE), rep(13, 4)), heights = c(1, 1, 1, .26))
  par(oma = c(.1, .6, 3.3, .7), las = 1, cex = 1)
  for (i in 1:3) {
    for (ssp in c("ssp245", "ssp585")) {
      for (metric in c("AbsZ", "Mahalanobis")) {
        d <- roll$Z[roll$Z$Method == MAIN_METHODS[i], ]
        z <- d[d$Scenario == ssp, ]
        isz <- metric == "AbsZ"
        top <- max(d[[metric]], if (isz) 1.9 else 0) * 1.06
        par(
          mar = c(if (i == 3) 3.3 else 1.7, if (isz) 3.7 else 2.6, 2.1, .75),
          mgp = c(2, .55, 0),
          tcl = -.25
        )
        j <- 4 * (i - 1) + if (ssp == "ssp245") 1 else 3
        title <- paste0(
          "(",
          letters[j + as.integer(!isz)],
          ")  ",
          c("Raw VIC", "QDM", "Calibrated τ")[i],
          if (isz) "    Hosking–Wallis" else "    Mahalanobis"
        )
        plot(
          c(2030, 2100),
          c(0, top),
          type = "n",
          xlab = if (i == 3) "Window end year" else "",
          ylab = "",
          main = title,
          cex.main = .89,
          cex.axis = .8,
          cex.lab = .88,
          bty = "l",
          xaxt = "n"
        )
        axis(1, at = seq(2030, 2100, 10), cex.axis = .77)
        abline(h = axTicks(2), col = "#E8E8E8", lwd = .65)
        if (isz) {
          abline(h = qnorm(.95), lty = 2, lwd = 1.35, col = "#252525")
        }
        for (f in REGIONAL_FAMILIES) {
          q <- z[z$Family == f, ]
          q <- q[order(q$EndYear), ]
          lines(q$EndYear, q[[metric]], col = pal[f], lwd = 1.45)
        }
      }
    }
  }
  par(mar = rep(0, 4))
  plot.new()
  legend(
    "center",
    legend = as.expression(c(
      as.list(REGIONAL_FAMILIES),
      list(quote(
        abs(
          Z^{
            DIST
          }
        ) <=
          1.645
      ))
    )),
    col = c(pal[REGIONAL_FAMILIES], "#252525"),
    lty = c(rep(1, 5), 2),
    lwd = 2,
    bty = "n",
    horiz = TRUE,
    cex = 1.1,
    x.intersp = .6
  )
  mtext("SSP2-4.5", outer = TRUE, side = 3, at = .25, font = 2, cex = 1.3, line = 1)
  mtext("SSP5-8.5", outer = TRUE, side = 3, at = .75, font = 2, cex = 1.3, line = 1)
}

# Sensitivity to record length ----

fit_window_widths <- function(
  z,
  out,
  pdf,
  widths = sort(unique(c(seq(15L, 55L, 5L), window_length()))),
  individual_pdf = NULL
) {
  stopifnot(all(widths >= 4L), !anyDuplicated(widths))
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  obs <- z$obs[order(z$obs$Year), , drop = FALSE]
  stopifnot(nrow(obs) >= max(widths), !anyDuplicated(obs$Year), all(is.finite(obs$Min5)))
  observed <- setNames(obs$Min5, obs$Year)
  families <- FAMILIES
  moments <- function(v) row_lmoments(matrix(as.numeric(v), nrow = 1L))
  yrs <- function(v) sort(as.integer(names(v)))
  rows <- list()
  calibration <- list()
  beta <- projection_coefficients(5L)
  add <- function(
    source,
    model,
    scenario,
    series,
    w,
    y,
    L1,
    tau,
    issue,
    fy = integer(),
    py = integer(),
    ay = integer()
  ) {
    rows[[length(rows) + 1L]] <<- data.frame(
      Source = source,
      Model = model,
      Scenario = scenario,
      Series = series,
      Width = w,
      StartYear = min(y),
      EndYear = max(y),
      Years = source_years(y),
      N = length(y),
      AnchorYears = source_years(ay),
      QDMFitYears = source_years(fy),
      PrecipFitYears = source_years(py),
      L1 = as.numeric(L1),
      LCV = as.numeric(tau[1]),
      Lskewness = as.numeric(tau[2]),
      Lkurtosis = as.numeric(tau[3]),
      L2 = as.numeric(L1 * tau[1]),
      L3 = as.numeric(L1 * tau[1] * tau[2]),
      L4 = as.numeric(L1 * tau[1] * tau[3]),
      ValidLMRatios = !nzchar(issue),
      LMRatioIssue = issue,
      stringsAsFactors = FALSE
    )
  }
  for (w in widths) {
    ay <- tail(obs$Year, w)
    base <- moments(values_for_years(observed, ay))
    bt <- base$tau[1L, ]
    for (i in seq.int(w, nrow(obs))) {
      y <- obs$Year[seq.int(i - w + 1L, i)]
      a <- moments(values_for_years(observed, y))
      add(
        "Observed",
        "WSC 08NH004",
        "observed",
        "Measured Goat",
        w,
        y,
        a$L1,
        a$tau[1L, ],
        lm_ratio_issue(a$tau[1L, ]),
        ay = ay
      )
    }
    for (s in z$sources) {
      fy <- intersect(ay, yrs(s$flow))
      py <- intersect(ay, yrs(s$precip))
      if (length(fy) < 4L || length(py) < 4L) {
        stop("Insufficient calibration for ", s$Series, " at width ", w)
      }
      q <- values_for_years(s$flow, fy)
      g <- values_for_years(observed, fy)
      q0 <- mean(qdm_values(q, g, q))
      pr <- moments(values_for_years(s$precip, py))$tau[1L, ]
      y <- sort(intersect(yrs(s$flow), yrs(s$precip)))
      calibration[[length(calibration) + 1L]] <- data.frame(
        Source = s$Source,
        Model = s$Model,
        Scenario = s$Scenario,
        Series = s$Series,
        Width = w,
        AnchorStart = min(ay),
        AnchorEnd = max(ay),
        AnchorYears = source_years(ay),
        QDMFitN = length(fy),
        QDMFitYears = source_years(fy),
        PrecipFitN = length(py),
        PrecipFitYears = source_years(py),
        AnchorL1 = base$L1,
        QDMReferenceMean = q0,
        Ratio = RATIO_NAMES,
        ObservedRatio = as.numeric(bt),
        SourcePrecipRatio = as.numeric(pr),
        Multiplier = as.numeric(beta),
        Transfer = "Calibrated precipitation transfer",
        stringsAsFactors = FALSE
      )
      if (length(y) < w) {
        next
      }
      for (i in seq.int(w, length(y))) {
        wy <- y[seq.int(i - w + 1L, i)]
        qt <- mean(qdm_values(values_for_years(s$flow, wy), g, q))
        L1 <- base$L1 * qt / q0
        pt <- moments(values_for_years(s$precip, wy))$tau[1L, ]
        tau <- bt + beta * (pt - pr)
        tau[!is.finite(tau)] <- NA_real_
        issue <- lm_ratio_issue(tau)
        add(s$Source, s$Model, s$Scenario, s$Series, w, wy, L1, tau, issue, fy, py, ay)
      }
    }
  }
  d <- do.call(rbind, rows)
  rownames(d) <- NULL
  stopifnot(all(d$N == d$Width), !anyDuplicated(d[c("Series", "Width", "EndYear")]))
  # Skip transferred targets outside the population bounds and record the reason.
  fit <- do.call(
    rbind,
    lapply(families, function(f) {
      v <- t(vapply(
        seq_len(nrow(d)),
        function(i) {
          if (d$Source[i] != "Observed" && !d$ValidLMRatios[i]) {
            return(rep(NA_real_, 3L))
          }
          p <- fit_family(c(L1 = d$L1[i], L2 = d$L2[i], L3 = d$L3[i]), f)
          if (is.null(p)) rep(NA_real_, 3L) else as.numeric(p$para)
        },
        numeric(3L)
      ))
      colnames(v) <- c("Location", "Scale", "Shape")
      data.frame(
        d[c(
          "Source",
          "Model",
          "Scenario",
          "Series",
          "Width",
          "StartYear",
          "EndYear",
          "N",
          "Years",
          "ValidLMRatios",
          "LMRatioIssue"
        )],
        Family = f,
        v,
        Estimable = apply(is.finite(v), 1L, all),
        Parameter1 = if (f == "PE3") "Mean" else "Location",
        Parameter2 = if (f == "PE3") "Standard deviation" else "Scale",
        Parameter3 = if (f == "PE3") "Skewness" else "Shape",
        stringsAsFactors = FALSE
      )
    })
  )
  rownames(fit) <- NULL
  fit$IncludedInProduction <- ifelse(fit$Source == "GCM", fit$Model %in% retained_models(), NA)
  stopifnot(!anyDuplicated(fit[c("Series", "Width", "EndYear", "Family")]))
  utils::write.csv(d, file.path(out, "Rolling_parameter_moments.csv"), row.names = FALSE, na = "")
  utils::write.csv(fit, file.path(out, "Rolling_parameter_fits.csv"), row.names = FALSE, na = "")
  utils::write.csv(
    do.call(rbind, calibration),
    file.path(out, "Rolling_parameter_calibration.csv"),
    row.names = FALSE,
    na = ""
  )
  writeLines(
    c(
      paste0(
        "Rolling five-day September low-flow distribution parameters: ",
        paste(widths, collapse = ", "),
        " complete seasons."
      ),
      "The final observed anchor contains w complete Goat seasons. Source-specific QDM and precipitation ratios are calibrated on the available matched years within that anchor.",
      qdm_method_note(),
      "For each complete source window, L1 = observed anchor L1 * mean(QDM source window)/mean(QDM source anchor); ratios = observed anchor ratios + calibrated beta * (source precipitation window ratios-source precipitation reference ratios). The same split-selected coefficient is used at every width; the observed/source reference windows retain the final w available seasons.",
      "Every plotted source window contains w actual seasons with both annual flow and precipitation. The observed series uses w complete measured Goat seasons. Dates may be nonconsecutive where observations are missing. No shortened windows, extrapolation, or filling of gaps.",
      "Arrow uses Arrow Creek low-flow QDM calibrated to measured Goat and Creston precipitation for the ratios. PNWNAmet and each GCM use their own precipitation and routed flow. Pre-1994 source estimates are retrospective comparisons using the final anchor, not independent validation. Source-window ledgers can differ from the production anchor-plus-future ledgers near 1994.",
      "The manuscript shows GEV parameters from observed samples and pooled estimates across 15-, 36- and 55-season windows. Pool L1 and ratios before fitting. All members must be present and admissible. The full five-family comparison by source is supplementary.",
      "All five candidate families are fitted directly to L1, L2, L3. L-kurtosis is retained for ratio admissibility, not used as a fourth fitting constraint. PE3 parameter slots mean mean, standard deviation, skewness. Other families use location, scale, shape. Invalid transported ratios and failed fits are gaps; no clipping. Observed sample estimates are retained for direct fit where possible.",
      "This parameter-only diagnostic does not require family ranking, H simulation or bootstrap uncertainty. The primary production width equals the early-half calibration sample size; the additional widths show sensitivity of fitted parameters."
    ),
    file.path(out, "Parameter_sensitivity_methods.txt")
  )
  plot_gev_by_width(d, fit, pdf, file.path(out, "GEV_pooled_by_width.csv"))
  plot_parameter_sensitivity(fit, paper_extra(pdf, "16b_All_families_and_widths.pdf"), widths)
  if (!is.null(individual_pdf)) {
    plot_parameter_sensitivity_individual(fit, individual_pdf, widths)
  }
  invisible(fit)
}

# Compare GEV location, scale and shape at three widths. Pool L1 and the
# ratio vector before fitting, never the fitted parameters. The full ten-width
# five-family display is still available in the supplement.
plot_gev_by_width <- function(moments, fit, pdf, output = NULL) {
  widths <- c(15L, 36L, 55L)
  roster <- retained_models()
  rows <- moments[moments$Source == "GCM" & moments$Width %in% widths & moments$Model %in% roster, ]
  stopifnot(!anyDuplicated(rows[c("Scenario", "Width", "EndYear", "Model")]))
  cells <- split(rows, interaction(rows$Scenario, rows$Width, rows$EndYear, drop = TRUE))
  cols <- c("Location", "Scale", "Shape")
  pooled <- do.call(
    rbind,
    lapply(cells, function(x) {
      stopifnot(setequal(roster, x$Model), length(unique(x$Years)) == 1)
      m <- colMeans(x[c("L1", "LCV", "Lskewness", "Lkurtosis")])
      ratios <- unname(m[2:4])
      nvalid <- sum(x$ValidLMRatios %in% TRUE)
      theta <- rep(NA_real_, 3L)
      if (nvalid == length(roster) && all(is.finite(m)) && !nzchar(lm_ratio_issue(ratios))) {
        lm <- setNames(c(m[1], m[1] * m[2], m[1] * m[2] * m[3]), c("L1", "L2", "L3"))
        g <- fit_family(lm, "GEV")
        if (!is.null(g)) theta <- unname(g$para)
      }
      data.frame(
        Scenario = x$Scenario[1],
        Width = x$Width[1],
        EndYear = x$EndYear[1],
        Members = nrow(x),
        ValidMembers = nvalid,
        Location = theta[1],
        Scale = theta[2],
        Shape = theta[3],
        L1 = m[1],
        LCV = m[2],
        Lskewness = m[3],
        Lkurtosis = m[4],
        row.names = NULL
      )
    })
  )
  observed <- fit[
    fit$Source == "Observed" & fit$Family == "GEV" & fit$Width %in% widths,
    c("Scenario", "Width", "EndYear", cols)
  ]
  stopifnot(nrow(observed) > 0, all(is.finite(as.matrix(observed[cols]))))
  if (!is.null(output)) {
    utils::write.csv(pooled, output, row.names = FALSE, na = "")
  }
  series <- rbind(observed, pooled[names(observed)])
  ids <- c("observed", "ssp245", "ssp585")
  inks <- c("#222222", "#275F86", "#A44C3D")
  paper_pdf(pdf, 10.7, 7.8, pointsize = 12, family = comparison_font())
  on.exit(dev.off(), add = TRUE)
  layout(rbind(matrix(1:9, 3, 3, byrow = TRUE), c(10, 10, 10)), heights = c(1.1, 1, 1.08, .43))
  par(
    cex = 1,
    xaxs = "i",
    yaxs = "i",
    las = 1,
    fg = "#404040",
    mgp = c(2.4, .5, 0),
    tcl = -.18,
    family = comparison_font()
  )
  yr <- range(series$EndYear) + c(-2, 4)
  for (i in 1:3) {
    y <- series[[cols[i]]]
    ticks <- pretty(range(y, finite = TRUE), n = 4)
    yl <- range(ticks) + c(-.04, .05) * diff(range(ticks))
    for (j in 1:3) {
      par(mar = c(if (i == 3) 2.0 else .6, if (j == 1) 4.25 else 2.45, if (i == 1) 2.15 else 1.1, .8))
      plot.new()
      plot.window(yr, yl)
      abline(h = ticks, col = "#E4E8E9", lwd = .7)
      at <- c(1940, 1980, 2020, 2060, 2100)
      axis(1, at = at, labels = if (i == 3) at else FALSE, lwd = .7, cex.axis = .84)
      axis(2, at = ticks, lwd = .7, cex.axis = .84)
      if (i == 1) {
        mtext(paste(widths[j], "seasons"), 3, line = .55, font = 2, cex = 1.06)
      }
      mtext(paste0("(", letters[(i - 1) * 3 + j], ")"), 3, line = .08, font = 2, adj = 0, cex = .89)
      if (j == 1) {
        mtext(c("Location (m³/s)", "Scale (m³/s)", "Shape")[i], 2, line = 2.55, las = 0, cex = .96)
      }
      for (k in c(2, 3, 1)) {
        a <- series[series$Scenario == ids[k] & series$Width == widths[j], ]
        a <- a[order(a$EndYear), ]
        xx <- seq.int(min(a$EndYear), max(a$EndYear))
        lines(
          xx,
          a[[cols[i]]][match(xx, a$EndYear)],
          lty = c(1, 1, 2)[k],
          lwd = if (k == 1) 1.5 else 1.3,
          col = inks[k]
        )
        if (k == 1) {
          points(a$EndYear, a[[cols[i]]], pch = 16, cex = .34, col = inks[k])
        }
        if (k > 1) {
          ok <- is.finite(a[[cols[i]]])
          ii <- which(ok & !c(FALSE, head(ok, -1)) & !c(tail(ok, -1), FALSE))
          if (length(ii)) points(a$EndYear[ii], a[[cols[i]]][ii], pch = 16, cex = .38, col = inks[k])
        }
      }
    }
  }
  par(mar = rep(0, 4))
  plot.new()
  text(.5, .78, "Window end year", cex = 1)
  legend(
    .5,
    .24,
    xjust = .5,
    yjust = .5,
    legend = c("Observed", "SSP2-4.5 ensemble", "SSP5-8.5 ensemble"),
    col = inks,
    lty = c(1, 1, 2),
    lwd = 1.9,
    pch = c(16, NA, NA),
    pt.cex = .63,
    horiz = TRUE,
    bty = "n",
    cex = .97
  )
  invisible(pooled)
}

plot_parameter_sensitivity <- function(
  d,
  path,
  widths = sort(unique(c(seq(15L, 55L, 5L), window_length())))
) {
  families <- FAMILIES
  terms <- c("Location", "Scale", "Shape")
  stopifnot(
    all(c("Source", "Model", "Scenario", "Series", "Width", "EndYear", "Family", terms) %in% names(d)),
    !anyDuplicated(d[c("Series", "Width", "EndYear", "Family")]),
    setequal(d$Width, widths),
    setequal(d$Family, families),
    setequal(d$Source, c("Observed", "Arrow", "Weather", "GCM")),
    setequal(d$Model[d$Source == "GCM"], ARCHIVE_MODELS)
  )
  palette <- stats::setNames(
    c("#A1433B", "#AD7434", "#8D873C", "#527B4C", "#3B807A", "#316A8A", "#4C6897", "#756292", "#975B83"),
    seq(15L, 55L, 5L)
  )
  palette[as.character(window_length())] <- "#222222"
  palette <- palette[as.character(widths)]
  stopifnot(!anyNA(palette))
  linetypes <- c(observed = "solid", station = "32", weather = "solid", ssp245 = "solid", ssp585 = "42")
  last_gauge <- max(d$EndYear[d$Source == "Observed"])
  # Arrow Creek extends the plot beyond the end of the Goat River observations.
  d <- d[d$Source != "Arrow" | d$EndYear > last_gauge, , drop = FALSE]
  groups <- list(c("Observed", "Arrow"), "Weather", "GCM")
  xlimits <- lapply(groups, function(g) range(d$EndYear[d$Source %in% g]))
  stopifnot(all(vapply(xlimits, function(x) all(is.finite(x)) && diff(x) > 0, logical(1L))))
  ticks <- list(
    unique(c(xlimits[[1L]][1L], last_gauge, xlimits[[1L]][2L])),
    xlimits[[2L]],
    unique(c(xlimits[[3L]][1L], 2020L, 2060L, xlimits[[3L]][2L]))
  )
  ink <- "#313131"
  muted <- "#5B5B5B"
  grid <- "#E5E5E5"
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  paper_pdf(path, width = 17.5, height = 10.6, pointsize = 11)
  on.exit(grDevices::dev.off(), add = TRUE)
  graphics::par(
    mar = rep(0, 4),
    oma = rep(0, 4),
    xaxs = "i",
    yaxs = "i",
    family = paper_font(),
    fg = ink
  )
  graphics::plot.new()
  graphics::plot.window(xlim = c(0, 1), ylim = c(0, 1))
  label <- function(x, y, txt, size = 1, bold = FALSE, adj = 0, col = ink) {
    graphics::text(x, y, txt, adj = c(adj, .5), cex = size, font = if (bold) 2L else 1L, col = col)
  }
  label(.025, .960, "Fitted low-flow parameters", 1.18, TRUE)
  label(.026, .878, "Seasons per window", .94, TRUE)
  for (i in seq_along(widths)) {
    x <- .171 + (i - 1) * .080
    graphics::segments(x, .878, x + .025, .878, col = palette[i], lwd = 2)
    label(x + .030, .878, as.character(widths[i]), .95)
  }
  graphics::segments(.026, .852, .986, .852, col = "#D3D3D3")
  left_col <- c(.064, .385, .706)
  col_width <- .277
  strip_start <- c(0, .355, .561)
  strip_end <- c(.320, .525, 1)
  xcoord <- function(x, k, left, right) {
    (x - xlimits[[k]][1L]) / diff(xlimits[[k]]) * (right - left) + left
  }
  for (j in seq_along(terms)) {
    l <- left_col[j]
    label(l, .823, terms[j], 1.14, TRUE)
    for (k in seq_along(groups)) {
      centre <- l + col_width * (strip_start[k] + strip_end[k]) / 2
      label(centre, .790, c("Goat River", "PNWNAmet-driven VIC", "GCM-driven VIC")[k], .69, FALSE, .5)
    }
  }
  tops <- seq(.763, .285, length.out = 5L)
  height <- .095
  for (i in seq_along(families)) {
    top <- tops[i]
    bot <- top - height
    label(.010, (top + bot) / 2, families[i], .96, TRUE)
    family_rows <- d[d$Family == families[i], , drop = FALSE]
    for (j in seq_along(terms)) {
      label(
        left_col[j] + .004,
        top + .013,
        paste0("(", letters[(i - 1L) * 3L + j], ")"),
        .76,
        TRUE,
        col = muted
      )
      if (families[i] == "PE3") {
        label(
          left_col[j] + col_width / 2,
          top + .013,
          c("Mean", "Standard deviation", "Skewness")[j],
          .85,
          TRUE,
          .5
        )
      }
      metric <- terms[j]
      vals <- family_rows[[metric]]
      vals <- vals[is.finite(vals)]
      lim <- if (length(vals)) range(vals) else c(0, 1)
      pad <- max(diff(lim) * .055, 1e-4)
      lim <- lim + c(-pad, pad)
      ycoord <- function(v) bot + (v - lim[1L]) / diff(lim) * height
      yt <- pretty(lim, n = 3L)
      yt <- yt[yt >= lim[1L] & yt <= lim[2L]]
      label(
        left_col[j] - .005,
        ycoord(yt),
        format(yt, trim = TRUE, digits = 3),
        .77,
        adj = 1,
        col = muted
      )
      for (k in seq_along(groups)) {
        left <- left_col[j] + col_width * strip_start[k]
        right <- left_col[j] + col_width * strip_end[k]
        graphics::segments(left, ycoord(yt), right, ycoord(yt), col = grid, lwd = .58)
        graphics::segments(left, bot, right, bot, col = "#C4C4C4", lwd = .6)
        if (k == 1L && last_gauge >= xlimits[[k]][1L] && last_gauge <= xlimits[[k]][2L]) {
          mark <- xcoord(last_gauge, k, left, right)
          graphics::segments(mark, bot, mark, top, lty = 3, col = "#AAAAAA", lwd = .8)
        }
        a <- family_rows[family_rows$Source %in% groups[[k]], , drop = FALSE]
        xx <- seq.int(xlimits[[k]][1L], xlimits[[k]][2L])
        px <- xcoord(xx, k, left, right)
        # Split by the complete source identity and width, not only by SSP.
        # Reindex by calendar year: NA fits and missing years break every line.
        traces <- split(a, interaction(a$Series, a$Width, drop = TRUE))
        for (v in traces) {
          stopifnot(
            !anyDuplicated(v$EndYear),
            length(unique(v$Scenario)) == 1L,
            length(unique(v$Width)) == 1L
          )
          w <- v$Width[1L]
          scenario <- as.character(v$Scenario[1L])
          stopifnot(scenario %in% names(linetypes))
          yy <- v[[metric]][match(xx, v$EndYear)]
          yy[!is.finite(yy)] <- NA_real_
          col <- grDevices::adjustcolor(palette[as.character(w)], alpha.f = if (k == 3L) .48 else .90)
          lw <- if (k == 3L) {
            if (w == window_length()) .85 else .55
          } else {
            if (w == window_length()) 1.25 else .70
          }
          graphics::lines(px, ycoord(yy), col = col, lty = linetypes[scenario], lwd = lw, lend = "round")
          good <- which(is.finite(yy))
          isolated <- good[!((good - 1L) %in% good) & !((good + 1L) %in% good)]
          if (length(isolated)) {
            graphics::points(px[isolated], ycoord(yy[isolated]), col = col, pch = 16, cex = .25)
          }
        }
        if (i == length(families)) {
          xt <- ticks[[k]]
          xt <- xt[xt >= xlimits[[k]][1L] & xt <= xlimits[[k]][2L]]
          xp <- xcoord(xt, k, left, right)
          graphics::segments(xp, bot, xp, bot - .004, col = "#909090", lwd = .65)
          for (q in seq_along(xt)) {
            align <- if (xt[q] == xlimits[[k]][1L]) {
              0
            } else if (xt[q] == xlimits[[k]][2L]) {
              1
            } else {
              .5
            }
            label(xp[q], bot - .016, as.character(xt[q]), .74, adj = align, col = muted)
          }
        }
      }
    }
  }
  label(.51, .139, "Window end year", .96, TRUE, .5)
  graphics::segments(.026, .117, .986, .117, col = "#D3D3D3")
  label(.026, .087, "Goat River", .91, TRUE)
  graphics::segments(.118, .087, .140, .087, lwd = 1.5, col = ink, lty = 1)
  label(.146, .087, "Observed", .88)
  graphics::segments(.245, .087, .267, .087, lwd = 1.5, col = ink, lty = "32")
  label(.273, .087, "Arrow–Creston proxy", .88)
  graphics::segments(.118, .055, .140, .055, lwd = 1.5, col = ink, lty = 1)
  label(.146, .055, "PNWNAmet-driven VIC", .88)
  label(.475, .087, "GCM-driven VIC (individual models)", .91, TRUE)
  graphics::segments(.475, .055, .497, .055, lwd = 1.5, col = ink, lty = 1)
  label(.503, .055, "SSP2-4.5", .88)
  graphics::segments(.582, .055, .604, .055, lwd = 1.5, col = ink, lty = "42")
  label(.610, .055, "SSP5-8.5", .88)
  invisible(path)
}

plot_parameter_sensitivity_individual <- function(
  d,
  path,
  widths = sort(unique(c(seq(15L, 55L, 5L), window_length())))
) {
  families <- FAMILIES
  terms <- c("Location", "Scale", "Shape")
  palette <- setNames(
    c("#A1433B", "#AD7434", "#8D873C", "#527B4C", "#3B807A", "#316A8A", "#4C6897", "#756292", "#975B83"),
    seq(15L, 55L, 5L)
  )
  palette[as.character(window_length())] <- "#222222"
  palette <- palette[as.character(widths)]
  stopifnot(!anyNA(palette))
  # One readable 5 x 3 plate per GCM. Colour is width; line type is SSP.
  groups <- lapply(ARCHIVE_MODELS, function(m) {
    list(
      title = m,
      sources = "GCM",
      models = m,
      scenarios = c("ssp245", "ssp585"),
      labels = c("SSP2-4.5", "SSP5-8.5")
    )
  })
  paper_pdf(path, width = 14.5, height = 11.6, pointsize = 11)
  on.exit(grDevices::dev.off(), add = TRUE)
  for (gr in groups) {
    z <- d[d$Source %in% gr$sources, , drop = FALSE]
    if (!is.null(gr$models)) {
      z <- z[z$Model %in% gr$models, , drop = FALSE]
    }
    stopifnot(nrow(z) > 0L)
    xr <- range(z$EndYear)
    xx <- seq.int(xr[1L], xr[2L])
    ticks <- pretty(xr, n = 5L)
    ticks <- ticks[ticks >= xr[1L] & ticks <= xr[2L]]
    graphics::layout(
      matrix(c(1:15, 16L, 16L, 16L), ncol = 3L, byrow = TRUE),
      heights = c(rep(1, 5L), .48)
    )
    graphics::par(
      oma = c(.1, .1, 3.1, .1),
      mar = c(1.9, 4.0, 1.55, .8),
      mgp = c(2.1, .60, 0),
      tcl = -.2,
      family = paper_font(),
      bty = "l"
    )
    for (i in seq_along(families)) {
      for (j in seq_along(terms)) {
        a <- z[z$Family == families[i], , drop = FALSE]
        values <- a[[terms[j]]]
        values <- values[is.finite(values)]
        lim <- if (length(values)) range(values) else c(0, 1)
        if (diff(lim) <= 0) {
          lim <- lim + c(-.05, .05) * max(1, abs(lim[1L]))
        }
        lim <- lim + c(-.045, .045) * diff(lim)
        yt <- pretty(lim, n = 3L)
        yt <- yt[yt >= lim[1L] & yt <= lim[2L]]
        graphics::plot(
          NA_real_,
          NA_real_,
          type = "n",
          xlim = xr,
          ylim = lim,
          xlab = "",
          ylab = "",
          axes = FALSE,
          xaxs = "i",
          yaxs = "i"
        )
        graphics::abline(h = yt, col = "#EAEAEA", lwd = .65)
        graphics::axis(
          1,
          at = ticks,
          labels = if (i == length(families)) ticks else FALSE,
          cex.axis = .82
        )
        graphics::axis(2, at = yt, las = 1, cex.axis = .82)
        graphics::box(bty = "l", lwd = .65)
        if (j == 1L) {
          graphics::mtext(families[i], 2, line = 2.55, font = 2, cex = .95)
        }
        if (i == 1L) {
          graphics::mtext(terms[j], 3, line = .32, font = 2, cex = 1.08)
        }
        if (i == 4L) {
          graphics::mtext(c("Mean", "Standard deviation", "Skewness")[j], 3, line = .10, cex = .83)
        }
        for (k in seq_along(gr$scenarios)) {
          for (w in widths) {
            b <- a[a$Scenario == gr$scenarios[k] & a$Width == w, , drop = FALSE]
            stopifnot(!anyDuplicated(b$EndYear))
            yy <- b[[terms[j]]][match(xx, b$EndYear)]
            graphics::lines(
              xx,
              yy,
              col = palette[as.character(w)],
              lty = k,
              lwd = if (w == window_length()) 1.85 else 1.1
            )
            good <- which(is.finite(yy))
            isolated <- good[!((good - 1L) %in% good) & !((good + 1L) %in% good)]
            if (length(isolated)) {
              graphics::points(
                xx[isolated],
                yy[isolated],
                col = palette[as.character(w)],
                pch = 16,
                cex = .35
              )
            }
          }
        }
        if (i == length(families)) graphics::mtext("Window end year", 1, line = 1.22, cex = .82)
      }
    }
    paper_legend_panel()
    graphics::legend(
      .5,
      .73,
      legend = as.character(widths),
      title = "Seasons per window",
      col = palette,
      lty = 1,
      lwd = ifelse(widths == window_length(), 1.85, 1.1),
      ncol = length(widths),
      bty = "n",
      xjust = .5,
      yjust = .5,
      cex = .92
    )
    graphics::legend(
      .5,
      .16,
      legend = gr$labels,
      col = "grey20",
      lty = seq_along(gr$labels),
      lwd = 1.25,
      ncol = length(gr$labels),
      xjust = .5,
      yjust = .5,
      bty = "n",
      cex = .9
    )
    graphics::mtext(
      paste("Fitted low-flow parameters —", gr$title),
      3,
      outer = TRUE,
      line = .9,
      font = 2,
      cex = 1.2
    )
  }
  invisible(path)
}

# Output directories and interrupted runs ----

results_init <- function(root) {
  for (p in c(root, file.path(root, "New"), file.path(root, "Old"))) {
    if (!dir.exists(p) && !dir.create(p, recursive = TRUE, showWarnings = FALSE)) {
      stop("Cannot create results folder: ", p, call. = FALSE)
    }
  }
  normalizePath(root, mustWork = TRUE)
}

results_lock <- function(root, expr) {
  root <- results_init(root)
  lock <- file.path(root, ".results_publish_lock")
  if (!dir.create(lock, showWarnings = FALSE)) {
    stop(
      "Results are being updated by another process (or a stale lock exists): ",
      lock,
      ". Remove a stale lock only after confirming that no process is publishing results.",
      call. = FALSE
    )
  }
  on.exit(unlink(lock, recursive = TRUE), add = TRUE)
  force(expr)
}

results_run_dirs <- function(root) {
  paths <- list.files(file.path(root, "New"), pattern = "^Results_[0-9]{8}_[0-9]{6}$", full.names = TRUE)
  paths[dir.exists(paths)]
}

results_is_analysis <- function(p) {
  dir.exists(file.path(p, "Figures")) &&
    dir.exists(file.path(p, "Tables")) &&
    file.exists(file.path(p, "Goat_River_Focused_Figures.pdf")) &&
    file.exists(file.path(p, "Figure_index.csv"))
}

results_unique_archive <- function(parent, name) {
  if (!dir.exists(parent) && !dir.create(parent, recursive = TRUE, showWarnings = FALSE)) {
    stop("Cannot create archive folder: ", parent, call. = FALSE)
  }
  candidate <- file.path(parent, name)
  i <- 0L
  while (file.exists(candidate)) {
    i <- i + 1L
    candidate <- file.path(parent, sprintf("%s_archived_%03d", name, i))
  }
  candidate
}

results_move <- function(from, to) {
  if (file.exists(to) || !file.rename(from, to)) {
    stop("Cannot move results (source retained if move failed): ", from, " -> ", to, call. = FALSE)
  }
  invisible(to)
}

results_keep_latest <- function(root, keep) {
  root <- results_init(root)
  keep <- normalizePath(keep, mustWork = TRUE)
  if (!results_is_analysis(keep)) {
    stop("Not a completed manuscript run: ", keep, call. = FALSE)
  }
  runs <- results_run_dirs(root)
  if (!keep %in% runs) {
    stop("Latest run is not in the managed Results folders: ", keep, call. = FALSE)
  }
  for (p in setdiff(runs, keep)) {
    dest <- results_unique_archive(file.path(root, "Old"), basename(p))
    results_move(p, dest)
    message("Archived previous run: ", dest)
  }
  invisible(keep)
}

next_results_path <- function(parent = file.path(script_directory(), "Results")) {
  parent <- results_init(parent)
  start <- Sys.time()
  for (i in 0:120) {
    name <- paste0("Results_", format(start + i, "%Y%m%d_%H%M%S"))
    if (!any(file.exists(file.path(file.path(parent, c("New", "Old")), name)))) {
      return(file.path(parent, "New", name))
    }
  }
  stop("Could not find an unused Results_YYYYMMDD_HHMMSS folder name.")
}

preserve_interrupted_run <- function(stage, planned_output, results_root = NULL) {
  if (!dir.exists(stage)) {
    return(invisible(NULL))
  }
  original_stage <- normalizePath(stage, mustWork = TRUE)
  archive_parent <- if (!is.null(results_root)) {
    file.path(results_root, "Old", "Interrupted")
  } else {
    file.path(dirname(planned_output), "Old", "Interrupted")
  }
  name <- basename(planned_output)
  if (!length(name) || !nzchar(name) || name %in% c(".", "..")) {
    name <- paste0("Results_", format(Sys.time(), "%Y%m%d_%H%M%S"))
  }
  retained <- original_stage
  tryCatch(
    {
      if (
        !dir.exists(archive_parent) &&
          !dir.create(archive_parent, recursive = TRUE, showWarnings = FALSE)
      ) {
        stop("Cannot create the interrupted-run archive.")
      }
      destination <- file.path(archive_parent, name)
      suffix <- 0L
      while (file.exists(destination)) {
        suffix <- suffix + 1L
        destination <- file.path(archive_parent, sprintf("%s_interrupted_%03d", name, suffix))
      }
      if (!file.rename(original_stage, destination)) {
        stop("Cannot move the interrupted staging directory.")
      }
      retained <- normalizePath(destination, mustWork = TRUE)
    },
    error = function(e) {
      message(
        "Could not relocate interrupted outputs: ",
        conditionMessage(e),
        "\nThe original staging directory has been retained."
      )
    }
  )
  # Preserve the original error if writing the interrupted-run inventory fails.
  tryCatch(
    {
      paths <- list.files(retained, recursive = TRUE, full.names = TRUE, all.files = TRUE, no.. = TRUE)
      paths <- paths[!dir.exists(paths)]
      info <- file.info(paths)
      manifest <- data.frame(
        File = substring(paths, nchar(retained) + 2L),
        Bytes = as.numeric(info$size),
        ModifiedUTC = format(info$mtime, tz = "UTC", usetz = TRUE),
        stringsAsFactors = FALSE
      )
      manifest_path <- file.path(retained, "Interrupted_output_manifest.csv")
      note_path <- file.path(retained, "Interrupted_run.txt")
      unique_note <- function(path) {
        if (!file.exists(path)) {
          return(path)
        }
        i <- 1L
        while (file.exists(paste0(path, ".", i))) {
          i <- i + 1L
        }
        paste0(path, ".", i)
      }
      utils::write.csv(manifest, unique_note(manifest_path), row.names = FALSE, na = "")
      cached <- file.path(
        retained,
        "Tables",
        "Rolling_flow",
        c(
          "Rolling_flow_estimates.csv",
          "Rolling_flow_reference.csv",
          "Rolling_flow_point_fits.csv",
          "Rolling_flow_bootstrap_draws.rds"
        )
      )
      writeLines(
        c(
          "Status: interrupted before successful publication; this is not a completed results run.",
          paste0("Planned output: ", planned_output),
          paste0("Original staging path: ", original_stage),
          paste0("Retained output: ", retained),
          paste0("Saved at: ", format(Sys.time(), tz = "UTC", usetz = TRUE)),
          "Existing published results were not replaced by this preservation step.",
          "The inventory records files present at interruption; it does not certify that every file is complete.",
          paste0(
            "Saved rolling-flow estimates/reference/fits/bootstrap draws present: ",
            paste(ifelse(file.exists(cached), "yes", "no"), collapse = ", ")
          ),
          "Keep these files for recovery. Do not rerun expensive calculations solely to regenerate figures."
        ),
        unique_note(note_path)
      )
    },
    error = function(e) {
      message(
        "Partial outputs are retained, but their inventory could not be written: ",
        conditionMessage(e)
      )
    }
  )
  message("Interrupted outputs preserved in: ", retained)
  invisible(retained)
}

# Checks on synthetic data ----

test_lmoments <- function() {
  samples <- rbind(c(2.1, 0.4, 7.2, 4.3, 3.7, 0.8), c(0, 0.4, 0.4, 0.6, 0.9, 1.1))
  batch <- row_lmoments(samples)
  for (i in seq_len(nrow(samples))) {
    x <- samples[i, ]
    direct <- sample_lmoments(x)
    from_pwm <- lmomco::pwm2lmom(lmomco::pwm(x, nmom = 4L))
    stopifnot(
      max(abs(direct$L - from_pwm$lambdas)) < 1e-12,
      max(abs(batch$L[i, ] - direct$L)) < 1e-12,
      max(abs(batch$tau[i, ] - direct$tau)) < 1e-12
    )
  }
  stopifnot(is.na(sample_lmoments(rep(1, 4L))$tau["Lskewness"]))

  # At n = 4, the complete empirical bootstrap has just 256 ordered samples.
  x <- c(0.3, 1.2, 1.7, 3.4)
  draws <- as.matrix(expand.grid(rep(list(x), length(x))))
  L <- row_lmoments(draws)$L
  exact <- crossprod(sweep(L, 2L, colMeans(L))) / nrow(L)
  stopifnot(max(abs(exact - bootstrap_lmoment_covariance(x))) < 1e-12)
  message("L-moments, probability-weighted moments and bootstrap covariance agree.")
}

test_predictors <- function() {
  years <- 2000:2017
  dates <- seq.Date(as.Date("1999-10-01"), as.Date("2017-09-30"), by = "day")
  d <- data.frame(
    Date = as.character(dates),
    Precip_mm = 1 + seq_along(dates) %% 5,
    Tmin_C = -15 + 20 * sin(seq_along(dates) / 45),
    Tmax_C = 5 + 20 * sin(seq_along(dates) / 45)
  )
  # A missing minimum or maximum invalidates the corresponding common water year.
  d$Tmax_C[d$Date == "2002-02-15"] <- NA_real_
  d$Tmin_C[d$Date == "2003-11-17"] <- NA_real_
  dat <- build_predictors(d, data.frame(Year = years, Goat = seq_along(years) + 1))
  stopifnot(
    identical(dat$annual$Year, years[!years %in% c(2002L, 2004L)]),
    ncol(dat$X) == 312L,
    nrow(dat$X) == 16L,
    all(dat$X[, dat$meta$Unit == "K"] > 0),
    identical(dat$splits$Year, dat$annual$Year),
    all(as.integer(table(factor(dat$splits$Block, levels = c("Training", "Test")))) == c(8L, 8L))
  )
  for (y in dat$annual$Year) {
    ix <- d$Date >= sprintf("%d-10-01", y - 1L) & d$Date <= sprintf("%d-09-30", y)
    for (j in seq_len(nrow(dat$meta))) {
      m <- dat$meta[j, ]
      months <- c(10:12, 1:9)[m$StartWY:m$EndWY]
      keep <- ix & as.integer(substr(d$Date, 6L, 7L)) %in% months
      v <- if (m$Family == "T") (d$Tmin_C[keep] + d$Tmax_C[keep]) / 2 else d[[m$SourceField]][keep]
      if (m$Unit == "K") {
        v <- v + 273.15
      }
      want <- switch(m$Aggregation, sum = sum(v), mean = mean(v))
      got <- dat$X[as.character(y), m$Predictor]
      stopifnot(isTRUE(all.equal(unname(got), want, tolerance = 1e-12)))
    }
  }
  # Translation changes L-CV, but not L-skewness or L-kurtosis. Use the shared
  # L-moment implementation to check the actual ratio identities.
  temperature <- dat$X[, "Tmin_01_02"]
  a <- row_lmoments(matrix(temperature, nrow = 1L))
  b <- row_lmoments(matrix(temperature - 273.15, nrow = 1L))
  stopifnot(
    abs(a$L[1, 1] - b$L[1, 1] - 273.15) < 1e-10,
    max(abs(a$L[1, 2:4] - b$L[1, 2:4])) < 1e-10,
    max(abs(a$tau[1, 2:3] - b$tau[1, 2:3])) < 1e-10,
    a$tau[1, 1] > 0,
    abs(a$tau[1, 1] - b$tau[1, 1]) > 1e-8
  )
  stopifnot(max(abs(dat$X[, "T_10_09"] - (dat$X[, "Tmin_10_09"] + dat$X[, "Tmax_10_09"]) / 2)) < 1e-10)
  message(
    "Predictor self-test passed: 312 candidates, daily mean from Tmin/Tmax, Kelvin conversion, daily weighting, and common-year completeness."
  )
  invisible(TRUE)
}

test_covariance <- function() {
  # Four eligible draws follow the point estimate. The last three are excluded.
  x <- rbind(
    c(.2, .1, .15),
    c(.19, .08, .12),
    c(.21, .11, .16),
    c(.22, .09, .14),
    c(.18, .12, .18),
    c(1.2, .1, .15),
    c(.2, .6, -.1),
    c(NA, .1, .15)
  )
  ok <- valid_ratios(x)
  stopifnot(identical(ok, c(rep(TRUE, 5L), rep(FALSE, 3L))))
  boundary <- rbind(
    c(.6, .1, .15),
    c(.6, .2, .15),
    c(.6, .2 - 5e-13, .15),
    c(.6, .2 - 1e-8, .15),
    c(.8, 0, .2)
  )
  stopifnot(
    identical(valid_ratios(boundary), c(FALSE, TRUE, TRUE, FALSE, FALSE)),
    identical(valid_ratios(boundary), !nzchar(apply(boundary, 1L, lm_ratio_issue)))
  )
  expected <- stats::cov(x[2:5, , drop = FALSE])
  stopifnot(
    isTRUE(all.equal(projection_ratio_covariance(x), expected, tolerance = 1e-12)),
    all(is.na(projection_ratio_covariance(x, c(TRUE, TRUE, TRUE, TRUE, FALSE, TRUE, TRUE, TRUE))))
  )
  # Coefficient/residual vectors need not themselves satisfy ratio bounds;
  # the mask comes from the corresponding transferred ratio triplet.
  beta <- 10 * x[-1L, , drop = FALSE]
  stopifnot(isTRUE(all.equal(
    covariance_of_draws(beta, ok[-1L]),
    stats::cov(beta[1:4, , drop = FALSE]),
    tolerance = 1e-12
  )))
  # Regional eligibility must exclude a draw even if invalid members cancel
  # in the regional average. Check the common mask and cross-block identity.
  y <- x
  y[6L, 1L] <- -.8
  y[7L, ] <- c(.2, -.6, .8)
  pooled <- (x + y) / 2
  common <- valid_ratios(x) & valid_ratios(y) & valid_ratios(pooled)
  reg <- audit_regional_covariance(
    list(a = x, b = y),
    c(.5, .5),
    pooled,
    common,
    data.frame(Series = "Synthetic", EndYear = 2000L),
    5L
  )
  stopifnot(
    nrow(reg$checks) == 1L,
    reg$checks$Draws == 4L,
    isTRUE(reg$checks$CovarianceIdentityPass),
    nrow(reg$blocks) == 3L,
    isTRUE(all.equal(projection_ratio_covariance(pooled, common), expected, tolerance = 1e-12))
  )
  message("Admissible bootstrap covariance self-test passed.")
  invisible(TRUE)
}

test_qdm <- function() {
  check_qdm_package()
  obs <- seq(2, 8, length.out = 20)
  fit <- seq(0.18, 1.1, length.out = 20)
  test <- c(rev(seq(0.24, 1.3, length.out = 20)), 0.52)
  # Compare against direct MBC calls for ties, capped ratios and unequal sample lengths.
  a <- rbind(test, test[c(1:9, 9, 11:21)], test * 3)
  b <- rbind(obs, obs[c(1:5, 5, 7:20)], rev(obs))
  m <- rbind(fit, fit[c(1:7, 7, 9:20)], fit)
  expected <- t(vapply(
    1:3,
    function(i) {
      MBC::QDM(b[i, ], m[i, ], a[i, ], ratio = TRUE)$mhat.p
    },
    numeric(ncol(a))
  ))
  check <- function(x, y) stopifnot(isTRUE(all.equal(x, y, tolerance = 1e-12, check.attributes = FALSE)))
  check(qdm_draws(a, b, m), expected)
  check(arrow_qdm_values(test, obs, fit)$Corrected, expected[1, ])
  check(qdm_draw_means(a, b, m), rowMeans(expected))
  check(qdm_values(fit, obs, fit), MBC::QDM(obs, fit, fit, ratio = TRUE)$mhat.p)
  a[2, 21] <- NA_real_
  a[3, 4:21] <- NA_real_
  pad <- qdm_draw_means(a, b, m)
  check(pad[1], mean(expected[1, ]))
  check(pad[2], mean(MBC::QDM(b[2, ], m[2, ], a[2, 1:20], ratio = TRUE)$mhat.p))
  stopifnot(is.na(pad[3]))
  message("MBC::QDM package checks passed (MBC ", utils::packageDescription("MBC")$Version, ").")
  invisible(TRUE)
}

test_transfer <- function() {
  previous <- as.list(transfer_state, all.names = TRUE)
  on.exit(
    {
      rm(list = ls(transfer_state, all.names = TRUE), envir = transfer_state)
      list2env(previous, envir = transfer_state)
    },
    add = TRUE
  )
  required <- c("lmomco", "MASS")
  if (any(!vapply(required, requireNamespace, logical(1), quietly = TRUE))) {
    stop("Install lmomco before running the numerical self-test.")
  }
  years <- 1914:1985
  p <- 80 + 15 * sin(seq_along(years) * .63) + 8 * cos(seq_along(years) * 1.17) + seq_along(years) * .25
  q <- 3 + .015 * p + 1.4 * sin(seq_along(years) * .39)^2 + seq_along(years) * .005
  a <- data.frame(Year = years, Goat = q, P_08_09 = p)
  f <- evaluate_transfer(a, B = 99L, candidates = 199L, seed = 98123L, progress = FALSE)
  transfer_state$fits <- list(`5` = f, `1` = f, `7` = f)
  transfer_state$width <- f$ntrain
  candidate <- f$point$candidates
  best <- candidate$Candidate[which.min(ifelse(candidate$Admissible, candidate$MahalanobisSquared, Inf))]
  stopifnot(
    f$point$selected_index == best,
    identical(as.numeric(f$beta), as.numeric(candidate[best, c("Beta2", "Beta3", "Beta4")])),
    abs(
      f$point$distance - sqrt(stats::mahalanobis(f$point$prediction, f$point$q_late, f$point$metric_cov))
    ) <
      1e-10,
    window_length() == 36L,
    all(is.finite(f$covariance$prediction)),
    isTRUE(all.equal(
      f$covariance$prediction,
      stats::cov(f$prediction_draws[f$diagnostics$AdmissiblePrediction, , drop = FALSE]),
      tolerance = 1e-10
    ))
  )
  beta0 <- regularized_beta(matrix(c(.2, .3, .4), 1), matrix(c(.2, 0, 1e-14), 1), c(.01, .01, .01))
  stopifnot(beta0[1, 2] == 0, abs(beta0[1, 3]) < 1e-10)
  y <- list(anchor = f$test_years, reference = f$test_years, subset = tail(f$test_years, 15L))
  ix <- align_projection_draws(y, 99L, 718L)
  stopifnot(identical(ix$anchor, ix$reference), identical(ix$anchor, f$year_draws$late))
  v <- setNames(q, years)
  anchor <- moments_by_sample_size(samples_by_year(v, ix$anchor))
  stopifnot(
    max(abs(anchor$tau[-1L, ] - f$observed_draws)) < 1e-12,
    identical(as.integer(ix$subset[1L, !is.na(ix$subset[1L, ])]), tail(f$test_years, 15L))
  )
  sample <- matrix(q[seq_len(36L)], nrow = 1L)
  wanted <- as.numeric(lmomco::lmoms(as.numeric(sample), nmom = 4L)$ratios[2:4])
  stopifnot(max(abs(row_lmoments(sample)$tau[1, ] - wanted)) < 1e-12)
  vt_samples <- rbind(p[seq_len(36L)], p[f$train_position_draws[1L, ]])
  vt <- bootstrap_ratio_variances(vt_samples)
  for (i in seq_len(nrow(vt_samples))) {
    stopifnot(max(abs(vt$variance[i, ] - diag(flow_ratio_region(vt_samples[i, ])$cov))) < 1e-10)
  }
  ti <- f$train_indices
  li <- f$test_indices
  ix <- list(train = f$train_position_draws, test = f$test_position_draws)
  bank1 <- training_bootstrap(q[ti], q[li], f$settings$B, f$settings$seed, ix)
  bank2 <- training_bootstrap(q[ti], rev(q[li]) + .2, f$settings$B, f$settings$seed, ix)
  t1 <- training_transfer(p[ti], p[li], bank1$q0, bank1$train, bank1$test, f$settings$lambda)
  t2 <- training_transfer(p[ti], p[li], bank2$q0, bank2$train, bank2$test, f$settings$lambda)
  stopifnot(
    identical(t1$beta, t2$beta),
    identical(t1$predicted, t2$predicted),
    max(abs(t1$beta[1L, ] - f$point$central_beta)) < 1e-10
  )
  keep <- which(t1$admissible[-1L]) + 1L
  stopifnot(
    length(keep) >= 4L,
    isTRUE(all.equal(t1$covariance, stats::cov(t1$predicted[keep, , drop = FALSE]), tolerance = 1e-10))
  )
  message(
    "Independent regularized test self-check passed: exact penalty variance, shared bootstrap years, and no later-discharge leakage."
  )
  message(
    "Regularized tau self-test passed: joint minimum-distance selection, direct bootstrap covariance, near-zero stability, shared observed draws, and 36-season window size."
  )
  invisible(TRUE)
}

# Standalone HTML views of precipitation and L-moment ratios ----

trace_lmrd_viewer <- function(traces, theory, out_html) {
  model <- !traces$Scenario %in% c("observed", "weather")
  ids <- sort(unique(traces$Model[model]), method = "radix")
  seasons <- unique(traces[c("StartYear", "EndYear", "Years")])
  ix <- match(traces$Years, seasons$Years)
  points <- data.frame(
    series = ifelse(model, traces$Model, ifelse(traces$Scenario == "observed", "Creston", "PNWNAmet")),
    scenario = traces$Scenario,
    window = ix - 1L,
    skew = traces$Lskewness,
    cv = traces$LCV,
    kurt = traces$Lkurtosis
  )
  stopifnot(
    setequal(ids, retained_models()),
    all(traces$N == window_length()),
    !anyNA(ix),
    !anyDuplicated(seasons$Years)
  )
  curves <- unique(theory[c("Family", "Lskew", "Lkurt")])
  families <- c("GEV", "GNO", "GPA", "GLO", "PE3")
  curves <- lapply(setNames(families, families), function(f) {
    s <- curves[curves$Family == f, c("Lskew", "Lkurt")]
    unname(as.matrix(s[order(s$Lskew), ]))
  })
  pal <- paper_year_palette(234L)
  json <- jsonlite::toJSON(
    list(models = ids, windows = seasons, points = points, curves = curves, palette = pal),
    dataframe = "rows",
    digits = 13,
    auto_unbox = TRUE,
    na = "null"
  )
  heading <- gsub(
    "{width}",
    window_length(),
    r"---(<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>Rolling L-moment ratio diagrams for Creston precipitation</title>
<style>
*{box-sizing:border-box}body{font:15px/1.45 "LMRoman10","Latin Modern Roman 10","LM Roman 10","Latin Modern Roman","CMU Serif","Computer Modern Roman","Times New Roman",serif;color:#1c3339;margin:0;background:#fafbf9}main{max-width:1190px;margin:auto;padding:25px 30px 35px;background:white;min-height:100vh}h1{font-size:clamp(22px,3vw,33px);margin:0 0 .32em;line-height:1.2}p{margin:.4em 0 .8em}fieldset{border:0;padding:0;margin:0;display:flex;align-items:end;flex-wrap:wrap;gap:12px 24px}label{display:flex;flex-direction:column;gap:3px;font-size:13px;font-weight:600}select{font:inherit;background:white;color:inherit;border:1px solid #9caca8;border-radius:4px;padding:6px 8px}input[type=range]{width:230px;accent-color:#00766c}header,nav{padding-bottom:12px}nav{padding-top:12px;border-top:1px solid #cad6d3}.key{display:flex;flex-wrap:wrap;align-items:center;gap:4px 15px;font-size:12px;color:#344e52;margin:4px 0 7px}.item{display:inline-flex;align-items:center;gap:3px;white-space:nowrap}.item svg{height:16px;width:16px}.bar{display:inline-block;width:125px;height:8px;margin:0 2px}.layout{display:grid;grid-template-columns:1fr 1fr;gap:5px 15px}.chart{width:100%;height:auto;display:block}.chart text{font-family:"LMRoman10","Latin Modern Roman 10","LM Roman 10","Latin Modern Roman","CMU Serif","Computer Modern Roman","Times New Roman",serif}.box{padding:9px 12px;background:#f0f5f3;border-left:3px solid #35837a;font-size:13px;min-height:36px}.fine{font-size:12px;color:#435c60}.range[hidden]{display:none}button{cursor:pointer}@media(max-width:680px){main{padding:15px 8px}.layout{gap:2px 0}.key{gap:4px 9px}fieldset{gap:8px}select{max-width:97vw}}
</style><main><header><h1>August–September precipitation at Creston</h1><p>Rolling L-moment ratios for {width}-season windows. Colour identifies the final season. Select a point to see its values and window dates.</p></header>
<nav aria-label="Plot settings"><fieldset><label>Series<select id="members"><option value="all">Station, PNWNAmet and all candidate GCMs</option><option value="reference">Station and PNWNAmet only</option></select></label>
<label>Windows<select id="period"><option value="all">All end years</option><option value="common">End years shared by every source</option><option value="year">One end year</option></select></label>
<label id="rangebox" class="range" hidden>Year <output id="yearOut"></output><input id="year" aria-label="Year" type="range" min="0" step="1"></label></fieldset></nav>
<div class="key" id="sourcekey"></div><div class="key" id="yearkey"></div><div class="layout" id="panels"></div><div class="key" id="familykey"></div><div id="readout" class="box" aria-live="polite">Select a point for the source, dates and three ratios.</div><p class="fine">The station and PNWNAmet use complete measured seasons. GCM windows match the station through 2023. Later endpoints use {width} consecutive model years. Each column repeats the same two reference records.</p></main><script type="application/json" id="data">)---",
    fixed = TRUE
  )
  body <- r"---(</script><script>
'use strict';
const data=JSON.parse(document.getElementById('data').textContent), get=id=>document.getElementById(id);
const years=[...new Set(data.windows.map(w=>w.EndYear))].sort((a,b)=>a-b);
const observations=['Creston','PNWNAmet'];const fullTitles={Creston:'Creston station',PNWNAmet:'PNWNAmet grid cell'};
const familyInk={GEV:'#A2533C',GNO:'#795496',GPA:'#A07510',GLO:'#477087',PE3:'#647539'};
const shapes=['M0,-3.2L3.2,0L0,3.2L-3.2,0Z','M-2.8,-2.8H2.8V2.8H-2.8Z','M0,-2.6A2.6,2.6 0 1 0 .001,-2.6Z','M0,-3L3,2.5H-3Z','M0,3L3,-2.5H-3Z','M0,-3L3,0L0,3L-3,0Z','M0,-3V3M-3,0H3','M-2.6,-2.6L2.6,2.6M-2.6,2.6L2.6,-2.6','M0,-3V3M-3,0H3M-2.3,-2.3L2.3,2.3M-2.3,2.3L2.3,-2.3','M0,-3L3,2H-3ZM0,3L3,-2H-3Z','M-2.7,-2.7H2.7V2.7H-2.7ZM-2.7,-2.7L2.7,2.7M-2.7,2.7L2.7,-2.7'];
const series=[...observations,...data.models]; const svgNS='http://www.w3.org/2000/svg';
const el=(tag,attrs={})=>{const x=document.createElementNS(svgNS,tag);for(const [k,v] of Object.entries(attrs))x.setAttribute(k,v);return x};
const svgText=(g,text,x,y,options={})=>{const item=el('text',{x,y,fill:'#284147','font-size':12,...options});item.textContent=text;g.append(item);return item};
const colour=y=>data.palette[Math.round((y-years[0])/(years.at(-1)-years[0])*(data.palette.length-1))];
function glyph(name,x,y,color,scale=1.0){const i=series.indexOf(name);const open=i>0;
 return el('path',{d:shapes[i],transform:'translate('+x+' '+y+') scale('+scale+')',fill:open?(i===1?'white':'none'):color,stroke:i===0?'#122e36':color,'stroke-width':i<2?1.1:.88});}
for(const id of data.models)get('members').add(new Option(id+' with references',id));
get('year').max=years.length-1;get('year').value=years.indexOf(2023);
function keys(){
 const selected=get('members').value; get('sourcekey').replaceChildren();
 for(const id of series.filter(id=>observations.includes(id)||selected==='all'||selected===id)){
 const span=document.createElement('span');span.className='item';const ico=el('svg',{viewBox:'-6 -6 12 12'});ico.append(glyph(id,0,0,'#4c7171',1.15));span.append(ico,document.createTextNode(fullTitles[id]||id));get('sourcekey').append(span);}
}
const bar=document.createElement('span');bar.className='bar';bar.style.background='linear-gradient(to right,'+data.palette.filter((_,i)=>i%8===0).join(',')+')';get('yearkey').append('Year   '+years[0],bar,''+years.at(-1));
for(const [name,ink] of Object.entries(familyInk)){const it=document.createElement('span');it.style.color=ink;it.textContent='━ '+name;get('familykey').append(it);}
const commonSets={};for(const p of data.points){const y=data.windows[p.window].EndYear;(commonSets[y]??=new Set()).add(p.scenario+':'+p.series);}
const scenarios=['ssp245','ssp585'];const dims={cv:[.18,.42,.05],kurt:[-.025,.31,.05],skew:[-.065,.38,.05]};
const scLabel={ssp245:'SSP2–4.5',ssp585:'SSP5–8.5'};
function pointText(p){const w=data.windows[p.window];return (fullTitles[p.series]||p.series)+(scLabel[p.scenario]?' · '+scLabel[p.scenario]:'')+'   |   '+w.StartYear+'–'+w.EndYear+' ('+w.Years.split(' ').length+' complete seasons)   |   L-CV '+p.cv.toFixed(3)+' · L-skewness '+p.skew.toFixed(3)+' · L-kurtosis '+p.kurt.toFixed(3);}
function draw(){
 const selected=get('members').value,mode=get('period').value,yr=years[+get('year').value];
 get('rangebox').hidden=mode!=='year';get('yearOut').textContent=yr;keys();get('panels').replaceChildren();
 get('readout').textContent='Select a point for the source, dates and three ratios.';
 for(const field of ['cv','kurt']) for(const sc of scenarios){const g=el('svg',{class:'chart',viewBox:'0 0 510 287',role:'group','aria-label':scLabel[sc]+' '+field});get('panels').append(g);
 const x0=60,x1=494,y0=37,y1=235,xrange=dims.skew,ylim=dims[field];
 const X=v=>x0+(v-xrange[0])/(xrange[1]-xrange[0])*(x1-x0),Y=v=>y1-(v-ylim[0])/(ylim[1]-ylim[0])*(y1-y0);
 const line=(xa,ya,xb,yb,c)=>g.append(el('line',{x1:xa,y1:ya,x2:xb,y2:yb,stroke:c}));
 const label=field==='cv'?'L-CV':'L-kurtosis';
 svgText(g,scLabel[sc]+'   ·   '+label+' and L-skewness',x0,20,{'font-size':15,'font-weight':650});
 for(let k=Math.ceil(ylim[0]/ylim[2]);k*ylim[2]<ylim[1]+1e-10;k++){const v=k*ylim[2];line(x0,Y(v),x1,Y(v),'#e1e8e6');svgText(g,v.toFixed(2),x0-6,Y(v)+4,{'text-anchor':'end','font-size':10});}
 line(x0,y0,x0,y1,'#9dadaa');line(x0,y1,x1,y1,'#9dadaa');
 for(let k=Math.ceil(xrange[0]/xrange[2]);k*xrange[2]<xrange[1];k++){const v=k*xrange[2];svgText(g,v.toFixed(2),X(v),y1+17,{'text-anchor':'middle','font-size':10});}
 svgText(g,'L-skewness',(x0+x1)/2,276,{'text-anchor':'middle'});svgText(g,label,0,0,{transform:'translate(16 '+((y0+y1)/2)+') rotate(-90)','text-anchor':'middle'});
 const key='clip-'+sc+field,defs=el('defs'),clip=el('clipPath',{id:key});clip.append(el('rect',{x:x0,y:y0,width:x1-x0,height:y1-y0}));defs.append(clip);g.append(defs);const layer=el('g',{'clip-path':'url(#'+key+')'});g.append(layer);
 if(field==='kurt') for(const [f,pts] of Object.entries(data.curves)){const path=pts.map((p,i)=>(i?'L':'M')+X(p[0]).toFixed(2)+','+Y(p[1]).toFixed(2)).join(' ');layer.append(el('path',{d:path,fill:'none',stroke:familyInk[f],'stroke-width':1.3}));}
 const chosen=data.points.filter(p=>{const y=data.windows[p.window].EndYear;
 return (observations.includes(p.series)||(p.scenario===sc&&(selected==='all'||selected===p.series)))&&
 (mode==='common'?commonSets[y].size===(2+2*data.models.length):mode==='year'?y===yr:true);}).sort((a,b)=>+observations.includes(a.series)-(+observations.includes(b.series))||(a.series==='Creston')-(b.series==='Creston'));
 for(const p of chosen){const obs=observations.includes(p.series),w=data.windows[p.window],item=glyph(p.series,X(p.skew),Y(p[field]),colour(w.EndYear),obs?1.38:mode==='year'?1.3:.85);
 item.setAttribute('opacity',obs||mode==='year'?1:selected==='all'?.53:.9);const title=el('title');title.textContent=pointText(p);item.append(title);item.addEventListener('click',()=>{get('readout').textContent=pointText(p)+'   |   Years: '+w.Years});layer.append(item);}
 }
}
get('period').onchange=draw;get('members').onchange=draw;get('year').oninput=draw;draw();
</script></html>)---"
  writeLines(enc2utf8(c(heading, as.character(json), body)), out_html, useBytes = TRUE)
  invisible(out_html)
}

precip_holdout_viewer <- function(analysis, theory, out_html) {
  score <- analysis$scores
  required <- c(
    "Series",
    "Source",
    "Model",
    "Scenario",
    "First",
    "Last",
    "N",
    "LCV",
    "Lskew",
    "Lkurt",
    "Cov22",
    "Cov23",
    "Cov24",
    "Cov33",
    "Cov34",
    "Cov44",
    "J50",
    "J95",
    "D"
  )
  rows <- score[required]
  stopifnot(
    !anyNA(rows),
    !anyDuplicated(rows$Series),
    all(rows$N == window_length()),
    sum(rows$Series == "Observed") == 1L,
    sum(rows$Series == "Baseline") == 1L,
    sum(rows$Series == "Weather") == 1L,
    sum(rows$Source == "GCM") == 2L * length(retained_models())
  )
  annual <- analysis$annual
  years <- lapply(c("Baseline", "Observed"), function(id) {
    sort(unique(annual$Year[annual$Series == id]))
  })
  names(years) <- c("early", "late")
  stopifnot(
    length(years$early) == window_length(),
    length(years$late) == window_length(),
    !length(intersect(years$early, years$late))
  )
  roles <- ifelse(rows$Source == "GCM", "model", tolower(rows$Series))
  styles <- orb_style(roles, rows$Model, rows$Scenario)
  styles$Series <- rows$Series
  colours <- theory_surface_style$colours
  curves <- lapply(names(colours), function(f) {
    z <- unique(theory[theory$Family == f, c("Lskew", "Lkurt")])
    z <- z[order(z$Lskew), , drop = FALSE]
    stopifnot(nrow(z) > 20L)
    list(name = f, colour = unname(colours[f]), curve = unname(as.matrix(z)))
  })
  payload <- jsonlite::toJSON(
    list(
      regions = rows,
      years = years,
      styles = styles,
      surfaceAlpha = theory_surface_style$alpha,
      radii = as.list(setNames(sqrt(stats::qchisq(c(.50, .95), df = 3)), c("50", "95"))),
      theory = curves
    ),
    digits = 12,
    auto_unbox = TRUE,
    na = "null"
  )
  html <- r"---(<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>Historical comparison of August–September precipitation at Creston</title><style>
*{box-sizing:border-box}body{font:15px/1.48 "LMRoman10","Latin Modern Roman 10","LM Roman 10","Latin Modern Roman","CMU Serif","Computer Modern Roman","Times New Roman",serif;color:#182f3a;margin:0;background:#fbfcfc}main{margin:0 auto;max-width:1480px;padding:22px clamp(16px,3vw,48px) 36px}h1{font-size:clamp(24px,3.3vw,38px);line-height:1.15;letter-spacing:-.035em;margin:0 0 7px}p{margin:5px 0;color:#465e67}form{display:flex;flex-wrap:wrap;align-items:end;gap:8px 14px;padding:14px 0;border-block:1px solid #d7e0e2;margin:16px 0 9px}label{font-size:12px;color:#425b66;font-weight:650}select,button{font:14px/1.2 system-ui;color:#182f3a;border:1px solid #b9c8cc;background:white;border-radius:5px;padding:7px 9px}select{display:block;margin-top:3px}button{cursor:pointer;white-space:nowrap}label.check{align-self:center;display:flex;align-items:center;gap:5px}select:disabled{opacity:.55}.panelGrid{display:grid;grid-template-columns:repeat(auto-fit,minmax(min(100%,445px),1fr));gap:12px}.panel{background:white;border:1px solid #dce5e6;border-radius:5px;padding:10px 10px 0;min-width:0}.panel h2{margin:0 6px;font-size:17px}.panel p{font-size:13px;margin:1px 6px}.panel canvas{width:100%;display:block;aspect-ratio:1.52;touch-action:none;cursor:grab;outline-offset:-2px}.panel canvas:active{cursor:grabbing}#legend,#families{display:flex;gap:5px 16px;flex-wrap:wrap;margin:5px 0 10px;font-size:12px}.sw{width:11px;height:11px;display:inline-block;border-radius:50%;margin-right:5px;vertical-align:-1px}.diamond{border-radius:1px;transform:rotate(45deg);width:9px;height:9px;margin-right:7px}.square{border-radius:1px}.symbol{white-space:nowrap}#guide{font-size:13px;color:#536871;margin:3px 0 8px}.seasonLedger{margin:8px 0 12px;font-size:13px}summary{cursor:pointer;color:#2a5968;font-weight:600}.numbers{overflow:auto}table{border-collapse:collapse;font-size:13px;white-space:nowrap}th,td{padding:4px 12px;text-align:right;border-bottom:1px solid #e3e9e9;font-variant-numeric:tabular-nums}th:first-child,td:first-child{text-align:left}details p{max-width:100ch;font-variant-numeric:tabular-nums}

.scored{margin:17px 0 5px}.scored h2{font-size:19px;margin:0}.scored p{font-size:13px;margin:2px 0 8px}.scoreGrid{max-width:1020px;width:100%}.scoreGrid .arch{background:#edf3f3;text-align:center}.scoreGrid th:nth-child(2),.scoreGrid td:nth-child(2),.scoreGrid .divider{border-left:1px solid #d9e3e3}.scoreGrid td{padding:5px 10px}.scoreGrid .metric{text-align:right;color:#254552}.pick{font-weight:600;color:#224952;border:0;background:transparent;text-align:left;padding:1px 0;font-size:13px}.pick:hover{text-decoration:underline}.scoreGrid tr.active{background:#eaf1f2}.quiet{color:#7f9195}#readout{font-size:14px;color:#273f45;font-weight:650}.sw.earlyMark{border-radius:1px}.sw.lateMark{width:9px;height:9px;transform:rotate(45deg);border-radius:1px}.sw.sharedMark{border-radius:0 8px}.sw.faint{opacity:.65}#legend{font-size:13px;margin:7px 0 5px}.panelGrid{grid-template-columns:repeat(2,minmax(0,1fr))}.panel canvas{height:auto}#scores tfoot td{white-space:normal}.desc{margin-top:8px;font-size:13px;color:#415e66}#families{margin-top:6px}.panel{overflow:hidden}@media(max-width:780px){.panelGrid{grid-template-columns:1fr}}
#dates{font-size:14px;margin:7px 0} .scoreGrid{width:auto;min-width:min(100%,790px)} .panel h2{font-weight:650} .panel{padding-top:12px} .check input:disabled{opacity:.5} .check:has(input:disabled){color:#849199} .swatch-table{display:inline-block;width:9px;height:9px;margin-right:7px;border-radius:50%} .legendTarget{width:11px;height:11px;transform:rotate(45deg);border-radius:0}.scoreGrid .same{text-align:center;color:#385960} body{background:#f9fbfb}
</style></head><body><main><h1>August–September precipitation at Creston</h1>
<p>How closely do early station observations, PNWNAmet and historical climate simulations reproduce the late observed distribution?</p>
<p id="dates"></p>
<form onsubmit="return false"><label>Compare with late Creston<select id="model"></select></label><label>CMIP6 scenario<select id="scenario"><option value="both">Both scenarios</option><option value="ssp245">SSP2-4.5</option><option value="ssp585">SSP5-8.5</option></select></label><label class="check"><input type="checkbox" id="intersect" checked> Shade shared volume for a selected pair</label><label class="check"><input type="checkbox" id="planes" checked> Theory surfaces</label><button type="button" id="reset">Reset rotation</button></form>
<p id="readout"></p><div id="legend"></div><div id="panels" class="panelGrid"></div><p id="guide">Drag a panel or use the arrow keys to rotate all views together. Each marker gives the centre of its confidence ellipsoid. Fainter arcs show the far side of each ring.</p><div id="families"></div>
<section class="scored"><h2>Agreement with the late observed target</h2><p>Select a bar to isolate a comparison.</p><div id="scores" class="scoreBars"></div></section>
<details class="seasonLedger"><summary>Calendar years used</summary><p id="ledger"></p></details>
<details><summary>Centres of the displayed ellipsoids</summary><div class="numbers"><table><thead><tr><th>Source</th><th>Scenario</th><th>Years</th><th>L-CV</th><th>L-skewness</th><th>L-kurtosis</th></tr></thead><tbody id="numbers"></tbody></table></div></details>
</main><script type="application/json" id="payload">__PAYLOAD__</script><script>
'use strict';
const payload=JSON.parse(document.getElementById('payload').textContent);
const el=id=>document.getElementById(id);
const q95=payload.radii['95'];
const fields=['LCV','Lskew','Lkurt'],axisNames=['L-CV','L-skewness','L-kurtosis'];
const sourceName=id=>({Observed:'Late Creston station',Baseline:'Early Creston station',Weather:'PNWNAmet grid'}[id]||id);
const displayID=r=>r.Source==='GCM'?r.Model:r.Series;
const scenName=id=>({ssp245:'SSP2-4.5',ssp585:'SSP5-8.5'}[id]||'');
const styles=new Map(payload.styles.map(s=>[s.Series,s]));
const styleOf=r=>styles.get(r.Series);
const members=[...new Set(payload.regions.filter(r=>r.Source==='GCM').map(r=>r.Model))].sort();
function exampleStyle(id,scenario){
 const r=payload.regions.find(r=>displayID(r)===id&&(!scenario||r.Scenario===scenario));
 return styleOf(r);
}
const defaultCamera=[1.21,.34];let az=defaultCamera[0],elev=defaultCamera[1];
let scene=[],limits=[],drag=null,raf=0;
const dot=(a,b)=>a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
const mul=(A,v)=>A.map(r=>dot(r,v));
const cov=r=>[[r.Cov22,r.Cov23,r.Cov24],[r.Cov23,r.Cov33,r.Cov34],[r.Cov24,r.Cov34,r.Cov44]];
function camera(){
 const a=Math.cos(az),b=Math.sin(az),s=Math.sin(elev),c=Math.cos(elev);
 return [[a,b,0],[b*s,-a*s,c],[-b*c,a*c,s]];
}
function regionLimits(rows){
 const lo=[Infinity,Infinity,Infinity],hi=lo.map(()=>-Infinity);
 for(const r of rows)fields.forEach((k,j)=>{const half=q95*Math.sqrt(r[['Cov22','Cov33','Cov44'][j]]);
 lo[j]=Math.min(lo[j],r[k]-half);hi[j]=Math.max(hi[j],r[k]+half)});
 return lo.map((low,j)=>{let high=hi[j];
 const margin=(high-low)*.05;return [low-margin,high+margin]});
}
function options(elm,choices,selected){
 elm.textContent='';elm.append(...choices.map(([val,name])=>{const x=document.createElement('option');x.value=val;x.textContent=name;return x}));
 elm.value=choices.some(([val])=>val===selected)?selected:choices[0][0];
}
const axesTicks=r=>{
 const target=(r[1]-r[0])/4, ten=Math.pow(10,Math.floor(Math.log10(target)));
 const h=[1,2,2.5,5,10].map(x=>x*ten).find(x=>x>=target);
 const a=[];for(let j=Math.ceil(r[0]/h);j<=Math.floor(r[1]/h);j++)a.push(j*h);
 return a;
};
function rgb(hex){return [1,3,5].map(i=>parseInt(hex.slice(i,i+2),16))}
function swatch(id,colour,kind){return '<span class="symbol"><i class="sw '+kind+'" style="background:'+colour+'"></i>'+id+'</span>'}
function yearText(y){return y[0]+'–'+y[y.length-1]+' · '+y.length+' seasons'}

const memberNumber=id=>members.indexOf(id)+1;
function centrePath(pch,rad){
 const path=new Path2D();
 if(pch===23){path.moveTo(0,-rad);path.lineTo(rad,0);path.lineTo(0,rad);path.lineTo(-rad,0);path.closePath()}
 else if(pch===24){path.moveTo(0,-rad);path.lineTo(rad*.94,rad*.75);path.lineTo(-rad*.94,rad*.75);path.closePath()}
 else if(pch===22)path.rect(-rad*.78,-rad*.78,rad*1.56,rad*1.56);
 else path.arc(0,0,rad,0,2*Math.PI);
 return path;
}
function markerKey(label,style){
 const s=style,fill=s.pch===1?'none':s.marker_bg;
 const shape=s.pch===23?'<polygon points="6,1 11,6 6,11 1,6"/>':
  s.pch===24?'<polygon points="6,1 11,10 1,10"/>':
  s.pch===22?'<rect x="2" y="2" width="8" height="8"/>':
  '<circle cx="6" cy="6" r="'+(s.pch===16?'3':'4')+'"/>';
 return '<span class="symbol"><svg aria-hidden="true" width="12" height="12" viewBox="0 0 12 12" style="vertical-align:-1px;margin-right:5px" fill="'+fill+'" stroke="'+s.marker_col+'" stroke-width="1">'+shape+'</svg>'+label+'</span>';
}
const pct=v=>v>0&&v<.05?'&lt;0.1%':v.toFixed(1)+'%';
function scoreTable(scenarios,selected){
 const ids=['Baseline','Weather',...members];
 const metrics=[['J50','J50 (%)',100],['J95','J95 (%)',100],['D','D',Math.max(1,...payload.regions.map(r=>r.D))]];
 const root=el('scores');root.replaceChildren();
 const ns='http://www.w3.org/2000/svg';
 const add=(parent,tag,attr,txt)=>{const n=document.createElementNS(ns,tag);for(const [k,v] of Object.entries(attr))n.setAttribute(k,v);if(txt!==undefined)n.textContent=txt;parent.appendChild(n);return n};
 const W=880,H=56+ids.length*31;
 for(const arch of scenarios){
   const svg=add(root,'svg',{viewBox:`0 0 ${W} ${H}`,role:'img','aria-label':scenName(arch)+' agreement scores',style:'display:block;width:100%;max-width:950px;height:auto;margin:4px 0 12px'});
   add(svg,'text',{x:5,y:16,'font-size':14,'font-weight':600},scenName(arch));
   for(let k=0;k<metrics.length;k++){
     const [key,label,cap]=metrics[k],x=205+k*223;
     add(svg,'text',{x:x+92,y:19,'text-anchor':'middle','font-size':12},label);
     for(const t of [0,cap])add(svg,'text',{x:x+t/cap*180,y:36,'text-anchor':'middle','font-size':10,fill:'#555'},Number(t.toFixed(2)));
   }
   ids.forEach((id,i)=>{
     const r=payload.regions.find(r=>displayID(r)===id&&(r.Source!=='GCM'||r.Scenario===arch));
     const y=50+i*31,group=add(svg,'g',{style:'cursor:pointer',tabindex:0,role:'button','aria-label':sourceName(id)});
     if(id===selected)add(group,'rect',{x:0,y:y-9,width:W,height:28,fill:'#edf0f1'});
     add(group,'text',{x:5,y:y+9,'font-size':12},sourceName(id));
     for(let k=0;k<metrics.length;k++){
       const [key,label,cap]=metrics[k],x=205+k*223,v=r[key],colour=styleOf(r).ink;
       add(group,'line',{x1:x,x2:x+180,y1:y+6,y2:y+6,stroke:'#ddd'});
       if(v>0)add(group,'rect',{x,y:y+1,width:180*v/cap,height:10,fill:colour});
       else add(group,'circle',{cx:x,cy:y+6,r:2,fill:colour});
       add(group,'title',{},label+': '+v.toFixed(3));
     }
     const select=()=>{el('model').value=id;refresh();el('panels').scrollIntoView({block:'start'})};
     group.addEventListener('click',select);group.addEventListener('keydown',e=>{if(e.key==='Enter'||e.key===' '){e.preventDefault();select()}});
   });
 }
}
function refresh(){
 const select=el('model').value, arch=el('scenario').value,scenarios=arch==='both'?['ssp245','ssp585']:[arch];
 const multi=select==='all';
 const modelVisible=multi||members.includes(select);
 const visible=payload.regions.filter(r=>(multi||r.Series==='Observed'||displayID(r)===select)&&(r.Source!=='GCM'||scenarios.includes(r.Scenario)));
 el('intersect').disabled=multi;
 const early=payload.years.early,late=payload.years.late;
 const missing=[];for(let y=late[0];y<=late[late.length-1];y++)if(!late.includes(y))missing.push(y);
 el('ledger').textContent='Early observed baseline ('+early.length+'): '+early.join(', ')+'. Late observed target and every PNWNAmet and GCM comparison ('+late.length+'): '+late.join(', ')+'.';
 el('dates').textContent='Observed baseline '+yearText(early)+'   /   Observed target, PNWNAmet and each model '+yearText(late)+'.'+(missing.length?' Incomplete station seasons excluded from every late series: '+missing.join(', ')+'.':'');
 const keys=[markerKey('Late observed target',exampleStyle('Observed'))];
 if(multi||select==='Baseline')keys.push(markerKey('Early observed baseline',exampleStyle('Baseline')));
 if(multi||select==='Weather')keys.push(markerKey('PNWNAmet',exampleStyle('Weather')));
 if(modelVisible){
   const member=members.includes(select)?select:members[0];
   for(const sc of scenarios){
     let marker=exampleStyle(member,sc);
     if(multi)marker={...marker,marker_bg:'#52646b',marker_col:'#52646b'};
     keys.push(markerKey((multi?'':member+' · ')+scenName(sc),marker));
   }
 }
 if(!multi&&el('intersect').checked)keys.push(swatch('Shared volume','#91619d','sharedMark'));
 el('legend').innerHTML=keys.join('');
 el('families').innerHTML=el('planes').checked?'Theoretical distributions &nbsp; '+payload.theory.map(x=>swatch(x.name,x.colour,'square faint')).join(''):'';
 if(multi){
   el('readout').textContent='All comparisons use the same late observed target. The numbered GCM centres correspond to the table below.';
 }else{
   el('readout').innerHTML=visible.filter(r=>r.Series!=='Observed').map(r=>(r.Source==='GCM'?scenName(r.Scenario)+' · ':'')+sourceName(displayID(r))+' versus late Creston &nbsp; | &nbsp; 50% Jaccard '+pct(r.J50)+' &nbsp; · &nbsp; 95% Jaccard '+pct(r.J95)+' &nbsp; · &nbsp; D '+r.D.toFixed(3)).join('<br>');
 }
 limits=regionLimits(payload.regions);el('panels').textContent='';scene=[];
 for(const sc of (modelVisible?scenarios:['']))for(const level of ['50','95']){
   const rows=visible.filter(r=>r.Source!=='GCM'||r.Scenario===sc);
   const panel=document.createElement('section');panel.className='panel';
   const title=document.createElement('h2');title.textContent=(sc?scenName(sc)+' · ':'')+level+'% joint ellipsoids';
   const desc=document.createElement('p');desc.textContent=multi?'Observed target, early baseline, PNWNAmet and all candidate GCMs':sourceName(select)+' and late Creston';
   const canvas=document.createElement('canvas');canvas.tabIndex=0;canvas.setAttribute('aria-label',title.textContent+' for '+desc.textContent+'. Use arrow keys to rotate.');
   panel.append(title,desc,canvas);el('panels').append(panel);scene.push({canvas,rows,multi,level});interact(canvas);
 }
 scoreTable(scenarios,select);
 el('numbers').innerHTML=visible.map(r=>'<tr><td>'+sourceName(displayID(r))+'</td><td>'+(scenName(r.Scenario)||'—')+'</td><td>'+r.First+'–'+r.Last+'</td>'+fields.map(k=>'<td>'+r[k].toFixed(3)+'</td>').join('')+'</tr>').join('');
 schedule();
}
function schedule(){if(!raf)raf=requestAnimationFrame(()=>{raf=0;for(const view of scene)draw(view)})}
function rotate(dx,dy){az+=dx;elev=Math.max(-1.13,Math.min(1.13,elev+dy));schedule()}
function interact(canvas){
 canvas.onpointerdown=e=>{drag=[e.clientX,e.clientY];canvas.setPointerCapture(e.pointerId)};
 canvas.onpointermove=e=>{if(!drag)return;rotate((e.clientX-drag[0])*.009,(e.clientY-drag[1])*.008);drag=[e.clientX,e.clientY]};
 canvas.onpointerup=canvas.onpointercancel=()=>{drag=null};
 canvas.onkeydown=e=>{const steps={ArrowLeft:[-.11,0],ArrowRight:[.11,0],ArrowUp:[0,.09],ArrowDown:[0,-.09]};
 if(steps[e.key]){e.preventDefault();rotate(...steps[e.key])}};
}
function draw({canvas,rows,multi,level}){
 const width=Math.max(350,Math.min(920,Math.round(canvas.clientWidth||720)));
 const height=Math.round(width/1.52);canvas.width=width;canvas.height=height;
 const ctx=canvas.getContext('2d',{willReadFrequently:true});if(!ctx)return;
 ctx.fillStyle='white';ctx.fillRect(0,0,width,height);
 const basis=camera(),span=limits.map(x=>x[1]-x[0]),mid=limits.map(x=>(x[0]+x[1])/2);
 const matrix=basis.map(row=>row.map((x,j)=>x/span[j]));
 const fullW=basis[0].reduce((s,v)=>s+Math.abs(v),0),fullH=basis[1].reduce((s,v)=>s+Math.abs(v),0);
 const fit=Math.min((width-112)/fullW,(height-75)/fullH),cx=width/2,cy=(height-7)/2;
 const q=v=>mul(matrix,v.map((x,j)=>x-mid[j]));
 const screen=qv=>[cx+fit*qv[0],cy-fit*qv[1]];
 const project=v=>screen(q(v));
 function line(a,b,colour,w){ctx.beginPath();ctx.moveTo(...a);ctx.lineTo(...b);ctx.strokeStyle=colour;ctx.lineWidth=w;ctx.stroke()}
 function tx(s,x,y,size,col,align='center',bold=false){ctx.font=(bold?'600 ':'')+size+'px "LMRoman10","Latin Modern Roman 10","LM Roman 10","Latin Modern Roman","CMU Serif","Computer Modern Roman","Times New Roman",serif';ctx.fillStyle=col;ctx.textAlign=align;ctx.fillText(s,x,y)}
 function corner(bits){return limits.map((x,j)=>x[bits[j]])}
 const points=[],edges=[];
 for(let i=0;i<8;i++){const b=[i&1,(i>>1)&1,(i>>2)&1];points[i]=corner(b);
   for(let j=0;j<3;j++)if(b[j]===0)edges.push([i,i+(1<<j),j]);
 }
 for(const [a,b] of edges)line(project(points[a]),project(points[b]),'#dce5e6',.85);
 const ground=[limits[0][0],limits[1][0],limits[2][0]];
 for(let j=0;j<2;j++)for(const v of axesTicks(limits[j])){
   const u=ground.slice();u[j]=v;const t=u.slice();t[1-j]=limits[1-j][1];line(project(u),project(t),'#edf1f2',.7);
 }
 function axis(i){
   let candidates=edges.filter(edge=>edge[2]===i);
   let best=candidates[0],maxScore=-Infinity;
   for(const e of candidates){const a=project(points[e[0]]),b=project(points[e[1]]);
     const dx=(a[0]+b[0])/2-cx,dy=(a[1]+b[1])/2-cy;
     const score=i===2?-dx*1.5+dy*.12:dy+(i===0?1:-1)*dx*.25;
     if(score>maxScore){maxScore=score;best=e}
   }
   const endpoint=points[best[0]].slice(),aa=project(endpoint),bb=project(points[best[1]]);
   const mx=(aa[0]+bb[0])/2,my=(aa[1]+bb[1])/2,dx=bb[0]-aa[0],dy=bb[1]-aa[1];
   let nx=-dy,ny=dx,n=Math.hypot(nx,ny);nx/=n;ny/=n;
   if(nx*(mx-cx)+ny*(my-cy)<0){nx=-nx;ny=-ny}
   line(aa,bb,'#84979e',1.05);
   for(const v of axesTicks(limits[i])){const p=endpoint.slice();p[i]=v;const pos=project(p);
     const abs=Math.abs(v)<1e-10?0:v;const precision=span[i]<.12?3:2;
     tx(abs.toFixed(precision),pos[0]+nx*14,pos[1]+ny*14+3,10,'#52646b')}
   ctx.save();ctx.translate(mx+nx*30,my+ny*30);let angle=Math.atan2(dy,dx);
   if(angle>Math.PI/2)angle-=Math.PI;if(angle< -Math.PI/2)angle+=Math.PI;ctx.rotate(angle);
   tx(axisNames[i],0,3,11,'#294651','center',true);ctx.restore();
 }
 if(el('planes').checked){
   // Family loci extend across L-CV. Clip the polygons to the displayed skew and kurtosis range.
   function clip(poly,k,bound,above){let result=[];if(!poly.length)return result;
     let a=poly[poly.length-1],inA=above?a[k]>=bound:a[k]<=bound;
     for(const b of poly){const inB=above?b[k]>=bound:b[k]<=bound;
      if(inA!==inB){const f=(bound-a[k])/(b[k]-a[k]);result.push(a.map((v,j)=>v+(b[j]-v)*f))}
      if(inB)result.push(b);a=b;inA=inB}return result}
   for(const f of payload.theory){
     const xy=f.curve,co=rgb(f.colour);ctx.fillStyle='rgba('+co.join(',')+','+payload.surfaceAlpha+')';
     // Batch the strips into one fill to avoid repeatedly painting chart seams.
     ctx.beginPath();
     for(let i=1;i<xy.length;i++){
       if(xy[i][0]<limits[1][0]||xy[i-1][0]>limits[1][1])continue;
       let poly=[[limits[0][0],...xy[i-1]],[limits[0][1],...xy[i-1]],[limits[0][1],...xy[i]],[limits[0][0],...xy[i]]];
       for(let k=1;k<=2;k++){poly=clip(poly,k,limits[k][0],true);poly=clip(poly,k,limits[k][1],false)}
       poly.forEach((p,j)=>{const s=project(p);if(j===0)ctx.moveTo(...s);else ctx.lineTo(...s)});if(poly.length)ctx.closePath();
     }
     ctx.fill();
   }
 }
 const buffer=ctx.getImageData(0,0,width,height),pix=buffer.data,hits=new Array(width*height);
 const radius=payload.radii[level],rims=[];
 const unit=v=>{const n=Math.hypot(...v);return v.map(x=>x/n)};
 const cross=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]];
 const light=unit([-.56,.68,.47]),halfLight=unit([light[0],light[1],light[2]+1]);
 for(const r of rows){
   const cc=cov(r),c=q(fields.map(k=>r[k])),sc=screen(c),projected=matrix.map(row=>matrix.map(w=>dot(row,mul(cc,w))*radius*radius));
   const [[xx,xy,xz],[,yy,yz],[,,zz]]=projected,det=xx*yy-xy*xy;
   if(det<=0)continue;
   const ax=(xz*yy-yz*xy)/det,ay=(yz*xx-xz*xy)/det;
   const thick=Math.sqrt(Math.max(0,zz-ax*xz-ay*yz));
   const style=styleOf(r), pigment=rgb(style.fill);
   const measured=style.role==='observed', reference=style.role!=='model';
   const rx=fit*Math.sqrt(xx),ry=fit*Math.sqrt(yy);
   const diagDiff=Math.hypot(xx-yy,2*xy),lambda=(xx+yy+diagDiff)/2;
   // The shared figure shader combines a physical surface normal with a softer
   // unit-sphere light, keeping curvature visible for thin, tilted regions.
   const L00=Math.sqrt(cc[0][0]),L10=cc[1][0]/L00,L20=cc[2][0]/L00;
   const L11=Math.sqrt(cc[1][1]-L10*L10),L21=(cc[2][1]-L20*L10)/L11;
   const L22=Math.sqrt(cc[2][2]-L20*L20-L21*L21);
   const M=matrix.map(m=>[m[0]*L00+m[1]*L10+m[2]*L20,m[1]*L11+m[2]*L21,m[2]*L22]);
   const right=unit(M[0]),up=unit(M[1].map((v,j)=>v-dot(M[1],right)*right[j]));
   let toward=unit(cross(M[0],M[1]));
   if(dot(toward,M[2])<0)toward=toward.map(x=>-x);
   rims.push({style,sc,M,toward,rx:fit*Math.sqrt(lambda),ry:fit*Math.sqrt(det/lambda),
              rotation:.5*Math.atan2(-2*xy,xx-yy)});
   const soft=unit(right.map((v,j)=>-.48*v+.55*up[j]+.69*toward[j]));
   function sphereLight(d){
     // Express a unit-sphere dot product in camera coordinates once per shell.
     const w2=d[2]/L22,w1=(d[1]-L21*w2)/L11,w0=(d[0]-L10*w1-L20*w2)/L00;
     return mul(basis,[w0,w1,w2].map((w,j)=>w*span[j]/radius));
   }
   const softCam=sphereLight(soft),softHalfCam=sphereLight(unit(soft.map((v,j)=>v+toward[j])));
   for(let sy=Math.max(0,Math.floor(sc[1]-ry));sy<=Math.min(height-1,Math.ceil(sc[1]+ry));sy++){
     const y=(sc[1]-sy-.5)/fit;
     for(let sx=Math.max(0,Math.floor(sc[0]-rx));sx<=Math.min(width-1,Math.ceil(sc[0]+rx));sx++){
       const x=(sx+.5-sc[0])/fit,u=(yy*x-xy*y)/det,v=(xx*y-xy*x)/det;
       const h=1-x*u-y*v;if(h<=0)continue;
       const z=Math.sqrt(h),nx=thick*u/z-ax,ny=thick*v/z-ay,n=Math.hypot(nx,ny,1);
       const front=ax*x+ay*y+thick*z,back=ax*x+ay*y-thick*z;
       const lit=Math.max(0,(nx*light[0]+ny*light[1]+light[2])/n);
       const softLit=Math.max(0,x*softCam[0]+y*softCam[1]+front*softCam[2]);
       const illumination=.42*lit+.58*softLit;
       const shine=.26*Math.max(0,(nx*halfLight[0]+ny*halfLight[1]+halfLight[2])/n)**20+
                   .74*Math.max(0,x*softHalfCam[0]+y*softHalfCam[1]+front*softHalfCam[2])**13;
       const edge=.65*(1-1/n)**2+.35*(1-z)**2,reflected=Math.min(.93,.04+.15*illumination+.67*shine);
       const opacity=measured?.65+.24*z+.06*edge:reference?.10+.22*z+.13*edge+.20*shine:
                     .025+.076*z+.105*edge+.27*shine+.080*Math.max(0,1-illumination)**1.5;
       const colour=pigment.map(c=>(1-reflected)*c*(.23+.74*illumination)+255*reflected);
       const index=sy*width+sx;
       if(!hits[index])hits[index]=[];
       hits[index].push([c[2]+front,opacity,...colour,c[2]+back]);
     }
   }
 }
 for(let i=0;i<hits.length;i++)if(hits[i]){
   const p=i*4,list=hits[i];
   if(!multi && el('intersect').checked && list.length===2){
     const top=Math.min(list[0][0],list[1][0]),bottom=Math.max(list[0][5],list[1][5]);
     // Overlapping depth intervals correspond to a genuine common 3D volume along this ray.
     if(top>bottom)list.push([top+1e-9,.62,145,97,157,bottom]);
   }
   list.sort((a,b)=>a[0]-b[0]);
   for(const h of hits[i])for(let j=0;j<3;j++)pix[p+j]=pix[p+j]*(1-h[1])+h[j+2]*h[1];
 }
 ctx.putImageData(buffer,0,0);
 const rank={model:0,baseline:1,weather:2,transfer:3,observed:4};
 rims.sort((a,b)=>rank[a.style.role]-rank[b.style.role]);
 // M maps unit-sphere coordinates through the covariance factor into camera space.
 // In those coordinates dot(u,toward) has the sign of the surface normal toward
 // the camera. Its exact zeros split each closed ring into front and back halves.
 const ringPairs=[[0,1],[0,2],[1,2]],halfSteps=48;
 const ringScale=fit*radius;
 for(const front of [false,true]){
   for(const {style,sc,M,toward} of rims){
     const alpha=front?style.ring_front_alpha:style.ring_back_alpha;
     ctx.strokeStyle='rgba('+rgb(style.ring_ink).join(',')+','+alpha+')';
     ctx.lineWidth=style.ring_lwd;
     for(const [a,b] of ringPairs){
       const phase=Math.atan2(toward[b],toward[a]);
       const start=phase+(front?-Math.PI/2:Math.PI/2);
       ctx.beginPath();
       for(let step=0;step<=halfSteps;step++){
         const angle=start+Math.PI*step/halfSteps,ca=Math.cos(angle),sa=Math.sin(angle);
         const x=sc[0]+ringScale*(M[0][a]*ca+M[0][b]*sa);
         const y=sc[1]-ringScale*(M[1][a]*ca+M[1][b]*sa);
         if(step===0)ctx.moveTo(x,y);else ctx.lineTo(x,y);
       }
       ctx.stroke();
     }
   }
 }
 for(const {style,sc,rx,ry,rotation} of rims){
   ctx.beginPath();ctx.ellipse(sc[0],sc[1],rx,ry,rotation,0,2*Math.PI);
   ctx.strokeStyle='rgba('+rgb(style.ink).join(',')+','+style.rim_alpha+')';ctx.lineWidth=style.rim_lwd;ctx.stroke();
 }
 const ordered=[...rows].sort((a,b)=>rank[styleOf(a).role]-rank[styleOf(b).role]);
 for(const r of ordered){
   const [x,y]=project(fields.map(k=>r[k])),id=displayID(r),style=styleOf(r);
   const rad=style.marker_cex*4.8,path=centrePath(style.pch,rad);
   ctx.save();ctx.translate(x,y);
   if(style.pch!==1){ctx.fillStyle=style.marker_bg;ctx.fill(path)}
   if(style.pch!==16){ctx.strokeStyle=style.marker_col;ctx.lineWidth=style.marker_lwd;ctx.stroke(path)}
   ctx.restore();
   if(multi&&r.Source==='GCM')tx(String(memberNumber(id)),x+rad+1,y-rad,9,style.ink,'left',true);
 }
 [0,1,2].forEach(axis);
}
options(el('model'),[['all','All sources'],['Baseline','Early Creston station'],['Weather','PNWNAmet'],...members.map(m=>[m,m])],'all');
for(const key of ['scenario','model','intersect','planes'])el(key).onchange=()=>refresh();
el('reset').onclick=()=>{[az,elev]=defaultCamera;schedule()};
window.addEventListener('resize',schedule);refresh();
</script></body></html>)---"
  dir.create(dirname(out_html), recursive = TRUE, showWarnings = FALSE)
  # Fixed split avoids treating JSON backslashes as replacement patterns.
  pieces <- strsplit(html, "__PAYLOAD__", fixed = TRUE)[[1L]]
  writeLines(enc2utf8(paste0(pieces[1L], payload, pieces[2L])), out_html, useBytes = TRUE)
  invisible(out_html)
}

if (sys.nframe() == 0L) run_cli()
