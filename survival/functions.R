suppressPackageStartupMessages(library(survival))


SEED <- 20261115L
N_PERM <- 1000L
N_FOLD_REPS <- 20L
N_FOLDS <- 5L
TIE_TOL <- 1e-9
DAYS_PER_MONTH <- 365.25 / 12

env_or <- function(name, default) {
  v <- Sys.getenv(name)
  if (nzchar(v)) v else default
}
data_root <- function() env_or("DATA_ROOT", "data")
shared_dir <- function() file.path(data_root(), "shared")
results_dir <- function() env_or("ALPS_RESULTS_DIR", file.path("results", "survival"))
n_cores <- function() as.integer(env_or("ALPS_CORES", "8"))
study_cohorts <- function() strsplit(env_or("ALPS_COHORTS", "UCSF-PDGM,UPENN-GBM"), ",")[[1]]

ALPS_VARIANTS <- c(
  "alps_r25_reor_contra", "alps_r25_reor_bilat",
  "alps_r25_noreor_contra", "alps_r25_noreor_bilat",
  "alps_r50_reor_contra", "alps_r50_reor_bilat",
  "alps_r50_noreor_contra", "alps_r50_noreor_bilat"
)
CTRL_VARIANTS <- c("ctrl_r25_reor_contra", "ctrl_r25_reor_bilat")
EXPOSURE_VARIANTS <- c(ALPS_VARIANTS, CTRL_VARIANTS)
S0_EXPOSURE <- "alps_r25_reor_contra"
CTRL_EXPOSURE <- "ctrl_r25_reor_contra"

COVARIATE_SETS <- list(
  C1 = c("age10", "male"),
  C2 = c("age10", "male", "resection_gtr"),
  C3 = c("age10", "male", "resection_gtr", "core", "edema")
)
TERM_LABEL <- c(age10 = "age", male = "sex", resection_gtr = "resection_gtr",
                core = "core", edema = "edema", mgmt = "mgmt",
                roi_FA = "roi_FA", roi_MD = "roi_MD")

REQUIRED_EXPOSURE_COLUMNS <- c(
  "patient_id", "cohort", "age", "sex", "resection_gtr", "mgmt",
  "protocol_ok", "processed", "tumour_side", "lateral_fraction", "lateralised",
  "contralateral_core", "core_volume_ml", "edema_volume_ml",
  "enhancing_volume_ml", "whole_volume_ml", ALPS_VARIANTS,
  "alps_r25_dist_contra", "alps_r25_dist_bilat",
  "alps_r50_dist_contra", "alps_r50_dist_bilat",
  CTRL_VARIANTS, "ctrl_r25_dist_contra", "ctrl_r25_dist_bilat",
  "roi_FA", "roi_MD", "valid_pattern", "primary_population"
)

zname <- function(variant) paste0("z_", variant)

sort_ids <- function(x) sort(x, method = "radix")


exposure_path <- function(cohort) file.path(data_root(), cohort, paste0("exposure_", cohort, ".csv"))
outcome_path <- function(cohort) file.path(data_root(), cohort, "clinical", "unsealed", paste0("outcome_", cohort, ".csv"))
permutation_path <- function(cohort) file.path(shared_dir(), paste0("permutations_", cohort, ".csv"))
folds_path <- function(cohort) file.path(shared_dir(), paste0("folds_", cohort, ".csv"))

read_exposure <- function(cohort) {
  f <- exposure_path(cohort)
  if (!file.exists(f)) stop("Exposure table not found: ", f)
  x <- read.csv(f, na.strings = c("", "NA"), check.names = FALSE,
                colClasses = c(patient_id = "character", cohort = "character",
                               sex = "character", tumour_side = "character",
                               valid_pattern = "character"))
  missing_cols <- setdiff(REQUIRED_EXPOSURE_COLUMNS, names(x))
  if (length(missing_cols)) stop("Exposure table ", f, " lacks columns: ", paste(missing_cols, collapse = ", "))
  if (any(x$cohort != cohort)) stop("Exposure table ", f, " contains rows of another cohort")
  if (anyDuplicated(x$patient_id)) stop("Duplicated patient_id in ", f)
  if (anyNA(x$primary_population) || !all(x$primary_population %in% c(0, 1)))
    stop("primary_population must be 0 or 1 in ", f)
  x
}

read_outcome <- function(cohort) {
  f <- outcome_path(cohort)
  if (!file.exists(f)) stop("Outcome table not found: ", f)
  o <- read.csv(f, na.strings = c("", "NA"), colClasses = c(patient_id = "character"))
  if (!all(c("patient_id", "time_days", "event") %in% names(o)))
    stop("Outcome table ", f, " must have patient_id, time_days, event")
  if (anyDuplicated(o$patient_id)) stop("Duplicated patient_id in ", f)
  o
}

prepare_cohort <- function(x) {
  x <- x[x$primary_population == 1, , drop = FALSE]
  x <- x[order(x$patient_id, method = "radix"), , drop = FALSE]
  bad_sex <- !is.na(x$sex) & !x$sex %in% c("M", "F")
  if (any(bad_sex)) stop("sex must be M or F")
  x$age10 <- x$age / 10
  x$male <- ifelse(x$sex == "M", 1, 0)
  x$core <- log2(x$core_volume_ml + 1)
  x$edema <- log2(x$edema_volume_ml + 1)
  if (any(!stats::complete.cases(x[, COVARIATE_SETS$C3])))
    stop("Primary-population patients with incomplete C3 covariates in ", x$cohort[1],
         " (amendment 1, item 1)")
  x$enhancing_ml <- x$enhancing_volume_ml
  x$core_ml <- x$core_volume_ml
  x$whole_ln <- log(x$whole_volume_ml)
  scaling <- data.frame(cohort = x$cohort[1], variant = EXPOSURE_VARIANTS,
                        mean = NA_real_, sd = NA_real_, n = NA_integer_)
  for (i in seq_along(EXPOSURE_VARIANTS)) {
    v <- EXPOSURE_VARIANTS[i]
    m <- mean(x[[v]], na.rm = TRUE)
    s <- sd(x[[v]], na.rm = TRUE)
    x[[zname(v)]] <- (x[[v]] - m) / s
    scaling$mean[i] <- m
    scaling$sd[i] <- s
    scaling$n[i] <- sum(!is.na(x[[v]]))
  }
  check_valid_pattern(x)
  attr(x, "scaling") <- scaling
  x
}

check_valid_pattern <- function(x) {
  if (anyNA(x$valid_pattern)) stop("valid_pattern missing for a primary-population patient")
  observed <- apply(!is.na(as.matrix(x[, ALPS_VARIANTS])), 1, paste, collapse = "")
  per_code <- tapply(observed, x$valid_pattern, function(p) length(unique(p)))
  if (any(per_code > 1)) stop("valid_pattern does not match the existing ALPS variants in cohort ", x$cohort[1])
  if (any(is.na(x[[S0_EXPOSURE]]))) stop("S0 exposure missing in the primary population of cohort ", x$cohort[1])
  invisible(TRUE)
}

attach_outcome <- function(x, cohort) {
  o <- read_outcome(cohort)
  i <- match(x$patient_id, o$patient_id)
  if (anyNA(i)) stop(sum(is.na(i)), " primary-population patients of ", cohort, " have no outcome row")
  x$time <- o$time_days[i]
  x$event <- o$event[i]
  if (anyNA(x$time) || anyNA(x$event)) stop("Missing time or event in ", cohort)
  if (!all(x$event %in% c(0, 1))) stop("event must be 0 or 1 in ", cohort)
  if (any(x$time < 0)) stop("Negative survival time in ", cohort)
  x
}

load_study <- function(outcomes = FALSE, cohorts = study_cohorts()) {
  parts <- lapply(cohorts, function(co) {
    x <- prepare_cohort(read_exposure(co))
    sc <- attr(x, "scaling")
    if (outcomes) x <- attach_outcome(x, co)
    list(x = x, scaling = sc)
  })
  d <- do.call(rbind, lapply(parts, `[[`, "x"))
  rownames(d) <- NULL
  list(d = d, scaling = do.call(rbind, lapply(parts, `[[`, "scaling")))
}

require_outcomes <- function(cohorts = study_cohorts()) {
  missing_files <- vapply(cohorts, function(co) !file.exists(outcome_path(co)), logical(1))
  if (any(missing_files)) {
    stop("Outcome table(s) missing for ", paste(cohorts[missing_files], collapse = ", "),
         ". Run imaging/00_split_clinical.py unseal first.", call. = FALSE)
  }
}


fit_cox <- function(X, time, event, strata = NULL) {
  ctrl <- coxph.control()
  f <- coxph.fit(X, Surv(time, event), strata = strata, offset = NULL, init = NULL,
                 control = ctrl, weights = NULL, method = "efron", rownames = NULL,
                 resid = FALSE, nocenter = c(-1, 0, 1))
  b <- f$coefficients
  names(b) <- colnames(X)
  V <- f$var
  dimnames(V) <- list(colnames(X), colnames(X))
  list(coef = b, var = V, loglik = f$loglik[2], loglik0 = f$loglik[1],
       n = nrow(X), events = sum(event),
       converged = f$iter < ctrl$iter.max && all(is.finite(b)))
}

pooled_design <- function(d, index, covariates) {
  X <- as.matrix(d[, unname(index), drop = FALSE])
  colnames(X) <- names(index)
  cohorts <- sort_ids(unique(d$cohort))
  for (cv in covariates) {
    for (co in cohorts) {
      X <- cbind(X, d[[cv]] * (d$cohort == co))
      colnames(X)[ncol(X)] <- paste0(cv, "|", co)
    }
  }
  X
}

fit_pooled <- function(d, index, covariates) {
  needed <- c(unname(index), covariates, "time", "event")
  keep <- stats::complete.cases(d[, needed, drop = FALSE])
  dd <- d[keep, , drop = FALSE]
  X <- pooled_design(dd, index, covariates)
  f <- fit_cox(X, dd$time, dd$event, strata = as.integer(factor(dd$cohort)))
  f$cohorts <- sort_ids(unique(dd$cohort))
  f$keep <- keep
  f
}

wald <- function(fit, term, level = 0.95) {
  b <- unname(fit$coef[term])
  se <- sqrt(unname(fit$var[term, term]))
  z <- qnorm(1 - (1 - level) / 2)
  c(loghr = b, se = se, lo = b - z * se, hi = b + z * se, p = 2 * pnorm(-abs(b / se)))
}


RESULT_COLUMNS <- c("question", "item", "cohort", "term", "n", "events",
                    "loghr", "se", "hr", "lo", "hi", "p", "extra")

res_row <- function(question, item, cohort, term, n = NA, events = NA,
                    loghr = NA, se = NA, p = NULL, extra = "",
                    hr = NULL, lo = NULL, hi = NULL) {
  z <- qnorm(0.975)
  if (is.null(hr)) hr <- exp(loghr)
  if (is.null(lo)) lo <- exp(loghr - z * se)
  if (is.null(hi)) hi <- exp(loghr + z * se)
  if (is.null(p)) p <- 2 * pnorm(-abs(loghr / se))
  data.frame(question = question, item = item, cohort = cohort, term = term,
             n = as.integer(n), events = as.integer(events),
             loghr = as.numeric(loghr), se = as.numeric(se), hr = as.numeric(hr),
             lo = as.numeric(lo), hi = as.numeric(hi), p = as.numeric(p),
             extra = extra, stringsAsFactors = FALSE)
}

fit_rows <- function(fit, question, item, terms, pooled_cohort = "pooled", extra = "") {
  do.call(rbind, lapply(terms, function(tm) {
    w <- wald(fit, tm)
    parts <- strsplit(tm, "|", fixed = TRUE)[[1]]
    if (length(parts) == 2) {
      co <- parts[2]
      lab <- if (parts[1] %in% names(TERM_LABEL)) TERM_LABEL[[parts[1]]] else parts[1]
    } else {
      co <- pooled_cohort
      lab <- tm
    }
    res_row(question, item, co, lab, n = fit$n, events = fit$events,
            loghr = w[["loghr"]], se = w[["se"]], p = w[["p"]], extra = extra)
  }))
}

write_results <- function(rows, path) {
  rows <- rows[, RESULT_COLUMNS]
  key <- paste(rows$question, rows$item, rows$cohort, rows$term, sep = "\r")
  if (anyDuplicated(key)) stop("Duplicated result key: ", key[duplicated(key)][1])
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  write.csv(rows, path, row.names = FALSE, na = "")
  invisible(path)
}


MIN_DEATHS <- 120

read_q1 <- function(loghr, se, total_deaths) {
  if (total_deaths < MIN_DEATHS) {
    return(sprintf("descriptive: %d deaths in the primary population, fewer than %d; no claim on question 1",
                   total_deaths, MIN_DEATHS))
  }
  ci95 <- exp(loghr + c(-1, 1) * qnorm(0.975) * se)
  ci90 <- exp(loghr + c(-1, 1) * qnorm(0.95) * se)
  if (ci95[2] < 1) return("association supported: higher index, lower hazard")
  if (ci95[1] > 1) return("association supported: higher index, higher hazard")
  if (ci90[1] >= 0.85 && ci90[2] <= 1.18) return("consistently null")
  "inconclusive"
}


spec_grid <- function() {
  g <- expand.grid(covariates = c("C1", "C2", "C3"),
                   exclusion = c("primary population", "5 mm from lesion"),
                   hemisphere = c("contralateral", "bilateral"),
                   frame = c("reoriented", "not reoriented"),
                   radius = c("2.5 mm", "5 mm"),
                   stringsAsFactors = FALSE)
  g <- g[, c("radius", "frame", "hemisphere", "exclusion", "covariates")]
  r <- ifelse(g$radius == "2.5 mm", "r25", "r50")
  fr <- ifelse(g$frame == "reoriented", "reor", "noreor")
  h <- ifelse(g$hemisphere == "contralateral", "contra", "bilat")
  g$exposure <- paste("alps", r, fr, h, sep = "_")
  g$distance <- paste("alps", r, "dist", h, sep = "_")
  g$spec <- sprintf("spec_%02d", seq_len(nrow(g)))
  g$extra <- sprintf("radius=%s; frame=%s; hemisphere=%s; exclusion=%s; covariates=%s",
                     g$radius, g$frame, g$hemisphere, g$exclusion, g$covariates)
  rownames(g) <- NULL
  g
}

S0_SPEC <- "spec_03"

spec_subset <- function(d, spec) {
  if (spec$exclusion == "primary population") return(d)
  dist <- d[[spec$distance]]
  d[!is.na(dist) & dist >= 5, , drop = FALSE]
}

fit_spec <- function(d, spec) {
  dd <- spec_subset(d, spec)
  fit_pooled(dd, c(alps = zname(spec$exposure)), COVARIATE_SETS[[spec$covariates]])
}

curve_loghr <- function(d, grid) {
  vapply(seq_len(nrow(grid)), function(i) unname(fit_spec(d, grid[i, ])$coef["alps"]), numeric(1))
}

perm_p_two_sided <- function(t_obs, t_star) {
  B <- length(t_star)
  tol <- TIE_TOL * max(1, abs(t_obs))
  min(1, 2 * min((1 + sum(t_star >= t_obs - tol)) / (B + 1),
                 (1 + sum(t_star <= t_obs + tol)) / (B + 1)))
}


residual_model <- function(d, variants = ALPS_VARIANTS) {
  n <- nrow(d)
  fitted <- resid <- matrix(NA_real_, n, length(variants), dimnames = list(NULL, variants))
  c3 <- COVARIATE_SETS$C3
  for (co in unique(d$cohort)) {
    for (v in variants) {
      z <- d[[zname(v)]]
      rows <- which(d$cohort == co & !is.na(z) & stats::complete.cases(d[, c3]))
      X <- cbind(1, as.matrix(d[rows, c3]))
      q <- qr(X)
      fv <- qr.fitted(q, z[rows])
      fitted[rows, v] <- fv
      resid[rows, v] <- z[rows] - fv
    }
  }
  list(fitted = fitted, resid = resid, variants = variants)
}

read_donors <- function(d, B = N_PERM) {
  donors <- matrix(NA_integer_, nrow(d), B)
  for (co in unique(d$cohort)) {
    f <- permutation_path(co)
    if (!file.exists(f)) stop("Permutation file not found: ", f, ". Run 01_shared_random.R first.")
    p <- read.csv(f, colClasses = "character", check.names = FALSE)
    rows <- which(d$cohort == co)
    ids <- d$patient_id[rows]
    if (!identical(sort_ids(p$patient_id), sort_ids(ids)))
      stop("Permutation file ", f, " does not list exactly the primary population of ", co)
    cols <- sprintf("perm_%04d", seq_len(B))
    if (!all(cols %in% names(p))) stop("Permutation file ", f, " has fewer than ", B, " permutations")
    recipient <- rows[match(p$patient_id, ids)]
    for (k in seq_len(B)) {
      donor <- rows[match(p[[cols[k]]], ids)]
      if (anyNA(donor)) stop("Unknown donor in ", f, ", column ", cols[k])
      donors[recipient, k] <- donor
    }
  }
  donors
}

permuted_data <- function(d, rm, donor) {
  for (v in rm$variants) d[[zname(v)]] <- rm$fitted[, v] + rm$resid[donor, v]
  d
}


s0_rows <- function(d, cohort, exposure_col = zname(S0_EXPOSURE)) {
  which(d$cohort == cohort & !is.na(d[[exposure_col]]) &
          stats::complete.cases(d[, COVARIATE_SETS$C3]))
}

cutoff_scan <- function(x, time, event, C) {
  q <- quantile(x, c(0.2, 0.8), type = 7, names = FALSE)
  cuts <- sort(unique(x[x >= q[1] & x <= q[2]]))
  ll0 <- fit_cox(C, time, event)$loglik
  out <- vapply(cuts, function(cut) {
    high <- as.numeric(x > cut)
    f <- fit_cox(cbind(C, high = high), time, event)
    lr <- max(0, 2 * (f$loglik - ll0))
    c(cutoff = cut, loghr = unname(f$coef["high"]), se = sqrt(f$var["high", "high"]),
      p = pchisq(lr, 1, lower.tail = FALSE), n_high = sum(high))
  }, numeric(5))
  as.data.frame(t(out))
}

best_cutoff <- function(scan) scan[which.min(scan$p), , drop = FALSE]

c3_matrix <- function(d) {
  X <- as.matrix(d[, COVARIATE_SETS$C3])
  colnames(X) <- COVARIATE_SETS$C3
  X
}

fit_high <- function(high, time, event, C) {
  ll0 <- fit_cox(C, time, event)$loglik
  f <- fit_cox(cbind(C, high = as.numeric(high)), time, event)
  w <- wald(f, "high")
  w[["p"]] <- pchisq(max(0, 2 * (f$loglik - ll0)), 1, lower.tail = FALSE)
  c(w, n = f$n, events = f$events)
}

cv_repeat <- function(x, time, event, C, fold) {
  oof <- rep(NA_real_, length(x))
  cuts <- numeric(N_FOLDS)
  for (k in seq_len(N_FOLDS)) {
    tr <- fold != k
    s <- cutoff_scan(x[tr], time[tr], event[tr], C[tr, , drop = FALSE])
    cuts[k] <- best_cutoff(s)$cutoff
    oof[!tr] <- as.numeric(x[!tr] > cuts[k])
  }
  f <- fit_cox(cbind(C, high = oof), time, event)
  c(loghr = unname(f$coef["high"]), cuts)
}

read_folds <- function(d, cohort, rows) {
  f <- folds_path(cohort)
  if (!file.exists(f)) stop("Fold file not found: ", f, ". Run 01_shared_random.R after unsealing.")
  fo <- read.csv(f, colClasses = c(patient_id = "character"), check.names = FALSE)
  ids <- d$patient_id[rows]
  if (!identical(sort_ids(fo$patient_id), sort_ids(ids)))
    stop("Fold file ", f, " does not list exactly the patients of the S0 model in ", cohort)
  cols <- sprintf("rep_%02d", seq_len(N_FOLD_REPS))
  as.matrix(fo[match(ids, fo$patient_id), cols])
}


Q3_ANALYSES <- list(
  list(item = "Hagiwara_UPENN", cohort = "UPENN-GBM", exposure = "alps_r25_noreor_contra",
       coding = "median_high", covariates = c("age10", "male", "enhancing_ml"),
       exclusion = "none", pub_hr = 0.75, pub_lo = 0.59, pub_hi = 0.97),
  list(item = "Hagiwara_UCSF", cohort = "UCSF-PDGM", exposure = "alps_r25_noreor_contra",
       coding = "median_high", covariates = c("age10", "male", "enhancing_ml"),
       exclusion = "none", pub_hr = 0.67, pub_lo = 0.48, pub_hi = 0.93),
  list(item = "Kim_UPENN", cohort = "UPENN-GBM", exposure = "alps_r25_noreor_bilat",
       coding = "mean_low", covariates = c("age10", "resection_gtr"),
       exclusion = "no_lesion_in_spheres", pub_hr = 1.35, pub_lo = 1.00, pub_hi = 1.83),
  list(item = "Kim_UCSF", cohort = "UCSF-PDGM", exposure = "alps_r25_noreor_bilat",
       coding = "mean_low", covariates = c("age10", "resection_gtr"),
       exclusion = "no_lesion_in_spheres", pub_hr = 1.62, pub_lo = 1.01, pub_hi = 2.58),
  list(item = "Nath_UCSF", cohort = "UCSF-PDGM", exposure = "alps_r25_noreor_bilat",
       coding = "per_unit", covariates = c("age10", "male", "resection_gtr"),
       exclusion = "none", pub_hr = 0.92, pub_lo = 0.79, pub_hi = 1.07),
  list(item = "Christodoulou_UCSF", cohort = "UCSF-PDGM", exposure = "alps_r25_noreor_contra",
       coding = "per_sd_both", covariates = c("age10", "male", "mgmt", "resection_gtr", "whole_ln"),
       exclusion = "all_spheres_5mm", pub_hr = c(0.90, 0.93), pub_lo = NA, pub_hi = NA),
  list(item = "Aygun_UPENN", cohort = "UPENN-GBM", exposure = "alps_r25_noreor_contra",
       coding = "per_unit_and_sd", covariates = c("age10", "male", "core_ml", "resection_gtr"),
       exclusion = "none", pub_hr = 0.405, pub_lo = 0.227, pub_hi = 0.725,
       pub_sd_hr = 0.758, pub_sd_lo = 0.634, pub_sd_hi = 0.906, pub_digits = 3)
)

published_distance <- function(loghr, pub_hr) {
  r <- log(range(pub_hr))
  if (loghr < r[1]) r[1] - loghr else if (loghr > r[2]) loghr - r[2] else 0
}

fit_q3 <- function(d, a) {
  dd <- d[d$cohort == a$cohort, , drop = FALSE]
  if (a$exclusion == "no_lesion_in_spheres") {
    dd <- dd[!is.na(dd$alps_r25_dist_bilat) & dd$alps_r25_dist_bilat > 0, , drop = FALSE]
  } else if (a$exclusion == "all_spheres_5mm") {
    dd <- dd[!is.na(dd$alps_r25_dist_bilat) & dd$alps_r25_dist_bilat >= 5, , drop = FALSE]
  }
  needed <- c(a$exposure, a$covariates, "time", "event")
  dd <- dd[stats::complete.cases(dd[, needed]), , drop = FALSE]
  x <- dd[[a$exposure]]
  if (a$coding == "median_high") {
    dd$q3_index <- as.numeric(x > median(x)); term <- "high"
    extra <- sprintf("high = index above the median (%.6g); reference low", median(x))
  } else if (a$coding == "mean_low") {
    dd$q3_index <- as.numeric(!(x > mean(x))); term <- "low"
    extra <- sprintf("low = index not above the mean (%.6g); reference high", mean(x))
  } else if (a$coding %in% c("per_unit", "per_unit_and_sd")) {
    dd$q3_index <- x; term <- "alps"
    extra <- "per 1 unit of the index"
  } else {
    dd$q3_index <- dd[[zname(a$exposure)]]; term <- "alps"
    extra <- "per 1 SD higher index"
  }
  f <- fit_pooled(dd, c(q3 = "q3_index"), a$covariates)
  w <- wald(f, "q3")
  one <- function(fit, loghr, se, term, extra, pub_hr, pub_lo, pub_hi) {
    dg <- if (is.null(a$pub_digits)) 2 else a$pub_digits
    pub <- if (length(pub_hr) == 1) sprintf("published=%.*f (%.*f-%.*f)", dg, pub_hr, dg, pub_lo, dg, pub_hi)
           else sprintf("published=%.*f to %.*f", dg, pub_hr[1], dg, pub_hr[2])
    dist <- published_distance(loghr, pub_hr)
    res_row("Q3", a$item, a$cohort, term, n = fit$n, events = fit$events,
            loghr = loghr, se = se,
            extra = sprintf("%s; %s; abs_diff_loghr=%.4f; within_0.15=%s",
                            extra, pub, dist, dist <= 0.15))
  }
  rows <- one(f, w[["loghr"]], w[["se"]], term, extra, a$pub_hr, a$pub_lo, a$pub_hi)
  if (a$coding == "per_sd_both") {
    rows <- rbind(rows, one(f, -w[["loghr"]], w[["se"]], "alps_reversed", "per 1 SD lower index (reverse-coded)",
                            a$pub_hr, a$pub_lo, a$pub_hi))
  }
  if (a$coding == "per_unit_and_sd") {
    dd$q3_index <- dd[[zname(a$exposure)]]
    fs <- fit_pooled(dd, c(q3 = "q3_index"), a$covariates)
    ws <- wald(fs, "q3")
    rows <- rbind(rows, one(fs, ws[["loghr"]], ws[["se"]], "alps_sd", "per 1 SD higher index (our SD)",
                            a$pub_sd_hr, a$pub_sd_lo, a$pub_sd_hi))
  }
  rows
}


par_lapply <- function(X, FUN, cores = n_cores()) {
  if (cores <= 1) return(lapply(X, FUN))
  out <- parallel::mclapply(X, FUN, mc.cores = cores, mc.preschedule = TRUE)
  failed <- vapply(out, function(o) inherits(o, "try-error"), logical(1))
  if (any(failed)) stop("A parallel job failed: ", as.character(out[[which(failed)[1]]]))
  out
}
