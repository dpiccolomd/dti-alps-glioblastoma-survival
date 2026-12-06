source(file.path("survival", "functions.R"))

mode <- commandArgs(trailingOnly = TRUE)
if (length(mode) != 1 || !mode %in% c("check", "run")) stop("Usage: Rscript 05_exploratory_nonlinearity.R check|run")
out_dir <- results_dir()
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
check_file <- file.path(out_dir, "exploratory_nonlinearity_check.csv")
Z <- zname(S0_EXPOSURE)
C3 <- COVARIATE_SETS$C3

rcs_term <- function(z, t) {
  pos3 <- function(u) pmax(u, 0)^3
  (pos3(z - t[1]) - pos3(z - t[2]) * (t[3] - t[1]) / (t[3] - t[2]) +
     pos3(z - t[3]) * (t[2] - t[1]) / (t[3] - t[2])) / (t[3] - t[1])^2
}

fit_e1 <- function(x) {
  if (length(unique(x$cohort)) != 1) stop("fit_e1 takes one cohort")
  if (anyNA(x[, c(Z, C3, "time", "event")])) stop("missing value in the S0 data of ", x$cohort[1])
  z <- x[[Z]]
  t <- quantile(z, c(0.10, 0.50, 0.90), type = 7, names = FALSE)
  cov <- as.matrix(x[, C3])
  lin <- fit_cox(cbind(alps = z, cov), x$time, x$event)
  spl <- fit_cox(cbind(x1 = z, x2 = rcs_term(z, t), cov), x$time, x$event)
  if (!lin$converged || !spl$converged) stop("a model did not converge in ", x$cohort[1])
  lr <- 2 * (spl$loglik - lin$loglik)
  p <- if (lr <= 0) 1 else pchisq(lr, df = 1, lower.tail = FALSE)
  b <- spl$coef[c("x1", "x2")]
  V <- spl$var[c("x1", "x2"), c("x1", "x2")]
  basis <- function(v) c(v, rcs_term(v, t))
  contrast <- function(v) {
    k <- basis(v) - basis(t[2])
    c(loghr = sum(k * b), se = sqrt(drop(t(k) %*% V %*% k)))
  }
  lo <- contrast(t[1]); hi <- contrast(t[3])
  data.frame(cohort = x$cohort[1], n = lin$n, events = lin$events, t1 = t[1], t2 = t[2], t3 = t[3],
             loglik_linear = lin$loglik, loglik_spline = spl$loglik, lr_chisq = lr, p = p,
             loghr_p10 = lo[["loghr"]], se_p10 = lo[["se"]], loghr_p90 = hi[["loghr"]], se_p90 = hi[["se"]],
             loghr_linear = unname(lin$coef["alps"]), stringsAsFactors = FALSE)
}
by_cohort <- function(d) do.call(rbind, lapply(sort_ids(unique(d$cohort)), function(co) fit_e1(d[d$cohort == co, ])))

if (mode == "check") {
  N_DATASETS <- 200L
  EVENT_FRACTION <- c("UCSF-PDGM" = 0.60, "UPENN-GBM" = 0.95)
  WEIBULL_SHAPE <- 1.2
  MEDIAN_MONTHS <- 15
  d <- load_study(outcomes = FALSE)$d
  standardise <- function(x) (x - mean(x, na.rm = TRUE)) / sd(x, na.rm = TRUE)
  simulate <- function(index_part, seed) {
    set.seed(seed)
    u <- runif(nrow(d))
    lambda <- log(2) / MEDIAN_MONTHS^WEIBULL_SHAPE
    d$time <- NA_real_; d$event <- NA_real_
    for (co in unique(d$cohort)) {
      r <- which(d$cohort == co)
      v <- standardise(d$core[r]); e <- standardise(d$edema[r])
      lp <- 0.30 * (d$age[r] - 60) / 10 - 0.35 * d$resection_gtr[r] + 0.25 * v + 0.15 * v^2 + 0.10 * e + index_part(d[[Z]][r])
      t_months <- (-log(u[r]) / (lambda * exp(lp)))^(1 / WEIBULL_SHAPE)
      censor_at <- sort(t_months)[ceiling(EVENT_FRACTION[[co]] * length(r))]
      d$time[r] <- pmin(t_months, censor_at) * DAYS_PER_MONTH
      d$event[r] <- as.numeric(t_months <= censor_at)
    }
    d
  }
  scenarios <- list(
    list(name = "linear, beta = 0", part = function(z) 0 * z, seed0 = SEED, criterion = TRUE),
    list(name = "linear, beta = log 0.80", part = function(z) log(0.80) * z, seed0 = SEED + 100000L, criterion = TRUE),
    list(name = "threshold: log 0.65 above the 67th percentile",
         part = function(z) log(0.65) * (z > quantile(z, 0.67, type = 7, names = FALSE)), seed0 = SEED + 200000L, criterion = FALSE))
  rows <- list()
  for (s in scenarios) {
    ps <- do.call(rbind, par_lapply(seq_len(N_DATASETS), function(i) {
      r <- by_cohort(simulate(s$part, s$seed0 + i))
      data.frame(dataset = i, cohort = r$cohort, p = r$p)
    }))
    for (co in sort_ids(unique(ps$cohort))) {
      rate <- mean(ps$p[ps$cohort == co] < 0.05)
      rows[[length(rows) + 1]] <- data.frame(
        scenario = s$name, cohort = co, datasets = N_DATASETS, rejection_rate = rate,
        criterion = if (s$criterion) "rejection rate in [0.02, 0.09]" else "none (reported)",
        result = if (!s$criterion) "" else if (rate >= 0.02 && rate <= 0.09) "PASS" else "FAIL", stringsAsFactors = FALSE)
    }
  }
  chk <- do.call(rbind, rows)
  chk$exposure_md5 <- paste(vapply(sort_ids(unique(d$cohort)), function(co) unname(tools::md5sum(exposure_path(co))), ""), collapse = ";")
  write.csv(chk, check_file, row.names = FALSE)
  print(chk[, c("scenario", "cohort", "rejection_rate", "result")], row.names = FALSE)
  cat(if (all(chk$result[chk$criterion != "none (reported)"] == "PASS")) "CHECK PASSED\n" else
    "CHECK FAILED: the analysis is not run on the real outcomes (specification of E1)\n")
}

if (mode == "run") {
  if (!file.exists(check_file)) stop("Run the check on simulated outcomes first")
  chk <- read.csv(check_file, stringsAsFactors = FALSE)
  d0 <- load_study(outcomes = FALSE)$d
  md5 <- paste(vapply(sort_ids(unique(d0$cohort)), function(co) unname(tools::md5sum(exposure_path(co))), ""), collapse = ";")
  if (!all(chk$exposure_md5 == md5)) stop("The check was run on other exposure tables")
  if (!all(chk$result[chk$criterion != "none (reported)"] == "PASS")) stop("The check on simulated outcomes did not pass")
  require_outcomes()
  d <- load_study(outcomes = TRUE)$d
  res <- by_cohort(d)
  main <- read.csv(file.path(out_dir, "results_main.csv"), stringsAsFactors = FALSE)
  for (i in seq_len(nrow(res))) {
    m <- main[main$question == "Q1" & main$item == "S0" & main$cohort == res$cohort[i] & main$term == "alps", ]
    if (nrow(m) != 1 || abs(m$loghr - res$loghr_linear[i]) > 1e-9 || m$n != res$n[i] || m$events != res$events[i])
      stop("the linear model of ", res$cohort[i], " is not its S0 model in results_main.csv")
  }
  res$loghr_linear <- NULL
  write.csv(res, file.path(out_dir, "exploratory_nonlinearity.csv"), row.names = FALSE)
  for (i in seq_len(nrow(res)))
    cat(sprintf("%s: n %d, deaths %d; LR chi-square %.3f, P = %.4f; HR against the median: 10th percentile %.2f (%.2f-%.2f), 90th percentile %.2f (%.2f-%.2f)\n",
                res$cohort[i], res$n[i], res$events[i], res$lr_chisq[i], res$p[i],
                exp(res$loghr_p10[i]), exp(res$loghr_p10[i] - qnorm(0.975) * res$se_p10[i]), exp(res$loghr_p10[i] + qnorm(0.975) * res$se_p10[i]),
                exp(res$loghr_p90[i]), exp(res$loghr_p90[i] - qnorm(0.975) * res$se_p90[i]), exp(res$loghr_p90[i] + qnorm(0.975) * res$se_p90[i])))
}
