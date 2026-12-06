source(file.path("survival", "functions.R"))

require_outcomes()
started <- Sys.time()

st <- load_study(outcomes = TRUE)
d <- st$d
cohorts <- sort_ids(unique(d$cohort))
out_dir <- results_dir()
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
write_csv <- function(x, name) write.csv(x, file.path(out_dir, name), row.names = FALSE, na = "")

rows <- list()
add <- function(r) rows[[length(rows) + 1]] <<- r
z_s0 <- zname(S0_EXPOSURE)
z_ctrl <- zname(CTRL_EXPOSURE)
C3 <- COVARIATE_SETS$C3
total_deaths <- sum(d$event)


grid <- spec_grid()
s0 <- grid[grid$spec == S0_SPEC, ]
f_s0 <- fit_spec(d, s0)
w_s0 <- wald(f_s0, "alps")
reading_q1 <- read_q1(w_s0[["loghr"]], w_s0[["se"]], total_deaths)
ci90 <- exp(w_s0[["loghr"]] + c(-1, 1) * qnorm(0.95) * w_s0[["se"]])
add(fit_rows(f_s0, "Q1", "S0", "alps",
             extra = sprintf("reading=%s; hr_90ci=%.4f-%.4f; deaths_primary_population=%d",
                             reading_q1, ci90[1], ci90[2], total_deaths)))
for (co in cohorts) {
  f <- fit_spec(d[d$cohort == co, ], s0)
  add(fit_rows(f, "Q1", "S0", c("alps", paste0(C3, "|", co)), pooled_cohort = co))
}


curve_fits <- lapply(seq_len(nrow(grid)), function(i) fit_spec(d, grid[i, ]))
curve <- grid[, c("spec", "radius", "frame", "hemisphere", "exclusion", "covariates")]
cw <- t(vapply(curve_fits, wald, numeric(5), term = "alps"))
curve$n <- vapply(curve_fits, `[[`, numeric(1), "n")
curve$events <- vapply(curve_fits, `[[`, numeric(1), "events")
curve <- cbind(curve, cw[, c("loghr", "se")], hr = exp(cw[, "loghr"]),
               lo = exp(cw[, "lo"]), hi = exp(cw[, "hi"]), p = cw[, "p"])
for (i in seq_len(nrow(grid))) add(fit_rows(curve_fits[[i]], "Q2", grid$spec[i], "alps", extra = grid$extra[i]))

rm_perm <- residual_model(d)
donors <- read_donors(d, N_PERM)
no_residual <- sum(is.na(rm_perm$fitted[, S0_EXPOSURE]))
t_obs <- median(curve$loghr)
t_star <- unlist(par_lapply(seq_len(N_PERM), function(k) {
  median(curve_loghr(permuted_data(d, rm_perm, donors[, k]), grid))
}))
p_q2 <- perm_p_two_sided(t_obs, t_star)
n_excl <- sum(curve$lo > 1 | curve$hi < 1)
add(res_row("Q2", "median", "pooled", "alps", loghr = t_obs, p = p_q2,
            extra = sprintf("median of 48 log HR; permutation test B=%d; hr_range=%.4f-%.4f; n_ci_excluding_1=%d; patients_without_C3=%d",
                            N_PERM, min(curve$hr), max(curve$hr), n_excl, no_residual)))
write_csv(curve, "q2_curve.csv")
write_csv(data.frame(perm = seq_len(N_PERM), median_loghr = t_star), "q2_null.csv")


for (a in Q3_ANALYSES) if (a$cohort %in% cohorts) add(fit_q3(d, a))


scan_all <- null_all <- cv_all <- list()
for (co in cohorts) {
  r <- s0_rows(d, co)
  x <- d[[z_s0]][r]
  tt <- d$time[r]
  ev <- d$event[r]
  C <- c3_matrix(d[r, ])
  sc <- st$scaling[st$scaling$cohort == co & st$scaling$variant == S0_EXPOSURE, ]
  to_index <- function(z) sc$mean + sc$sd * z

  scan <- cutoff_scan(x, tt, ev, C)
  best <- best_cutoff(scan)
  app <- fit_high(x > best$cutoff, tt, ev, C)
  add(res_row("Q4", "apparent", co, "high", n = app[["n"]], events = app[["events"]],
              loghr = app[["loghr"]], se = app[["se"]], p = app[["p"]],
              extra = sprintf("cutoff_index=%.6g; cutoff_z=%.6g; candidates=%d; n_high=%d; p=likelihood ratio",
                              to_index(best$cutoff), best$cutoff, nrow(scan), best$n_high)))

  min_p_star <- unlist(par_lapply(seq_len(N_PERM), function(k) {
    dp <- permuted_data(d, rm_perm, donors[, k])
    rp <- s0_rows(dp, co)
    min(cutoff_scan(dp[[z_s0]][rp], dp$time[rp], dp$event[rp], c3_matrix(dp[rp, ]))$p)
  }))
  p_corr <- (1 + sum(min_p_star <= best$p * (1 + TIE_TOL))) / (N_PERM + 1)
  add(res_row("Q4", "corrected", co, "high", n = app[["n"]], events = app[["events"]], p = p_corr,
              extra = sprintf("permutation p of the smallest p (%.6g), B=%d", best$p, N_PERM)))

  folds <- read_folds(d, co, r)
  cv <- do.call(rbind, par_lapply(seq_len(N_FOLD_REPS), function(j) cv_repeat(x, tt, ev, C, folds[, j])))
  loghr_cv <- median(cv[, "loghr"])
  add(res_row("Q4", "cv", co, "high", n = length(x), events = sum(ev), loghr = loghr_cv,
              extra = sprintf("median log HR of %d repeats of %d-fold cross-validation; hr_range=%.4f-%.4f",
                              N_FOLD_REPS, N_FOLDS, min(exp(cv[, "loghr"])), max(exp(cv[, "loghr"])))))

  ms <- fit_high(x > median(x), tt, ev, C)
  add(res_row("Q4", "median_split", co, "high", n = ms[["n"]], events = ms[["events"]],
              loghr = ms[["loghr"]], se = ms[["se"]], p = ms[["p"]],
              extra = sprintf("cutoff_index=%.6g; p=likelihood ratio", to_index(median(x)))))

  scan_all[[co]] <- data.frame(cohort = co, cutoff_index = to_index(scan$cutoff), cutoff_z = scan$cutoff,
                               n_high = scan$n_high, loghr = scan$loghr, se = scan$se,
                               hr = exp(scan$loghr), lo = exp(scan$loghr - qnorm(0.975) * scan$se),
                               hi = exp(scan$loghr + qnorm(0.975) * scan$se), p = scan$p,
                               chosen = seq_len(nrow(scan)) == which.min(scan$p))
  null_all[[co]] <- data.frame(cohort = co, perm = seq_len(N_PERM), min_p = min_p_star)
  cut_cols <- cv[, -1, drop = FALSE]
  colnames(cut_cols) <- sprintf("cutoff_index_fold%d", seq_len(N_FOLDS))
  cv_all[[co]] <- data.frame(cohort = co, rep = seq_len(N_FOLD_REPS), loghr = cv[, "loghr"],
                             hr = exp(cv[, "loghr"]), to_index(cut_cols), check.names = FALSE)
}
write_csv(do.call(rbind, scan_all), "q4_scan.csv")
write_csv(do.call(rbind, null_all), "q4_null.csv")
write_csv(do.call(rbind, cv_all), "q4_cv.csv")


q5 <- d[!is.na(d[[z_ctrl]]), ]
fa <- fit_pooled(q5, c(alps = z_s0), C3)
fb <- fit_pooled(q5, c(alps = z_s0), c(C3, "roi_FA", "roi_MD"))
fc <- fit_pooled(q5, c(ctrl = z_ctrl), C3)
fd <- fit_pooled(q5, c(alps = z_s0, ctrl = z_ctrl), C3)
if (length(unique(c(fa$n, fb$n, fc$n, fd$n))) != 1)
  stop("Q5 rows are not fitted on the same patients (region FA or MD missing?)")
add(fit_rows(fa, "Q5", "row_a", "alps", extra = "S0 on patients with a valid contralateral control index"))
add(fit_rows(fb, "Q5", "row_b", "alps", extra = "S0 plus region FA and MD (cohort-specific coefficients, per unit)"))
add(fit_rows(fc, "Q5", "row_c", "ctrl", extra = "control index in place of the ALPS index"))
add(fit_rows(fd, "Q5", "row_d", c("alps", "ctrl"), extra = "ALPS and control index in one model"))
b_diff <- unname(fd$coef["alps"] - fd$coef["ctrl"])
se_diff <- sqrt(fd$var["alps", "alps"] + fd$var["ctrl", "ctrl"] - 2 * fd$var["alps", "ctrl"])
lo_diff <- b_diff - qnorm(0.975) * se_diff
hi_diff <- b_diff + qnorm(0.975) * se_diff
supported <- startsWith(reading_q1, "association supported")
reading_q5 <- if (!supported) {
  "no reading (question 1 is not 'association supported')"
} else if ((lo_diff > 0 || hi_diff < 0) && abs(fd$coef[["alps"]]) > abs(fd$coef[["ctrl"]])) {
  "specific to the ALPS location"
} else {
  "not shown to be specific"
}
add(res_row("Q5", "difference", "pooled", "alps_minus_ctrl", n = fd$n, events = fd$events,
            loghr = b_diff, se = se_diff,
            extra = sprintf("difference of log HR (ALPS - control), Wald from the joint covariance; loghr_95ci=%.6f to %.6f; reading=%s",
                            lo_diff, hi_diff, reading_q5)))


fm <- fit_pooled(d, c(alps = z_s0), c(C3, "mgmt"))
add(fit_rows(fm, "ROB", "mgmt", "alps", extra = "S0 plus MGMT (cohort-specific), patients with known MGMT"))

s0_data <- d[f_s0$keep, ]
X0 <- pooled_design(s0_data, c(alps = z_s0), C3)
xdf <- data.frame(X0, check.names = TRUE)
names(xdf)[1] <- "alps"
xdf$time <- s0_data$time
xdf$event <- s0_data$event
xdf$cohort <- s0_data$cohort
covnames <- setdiff(names(xdf), c("alps", "time", "event", "cohort"))
cph <- coxph(as.formula(paste("Surv(time, event) ~ alps +", paste(covnames, collapse = " + "),
                              "+ strata(cohort)")), data = xdf, ties = "efron")
if (abs(coef(cph)[["alps"]] - f_s0$coef[["alps"]]) > 1e-8) stop("coxph and fit_pooled disagree on S0")
sp <- survSplit(Surv(time, event) ~ ., data = xdf, cut = 365.25, episode = "period")
sp$alps_0_12m <- sp$alps * (sp$period == 1)
sp$alps_after_12m <- sp$alps * (sp$period == 2)
cs <- coxph(as.formula(paste("Surv(tstart, time, event) ~ alps_0_12m + alps_after_12m +",
                             paste(covnames, collapse = " + "), "+ strata(cohort)")),
            data = sp, ties = "efron")
V_split <- vcov(cs)
split_terms <- c("alps_0_12m", "alps_after_12m")
for (tm in split_terms) {
  add(res_row("ROB", "ph_split", "pooled", tm, n = f_s0$n, events = f_s0$events,
              loghr = coef(cs)[[tm]], se = sqrt(V_split[tm, tm]),
              extra = "index coefficient in the first 12 months / after 12 months (365.25 days)"))
}
add(res_row("ROB", "ph_split", "pooled", "after_minus_before", n = f_s0$n, events = f_s0$events,
            loghr = coef(cs)[["alps_after_12m"]] - coef(cs)[["alps_0_12m"]],
            se = sqrt(V_split[split_terms[1], split_terms[1]] + V_split[split_terms[2], split_terms[2]] -
                        2 * V_split[split_terms[1], split_terms[2]]),
            extra = "difference of the two index log HR (after minus before), Wald from the joint covariance"))

if (length(cohorts) == 2) {
  d$alps_x_second <- d[[z_s0]] * (d$cohort == cohorts[2])
  int_term <- paste0("alps:", cohorts[2])
  fi <- fit_pooled(d, setNames(c(z_s0, "alps_x_second"), c("alps", int_term)), C3)
  add(fit_rows(fi, "ROB", "interaction", int_term,
               extra = sprintf("difference in index log HR, %s minus %s", cohorts[2], cohorts[1])))
}


results <- do.call(rbind, rows)
write_results(results, file.path(out_dir, "results_main.csv"))
write_csv(st$scaling, "scaling.csv")
write_csv(data.frame(question = c("Q1", "Q5"), reading = c(reading_q1, reading_q5)), "readings.csv")

cat(sprintf("Q1 (S0, pooled): HR %.3f (%.3f-%.3f); %s\n", exp(w_s0[["loghr"]]),
            exp(w_s0[["lo"]]), exp(w_s0[["hi"]]), reading_q1))
cat(sprintf("Q2: median HR %.3f, permutation p = %.4f\n", exp(t_obs), p_q2))
cat(sprintf("Q5: %s\n", reading_q5))
cat(sprintf("Results written to %s (%d rows) in %.1f min\n", out_dir, nrow(results),
            as.numeric(difftime(Sys.time(), started, units = "mins"))))
