source(file.path("survival", "functions.R"))

started <- Sys.time()
N_DATASETS <- 200L
B_CONTROL <- 200L
BETA_POSITIVE <- log(0.80)
EVENT_FRACTION <- c("UCSF-PDGM" = 0.60, "UPENN-GBM" = 0.95)
WEIBULL_SHAPE <- 1.2
MEDIAN_MONTHS <- 15

st <- load_study(outcomes = FALSE)
d <- st$d
if (!all(unique(d$cohort) %in% names(EVENT_FRACTION))) stop("No event fraction defined for a cohort")
grid <- spec_grid()
s0 <- grid[grid$spec == S0_SPEC, ]

rm_perm <- residual_model(d)
donors <- read_donors(d, B_CONTROL)
zcols <- zname(ALPS_VARIANTS)
perm_z <- lapply(seq_len(B_CONTROL), function(k) permuted_data(d, rm_perm, donors[, k])[, zcols])

standardise <- function(x) (x - mean(x, na.rm = TRUE)) / sd(x, na.rm = TRUE)

simulate_outcome <- function(d, beta, seed) {
  set.seed(seed)
  u <- runif(nrow(d))
  lambda <- log(2) / MEDIAN_MONTHS^WEIBULL_SHAPE
  d$time <- NA_real_
  d$event <- NA_real_
  for (co in unique(d$cohort)) {
    r <- which(d$cohort == co)
    v <- standardise(d$core[r])
    e <- standardise(d$edema[r])
    lp <- 0.30 * (d$age[r] - 60) / 10 - 0.35 * d$resection_gtr[r] + 0.25 * v + 0.15 * v^2 +
      0.10 * e + beta * d[[zname(S0_EXPOSURE)]][r]
    t_months <- (-log(u[r]) / (lambda * exp(lp)))^(1 / WEIBULL_SHAPE)
    ok <- !is.na(t_months)
    censor_at <- sort(t_months[ok])[ceiling(EVENT_FRACTION[[co]] * sum(ok))]
    d$time[r] <- pmin(t_months, censor_at) * DAYS_PER_MONTH
    d$event[r] <- as.numeric(t_months <= censor_at)
  }
  d
}

run_negative <- function(i) {
  ds <- simulate_outcome(d, 0, SEED + i)
  f <- fit_spec(ds, s0)
  w <- wald(f, "alps")
  t_obs <- median(curve_loghr(ds, grid))
  t_star <- vapply(seq_len(B_CONTROL), function(k) {
    dk <- ds
    dk[, zcols] <- perm_z[[k]]
    median(curve_loghr(dk, grid))
  }, numeric(1))
  c(dataset = i, loghr = w[["loghr"]], se = w[["se"]], p_s0 = w[["p"]],
    t_obs = t_obs, p_q2 = perm_p_two_sided(t_obs, t_star), events = f$events, n = f$n)
}

run_positive <- function(i) {
  ds <- simulate_outcome(d, BETA_POSITIVE, SEED + 100000L + i)
  f <- fit_spec(ds, s0)
  w <- wald(f, "alps")
  c(dataset = i, loghr = w[["loghr"]], se = w[["se"]], p_s0 = w[["p"]],
    t_obs = NA, p_q2 = NA, events = f$events, n = f$n)
}

neg <- as.data.frame(do.call(rbind, par_lapply(seq_len(N_DATASETS), run_negative)))
pos <- as.data.frame(do.call(rbind, par_lapply(seq_len(N_DATASETS), run_positive)))

in_range <- function(x) x >= 0.02 && x <= 0.09
rej_s0 <- mean(neg$p_s0 < 0.05)
rej_q2 <- mean(neg$p_q2 < 0.05)
mean_pos <- mean(pos$loghr)
power_pos <- mean(pos$p_s0 < 0.05)

controls <- data.frame(
  control = c("negative", "negative", "positive"),
  test = c("S0", "Q2", "S0"),
  beta = c(0, 0, BETA_POSITIVE),
  datasets = N_DATASETS,
  permutations = c(NA, B_CONTROL, NA),
  rejection_rate = c(rej_s0, rej_q2, power_pos),
  mean_loghr = c(mean(neg$loghr), NA, mean_pos),
  criterion = c("rejection rate in [0.02, 0.09]", "rejection rate in [0.02, 0.09]",
                "|mean log HR - log 0.80| <= 0.03; power reported"),
  result = c(if (in_range(rej_s0)) "PASS" else "FAIL",
             if (in_range(rej_q2)) "PASS" else "FAIL",
             if (abs(mean_pos - BETA_POSITIVE) <= 0.03) "PASS" else "FAIL"),
  stringsAsFactors = FALSE
)
out_dir <- results_dir()
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
write.csv(controls, file.path(out_dir, "controls.csv"), row.names = FALSE, na = "")
write.csv(rbind(cbind(control = "negative", neg), cbind(control = "positive", pos)),
          file.path(out_dir, "controls_datasets.csv"), row.names = FALSE, na = "")

cat(sprintf("Negative control, S0 test: rejection %.3f  [%s]\n", rej_s0, controls$result[1]))
cat(sprintf("Negative control, Q2 test: rejection %.3f  [%s]\n", rej_q2, controls$result[2]))
cat(sprintf("Positive control: mean log HR %.4f (target %.4f, HR %.3f); power %.3f  [%s]\n",
            mean_pos, BETA_POSITIVE, exp(mean_pos), power_pos, controls$result[3]))
cat(if (all(controls$result == "PASS")) "ALL CONTROLS PASS\n" else
  "CONTROL FAILURE\n")
cat(sprintf("Wall-clock time: %.1f min on %d cores\n",
            as.numeric(difftime(Sys.time(), started, units = "mins")), n_cores()))
