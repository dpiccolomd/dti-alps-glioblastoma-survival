source(file.path("survival", "functions.R"))
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(gt)
  library(gtsummary)
})

require_outcomes()
res_dir <- results_dir()
if (!file.exists(file.path(res_dir, "results_main.csv"))) stop("Run 03_analysis.R first: results_main.csv not found in ", res_dir)
tab_dir <- file.path(res_dir, "tables")
fig_dir <- env_or("ALPS_FIGURES_DIR", file.path("results", "figures"))
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

res <- read.csv(file.path(res_dir, "results_main.csv"), stringsAsFactors = FALSE, na.strings = "")
st <- load_study(outcomes = TRUE)
d <- st$d
cohorts <- sort_ids(unique(d$cohort))

NAVY <- "#0072B5"; AMBER <- "#E18727"; RED <- "#BC3C29"; GREEN <- "#20854E"; GREY <- "grey55"
FONT <- "Arial"
theme_paper <- function() {
  theme_classic(base_size = 9, base_family = FONT) +
    theme(axis.text = element_text(colour = "black"),
          axis.line = element_line(linewidth = 0.3),
          axis.ticks = element_line(linewidth = 0.3),
          strip.background = element_blank(),
          strip.text = element_text(face = "bold", size = 9),
          legend.key.height = unit(3.5, "mm"),
          plot.title = element_text(face = "bold", size = 10))
}
save_figure <- function(p, name, width_mm, height_mm) {
  ggsave(file.path(fig_dir, paste0(name, ".png")), p, width = width_mm, height = height_mm,
         units = "mm", dpi = 300, device = "png", type = "cairo", bg = "white")
  ggsave(file.path(fig_dir, paste0(name, ".pdf")), p, width = width_mm, height = height_mm,
         units = "mm", device = cairo_pdf, bg = "white")
}
save_table <- function(df, name, title, notes = character()) {
  write.csv(df, file.path(tab_dir, paste0(name, ".csv")), row.names = FALSE, na = "")
  g <- gt(df) |> tab_header(title = title) |>
    tab_options(table.font.names = FONT, table.font.size = px(12))
  for (n in notes) g <- tab_source_note(g, n)
  gtsave(g, file.path(tab_dir, paste0(name, ".html")))
  gtsave(g, file.path(tab_dir, paste0(name, ".docx")))
}
fmt_hr <- function(hr, lo, hi) ifelse(is.na(lo), sprintf("%.2f", hr), sprintf("%.2f (%.2f-%.2f)", hr, lo, hi))
fmt_p <- function(p) ifelse(is.na(p), "", ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))
pick <- function(q, item, cohort, term) {
  r <- res[res$question == q & res$item == item & res$cohort == cohort & res$term == term, ]
  if (nrow(r) != 1) stop("Result row not found: ", paste(q, item, cohort, term))
  r
}
extra_value <- function(extra, key) {
  m <- regmatches(extra, regexpr(paste0(key, "=[^;]*"), extra))
  if (length(m) == 0) NA_character_ else sub(paste0(key, "="), "", m)
}


t1 <- data.frame(
  cohort = d$cohort,
  age = d$age,
  sex = factor(ifelse(d$sex == "M", "Male", "Female"), levels = c("Female", "Male")),
  resection = factor(ifelse(d$resection_gtr == 1, "Gross-total", "Subtotal"), levels = c("Gross-total", "Subtotal")),
  mgmt = factor(ifelse(is.na(d$mgmt), "Unknown", ifelse(d$mgmt == 1, "Methylated", "Unmethylated")),
                levels = c("Methylated", "Unmethylated", "Unknown")),
  core = d$core_volume_ml, edema = d$edema_volume_ml,
  enhancing = d$enhancing_volume_ml, whole = d$whole_volume_ml,
  alps_contra = d$alps_r25_reor_contra, alps_bilat = d$alps_r25_reor_bilat,
  ctrl_contra = d$ctrl_r25_reor_contra,
  death = d$event == 1
)
tbl1 <- tbl_summary(
  t1, by = cohort, missing = "ifany", missing_text = "Not available",
  label = list(age ~ "Age at scan, years", sex ~ "Sex", resection ~ "Resection (UPENN-GBM: more than 90% resected, or not)",
               mgmt ~ "MGMT promoter", core ~ "Tumor core volume, mL",
               edema ~ "Edema volume, mL", enhancing ~ "Enhancing volume, mL",
               whole ~ "Whole-lesion volume, mL",
               alps_contra ~ "ALPS index, contralateral (2.5 mm, reoriented)",
               alps_bilat ~ "ALPS index, bilateral mean (2.5 mm, reoriented)",
               ctrl_contra ~ "Control index, contralateral",
               death ~ "Deaths during follow-up"),
  statistic = list(all_continuous() ~ "{median} ({p25}-{p75})", all_categorical() ~ "{n} ({p}%)"),
  digits = list(c(alps_contra, alps_bilat, ctrl_contra) ~ 2)
) |> modify_header(label = "**Characteristic**") |>
  modify_footnote_header("Median (interquartile range) or n (%). Primary population.", columns = all_stat_cols())
write.csv(as_tibble(tbl1, col_labels = TRUE), file.path(tab_dir, "table1.csv"), row.names = FALSE, na = "")
g1 <- as_gt(tbl1) |> tab_header(title = "Table 1. Characteristics of the primary population by cohort") |>
  tab_options(table.font.names = FONT, table.font.size = px(12))
gtsave(g1, file.path(tab_dir, "table1.html"))
gtsave(g1, file.path(tab_dir, "table1.docx"))


term_names <- c(alps = "ALPS index, per 1 SD higher", age = "Age, per 10 years", sex = "Male sex",
                resection_gtr = "Gross-total resection (UPENN-GBM: more than 90% resected)", core = "Tumor core volume, per doubling",
                edema = "Edema volume, per doubling")
t2 <- data.frame(Term = unname(term_names), stringsAsFactors = FALSE)
pooled <- pick("Q1", "S0", "pooled", "alps")
t2$`Pooled HR (95% CI)` <- c(fmt_hr(pooled$hr, pooled$lo, pooled$hi), rep("", length(term_names) - 1))
t2$`Pooled P` <- c(fmt_p(pooled$p), rep("", length(term_names) - 1))
for (co in cohorts) {
  r <- lapply(names(term_names), function(tm) pick("Q1", "S0", co, tm))
  t2[[paste(co, "HR (95% CI)")]] <- vapply(r, function(x) fmt_hr(x$hr, x$lo, x$hi), "")
  t2[[paste(co, "P")]] <- vapply(r, function(x) fmt_p(x$p), "")
}
rob_rows <- list(
  list("Robustness: S0 plus MGMT (known MGMT), ALPS index per 1 SD", pick("ROB", "mgmt", "pooled", "alps")),
  list("Robustness: ALPS index per 1 SD, first 12 months", pick("ROB", "ph_split", "pooled", "alps_0_12m")),
  list("Robustness: ALPS index per 1 SD, after 12 months", pick("ROB", "ph_split", "pooled", "alps_after_12m")),
  list("Robustness: ratio of HRs, after vs first 12 months", pick("ROB", "ph_split", "pooled", "after_minus_before"))
)
int_row <- res[res$question == "ROB" & res$item == "interaction", ]
if (nrow(int_row) == 1) rob_rows[[length(rob_rows) + 1]] <- list(
  sprintf("Robustness: ratio of index HRs, %s vs %s", sub("alps:", "", int_row$term), setdiff(cohorts, sub("alps:", "", int_row$term))),
  int_row)
rob <- data.frame(Term = vapply(rob_rows, `[[`, "", 1), stringsAsFactors = FALSE)
for (cl in setdiff(names(t2), "Term")) rob[[cl]] <- ""
rob$`Pooled HR (95% CI)` <- vapply(rob_rows, function(r) fmt_hr(r[[2]]$hr, r[[2]]$lo, r[[2]]$hi), "")
rob$`Pooled P` <- vapply(rob_rows, function(r) fmt_p(r[[2]]$p), "")
t2 <- rbind(t2, rob)
n_line <- paste(c(sprintf("Pooled: %d patients, %d deaths", pooled$n, pooled$events),
                  vapply(cohorts, function(co) { r <- pick("Q1", "S0", co, "alps")
                    sprintf("%s: %d patients, %d deaths", co, r$n, r$events) }, "")), collapse = "; ")
save_table(t2, "table2", "Table 2. Contralateral ALPS index and overall survival (primary analysis, S0)",
           c("Cox models, Efron ties, Wald 95% confidence intervals. ALPS index: contralateral hemisphere, 2.5 mm spheres, reoriented tensor, standardised within cohort. Pooled model: cohort-specific baseline hazards and covariate coefficients, one common index coefficient. Covariate estimates come from each cohort's own model. Robustness rows: pooled S0 model; the 12-month split divides follow-up at 365.25 days from each cohort's time origin, and its P tests the difference between the two periods.",
             n_line,
             paste0("Pre-specified reading: ", extra_value(pooled$extra, "reading"),
                    "; 90% CI of the pooled HR ", extra_value(pooled$extra, "hr_90ci"), ".")))


q3 <- res[res$question == "Q3", ]
q3_index_label <- c(noreor_contra = "Contralateral, not reoriented", noreor_bilat = "Bilateral mean, not reoriented",
                    reor_contra = "Contralateral, reoriented", reor_bilat = "Bilateral mean, reoriented")
q3_index <- vapply(Q3_ANALYSES, function(a) sub("alps_r25_", "", a$exposure), "")
if (!all(q3_index %in% names(q3_index_label))) stop("Table 3: an index variant has no label")
q3_index <- unname(q3_index_label[q3_index])
names(q3_index) <- vapply(Q3_ANALYSES, `[[`, "", "item")
coding_label <- c(high = "High vs low (median split)", low = "Low vs high (mean split)",
                  alps = "Continuous", alps_reversed = "Continuous, reverse-coded")
t3 <- data.frame(
  Analysis = sub("Aygun", "Aygün", sub("_", ", ", q3$item)),
  Cohort = q3$cohort,
  Index = q3_index[q3$item],
  Coding = ifelse(q3$item %in% c("Nath_UCSF", "Aygun_UPENN") & q3$term == "alps", "Continuous, per unit",
                  ifelse(q3$term %in% c("alps", "alps_sd"), "Continuous, per 1 SD higher", coding_label[q3$term])),
  Published = sub("^published=", "", vapply(q3$extra, extra_value, "", key = "published")),
  `Our HR (95% CI)` = fmt_hr(q3$hr, q3$lo, q3$hi),
  n = q3$n, Deaths = q3$events,
  `|Difference in log HR|` = sprintf("%.2f", as.numeric(vapply(q3$extra, extra_value, "", key = "abs_diff_loghr"))),
  `Within 0.15` = ifelse(vapply(q3$extra, extra_value, "", key = "within_0.15") == "TRUE", "Yes", "No"),
  check.names = FALSE, stringsAsFactors = FALSE
)
rownames(t3) <- NULL
save_table(t3, "table3", "Table 3. Published analyses repeated on the same cohorts",
           c("Each model is refitted inside the primary population with the paper's hemisphere, index coding, reference group, covariates and further exclusion. Index: 2.5 mm spheres in every row; bilateral mean = mean of the two hemispheres.",
             "Christodoulou reverse-coded the index and does not state which direction its estimate refers to; both readings are shown. For its published range the difference is to the nearer end of the range.",
             "Not rebuilt: manual correction of regions, manual regions (Aygün), the authors' own preprocessing, midline-shift exclusion, harmonization, tumor location, a perfusion score, biopsy-only patients, a different time origin. Aygün's per-SD estimate is compared with ours per 1 SD of our own index (the paper's SD was 0.307).",
             "Wang 2025 is cited and not repeated: its survival analysis uses the absolute left-right difference of the index split at the median, in UCSF patients aged 18-65 including IDH-mutant tumors with adjustment for IDH status and multicentric tumor, and in UPENN an unlisted random 59 of 400 patients; neither the samples nor the covariates can be rebuilt inside our population of resected IDH-wildtype glioblastoma."))


q5 <- res[res$question == "Q5", ]
model_label <- c(row_a = "(a) ALPS index", row_b = "(b) ALPS index + region FA and MD",
                 row_c = "(c) Control index", row_d = "(d) ALPS and control index",
                 difference = "(d) Difference, ALPS minus control")
term_label <- c(alps = "ALPS index, per 1 SD", ctrl = "Control index, per 1 SD",
                alps_minus_ctrl = "Difference in log HR")
diff_row <- q5$item == "difference"
diff_ci <- as.numeric(strsplit(extra_value(q5$extra[diff_row], "loghr_95ci"), " to ")[[1]])
t4 <- data.frame(
  Model = model_label[q5$item], Term = term_label[q5$term],
  Estimate = ifelse(diff_row, sprintf("%.3f (%.3f to %.3f)", q5$loghr, diff_ci[1], diff_ci[2]),
                    fmt_hr(q5$hr, q5$lo, q5$hi)),
  P = fmt_p(q5$p), n = q5$n, Deaths = q5$events,
  check.names = FALSE, stringsAsFactors = FALSE
)
rownames(t4) <- NULL
reading_q5 <- extra_value(q5$extra[diff_row], "reading")
save_table(t4, "table4", "Table 4. Specificity of the association to the ALPS location",
           c("Pooled Cox models with covariates C3 on primary-population patients with a valid contralateral control index. Estimates are hazard ratios (95% CI) except the difference, which is on the log scale with its Wald 95% interval from the joint covariance.",
             paste0("Pre-specified reading: ", reading_q5, ".")))


curve <- read.csv(file.path(res_dir, "q2_curve.csv"), stringsAsFactors = FALSE)
curve <- curve[order(curve$loghr, curve$spec), ]
curve$rank <- seq_len(nrow(curve))
curve$group <- ifelse(curve$spec == S0_SPEC, "Primary analysis (S0)",
                      ifelse(curve$lo > 1 | curve$hi < 1, "95% CI excludes 1", "95% CI includes 1"))
q2_median <- pick("Q2", "median", "pooled", "alps")
hr_breaks <- c(0.25, 0.33, 0.5, 0.67, 0.8, 1, 1.25, 1.5, 2, 3, 4)
p2a <- ggplot(curve, aes(rank, hr)) +
  geom_hline(yintercept = 1, linewidth = 0.3, colour = GREY, linetype = "dashed") +
  geom_hline(yintercept = q2_median$hr, linewidth = 0.3, colour = RED) +
  geom_linerange(aes(ymin = lo, ymax = hi, colour = group), linewidth = 0.4) +
  geom_point(aes(colour = group), size = 1.3) +
  annotate("text", x = 1, y = max(curve$hi, 1), label = sprintf("Red line: median HR %.2f, permutation P = %s",
           q2_median$hr, fmt_p(q2_median$p)), hjust = 0, vjust = 1, size = 2.7,
           family = FONT, colour = RED) +
  scale_colour_manual(values = c("Primary analysis (S0)" = AMBER, "95% CI excludes 1" = NAVY,
                                 "95% CI includes 1" = GREY), name = NULL) +
  scale_y_log10(breaks = hr_breaks) +
  scale_x_continuous(expand = expansion(add = 0.8)) +
  labs(x = NULL, y = "Hazard ratio per 1 SD higher index\n(95% CI, log scale)") +
  theme_paper() +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), axis.line.x = element_blank(),
        legend.position = "top", legend.justification = "left")
choices <- rbind(
  data.frame(rank = curve$rank, choice = "Sphere radius", level = curve$radius),
  data.frame(rank = curve$rank, choice = "Tensor", level = ifelse(curve$frame == "reoriented", "Reoriented", "Not reoriented")),
  data.frame(rank = curve$rank, choice = "Hemisphere", level = ifelse(curve$hemisphere == "contralateral", "Contralateral", "Bilateral mean")),
  data.frame(rank = curve$rank, choice = "Exclusion", level = ifelse(curve$exclusion == "primary population", "Primary population", "Spheres >= 5 mm from lesion")),
  data.frame(rank = curve$rank, choice = "Covariates", level = c(C1 = "Age, sex", C2 = "+ resection", C3 = "+ tumor volumes")[curve$covariates])
)
choices$choice <- factor(choices$choice, levels = c("Sphere radius", "Tensor", "Hemisphere", "Exclusion", "Covariates"))
choices$level <- factor(choices$level, levels = rev(c("2.5 mm", "5 mm", "Reoriented", "Not reoriented",
                                                      "Contralateral", "Bilateral mean", "Primary population",
                                                      "Spheres >= 5 mm from lesion", "Age, sex", "+ resection",
                                                      "+ tumor volumes")))
choices$s0 <- choices$rank == curve$rank[curve$spec == S0_SPEC]
p2b <- ggplot(choices, aes(rank, level)) +
  geom_point(aes(colour = s0), size = 1.1, show.legend = FALSE) +
  scale_colour_manual(values = c(`FALSE` = NAVY, `TRUE` = AMBER)) +
  facet_grid(choice ~ ., scales = "free_y", space = "free_y", switch = "y") +
  scale_x_continuous(expand = expansion(add = 0.8)) +
  labs(x = "Specifications, ordered by hazard ratio", y = NULL) +
  theme_paper() +
  theme(strip.placement = "outside", strip.text.y.left = element_text(angle = 0, hjust = 1, face = "bold"),
        panel.grid.major.y = element_line(colour = "grey92", linewidth = 0.3), axis.line.y = element_blank(),
        axis.ticks.y = element_blank())
save_figure(p2a / p2b + plot_layout(heights = c(1.1, 1)), "figure2_specification_curve", 180, 150)


if (nrow(curve) != 48 || anyDuplicated(curve$spec)) stop("q2_curve.csv must have 48 distinct specifications")
ts3 <- data.frame(
  Rank = curve$rank,
  `Sphere radius` = curve$radius,
  `Tensor frame` = ifelse(curve$frame == "reoriented", "Reoriented", "Not reoriented"),
  Hemisphere = ifelse(curve$hemisphere == "contralateral", "Contralateral", "Bilateral mean"),
  Exclusion = ifelse(curve$exclusion == "primary population", "Primary population", "Spheres >= 5 mm from lesion"),
  Covariates = curve$covariates,
  Patients = curve$n, Deaths = curve$events,
  `HR (95% CI)` = fmt_hr(curve$hr, curve$lo, curve$hi),
  P = fmt_p(curve$p),
  `Primary analysis` = ifelse(curve$spec == S0_SPEC, "S0", ""),
  check.names = FALSE, stringsAsFactors = FALSE
)
rownames(ts3) <- NULL
save_table(ts3, "table_s3", "Supplementary Table S3. The 48 specifications of question 2, in ascending order of the hazard ratio",
           c("Pooled Cox models, Efron ties, Wald 95% confidence intervals: cohort-specific baseline hazards and covariate coefficients, one common index coefficient. Hazard ratio per 1 SD higher ALPS index, standardised within cohort. Rows in the order of Figure 2 (ascending log hazard ratio).",
             "Covariates: C1, age and sex; C2, C1 plus resection; C3, C2 plus tumor core and edema volumes.",
             "The row marked S0 is the primary analysis (2.5 mm, reoriented tensor, contralateral hemisphere, primary population, C3), reported in Table 2."))


scan <- read.csv(file.path(res_dir, "q4_scan.csv"), stringsAsFactors = FALSE)
marks <- do.call(rbind, lapply(cohorts, function(co) {
  app <- pick("Q4", "apparent", co, "high")
  ms <- pick("Q4", "median_split", co, "high")
  cv <- pick("Q4", "cv", co, "high")
  corr <- pick("Q4", "corrected", co, "high")
  data.frame(cohort = co,
             app_cut = as.numeric(extra_value(app$extra, "cutoff_index")), app_hr = app$hr, app_p = app$p,
             ms_cut = as.numeric(extra_value(ms$extra, "cutoff_index")), ms_hr = ms$hr, ms_p = ms$p,
             cv_hr = cv$hr, corr_p = corr$p)
}))
marks$label <- sprintf("Apparent: HR %.2f, P %s\nCorrected for the search: P %s\nCross-validated: HR %.2f\nMedian split: HR %.2f",
                       marks$app_hr, fmt_p(marks$app_p), fmt_p(marks$corr_p), marks$cv_hr, marks$ms_hr)
key_colours <- c("Apparent (smallest P)" = AMBER, "Cross-validated" = RED, "Median split" = GREEN)
p3a <- ggplot(scan, aes(cutoff_index, hr)) +
  geom_hline(yintercept = 1, linewidth = 0.3, colour = GREY, linetype = "dashed") +
  geom_ribbon(aes(ymin = lo, ymax = hi), fill = NAVY, alpha = 0.15) +
  geom_line(colour = NAVY, linewidth = 0.4) +
  geom_hline(data = marks, aes(yintercept = cv_hr, colour = "Cross-validated"), linewidth = 0.4, linetype = "longdash") +
  geom_point(data = marks, aes(ms_cut, ms_hr, colour = "Median split"), size = 2) +
  geom_point(data = marks, aes(app_cut, app_hr, colour = "Apparent (smallest P)"), size = 2) +
  geom_label(data = marks, aes(x = -Inf, y = Inf, label = label), hjust = -0.03, vjust = 1.05, size = 2.3,
             family = FONT, linewidth = 0, fill = "white", lineheight = 0.95, inherit.aes = FALSE) +
  scale_colour_manual(values = key_colours, name = NULL) +
  scale_y_log10(breaks = hr_breaks,
                expand = expansion(mult = c(0.05, 0.36))) +
  facet_wrap(~ cohort, scales = "free_x") +
  labs(x = NULL, y = "Hazard ratio, high vs low\n(95% CI, log scale)") +
  theme_paper() + theme(legend.position = "top", legend.justification = "left")
p3b <- ggplot(scan, aes(cutoff_index, p)) +
  geom_hline(yintercept = 0.05, linewidth = 0.3, colour = GREY, linetype = "dashed") +
  geom_line(colour = NAVY, linewidth = 0.4) +
  geom_point(data = marks, aes(app_cut, app_p), colour = AMBER, size = 2) +
  geom_point(data = marks, aes(ms_cut, ms_p), colour = GREEN, size = 2) +
  scale_y_continuous(trans = scales::compose_trans("log10", "reverse"),
                     breaks = c(1, 0.5, 0.2, 0.05, 0.01, 0.001, 1e-4, 1e-5), labels = function(x) format(x, scientific = FALSE, drop0trailing = TRUE)) +
  facet_wrap(~ cohort, scales = "free_x") +
  labs(x = "Cut-off of the contralateral ALPS index (patients above = high)",
       y = "P value, likelihood ratio\n(reversed log scale)") +
  theme_paper() + theme(strip.text = element_blank())
save_figure(p3a / p3b + plot_layout(heights = c(1.3, 1)), "figure3_cutoff_scan", 180, 140)


km_parts <- lapply(cohorts, function(co) {
  x <- d[d$cohort == co, ]
  q <- quantile(x[[S0_EXPOSURE]], c(1 / 3, 2 / 3), type = 7, names = FALSE)
  third <- cut(x[[S0_EXPOSURE]], c(-Inf, q, Inf), labels = c("Lowest third", "Middle third", "Highest third"))
  months <- x$time / DAYS_PER_MONTH
  fit <- survfit(Surv(months, x$event) ~ third)
  s <- summary(fit, censored = TRUE)
  grp <- sub("third=", "", as.character(s$strata))
  steps <- rbind(data.frame(cohort = co, group = levels(third), time = 0, surv = 1, censored = FALSE),
                 data.frame(cohort = co, group = grp, time = s$time, surv = s$surv, censored = s$n.event == 0))
  horizon <- floor(max(months) / 12) * 12
  at <- seq(0, horizon, by = 12)
  risk <- summary(fit, times = at, extend = TRUE)
  risk_df <- data.frame(cohort = co, group = sub("third=", "", as.character(risk$strata)),
                        time = risk$time, n_risk = risk$n.risk)
  list(steps = steps, risk = risk_df, range = data.frame(cohort = co, time = c(0, max(months))))
})
steps <- do.call(rbind, lapply(km_parts, `[[`, "steps"))
risk <- do.call(rbind, lapply(km_parts, `[[`, "risk"))
x_range <- do.call(rbind, lapply(km_parts, `[[`, "range"))
km_x <- scale_x_continuous(breaks = seq(0, 240, 12), expand = expansion(mult = 0.03))
third_levels <- c("Highest third", "Middle third", "Lowest third")
steps$group <- factor(steps$group, levels = third_levels)
risk$group <- factor(risk$group, levels = rev(third_levels))
third_colours <- c("Highest third" = NAVY, "Middle third" = AMBER, "Lowest third" = RED)
p4a <- ggplot(steps, aes(time, surv, colour = group)) +
  geom_step(linewidth = 0.45) +
  geom_point(data = steps[steps$censored, ], shape = 3, size = 0.8, stroke = 0.3, show.legend = FALSE) +
  geom_blank(data = x_range, aes(x = time), inherit.aes = FALSE) +
  scale_colour_manual(values = third_colours, name = "Contralateral ALPS index") +
  km_x +
  scale_y_continuous(limits = c(0, 1), labels = function(x) paste0(round(100 * x), "%")) +
  facet_wrap(~ cohort, scales = "free_x") +
  labs(x = "Months", y = "Overall survival") +
  theme_paper() + theme(legend.position = "top", legend.justification = "left")
p4b <- ggplot(risk, aes(time, group, label = n_risk, colour = group)) +
  geom_text(size = 2.4, family = FONT, show.legend = FALSE) +
  geom_blank(data = x_range, aes(x = time), inherit.aes = FALSE) +
  scale_colour_manual(values = third_colours) +
  km_x +
  coord_cartesian(clip = "off") +
  facet_wrap(~ cohort, scales = "free_x") +
  labs(x = NULL, y = NULL, title = "Number at risk") +
  theme_paper() +
  theme(strip.text = element_blank(), axis.line = element_blank(), axis.ticks = element_blank(),
        axis.text.x = element_blank(), plot.title = element_text(size = 8, face = "plain"))
save_figure(p4a / p4b + plot_layout(heights = c(1, 0.22)), "figure4_km_thirds", 180, 110)

cat("Tables written to", tab_dir, "\nFigures written to", fig_dir, "\n")
