source(file.path("survival", "functions.R"))

use_seed <- function() {
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  set.seed(SEED)
}

make_permutations <- function(x, B = N_PERM) {
  ids <- sort_ids(x$patient_id)
  pattern <- x$valid_pattern[match(ids, x$patient_id)]
  strata <- sort_ids(unique(pattern))
  out <- matrix("", length(ids), B)
  use_seed()
  for (k in seq_len(B)) {
    for (s in strata) {
      members <- which(pattern == s)
      out[members, k] <- ids[members][sample.int(length(members))]
    }
  }
  colnames(out) <- sprintf("perm_%04d", seq_len(B))
  data.frame(patient_id = ids, out, check.names = FALSE, stringsAsFactors = FALSE)
}

make_folds <- function(ids, event) {
  o <- order(ids, method = "radix")
  ids <- ids[o]
  event <- event[o]
  out <- matrix(NA_integer_, length(ids), N_FOLD_REPS)
  use_seed()
  for (r in seq_len(N_FOLD_REPS)) {
    for (e in c(0, 1)) {
      members <- which(event == e)
      labels <- rep_len(seq_len(N_FOLDS), length(members))
      out[members, r] <- labels[sample.int(length(members))]
    }
  }
  colnames(out) <- sprintf("rep_%02d", seq_len(N_FOLD_REPS))
  data.frame(patient_id = ids, out, check.names = FALSE, stringsAsFactors = FALSE)
}

dir.create(shared_dir(), recursive = TRUE, showWarnings = FALSE)
cohorts <- study_cohorts()

for (co in cohorts) {
  x <- prepare_cohort(read_exposure(co))
  p <- make_permutations(x)
  write.csv(p, permutation_path(co), row.names = FALSE, quote = FALSE)
  cat(sprintf("%s: permutations written (%d patients, %d strata, %d permutations): %s\n",
              co, nrow(p), length(unique(x$valid_pattern)), N_PERM, permutation_path(co)))
}

have_outcomes <- all(vapply(cohorts, function(co) file.exists(outcome_path(co)), logical(1)))
if (have_outcomes) {
  st <- load_study(outcomes = TRUE, cohorts = cohorts)
  for (co in cohorts) {
    rows <- s0_rows(st$d, co)
    fo <- make_folds(st$d$patient_id[rows], st$d$event[rows])
    write.csv(fo, folds_path(co), row.names = FALSE, quote = FALSE)
    cat(sprintf("%s: folds written (%d patients of the S0 model): %s\n", co, nrow(fo), folds_path(co)))
  }
} else {
  cat("Outcome tables not present: fold files not written (they need the event indicator).\n")
}
