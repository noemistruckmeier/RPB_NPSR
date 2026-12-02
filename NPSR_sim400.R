# =============================================================================
# NPSR main study - Simulated dataset with 400 participants based on the real data
# Author: Noemi Struckmeier
#
# HOW THE DATA ARE SIMULATED
# The simulation copies the real data step by step, in the order in which the variables were measured. Every step is a model estimated on the REAL data,so the effects in the simulated data are simulating the effects found in the real data:
#   1. Baseline (T1): smoothed bootstrap of real participants (language, politician, demographics,     political orientation, CCAS, baseline arousal, social media use, NPSR, cynicism and interest at T1
#-> keeps the T1 correlations, including those with the confounders, and the skewed distribution of NPSR). Condition is randomly assigned (50/50).
#   2. Daily measures (Days 1-7), each a mixed model with a random intercept per participant, estimated on the real data: 
#         arousal ~ NPSR T1 + baseline arousal + condition + day + political orientation + CCA --> (H2,            path a) 
#        valence ~ NPSR T1 + condition + day
#        SME     ~ social media use + condition + day                (H3)
#        PP-SS   ~ NPSR T1 + arousal + condition + day
#   3. T2 and T3: lagged regressions estimated on the real transitions (T1 -> T2 and T2 -> T3):
#        NPSR      ~ NPSR before + condition + political orientation + CCAS
#        cynicism  ~ cynicism before + NPSR + arousal in the interval + SME in
#                    the interval + NPSR x SME + condition + NPSR x condition
#                    + political orientation + CCAS
#        interest  ~ the same                                  (H1, H2 b, H3, H4)
# Political orientation and CCAS are included in the generating models so that the simulated data contain the same confounding as the real data. If there are too few complete real cases, simpler models are used (as printed in the output).
#   4. Missing data ("biases"): which prompts were answered is simulated with a model estimated on the real response pattern (day, condition, answered the previous prompt -> dropout). Surveys that were started but not finished are copied with the real share of break-offs per measure.
#
# LIMITS: only the relationships that are part of these models are copied.The real estimates are based on few participants, so they are uncertain!
# =============================================================================

# ---- Packages ---------------------------------------------------------------
getwd()
pkgs <- c("dplyr", "tidyr", "readr", "lme4")
new  <- pkgs[!pkgs %in% installed.packages()[, "Package"]]
if (length(new)) install.packages(new)
invisible(lapply(pkgs, library, character.only = TRUE))

# ---- SETTINGS ---------------------------------------------------------------
real_file   <- "npsr_esm_long.rds"
n_sim       <- 400            # number of simulated participants
seed        <- 2026           
smooth_h    <- 0.25           # smoothing of the bootstrapped T1 scale scores
set.seed(seed)

# ---- Helper functions -------------------------------------------------------
clamp     <- function(x, lo, hi) pmin(pmax(x, lo), hi)
round_to  <- function(x, step) round(x / step) * step
first_obs <- function(x) { x <- x[!is.na(x)]; if (length(x)) x[1] else NA }
row_mean  <- function(data, cols) {
  m <- rowMeans(as.matrix(data[, cols]), na.rm = TRUE)
  m[is.nan(m)] <- NA
  m
}
mean_na <- function(x) { m <- mean(x, na.rm = TRUE); if (is.nan(m)) NA else m }

# Bring a long dataset (real or simulated) into the format used below
prep_long <- function(long) {
  needed <- c("arousal", "valence", "arousal_base", "valence_base")
  if (!all(needed %in% names(long))) {
    stop("Variables ", paste(setdiff(needed, names(long)), collapse = ", "),
         " are missing. Run the new NPSR_ESM_cleaning.R first.")
  }
  if (!"sme_mean" %in% names(long)) long$sme_mean <- row_mean(long, sprintf("sme_%02d", 1:4))
  if (!"sm_mean"  %in% names(long)) long$sm_mean  <- row_mean(long, sprintf("sm_%02d", 1:8))
  long %>%
    mutate(survey   = as.character(survey),
           negative = as.integer(condition == "negative"))
}

# Person-level, daily and transition datasets used to estimate the models
build_inputs <- function(long) {
  long <- prep_long(long)

  person <- long %>%
    group_by(participant_id) %>%
    summarise(negative   = first(negative),
              language   = first(language),
              politician = first_obs(politician),
              across(c(ges, alt, bild, polid, ccas_mean, arousal_base, valence_base, sm_mean),
                     first_obs),
              .groups = "drop")

  waves <- long %>%
    filter(survey %in% c("T1", "T2", "T3")) %>%
    select(participant_id, survey, npsr = npsr_mean, cyn = polcyn_mean, int = polin_mean) %>%
    pivot_wider(names_from = survey, values_from = c(npsr, cyn, int),
                names_sep = "_", values_fn = mean_na)
  for (v in c(outer(c("npsr", "cyn", "int"), c("T1", "T2", "T3"), paste, sep = "_"))) {
    if (!v %in% names(waves)) waves[[v]] <- NA_real_
  }

  interval_mean <- function(var, days, name) {
    long %>%
      filter(day %in% days) %>%
      group_by(participant_id) %>%
      summarise(!!name := mean_na(.data[[var]]), .groups = "drop")
  }

  pw <- person %>%
    left_join(waves, by = "participant_id") %>%
    left_join(interval_mean("arousal",  1:3, "arousal_i1"), by = "participant_id") %>%
    left_join(interval_mean("arousal",  4:6, "arousal_i2"), by = "participant_id") %>%
    left_join(interval_mean("sme_mean", 1:3, "sme_i1"),     by = "participant_id") %>%
    left_join(interval_mean("sme_mean", 4:6, "sme_i2"),     by = "participant_id")

  daily <- long %>%
    select(participant_id, day, arousal, valence, sme_mean, ppss_mean) %>%
    left_join(select(pw, participant_id, negative, npsr_T1, arousal_base, sm_mean,
                     polid, ccas_mean),
              by = "participant_id")

  trans <- bind_rows(
    pw %>% transmute(participant_id, interval = 1, negative, polid, ccas_mean,
                     npsr_prev = npsr_T1, npsr = npsr_T2, cyn_prev = cyn_T1, cyn = cyn_T2,
                     int_prev = int_T1, int = int_T2, arousal_int = arousal_i1, sme_int = sme_i1),
    pw %>% transmute(participant_id, interval = 2, negative, polid, ccas_mean,
                     npsr_prev = npsr_T2, npsr = npsr_T3, cyn_prev = cyn_T2, cyn = cyn_T3,
                     int_prev = int_T2, int = int_T3, arousal_int = arousal_i2, sme_int = sme_i2)
  )

  list(long = long, pw = pw, daily = daily, trans = trans)
}

# Models that generate the data (estimated on the real data)
# Confounders used in the generating models
conf_terms <- "polid + ccas_mean"
conf_vars  <- c("polid", "ccas_mean")

# Cynicism / interest at the next wave. Interactions and confounders need enough complete real cases; otherwise a simpler model is used.
transition_formula <- function(y, trans) {
  full   <- sprintf("%s ~ %s_prev + npsr + arousal_int + sme_int + npsr:sme_int + negative + npsr:negative + %s", y, y, conf_terms)
  simple <- sprintf("%s ~ %s_prev + npsr + arousal_int + sme_int + negative + %s", y, y, conf_terms)
  basic  <- sprintf("%s ~ %s_prev + npsr + arousal_int + sme_int + negative", y, y)
  vars   <- c(y, paste0(y, "_prev"), "npsr", "arousal_int", "sme_int", "negative", conf_vars)
  n_cc   <- sum(complete.cases(trans[, vars]))
  as.formula(if (n_cc >= 40) full else if (n_cc >= 25) simple else basic)
}
npsr_formula <- function(trans) {
  vars <- c("npsr", "npsr_prev", "negative", conf_vars)
  if (sum(complete.cases(trans[, vars])) >= 20) {
    as.formula(paste("npsr ~ npsr_prev + negative +", conf_terms))
  } else {
    npsr ~ npsr_prev + negative
  }
}

fit_generators <- function(inputs, formulas = NULL) {
  f <- if (is.null(formulas)) list(npsr = npsr_formula(inputs$trans),
                                   cyn  = transition_formula("cyn", inputs$trans),
                                   int  = transition_formula("int", inputs$trans)) else formulas
  ctrl <- lmerControl(check.conv.singular = "ignore")
  list(
    arousal = lmer(as.formula(paste("arousal ~ npsr_T1 + arousal_base + negative + day +",
                                    conf_terms, "+ (1 | participant_id)")),
                   data = inputs$daily, control = ctrl),
    valence = lmer(valence ~ npsr_T1 + negative + day + (1 | participant_id),
                   data = inputs$daily, control = ctrl),
    sme     = lmer(sme_mean ~ sm_mean + negative + day + (1 | participant_id),
                   data = inputs$daily, control = ctrl),
    ppss    = lmer(ppss_mean ~ npsr_T1 + arousal + negative + day + (1 | participant_id),
                   data = inputs$daily, control = ctrl),
    npsr    = lm(f$npsr, data = inputs$trans),
    cyn     = lm(f$cyn, data = inputs$trans),
    int     = lm(f$int, data = inputs$trans),
    formulas = f
  )
}

# Simulate from a fitted lmer: fixed part + person intercept + residual
re_sd <- function(model) attr(VarCorr(model)[[1]], "stddev")[[1]]
sim_lmer <- function(model, newdata, u) {
  tt <- delete.response(terms(lme4::nobars(formula(model))))
  X  <- model.matrix(tt, newdata)
  drop(X %*% fixef(model)) + u[newdata$sim_id] + rnorm(nrow(newdata), 0, sigma(model))
}
sim_lm <- function(model, newdata) {
  unname(predict(model, newdata = newdata)) + rnorm(nrow(newdata), 0, sigma(model))
}

# =============================================================================
# 1. Real data: inputs and generating models
# =============================================================================
real   <- readRDS(real_file)
inputs <- build_inputs(real)
gen    <- fit_generators(inputs)

cat("Real participants:", nrow(inputs$pw), "\n")
cat("Transition model NPSR:     ", deparse(gen$formulas$npsr), "\n")
cat("Transition model cynicism:", deparse(gen$formulas$cyn, width.cutoff = 500), "\n")
cat("Transition model interest:", deparse(gen$formulas$int, width.cutoff = 500), "\n")

# observed ranges of the SAM items (keep the real scale range)
sam_rng <- range(c(inputs$long$arousal, inputs$long$valence), na.rm = TRUE)

# =============================================================================
# 2. Baseline: smoothed bootstrap of real participants
# =============================================================================
pool <- inputs$pw %>%
  mutate(alt = ifelse(alt > 100, NA, alt)) %>%          # implausible age (typo) -> NA
  filter(!is.na(npsr_T1), !is.na(cyn_T1), !is.na(int_T1),
         !is.na(arousal_base), !is.na(sm_mean), !is.na(polid), !is.na(ccas_mean))
cat("Real participants used for the baseline bootstrap:", nrow(pool), "\n")
if (nrow(pool) < 15) stop("Too few complete real T1 cases for the bootstrap.")

# variance-preserving smoothed bootstrap: adds a little noise so that the 400
# simulated participants are not exact copies of the real ones
smooth <- function(x, h = smooth_h) {
  m <- mean(x); s <- sd(x)
  m + (x - m + rnorm(length(x), 0, h * s)) / sqrt(1 + h^2)
}

n_gen <- ceiling(n_sim * 1.6)    # more than needed: some never answer a prompt
persons <- pool[sample(nrow(pool), n_gen, replace = TRUE), ] %>%
  transmute(language, politician, ges, alt, bild, polid, ccas_mean, arousal_base, valence_base,
            sm_mean,
            npsr_T1 = round_to(clamp(smooth(npsr_T1), 1, 5), 1 / 7),
            cyn_T1  = round_to(clamp(smooth(cyn_T1),  1, 5), 1 / 7),
            int_T1  = round_to(clamp(smooth(int_T1),  1, 5), 1 / 2)) %>%
  mutate(sim_id   = row_number(),
         negative = sample(rep(0:1, length.out = n_gen)))      # random assignment

# =============================================================================
# 3. Daily measures (Days 1-7), complete ("as if everybody answered")
# =============================================================================
u_arousal <- rnorm(n_gen, 0, re_sd(gen$arousal))
u_valence <- rnorm(n_gen, 0, re_sd(gen$valence))
u_sme     <- rnorm(n_gen, 0, re_sd(gen$sme))
u_ppss    <- rnorm(n_gen, 0, re_sd(gen$ppss))

daily <- tidyr::crossing(sim_id = persons$sim_id, day = 1:7) %>%
  left_join(persons, by = "sim_id")

daily$arousal   <- round(clamp(sim_lmer(gen$arousal, daily, u_arousal), sam_rng[1], sam_rng[2]))
daily$valence   <- round(clamp(sim_lmer(gen$valence, daily, u_valence), sam_rng[1], sam_rng[2]))
daily$sme_mean  <- round_to(clamp(sim_lmer(gen$sme,  daily, u_sme),  1, 5), 1 / 4)
daily$ppss_mean <- round_to(clamp(sim_lmer(gen$ppss, daily, u_ppss), 1, 5), 1 / 7)

interval_means <- daily %>%
  group_by(sim_id) %>%
  summarise(arousal_i1 = mean(arousal[day %in% 1:3]),  arousal_i2 = mean(arousal[day %in% 4:6]),
            sme_i1     = mean(sme_mean[day %in% 1:3]), sme_i2     = mean(sme_mean[day %in% 4:6]),
            .groups = "drop")
persons <- left_join(persons, interval_means, by = "sim_id")

# =============================================================================
# 4. T2 and T3: lagged models
# =============================================================================
next_wave <- function(p, from, to, interval) {
  nd <- tibble(negative    = p$negative,
               polid       = p$polid,
               ccas_mean   = p$ccas_mean,
               npsr_prev   = p[[paste0("npsr_", from)]],
               cyn_prev    = p[[paste0("cyn_",  from)]],
               int_prev    = p[[paste0("int_",  from)]],
               arousal_int = p[[paste0("arousal_i", interval)]],
               sme_int     = p[[paste0("sme_i", interval)]])
  nd$npsr <- round_to(clamp(sim_lm(gen$npsr, nd), 1, 5), 1 / 7)
  p[[paste0("npsr_", to)]] <- nd$npsr
  p[[paste0("cyn_",  to)]] <- round_to(clamp(sim_lm(gen$cyn, nd), 1, 5), 1 / 7)
  p[[paste0("int_",  to)]] <- round_to(clamp(sim_lm(gen$int, nd), 1, 5), 1 / 2)
  p
}
persons <- next_wave(persons, "T1", "T2", 1)
persons <- next_wave(persons, "T2", "T3", 2)

# =============================================================================
# 5. Missing data: which prompts were answered (real response pattern)
# =============================================================================
resp_real <- tidyr::crossing(participant_id = inputs$pw$participant_id, day = 1:7) %>%
  left_join(select(inputs$pw, participant_id, negative), by = "participant_id") %>%
  left_join(inputs$long %>% distinct(participant_id, day) %>% mutate(answered = 1L),
            by = c("participant_id", "day")) %>%
  mutate(answered = coalesce(answered, 0L)) %>%
  arrange(participant_id, day) %>%
  group_by(participant_id) %>%
  mutate(prev = lag(answered)) %>%
  ungroup()

p_day1 <- resp_real %>% filter(day == 1) %>% group_by(negative) %>%
  summarise(p = mean(answered), .groups = "drop")
m_resp <- glm(answered ~ factor(day) + negative + prev, family = binomial,
              data = filter(resp_real, day > 1))

resp <- matrix(0L, n_gen, 7)
resp[, 1] <- rbinom(n_gen, 1, p_day1$p[match(persons$negative, p_day1$negative)])
for (dd in 2:7) {
  nd <- data.frame(day = dd, negative = persons$negative, prev = resp[, dd - 1])
  resp[, dd] <- rbinom(n_gen, 1, predict(m_resp, newdata = nd, type = "response"))
}

# keep the first n_sim simulated participants who answered at least one prompt (as in the real data: only participants with at least one answer)
keep <- which(rowSums(resp) > 0)
if (length(keep) < n_sim) stop("Increase n_gen: not enough simulated participants answered.")
keep    <- keep[1:n_sim]
persons <- persons[keep, ] %>% mutate(row = row_number(), compliance = rowSums(resp[keep, ]) / 7)
resp    <- resp[keep, ]

# ---- break-offs within answered prompts (started, not completed) ------------
# Real share of answered prompts in which each measure was reached, in the order of the questionnaire (cumulative minimum = once a participant stops, all later measures are missing)
measure_order <- list(
  T1 = c("baseline", "sme", "sam", "ppss", "npsr", "cyn", "int"),
  CI = c("sme", "sam", "ppss"),
  T2 = c("sme", "sam", "ppss", "npsr", "cyn", "int"),
  T3 = c("sme", "sam", "ppss", "npsr", "cyn", "int")
)
observed_real <- inputs$long %>%
  transmute(survey,
            baseline = !is.na(ges) | !is.na(sm_mean),
            sme  = !is.na(sme_mean),
            sam  = !is.na(arousal) | !is.na(valence),
            ppss = !is.na(ppss_mean),
            npsr = !is.na(npsr_mean),
            cyn  = !is.na(polcyn_mean),
            int  = !is.na(polin_mean))
reach_share <- lapply(names(measure_order), function(s) {
  x <- observed_real %>% filter(survey == s) %>% select(all_of(measure_order[[s]]))
  cummin(colMeans(x))
})
names(reach_share) <- names(measure_order)

# =============================================================================
# 6. Build the long dataset (one row per answered prompt)
# =============================================================================
survey_of_day <- c("T1", "CI", "CI", "T2", "CI", "CI", "T3")

sim_long <- daily %>%
  filter(sim_id %in% persons$sim_id) %>%
  select(sim_id, day, arousal, valence, sme_mean, ppss_mean) %>%
  left_join(select(persons, -c(arousal_i1, arousal_i2, sme_i1, sme_i2)), by = "sim_id") %>%
  mutate(answered = resp[cbind(row, day)]) %>%
  filter(answered == 1) %>%
  mutate(
    survey      = survey_of_day[day],
    npsr_mean   = case_when(survey == "T1" ~ npsr_T1, survey == "T2" ~ npsr_T2, survey == "T3" ~ npsr_T3),
    polcyn_mean = case_when(survey == "T1" ~ cyn_T1,  survey == "T2" ~ cyn_T2,  survey == "T3" ~ cyn_T3),
    polin_mean  = case_when(survey == "T1" ~ int_T1,  survey == "T2" ~ int_T2,  survey == "T3" ~ int_T3),
    u_stop      = runif(n())
  )

# apply break-offs: a measure is missing if the participant stopped before it
reached <- function(survey, measure, u) {
  share <- vapply(seq_along(survey), function(i) {
    s <- reach_share[[survey[i]]]
    if (measure %in% names(s)) s[[measure]] else 1
  }, numeric(1))
  u < share
}
sim_long <- sim_long %>%
  mutate(
    r_sme  = reached(survey, "sme",  u_stop),
    r_sam  = reached(survey, "sam",  u_stop),
    r_ppss = reached(survey, "ppss", u_stop),
    r_npsr = reached(survey, "npsr", u_stop),
    r_cyn  = reached(survey, "cyn",  u_stop),
    r_int  = reached(survey, "int",  u_stop),
    r_base = reached(survey, "baseline", u_stop),
    sme_mean    = ifelse(r_sme,  sme_mean,    NA),
    arousal     = ifelse(r_sam,  arousal,     NA),
    valence     = ifelse(r_sam,  valence,     NA),
    ppss_mean   = ifelse(r_ppss, ppss_mean,   NA),
    npsr_mean   = ifelse(r_npsr, npsr_mean,   NA),
    polcyn_mean = ifelse(r_cyn,  polcyn_mean, NA),
    polin_mean  = ifelse(r_int,  polin_mean,  NA),
    completed   = case_when(survey == "CI" ~ r_ppss, TRUE ~ r_int),
    status      = ifelse(completed, "completed", "started, not completed")
  )

# baseline variables are only known if T1 was answered and the baseline part reached
baseline_known <- sim_long %>%
  filter(survey == "T1") %>%
  transmute(sim_id, baseline_known = r_base)
sim_long <- sim_long %>%
  left_join(baseline_known, by = "sim_id") %>%
  mutate(baseline_known = coalesce(baseline_known, FALSE),
         across(c(ges, alt, bild, polid, ccas_mean, arousal_base, valence_base, sm_mean),
                ~ ifelse(baseline_known, .x, NA)))

# final structure (same variable names as npsr_esm_long)
sim_long <- sim_long %>%
  mutate(participant_id = sprintf("sim%04d", sim_id),
         condition = factor(ifelse(negative == 1, "negative", "neutral"),
                            levels = c("neutral", "negative")),
         survey = factor(survey, levels = c("T1", "CI", "T2", "T3")))
sim_long <- sim_long %>%
  select(participant_id, language, condition, politician, survey, day, status, completed,
         arousal, valence, sme_mean, ppss_mean,
         npsr_mean, polcyn_mean, polin_mean,
         ges, alt, bild, polid, ccas_mean, arousal_base, valence_base, sm_mean, compliance) %>%
  arrange(participant_id, day)

saveRDS(sim_long, "npsr_sim400_long.rds")
write_csv(sim_long, "npsr_sim400_long.csv")
cat("Simulated dataset saved:", nrow(sim_long), "rows,",
    n_distinct(sim_long$participant_id), "participants\n")

# =============================================================================
# 7. Validation: are the effects and biases the same as in the real data?
# =============================================================================
# (a) Missing data: share of participants answering each prompt
answer_rates <- bind_rows(
  inputs$long %>% distinct(participant_id, day) %>% count(day) %>%
    mutate(share = n / n_distinct(inputs$long$participant_id), data = "real"),
  sim_long %>% distinct(participant_id, day) %>% count(day) %>%
    mutate(share = n / n_distinct(sim_long$participant_id), data = "simulated")
) %>%
  select(data, day, share) %>%
  pivot_wider(names_from = data, values_from = share) %>%
  mutate(across(c(real, simulated), ~ round(.x, 2)))
print(answer_rates)

# (b) Means and SDs by condition and wave
describe <- function(long, label) {
  prep_long(long) %>%
    filter(survey %in% c("T1", "T2", "T3")) %>%
    group_by(condition, survey) %>%
    summarise(across(c(npsr_mean, polcyn_mean, polin_mean),
                     list(M = ~ mean(.x, na.rm = TRUE), SD = ~ sd(.x, na.rm = TRUE))),
              .groups = "drop") %>%
    mutate(data = label)
}
desc_compare <- bind_rows(describe(real, "real"), describe(sim_long, "simulated")) %>%
  mutate(across(where(is.double), ~ round(.x, 2))) %>%
  arrange(condition, survey, data)
print(desc_compare, n = 50, width = Inf)

# (c) The generating models estimated again on the simulated data:
#     the coefficients should be close to the real ones
sim_inputs <- build_inputs(sim_long)
gen_sim    <- fit_generators(sim_inputs, formulas = gen$formulas)

coef_tab <- function(models, label) {
  bind_rows(lapply(c("arousal", "valence", "sme", "ppss", "npsr", "cyn", "int"), function(m) {
    b <- if (inherits(models[[m]], "merMod")) fixef(models[[m]]) else coef(models[[m]])
    tibble(model = m, term = names(b), estimate = unname(b))
  })) %>% mutate(data = label)
}
coef_compare <- bind_rows(coef_tab(gen, "real"), coef_tab(gen_sim, "simulated")) %>%
  pivot_wider(names_from = data, values_from = estimate) %>%
  mutate(across(c(real, simulated), ~ round(.x, 3)))
print(coef_compare, n = 100)

write_csv(answer_rates, "sim400_validation_answer_rates.csv")
write_csv(desc_compare, "sim400_validation_descriptives.csv")
write_csv(coef_compare, "sim400_validation_coefficients.csv")

