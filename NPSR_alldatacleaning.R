# =============================================================================
# NPSR main study (SEMA3) - Building and cleaning the ESM dataset
# Author: Noemi Struckmeier | 2026-11-30

# =============================================================================
## SET UP
# =============================================================================
# ---- Packages ----------------------------------------------------------------
getwd()
pkgs <- c("dplyr", "tidyr", "readr", "stringr", "lubridate", "psych")
new  <- pkgs[!pkgs %in% installed.packages()[, "Package"]]
if (length(new)) install.packages(new)
invisible(lapply(pkgs, library, character.only = TRUE))

# ---- Input files ---------------------------------------------------------------
# Language and condition are taken from the file names (eng/ger, neg/neu).
files <- c("all_responses_engneg.csv", "all_responses_engneu.csv",
           "all_responses_gerneg.csv", "all_responses_gerneu.csv")

study_day0 <- as.Date("2026-11-08")   # Day 1 = 9 November 2026
n_prompts  <- 7                       # prompts per participant
age_max    <- 100                     # ages above this are typing errors -> NA
min_share  <- 0.8                     # scale mean only if >= 80 % of items answered

# ---- Political orientation (POLID) ----------------------------------------------
polid_offset <- 1

# ---- SAM (Self-Assessment Manikin) ---------------------------------------------
# 1. SAM Arousal: most excited manikin on the LEFT, calmest on the RIGHT -> a high tap value means CALM -> reversed, so that higher = more arousal.
# SAM Valence: happy on the LEFT, unhappy on the RIGHT -> reversed, so that higher = more positive.
sam_arousal_item <- "sam_1"   
sam_valence_item <- "sam_2"   
reverse_arousal  <- TRUE      
reverse_valence  <- TRUE     
sam_max          <- 10        

# ---- Scales ----------------------------------------------------------------------
#   NPSR (T1-T3): the 7 items of the final scale (screening SC09_01-06 and 09)
#   PP-SS: parasocial processing after each news flash, 7 items
#   Political cynicism (T1-T3): Boukes & Boomgaarden (2015), 7 items, 1-5
#   Political interest (T1-T3): 2 items
#   CCAS 2.0 (T1): Climate Change Attitude Survey (Christensen & Knezek, 2016),
#     8 items, 1-5; after reversing, higher = more pro-environmental attitude
#   SME: social media exposure after each news flash, 4 items, 1-5 (own scale)
scales <- list(
  npsr_mean   = c("npsr_01", "npsr_02", "npsr_03", "npsr_04", "npsr_05", "npsr_06", "npsr_09"),
  ppss_mean   = sprintf("ppss_%02d", 1:7),
  polcyn_mean = sprintf("polcyn_%02d", 1:7),
  polin_mean  = sprintf("polin_%02d", 1:2),
  ccas_mean   = sprintf("ccas_%02d", 1:8),
  sme_mean    = sprintf("sme_%02d", 1:4)
)

# ---- Reverse-worded items: c("item" = maximum of the answer scale) ------------
# CCAS 2.0 (questionnaire): 02, 03, 04, 05, 07.
# Political cynicism (questionnaire): 06.
reverse_items <- c("ccas_02" = 5, "ccas_03" = 5, "ccas_04" = 5, "ccas_05" = 5, "ccas_07" = 5,
                   "polcyn_06" = 5)

# ---- Politician codes ------------------------------------------------------------
# POLSEL (politician selected at the start of each survey) differs between the two language versions.
pol_lookup <- tribble(
  ~language, ~polsel, ~politician,
  "English", 1, "Trump",
  "English", 2, "Putin",
  "English", 3, "Vucic",
  "English", 4, "Zelensky",
  "English", 5, "Kurz",
  "English", 6, "Netanyahu",
  "German",  1, "Trump",
  "German",  2, "Weidel",
  "German",  3, "Kickl",
  "German",  4, "Merz",
  "German",  5, "Hoecke",
  "German",  6, "Netanyahu"
)
# suffix of the politician-specific item copies in SEMA3
code_lookup <- c(DT = "Trump", VP = "Putin", AV = "Vucic", VZ = "Zelensky", SK = "Kurz",
                 BN = "Netanyahu", AW = "Weidel", HK = "Kickl", FM = "Merz", BH = "Hoecke")

# =============================================================================
# 1. Load data, survey information and timestamps
# =============================================================================
read_sema <- function(path) {
  read_csv(path, col_types = cols(.default = "c"), na = c("", "NA"),
           name_repair = "minimal", show_col_types = FALSE) %>%
    mutate(source_file = basename(path))
}

raw <- bind_rows(lapply(files, read_sema)) %>%
  mutate(language  = if_else(str_detect(source_file, "eng"), "English", "German"),
         condition = if_else(str_detect(source_file, "neg"), "negative", "neutral"),
         row_id    = row_number())

cat("Rows (survey instances):", nrow(raw), "| participant IDs:", n_distinct(raw$PARTICIPANT_ID), "\n")
print(table(raw$language, raw$condition))

# SEMA3 codes: <no-response> = shown but not answered, <not-shown> = skipped by branching. Both are missing values.
raw <- raw %>%
  mutate(across(everything(), ~ replace(.x, .x %in% c("<no-response>", "<not-shown>"), NA)))

ts <- function(x) dmy_hm(x, tz = "Europe/Vienna", quiet = TRUE)

meta <- raw %>%
  transmute(
    row_id, source_file, language, condition,
    participant_id = PARTICIPANT_ID,
    survey_name    = str_trim(SURVEY_NAME),                 # one name has a trailing space
    survey         = str_extract(survey_name, "^(T1|T2|T3|CI)"),
    scheduled      = ts(SCHEDULED_TS),
    started        = ts(STARTED_TS),
    completed_ts   = ts(COMPLETED_TS),
    expired_ts     = ts(EXPIRED_TS),
    total_rt_sec   = as.numeric(TOTAL_RT) / 1000,
    status = case_when(!is.na(completed_ts) ~ "completed",
                       !is.na(started)      ~ "started, not completed",
                       !is.na(expired_ts)   ~ "expired",
                       TRUE                 ~ "not started"),
    day         = as.integer(as_date(scheduled) - study_day0),
    latency_min = as.numeric(difftime(started, scheduled, units = "mins"))
  )

print(table(survey = meta$survey, status = meta$status))
print(table(survey = meta$survey, day = meta$day))

# =============================================================================
# 2. Extract the answers
# =============================================================================
# The SEMA3 surveys were built by copying, so item IDs do not always match the survey they are in (e.g. the T3 survey contains NPSR-01_T1_DT; some IDs end in _CLONE_...). Each politician has their own copy of every item (suffix _DT = Trump, _AW = Weidel, ...). The time label in the ID is therefore ignored: the time point comes from the survey name, and every column is translated into measure + item number (e.g. NPSR-03_T2_HK -> npsr_03). In each survey instance only one politician branch was shown, so there is one non-missing answer per item.
# Not used: reaction times (_RT), info and end screens (INFO_, ENDE_) and image items (STIMULUS, APPLE, ANDROID), whose _X/_Y values are only tap coordinates. For SAM, _X is the answer (horizontal position), _Y is not used.
pol_codes  <- paste(names(code_lookup), collapse = "|")
meta_cols  <- "^(PARTICIPANT_|STUDY_|SURVEY_|TRIGGER|EXPORT_TZ|START_END|CREATED_TS|SCHEDULED_TS|STARTED_TS|COMPLETED_TS|EXPIRED_TS|UPLOADED_TS|TOTAL_RT|RAND_PROB)"

col_map <- tibble(column = setdiff(names(raw), c("source_file", "language", "condition", "row_id"))) %>%
  filter(!str_detect(column, meta_cols)) %>%
  mutate(
    axis     = str_match(column, "_([XY])$")[, 2],
    base     = str_remove(column, "_CLONE_.*$"),
    pol_code = str_match(base, paste0("_(", pol_codes, ")(_|$)"))[, 2],
    var = case_when(
      str_detect(column, "_RT$")                                    ~ NA_character_,
      str_detect(base, "^(INFO|ENDE|STIM|APPLE|ANDROID)")           ~ NA_character_,
      str_detect(base, "^SAM-0\\d_BASE") & axis == "X"              ~ paste0("sam_base_", str_sub(base, 6, 6)),
      str_detect(base, "^SAM-0\\d") & axis == "X"                   ~ paste0("sam_", str_sub(base, 6, 6)),
      str_detect(base, "^SAM")                                      ~ NA_character_,
      str_detect(base, "^(NPSR|PP-SS|SME|POLCYN|POLIN|MANI|CCAS)-\\d+") ~
        str_replace(str_to_lower(str_match(base, "^([A-Z-]+-\\d+)")[, 2]), "-(\\d+)$", "_\\1") %>%
        str_replace("pp-ss", "ppss"),
      str_detect(base, "^SM-\\d+")                                  ~ paste0("sm_", str_match(base, "^SM-(\\d+)")[, 2]),
      str_detect(base, "^SMT")                                      ~ "smt",
      str_detect(base, "^POLSEL")                                   ~ "polsel",
      str_detect(base, "^NAT-0\\d_TEXT")                            ~ paste0("nat_0", str_sub(base, 6, 6), "_text"),
      str_detect(base, "^NAT-0\\d")                                 ~ paste0("nat_0", str_sub(base, 6, 6)),
      base %in% c("GES", "ALT", "BILD", "POLID", "INFORMED_CONSENT") ~ str_to_lower(base),
      TRUE ~ NA_character_
    )
  )

# Columns that could not be assigned (should be empty or unimportant)
unassigned <- col_map %>%
  filter(is.na(var), !str_detect(column, "_RT$|^(INFO|ENDE|STIM|APPLE|ANDROID)|^SAM.*_Y$"))
cat("Unassigned columns:", if (nrow(unassigned)) paste(unassigned$column, collapse = ", ") else "none", "\n")

answers <- raw %>%
  select(row_id, all_of(col_map$column[!is.na(col_map$var)])) %>%
  pivot_longer(-row_id, names_to = "column", values_to = "value", values_drop_na = TRUE) %>%
  left_join(select(col_map, column, var, pol_code), by = "column")

# Should be 0: two different answers to the same item in one survey instance
conflicts <- answers %>%
  group_by(row_id, var) %>%
  summarise(n_values = n_distinct(value), .groups = "drop") %>%
  filter(n_values > 1)
cat("Conflicting answers:", nrow(conflicts), "\n")

# Politician branch answered in each survey instance (used as a check)
branch <- answers %>%
  filter(!is.na(pol_code)) %>%
  count(row_id, pol_code) %>%
  group_by(row_id) %>% slice_max(n, n = 1, with_ties = FALSE) %>% ungroup() %>%
  select(row_id, branch_code = pol_code)

items <- answers %>%
  group_by(row_id, var) %>%
  summarise(value = first(value), .groups = "drop") %>%
  pivot_wider(names_from = var, values_from = value) %>%
  mutate(across(-c(row_id, any_of(c("nat_01_text", "nat_02_text"))), as.numeric))

d <- meta %>%
  left_join(items,  by = "row_id") %>%
  left_join(branch, by = "row_id") %>%
  mutate(n_answers = rowSums(!is.na(across(any_of(setdiff(names(items), "row_id"))))))

# =============================================================================
# 3. Recode: SAM direction and implausible age
# =============================================================================
rev_sam <- function(x, reverse) if (reverse) (sam_max + 1) - x else x
base_of <- function(item) sub("sam_", "sam_base_", item)

d <- d %>%
  mutate(
    arousal      = rev_sam(.data[[sam_arousal_item]],          reverse_arousal),
    valence      = rev_sam(.data[[sam_valence_item]],          reverse_valence),
    arousal_base = rev_sam(.data[[base_of(sam_arousal_item)]], reverse_arousal),
    valence_base = rev_sam(.data[[base_of(sam_valence_item)]], reverse_valence),
    alt          = ifelse(!is.na(alt) & alt > age_max, NA, alt),
    polid        = polid + polid_offset          # political orientation 1 (left) - 7 (right)
  )

cat("Arousal (higher = more aroused):\n"); print(summary(d$arousal))
cat("Valence (higher = more positive):\n"); print(summary(d$valence))
cat("Political orientation (1 = left ... 7 = right):\n")
d %>% filter(!is.na(polid)) %>% distinct(participant_id, polid) %>% count(polid) %>% print()

# =============================================================================
# 4. Politician
# =============================================================================
# The politician is always taken from POLSEL. In the English neutral study the item IDs of the Putin and Zelensky branches carry the codes of Weidel (_AW) and Merz (_FM), because the items were copied - the check below shows this.
d <- d %>%
  left_join(pol_lookup, by = c("language", "polsel")) %>%
  mutate(politician_branch = unname(code_lookup[branch_code]))

cat("Selected politician (POLSEL) vs. answered item branch:\n")
print(table(selected = d$politician, answered_branch = d$politician_branch, useNA = "ifany"))

# Person level: the politician selected most often. Participants who selected different politicians on different days are flagged (pol_switch).
 pol_person <- d %>%
  filter(!is.na(politician)) %>%
  count(participant_id, politician) %>%
  group_by(participant_id) %>%
  mutate(n_politicians = n()) %>%
  slice_max(n, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  select(participant_id, politician_person = politician, n_politicians)

cat("Participants who selected different politicians:", sum(pol_person$n_politicians > 1), "\n")
d %>%
  filter(!is.na(politician)) %>%
  semi_join(filter(pol_person, n_politicians > 1), by = "participant_id") %>%
  count(participant_id, language, politician) %>%
  print(n = 50)

# =============================================================================
# 5. Participant IDs in more than one study
# =============================================================================
# An ID should appear in only one study. If it appears in two, the study with the most answered items is kept.
multi <- d %>%
  group_by(participant_id) %>%
  filter(n_distinct(source_file) > 1) %>%
  group_by(participant_id, source_file) %>%
  summarise(n_rows = n(), n_answers = sum(n_answers), .groups = "drop")
cat("IDs in more than one study:", n_distinct(multi$participant_id), "\n")
print(multi)

keep_file <- d %>%
  group_by(participant_id, source_file) %>%
  summarise(n_answers = sum(n_answers), .groups = "drop") %>%
  group_by(participant_id) %>%
  slice_max(n_answers, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  select(participant_id, source_file)

d <- d %>% semi_join(keep_file, by = c("participant_id", "source_file"))

# =============================================================================
# 6. One response per prompt
# =============================================================================
# Some prompts were answered twice. Per participant, survey and day one response is kept: completed before not completed, then the one with the most answers, then the earliest. Expired or empty surveys are not kept as responses (they count as missed prompts for compliance).
responses <- d %>%
  filter(n_answers > 0) %>%
  arrange(participant_id, survey, day,
          desc(status == "completed"), desc(n_answers), started) %>%
  group_by(participant_id, survey, day) %>%
  mutate(n_duplicates = n()) %>%
  slice(1) %>%
  ungroup() %>%
  mutate(completed = status == "completed")

cat("Responses with answers:", nrow(responses),
    "| prompts answered more than once:", sum(responses$n_duplicates > 1), "\n")
print(table(survey = responses$survey, status = responses$status))

# =============================================================================
# 7. Reverse-coded items, scale means, reliability and item check
# =============================================================================
# reverse-coded items get the suffix _r and replace the original item in the scale
for (it in names(reverse_items)) {
  responses[[paste0(it, "_r")]] <- (reverse_items[[it]] + 1) - responses[[it]]
  for (s in names(scales)) scales[[s]][scales[[s]] == it] <- paste0(it, "_r")
}

scale_mean <- function(data, items) {
  m <- as.matrix(data[, items])
  ifelse(rowSums(!is.na(m)) >= min_share * length(items), rowMeans(m, na.rm = TRUE), NA_real_)
}
for (s in names(scales)) responses[[s]] <- scale_mean(responses, scales[[s]])

# Cronbach's alpha (raw_alpha)
alpha_of <- function(items, surveys) {
  x <- responses %>% filter(survey %in% surveys) %>% select(all_of(items))
  x <- x[rowSums(!is.na(x)) > 0, ]
  round(psych::alpha(x, warnings = FALSE, check.keys = FALSE)$total$raw_alpha, 2)
}
reliability <- tibble(
  scale = c("NPSR T1", "NPSR T2", "NPSR T3", "PP-SS (all prompts)", "Cynicism T1",
            "Cynicism T2", "Cynicism T3", "Interest T1", "CCAS T1", "SME (all prompts)"),
  alpha = c(alpha_of(scales$npsr_mean, "T1"), alpha_of(scales$npsr_mean, "T2"),
            alpha_of(scales$npsr_mean, "T3"), alpha_of(scales$ppss_mean, c("T1", "CI", "T2", "T3")),
            alpha_of(scales$polcyn_mean, "T1"), alpha_of(scales$polcyn_mean, "T2"),
            alpha_of(scales$polcyn_mean, "T3"), alpha_of(scales$polin_mean, "T1"),
            alpha_of(scales$ccas_mean, "T1"), alpha_of(scales$sme_mean, c("T1", "CI", "T2", "T3")))
)
print(reliability)

# Item check after reversing: corrected item-rest correlation (r_drop) and
# alpha if the item is dropped. All r_drop values should be positive.
item_check <- function(items, surveys, label) {
  x <- responses %>% filter(survey %in% surveys) %>% select(all_of(items))
  x <- x[rowSums(!is.na(x)) > 0, ]
  a <- psych::alpha(x, warnings = FALSE, check.keys = FALSE)
  tibble(scale = label, item = rownames(a$item.stats),
         r_drop = round(a$item.stats$r.drop, 2),
         alpha_if_dropped = round(a$alpha.drop$raw_alpha, 2))
}
bind_rows(
  item_check(scales$polcyn_mean, c("T1", "T2", "T3"), "Political cynicism (T1-T3)"),
  item_check(scales$ccas_mean,   "T1",                "CCAS (T1)")
) %>% print(n = 20)

# =============================================================================
# 8. Compliance and raffle
# =============================================================================
# Compliance = answered prompts / 7. Raffle: >= 75 % (6 prompts) one entry,
# >= 90 % (all 7 prompts) two entries.
compliance <- responses %>%
  group_by(participant_id) %>%
  summarise(n_answered  = n(),
            n_completed = sum(completed),
            has_T1      = any(survey == "T1"),
            has_T2      = any(survey == "T2"),
            has_T3      = any(survey == "T3"),
            n_CI        = sum(survey == "CI"),
            .groups = "drop") %>%
  mutate(compliance     = round(n_answered / n_prompts, 2),
         raffle_entries = case_when(compliance >= 0.90 ~ 2L,
                                    compliance >= 0.75 ~ 1L,
                                    TRUE ~ 0L))

print(summary(compliance$compliance))
print(table(raffle_entries = compliance$raffle_entries))

# =============================================================================
# 9. Long and person datasets
# =============================================================================
# Long dataset (npsr_esm_long): one row per participant and answered prompt.
#   Person-level variables (condition, language, politician, baseline
#   measures) are added to every row.
# Person dataset (npsr_esm_person): one row per participant with baseline
#   measures, compliance, NPSR / cynicism / interest at T1, T2, T3 (wide) and
#   person means of the daily measures.
baseline_vars <- c("informed_consent", "ges", "alt", "bild", "nat_01", "nat_01_text",
                   "nat_02", "nat_02_text", "polid", "arousal_base", "valence_base",
                   "sam_base_1", "sam_base_2", sprintf("sm_%02d", 1:8),
                   sprintf("ccas_%02d", 1:8), scales$ccas_mean, "ccas_mean")

baseline <- responses %>%
  filter(survey == "T1") %>%
  select(participant_id, any_of(unique(baseline_vars)))

person_info <- responses %>%
  distinct(participant_id, language, condition) %>%
  left_join(pol_person, by = "participant_id") %>%
  rename(politician = politician_person) %>%
  mutate(pol_switch = !is.na(n_politicians) & n_politicians > 1) %>%
  select(-n_politicians)

responses <- responses %>% rename(politician_prompt = politician)

daily_vars <- c("survey", "day", "status", "completed", "scheduled", "started", "latency_min",
                "total_rt_sec", "polsel", "politician_prompt",
                sprintf("sme_%02d", 1:4), "sme_mean",
                "arousal", "valence", "sam_1", "sam_2",
                sprintf("ppss_%02d", 1:7), "ppss_mean",
                "mani_01", "mani_02", "smt",
                scales$npsr_mean, "npsr_mean",
                sprintf("polcyn_%02d", 1:7), scales$polcyn_mean, "polcyn_mean",
                sprintf("polin_%02d", 1:2), "polin_mean")

esm_long <- responses %>%
  select(participant_id, any_of(unique(daily_vars))) %>%
  left_join(person_info, by = "participant_id") %>%
  left_join(baseline, by = "participant_id") %>%
  left_join(select(compliance, participant_id, compliance), by = "participant_id") %>%
  mutate(survey    = factor(survey, levels = c("T1", "CI", "T2", "T3")),
         condition = factor(condition, levels = c("neutral", "negative")),
         language  = factor(language)) %>%
  relocate(participant_id, language, condition, politician, survey, day) %>%
  arrange(participant_id, day, survey)

outcomes_wide <- responses %>%
  filter(survey %in% c("T1", "T2", "T3")) %>%
  select(participant_id, survey, npsr_mean, polcyn_mean, polin_mean) %>%
  pivot_wider(names_from = survey, values_from = c(npsr_mean, polcyn_mean, polin_mean))

daily_means <- responses %>%
  group_by(participant_id) %>%
  summarise(across(c(arousal, valence, sme_mean, ppss_mean, smt),
                   ~ mean(.x, na.rm = TRUE), .names = "{.col}_pm"),
            .groups = "drop") %>%
  mutate(across(-participant_id, ~ ifelse(is.nan(.x), NA, .x)))

esm_person <- person_info %>%
  left_join(baseline,      by = "participant_id") %>%
  left_join(compliance,    by = "participant_id") %>%
  left_join(outcomes_wide, by = "participant_id") %>%
  left_join(daily_means,   by = "participant_id") %>%
  arrange(language, condition, participant_id)

cat("Long dataset:", nrow(esm_long), "rows from", n_distinct(esm_long$participant_id), "participants\n")
cat("Person dataset:", nrow(esm_person), "participants\n")

# =============================================================================
# 10. Sample flow, descriptives and saving
# =============================================================================
n_flow <- tibble(
  step = c("Participant IDs in the SEMA3 exports",
           "After removing double study entries",
           "Answered at least one prompt",
           "Answered T1 (baseline)",
           "Answered T1 and T3",
           "Compliance >= 75 %"),
  n = c(n_distinct(raw$PARTICIPANT_ID),
        n_distinct(d$participant_id),
        nrow(esm_person),
        sum(esm_person$has_T1),
        sum(esm_person$has_T1 & esm_person$has_T3),
        sum(esm_person$compliance >= 0.75))
)
print(n_flow)

print(table(language = esm_person$language, condition = esm_person$condition))
print(table(politician = esm_person$politician, condition = esm_person$condition, useNA = "ifany"))
print(table(day = esm_long$day, survey = esm_long$survey))

esm_long %>%
  filter(survey %in% c("T1", "T2", "T3")) %>%
  group_by(condition, survey) %>%
  summarise(n        = n(),
            NPSR     = round(mean(npsr_mean,   na.rm = TRUE), 2),
            cynicism = round(mean(polcyn_mean, na.rm = TRUE), 2),
            interest = round(mean(polin_mean,  na.rm = TRUE), 2),
            arousal  = round(mean(arousal,     na.rm = TRUE), 2),
            .groups = "drop") %>%
  print()

write_csv(esm_long,   "npsr_esm_long.csv")
write_csv(esm_person, "npsr_esm_person.csv")
saveRDS(esm_long,     "npsr_esm_long.rds")
saveRDS(esm_person,   "npsr_esm_person.rds")
write_csv(n_flow,     "npsr_esm_sample_flow.csv")

compliance %>%
  filter(raffle_entries > 0) %>%
  select(participant_id, n_answered, compliance, raffle_entries) %>%
  arrange(desc(compliance)) %>%
  write_csv("npsr_raffle_eligible.csv")

cat("\nSaved: npsr_esm_long, npsr_esm_person (.rds/.csv), npsr_esm_sample_flow.csv,",
    "npsr_raffle_eligible.csv\n")

