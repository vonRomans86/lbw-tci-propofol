# =============================================================================
# 07_sensitivity.R — analisi di sensibilità dell'analisi primaria (MDPE, MDAPE)
#   S1 esclusione degli studi di derivazione del modello (DERIVATION_STUDIES)
#   S2 esclusione dei prelievi entro BOLUS_WINDOW min da un bolo
#   S3 esclusione del valore corretto (CP_CORRETTA = 1)
#   S4 leave-one-study-out
#   S5 Schnider con covariata ricentrata (solo se nel dataset esistono le colonne
#      CP_SCHNIDERRC_<FORMULA>, da generare con il simulatore Python)
# Output: output/tables/07_sensitivity.xlsx
# =============================================================================
source("00_setup.R")

pk <- load_rds("pk_long")
METS <- c("MDPE", "MDAPE")

run <- function(pk_sub, label) {
  r <- primary_tests(compute_varvel(pk_sub), metrics = METS)
  list(global = mutate(r$global, analysis = label, .before = 1),
       pairwise = mutate(r$pairwise, analysis = label, .before = 1))
}

# S1: per ciascun modello si escludono i suoi studi di derivazione
s1 <- map(MODELS, \(mod) {
  excl <- DERIVATION_STUDIES[[mod]]
  if (!length(excl)) return(NULL)
  if (all(levels(pk$STUDIO) %in% excl)) {
    message("S1 non applicabile a ", mod, ": tutti gli studi sono stati usati per sviluppare il modello")
    return(NULL)
  }
  r <- run(pk |> filter(!STUDIO %in% excl), paste("S1 without", paste(excl, collapse = "+")))
  map(r, \(x) filter(x, MODEL == mod))
}) |> compact()

analyses <- c(
  list(run(pk, "Main analysis")),
  s1,
  list(run(pk |> filter(!NEAR_BOLUS), sprintf("S2 without samples < %g min after a bolus", BOLUS_WINDOW)),
       run(pk |> filter(CP_CORRETTA == 0), "S3 without corrected sample")),
  map(levels(pk$STUDIO), \(s) run(pk |> filter(STUDIO != s), paste("S4 leave out", s)))
)

# S5: Schnider ricentrato (colonne prodotte da python/simulazioni_aggiuntive.py)
rc_file <- file.path(SIM_DIR, "schnider_ricentrato.csv")
if (file.exists(rc_file)) {
  samples <- load_rds("samples")
  rc <- read_csv(rc_file, show_col_types = FALSE)
  stopifnot(nrow(rc) == nrow(samples), all(rc$ID_SOGGETTO == samples$ID_SOGGETTO),
            all(rc$TEMPO_min == samples$TEMPO_min))
  pk_rc <- rc |>
    mutate(SAMPLE_ID = samples$SAMPLE_ID) |>
    select(SAMPLE_ID, starts_with("CP_SCHNIDERRC_")) |>
    pivot_longer(-SAMPLE_ID, names_to = "FORMULA", names_prefix = "CP_SCHNIDERRC_",
                 values_to = "CP_RC") |>
    mutate(FORMULA = factor(FORMULA, levels = FORMULAS))
  pk_s5 <- pk |> filter(MODEL == "SCHNIDER") |>
    left_join(pk_rc, by = c("SAMPLE_ID", "FORMULA")) |>
    mutate(CP_PRED = CP_RC, PE = (CP_OSS - CP_PRED) / CP_PRED * 100,
           LPE = log(CP_OSS / CP_PRED)) |>
    select(-CP_RC) |>
    bind_rows(pk |> filter(MODEL == "ELEVELD"))
  r5 <- run(pk_s5, "S5 Schnider with re-centred LBM covariate")
  analyses <- c(analyses, list(map(r5, \(x) filter(x, MODEL == "SCHNIDER"))))
  # stessa analisi per classe di BMI (per la figura/tabella dedicata)
  s5_all <- compute_varvel(pk_s5)
  s5_subj <- s5_all |> filter(MODEL == "SCHNIDER")
  s5_bmi <- imap_dfr(split(s5_all, s5_all$BMI_CLASS), \(d, k)
    primary_tests(d, metrics = "MDAPE")$pairwise |> filter(MODEL == "SCHNIDER") |>
      mutate(stratum = k, .before = 1))
  s5_pop <- s5_subj |> group_by(FORMULA, BMI_CLASS) |>
    summarise(n = n(), MDPE = med_iqr(MDPE), MDAPE = med_iqr(MDAPE)) |> ungroup() |>
    mutate(Formula = FORMULA_LAB[as.character(FORMULA)], .before = 1) |> select(-FORMULA)
  centers <- read_csv(file.path(SIM_DIR, "schnider_centri.csv"), show_col_types = FALSE)
} else {
  message("S5 non eseguita: manca ", rc_file, " (eseguire python/simulazioni_aggiuntive.py)")
  s5_bmi <- s5_pop <- centers <- tibble()
}

global <- map_dfr(analyses, "global") |>
  mutate(Model = MODEL_LAB[MODEL], chi2 = round(chi2, 2), kendall_W = round(kendall_W, 3),
         p = fmt_p(p)) |>
  select(analysis, Model, metric, n, chi2, p, kendall_W)
pairwise <- map_dfr(analyses, "pairwise") |>
  mutate(Model = MODEL_LAB[MODEL], Formula = FORMULA_LAB[FORMULA],
         `HL [95% CI]` = sprintf("%s [%s; %s]", fmt_num(HL, 2), fmt_num(CI_low, 2), fmt_num(CI_high, 2)),
         p_holm = fmt_p(p_holm)) |>
  select(analysis, Model, metric, Formula, n, `HL [95% CI]`, p_holm)

# Riepilogo leave-one-study-out: intervallo delle differenze HL della MDAPE
loso <- map_dfr(analyses, "pairwise") |>
  filter(str_starts(analysis, "S4"), metric == "MDAPE") |>
  group_by(MODEL, FORMULA) |>
  summarise(HL_min = min(HL), HL_max = max(HL), max_p_holm = max(p_holm),
            n_significant = sum(p_holm < ALPHA), n_runs = n()) |>
  ungroup() |>
  mutate(Model = MODEL_LAB[MODEL], Formula = FORMULA_LAB[FORMULA],
         across(c(HL_min, HL_max), \(x) round(x, 2)), max_p_holm = fmt_p(max_p_holm)) |>
  select(Model, Formula, HL_min, HL_max, n_significant, n_runs, max_p_holm)

save_table(global, "07_T17_sensitivity_friedman")
save_table(pairwise, "07_T18_sensitivity_pairwise")
save_table(loso, "07_T19_leave_one_study_out")
s5_bmi_pretty <- if (nrow(s5_bmi)) s5_bmi |>
  mutate(Formula = FORMULA_LAB[FORMULA],
         `HL [95% CI]` = sprintf("%s [%s; %s]", fmt_num(HL, 2), fmt_num(CI_low, 2), fmt_num(CI_high, 2)),
         p_holm = fmt_p(p_holm)) |>
  select(stratum, Formula, n, `HL [95% CI]`, p_holm) else tibble()
save_table(s5_bmi_pretty, "07_T19b_recentred_schnider_by_bmi")
save_table(s5_pop, "07_T19c_recentred_schnider_varvel")
save_xlsx(list(T17_Friedman = global, T18_pairwise = pairwise, T19_LOSO = loso,
               T19b_S5_by_BMI = s5_bmi_pretty, T19c_S5_Varvel = s5_pop, S5_centres = centers),
          "07_sensitivity")
print(global |> filter(!str_starts(analysis, "S4")), n = Inf)
print(loso, n = Inf)
