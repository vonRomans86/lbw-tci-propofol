# =============================================================================
# 03_varvel_metrics.R — criteri di Varvel per soggetto, modello e formula
# PE = (Cm - Cp)/Cp × 100 (positivo = sottostima del modello)
# Per soggetto: MDPE, MDAPE, wobble, divergence (+ MdLPE, MdALPE, P20, P30 di supporto)
# Output: output/rds/varvel_subject.rds, varvel_subject_time.rds
#         output/tables/03_varvel.xlsx
#           T5 valori di popolazione (mediana [IQR]) per modello × formula
#           T6 come T5, per classe di BMI
#           T7 come T5, per finestra temporale
#           T8 % di soggetti con performance accettabile
# =============================================================================
source("00_setup.R")

pk <- load_rds("pk_long")

subj <- compute_varvel(pk)
save_rds(subj, "varvel_subject")

# Metriche per finestra temporale (stessi indici calcolati sui prelievi della finestra)
subj_time <- compute_varvel(pk, by = "TIME_CLASS")
save_rds(subj_time, "varvel_subject_time")

pop_summary <- function(d, by = character(0)) {
  d |>
    group_by(across(all_of(c("MODEL", "FORMULA", by)))) |>
    summarise(
      n_subjects = n(),
      MDPE = med_iqr(MDPE), MDAPE = med_iqr(MDAPE), wobble = med_iqr(wobble),
      `n divergence` = sum(is.finite(divergence)),
      `divergence (%/h)` = med_iqr(divergence, 2),
      MdLPE = med_iqr(MdLPE), MdALPE = med_iqr(MdALPE),
      `P20 (% samples)` = med_iqr(P20, 0), `P30 (% samples)` = med_iqr(P30, 0)
    ) |>
    ungroup() |>
    mutate(Model = lab_model(MODEL), Formula = lab_formula(FORMULA),
           Reference = FORMULA == REF_FORMULA[as.character(MODEL)], .before = 1) |>
    select(-MODEL, -FORMULA) |>
    arrange(Model, across(all_of(by)), Formula)
}

t5 <- pop_summary(subj)
t6 <- pop_summary(subj, "BMI_CLASS")
t7 <- pop_summary(subj_time, "TIME_CLASS")

t8 <- subj |>
  group_by(MODEL, FORMULA) |>
  summarise(n = n(),
            `|MDPE| <= 20%` = n_pct(sum(ACC_MDPE), n()),
            `MDAPE <= 30%` = n_pct(sum(ACC_MDAPE), n()),
            `Both` = n_pct(sum(ACC_BOTH), n())) |>
  ungroup() |>
  mutate(Model = lab_model(MODEL), Formula = lab_formula(FORMULA), .before = 1) |>
  select(-MODEL, -FORMULA)

save_table(t5, "03_T5_varvel_population")
save_table(t6, "03_T6_varvel_by_bmi")
save_table(t7, "03_T7_varvel_by_time")
save_table(t8, "03_T8_acceptability")
save_xlsx(list(T5_population = t5, T6_by_BMI = t6, T7_by_time = t7, T8_acceptability = t8),
          "03_varvel")

print(t5 |> select(Model, Formula, MDPE, MDAPE, wobble, `divergence (%/h)`), n = Inf)
