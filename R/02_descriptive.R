# =============================================================================
# 02_descriptive.R — descrittiva della popolazione e delle Cp misurate
# Output tabelle : output/tables/02_descriptive.xlsx (+ csv)
#   T1  caratteristiche per studio e totale (covariate, campionamento, dosi, Cp misurate)
#   T2  caratteristiche per classe di BMI
#   T3  massa magra stimata dalle 5 formule (totale, per sesso, per classe di BMI)
#   T4  Cp misurate per finestra temporale e per studio
# Output figure  : F1 Cp misurate nel tempo per studio
#                  F2 massa magra vs BMI per formula e sesso (paradosso di James)
#                  F3 distribuzione di età, peso, BMI per studio
#                  F4 accordo tra formule di massa magra (differenza vs James e vs Al-Sallami)
# =============================================================================
source("00_setup.R")

studies  <- load_rds("studies")
subjects <- load_rds("subjects")
samples  <- load_rds("samples")
doses    <- load_rds("doses")

# ---------------------------------------------------------------- riepilogo per soggetto
samp_subj <- samples |>
  group_by(ID_SOGGETTO) |>
  summarise(n_cp = n(),
            first_min = min(TEMPO_min), last_min = max(TEMPO_min),
            cp_median = median(CP_OSS_ug_mL), cp_max = max(CP_OSS_ug_mL),
            n_occ = n_distinct(OCCASIONE))

dose_subj <- doses |>
  group_by(ID_SOGGETTO) |>
  summarise(n_dose_records = n(),
            admin_duration_min = max(INIZIO_min + DURATA_min) - min(INIZIO_min))

subj <- subjects |>
  left_join(samp_subj, by = "ID_SOGGETTO") |>
  left_join(dose_subj, by = "ID_SOGGETTO") |>
  left_join(select(studies, STUDIO, FARMACI_ASSOCIATI), by = "STUDIO")

# ---------------------------------------------------------------- funzione tabella descrittiva
describe_group <- function(d, s) {
  n <- nrow(d)
  tibble::tribble(
    ~Variable, ~Value,
    "Subjects, n", as.character(n),
    "Arterial samples, n", as.character(nrow(s)),
    "Female, n (%)", n_pct(sum(d$SESSO == "F"), n),
    "Age, years", med_iqr_range(d$ETA_anni),
    "Weight, kg", med_iqr_range(d$PESO_kg),
    "Height, cm", med_iqr_range(d$ALTEZZA_cm),
    "BMI, kg/m2", med_iqr_range(d$BMI_kg_m2),
    "BMI <25, n (%)", n_pct(sum(d$BMI_CLASS == "<25"), n),
    "BMI 25-29.9, n (%)", n_pct(sum(d$BMI_CLASS == "25-29.9"), n),
    "BMI 30-39.9, n (%)", n_pct(sum(d$BMI_CLASS == "30-39.9"), n),
    "BMI >=40, n (%)", n_pct(sum(d$BMI_CLASS == ">=40"), n),
    "Beyond the James LBM peak, n (%)", n_pct(sum(d$BEYOND_JAMES_PEAK), n),
    "Co-administered drugs (Eleveld covariate), n (%)", n_pct(sum(d$COVARIATA_ELEVELD == 1), n),
    "Opioid, n (%)", n_pct(sum(d$OPPIOIDE == 1), n),
    "Occasions per subject", med_iqr_range(d$n_occ, 0),
    "Samples per subject", med_iqr_range(d$n_cp, 0),
    "Last sample, min", med_iqr_range(d$last_min, 0),
    "Administration duration, min", med_iqr_range(d$admin_duration_min, 0),
    "Total propofol dose, mg", med_iqr_range(d$DOSE_TOTALE_mg, 0),
    "Total propofol dose, mg/kg", med_iqr_range(d$DOSE_mg_kg, 1),
    "Measured Cp, ug/mL (all samples)", med_iqr_range(s$CP_OSS_ug_mL, 2),
    "Maximum measured Cp per subject, ug/mL", med_iqr_range(d$cp_max, 2)
  )
}

# T1: per studio + totale (colonne = studi)
groups <- c(list(Overall = subj), split(subj, subj$STUDIO))
t1 <- imap(groups, \(d, g) {
  s <- samples |> filter(ID_SOGGETTO %in% d$ID_SOGGETTO)
  describe_group(d, s) |> rename(!!g := Value)
}) |> reduce(left_join, by = "Variable")
t1 <- bind_rows(
  tibble(Variable = "Study name", Overall = "", !!!setNames(as.list(studies$NOME), studies$STUDIO)),
  tibble(Variable = "Population", Overall = "", !!!setNames(as.list(unname(STUDY_POP_EN[studies$STUDIO])), studies$STUDIO)),
  t1)

# T2: per classe di BMI
groups_bmi <- c(list(Overall = subj), split(subj, subj$BMI_CLASS))
t2 <- imap(groups_bmi, \(d, g) {
  s <- samples |> filter(ID_SOGGETTO %in% d$ID_SOGGETTO)
  describe_group(d, s) |> rename(!!g := Value)
}) |> reduce(left_join, by = "Variable")

# Confronto delle covariate tra classi di BMI (Kruskal-Wallis / chi-quadrato)
p_bmi <- tibble(
  Variable = c("Age, years", "Height, cm", "Female, n (%)", "Samples per subject",
               "Measured Cp, ug/mL (median per subject)"),
  p = c(kruskal.test(ETA_anni ~ BMI_CLASS, subj)$p.value,
        kruskal.test(ALTEZZA_cm ~ BMI_CLASS, subj)$p.value,
        suppressWarnings(chisq.test(table(subj$SESSO, subj$BMI_CLASS))$p.value),
        kruskal.test(n_cp ~ BMI_CLASS, subj)$p.value,
        kruskal.test(cp_median ~ BMI_CLASS, subj)$p.value)
) |> mutate(p = fmt_p(p))

# ---------------------------------------------------------------- T3 massa magra
lbm <- subj |>
  select(ID_SOGGETTO, SESSO, BMI_CLASS, starts_with("LBW_")) |>
  pivot_longer(starts_with("LBW_"), names_to = "FORMULA", values_to = "LBM") |>
  mutate(FORMULA = str_remove_all(FORMULA, "^LBW_|_kg$"),
         Formula = lab_formula(FORMULA))

lbm_tab <- function(by) {
  lbm |>
    group_by(across(all_of(by)), Formula) |>
    summarise(n = n(), LBM = med_iqr_range(LBM)) |>
    ungroup() |>
    pivot_wider(names_from = Formula, values_from = LBM)
}
t3 <- bind_rows(
  lbm_tab(character(0)) |> mutate(Group = "Overall", .before = 1),
  lbm_tab("SESSO") |> mutate(Group = paste("Sex", SESSO), .before = 1) |> select(-SESSO),
  lbm_tab("BMI_CLASS") |> mutate(Group = paste("BMI", BMI_CLASS), .before = 1) |> select(-BMI_CLASS)
)

# Differenze rispetto alle formule di riferimento (kg e %)
lbm_w <- subj |> select(ID_SOGGETTO, SESSO, BMI_kg_m2, BMI_CLASS, starts_with("LBW_"))
names(lbm_w) <- str_remove_all(names(lbm_w), "^LBW_|_kg$")
t3_diff <- map_dfr(c("JAMES", "AL_SALLAMI"), \(ref) {
  map_dfr(setdiff(FORMULAS, ref), \(f) {
    d <- lbm_w[[f]] - lbm_w[[ref]]
    tibble(Reference = FORMULA_LAB[ref], Formula = FORMULA_LAB[f],
           `Difference, kg` = med_iqr_range(d),
           `Difference, %` = med_iqr_range(100 * d / lbm_w[[ref]]),
           `|Diff| > 5 kg, n (%)` = n_pct(sum(abs(d) > 5), length(d)))
  })
})

# ---------------------------------------------------------------- T4 Cp misurate nel tempo
t4 <- bind_rows(
  samples |> group_by(TIME_CLASS) |>
    summarise(n = n(), `Measured Cp, ug/mL` = med_iqr_range(CP_OSS_ug_mL, 2)) |>
    mutate(STUDIO = "Overall", .before = 1),
  samples |> group_by(STUDIO, TIME_CLASS) |>
    summarise(n = n(), `Measured Cp, ug/mL` = med_iqr_range(CP_OSS_ug_mL, 2)) |>
    mutate(STUDIO = as.character(STUDIO))
)

save_table(t1, "02_T1_population_by_study")
save_table(t2, "02_T2_population_by_bmi")
save_table(t3, "02_T3_lbm_by_formula")
save_table(t3_diff, "02_T3b_lbm_differences")
save_table(t4, "02_T4_measured_cp_by_time")
save_table(p_bmi, "02_T2b_p_by_bmi")   # p citati nella didascalia della Tabella S21

cat("Descrittiva completata: tabelle in", TAB_DIR, "\n")
