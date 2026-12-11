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
save_xlsx(list(T1_by_study = t1, T2_by_BMI = t2, T2b_p_BMI = p_bmi, T3_LBM = t3,
               T3b_LBM_differences = t3_diff, T4_Cp_by_time = t4), "02_descriptive")

# ---------------------------------------------------------------- figure
lab_study <- setNames(paste0(studies$STUDIO, " - ", studies$NOME), studies$STUDIO)

# F1 Cp misurate nel tempo (scala log), una linea per soggetto e occasione
f1 <- samples |>
  mutate(Study = factor(lab_study[as.character(STUDIO)], levels = lab_study)) |>
  ggplot(aes(TEMPO_min, CP_OSS_ug_mL, group = interaction(ID_SOGGETTO, OCCASIONE))) +
  geom_line(alpha = .35, linewidth = .3) +
  geom_point(size = .4, alpha = .5) +
  scale_y_log10(breaks = c(.001, .01, .1, 1, 10), labels = c("0.001", "0.01", "0.1", "1", "10")) +
  scale_x_continuous(trans = pseudo_log_trans(sigma = 1, base = 10),
                     breaks = c(0, 1, 5, 15, 60, 240, 1000)) +
  facet_wrap(~Study, ncol = 4) +
  labs(x = "Time from start of administration (min, pseudo-log scale)",
       y = "Measured arterial Cp (µg/mL, log scale)")
save_fig(f1, "F1_measured_cp_time_by_study", width = 220, height = 170)

# F2 massa magra vs BMI per formula e sesso: punti del dataset + curve teoriche
curve_fun <- list(
  JAMES = \(w, h, a, s) ifelse(s == "M", 1.1 * w - 128 * (w / h)^2, 1.07 * w - 148 * (w / h)^2),
  JANMAHASATIAN = \(w, h, a, s) { b <- w / (h / 100)^2
    ifelse(s == "M", 9270 * w / (6680 + 216 * b), 9270 * w / (8780 + 244 * b)) },
  AL_SALLAMI = \(w, h, a, s) { b <- w / (h / 100)^2
    j <- ifelse(s == "M", 9270 * w / (6680 + 216 * b), 9270 * w / (8780 + 244 * b))
    f <- ifelse(s == "M", 0.88 + 0.12 / (1 + (a / 13.4)^-12.7), 1.11 - 0.11 / (1 + (a / 7.1)^-1.1))
    f * j },
  BOER = \(w, h, a, s) ifelse(s == "M", 0.407 * w + 0.267 * h - 19.2, 0.252 * w + 0.473 * h - 48.3),
  HUME = \(w, h, a, s) ifelse(s == "M", 0.32810 * w + 0.33929 * h - 29.5336,
                               0.29569 * w + 0.41813 * h - 43.2933)
)
grid <- expand_grid(SESSO = c("M", "F"), BMI = seq(15, 70, .5), FORMULA = FORMULAS) |>
  mutate(H = ifelse(SESSO == "M", 175, 162), W = BMI * (H / 100)^2,
         LBM = pmap_dbl(list(FORMULA, W, H, SESSO), \(f, w, h, s) curve_fun[[f]](w, h, 40, s)),
         Formula = lab_formula(FORMULA),
         Sex = factor(ifelse(SESSO == "M", "Men (height 175 cm)", "Women (height 162 cm)")))
pts <- lbm |>
  left_join(select(subj, ID_SOGGETTO, BMI_kg_m2), by = "ID_SOGGETTO") |>
  mutate(Sex = factor(ifelse(SESSO == "M", "Men (height 175 cm)", "Women (height 162 cm)")))
f2 <- ggplot() +
  geom_line(data = grid, aes(BMI, LBM, colour = Formula), linewidth = .8) +
  geom_point(data = pts, aes(BMI_kg_m2, LBM, colour = Formula), size = .8, alpha = .5) +
  geom_vline(data = tibble(Sex = levels(grid$Sex), x = JAMES_PEAK_BMI[c("M", "F")]),
             aes(xintercept = x), linetype = 2, colour = "grey40") +
  scale_colour_manual(values = FORMULA_COL) +
  facet_wrap(~Sex) +
  labs(x = "BMI (kg/m²)", y = "Estimated lean body mass (kg)", colour = NULL,
       caption = "Lines: equations at fixed height (age 40 y). Points: study subjects. Dashed line: peak of the James equation.")
save_fig(f2, "F2_lbm_vs_bmi_by_formula", width = 190, height = 110)

# F3 covariate per studio
f3 <- subj |>
  select(STUDIO, SESSO, `Age (years)` = ETA_anni, `Weight (kg)` = PESO_kg, `BMI (kg/m²)` = BMI_kg_m2) |>
  pivot_longer(-c(STUDIO, SESSO)) |>
  ggplot(aes(STUDIO, value)) +
  geom_boxplot(outlier.shape = NA, width = .6, colour = "grey50") +
  geom_jitter(aes(shape = SESSO), width = .15, size = 1, alpha = .7) +
  scale_shape_manual(values = c(M = 16, F = 1), labels = c(M = "Male", F = "Female")) +
  facet_wrap(~name, scales = "free_y", ncol = 1) +
  labs(x = NULL, y = NULL, shape = NULL)
save_fig(f3, "F3_covariates_by_study", width = 170, height = 170)

# F4 accordo tra formule: differenza rispetto a James in funzione del BMI
f4 <- lbm_w |>
  pivot_longer(all_of(setdiff(FORMULAS, "JAMES")), names_to = "FORMULA", values_to = "LBM") |>
  mutate(diff = LBM - JAMES, Formula = lab_formula(FORMULA),
         Sex = ifelse(SESSO == "M", "Men", "Women")) |>
  ggplot(aes(BMI_kg_m2, diff, colour = Formula)) +
  geom_hline(yintercept = 0, colour = "grey50") +
  geom_point(size = .9, alpha = .6) +
  geom_smooth(method = "loess", se = FALSE, formula = y ~ x, linewidth = .7) +
  scale_colour_manual(values = FORMULA_COL) +
  facet_wrap(~Sex) +
  labs(x = "BMI (kg/m²)", y = "LBM difference vs James (kg)", colour = NULL)
save_fig(f4, "F4_lbm_difference_vs_james", width = 180, height = 100)

cat("Descrittiva completata: tabelle in", TAB_DIR, "- figure in", FIG_DIR, "\n")
