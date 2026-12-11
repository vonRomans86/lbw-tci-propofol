# =============================================================================
# 09_emax_bis.R — analisi secondaria: profondità dell'anestesia predetta (BIS, modello Emax)
# Nessun BIS misurato nei dati opentci: analisi solo simulata, ai tempi dei prelievi.
#   BIS = E0 · [1 - Ce^γ / (Ce50^γ + Ce^γ)],  Ce50 = 3.08 · exp(-0.00635 · (età - 35))
#   (parametri in PD, 00_setup.R; il ritardo del monitor BIS non si applica perché
#    si valutano le Ce predette agli stessi istanti, non una serie temporale)
# Il modello PD è quello di Eleveld: coerente con le Ce di Eleveld; per Schnider è usato
# come curva di riferimento comune (risultati anche come Ce/Ce50 ed effetto frazionario).
# Esiti (differenze rispetto alla formula di riferimento dello stesso modello):
#   - ΔBIS per prelievo e per soggetto (mediana e massimo |ΔBIS|)
#   - % di prelievi con |ΔBIS| > 5 e > 10
#   - % di prelievi con BIS 40-60, < 40, > 60 per formula
#   - ΔBIS per classe di Ce/Ce50
#   - variabilità dovuta alla formula vs variabilità inter-individuale di Ce50 (Monte Carlo)
# Output: output/tables/09_emax_bis.xlsx; figure F11-F13
# =============================================================================
source("00_setup.R")

pk <- load_rds("pk_long")

ce50_fun <- function(age) PD$CE50_REF * exp(PD$CE50_AGE * (age - 35))
effect_fun <- function(ce, ce50) {
  g <- ifelse(ce < ce50, PD$GAMMA_LOW, PD$GAMMA_HIGH)
  ce^g / (ce50^g + ce^g)
}
bis_fun <- function(ce, ce50) PD$E0 * (1 - effect_fun(ce, ce50))

bis <- pk |>
  mutate(CE50 = ce50_fun(ETA_anni),
         CE_RATIO = CE_PRED / CE50,
         EFFECT = effect_fun(CE_PRED, CE50),
         BIS = bis_fun(CE_PRED, CE50),
         BIS_ZONE = cut(BIS, c(-Inf, 40, 60, Inf), labels = c("<40", "40-60", ">60"), right = FALSE))

ref_tab <- bis |>
  filter(FORMULA == REF_FORMULA[as.character(MODEL)]) |>
  select(MODEL, SAMPLE_ID, BIS_REF = BIS, CE_RATIO_REF = CE_RATIO, CE_REF = CE_PRED)
bis <- bis |>
  left_join(ref_tab, by = c("MODEL", "SAMPLE_ID")) |>
  mutate(dBIS = BIS - BIS_REF,
         dCE_pct = 100 * (CE_PRED - CE_REF) / CE_REF,
         RATIO_CLASS = cut(CE_RATIO_REF, c(-Inf, .5, 1, 1.5, Inf),
                           labels = c("<0.5", "0.5-1", "1-1.5", ">1.5"), right = FALSE))
save_rds(bis, "bis_long")

alt <- bis |> filter(FORMULA != REF_FORMULA[as.character(MODEL)])

# ---------------------------------------------------------------- tabelle
t20 <- alt |>
  group_by(MODEL, FORMULA) |>
  summarise(n_samples = n(),
            `dCe (%)` = med_iqr_range(dCE_pct),
            `|dBIS| > 5, n (%)` = n_pct(sum(abs(dBIS) > BIS_DELTA_THR[1]), n(), 1),
            `|dBIS| > 10, n (%)` = n_pct(sum(abs(dBIS) > BIS_DELTA_THR[2]), n(), 1),
            `dBIS, median [IQR] (range)` = med_iqr_range(dBIS)) |>
  ungroup()

t21 <- alt |>
  group_by(MODEL, FORMULA, ID_SOGGETTO, BMI_CLASS) |>
  summarise(med_abs = median(abs(dBIS)), max_abs = max(abs(dBIS))) |>
  group_by(MODEL, FORMULA, BMI_CLASS) |>
  summarise(n_subjects = n(),
            `median |dBIS| per subject` = med_iqr(med_abs),
            `max |dBIS| per subject` = med_iqr(max_abs),
            `subjects with max |dBIS| > 5, n (%)` = n_pct(sum(max_abs > 5), n()),
            `subjects with max |dBIS| > 10, n (%)` = n_pct(sum(max_abs > 10), n())) |>
  ungroup()

t22 <- bis |>
  count(MODEL, FORMULA, BIS_ZONE) |>
  group_by(MODEL, FORMULA) |>
  mutate(pct = round(100 * n / sum(n), 1)) |>
  ungroup() |>
  select(-n) |>
  pivot_wider(names_from = BIS_ZONE, values_from = pct, names_prefix = "% samples BIS ")

t23 <- alt |>
  group_by(MODEL, FORMULA, RATIO_CLASS) |>
  summarise(n_samples = n(), `|dBIS| > 5 (%)` = round(100 * mean(abs(dBIS) > 5), 1),
            `dBIS, median [IQR] (range)` = med_iqr_range(dBIS)) |>
  ungroup()

# ---------------------------------------------------------------- Monte Carlo: formula vs Ce50
# Per ogni prelievo: varianza del BIS tra le 5 formule (Ce50 tipica) e varianza del BIS
# dovuta alla variabilità inter-individuale di Ce50 (formula di riferimento).
mc_var_pd <- function(ce, ce50_typ) {
  eta <- rnorm(PD$N_MC, 0, sqrt(PD$OMEGA2_CE50))
  var(bis_fun(ce, ce50_typ * exp(eta)))
}
var_formula <- bis |>
  group_by(MODEL, SAMPLE_ID, ID_SOGGETTO, BMI_CLASS) |>
  summarise(var_formula = var(BIS), CE_REF = first(CE_REF), CE50 = first(CE50)) |>
  ungroup()
var_formula$var_pd <- map2_dbl(var_formula$CE_REF, var_formula$CE50, mc_var_pd)

t24 <- var_formula |>
  mutate(share_formula = var_formula / (var_formula + var_pd)) |>
  group_by(MODEL, BMI_CLASS) |>
  summarise(n_samples = n(),
            `SD of BIS across equations` = med_iqr(sqrt(var_formula), 2),
            `SD of BIS from Ce50 variability` = med_iqr(sqrt(var_pd), 2),
            `share of variance due to equation (%)` = med_iqr(100 * share_formula, 1)) |>
  ungroup()

lab_cols <- \(x) x |>
  mutate(Model = MODEL_LAB[as.character(MODEL)], .before = 1) |>
  mutate(across(any_of("FORMULA"), \(f) FORMULA_LAB[as.character(f)])) |>
  select(-MODEL) |>
  rename(any_of(c(Formula = "FORMULA")))
t20 <- lab_cols(t20); t21 <- lab_cols(t21); t22 <- lab_cols(t22)
t23 <- lab_cols(t23); t24 <- lab_cols(t24)

save_table(t20, "09_T20_dbis_samples")
save_table(t21, "09_T21_dbis_subjects_by_bmi")
save_table(t22, "09_T22_bis_zones")
save_table(t23, "09_T23_dbis_by_ce_ratio")
save_table(t24, "09_T24_variance_equation_vs_pd")
save_xlsx(list(T20_dBIS_samples = t20, T21_dBIS_subjects = t21, T22_BIS_zones = t22,
               T23_dBIS_by_Ce_Ce50 = t23, T24_equation_vs_PD = t24), "09_emax_bis")

# ---------------------------------------------------------------- figure
alt_p <- alt |> mutate(Model = lab_model(MODEL), Formula = lab_formula(FORMULA))

# F11 ΔBIS in funzione di Ce/Ce50 (curva Emax: massima sensibilità vicino a Ce50)
f11 <- ggplot(alt_p, aes(CE_RATIO_REF, dBIS, colour = Formula)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = -5, ymax = 5, fill = "grey92") +
  geom_hline(yintercept = 0, colour = "grey40") +
  geom_point(size = .3, alpha = .3) +
  geom_smooth(method = "loess", formula = y ~ x, se = FALSE, linewidth = .7) +
  scale_colour_manual(values = FORMULA_COL) +
  scale_x_continuous(trans = pseudo_log_trans(sigma = .05, base = 10),
                     breaks = c(0, .1, .25, .5, 1, 2, 4)) +
  facet_wrap(~Model) +
  labs(x = "Ce / Ce50 with the reference equation", y = "BIS difference vs reference equation",
       colour = NULL, caption = "Grey band: ±5 BIS units.")
save_fig(f11, "F11_dbis_vs_ce_ratio", width = 190, height = 100)

# F12 curva Emax con le Ce di un soggetto esemplificativo (il più obeso)
ex_id <- bis |> filter(BMI_kg_m2 == max(BMI_kg_m2)) |> pull(ID_SOGGETTO) |> first()
ex <- bis |> filter(ID_SOGGETTO == ex_id) |> mutate(Model = lab_model(MODEL),
                                                     Formula = lab_formula(FORMULA))
curve <- tibble(ce = seq(0, 8, .02)) |>
  mutate(BIS = bis_fun(ce, first(ex$CE50)))
f12 <- ggplot() +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = 40, ymax = 60, fill = "grey92") +
  geom_line(data = curve, aes(ce, BIS), colour = "grey30") +
  geom_point(data = ex, aes(CE_PRED, BIS, colour = Formula), size = 1.3, alpha = .8) +
  scale_colour_manual(values = FORMULA_COL) +
  facet_wrap(~Model) +
  labs(x = "Predicted Ce (µg/mL)", y = "Predicted BIS",
       colour = NULL, title = sprintf("Example subject %s (BMI %.1f kg/m²)", ex_id,
                                      first(ex$BMI_kg_m2)))
save_fig(f12, "F12_emax_example_subject", width = 190, height = 100)

# F13 max |ΔBIS| per soggetto per classe di BMI
f13 <- alt_p |>
  group_by(Model, Formula, ID_SOGGETTO, BMI_CLASS) |>
  summarise(max_abs = max(abs(dBIS)), .groups = "drop") |>
  ggplot(aes(BMI_CLASS, max_abs, fill = Formula)) +
  geom_hline(yintercept = BIS_DELTA_THR[1], linetype = 3, colour = "grey40") +
  geom_hline(yintercept = BIS_DELTA_THR[2], linetype = 2, colour = "grey40") +
  geom_boxplot(outlier.size = .5, position = position_dodge(width = .8), width = .7) +
  scale_fill_manual(values = FORMULA_COL) +
  facet_wrap(~Model, scales = "free_y") +
  labs(x = "BMI class (kg/m²)", y = "Maximum |BIS difference| per subject", fill = NULL)
save_fig(f13, "F13_max_dbis_by_bmi", width = 190, height = 100)

print(t20, n = Inf)
print(t24, n = Inf)
