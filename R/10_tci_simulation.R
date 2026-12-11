# =============================================================================
# 10_tci_simulation.R — conseguenze cliniche: dosi erogate da una TCI sul sito effettore
# Scenario (python/simulazioni_aggiuntive.py): Ce obiettivo 3 µg/mL per 60 min, poi
# 2 µg/mL fino a 120 min; la pompa usa ciascuna combinazione modello × formula; il
# "paziente vero" segue Eleveld con Al-Sallami. Esiti: dose nei primi 5 min, velocità di
# mantenimento a 50-60 min, dose cumulativa a 120 min, Ce e BIS "veri" a 60 min.
#   T25 dosi ed esiti nei soggetti reali, per modello × formula e classe di BMI
#   T26 differenze appaiate vs formula di riferimento (Wilcoxon, HL)
#   T27 popolazione virtuale (40 anni, BMI 20-60) — valori a BMI 25, 40, 55
#   F14 velocità di mantenimento vs BMI nella popolazione virtuale
#   F15 BIS "vero" a 60 min vs BMI nella popolazione virtuale
# =============================================================================
source("00_setup.R")

f_subj <- file.path(SIM_DIR, "tci_soggetti.csv")
f_virt <- file.path(SIM_DIR, "tci_virtuale.csv")
if (!file.exists(f_subj) || !file.exists(f_virt)) {
  stop("Mancano le simulazioni TCI: eseguire python/simulazioni_aggiuntive.py")
}
subjects <- load_rds("subjects")
tci <- read_csv(f_subj, show_col_types = FALSE) |>
  left_join(select(subjects, ID_SOGGETTO, PESO_kg, BMI_CLASS, SESSO), by = "ID_SOGGETTO") |>
  mutate(DOSE_5MIN_mg_kg = DOSE_5MIN_mg / PESO_kg,
         DOSE_120MIN_mg_kg = DOSE_120MIN_mg / PESO_kg,
         MODEL = factor(MODEL, levels = MODELS), FORMULA = factor(FORMULA, levels = FORMULAS))
virt <- read_csv(f_virt, show_col_types = FALSE) |>
  mutate(Model = lab_model(MODEL), Formula = lab_formula(FORMULA),
         Sex = ifelse(SESSO == "M", "Men (175 cm, 40 y)", "Women (162 cm, 40 y)"))

OUTS <- c(`Dose first 5 min (mg/kg)` = "DOSE_5MIN_mg_kg",
          `Maintenance rate 50-60 min (mg/kg/h)` = "MAINT_50_60_mg_kg_h",
          `Cumulative dose 120 min (mg/kg)` = "DOSE_120MIN_mg_kg",
          `True Ce at 60 min (ug/mL)` = "CE_TRUE_60",
          `True BIS at 60 min` = "BIS_TRUE_60")

summ <- function(d) {
  d |>
    group_by(MODEL, FORMULA) |>
    summarise(n = n(), across(all_of(unname(OUTS)), \(x) med_iqr(x, 2))) |>
    ungroup() |>
    rename(!!!OUTS)
}
t25 <- bind_rows(
  summ(tci) |> mutate(stratum = "All", .before = 1),
  map_dfr(BMI_LAB, \(b) summ(filter(tci, BMI_CLASS == b)) |> mutate(stratum = b, .before = 1))
) |>
  mutate(Model = MODEL_LAB[as.character(MODEL)], Formula = FORMULA_LAB[as.character(FORMULA)],
         .after = stratum) |>
  select(-MODEL, -FORMULA)

t26 <- map_dfr(c("All", BMI_LAB), \(st) {
  d <- if (st == "All") tci else filter(tci, BMI_CLASS == st)
  map_dfr(MODELS, \(mod) {
    ref <- REF_FORMULA[[mod]]
    map_dfr(unname(OUTS), \(o) {
      w <- d |> filter(MODEL == mod) |> select(ID_SOGGETTO, FORMULA, v = all_of(o)) |>
        pivot_wider(names_from = FORMULA, values_from = v)
      map_dfr(setdiff(FORMULAS, ref), \(f) wilcox_hl(w[[f]], w[[ref]]) |>
                mutate(stratum = st, MODEL = mod, outcome = names(OUTS)[OUTS == o],
                       FORMULA = f, REF = ref, .before = 1))
    })
  })
}) |>
  mutate(Model = MODEL_LAB[MODEL], Formula = FORMULA_LAB[FORMULA], Reference = FORMULA_LAB[REF],
         `HL difference [95% CI]` = sprintf("%s [%s; %s]", fmt_num(HL, 3), fmt_num(CI_low, 3),
                                            fmt_num(CI_high, 3)),
         p = fmt_p(p)) |>
  select(stratum, Model, outcome, Formula, Reference, n, `HL difference [95% CI]`, p)

t27 <- virt |>
  filter(BMI %in% c(25, 40, 55)) |>
  transmute(Sex, BMI, `Weight (kg)` = PESO_kg, Model, Formula,
            `Dose 5 min (mg/kg)` = round(DOSE_5MIN_mg / PESO_kg, 2),
            `Maintenance 50-60 min (mg/kg/h)` = round(MAINT_50_60_mg_kg_h, 2),
            `Cumulative 120 min (mg)` = round(DOSE_120MIN_mg),
            `True Ce 60 min` = round(CE_TRUE_60, 2), `True BIS 60 min` = round(BIS_TRUE_60, 1)) |>
  arrange(Sex, BMI, Model, Formula)

save_table(t25, "10_T25_tci_subjects")
save_table(t26, "10_T26_tci_paired_differences")
save_table(t27, "10_T27_tci_virtual")
save_xlsx(list(T25_TCI_subjects = t25, T26_TCI_differences = t26, T27_TCI_virtual = t27),
          "10_tci_simulation")

f14 <- ggplot(virt, aes(BMI, MAINT_50_60_mg_kg_h, colour = Formula)) +
  geom_line(linewidth = .8) +
  scale_colour_manual(values = FORMULA_COL) +
  facet_grid(Model ~ Sex) +
  labs(x = "BMI (kg/m²)", y = "Maintenance rate at 50-60 min (mg/kg/h)", colour = NULL,
       caption = "Effect-site TCI, target 3 µg/mL. Rate per kg of total body weight.")
save_fig(f14, "F14_tci_maintenance_vs_bmi", width = 180, height = 130)

f15 <- ggplot(virt, aes(BMI, BIS_TRUE_60, colour = Formula)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = 40, ymax = 60, fill = "grey92") +
  geom_line(linewidth = .8) +
  scale_colour_manual(values = FORMULA_COL) +
  facet_grid(Model ~ Sex) +
  labs(x = "BMI (kg/m²)", y = "Predicted BIS at 60 min in the 'true' patient", colour = NULL,
       caption = "Pump: model × equation shown; patient: Eleveld model with Al-Sallami FFM. Grey band: BIS 40-60.")
save_fig(f15, "F15_tci_true_bis_vs_bmi", width = 180, height = 130)

print(t27 |> filter(Sex == "Women (162 cm, 40 y)"), n = Inf)
