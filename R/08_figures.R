# =============================================================================
# 08_figures.R — figure principali dell'analisi di performance
#   F5  MDAPE per formula, per modello e classe di BMI (box + linee appaiate)
#   F6  MDPE per formula, per modello e classe di BMI (banda ±20%)
#   F7  PE nel tempo per formula (LOESS), per modello, obesi vs non obesi
#   F8  forest plot: differenza di Hodges-Lehmann della MDAPE vs riferimento (IC 95%),
#       per classe di BMI, con margine di equivalenza
#   F9  Δ MDAPE vs Δ massa magra (formula - riferimento)
#   F10 Cp misurata vs predetta (log-log) per modello e formula
# =============================================================================
source("00_setup.R")

pk    <- load_rds("pk_long")
subj  <- load_rds("varvel_subject")
tests <- load_rds("primary_tests")
delta <- load_rds("delta_vs_reference")

subj <- subj |> mutate(Model = lab_model(MODEL), Formula = lab_formula(FORMULA))
pk   <- pk |> mutate(Model = lab_model(MODEL), Formula = lab_formula(FORMULA))

# ---------------------------------------------------------------- F5 MDAPE
f5 <- ggplot(subj, aes(Formula, MDAPE, fill = Formula)) +
  geom_line(aes(group = ID_SOGGETTO), colour = "grey75", alpha = .4, linewidth = .2) +
  geom_boxplot(outlier.size = .5, width = .6, alpha = .85) +
  geom_hline(yintercept = MDAPE_LIMIT, linetype = 2, colour = "grey40") +
  scale_fill_manual(values = FORMULA_COL, guide = "none") +
  scale_y_continuous(trans = "log10") +
  facet_grid(Model ~ BMI_CLASS, labeller = labeller(BMI_CLASS = \(x) paste("BMI", x))) +
  labs(x = NULL, y = "MDAPE (%, log scale)") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
save_fig(f5, "F5_mdape_by_formula_bmi", width = 200, height = 130)

# ---------------------------------------------------------------- F6 MDPE
f6 <- ggplot(subj, aes(Formula, MDPE, fill = Formula)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = -MDPE_LIMIT, ymax = MDPE_LIMIT,
           fill = "grey90", alpha = .6) +
  geom_hline(yintercept = 0, colour = "grey40") +
  geom_line(aes(group = ID_SOGGETTO), colour = "grey70", alpha = .4, linewidth = .2) +
  geom_boxplot(outlier.size = .5, width = .6, alpha = .85) +
  scale_fill_manual(values = FORMULA_COL, guide = "none") +
  coord_cartesian(ylim = c(-75, 125)) +
  facet_grid(Model ~ BMI_CLASS, labeller = labeller(BMI_CLASS = \(x) paste("BMI", x))) +
  labs(x = NULL, y = "MDPE (%)  [positive = model underpredicts]") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
save_fig(f6, "F6_mdpe_by_formula_bmi", width = 200, height = 130)

# ---------------------------------------------------------------- F7 errore nel tempo
# LOESS su ln(Cm/Cp) (simmetrico; la PE grezza esplode alle concentrazioni molto basse),
# asse riportato in % equivalente: 100·(exp(LPE) - 1)
pct_lab <- \(x) paste0(round(100 * (exp(x) - 1)), "%")
f7 <- pk |>
  mutate(Group = ifelse(BMI_kg_m2 >= 30, "BMI >= 30", "BMI < 30")) |>
  ggplot(aes(TEMPO_min, LPE, colour = Formula)) +
  geom_hline(yintercept = 0, colour = "grey40") +
  geom_hline(yintercept = log(1 + c(-MDPE_LIMIT, MDPE_LIMIT) / 100), linetype = 3, colour = "grey50") +
  geom_smooth(method = "loess", formula = y ~ x, se = FALSE, span = .5, linewidth = .7) +
  scale_colour_manual(values = FORMULA_COL) +
  scale_x_continuous(trans = pseudo_log_trans(sigma = 1, base = 10),
                     breaks = c(0, 1, 5, 15, 60, 240, 1000)) +
  scale_y_continuous(labels = pct_lab, breaks = log(1 + c(-.5, -.2, 0, .2, .5, 1))) +
  coord_cartesian(ylim = log(1 + c(-.6, 1.2))) +
  facet_grid(Group ~ Model) +
  labs(x = "Time from start of administration (min, pseudo-log scale)",
       y = "Prediction error, ln(Cm/Cp) shown as % (LOESS)", colour = NULL,
       caption = "Positive = model underpredicts. Dotted lines: ±20%.")
save_fig(f7, "F7_pe_over_time", width = 190, height = 130)

# ---------------------------------------------------------------- F8 forest plot
forest <- tests$pairwise |>
  filter(metric == "MDAPE") |>
  mutate(Model = lab_model(MODEL),
         Comparison = factor(paste(FORMULA_LAB[FORMULA], "vs", FORMULA_LAB[REF])),
         Stratum = factor(stratum, levels = c("All", BMI_LAB),
                          labels = c("All subjects", paste("BMI", BMI_LAB))),
         Formula = lab_formula(FORMULA),
         sig = ifelse(p_holm < ALPHA, "p (Holm) < 0.05", "n.s."))
f8 <- ggplot(forest, aes(HL, fct_rev(Stratum), colour = Formula)) +
  annotate("rect", xmin = -EQ_MARGIN, xmax = EQ_MARGIN, ymin = -Inf, ymax = Inf,
           fill = "grey92") +
  geom_vline(xintercept = 0, colour = "grey40") +
  geom_errorbar(aes(xmin = CI_low, xmax = CI_high), width = .25, orientation = "y",
                position = position_dodge(width = .7)) +
  geom_point(aes(shape = sig), size = 1.8, position = position_dodge(width = .7)) +
  scale_colour_manual(values = FORMULA_COL) +
  scale_shape_manual(values = c(`p (Holm) < 0.05` = 16, n.s. = 1)) +
  facet_wrap(~Model, scales = "free_x") +
  labs(x = "Difference in MDAPE vs reference equation (percentage points, Hodges-Lehmann, 95% CI)",
       y = NULL, colour = NULL, shape = NULL,
       caption = sprintf("Grey band: equivalence margin ±%g points. Reference: James (Schnider), Al-Sallami (Eleveld).", EQ_MARGIN))
save_fig(f8, "F8_forest_mdape_difference", width = 200, height = 120)

# ---------------------------------------------------------------- F9 Δ MDAPE vs Δ LBM
f9 <- delta |>
  mutate(Model = lab_model(MODEL), Formula = lab_formula(as.character(FORMULA))) |>
  ggplot(aes(dLBM, dMDAPE, colour = Formula)) +
  geom_hline(yintercept = 0, colour = "grey40") +
  geom_vline(xintercept = 0, colour = "grey40") +
  geom_point(size = 1, alpha = .6) +
  geom_smooth(method = "loess", formula = y ~ x, se = FALSE, linewidth = .7) +
  scale_colour_manual(values = FORMULA_COL) +
  facet_wrap(~Model, scales = "free") +
  labs(x = "Lean body mass difference vs reference equation (kg)",
       y = "MDAPE difference vs reference (percentage points)", colour = NULL)
save_fig(f9, "F9_delta_mdape_vs_delta_lbm", width = 190, height = 100)

# ---------------------------------------------------------------- F10 osservato vs predetto
f10 <- ggplot(pk, aes(CP_PRED, CP_OSS)) +
  geom_point(aes(colour = BMI_kg_m2 >= 30), size = .3, alpha = .35) +
  geom_abline(slope = 1, intercept = 0, colour = "black") +
  geom_smooth(method = "loess", formula = y ~ x, se = FALSE, colour = "red", linewidth = .5) +
  scale_x_log10() + scale_y_log10() +
  scale_colour_manual(values = c(`FALSE` = "grey50", `TRUE` = "#D55E00"),
                      labels = c(`FALSE` = "BMI < 30", `TRUE` = "BMI >= 30")) +
  facet_grid(Model ~ Formula) +
  labs(x = "Predicted Cp (µg/mL)", y = "Measured Cp (µg/mL)", colour = NULL) +
  guides(colour = guide_legend(override.aes = list(size = 2, alpha = 1)))
save_fig(f10, "F10_measured_vs_predicted", width = 220, height = 110)

cat("Figure salvate in", FIG_DIR, "\n")
