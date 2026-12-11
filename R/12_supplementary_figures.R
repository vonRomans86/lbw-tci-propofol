# =============================================================================
# 12_supplementary_figures.R — Figure S1-S8 del supplementare (stile di ms_style.R)
#   S1 Cp arteriose misurate nel tempo per studio          (ex F1)
#   S2 età, peso e BMI per studio                          (ex F3)
#   S3 differenza di massa magra vs James in funzione del BMI (ex F4)
#   S4 MDAPE per equazione, modello e classe di BMI        (ex F5)
#   S5 errore di predizione nel tempo (LOESS)              (ex F7)
#   S6 Cp misurata vs predetta                             (ex F10)
#   S7 ΔMDAPE vs Δmassa magra                              (ex F9)
#   S8 TCI simulata: BIS "vero" a 60 min vs BMI            (ex F15)
# La Figura S9 (MDPE per classe di BMI) è prodotta da 11_manuscript_figures.R.
# Output: ../output/manuscript_figures/Figure_S1.jpg ... Figure_S8.jpg
# =============================================================================
source("00_setup.R")
source("ms_style.R")

subjects <- load_rds("subjects")
samples  <- load_rds("samples")
pk       <- load_rds("pk_long") |> mutate(Model = lab_model(MODEL), Formula = lab_formula(FORMULA))
subj     <- load_rds("varvel_subject") |> mutate(Model = lab_model(MODEL), Formula = lab_formula(FORMULA))
delta    <- load_rds("delta_vs_reference") |>
  mutate(Model = lab_model(MODEL), Formula = lab_formula(as.character(FORMULA)))

n_study <- table(subjects$STUDIO)
study_lab <- setNames(sprintf("%s\n(n = %d)", STUDY_NAME, n_study[names(STUDY_NAME)]), names(STUDY_NAME))
time_x <- scale_x_continuous(trans = pseudo_log_trans(sigma = 1, base = 10),
                             breaks = c(0, 5, 15, 60, 240, 1000), labels = c("0", "5", "15", "60", "240", "1000"))
bmi_strip <- function(x) paste("BMI", BMI_LAB_PRINT[as.character(x)], "kg/m²")

# ---------------------------------------------------------------- S1
s1 <- samples |>
  filter(CP_OSS_ug_mL > 0) |>
  mutate(Study = factor(study_lab[as.character(STUDIO)], levels = study_lab)) |>
  ggplot(aes(TEMPO_min, CP_OSS_ug_mL, group = interaction(ID_SOGGETTO, OCCASIONE))) +
  geom_line(alpha = .3, linewidth = .2, colour = "grey20") +
  geom_point(size = .25, alpha = .45, colour = "grey10", stroke = 0) +
  scale_y_log10(breaks = c(.01, .1, 1, 10), labels = c("0.01", "0.1", "1", "10")) +
  time_x +
  facet_wrap(~Study, ncol = 4) +
  labs(x = "Time from start of administration (min, pseudo-log scale)",
       y = "Measured arterial propofol concentration (µg/mL, log scale)") +
  theme_ms + theme(strip.text = element_text(size = 7, lineheight = .95), panel.spacing = unit(3, "mm"))
save_ms(s1, "Figure_S1", height = 165)

# ---------------------------------------------------------------- S2
s2 <- subjects |>
  transmute(Study = factor(STUDY_NAME[as.character(STUDIO)], levels = rev(STUDY_NAME)),
            Sex = factor(ifelse(SESSO == "M", "Men", "Women"), levels = c("Men", "Women")),
            `Age (years)` = ETA_anni, `Weight (kg)` = PESO_kg, `BMI (kg/m²)` = BMI_kg_m2) |>
  pivot_longer(-c(Study, Sex)) |>
  mutate(name = factor(name, levels = c("Age (years)", "Weight (kg)", "BMI (kg/m²)"))) |>
  ggplot(aes(value, Study)) +
  geom_boxplot(outlier.shape = NA, width = .6, colour = "grey55", linewidth = .3) +
  geom_point(aes(shape = Sex), position = position_jitter(height = .15, width = 0, seed = 2),
             size = 1, alpha = .8, stroke = .4) +
  scale_shape_manual(values = c(Men = 16, Women = 1), name = NULL) +
  facet_wrap(~name, scales = "free_x", strip.position = "bottom") +
  labs(x = NULL, y = NULL) +
  theme_ms + theme(strip.placement = "outside", strip.text = element_text(face = "plain", hjust = .5))
save_ms(s2, "Figure_S2", height = 95)

# ---------------------------------------------------------------- S3
lbm_long <- subjects |>
  select(ID_SOGGETTO, SESSO, BMI_kg_m2, starts_with("LBW_")) |>
  pivot_longer(c(LBW_JANMAHASATIAN_kg, LBW_AL_SALLAMI_kg, LBW_BOER_kg, LBW_HUME_kg),
               names_to = "FORMULA", values_to = "LBM") |>
  mutate(FORMULA = sub("^LBW_(.*)_kg$", "\\1", FORMULA), diff = LBM - LBW_JAMES_kg,
         Formula = lab_formula(FORMULA), Sex = ifelse(SESSO == "M", "Men", "Women"))
s3 <- ggplot(lbm_long, aes(BMI_kg_m2, diff, colour = Formula)) +
  annotate("rect", xmin = 40, xmax = Inf, ymin = -Inf, ymax = Inf, fill = "grey95") +
  geom_hline(yintercept = 0, linewidth = .3, colour = "grey40") +
  geom_point(size = .7, alpha = .55, stroke = 0) +
  geom_smooth(aes(linetype = Formula), method = "loess", formula = y ~ x, se = FALSE, linewidth = .6) +
  scale_colour_manual(values = FORMULA_COL, name = NULL) +
  scale_linetype_manual(values = LTY, name = NULL) +
  facet_wrap(~Sex) +
  labs(x = "BMI (kg/m²)", y = "Lean body mass difference vs James (kg)") +
  theme_ms
save_ms(s3, "Figure_S3", height = 85)

# ---------------------------------------------------------------- S4 (stesso schema della Figura S9)
n_b <- subjects |> count(BMI_CLASS)
strip_lab <- setNames(sprintf("BMI %s kg/m² (n = %d)", BMI_LAB_PRINT[as.character(n_b$BMI_CLASS)], n_b$n),
                      as.character(n_b$BMI_CLASS))
s4d <- subj |> mutate(Formula = fct_rev(Formula),
                      BMI_strip = factor(strip_lab[as.character(BMI_CLASS)], levels = strip_lab[BMI_LAB]))
ref4 <- tibble(Model = lab_model(MODELS), Formula = factor(FORMULA_LAB[REF_FORMULA], levels = levels(s4d$Formula)))
s4 <- ggplot(s4d, aes(MDAPE, Formula)) +
  geom_vline(xintercept = MDAPE_LIMIT, linetype = 2, linewidth = .3, colour = "grey40") +
  geom_point(position = position_jitter(height = .18, width = 0, seed = 1),
             size = .45, alpha = .35, colour = "grey30", stroke = 0) +
  geom_boxplot(aes(fill = Formula), outlier.shape = NA, width = .6, alpha = .75,
               linewidth = .3, colour = "grey15", median.linewidth = .8) +
  geom_text(data = ref4, aes(x = 170, y = Formula, label = "ref."), size = 2.2, hjust = 1,
            colour = "grey30", fontface = "italic") +
  scale_fill_manual(values = FORMULA_COL, guide = "none") +
  scale_x_log10(breaks = c(5, 10, 30, 100), labels = c("5", "10", "30", "100")) +
  coord_cartesian(xlim = c(4, 180)) +
  facet_grid(Model ~ BMI_strip, switch = "y") +
  labs(x = "MDAPE (%, log scale)", y = NULL) +
  theme_ms +
  theme(strip.placement = "outside", strip.text.y.left = element_text(angle = 90, hjust = .5),
        strip.text.x = element_text(size = 7, hjust = .5), panel.spacing.x = unit(2.5, "mm"))
save_ms(s4, "Figure_S4", height = 105)

# ---------------------------------------------------------------- S5
# LOESS su ln(Cm/Cp) limitato a 0-720 min: oltre, i prelievi sono pochi (quasi solo Dyck) e la
# curva estrapola in modo instabile.
pct_lab <- \(x) paste0(round(100 * (exp(x) - 1)), "%")
s5 <- pk |>
  filter(TEMPO_min <= 720, is.finite(LPE)) |>
  mutate(Group = factor(ifelse(BMI_kg_m2 >= 30, "BMI ≥30 kg/m²", "BMI <30 kg/m²"),
                        levels = c("BMI <30 kg/m²", "BMI ≥30 kg/m²"))) |>
  ggplot(aes(TEMPO_min, LPE, colour = Formula, linetype = Formula)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = log(.8), ymax = log(1.2), fill = "grey93") +
  geom_hline(yintercept = 0, linewidth = .3, colour = "grey40") +
  geom_smooth(method = "loess", formula = y ~ x, se = FALSE, span = .5, linewidth = .6) +
  scale_colour_manual(values = FORMULA_COL, name = NULL) +
  scale_linetype_manual(values = LTY, name = NULL) +
  scale_x_continuous(trans = pseudo_log_trans(sigma = 1, base = 10),
                     breaks = c(0, 5, 15, 60, 240, 720)) +
  scale_y_continuous(labels = pct_lab, breaks = log(1 + c(-.5, -.2, 0, .2, .5, 1))) +
  coord_cartesian(ylim = log(1 + c(-.55, 1.1))) +
  facet_grid(Group ~ Model) +
  labs(x = "Time from start of administration (min, pseudo-log scale)",
       y = "Prediction error, ln(Cm/Cp) expressed as %") +
  theme_ms + theme(strip.text.y = element_text(angle = -90))
save_ms(s5, "Figure_S5", height = 110)

# ---------------------------------------------------------------- S6
s6 <- pk |>
  filter(CP_OSS > 0, CP_PRED > 0) |>
  mutate(Group = factor(ifelse(BMI_kg_m2 >= 30, "BMI ≥30 kg/m²", "BMI <30 kg/m²"),
                        levels = c("BMI <30 kg/m²", "BMI ≥30 kg/m²"))) |>
  arrange(Group) |>
  ggplot(aes(CP_PRED, CP_OSS)) +
  geom_point(aes(colour = Group), size = .45, alpha = .35, stroke = 0) +
  geom_abline(slope = 1, intercept = 0, linewidth = .35, colour = "black") +
  geom_smooth(method = "loess", formula = y ~ x, se = FALSE, colour = "#C00000", linewidth = .45) +
  scale_x_log10(breaks = c(.01, .1, 1, 10), labels = c("0.01", "0.1", "1", "10")) +
  scale_y_log10(breaks = c(.01, .1, 1, 10), labels = c("0.01", "0.1", "1", "10")) +
  scale_colour_manual(values = c("BMI <30 kg/m²" = "grey55", "BMI ≥30 kg/m²" = "#E69F00"), name = NULL) +
  coord_equal() +
  facet_grid(Model ~ Formula) +
  labs(x = "Predicted Cp (µg/mL, log scale)", y = "Measured Cp (µg/mL, log scale)") +
  guides(colour = guide_legend(override.aes = list(size = 2, alpha = 1))) +
  theme_ms + theme(strip.text = element_text(hjust = .5), strip.text.y = element_text(angle = -90),
                   panel.spacing = unit(2, "mm"))
save_ms(s6, "Figure_S6", height = 82)

# ---------------------------------------------------------------- S7
# LOESS solo per Schnider: nel modello di Eleveld i punti sono concentrati attorno a 0 e la curva
# sarebbe guidata da pochi valori estremi (es. James, 3 soggetti oltre -10 kg).
s7_panel <- function(mod, smooth) {
  d <- filter(delta, MODEL == mod)
  ref <- FORMULA_LAB[REF_FORMULA[[mod]]]
  g <- ggplot(d, aes(dLBM, dMDAPE, colour = Formula)) +
    geom_hline(yintercept = 0, linewidth = .3, colour = "grey40") +
    geom_vline(xintercept = 0, linewidth = .3, colour = "grey40") +
    geom_point(size = .8, alpha = .55, stroke = 0, show.legend = FALSE)
  if (smooth) g <- g + geom_smooth(aes(linetype = Formula), method = "loess", formula = y ~ x,
                                   se = FALSE, linewidth = .6, show.legend = TRUE)
  else g <- g + theme(legend.position = "none")
  g + scale_colour_manual(values = FORMULA_COL, limits = names(FORMULA_COL), name = NULL) +
    scale_linetype_manual(values = LTY, limits = names(FORMULA_COL), name = NULL) +
    labs(title = sprintf("%s (reference: %s)", MODEL_LAB[[mod]], ref),
         x = "Lean body mass difference vs reference (kg)",
         y = "MDAPE difference vs reference (points)") +
    theme_ms + theme(plot.title = element_text(face = "bold", size = 8))
}
s7 <- (s7_panel("SCHNIDER", TRUE) + theme(legend.position = "bottom")) +
  (s7_panel("ELEVELD", FALSE) + theme(legend.position = "none")) +
  plot_layout(guides = "collect") + plot_annotation(tag_levels = "A") &
  theme(legend.position = "bottom")
save_ms(s7, "Figure_S7", height = 90)

# ---------------------------------------------------------------- S8
virt <- read_csv(file.path(SIM_DIR, "tci_virtuale.csv"), show_col_types = FALSE) |>
  mutate(Model = lab_model(MODEL), Formula = lab_formula(FORMULA),
         Sex = factor(ifelse(SESSO == "M", "Men (175 cm, 40 years)", "Women (162 cm, 40 years)")))
peak8 <- tibble(Sex = factor(levels(virt$Sex)), x = JAMES_PEAK_BMI[c("M", "F")])
s8 <- ggplot(virt, aes(BMI, BIS_TRUE_60)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = 40, ymax = 60, fill = "grey93") +
  geom_vline(data = peak8, aes(xintercept = x), linetype = 3, linewidth = .35, colour = "grey35") +
  geom_line(aes(colour = Formula, linetype = Formula), linewidth = .7) +
  scale_colour_manual(values = FORMULA_COL, name = NULL) +
  scale_linetype_manual(values = LTY, name = NULL) +
  scale_x_continuous(breaks = seq(20, 60, 10)) +
  facet_grid(Model ~ Sex) +
  labs(x = "BMI (kg/m²)", y = "BIS at 60 min in the 'true' patient (Eleveld-Al-Sallami)") +
  theme_ms + theme(strip.text.x = element_text(hjust = .5), strip.text.y = element_text(angle = -90))
save_ms(s8, "Figure_S8", height = 110)

cat("Figure supplementari salvate in", normalizePath(MS_DIR), "\n")
