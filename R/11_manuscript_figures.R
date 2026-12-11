# =============================================================================
# 11_manuscript_figures.R — figure principali della versione breve (+ Figure S9)
#   Figure 1   massa magra vs BMI per equazione (curve teoriche + distribuzione dei soggetti)
#   Figure S9  MDPE per equazione, modello e classe di BMI (ex Figure 2 del manoscritto lungo)
#   Figure 2   forest plot ΔMDAPE vs equazione di riferimento (HL, IC 95%) — corregge il
#              disallineamento punti/barre di F8 (dodge diverso tra geom_point e geom_errorbar)
#   Figure 3   TCI simulata: velocità di mantenimento vs BMI nella popolazione virtuale
# Output: ../output/manuscript_figures/*.jpg (stile e salvataggio in ms_style.R).
# Richiede: 01_import.R, 03_varvel_metrics.R, 04_primary_tests.R e output/sim/tci_virtuale.csv.
# =============================================================================
source("00_setup.R")

source("ms_style.R")

subjects <- load_rds("subjects")

# =============================================================== Figure 1
lbm_fun <- list(
  JAMES = \(w, h, a, s) ifelse(s == "M", 1.1 * w - 128 * (w / h)^2, 1.07 * w - 148 * (w / h)^2),
  JANMAHASATIAN = \(w, h, a, s) { b <- w / (h / 100)^2
    ifelse(s == "M", 9270 * w / (6680 + 216 * b), 9270 * w / (8780 + 244 * b)) },
  AL_SALLAMI = \(w, h, a, s) { b <- w / (h / 100)^2
    j <- ifelse(s == "M", 9270 * w / (6680 + 216 * b), 9270 * w / (8780 + 244 * b))
    j * ifelse(s == "M", 0.88 + 0.12 / (1 + (a / 13.4)^-12.7), 1.11 - 0.11 / (1 + (a / 7.1)^-1.1)) },
  BOER = \(w, h, a, s) ifelse(s == "M", 0.407 * w + 0.267 * h - 19.2, 0.252 * w + 0.473 * h - 48.3),
  HUME = \(w, h, a, s) ifelse(s == "M", 0.32810 * w + 0.33929 * h - 29.5336,
                               0.29569 * w + 0.41813 * h - 43.2933)
)
SEX_LAB <- c(M = "Men (height 175 cm)", F = "Women (height 162 cm)")
grid1 <- expand_grid(SESSO = c("M", "F"), BMI = seq(15, 70, .25), FORMULA = FORMULAS) |>
  mutate(H = ifelse(SESSO == "M", 175, 162), W = BMI * (H / 100)^2,
         LBM = pmap_dbl(list(FORMULA, W, H, SESSO), \(f, w, h, s) lbm_fun[[f]](w, h, 40, s)),
         Formula = lab_formula(FORMULA), Sex = factor(SEX_LAB[SESSO], levels = SEX_LAB))
peak1 <- tibble(SESSO = c("M", "F"), x = JAMES_PEAK_BMI[c("M", "F")]) |>
  mutate(Sex = factor(SEX_LAB[SESSO], levels = SEX_LAB),
         lab = sprintf("James maximum\n%.1f kg/m²", x))
rug1 <- subjects |>
  mutate(Sex = factor(SEX_LAB[SESSO], levels = SEX_LAB), obese = BMI_kg_m2 >= 40)
n1 <- rug1 |> count(Sex) |> mutate(lab = sprintf("Study subjects (ticks): n = %d", n))

fig1 <- ggplot(grid1, aes(BMI, LBM)) +
  annotate("rect", xmin = 40, xmax = Inf, ymin = -Inf, ymax = Inf, fill = "grey95") +
  geom_vline(data = peak1, aes(xintercept = x), linetype = 3, linewidth = .35, colour = "grey35") +
  geom_text(data = peak1, aes(x = x + .8, y = 118, label = lab), hjust = 0, vjust = 1,
            size = 2.4, colour = "grey30", lineheight = .9) +
  geom_line(aes(colour = Formula, linetype = Formula), linewidth = .7) +
  geom_rug(data = rug1, aes(x = BMI_kg_m2, colour = NULL, alpha = obese), inherit.aes = FALSE,
           sides = "b", length = unit(2.2, "mm"), linewidth = .3) +
  geom_text(data = n1, aes(x = 16, y = 9, label = lab), hjust = 0, size = 2.4, colour = "grey30") +
  scale_colour_manual(values = FORMULA_COL, name = NULL) +
  scale_linetype_manual(values = LTY, name = NULL) +
  scale_alpha_manual(values = c(`FALSE` = .35, `TRUE` = 1), guide = "none") +
  scale_x_continuous(breaks = seq(20, 70, 10), expand = expansion(mult = .01)) +
  scale_y_continuous(limits = c(0, 120), breaks = seq(0, 120, 20), expand = expansion(mult = 0)) +
  facet_wrap(~Sex) +
  labs(x = "BMI (kg/m²)", y = "Estimated lean body mass (kg)") +
  theme_ms
save_ms(fig1, "Figure_1", height = 95)

# =============================================================== Figure 2
subj <- load_rds("varvel_subject") |>
  mutate(Model = lab_model(MODEL), Formula = fct_rev(lab_formula(FORMULA)))
n2 <- subjects |> count(BMI_CLASS) |>
  mutate(strip = sprintf("BMI %s kg/m² (n = %d)", BMI_LAB_PRINT[as.character(BMI_CLASS)], n))
subj <- subj |>
  mutate(BMI_strip = factor(n2$strip[match(as.character(BMI_CLASS), as.character(n2$BMI_CLASS))],
                            levels = n2$strip[match(BMI_LAB, as.character(n2$BMI_CLASS))]))
ref2 <- tibble(Model = lab_model(MODELS), Formula = factor(FORMULA_LAB[REF_FORMULA], levels = levels(subj$Formula)))

fig2 <- ggplot(subj, aes(MDPE, Formula)) +
  annotate("rect", xmin = -MDPE_LIMIT, xmax = MDPE_LIMIT, ymin = -Inf, ymax = Inf, fill = "grey93") +
  geom_vline(xintercept = 0, linewidth = .3, colour = "grey40") +
  geom_point(position = position_jitter(height = .18, width = 0, seed = 1),
             size = .45, alpha = .35, colour = "grey30", stroke = 0) +
  geom_boxplot(aes(fill = Formula), outlier.shape = NA, width = .6, alpha = .75,
               linewidth = .3, colour = "grey15", median.linewidth = .8) +
  geom_text(data = ref2, aes(x = 150, y = Formula, label = "ref."), size = 2.2,
            hjust = 1, colour = "grey30", fontface = "italic") +
  scale_fill_manual(values = FORMULA_COL, guide = "none") +
  scale_x_continuous(breaks = seq(-50, 150, 50)) +
  coord_cartesian(xlim = c(-70, 155)) +
  facet_grid(Model ~ BMI_strip, switch = "y") +
  labs(x = "MDPE (%)   ← overprediction · underprediction →", y = NULL) +
  theme_ms +
  theme(strip.placement = "outside", strip.text.y.left = element_text(angle = 90, hjust = .5),
        strip.text.x = element_text(size = 7, hjust = .5), panel.spacing.x = unit(2.5, "mm"))
save_ms(fig2, "Figure_S9", height = 105)

# =============================================================== Figure 3
tests <- load_rds("primary_tests")
strata <- c("All", BMI_LAB)
n_str <- c(All = nrow(subjects), table(subjects$BMI_CLASS)[BMI_LAB])
str_lab <- setNames(c(sprintf("All subjects\n(n = %d)", n_str[["All"]]),
                      sprintf("BMI %s\n(n = %d)", BMI_LAB_PRINT[BMI_LAB], n_str[BMI_LAB])), strata)

forest <- tests$pairwise |>
  filter(metric == "MDAPE") |>
  group_by(MODEL) |>
  mutate(k = match(FORMULA, setdiff(FORMULAS, REF_FORMULA[[first(MODEL)]]))) |>
  ungroup() |>
  mutate(y = (length(strata) - match(stratum, strata) + 1) + (2.5 - k) * .17,
         Formula = lab_formula(FORMULA),
         sig = factor(ifelse(p_holm < ALPHA, "p (Holm) < 0.05", "Not significant"),
                      levels = c("p (Holm) < 0.05", "Not significant")))

forest_panel <- function(mod, xlim, title) {
  d <- filter(forest, MODEL == mod)
  ggplot(d, aes(HL, y, colour = Formula)) +
    annotate("rect", xmin = -EQ_MARGIN, xmax = EQ_MARGIN, ymin = -Inf, ymax = Inf, fill = "grey93") +
    geom_hline(yintercept = seq(1.5, length(strata) - .5, 1), linewidth = .2, colour = "grey85") +
    geom_vline(xintercept = 0, linewidth = .3, colour = "grey40") +
    geom_errorbar(aes(xmin = CI_low, xmax = CI_high), width = 0, linewidth = .45, orientation = "y",
                  show.legend = TRUE) +
    geom_point(aes(shape = sig), size = 1.7, fill = "white", stroke = .6, show.legend = TRUE) +
    scale_colour_manual(values = FORMULA_COL, limits = names(FORMULA_COL), name = "Equation vs reference:") +
    scale_shape_manual(values = c(`p (Holm) < 0.05` = 16, `Not significant` = 21), name = NULL,
                       limits = levels(forest$sig)) +
    guides(colour = guide_legend(order = 1, override.aes = list(shape = 16)), shape = guide_legend(order = 2)) +
    scale_y_continuous(breaks = rev(seq_along(strata)), labels = str_lab, expand = expansion(add = .45)) +
    scale_x_continuous(limits = xlim) +
    labs(title = title, x = "Difference in MDAPE (percentage points)", y = NULL) +
    theme_ms +
    theme(panel.grid.major.y = element_blank(), axis.ticks.y = element_blank(),
          plot.title = element_text(face = "bold", size = 8))
}
f3a <- forest_panel("SCHNIDER", c(-25, 15), "Schnider (reference: James)")
f3b <- forest_panel("ELEVELD", c(-6, 6), "Eleveld (reference: Al-Sallami)") +
  theme(axis.text.y = element_blank())
fig3 <- (f3a + f3b + plot_layout(widths = c(1.15, 1), guides = "collect")) +
  plot_annotation(tag_levels = "A") &
  theme(legend.position = "bottom", legend.box = "vertical", legend.spacing.y = unit(1, "mm"),
        legend.title = element_text(size = 7.5))
save_ms(fig3, "Figure_2", height = 110)

# =============================================================== Figure 4
virt <- read_csv(file.path(SIM_DIR, "tci_virtuale.csv"), show_col_types = FALSE) |>
  mutate(Model = lab_model(MODEL), Formula = lab_formula(FORMULA),
         Sex = factor(ifelse(SESSO == "M", "Men (175 cm, 40 years)", "Women (162 cm, 40 years)")))
peak4 <- tibble(Sex = factor(levels(virt$Sex)), x = JAMES_PEAK_BMI[c("M", "F")])

fig4 <- ggplot(virt, aes(BMI, MAINT_50_60_mg_kg_h)) +
  annotate("rect", xmin = 40, xmax = Inf, ymin = -Inf, ymax = Inf, fill = "grey95") +
  geom_vline(data = peak4, aes(xintercept = x), linetype = 3, linewidth = .35, colour = "grey35") +
  geom_line(aes(colour = Formula, linetype = Formula), linewidth = .7) +
  scale_colour_manual(values = FORMULA_COL, name = NULL) +
  scale_linetype_manual(values = LTY, name = NULL) +
  scale_x_continuous(breaks = seq(20, 60, 10)) +
  scale_y_continuous(breaks = seq(4, 10, 1)) +
  facet_grid(Model ~ Sex) +
  labs(x = "BMI (kg/m²)", y = "Maintenance infusion rate at 50–60 min (mg/kg/h)") +
  theme_ms +
  theme(strip.text.x = element_text(hjust = .5), strip.text.y = element_text(angle = -90),
        axis.title.y = element_text(margin = margin(r = 6)))
save_ms(fig4, "Figure_3", height = 115)

cat("Figure del manoscritto salvate in", normalizePath(MS_DIR), "\n")
