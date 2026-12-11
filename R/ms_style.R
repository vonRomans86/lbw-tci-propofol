# =============================================================================
# ms_style.R — stile comune delle figure del manoscritto e del supplementare
# (usato da 11_manuscript_figures.R e 12_supplementary_figures.R).
# Uscita: solo JPEG (600 dpi, qualità 95) in ../output/manuscript_figures/.
# Larghezza 174 mm = doppia colonna; testo 7-8 pt alla dimensione finale.
# =============================================================================
MS_DIR <- file.path("..", "output", "manuscript_figures"); dir.create(MS_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(MS_DIR, recursive = TRUE, showWarnings = FALSE)

BMI_LAB_PRINT <- c(`<25` = "<25", `25-29.9` = "25–29.9", `30-39.9` = "30–39.9", `>=40` = "≥40")
LTY <- c(James = "solid", Janmahasatian = "solid", `Al-Sallami` = "22", Boer = "solid", Hume = "solid")
STUDY_NAME <- c(BAI = "Bailey 1996", COR = "Cortínez 2010", DDR = "Doufas-DeRamp",
                DFR = "Doufas-Fixed reduction", DIS = "Doufas-Induction speed",
                DRH = "Doufas-Redhead", DYC = "Dyck 1992", GEP = "Gepts 1987",
                SCH = "Schnider 1998", SER = "Servin 1993", STR = "Struys 2007")

theme_ms <- theme_classic(base_size = 8, base_family = "Arial") +
  theme(axis.line = element_line(linewidth = .3, colour = "grey20"),
        axis.ticks = element_line(linewidth = .3, colour = "grey20"),
        axis.text = element_text(colour = "grey15"),
        panel.grid.major = element_line(linewidth = .2, colour = "grey92"),
        strip.background = element_blank(),
        strip.text = element_text(face = "bold", size = 8, hjust = 0),
        legend.position = "bottom",
        legend.key.width = unit(9, "mm"),
        legend.margin = margin(0, 0, 0, 0),
        plot.tag = element_text(face = "bold", size = 10),
        panel.spacing = unit(4, "mm"))
update_geom_defaults("text", list(family = "Arial"))

# ragg::agg_jpeg scrive JPEG con marcatore Adobe (senza JFIF), che alcuni programmi (python-docx,
# portali di invio) non riconoscono: si salva un PNG temporaneo e lo si converte con sips (macOS)
# in un JPEG JFIF standard, qualità 95; resta solo il .jpg.
save_ms <- function(plot, name, width = 174, height = 110) {
  png <- tempfile(fileext = ".png")
  jpg <- normalizePath(file.path(MS_DIR, paste0(name, ".jpg")), mustWork = FALSE)
  ggsave(png, plot, width = width, height = height, units = "mm", dpi = 600,
         device = ragg::agg_png, bg = "white")
  out <- system2("sips", c("-s", "format", "jpeg", "-s", "formatOptions", "95",
                           "-s", "dpiWidth", "600", "-s", "dpiHeight", "600",
                           shQuote(png), "--out", shQuote(jpg)), stdout = FALSE, stderr = FALSE)
  if (out != 0 || !file.exists(jpg)) stop("Conversione JPEG non riuscita per ", name)
  unlink(png)
  invisible(plot)
}
