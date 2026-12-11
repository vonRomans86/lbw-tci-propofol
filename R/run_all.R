# =============================================================================
# run_all.R — esegue l'intera analisi nell'ordine previsto
# Uso: dalla radice del repository: ./run_all.sh; oppure setwd("R") e
#      source("run_all.R"), oppure da terminale: Rscript run_all.R
# =============================================================================
# Prerequisito: python/simulazioni_aggiuntive.py (crea output/sim/ per S5 e lo script 10)
steps <- c(
  "01_import.R",          # lettura dati e formato lungo
  "02_descriptive.R",     # descrittiva popolazione e Cp misurate (T1-T4, F1-F4)
  "03_varvel_metrics.R",  # MDPE, MDAPE, wobble, divergence (T5-T8)
  "04_primary_tests.R",   # Friedman, Wilcoxon + HL, Cochran/McNemar (T9-T11)
  "05_mixed_models.R",    # modelli misti, interazione con BMI, Spearman (T12-T15)
  "06_equivalence.R",     # TOST sulla MDAPE (T16)
  "07_sensitivity.R",     # analisi di sensibilità (T17-T19)
  "08_figures.R",         # figure di performance (F5-F10)
  "09_emax_bis.R",        # analisi secondaria BIS/Emax (T20-T24, F11-F13)
  "10_tci_simulation.R",  # scenario TCI: dosi e BIS "veri" (T25-T27, F14-F15)
  "11_manuscript_figures.R",  # Figure 1-3 e S9 della versione breve (../output/manuscript_figures, JPEG)
  "12_supplementary_figures.R" # Figure S1-S8 (../output/manuscript_figures, JPEG)
)
sim_files <- file.path("..", "output", "sim",
                       c("schnider_centri.csv", "schnider_ricentrato.csv",
                         "tci_soggetti.csv", "tci_virtuale.csv"))
if (!all(file.exists(sim_files))) {
  stop("Mancano le simulazioni in output/sim/: eseguire prima ./run_all.sh dalla radice ",
       "(oppure python/simulazioni_aggiuntive.py).")
}
for (s in steps) {
  message("\n==================== ", s, " ====================")
  source(s, local = new.env(), echo = FALSE)
}
message("\nAnalisi completata. Risultati in: ", normalizePath(file.path("..", "output")))
writeLines(capture.output(sessionInfo()), file.path("..", "output", "sessionInfo.txt"))
