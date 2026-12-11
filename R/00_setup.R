# =============================================================================
# 00_setup.R — pacchetti, percorsi, costanti e funzioni comuni
# Tutti gli altri script iniziano con source("00_setup.R").
# Directory di lavoro attesa: la cartella R/ del repository (aprire lbw-tci-propofol.Rproj e fare setwd("R"),
# oppure lanciare ./run_all.sh dalla radice).
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(purrr)
  library(stringr)
  library(forcats)
  library(ggplot2)
  library(patchwork)
  library(scales)
  library(lme4)
  library(emmeans)
  library(writexl)
})

options(dplyr.summarise.inform = FALSE, width = 140)

# ---------------------------------------------------------------- percorsi
DATA_DIR <- file.path("..", "data", "derived")
if (!dir.exists(DATA_DIR)) {
  stop("Cartella dati non trovata: ", normalizePath(DATA_DIR, mustWork = FALSE),
       "\nImposta la directory di lavoro sulla cartella R/ e prepara i dati (vedi data/README.md).")
}
OUT_DIR <- file.path("..", "output")
TAB_DIR <- file.path(OUT_DIR, "tables")
FIG_DIR <- file.path(OUT_DIR, "figures")
RDS_DIR <- file.path(OUT_DIR, "rds")
for (d in c(TAB_DIR, FIG_DIR, RDS_DIR)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

# ---------------------------------------------------------------- costanti
MODELS   <- c("SCHNIDER", "ELEVELD")
MODEL_LAB <- c(SCHNIDER = "Schnider", ELEVELD = "Eleveld")

FORMULAS <- c("JAMES", "JANMAHASATIAN", "AL_SALLAMI", "BOER", "HUME")
FORMULA_LAB <- c(JAMES = "James", JANMAHASATIAN = "Janmahasatian",
                 AL_SALLAMI = "Al-Sallami", BOER = "Boer", HUME = "Hume")
# Formula originale di ciascun modello = riferimento per i confronti
REF_FORMULA <- c(SCHNIDER = "JAMES", ELEVELD = "AL_SALLAMI")

# Palette Okabe-Ito (leggibile anche per daltonici), un colore fisso per formula
FORMULA_COL <- c(James = "#D55E00", Janmahasatian = "#0072B2", `Al-Sallami` = "#56B4E9",
                 Boer = "#009E73", Hume = "#CC79A7")

# Descrizione in inglese delle popolazioni (per le tabelle)
STUDY_POP_EN <- c(
  BAI = "Adult cardiac surgery patients (CABG), learning set",
  COR = "Obese patients, ASA I-II",
  DDR = "Adult volunteers, sedation (DeRamp)",
  DFR = "Adult volunteers, sedation (Fixed Reduction)",
  DIS = "Adult volunteers, 5 inductions at different rates",
  DRH = "Adult volunteers with red and dark hair",
  DYC = "Adult male volunteers",
  GEP = "Surgical patients under regional anaesthesia",
  SCH = "Adult volunteers, 2 occasions",
  SER = "Morbidly obese patients",
  STR = "Female volunteers, rapid bolus"
)

BMI_BREAKS <- c(-Inf, 25, 30, 40, Inf)
BMI_LAB    <- c("<25", "25-29.9", "30-39.9", ">=40")

TIME_BREAKS <- c(-Inf, 5, 60, Inf)              # minuti dall'inizio dell'occasione
TIME_LAB    <- c("0-5 min", "5-60 min", ">60 min")

# Picco dell'equazione di James (BMI oltre il quale la LBM decresce)
JAMES_PEAK_BMI <- c(F = 1.07e4 / (2 * 148), M = 1.1e4 / (2 * 128))   # 36.1 e 43.0

# Soglie di Varvel e margine di equivalenza
MDPE_LIMIT  <- 20     # |MDPE| <= 20 %
MDAPE_LIMIT <- 30     # MDAPE <= 30 %
EQ_MARGIN   <- 5      # punti percentuali di MDAPE
ALPHA       <- 0.05

# Divergence: soggetti con almeno N prelievi distribuiti su almeno SPAN minuti
DIV_MIN_N    <- 4
DIV_MIN_SPAN <- 30

# Bolo (per l'analisi di sensibilità): dose >= 0.5 mg/kg somministrata in <= 1 min;
# si escludono i prelievi entro 2 min dall'inizio di un bolo
BOLUS_MIN_MG_KG <- 0.5
BOLUS_MAX_DUR   <- 1
BOLUS_WINDOW    <- 2

# Studi usati per sviluppare ciascun modello (analisi di sensibilità).
# Schnider 1998 = studio SCH. Eleveld 2018 (Tabella 1) ha usato tutti gli 11 dataset
# opentci inclusi qui: per Eleveld l'esclusione non è possibile (tutta l'analisi è in-sample).
DERIVATION_STUDIES <- list(SCHNIDER = "SCH",
                           ELEVELD = c("BAI", "COR", "DDR", "DFR", "DIS", "DRH", "DYC", "GEP",
                                       "SCH", "SER", "STR"))

# Simulazioni aggiuntive prodotte da python/simulazioni_aggiuntive.py
SIM_DIR <- file.path("..", "output", "sim")

# Modello PD (BIS) di Eleveld 2018 — vedi 09_emax_bis.R
PD <- list(
  E0        = 93,
  CE50_REF  = 3.08,      # µg/mL a 35 anni
  CE50_AGE  = -0.00635,  # per anno
  # Eleveld 2018, Tabella 3: Q9 = 1.89 per Ce < Ce50, Q4 = 1.47 per Ce > Ce50 (verificato)
  GAMMA_LOW  = 1.89,     # Ce <  Ce50
  GAMMA_HIGH = 1.47,     # Ce >= Ce50
  OMEGA2_CE50 = 0.242,   # varianza inter-individuale (log-normale) di Ce50
  N_MC = 1000            # campioni Monte Carlo di Ce50 per soggetto
)
BIS_DELTA_THR <- c(5, 10)

set.seed(20261111)

# ---------------------------------------------------------------- tema grafico
theme_set(
  theme_bw(base_size = 10) +
    theme(panel.grid.minor = element_blank(),
          strip.background = element_rect(fill = "grey95", colour = "grey70"),
          legend.position = "bottom")
)

# ---------------------------------------------------------------- funzioni di formato
fmt_num <- function(x, d = 1) formatC(x, format = "f", digits = d, big.mark = "")

med_iqr <- function(x, d = 1) {
  x <- x[is.finite(x)]
  if (!length(x)) return(NA_character_)
  q <- quantile(x, c(.5, .25, .75), names = FALSE)
  sprintf("%s [%s; %s]", fmt_num(q[1], d), fmt_num(q[2], d), fmt_num(q[3], d))
}
med_iqr_range <- function(x, d = 1) {
  x <- x[is.finite(x)]
  if (!length(x)) return(NA_character_)
  sprintf("%s (%s-%s)", med_iqr(x, d), fmt_num(min(x), d), fmt_num(max(x), d))
}
n_pct <- function(k, n, d = 0) sprintf("%d (%s%%)", k, fmt_num(100 * k / n, d))
fmt_p <- function(p) ifelse(is.na(p), NA_character_,
                            ifelse(p < 0.001, "<0.001", formatC(p, format = "f", digits = 3)))

save_table <- function(x, name) {
  write_csv(x, file.path(TAB_DIR, paste0(name, ".csv")), na = "")
  invisible(x)
}
save_xlsx <- function(sheets, name) {
  write_xlsx(sheets, file.path(TAB_DIR, paste0(name, ".xlsx")))
}
save_fig <- function(plot, name, width = 180, height = 120) {
  ggsave(file.path(FIG_DIR, paste0(name, ".png")), plot, width = width, height = height,
         units = "mm", dpi = 300)
  ggsave(file.path(FIG_DIR, paste0(name, ".pdf")), plot, width = width, height = height,
         units = "mm")
  invisible(plot)
}
load_rds <- function(name) readRDS(file.path(RDS_DIR, paste0(name, ".rds")))
save_rds <- function(x, name) saveRDS(x, file.path(RDS_DIR, paste0(name, ".rds")))

lab_formula <- function(x) factor(FORMULA_LAB[x], levels = FORMULA_LAB)
lab_model   <- function(x) factor(MODEL_LAB[x], levels = MODEL_LAB)

# ---------------------------------------------------------------- metriche di Varvel
# pe: errori di prestazione (%) di un soggetto; time: tempo (min) dei prelievi
varvel_one <- function(pe, time) {
  mdpe <- median(pe)
  ok_div <- length(pe) >= DIV_MIN_N && diff(range(time)) >= DIV_MIN_SPAN
  div <- if (ok_div) unname(coef(lm(abs(pe) ~ I(time / 60)))[2]) else NA_real_   # %/h
  lpe <- log(1 + pe / 100)                                                          # ln(Cm/Cp)
  tibble(
    n_samples  = length(pe),
    MDPE       = mdpe,
    MDAPE      = median(abs(pe)),
    wobble     = median(abs(pe - mdpe)),
    divergence = div,
    MdLPE      = 100 * (exp(median(lpe)) - 1),
    MdALPE     = 100 * (exp(median(abs(lpe))) - 1),
    P20        = 100 * mean(abs(pe) <= 20),
    P30        = 100 * mean(abs(pe) <= 30)
  )
}

# pk: dati in formato lungo (un prelievo × modello × formula, vedi 01_import.R)
compute_varvel <- function(pk, by = character(0)) {
  pk |>
    group_by(across(all_of(c("MODEL", "FORMULA", by, "ID_SOGGETTO", "STUDIO", "BMI_CLASS",
                             "SESSO", "BEYOND_JAMES_PEAK")))) |>
    summarise(varvel_one(PE, TEMPO_min), .groups = "drop") |>
    mutate(absMDPE = abs(MDPE),
           ACC_MDPE = abs(MDPE) <= MDPE_LIMIT,
           ACC_MDAPE = MDAPE <= MDAPE_LIMIT,
           ACC_BOTH = ACC_MDPE & ACC_MDAPE)
}

# ---------------------------------------------------------------- test
VARVEL_METRICS <- c("MDPE", "absMDPE", "MDAPE", "wobble", "divergence")

# Matrice soggetti × formule per una metrica (solo soggetti completi)
wide_metric <- function(subj, model, metric) {
  subj |>
    filter(MODEL == model) |>
    select(ID_SOGGETTO, FORMULA, value = all_of(metric)) |>
    pivot_wider(names_from = FORMULA, values_from = value) |>
    select(ID_SOGGETTO, all_of(FORMULAS)) |>
    filter(if_all(all_of(FORMULAS), is.finite))
}

# Friedman + W di Kendall
friedman_one <- function(w) {
  m <- as.matrix(w[, FORMULAS])
  n <- nrow(m); k <- ncol(m)
  if (n < 3) return(tibble(n = n, chi2 = NA, df = NA, p = NA, kendall_W = NA))
  ft <- friedman.test(m)
  tibble(n = n, chi2 = unname(ft$statistic), df = unname(ft$parameter), p = ft$p.value,
         kendall_W = unname(ft$statistic) / (n * (k - 1)))
}

# Wilcoxon appaiato + stimatore di Hodges-Lehmann (formula - riferimento)
wilcox_hl <- function(x, ref, conf = 0.95) {
  d <- x - ref
  out <- tibble(n = length(d), median_diff = median(d), HL = NA_real_, CI_low = NA_real_,
                CI_high = NA_real_, V = NA_real_, p = NA_real_)
  if (sum(d != 0) < 2) { out$HL <- 0; out$p <- 1; return(out) }
  wt <- suppressWarnings(wilcox.test(x, ref, paired = TRUE, conf.int = TRUE,
                                     conf.level = conf, exact = FALSE))
  out$HL <- unname(wt$estimate); out$CI_low <- wt$conf.int[1]; out$CI_high <- wt$conf.int[2]
  out$V <- unname(wt$statistic); out$p <- wt$p.value
  out
}

# Q di Cochran per k misure binarie appaiate
cochran_q <- function(m) {
  m <- as.matrix(m) * 1
  k <- ncol(m); N <- sum(m)
  den <- k * N - sum(rowSums(m)^2)
  if (den == 0) return(tibble(Q = NA_real_, df = k - 1, p = NA_real_))
  q <- (k - 1) * (k * sum(colSums(m)^2) - N^2) / den
  tibble(Q = q, df = k - 1, p = pchisq(q, k - 1, lower.tail = FALSE))
}

mcnemar_p <- function(x, ref) {
  b <- sum(x & !ref); c <- sum(!x & ref)
  if (b + c == 0) return(1)
  mcnemar.test(matrix(c(sum(x & ref), c, b, sum(!x & !ref)), 2))$p.value
}

# Analisi primaria completa su un insieme di metriche individuali (riusata nei sottogruppi
# e nelle analisi di sensibilità). Restituisce una lista di tabelle.
primary_tests <- function(subj, metrics = VARVEL_METRICS) {
  glob <- list(); pair <- list(); acc <- list()
  for (mod in MODELS) {
    ref <- REF_FORMULA[[mod]]
    for (met in metrics) {
      w <- wide_metric(subj, mod, met)
      glob[[length(glob) + 1]] <- friedman_one(w) |> mutate(MODEL = mod, metric = met, .before = 1)
      alt <- setdiff(FORMULAS, ref)
      pr <- map_dfr(alt, \(f) wilcox_hl(w[[f]], w[[ref]]) |>
                      mutate(MODEL = mod, metric = met, FORMULA = f, REF = ref, .before = 1))
      pr$p_holm <- p.adjust(pr$p, "holm")
      pair[[length(pair) + 1]] <- pr
    }
    for (crit in c("ACC_MDPE", "ACC_MDAPE", "ACC_BOTH")) {
      w <- wide_metric(subj, mod, crit) |> mutate(across(all_of(FORMULAS), as.logical))
      if (!nrow(w)) next
      cq <- cochran_q(w[, FORMULAS])
      prop <- colMeans(w[, FORMULAS]) * 100
      alt <- setdiff(FORMULAS, ref)
      mp <- p.adjust(map_dbl(alt, \(f) mcnemar_p(w[[f]], w[[ref]])), "holm")
      acc[[length(acc) + 1]] <- tibble(
        MODEL = mod, criterion = crit, n = nrow(w),
        !!!setNames(as.list(round(prop, 1)), paste0("pct_", FORMULAS)),
        cochran_Q = cq$Q, cochran_p = cq$p,
        !!!setNames(as.list(mp), paste0("mcnemar_holm_", alt, "_vs_", ref)))
    }
  }
  list(global = bind_rows(glob), pairwise = bind_rows(pair), acceptability = bind_rows(acc))
}
