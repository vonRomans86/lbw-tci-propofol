# =============================================================================
# 01_import.R — lettura del dataset finale e costruzione dei dati di analisi
# Input : ../data/derived/{studi,soggetti,dosi,concentrazioni}.csv
# Output: output/rds/{studies,subjects,doses,samples,pk_long}.rds
# =============================================================================
source("00_setup.R")

studies  <- read_csv(file.path(DATA_DIR, "studi.csv"), show_col_types = FALSE)
subjects <- read_csv(file.path(DATA_DIR, "soggetti.csv"), show_col_types = FALSE)
doses    <- read_csv(file.path(DATA_DIR, "dosi.csv"), show_col_types = FALSE)
samples  <- read_csv(file.path(DATA_DIR, "concentrazioni.csv"), show_col_types = FALSE)

# ---------------------------------------------------------------- soggetti
subjects <- subjects |>
  mutate(
    SESSO = factor(SESSO, levels = c("M", "F")),
    BMI_CLASS = cut(BMI_kg_m2, BMI_BREAKS, labels = BMI_LAB, right = FALSE),
    BEYOND_JAMES_PEAK = BMI_kg_m2 > JAMES_PEAK_BMI[as.character(SESSO)],
    DOSE_mg_kg = DOSE_TOTALE_mg / PESO_kg,
    STUDIO = factor(STUDIO, levels = studies$STUDIO)
  )

# ---------------------------------------------------------------- prelievi
# Flag: prelievo entro BOLUS_WINDOW minuti dall'inizio di un bolo (analisi di sensibilità)
boli <- doses |>
  left_join(select(subjects, ID_SOGGETTO, PESO_kg), by = "ID_SOGGETTO") |>
  filter(DURATA_min <= BOLUS_MAX_DUR, DOSE_mg / PESO_kg >= BOLUS_MIN_MG_KG) |>
  select(ID_SOGGETTO, OCCASIONE, BOLUS_START = INIZIO_min)

near_bolus <- samples |>
  select(ID_SOGGETTO, OCCASIONE, TEMPO_min) |>
  distinct() |>
  inner_join(boli, by = c("ID_SOGGETTO", "OCCASIONE"), relationship = "many-to-many") |>
  filter(TEMPO_min >= BOLUS_START, TEMPO_min - BOLUS_START < BOLUS_WINDOW) |>
  distinct(ID_SOGGETTO, OCCASIONE, TEMPO_min) |>
  mutate(NEAR_BOLUS = TRUE)

samples <- samples |>
  mutate(SAMPLE_ID = row_number()) |>
  left_join(near_bolus, by = c("ID_SOGGETTO", "OCCASIONE", "TEMPO_min")) |>
  mutate(NEAR_BOLUS = coalesce(NEAR_BOLUS, FALSE),
         TIME_CLASS = cut(TEMPO_min, TIME_BREAKS, labels = TIME_LAB, right = FALSE)) |>
  left_join(select(subjects, ID_SOGGETTO, STUDIO, SESSO, ETA_anni, PESO_kg, ALTEZZA_cm,
                   BMI_kg_m2, BMI_CLASS, BEYOND_JAMES_PEAK), by = "ID_SOGGETTO")

n_nonpos <- sum(samples$CP_OSS_ug_mL <= 0, na.rm = TRUE)
if (n_nonpos > 0) message("Attenzione: ", n_nonpos, " Cp misurate <= 0 (escluse dal formato lungo)")

# ---------------------------------------------------------------- formato lungo
# Un record per prelievo × modello × formula
lbm_long <- subjects |>
  select(ID_SOGGETTO, starts_with("LBW_")) |>
  pivot_longer(-ID_SOGGETTO, names_to = "FORMULA", names_prefix = "LBW_", values_to = "LBM") |>
  mutate(FORMULA = str_remove(FORMULA, "_kg$"))

pred_long <- samples |>
  select(SAMPLE_ID, matches("^(CP|CE)_(SCHNIDER|ELEVELD)_")) |>
  pivot_longer(-SAMPLE_ID, names_to = c(".value", "MODEL", "FORMULA"),
               names_pattern = "^(CP|CE)_(SCHNIDER|ELEVELD)_(.+)$") |>
  rename(CP_PRED = CP, CE_PRED = CE)

pk_long <- samples |>
  filter(CP_OSS_ug_mL > 0) |>
  select(SAMPLE_ID, ID_SOGGETTO, OCCASIONE, TEMPO_min, TIME_CLASS, CP_OSS = CP_OSS_ug_mL,
         CP_CORRETTA, NEAR_BOLUS, STUDIO, SESSO, ETA_anni, PESO_kg, ALTEZZA_cm, BMI_kg_m2,
         BMI_CLASS, BEYOND_JAMES_PEAK) |>
  inner_join(pred_long, by = "SAMPLE_ID") |>
  left_join(lbm_long, by = c("ID_SOGGETTO", "FORMULA")) |>
  mutate(
    PE  = (CP_OSS - CP_PRED) / CP_PRED * 100,     # Varvel: errore rispetto al predetto
    LPE = log(CP_OSS / CP_PRED),
    MODEL = factor(MODEL, levels = MODELS),
    FORMULA = factor(FORMULA, levels = FORMULAS)
  )

stopifnot(
  all(FORMULAS %in% levels(droplevels(pk_long$FORMULA))),
  nrow(pk_long) == sum(samples$CP_OSS_ug_mL > 0) * length(MODELS) * length(FORMULAS),
  all(is.finite(pk_long$PE))
)

save_rds(studies, "studies")
save_rds(subjects, "subjects")
save_rds(doses, "doses")
save_rds(samples, "samples")
save_rds(pk_long, "pk_long")

cat(sprintf("Import completato: %d studi, %d soggetti, %d prelievi, %d record modello x formula\n",
            nrow(studies), nrow(subjects), nrow(samples), nrow(pk_long)))
cat(sprintf("Prelievi entro %g min da un bolo: %d\n", BOLUS_WINDOW, sum(samples$NEAR_BOLUS)))
