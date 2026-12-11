# =============================================================================
# 05_mixed_models.R — conferma con modelli misti e modificazione d'effetto da BMI
#   indice ~ formula + (1 | studio/soggetto)              vs  indice ~ 1 + (1 | studio/soggetto)
#   indice ~ formula * classe BMI + (1 | studio/soggetto) vs  indice ~ formula + classe BMI + (...)
#   Test del rapporto di verosimiglianza (ML). Contrasti formula vs riferimento con emmeans
#   (Dunnett), complessivi e per classe di BMI.
#   Correlazione di Spearman tra Δ MDAPE e Δ massa magra (formula - riferimento).
# Indici: MDPE, MDAPE (e log(MDAPE) come sensibilità alla asimmetria).
# Output: output/tables/05_mixed_models.xlsx
# =============================================================================
source("00_setup.R")

subj <- load_rds("varvel_subject") |>
  mutate(logMDAPE = log(MDAPE), FORMULA = factor(FORMULA, levels = FORMULAS))
pk <- load_rds("pk_long")

lrt <- function(m1, m0) {
  a <- anova(m0, m1)     # refit con ML automatico
  tibble(chi2 = a$Chisq[2], df = a$Df[2], p = a$`Pr(>Chisq)`[2],
         AIC_null = a$AIC[1], AIC_model = a$AIC[2])
}

ctrl <- lmerControl(optimizer = "bobyqa", calc.derivs = FALSE)
fits <- list(); lrt_tab <- list(); ctr_tab <- list(); ctr_bmi <- list()

for (mod in MODELS) {
  d <- subj |> filter(MODEL == mod) |>
    mutate(FORMULA = relevel(droplevels(FORMULA), ref = REF_FORMULA[[mod]]))
  for (met in c("MDPE", "MDAPE", "logMDAPE")) {
    f0  <- as.formula(paste(met, "~ 1 + (1 | STUDIO/ID_SOGGETTO)"))
    f1  <- as.formula(paste(met, "~ FORMULA + (1 | STUDIO/ID_SOGGETTO)"))
    f2a <- as.formula(paste(met, "~ FORMULA + BMI_CLASS + (1 | STUDIO/ID_SOGGETTO)"))
    f2  <- as.formula(paste(met, "~ FORMULA * BMI_CLASS + (1 | STUDIO/ID_SOGGETTO)"))
    m0  <- lmer(f0, d, REML = FALSE, control = ctrl)
    m1  <- lmer(f1, d, REML = FALSE, control = ctrl)
    m2a <- lmer(f2a, d, REML = FALSE, control = ctrl)
    m2  <- lmer(f2, d, REML = FALSE, control = ctrl)
    fits[[paste(mod, met)]] <- m2

    lrt_tab[[length(lrt_tab) + 1]] <- bind_rows(
      lrt(m1, m0) |> mutate(test = "Effect of equation"),
      lrt(m2, m2a) |> mutate(test = "Equation x BMI class interaction")
    ) |> mutate(MODEL = mod, metric = met, .before = 1)

    # Contrasti vs riferimento (Dunnett) — complessivi e per classe di BMI
    em1 <- emmeans(m1, ~FORMULA)
    ctr_tab[[length(ctr_tab) + 1]] <- as_tibble(summary(contrast(em1, "trt.vs.ctrl"),
                                                        infer = TRUE)) |>
      mutate(MODEL = mod, metric = met, .before = 1)
    em2 <- emmeans(m2, ~FORMULA | BMI_CLASS)
    ctr_bmi[[length(ctr_bmi) + 1]] <- as_tibble(summary(contrast(em2, "trt.vs.ctrl"),
                                                        infer = TRUE)) |>
      mutate(MODEL = mod, metric = met, .before = 1)
  }
}

lrt_tab <- bind_rows(lrt_tab) |>
  mutate(Model = MODEL_LAB[MODEL], chi2 = round(chi2, 2), p = fmt_p(p),
         across(starts_with("AIC"), \(x) round(x, 1))) |>
  select(Model, metric, test, chi2, df, p, AIC_null, AIC_model)
clean_ctr <- function(x) x |>
  mutate(Model = MODEL_LAB[MODEL], across(where(is.numeric) & !any_of("df"), \(v) round(v, 3)),
         p.value = fmt_p(p.value)) |>
  select(-MODEL) |> relocate(Model)
ctr_tab <- clean_ctr(bind_rows(ctr_tab))
ctr_bmi <- clean_ctr(bind_rows(ctr_bmi))

# ---------------------------------------------------------------- Δ MDAPE vs Δ massa magra
lbm_subj <- pk |> distinct(ID_SOGGETTO, FORMULA, LBM)
delta <- map_dfr(MODELS, \(mod) {
  ref <- REF_FORMULA[[mod]]
  s <- subj |> filter(MODEL == mod) |> select(ID_SOGGETTO, FORMULA, MDAPE, MDPE) |>
    left_join(lbm_subj, by = c("ID_SOGGETTO", "FORMULA"))
  r <- s |> filter(FORMULA == ref) |> select(ID_SOGGETTO, MDAPE_ref = MDAPE, MDPE_ref = MDPE,
                                            LBM_ref = LBM)
  s |> filter(FORMULA != ref) |> left_join(r, by = "ID_SOGGETTO") |>
    mutate(MODEL = mod, REF = ref, dMDAPE = MDAPE - MDAPE_ref, dMDPE = MDPE - MDPE_ref,
           dLBM = LBM - LBM_ref)
})
save_rds(delta, "delta_vs_reference")

spear <- delta |>
  group_by(MODEL, FORMULA) |>
  summarise(n = n(),
            rho_dMDAPE = suppressWarnings(cor.test(dMDAPE, dLBM, method = "spearman", exact = FALSE))$estimate,
            p_dMDAPE   = suppressWarnings(cor.test(dMDAPE, dLBM, method = "spearman", exact = FALSE))$p.value,
            rho_dMDPE  = suppressWarnings(cor.test(dMDPE, dLBM, method = "spearman", exact = FALSE))$estimate,
            p_dMDPE    = suppressWarnings(cor.test(dMDPE, dLBM, method = "spearman", exact = FALSE))$p.value) |>
  ungroup() |>
  mutate(Model = MODEL_LAB[MODEL], Formula = FORMULA_LAB[as.character(FORMULA)],
         across(starts_with("rho"), \(x) round(x, 3)), across(starts_with("p_"), fmt_p)) |>
  select(Model, Formula, everything(), -MODEL, -FORMULA)

save_table(lrt_tab, "05_T12_lrt")
save_table(ctr_tab, "05_T13_contrasts")
save_table(ctr_bmi, "05_T14_contrasts_by_bmi")
save_table(spear, "05_T15_spearman_dlbm")
save_xlsx(list(T12_LRT = lrt_tab, T13_contrasts = ctr_tab, T14_contrasts_by_BMI = ctr_bmi,
               T15_Spearman_dLBM = spear), "05_mixed_models")

print(lrt_tab, n = Inf)
