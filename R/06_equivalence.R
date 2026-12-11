# =============================================================================
# 06_equivalence.R — equivalenza della MDAPE rispetto alla formula di riferimento
# TOST non parametrico sulle differenze appaiate d = MDAPE(formula) - MDAPE(riferimento):
#   H0a: d <= -margine  (Wilcoxon unilaterale, mu = -margine, "greater")
#   H0b: d >= +margine  (Wilcoxon unilaterale, mu = +margine, "less")
#   p_TOST = max(p_a, p_b); equivalenza se p_TOST < alpha, cioè se l'IC 90% di
#   Hodges-Lehmann è interamente dentro ±margine.
# Margine: EQ_MARGIN punti percentuali (00_setup.R). Anche per MDPE come informazione.
# Output: output/tables/06_equivalence.xlsx
# =============================================================================
source("00_setup.R")

subj <- load_rds("varvel_subject")

tost_one <- function(x, ref, margin = EQ_MARGIN) {
  d <- x - ref
  if (sum(d != 0) < 2) {
    return(tibble(n = length(d), HL = 0, CI90_low = 0, CI90_high = 0, p_lower = 0, p_upper = 0,
                  p_TOST = 0, equivalent = TRUE))
  }
  pl <- suppressWarnings(wilcox.test(d, mu = -margin, alternative = "greater", exact = FALSE))$p.value
  pu <- suppressWarnings(wilcox.test(d, mu = margin, alternative = "less", exact = FALSE))$p.value
  ci <- suppressWarnings(wilcox.test(d, conf.int = TRUE, conf.level = 1 - 2 * ALPHA, exact = FALSE))
  tibble(n = length(d), HL = unname(ci$estimate), CI90_low = ci$conf.int[1],
         CI90_high = ci$conf.int[2], p_lower = pl, p_upper = pu, p_TOST = max(pl, pu),
         equivalent = max(pl, pu) < ALPHA)
}

strata <- c(list(All = subj), split(subj, subj$BMI_CLASS))
eq <- imap_dfr(strata, \(d, s) {
  map_dfr(MODELS, \(mod) {
    ref <- REF_FORMULA[[mod]]
    map_dfr(c("MDAPE", "MDPE"), \(met) {
      w <- wide_metric(d, mod, met)
      map_dfr(setdiff(FORMULAS, ref), \(f) tost_one(w[[f]], w[[ref]]) |>
                mutate(stratum = s, MODEL = mod, metric = met, FORMULA = f, REF = ref, .before = 1))
    })
  })
})
save_rds(eq, "equivalence")

pretty <- eq |>
  mutate(Model = MODEL_LAB[MODEL], Formula = FORMULA_LAB[FORMULA], Reference = FORMULA_LAB[REF],
         `HL [90% CI]` = sprintf("%s [%s; %s]", fmt_num(HL, 2), fmt_num(CI90_low, 2),
                                 fmt_num(CI90_high, 2)),
         across(c(p_lower, p_upper, p_TOST), fmt_p),
         Margin = paste0("±", EQ_MARGIN)) |>
  select(stratum, Model, metric, Formula, Reference, n, `HL [90% CI]`, Margin, p_TOST, equivalent)

save_table(pretty, "06_T16_equivalence")
save_xlsx(list(T16_equivalence = pretty), "06_equivalence")
print(pretty |> filter(metric == "MDAPE"), n = Inf)
