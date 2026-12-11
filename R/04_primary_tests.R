# =============================================================================
# 04_primary_tests.R — la formula di massa magra cambia la performance del modello?
# Per ciascun modello (Schnider, Eleveld) e ciascun indice di Varvel:
#   1. Friedman sulle 5 formule (dati appaiati) + W di Kendall
#   2. Wilcoxon appaiato formula vs riferimento, correzione di Holm,
#      differenza di Hodges-Lehmann con IC 95%
#   3. Q di Cochran sulla % di soggetti accettabili + McNemar vs riferimento (Holm)
# Ripetuto su tutti i soggetti e per classe di BMI.
# Output: output/tables/04_primary_tests.xlsx, output/rds/primary_tests.rds
# =============================================================================
source("00_setup.R")

subj <- load_rds("varvel_subject")

strata <- c(list(All = subj), split(subj, subj$BMI_CLASS))
res <- imap(strata, \(d, s) {
  r <- primary_tests(d)
  map(r, \(x) mutate(x, stratum = s, .before = 1))
})

global   <- map_dfr(res, "global")
pairwise <- map_dfr(res, "pairwise")
accept   <- map_dfr(res, "acceptability")

pretty_global <- global |>
  mutate(Model = MODEL_LAB[MODEL], chi2 = round(chi2, 2), kendall_W = round(kendall_W, 3),
         p = fmt_p(p)) |>
  select(stratum, Model, metric, n, chi2, df, p, kendall_W)

pretty_pair <- pairwise |>
  mutate(Model = MODEL_LAB[MODEL], Formula = FORMULA_LAB[FORMULA], Reference = FORMULA_LAB[REF],
         `HL difference [95% CI]` = sprintf("%s [%s; %s]", fmt_num(HL, 2), fmt_num(CI_low, 2),
                                            fmt_num(CI_high, 2)),
         `median difference` = round(median_diff, 2),
         p = fmt_p(p), p_holm = fmt_p(p_holm)) |>
  select(stratum, Model, metric, Formula, Reference, n, `median difference`,
         `HL difference [95% CI]`, p, p_holm)

pretty_acc <- accept |>
  mutate(Model = MODEL_LAB[MODEL], cochran_Q = round(cochran_Q, 2),
         across(c(cochran_p, starts_with("mcnemar")), fmt_p)) |>
  select(stratum, Model, everything(), -MODEL)

save_rds(list(global = global, pairwise = pairwise, acceptability = accept), "primary_tests")
save_table(pretty_global, "04_T9_friedman")
save_table(pretty_pair, "04_T10_wilcoxon_vs_reference")
save_table(pretty_acc, "04_T11_cochran_mcnemar")
save_xlsx(list(T9_Friedman = pretty_global, T10_Wilcoxon_HL = pretty_pair,
               T11_Cochran_McNemar = pretty_acc), "04_primary_tests")

cat("\nFriedman, tutti i soggetti:\n")
print(pretty_global |> filter(stratum == "All"), n = Inf)
