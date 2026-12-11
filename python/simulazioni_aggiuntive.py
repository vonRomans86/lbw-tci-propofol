"""Simulazioni aggiuntive per l'analisi statistica (cartella "statistics R").

1. Schnider con covariata di massa magra ricentrata per ciascuna formula
   (analisi di sensibilità S5): centro_f = 59 + media(LBM_f - LBM_James) nei soggetti
   dello studio Schnider 1998, cioè lo stesso spostamento medio che la formula introduce
   nella popolazione su cui il modello è stato stimato.
2. Scenario TCI con obiettivo al sito effettore (Ce 3 µg/mL per 60 min, poi 2 µg/mL fino
   a 120 min) per ogni soggetto e per una popolazione virtuale (BMI 20-60), con ogni
   combinazione modello × formula. La pompa usa la combinazione indicata; il "paziente
   vero" segue il modello di Eleveld con Al-Sallami (il migliore sui dati misurati).

Uso: ~/.venv/bin/python -I simulazioni_aggiuntive.py <dataset_finale> <cartella_output>
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.linalg import expm

sys.path.insert(0, str(Path(__file__).parent))
import modelli as m  # noqa: E402

SLUG = {"James": "JAMES", "Janmahasatian": "JANMAHASATIAN", "Al-Sallami": "AL_SALLAMI",
        "Boer": "BOER", "Hume": "HUME"}

# ---------------------------------------------------------------- scenario TCI
DT = 10 / 60                 # passo del controllore (min)
T_END = 120.0
TARGETS = [(0.0, 3.0), (60.0, 2.0)]   # (inizio min, Ce obiettivo µg/mL)
RMAX = 200.0                 # mg/min (1200 mL/h di propofol 1%)
CE50_REF, CE50_AGE, E0, G_LOW, G_HIGH = 3.08, -0.00635, 93.0, 1.89, 1.47


def bis(ce, age):
    ce50 = CE50_REF * np.exp(CE50_AGE * (age - 35))
    g = np.where(ce < ce50, G_LOW, G_HIGH)
    return E0 * (1 - ce ** g / (ce50 ** g + ce ** g))


def transition(p, dt):
    a, b = m._system(p)
    aug = np.zeros((5, 5))
    aug[:4, :4], aug[:4, 4] = a, b
    e = expm(aug * dt)
    return e[:4, :4], e[:4, 4]


def target_at(t):
    return [c for s, c in TARGETS if t >= s - 1e-9][-1]


H_STEPS = 120               # orizzonte di previsione per la fase di salita (120 × 10 s = 20 min)


def tci_profile(p):
    """Velocità (mg/min) per ogni passo DT con un controllore sul sito effettore.

    Fasi (con isteresi):
    - salita: velocità massima tale che la Ce prevista non superi l'obiettivo in nessun
      istante dell'orizzonte, assumendo infusione per DT e poi sospensione; il vincolo è
      attivo al picco (logica di Shafer e Gregg);
    - mantenimento (da quando Ce >= 99% dell'obiettivo): Cp a fine passo = obiettivo
      (all'equilibrio Cp = Ce);
    - riduzione dell'obiettivo: infusione sospesa finché Ce <= nuovo obiettivo, poi mantenimento.
    """
    phi, gam = transition(p, DT)
    # righe della Ce (4a riga) delle matrici di transizione a k·DT, k = 0..H-1
    rows, m = [], np.eye(4)
    for _ in range(H_STEPS):
        rows.append(m[3].copy())
        m = phi @ m
    R = np.array(rows)              # Ce(t + DT + k·DT) = R[k] @ x(t + DT)
    g = R @ gam                     # risposta della Ce a 1 mg/min per DT
    pos = g > 1e-12
    n = int(round(T_END / DT))
    rates = np.zeros(n)
    x = np.zeros(4)
    mode, last_tgt = "rise", None
    for i in range(n):
        tgt = target_at(i * DT)
        if last_tgt is not None and tgt != last_tgt:
            mode = "rise" if tgt > last_tgt else "pause"
        last_tgt = tgt
        if mode == "rise" and x[3] >= 0.99 * tgt:
            mode = "hold"
        if mode == "pause" and x[3] <= tgt:
            mode = "hold"
        if mode == "rise":
            c0 = R @ (phi @ x)
            r = np.min((tgt - c0[pos]) / g[pos])
        elif mode == "pause":
            r = 0.0
        else:
            r = (tgt * p["V1"] - (phi @ x)[0]) / gam[0]
        rates[i] = min(max(r, 0.0), RMAX)
        x = phi @ x + gam * rates[i]
    return rates


def run_profile(p, rates):
    """Ce e Cp nel tempo per un profilo di velocità a passi DT (fine di ogni passo)."""
    phi, gam = transition(p, DT)
    x = np.zeros(4)
    ce, cp = np.zeros(len(rates)), np.zeros(len(rates))
    for i, r in enumerate(rates):
        x = phi @ x + gam * r
        ce[i], cp[i] = x[3], x[0] / p["V1"]
    return cp, ce


def params(model, formula, age, wt, ht, sex, opi, centers=None):
    fn = m.LBW_FORMULAS[formula]
    if model == "SCHNIDER":
        c = 59.0 if centers is None else centers[formula]
        return m.schnider(age, wt, ht, sex, lbw=fn, lbm_center=c)
    return m.eleveld(age, wt, ht, sex, opiates=opi, ffm=fn)


def tci_outcomes(age, wt, ht, sex, opi):
    truth = params("ELEVELD", "Al-Sallami", age, wt, ht, sex, opi)
    t = (np.arange(int(round(T_END / DT))) + 1) * DT
    i5, i50, i60, i120 = (np.searchsorted(t, v - 1e-9) for v in (5, 50, 60, 120))
    rows = []
    for model in ("SCHNIDER", "ELEVELD"):
        for formula in m.LBW_FORMULAS:
            p = params(model, formula, age, wt, ht, sex, opi)
            assert min(p.values()) > 0, (model, formula, age, wt, ht, sex)
            rates = tci_profile(p)
            cum = np.cumsum(rates) * DT
            _, ce_true = run_profile(truth, rates)
            rows.append(dict(
                MODEL=model, FORMULA=SLUG[formula],
                DOSE_5MIN_mg=cum[i5], DOSE_120MIN_mg=cum[i120],
                MAINT_50_60_mg_kg_h=rates[i50:i60 + 1].mean() * 60 / wt,
                MAINT_110_120_mg_kg_h=rates[-6:].mean() * 60 / wt,
                CE_TRUE_60=ce_true[i60], CE_TRUE_120=ce_true[i120], CE_TRUE_MAX=ce_true.max(),
                BIS_TRUE_60=float(bis(ce_true[i60], age)), BIS_TRUE_120=float(bis(ce_true[i120], age)),
                BIS_TRUE_MIN=float(bis(ce_true.max(), age))))
    return rows


def main(data_dir, out_dir):
    data_dir, out_dir = Path(data_dir), Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    subj = pd.read_csv(data_dir / "soggetti.csv")
    cp = pd.read_csv(data_dir / "concentrazioni.csv")
    dos = pd.read_csv(data_dir / "dosi.csv")

    # ------------------------------------------------ 1. Schnider ricentrato
    sch = subj[subj.STUDIO == "SCH"]
    centers = {f: 59.0 + float((sch[f"LBW_{SLUG[f]}_kg"] - sch["LBW_JAMES_kg"]).mean())
               for f in m.LBW_FORMULAS}
    pd.DataFrame({"FORMULA": [SLUG[f] for f in centers], "CENTRO_LBM_kg": list(centers.values())}) \
        .to_csv(out_dir / "schnider_centri.csv", index=False)
    info = subj.set_index("ID_SOGGETTO")
    infusions = {k: list(zip(g.INIZIO_min, g.DURATA_min, g.VELOCITA_mg_min))
                 for k, g in dos.groupby(["ID_SOGGETTO", "OCCASIONE"])}
    cols = {f"CP_SCHNIDERRC_{SLUG[f]}": pd.Series(index=cp.index, dtype=float) for f in m.LBW_FORMULAS}
    for (sid, occ), g in cp.groupby(["ID_SOGGETTO", "OCCASIONE"]):
        s = info.loc[sid]
        for f in m.LBW_FORMULAS:
            p = params("SCHNIDER", f, s.ETA_anni, s.PESO_kg, s.ALTEZZA_cm, s.SESSO, 0, centers)
            c_p, _ = m.simulate(p, infusions[(sid, occ)], g.TEMPO_min.tolist())
            cols[f"CP_SCHNIDERRC_{SLUG[f]}"][g.index] = c_p
    rc = pd.concat([cp[["ID_SOGGETTO", "OCCASIONE", "TEMPO_min"]], pd.DataFrame(cols).round(4)], axis=1)
    rc.to_csv(out_dir / "schnider_ricentrato.csv", index=False)
    print("Centri LBM Schnider:", {k: round(v, 2) for k, v in centers.items()})

    # ------------------------------------------------ 2a. TCI nei soggetti reali
    rows = []
    for s in subj.itertuples():
        for r in tci_outcomes(s.ETA_anni, s.PESO_kg, s.ALTEZZA_cm, s.SESSO, s.COVARIATA_ELEVELD):
            rows.append(dict(ID_SOGGETTO=s.ID_SOGGETTO, **r))
    pd.DataFrame(rows).round(4).to_csv(out_dir / "tci_soggetti.csv", index=False)

    # ------------------------------------------------ 2b. TCI nella popolazione virtuale
    rows = []
    for sex, ht in (("M", 175.0), ("F", 162.0)):
        for b in np.arange(20, 60.01, 2.5):
            wt = b * (ht / 100) ** 2
            for r in tci_outcomes(40.0, wt, ht, sex, 1):
                rows.append(dict(SESSO=sex, ALTEZZA_cm=ht, BMI=b, PESO_kg=round(wt, 1), **r))
    pd.DataFrame(rows).round(4).to_csv(out_dir / "tci_virtuale.csv", index=False)
    print("Simulazioni salvate in", out_dir)


if __name__ == "__main__":
    main(*sys.argv[1:3])
