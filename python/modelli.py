"""Formule di massa magra, modelli PK-PD di propofol (Schnider, Eleveld) e simulatore.

Unità: peso kg, altezza cm, età anni, volumi L, clearance L/min, dosi mg, tempo min,
concentrazioni mg/L = µg/mL.
"""
import numpy as np
from scipy.linalg import expm

# ---------------------------------------------------------------- massa magra (kg)
# sex: "M" o "F"


def lbm_james(wt, ht, age, sex):
    """James 1976 (usata da Schnider). Decresce con il peso a BMI alti."""
    return 1.1 * wt - 128 * (wt / ht) ** 2 if sex == "M" else 1.07 * wt - 148 * (wt / ht) ** 2


def ffm_janmahasatian(wt, ht, age, sex):
    """Janmahasatian 2005."""
    bmi = wt / (ht / 100) ** 2
    return 9270 * wt / (6680 + 216 * bmi) if sex == "M" else 9270 * wt / (8780 + 244 * bmi)


def ffm_al_sallami(wt, ht, age, sex):
    """Al-Sallami 2015: Janmahasatian con maturazione in età pediatrica (usata da Eleveld)."""
    if sex == "M":
        f = 0.88 + (1 - 0.88) / (1 + (age / 13.4) ** -12.7)
    else:
        f = 1.11 + (1 - 1.11) / (1 + (age / 7.1) ** -1.1)
    return f * ffm_janmahasatian(wt, ht, age, sex)


def lbw_boer(wt, ht, age, sex):
    """Boer 1984."""
    return 0.407 * wt + 0.267 * ht - 19.2 if sex == "M" else 0.252 * wt + 0.473 * ht - 48.3


def lbw_hume(wt, ht, age, sex):
    """Hume 1966."""
    return 0.32810 * wt + 0.33929 * ht - 29.5336 if sex == "M" else 0.29569 * wt + 0.41813 * ht - 43.2933


LBW_FORMULAS = {
    "James": lbm_james,
    "Janmahasatian": ffm_janmahasatian,
    "Al-Sallami": ffm_al_sallami,
    "Boer": lbw_boer,
    "Hume": lbw_hume,
}

# ---------------------------------------------------------------- modelli
# Ogni modello restituisce un dict con V1, V2, V3, CL, Q2, Q3, ke0.


def schnider(age, wt, ht, sex, lbw=lbm_james, lbm_center=59.0):
    """Schnider 1998 (Anesthesiology 88:1170). La LBM entra solo in CL.

    lbm_center è il valore di LBM attorno a cui è centrata la covariata (59 kg con James).
    """
    lbm = lbw(wt, ht, age, sex)
    return dict(
        V1=4.27,
        V2=18.9 - 0.391 * (age - 53),
        V3=238.0,
        CL=1.89 + 0.0456 * (wt - 77) - 0.0681 * (lbm - lbm_center) + 0.0264 * (ht - 177),
        Q2=1.29 - 0.024 * (age - 53),
        Q3=0.836,
        ke0=0.456,
    )


# Eleveld 2018 (Br J Anaesth 120:942), Tabella 2; valori a piena precisione come in
# eleveld_simulation.py
_E = {1: 6.2830780766822, 2: 25.5013145036879, 3: 272.8166615043603, 4: 1.7895836588902,
      5: 1.7500983738779, 6: 1.1085424008536, 8: 42.2760190602615, 9: 9.0548452392807,
      10: -0.015633, 11: -0.00285709, 12: 33.5531248778544, 13: -0.0138166,
      14: 68.2767978846832, 15: 2.1002218877899, 16: 1.3042680471360}
_REF = dict(age=35, wt=70, ht=170, sex="M")
WEEKS_PER_YEAR = 52  # come in eleveld_simulation.py


def _sigmoid(x, e50, lam):
    return x ** lam / (x ** lam + e50 ** lam)


def eleveld(age, wt, ht, sex, opiates, ffm=ffm_al_sallami):
    """Eleveld 2018, campioni arteriosi. La FFM entra solo in V3.

    opiates: 1 se sono presenti farmaci anestetici associati (oppioidi o locoregionale).
    ffm: formula di massa magra; il riferimento è calcolato con la stessa formula.
    """
    def f_central(w):
        return _sigmoid(w, _E[12], 1)

    def f_q3mat(a):
        return _sigmoid(a * WEEKS_PER_YEAR + 40, _E[14], 1)

    def f_clmat(a):
        return _sigmoid(a * WEEKS_PER_YEAR + 40, _E[8], _E[9])

    def f_opiates(x):
        return np.exp(x * age) if opiates else 1.0

    r = _REF
    ffm_ref = ffm(r["wt"], r["ht"], r["age"], r["sex"])
    v2 = _E[2] * wt / r["wt"] * np.exp(_E[10] * (age - r["age"]))
    v3 = _E[3] * ffm(wt, ht, age, sex) / ffm_ref * f_opiates(_E[13])
    cl = (_E[4] if sex == "M" else _E[15]) * (wt / r["wt"]) ** 0.75 \
        * f_clmat(age) / f_clmat(r["age"]) * f_opiates(_E[11])
    return dict(
        V1=_E[1] * f_central(wt) / f_central(r["wt"]),
        V2=v2,
        V3=v3,
        CL=cl,
        Q2=_E[5] * (v2 / _E[2]) ** 0.75 * (1 + _E[16] * (1 - f_q3mat(age))),
        Q3=_E[6] * (v3 / _E[3]) ** 0.75 * f_q3mat(age) / f_q3mat(r["age"]),
        ke0=0.146 * (wt / 70) ** -0.25,
    )


# ---------------------------------------------------------------- simulatore


def _system(p):
    """Matrice del sistema per lo stato [A1, A2, A3 (mg), Ce (mg/L)] e vettore d'ingresso."""
    k10, k12, k21 = p["CL"] / p["V1"], p["Q2"] / p["V1"], p["Q2"] / p["V2"]
    k13, k31, ke0 = p["Q3"] / p["V1"], p["Q3"] / p["V3"], p["ke0"]
    a = np.array([
        [-(k10 + k12 + k13), k21, k31, 0],
        [k12, -k21, 0, 0],
        [k13, 0, -k31, 0],
        [ke0 / p["V1"], 0, 0, -ke0],
    ])
    return a, np.array([1.0, 0, 0, 0])


def simulate(p, infusions, times):
    """Cp e Ce ai tempi richiesti.

    infusions: lista di (inizio_min, durata_min, velocità_mg_min); si sommano se sovrapposte.
    Restituisce (cp, ce) come array allineati a times. Soluzione esatta (sistema lineare,
    velocità costante a tratti) con esponenziale di matrice.
    """
    a, b = _system(p)
    aug = np.zeros((5, 5))
    aug[:4, :4], aug[:4, 4] = a, b
    edges = sorted({0.0, *times, *(s for s, _, _ in infusions), *(s + d for s, d, _ in infusions)})
    want = {}
    for i, t in enumerate(times):  # più prelievi possono avere lo stesso tempo
        want.setdefault(t, []).append(i)
    cp, ce = np.full(len(times), np.nan), np.full(len(times), np.nan)
    x, t0, cache = np.zeros(4), edges[0], {}
    for t1 in edges:
        dt = t1 - t0
        if dt > 0:
            rate = sum(r for s, d, r in infusions if s <= t0 < s + d)
            key = round(dt, 9)
            if key not in cache:
                cache[key] = expm(aug * dt)
            m = cache[key]
            x = m[:4, :4] @ x + m[:4, 4] * rate
            t0 = t1
        for i in want.get(t1, ()):
            cp[i], ce[i] = x[0] / p["V1"], x[3]
    assert not np.isnan(cp).any()
    return cp, ce
