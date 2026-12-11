"""Costruisce il dataset finale di propofol arterioso a partire dai file di opentci.org.

Uso: ~/.venv/bin/python -I unisci_dataset.py <cartella_opentci_propofol_arteriosi> <cartella_output>

Scrive nella cartella di output:
  propofol_arterioso.xlsx   LEGGIMI + Studi + Soggetti + Dosi + Concentrazioni + Eventi_NONMEM
  studi.csv, soggetti.csv, dosi.csv, concentrazioni.csv, eventi_nonmem.csv

Per ogni soggetto calcola la massa magra con 5 formule e, per ogni prelievo, la Cp e la Ce
previste da Schnider ed Eleveld con ciascuna formula, date le dosi realmente somministrate.
"""
import csv
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
import modelli as m  # noqa: E402

# nome della formula -> suffisso delle colonne
SLUG = {"James": "JAMES", "Janmahasatian": "JANMAHASATIAN", "Al-Sallami": "AL_SALLAMI",
        "Boer": "BOER", "Hume": "HUME"}

# Farmaci associati: Eleveld DJ et al. Br J Anaesth 2018;120:942-59, Tabella 1 ("Additional drugs").
# Nel modello Eleveld la covariata "opiates" vale 1 quando sono presenti farmaci anestetici
# associati, oppioidi o anestesia locoregionale (Discussione: "e.g. opioids or local anaesthetics").
# codice, cartella, file dati, popolazione, riferimento, farmaci associati, OPPIOIDE, COVARIATA_ELEVELD
STUDIES = [
    ("BAI", "bailey-1996", "bailey_cardiac_propofol_learning_set/data.csv",
     "Pazienti adulti in cardiochirurgia (CABG), learning set",
     "Bailey JM, Mora CT, Shafer SL. Anesthesiology 1996;84:1288-97. PMID 8669668",
     "Alfentanil", 1, 1),
    ("COR", "cortinez-2010", "cortinez_sepulveda/cortinez_sepulveda.csv",
     "Pazienti obesi ASA I-II",
     "Cortinez LI et al. Br J Anaesth 2010;105:448-56. PMID 20710020",
     "Remifentanil", 1, 1),
    ("DDR", "doufas-deramp", "doufas_deramp/data.csv",
     "Volontari adulti, sedazione (studio DeRamp)",
     "Doufas AG et al. Anesth Analg 2009;109:778-86",
     "Nessuno", 0, 0),
    ("DFR", "doufas-fixed-reduction", "doufas_fixed_reduction/data.csv",
     "Volontari adulti, sedazione (studio Fixed Reduction)",
     "Doufas AG et al. Anesth Analg 2009;109:778-86 (stesso lavoro di DeRamp)",
     "Nessuno", 0, 0),
    ("DIS", "doufas-induction-speed", "doufas_2004/data.csv",
     "Volontari adulti, 5 induzioni a velocità diverse nella stessa sessione",
     "Doufas AG et al. Anesthesiology 2004;101:1112-21. PMID 15505446",
     "Nessuno", 0, 0),
    ("DRH", "doufas-redhead", "doufas_redhead/data.csv",
     "Volontari adulti con capelli rossi e scuri",
     "Doufas AG et al. Anesth Analg 2013;116:319-26. PMID 23302977",
     "Nessuno", 0, 0),
    ("DYC", "dyck-1992", "dyck/data.csv",
     "Volontari adulti maschi (Palo Alto VA)",
     "Dyck JB, Varvel J, Hung O, Shafer SL. Seminars in Anesthesia 1992;11:2-4",
     "Nessuno", 0, 0),
    ("GEP", "gepts-1987", "gepts_1987/data.csv",
     "Pazienti chirurgici adulti in anestesia locoregionale, infusioni a velocità costante (dati del modello Marsh)",
     "Gepts E, Camu F, Cockshott ID, Douglas EJ. Anesth Analg 1987;66:1256-63. PMID 3500657",
     "Anestesia locoregionale", 0, 1),
    ("SCH", "schnider-1998", "schnider/data.csv",
     "Volontari adulti, ognuno studiato in 2 occasioni",
     "Schnider TW et al. Anesthesiology 1998;88:1170-82. PMID 9605675",
     "Nessuno", 0, 0),
    ("SER", "servin-1993", "servin_obese_patients/data.csv",
     "Pazienti con obesità patologica",
     "Servin F et al. Anesthesiology 1993;78:657-65. PMID 8466066",
     "N2O e fentanyl", 1, 1),
    ("STR", "struys-2007", "struys_bolus_validation/data.csv",
     "Volontarie, bolo rapido, prelievi nei primi 5 minuti",
     "Struys MM et al. Anesthesiology 2007;107:386-96. PMID 17721240",
     "Nessuno", 0, 0),
]

# (ID_SOGGETTO, tempo min): (valore originale, valore corretto)
# GEP-13 (Gepts paziente 214): 266 tra 2.37 e 2.92, separatore decimale perso
CORREZIONI = {("GEP-13", 120): (266, 2.66)}

LEGGIMI = [
    ("Dataset di propofol con concentrazioni arteriose", ""),
    ("", ""),
    ("Origine", "opentci.org/data/propofol: 11 studi con prelievi arteriosi e covariate reali"),
    ("Esclusi", "Coetzee 1995 (file mancante sul sito); Coetzee linearity e Bailey test set "
                "(covariate inventate: 45 anni, 70 kg, 175 cm, maschio); studi con prelievi venosi"),
    ("", ""),
    ("STRUTTURA", ""),
    ("Studi", "Una riga per studio: popolazione, riferimento, farmaci associati"),
    ("Soggetti", "Una riga per soggetto: covariate e riepilogo. ID_SOGGETTO è la chiave che collega tutti i fogli"),
    ("Dosi", "Una riga per infusione di propofol"),
    ("Concentrazioni", "Una riga per prelievo arterioso"),
    ("Eventi_NONMEM", "Dosi e prelievi nello stesso foglio, ordinati nel tempo: pronto per simulare i modelli"),
    ("", ""),
    ("MISURE RIPETUTE", ""),
    ("Livelli", "Studio > Soggetto > Occasione > Prelievi"),
    ("OCCASIONE", "Sessione di studio nello stesso soggetto. Solo Schnider 1998 ne ha 2 (giorni diversi); "
                  "tutti gli altri 1. Il tempo riparte da 0 a ogni occasione e il propofol "
                  "della prima non influenza la seconda"),
    ("Analisi", "Le Cp dello stesso soggetto non sono indipendenti: calcolare le metriche prima per "
                "soggetto e poi tra soggetti, oppure usare modelli misti con effetto casuale per soggetto"),
    ("", ""),
    ("UNITÀ", ""),
    ("Tempo", "minuti dall'inizio dell'occasione"),
    ("Dose", "mg di propofol"),
    ("Velocità", "mg/min. Tutte le dosi sono infusioni a velocità costante (anche i boli hanno una durata)"),
    ("Concentrazione", "µg/mL, plasma arterioso"),
    ("", ""),
    ("COLONNE", ""),
    ("ID_SOGGETTO", "Codice studio + numero (es. SCH-07)"),
    ("ID_ORIGINALE", "Identificativo nel file originale di opentci"),
    ("SESSO", "M o F"),
    ("BMI_kg_m2", "Calcolato: peso / altezza²"),
    ("FARMACI_ASSOCIATI", "Farmaci anestetici dati insieme al propofol, da Eleveld 2018 Tabella 1"),
    ("OPPIOIDE", "1 = oppioide co-somministrato, 0 = no"),
    ("COVARIATA_ELEVELD", "Valore da usare nel modello Eleveld: 1 = farmaci anestetici associati "
                          "(oppioidi o anestesia locoregionale), 0 = nessuno. Differisce da OPPIOIDE solo "
                          "per Gepts 1987 (locoregionale senza oppioidi)"),
    ("LBW_<FORMULA>_kg (Soggetti)", "Massa magra con 5 formule: James 1976, Janmahasatian 2005, "
                                    "Al-Sallami 2015, Boer 1984, Hume 1966"),
    ("CP_OSS_ug_mL (Concentrazioni)", "Cp arteriosa misurata"),
    ("CP_CORRETTA", "1 = valore corretto rispetto al file originale. Unico caso: GEP-13 a 120 min, "
                    "266 µg/mL nel file opentci (prelievi adiacenti 2.37 e 2.92), corretto a 2.66"),
    ("CP_<MODELLO>_<FORMULA>", "Cp prevista (µg/mL) dal modello con la massa magra calcolata con quella formula, "
                               "date le dosi realmente somministrate. Nessun parametro stimato sui dati"),
    ("CE_<MODELLO>_<FORMULA>", "Ce prevista (µg/mL), stessa logica. Non c'è un effetto misurato con cui confrontarla"),
    ("Formule originali", "Schnider usa James (LBM, solo in CL); Eleveld usa Al-Sallami (FFM, solo in V3)"),
    ("Schnider", "Schnider 1998: CL = 1.89 + 0.0456(peso-77) - 0.0681(LBM-59) + 0.0264(altezza-177); "
                 "la LBM della formula scelta sostituisce James, il resto è invariato. ke0 0.456/min"),
    ("Eleveld", "Eleveld 2018, campioni arteriosi: V3 proporzionale a FFM/FFM_riferimento, entrambe con la "
                "formula scelta (riferimento 35 a, 70 kg, 170 cm, M). Covariata farmaci = COVARIATA_ELEVELD. "
                "ke0 = 0.146·(peso/70)^-0.25/min. Implementazione identica a eleveld_simulation.py"),
    ("Simulazione", "Modello tricompartimentale + compartimento effetto, soluzione esatta a velocità "
                    "costante a tratti; a ogni occasione si riparte da zero"),
    ("EVID (Eventi_NONMEM)", "0 = prelievo, 1 = dose, 4 = azzera i compartimenti e somministra (inizio nuova occasione)"),
]


def read_rows(path):
    with open(path, newline="", encoding="utf-8") as fh:
        reader = csv.reader(line.replace("\r", "") for line in fh)
        header = [h.strip().lstrip("@#").upper() for h in next(reader)]
        for row in reader:
            if row and row[0].strip():
                yield {h: row[i].strip() for i, h in enumerate(header) if h and i < len(row)}


def n(x):
    """Numero dal CSV: intero se non ha decimali (59.0 -> 59), altrimenti float."""
    v = float(x)
    return int(v) if v.is_integer() else v


def main(src, out):
    src, out = Path(src), Path(out)
    out.mkdir(parents=True, exist_ok=True)
    studies, subjects, doses, concs, events = [], [], [], [], []

    for code, folder, rel, pop, ref, drugs, opioid, eleveld in STUDIES:
        rows = list(read_rows(src / folder / rel))
        orig_ids = list(dict.fromkeys(r["ID"] for r in rows))
        width = max(2, len(str(len(orig_ids))))
        sid = {o: f"{code}-{n:0{width}d}" for n, o in enumerate(orig_ids, 1)}
        occ = {o: 0 for o in orig_ids}

        for r in rows:
            o = r["ID"]
            # Cortínez usa MDV (1 = dose) invece di EVID
            evid = int(r["EVID"]) if "EVID" in r else (1 if r["MDV"] == "1" else 0)
            if evid == 4 or occ[o] == 0:
                occ[o] += 1
            t, cp = n(r["TIME"]), n(r["CP"])
            amt, rate = n(r["AMT"]), n(r["RATE"])
            if evid == 0:
                assert cp > 0, (code, o, t)
                concs.append({"ID_SOGGETTO": sid[o], "OCCASIONE": occ[o], "TEMPO_min": t, "CP_ug_mL": cp})
            else:
                assert evid in (1, 4) and cp == 0 and amt > 0 and rate > 0, (code, o, t)
                doses.append({"ID_SOGGETTO": sid[o], "OCCASIONE": occ[o], "INIZIO_min": t,
                              "DOSE_mg": amt, "VELOCITA_mg_min": rate, "DURATA_min": round(amt / rate, 4)})
            events.append({"ID_SOGGETTO": sid[o], "OCCASIONE": occ[o], "TEMPO_min": t, "EVID": evid,
                           "DOSE_mg": amt if evid else None, "VELOCITA_mg_min": rate if evid else None,
                           "CP_ug_mL": cp if evid == 0 else None})

        first = {}
        for r in rows:
            first.setdefault(r["ID"], r)
        for o in orig_ids:
            r = first[o]
            wt, ht = n(r["WT"]), n(r["HT"])
            subjects.append({
                "ID_SOGGETTO": sid[o], "STUDIO": code, "ID_ORIGINALE": o,
                "ETA_anni": n(r["AGE"]), "PESO_kg": wt, "ALTEZZA_cm": ht,
                "SESSO": {"1": "M", "2": "F"}[r["M1F2"]], "BMI_kg_m2": round(wt / (ht / 100) ** 2, 1),
                "OPPIOIDE": opioid, "COVARIATA_ELEVELD": eleveld, "N_OCCASIONI": occ[o],
            })
        studies.append({"STUDIO": code, "NOME": folder, "POPOLAZIONE": pop, "RIFERIMENTO": ref,
                        "FARMACI_ASSOCIATI": drugs, "OPPIOIDE": opioid, "COVARIATA_ELEVELD": eleveld})

    subj = pd.DataFrame(subjects)
    dos, cp, ev = pd.DataFrame(doses), pd.DataFrame(concs), pd.DataFrame(events)

    # correzioni di errori di trascrizione nei file originali, prima di ogni riepilogo
    cp.insert(4, "CP_CORRETTA", 0)
    for (sid, t), (old, new) in CORREZIONI.items():
        row = (cp.ID_SOGGETTO == sid) & (cp.TEMPO_min == t)
        assert row.sum() == 1 and cp.loc[row, "CP_ug_mL"].item() == old, (sid, t)
        cp.loc[row, ["CP_ug_mL", "CP_CORRETTA"]] = [new, 1]
        ev_row = (ev.ID_SOGGETTO == sid) & (ev.TEMPO_min == t) & (ev.EVID == 0)
        assert ev_row.sum() == 1
        ev.loc[ev_row, "CP_ug_mL"] = new

    # riepiloghi per soggetto e per studio
    g = cp.groupby("ID_SOGGETTO")
    subj = subj.merge(dos.groupby("ID_SOGGETTO").size().rename("N_DOSI"), on="ID_SOGGETTO")
    subj = subj.merge(g.size().rename("N_CP"), on="ID_SOGGETTO")
    subj = subj.merge(g["TEMPO_min"].max().rename("ULTIMO_PRELIEVO_min"), on="ID_SOGGETTO")
    subj = subj.merge(g["CP_ug_mL"].max().rename("CP_MAX_ug_mL"), on="ID_SOGGETTO")
    subj["DOSE_TOTALE_mg"] = subj["ID_SOGGETTO"].map(dos.groupby("ID_SOGGETTO")["DOSE_mg"].sum().round(1))

    # massa magra di ogni soggetto con ogni formula
    for f, fn in m.LBW_FORMULAS.items():
        subj[f"LBW_{SLUG[f]}_kg"] = [round(fn(r.PESO_kg, r.ALTEZZA_cm, r.ETA_anni, r.SESSO), 2)
                                     for r in subj.itertuples()]

    # Cp e Ce previste da ogni modello con ogni formula
    cp = cp.rename(columns={"CP_ug_mL": "CP_OSS_ug_mL"})
    cp = cp.sort_values(["ID_SOGGETTO", "OCCASIONE", "TEMPO_min"], kind="stable").reset_index(drop=True)
    # nessun'altra Cp deve superare di 10 volte entrambi i prelievi adiacenti
    grp = cp.groupby(["ID_SOGGETTO", "OCCASIONE"]).CP_OSS_ug_mL
    vicini = pd.concat([grp.shift(1), grp.shift(-1)], axis=1).max(axis=1)
    assert not (cp.CP_OSS_ug_mL > 10 * vicini).any()
    info = subj.set_index("ID_SOGGETTO")
    infusions = {k: list(zip(g.INIZIO_min, g.DURATA_min, g.VELOCITA_mg_min))
                 for k, g in dos.groupby(["ID_SOGGETTO", "OCCASIONE"])}
    varianti = [(mod, f) for mod in ("SCHNIDER", "ELEVELD") for f in m.LBW_FORMULAS]
    pred = {f"{x}_{mod}_{SLUG[f]}": pd.Series(index=cp.index, dtype=float)
            for x in ("CP", "CE") for mod, f in varianti}
    for (sid, occ), g in cp.groupby(["ID_SOGGETTO", "OCCASIONE"]):
        s = info.loc[sid]
        args = (s.ETA_anni, s.PESO_kg, s.ALTEZZA_cm, s.SESSO)
        for mod, f in varianti:
            fn = m.LBW_FORMULAS[f]
            par = m.schnider(*args, lbw=fn) if mod == "SCHNIDER" else \
                m.eleveld(*args, opiates=s.COVARIATA_ELEVELD, ffm=fn)
            assert min(par.values()) > 0, (sid, mod, f, par)
            c_p, c_e = m.simulate(par, infusions[(sid, occ)], g.TEMPO_min.tolist())
            pred[f"CP_{mod}_{SLUG[f]}"][g.index] = c_p
            pred[f"CE_{mod}_{SLUG[f]}"][g.index] = c_e
    cp = pd.concat([cp, pd.DataFrame(pred).round(4)], axis=1)

    st = pd.DataFrame(studies)
    agg = subj.groupby("STUDIO").agg(N_SOGGETTI=("ID_SOGGETTO", "size"), N_CP=("N_CP", "sum"),
                                     ETA_mediana=("ETA_anni", "median"), PESO_mediano_kg=("PESO_kg", "median"),
                                     BMI_mediano=("BMI_kg_m2", "median"),
                                     N_FEMMINE=("SESSO", lambda s: (s == "F").sum()))
    st = st.merge(agg.round(1), left_on="STUDIO", right_index=True)
    st = st[["STUDIO", "NOME", "POPOLAZIONE", "N_SOGGETTI", "N_CP", "ETA_mediana", "PESO_mediano_kg",
             "BMI_mediano", "N_FEMMINE", "FARMACI_ASSOCIATI", "OPPIOIDE", "COVARIATA_ELEVELD",
             "RIFERIMENTO"]]

    # Eventi: a parità di tempo la dose precede il prelievo
    ev[["DOSE_mg", "VELOCITA_mg_min", "CP_ug_mL"]] = ev[["DOSE_mg", "VELOCITA_mg_min", "CP_ug_mL"]].astype(object)
    ev["_ord"] = ev["EVID"].eq(0)
    ev = ev.sort_values(["ID_SOGGETTO", "OCCASIONE", "TEMPO_min", "_ord"], kind="stable").drop(columns="_ord")
    dos.sort_values(["ID_SOGGETTO", "OCCASIONE", "INIZIO_min"], kind="stable", inplace=True)

    leggimi = pd.DataFrame(LEGGIMI, columns=["", "Descrizione"])

    sheets = {"LEGGIMI": leggimi, "Studi": st, "Soggetti": subj, "Dosi": dos,
              "Concentrazioni": cp, "Eventi_NONMEM": ev}
    for name, df in list(sheets.items())[1:]:
        df.to_csv(out / f"{name.lower()}.csv", index=False)
    with pd.ExcelWriter(out / "propofol_arterioso.xlsx", engine="openpyxl") as xw:
        for name, df in sheets.items():
            df.to_excel(xw, sheet_name=name, index=False)
            ws = xw.sheets[name]
            ws.freeze_panes = "A2"
            for col in ws.columns:
                width = max(len(str(c.value)) if c.value is not None else 0 for c in col[:200])
                ws.column_dimensions[col[0].column_letter].width = min(max(width + 2, 10), 90)
            if name != "LEGGIMI":
                ws.auto_filter.ref = ws.dimensions

    print(st[["STUDIO", "N_SOGGETTI", "N_CP", "FARMACI_ASSOCIATI", "OPPIOIDE", "COVARIATA_ELEVELD"]].to_string(index=False))
    print(f"Totale: {len(subj)} soggetti, {len(cp)} Cp, {len(dos)} dosi, {len(ev)} eventi")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
