# Data

## `raw/` — Open TCI source files (not included)

Download the propofol arterial datasets from [opentci.org](https://opentci.org) and extract them so that these files exist. The paths are relative to `data/raw/`:

| Code | Path | Original publication |
|---|---|---|
| BAI | `bailey-1996/bailey_cardiac_propofol_learning_set/data.csv` | Bailey JM et al. Anesthesiology 1996;84:1288-97 |
| COR | `cortinez-2010/cortinez_sepulveda/cortinez_sepulveda.csv` | Cortínez LI et al. Br J Anaesth 2010;105:448-56 |
| DDR | `doufas-deramp/doufas_deramp/data.csv` | Doufas AG et al. Anesth Analg 2009;109:778-86 |
| DFR | `doufas-fixed-reduction/doufas_fixed_reduction/data.csv` | Doufas AG et al. Anesth Analg 2009;109:778-86 |
| DIS | `doufas-induction-speed/doufas_2004/data.csv` | Doufas AG et al. Anesthesiology 2004;101:1112-21 |
| DRH | `doufas-redhead/doufas_redhead/data.csv` | Doufas AG et al. Anesth Analg 2013;116:319-26 |
| DYC | `dyck-1992/dyck/data.csv` | Dyck JB et al. Semin Anesth 1992;11:2-4 |
| GEP | `gepts-1987/gepts_1987/data.csv` | Gepts E et al. Anesth Analg 1987;66:1256-63 |
| SCH | `schnider-1998/schnider/data.csv` | Schnider TW et al. Anesthesiology 1998;88:1170-82 |
| SER | `servin-1993/servin_obese_patients/data.csv` | Servin F et al. Anesthesiology 1993;78:657-65 |
| STR | `struys-2007/struys_bolus_validation/data.csv` | Struys MMRF et al. Anesthesiology 2007;107:386-96 |

`run_all.sh` checks each file against `SHA256SUMS_raw.txt` before using it. A different version of a source file stops the pipeline instead of silently changing the results.

To use a different location: `./run_all.sh /path/to/opentci_folder`.

## `derived/` — analysis dataset (generated)

Built by `python/unisci_dataset.py` and checked against `SHA256SUMS_derived.txt`. Column names are in Italian.

| File | One row per | Key columns |
|---|---|---|
| `studi.csv` | study | `STUDIO` (code), population, reference, co-administered drugs |
| `soggetti.csv` | subject | `ID_SOGGETTO` (e.g. `SCH-07`, links all files), `ETA_anni` (age), `PESO_kg` (weight), `ALTEZZA_cm` (height), `SESSO` (M/F), `BMI_kg_m2`, `OPPIOIDE` (co-administered opioid 0/1), `COVARIATA_ELEVELD` (Eleveld co-medication covariate), `LBW_<EQUATION>_kg` (lean body mass by each of the five equations) |
| `dosi.csv` | propofol infusion | `OCCASIONE` (session), `INIZIO_min` (start), `DOSE_mg`, `VELOCITA_mg_min` (rate), `DURATA_min` (duration). Boluses are short constant-rate infusions |
| `concentrazioni.csv` | arterial sample | `TEMPO_min` (time from the start of the session), `CP_OSS_ug_mL` (measured Cp), `CP_CORRETTA` (1 = corrected value), `CP_<MODEL>_<EQUATION>` / `CE_<MODEL>_<EQUATION>` (predicted Cp/Ce, µg/mL) |

Units: minutes, mg, mg/min, µg/mL. Only Schnider 1998 has two sessions per subject, and time restarts at 0 in each session.
One transcription error in the source files is corrected: GEP-13 at 120 min, recorded as 266 µg/mL and corrected to 2.66 (adjacent samples 2.37 and 2.92). Sensitivity analysis SA3 excludes this value.
