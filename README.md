# Algorithmic Anglocentrism in Bibliographic Entity Resolution — Benchmark & Replication Suite

Replication datasets, Monte Carlo simulation scripts, asymptotic scaling benchmarks, and downstream citation-network evaluation for **Algorithmic Anglocentrism in Bibliographic Entity Resolution: Deterministic Multilingual Deduplication and Citation Graph Preservation in Open-Access Databases**.

> **Reference Implementation & Archival DOIs:** The deterministic entity-resolution and non-destructive citation-merging engine evaluated across these scripts (`merge_bibliolatam` / `deduplicate_internal`) is currently implemented and used in production in the [**`BRAN-Org/bibliolatam`**](https://github.com/BRAN-Org/bibliolatam) R package ([`R/merge_bibliolatam.R`](https://github.com/BRAN-Org/bibliolatam/blob/development/R/merge_bibliolatam.R), Zenodo DOI: [`10.5281/zenodo.23623700`](https://doi.org/10.5281/zenodo.23623700)). This benchmark dataset and replication suite is archived on Zenodo under DOI [`10.5281/zenodo.24767609`](https://doi.org/10.5281/zenodo.24767609).

## Repository Structure

- `data/` — Empirical open-access corpora (4,882 unique deduplicated peer-reviewed journal articles harvested from Crossref/SciELO national collections, Oasisbr OAI-PMH, DataGramaZero, and Iberian/Latin American university presses, plus 500 real edge-case pairs and an Oasisbr bilingual title sample).
- `scripts/` — Reproducible R scripts for corpus harvesting (`01`, `02`), general 5-engine Monte Carlo simulation (`03`), multilingual/cross-lingual cohorts (`04`), asymptotic scaling (`05`), and downstream network distortion (`06`).
- `results/` — Verified CSV and JSON outputs produced by `run_all.sh`.
- `docs/METHODOLOGY_AND_DATA_DICTIONARY.md` — Variable schemas, cohort definitions, and failure-mode taxonomy.
- `Dockerfile` & `run_all.sh` — Containerized single-command execution environment.

## Evaluated R Engines

1. `bibliolatam::merge_bibliolatam` (`similarity_threshold = 0.90`, deterministic cascade + `CR`/`DE` set union)
2. `ASySD::dedup_citations` (`0.4.7`, Hair et al., 2023)
3. `synthesisr::deduplicate` (`0.4.1`, exact DOI pass + `string_osa` fuzzy title pass, Westgate, 2019)
4. `bibliometrix::mergeDbSources` (`5.5.0`, Aria & Cuccurullo, 2017)
5. `bibliometrix::duplicatedMatching` (`5.5.0`, `Field = "TI", tol = 0.95`)

## Summary of Empirical Results

### 1. General Monte Carlo Benchmark (10 iterations × 1,000 real journal articles)

| Engine | Recall (%) | FPR (%) | Precision (%) | F1 (%) | `CR` Graph Fused | Mean Runtime (s) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `bibliolatam::merge_bibliolatam` | **99.80 ± 0.63** | **0.20 ± 0.63** | **99.80 ± 0.62** | **99.80 ± 0.42** | **100%** | **0.466** |
| `ASySD::dedup_citations` | 93.00 ± 3.43 | 63.20 ± 7.67 | 59.65 ± 2.87 | 72.63 ± 2.50 | 0% | 1.415 |
| `synthesisr::deduplicate` | 88.00 ± 3.77 | 100.00 ± 0.00 | 46.79 ± 1.07 | 61.09 ± 1.82 | 0% | 3.468 |
| `bibliometrix::mergeDbSources` | 14.80 ± 5.09 | 70.20 ± 7.27 | 17.24 ± 5.07 | 15.89 ± 5.05 | 0% (`NA`) | 0.130 |
| `bibliometrix::duplicatedMatching` | 14.20 ± 5.45 | 70.20 ± 7.27 | 16.60 ± 5.51 | 15.27 ± 5.44 | 100%* | 2.083 |

*\*`duplicatedMatching` retains the surviving row's `CR` column without coalescing complementary references across sources.*

### 2. Intra-Language Recall / FPR Without Secondary DOI (50 Monte Carlo runs, `n = 1,783`)

| Linguistic Cohort | `bibliolatam` (Rec / FPR) | `ASySD` (Rec / FPR) | `synthesisr` (Rec / FPR) | `mergeDbSources` (Rec / FPR) |
| :--- | :---: | :---: | :---: | :---: |
| `EN_CONTROL` (`n = 356`) | **99.25% / 0.25%** | 78.50% / 49.75% | 98.00% / 100.00% | 53.25% / 75.00% |
| `PT_BR` (`n = 306`) | **99.25% / 0.50%** | 39.25% / 50.00% | 76.50% / 100.00% | 8.50% / 75.00% |
| `PT_PT` (`n = 345`) | **99.50% / 0.25%** | 43.75% / 50.00% | 82.25% / 100.00% | 4.00% / 75.00% |
| `ES_MX` (`n = 422`) | **99.00% / 0.50%** | 43.25% / 50.00% | 97.25% / 100.00% | 13.50% / 75.00% |
| `ES_OTHER` (`n = 354`) | **99.50% / 1.00%** | 41.75% / 49.75% | 94.25% / 98.25% | 16.00% / 75.00% |

### 3. Cross-Lingual & Structural Failure Modes (80 Monte Carlo runs, Recall / FPR)

| Scenario | `bibliolatam` | `ASySD` | `synthesisr` | `mergeDbSources` |
| :--- | :---: | :---: | :---: | :---: |
| `C1` Lusophone `PT-PT <-> PT-BR` orthography | **100.0% / 2.5%** | 78.2% / 2.0% | 89.4% / 100.0% | 1.2% / 100.0% |
| `C2` Hispanic compound surnames + `SAN/SANTA` traps | **92.0% / 0.0%** | 11.7% / 20.0% | 96.0% / 100.0% | 21.4% / 96.0% |
| `C3` OAI-PMH concatenated bilingual titles (`/` & `=`) | **99.7% / 1.0%** | 46.7% / 3.5% | 3.3% / 0.0% | 0.0% / 5.0% |
| `C4` `PT <-> ES` cognate collisions + sibling surnames | **— / 0.0%** | — / 28.0% | — / 0.0% | — / 0.0% |
| `C5` Spanish multi-part series with subtitles | **— / 1.5%** | — / 100.0% | — / 100.0% | — / 0.0% |
| `C6a` Translated `PT/ES <-> EN` with shared DOI | **100.0% / —** | 0.0% / — | 100.0% / — | 100.0% / — |
| `C6b` Translated `PT/ES <-> EN` without DOI (`SO+VL+BP+AU`) | **97.7% / 0.0%** | 20.0% / 80.0% | 0.0% / 0.0% | 0.0% / 0.0% |
| `C7` DOI separator variants vs. digit-boundary shifts | **100.0% / 0.0%** | 0.0% / 55.0% | 98.7% / 100.0% | 100.0% / 98.0% |

### 4. Downstream Scientometric Network Case Study (`N = 2,400` raw records; `1,800` unique works)

| Pipeline | Final Docs | Retained Unique Works | Theses Merged into Journals | Co-Authorship Edges | Coupling Edges | Co-Citation Edges |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| Ground-Truth Oracle | 1,800 | 1,800 (100.0%) | 0 | 4,168 | 1,168,708 | 66 |
| Unmerged Raw Stack | 2,400 | 1,800 | 0 | 4,168 | 1,367,160 | 66 |
| `bibliometrix::mergeDbSources` | 2,065 | 1,650 (91.7%) | 150 | 4,155 | 0 | 0 |
| `synthesisr::deduplicate` | 1,716 | 1,637 (90.9%) | 0 | 4,168 | 0 | 0 |
| `ASySD::dedup_citations` | 1,891 | 1,759 (97.7%) | 19 | 4,168 | 0 | 0 |
| `bibliolatam::merge_bibliolatam` | **1,808** | **1,799 (99.9%)** | **0** | **4,168** | **963,062** | **66** |

## Reproducing All Benchmarks

### Option A: Docker (one command)

```bash
docker build -t multilingual-dedup-bench .
docker run --rm -v "$PWD/results:/workspace/results" multilingual-dedup-bench
```

### Option B: Local R (>= 4.3)

```bash
Rscript -e 'install.packages(c("remotes", "jsonlite", "stringdist", "bibliometrix", "synthesisr", "igraph", "Matrix")); remotes::install_github("camaradesuk/ASySD"); remotes::install_github("BRAN-Org/bibliolatam", ref = "development")'
bash run_all.sh
```

## License

Datasets and simulation outputs (`data/`, `results/`, `docs/`) are released under **CC BY 4.0**. Benchmark scripts (`scripts/`, `run_all.sh`, `Dockerfile`) are released under **GPL (>= 3)**. See `LICENSE` and `CITATION.cff`.
