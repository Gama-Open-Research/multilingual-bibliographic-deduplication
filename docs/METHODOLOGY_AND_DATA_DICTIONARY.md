# Methodology, Failure-Mode Taxonomy, and Data Dictionary

This document specifies the empirical datasets, variable schemas, mathematical definitions, and simulation protocols included in this replication repository.

---

## 1. Datasets (`data/`)

All records in `data/` are real peer-reviewed scholarly works harvested from open-access indexing infrastructures (Crossref/SciELO national collections, Oasisbr OAI-PMH, DataGramaZero, and Iberian/Latin American university presses). No synthetic titles or placeholder strings are used in the primary corpora.

### 1.1 `data/real_academic_journals_corpus.csv`
- **Scope**: 3,099 unique deduplicated peer-reviewed journal articles (`DT == "ARTICLE"`), with 664 records (21.4%) lacking a registered DOI at the source.
- **Columns**:
  - `TI`: Original article title (UTF-8).
  - `AU`: Semicolon-separated author list.
  - `SO`: Source / journal title.
  - `PY`: Publication year (integer).
  - `DI`: Digital Object Identifier (`NA` when absent in upstream metadata).
  - `DT`: Document type (`ARTICLE`).
  - `CR`: Semicolon-separated cited references.
  - `DE`: Author keywords.
  - `AB`: Abstract text.
  - `DB`: Provenance database tag (`scielo`, `dgz`, `oasisbr`).

### 1.2 `data/curated_real_edge_cases_500.csv`
- **Scope**: 500 adversarial non-duplicate pairs built strictly from disjoint real articles, real journals, and real authors drawn from the isolated edge-case partition (`idx_cat1..4`, disjoint from `main_pool`):
  - `SERIES` ($n = 150$): Sequential multi-part publications (`Parte I/II`, `Parte 1/2`, `Volume 1/2`, `Seção 1/2`, `Volumen I/II`).
  - `DISJOINT_AUTHORS` ($n = 150$): Identical thematic titles published by completely disjoint real authors in distinct journals.
  - `DOI_CONFLICT` ($n = 100$): Distinct registered DOIs sharing title/author (article vs. published erratum/reply).
  - `DT_THESIS_VS_ARTICLE` ($n = 100$): Institutional thesis/dissertation (`THESIS`) vs. derived homonymous journal article (`ARTICLE`) without a shared DOI.

### 1.3 `data/multilingual_journals_corpus.csv`
- **Scope**: 1,783 real peer-reviewed journal articles stratified across five controlled linguistic/national cohorts (`LANG_GROUP`):
  - `EN_CONTROL` ($n = 356$): English-language articles published in the same regional journals (baseline low-diacritic stratum).
  - `PT_BR` ($n = 306$): Brazilian Portuguese (`10.1590`, DataGramaZero).
  - `PT_PT` ($n = 345$): European Portuguese (`10.14195` Coimbra, `10.21814` Minho, `10.20344` Acta Médica Portuguesa, `10.24840` Porto, `10.17575` Análise Psicológica, `10.31447` Análise Social, `10.34628` ISCTE).
  - `ES_MX` ($n = 422$): Mexican Spanish (`10.22201` UNAM, `10.21149` Salud Pública de México, `10.24201` Colmex, `10.24275` UAM, `10.18381` UdeG).
  - `ES_OTHER` ($n = 354$): Spanish across Spain, Chile, Colombia, Argentina, Peru, Costa Rica, and Uruguay (`10.4067`, `10.4321`, `10.3989` CSIC, `10.15446` UNAL, `10.17533` UdeA, `10.18294` UNLa, `10.15517`, `10.17843`, `10.26461`).

### 1.4 `data/oasisbr_bilingual_audit_sample.csv`
- **Scope**: Real OAI-PMH journal sample from Oasisbr documenting the empirical prevalence of bilingual titles concatenated within a single `dc:title` / `TI` field (`"Título em Português / English Title"`).

---

## 2. Evaluated R Engines & Reference Implementation

The proposed deterministic multilingual entity-resolution and citation-merging engine evaluated in this benchmark suite is actively implemented and used in the [**`BRAN-Org/bibliolatam`**](https://github.com/BRAN-Org/bibliolatam) R package (`R/merge_bibliolatam.R`).

Every simulation evaluates five real packages installed in the R environment:
1. **`bibliolatam::merge_bibliolatam`** (`similarity_threshold = 0.90`, `match_by = c("doi", "title")`): Proposed deterministic cascade with $O(1)$ triangle-inequality pruning, multilingual/onomastic guardrails, narrow DOI separator-variant resolution, post-title `SO + VL + BP + AU` fallback, and non-destructive `CR`/`DE` set union.
2. **`ASySD::dedup_citations`** (`merge_citations = TRUE`; Hair et al., 2023, *BMC Biology*): Biomedical systematic-review deduplicator using multi-round blocking rules.
3. **`synthesisr::deduplicate`** (exact non-empty DOI pass + `string_osa` fuzzy title pass with `to_lower = TRUE, rm_punctuation = TRUE`; Westgate, 2019, *Research Synthesis Methods*).
4. **`bibliometrix::mergeDbSources`** (`remove.duplicated = TRUE`; Aria & Cuccurullo, 2017, *Journal of Informetrics*).
5. **`bibliometrix::duplicatedMatching`** (`Field = "TI", exact = FALSE, tol = 0.95`).

---

## 3. Experimental Suites (`scripts/` -> `results/`)

- **Suite 1 (`scripts/03_benchmark_general_monte_carlo.R`)**: 10 independent Monte Carlo iterations without replacement ($500 \times 500 = 1,000$ mixed records per iteration; 50 true duplicates without secondary DOI, 50 real edge-case traps, and 800 disjoint background articles). Tracked via ground-truth `PAIR_KEY`.
- **Suite 2 (`scripts/04_benchmark_multilingual_cohorts.R`)**:
  - *Part A*: Quantitative diacritic density ($\rho_{\text{diac}}$), hyphenation, pre/post-AO90 orthography, and compound-surname audit across the 5 cohorts.
  - *Part B*: 50 Intra-Language Monte Carlo runs (10 runs $\times$ 5 language cohorts $\times$ 5 engines).
  - *Part C*: 80 Cross-Lingual & Structural Failure-Mode Monte Carlo runs (10 runs $\times$ 8 scenarios `C1`–`C7` $\times$ 5 engines):
    - `C1_PT_PT_vs_PT_BR_Orthography`: Pre/post-AO90 Lusophone spelling variants (`factores/fatores`, `planeamento/planejamento`, `infeção/infecção`) + disjoint-author traps.
    - `C2_ES_CompoundSurnames_and_SAN_Traps`: Paternal-maternal surname omission/hyphenation (`GARCÍA MÁRQUEZ` $\to$ `MÁRQUEZ` / `GARCÍA` / `GARCÍA-MÁRQUEZ`) + `SAN MARTÍN` vs. `SAN ROMÁN` / `SANTA CRUZ` vs. `SANTA MARÍA` hagionymic traps.
    - `C3_OAI_Concatenated_Bilingual_NoDOI`: DSpace/VuFind concatenated titles (`" / "` and `" = "`, $L_2 \approx 2L_1$) without DOI + disjoint-author traps.
    - `C4_PT_vs_ES_Cognate_Collision`: Distinct Portuguese vs. Spanish articles on cognate topics with sibling Iberian surnames (`RODRIGUES`/`RODRÍGUEZ`, `GOMES`/`GÓMEZ`, `SILVA`/`SILVA`).
    - `C5_Spanish_Series_With_Subtitle`: Spanish multi-part series followed by identical subtitles (`, Volumen I: análisis` vs. `, Volumen II: análisis`, `Sección 1/2`, `Tomo I/II`, `Entrega 1/2`).
    - `C6a_Translated_With_Shared_DOI`: Translated `PT/ES <-> EN` editions sharing a canonical DOI.
    - `C6b_Translated_NoDOI_With_SO_VL_BP`: Translated `PT/ES <-> EN` editions without DOI resolved via structural `SO + VL + BP + PY +- 1 + AU` fallback + page/author traps.
    - `C7_DOI_Separator_Variants_vs_Shifts`: Real DOIs differing by separator (`-`, `.`, `_`) vs. numeric digit-boundary shift traps (`physrevc.5.350` vs. `physrevc.53.50`).
- **Suite 3 (`scripts/05_benchmark_asymptotic_scaling.R`)**: Runtime and $O(1)$ Cartesian pruning evaluation across $N \in \{200, 500, 1000, 1500, 2000, 3000\}$ real records.
- **Suite 4 (`scripts/06_case_study_downstream_networks.R`)**: End-to-end 3-database scientometric harvest ($2,400$ raw records representing $1,800$ true unique works: $1,650$ journal articles + $150$ homonymous doctoral theses), measuring downstream distortion in corpus size, thesis-into-journal contamination, co-authorship edges, bibliographic coupling edges, and co-citation network edges via `bibliometrix::biblioNetwork()`.
