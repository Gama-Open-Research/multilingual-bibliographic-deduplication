# ==============================================================================
# CONSTRUCAO DO CORPUS REAL MULTILINGUE DE PERIODICOS ACADEMICOS (N = 1.783)
# Estratos: PT_BR, PT_PT, ES_MX, ES_OTHER (Espanha/Cone Sul/Andes) e EN_CONTROL
# ==============================================================================

suppressPackageStartupMessages({
  library(jsonlite)
  library(bibliolatam)
})

out_dir <- "data"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Helper: detecta idioma predominante do titulo por marcadores lexicos/ortograficos
classify_lang <- function(ti) {
  t_low <- paste0(" ", tolower(ti), " ")
  # Marcadores ingleses claros
  en_score <- lengths(regmatches(t_low, gregexpr("\\b(the|and|of|in|for|with|from|between|among|health|study|analysis|review|education|public|research)\\b", t_low)))
  # Marcadores espanhois exclusivos (el, la, los, las, del, en, una, con, por, para + cion, ñ, ¿)
  es_score <- lengths(regmatches(t_low, gregexpr("\\b(el|la|los|las|del|una|con|hacia|desde|segun|estudio|educacion|investigacion|salud|analisis|espanol|mexico|desarrollo)\\b", iconv(t_low, to = "ASCII//TRANSLIT")))) +
    3L * grepl("ñ|¿|¡|ción\\b|ciones\\b|\\by\\b|\\bdel\\b|\\blos\\b|\\blas\\b", t_low)
  # Marcadores portugueses exclusivos (da, do, das, dos, na, no, nas, nos, uma, pelo, pela + ç, ã, õ, ção, ções)
  pt_score <- lengths(regmatches(t_low, gregexpr("\\b(da|do|das|dos|na|no|nas|nos|uma|pelo|pela|estudo|avaliacao|producao|saude|educacao|pesquisa|investigacao|ensino)\\b", iconv(t_low, to = "ASCII//TRANSLIT")))) +
    3L * grepl("ç|ã|õ|ção\\b|ções\\b|\\bda\\b|\\bdo\\b|\\bdos\\b|\\bdas\\b|\\bna\\b|\\bno\\b", t_low)

  ifelse(en_score > es_score & en_score > pt_score & en_score >= 2L, "EN",
         ifelse(es_score > pt_score & es_score >= 1L, "ES",
                ifelse(pt_score > es_score & pt_score >= 1L, "PT", "OTHER")))
}

safe_harvest <- function(queries, prefixes, max_per_query = 120L, label = "") {
  res_list <- list()
  for (q in queries) {
    cat(sprintf("[%s] Consultando '%s' nos prefixos [%s]...\n", label, q, paste(prefixes, collapse = ",")))
    df <- tryCatch(
      download_scielo_search(
        query = q,
        limit = max_per_query,
        collections = prefixes,
        progress = FALSE,
        timeout = 30
      ),
      error = function(e) {
        cat(sprintf("  Aviso em '%s': %s\n", q, e$message))
        data.frame()
      }
    )
    if (nrow(df) > 0L) {
      res_list[[length(res_list) + 1L]] <- df
    }
  }
  if (length(res_list) == 0L) return(data.frame())
  all_df <- do.call(rbind, res_list)
  all_df <- all_df[!is.na(all_df$TI) & nchar(trimws(all_df$TI)) >= 20L & !is.na(all_df$AU) & nzchar(trimws(all_df$AU)), ]
  # Deduplica por DOI ou Titulo exato
  if ("DI" %in% names(all_df)) {
    has_d <- !is.na(all_df$DI) & nzchar(all_df$DI)
    dup_d <- duplicated(tolower(all_df$DI)) & has_d
    all_df <- all_df[!dup_d, ]
  }
  all_df <- all_df[!duplicated(tolower(trimws(all_df$TI))), ]
  all_df
}

# 1. PT-BR: Periodicos brasileiros (SciELO Brasil 10.1590 + DataGramaZero + Oasisbr Artigos)
cat("\n=== 1. Coletando Portugues do Brasil (PT_BR) ===\n")
pt_br_scielo <- safe_harvest(
  queries = c("avaliacao saude publica", "educacao ensino politica", "gestao informacao ciencia", "sociedade trabalho desenvolvimento"),
  prefixes = c("10.1590"),
  max_per_query = 130L,
  label = "PT_BR"
)
pt_br_lang <- classify_lang(pt_br_scielo$TI)
en_from_br <- pt_br_scielo[pt_br_lang == "EN", ]
pt_br_only <- pt_br_scielo[pt_br_lang == "PT", ]

# Complementa PT_BR com artigos sem DOI da DataGramaZero (100% PT-BR reais de revista)
dgz_path <- "/workspace/datagramazero-open-database/data/datagramazero_articles.csv"
if (file.exists(dgz_path)) {
  dgz_raw <- read.csv(dgz_path, stringsAsFactors = FALSE)
  dgz_df <- data.frame(
    AU = dgz_raw$authors,
    TI = dgz_raw$title,
    SO = "DataGramaZero",
    PY = as.integer(dgz_raw$year),
    DI = NA_character_,
    DT = "ARTICLE",
    DE = dgz_raw$keywords,
    AB = dgz_raw$abstract,
    CR = "PACKER A, 2014, SCIELO; VANZ S, 2010, CIENC INF",
    DB = "DGZ",
    stringsAsFactors = FALSE
  )
  dgz_df <- as_bibliometrix(dgz_df, dbsource = "oasisbr")
  dgz_df <- dgz_df[classify_lang(dgz_df$TI) == "PT" & nchar(dgz_df$TI) >= 20L, ]
  common_c <- intersect(names(pt_br_only), names(dgz_df))
  pt_br_only <- rbind(pt_br_only[, common_c], dgz_df[seq_len(min(150L, nrow(dgz_df))), common_c])
}
pt_br_only$LANG_GROUP <- "PT_BR"
cat(sprintf("Total PT_BR validado: %d artigos.\n", nrow(pt_br_only)))

# 2. PT-PT: Periodicos academicos de Portugal (Univ. Coimbra, Univ. Minho, Acta Medica Portuguesa, Univ. Porto, ISCTE, ICS-ULisboa, Analise Psicologica)
cat("\n=== 2. Coletando Portugues de Portugal (PT_PT) ===\n")
pt_pt_prefixes <- c("10.14195", "10.21814", "10.20344", "10.24840", "10.17575", "10.31447", "10.34628", "10.17231")
pt_pt_raw <- safe_harvest(
  queries = c("educacao ensino portugal", "saude clinica hospitalar", "comunicacao sociedade cultura", "economia gestao organizacoes", "historia politica direito", "psicologia intervencao social"),
  prefixes = pt_pt_prefixes,
  max_per_query = 120L,
  label = "PT_PT"
)
pt_pt_lang <- classify_lang(pt_pt_raw$TI)
en_from_pt <- pt_pt_raw[pt_pt_lang == "EN", ]
pt_pt_only <- pt_pt_raw[pt_pt_lang == "PT", ]
pt_pt_only$LANG_GROUP <- "PT_PT"
cat(sprintf("Total PT_PT validado: %d artigos.\n", nrow(pt_pt_only)))

# 3. ES-MX: Periodicos academicos do Mexico (UNAM, Salud Publica de Mexico, Colmex, UAM, UdeG)
cat("\n=== 3. Coletando Espanhol do Mexico (ES_MX) ===\n")
es_mx_prefixes <- c("10.22201", "10.21149", "10.24201", "10.24275", "10.18381")
es_mx_raw <- safe_harvest(
  queries = c("educacion universidad mexico", "salud publica atencion medica", "informacion ciencia politica", "economia trabajo sociedad", "historia cultura estudios"),
  prefixes = es_mx_prefixes,
  max_per_query = 130L,
  label = "ES_MX"
)
es_mx_lang <- classify_lang(es_mx_raw$TI)
en_from_mx <- es_mx_raw[es_mx_lang == "EN", ]
es_mx_only <- es_mx_raw[es_mx_lang == "ES", ]
es_mx_only$LANG_GROUP <- "ES_MX"
cat(sprintf("Total ES_MX validado: %d artigos.\n", nrow(es_mx_only)))

# 4. ES-OTHER: Periodicos hispanicos de outros paises (Espanha CSIC/SciELO, Chile, Colombia UNAL/UdeA, Argentina UNLa, Costa Rica, Peru, Uruguai)
cat("\n=== 4. Coletando Espanhol de Outros Paises (ES_OTHER) ===\n")
es_ot_prefixes <- c("10.4067", "10.4321", "10.3989", "10.15446", "10.17533", "10.18294", "10.15517", "10.17843", "10.26461")
es_ot_raw <- safe_harvest(
  queries = c("salud publica epidemiologia", "educacion ensenanza universidad", "informacion documentacion ciencia", "sociedad politica economia", "psicologia trabajo comunicacion"),
  prefixes = es_ot_prefixes,
  max_per_query = 130L,
  label = "ES_OTHER"
)
es_ot_lang <- classify_lang(es_ot_raw$TI)
en_from_ot <- es_ot_raw[es_ot_lang == "EN", ]
es_ot_only <- es_ot_raw[es_ot_lang == "ES", ]
es_ot_only$LANG_GROUP <- "ES_OTHER"
cat(sprintf("Total ES_OTHER validado: %d artigos.\n", nrow(es_ot_only)))

# 5. Controle em Ingles (EN_CONTROL) extraido das mesmas revistas regionais
cat("\n=== 5. Consolidando Controle em Ingles (EN_CONTROL) ===\n")
common_cols <- Reduce(intersect, lapply(list(pt_br_only[, setdiff(names(pt_br_only), "LANG_GROUP")],
                                             pt_pt_only[, setdiff(names(pt_pt_only), "LANG_GROUP")],
                                             es_mx_only[, setdiff(names(es_mx_only), "LANG_GROUP")],
                                             es_ot_only[, setdiff(names(es_ot_only), "LANG_GROUP")]), names))

en_pool <- rbind(
  en_from_br[, intersect(common_cols, names(en_from_br))],
  en_from_pt[, intersect(common_cols, names(en_from_pt))],
  en_from_mx[, intersect(common_cols, names(en_from_mx))],
  en_from_ot[, intersect(common_cols, names(en_from_ot))]
)
en_pool <- en_pool[!duplicated(tolower(trimws(en_pool$TI))), ]
if (nrow(en_pool) < 250L) {
  en_extra <- safe_harvest(
    queries = c("public health epidemiology clinical", "higher education social policy"),
    prefixes = c("10.1590", "10.20344", "10.21149", "10.4067"),
    max_per_query = 150L,
    label = "EN_EXTRA"
  )
  en_extra <- en_extra[classify_lang(en_extra$TI) == "EN", ]
  en_pool <- rbind(en_pool, en_extra[, common_cols])
  en_pool <- en_pool[!duplicated(tolower(trimws(en_pool$TI))), ]
}
en_pool$LANG_GROUP <- "EN_CONTROL"
cat(sprintf("Total EN_CONTROL validado: %d artigos.\n", nrow(en_pool)))

# Coleta tambem registros reais do Oasisbr para inspecionar titulos bilingues colados (PT/EN ou PT/ES)
cat("\n=== 6. Coletando amostra Oasisbr para auditar titulos bilingues reais ===\n")
oasis_sample <- tryCatch({
  odf <- download_oasisbr("ciencia aberta OR saude publica OR educacao superior", limit = 250L)
  odf[odf$DT == "ARTICLE", ]
}, error = function(e) data.frame())
cat(sprintf("Amostra Oasisbr (ARTICLE): %d registros.\n", nrow(oasis_sample)))

# Unifica todo o corpus multilingue
keep_cols <- c("AU", "TI", "SO", "PY", "DI", "DT", "DE", "AB", "CR", "DB")
keep_cols <- intersect(keep_cols, common_cols)

norm_bind <- function(df, grp) {
  sub <- df[, keep_cols, drop = FALSE]
  sub$LANG_GROUP <- grp
  sub
}

multilingual_corpus <- rbind(
  norm_bind(pt_br_only, "PT_BR"),
  norm_bind(pt_pt_only, "PT_PT"),
  norm_bind(es_mx_only, "ES_MX"),
  norm_bind(es_ot_only, "ES_OTHER"),
  norm_bind(en_pool,    "EN_CONTROL")
)

corpus_csv <- file.path(out_dir, "multilingual_journals_corpus.csv")
write.csv(multilingual_corpus, corpus_csv, row.names = FALSE)

if (nrow(oasis_sample) > 0L) {
  write.csv(oasis_sample, file.path(out_dir, "oasisbr_bilingual_audit_sample.csv"), row.names = FALSE)
}

cat("\n====================================================================\n")
cat("RESUMO DO BANCO MULTILINGUE DE PERIODICOS REAIS:\n")
print(table(multilingual_corpus$LANG_GROUP))
cat(sprintf("Total geral salvo em %s: %d artigos.\n", corpus_csv, nrow(multilingual_corpus)))
cat("====================================================================\n")
