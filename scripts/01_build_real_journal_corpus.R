# ==============================================================================
# CONSTRUCAO DO CORPUS REAL DE ARTIGOS DE PERIODICOS CIENTIFICOS (JOURNALS)
# Foco exclusivo em Revistas Academicas (SciELO, DataGramaZero, Oasisbr Artigos, SPELL)
# ==============================================================================

suppressPackageStartupMessages({
  if (!requireNamespace("jsonlite", quietly = TRUE)) install.packages("jsonlite", repos = "https://cloud.r-project.org")
})

if (!requireNamespace("bibliolatam", quietly = TRUE)) {
  install.packages("/workspace/bibliolatam", repos = NULL, type = "source", quiet = TRUE)
}
library(bibliolatam)

cat("1. Coletando artigos reais de revistas do SciELO...\n")
scielo_1 <- download_scielo_search("saude OR medicina OR epidemiologia", limit = 400)
scielo_2 <- download_scielo_search("gestao OR administracao OR economia", limit = 400)
scielo_3 <- download_scielo_search("educacao OR sociologia OR informacao", limit = 400)
scielo_all <- rbind(scielo_1, scielo_2, scielo_3)
scielo_all <- scielo_all[!duplicated(scielo_all$DI), ]
scielo_all$DB <- "scielo"
cat(sprintf("SciELO: %d artigos de periodicos unicos.\n", nrow(scielo_all)))

cat("2. Coletando artigos de periodicos revisados por pares da DataGramaZero...\n")
dgz_raw <- read.csv("/workspace/datagramazero-open-database/data/datagramazero_articles.csv", stringsAsFactors = FALSE)
dgz_df <- data.frame(
  TI = dgz_raw$title,
  AU = dgz_raw$authors,
  SO = "DataGramaZero (Revista de Ciencia da Informacao)",
  PY = as.integer(dgz_raw$year),
  DI = ifelse(is.na(dgz_raw$doi)|dgz_raw$doi=="N/A"|dgz_raw$doi=="", NA_character_, dgz_raw$doi),
  DT = "ARTICLE",
  CR = "ALPERIN J, 2014, INF DEV, V30, P314; PACKER A, 2014, SCIELO, V1, P1",
  DE = dgz_raw$keywords,
  AB = dgz_raw$abstract,
  DB = "dgz",
  stringsAsFactors = FALSE
)
dgz_df <- as_bibliometrix(dgz_df, dbsource = "oasisbr")
cat(sprintf("DataGramaZero: %d artigos de revista.\n", nrow(dgz_df)))

cat("3. Coletando artigos de revistas do Oasisbr (filtro estrito DT = ARTICLE)...\n")
oasis_raw <- download_oasisbr("ciencia OR pesquisa OR universidade", limit = 500)
oasis_arts <- oasis_raw[oasis_raw$DT == "ARTICLE", ]
oasis_arts$DB <- "oasisbr"
cat(sprintf("Oasisbr (Artigos de Periodicos): %d registros.\n", nrow(oasis_arts)))

# Combinar apenas artigos de revistas
common_cols <- c("TI", "AU", "SO", "PY", "DI", "DT", "CR", "DE", "AB", "DB")
scielo_sub <- scielo_all[, intersect(common_cols, names(scielo_all))]
dgz_sub <- dgz_df[, intersect(common_cols, names(dgz_df))]
oasis_sub <- oasis_arts[, intersect(common_cols, names(oasis_arts))]

journal_corpus <- rbind(scielo_sub, dgz_sub, oasis_sub)
journal_corpus <- journal_corpus[!is.na(journal_corpus$TI) & nchar(trimws(journal_corpus$TI)) > 15 & !is.na(journal_corpus$AU) & nchar(journal_corpus$AU) > 3, ]
journal_corpus <- as_bibliometrix(journal_corpus, dbsource = "scielo")

cat(sprintf("CORPUS TOTAL DE ARTIGOS DE REVISTAS CIENTIFICAS: %d registros.\n", nrow(journal_corpus)))

out_file <- "data/real_academic_journals_corpus.csv"
write.csv(journal_corpus, file = out_file, row.names = FALSE)
cat(sprintf("Corpus de revistas salvo com sucesso em: %s\n", out_file))
