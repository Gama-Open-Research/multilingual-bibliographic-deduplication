# ==============================================================================
# SUITE 4: REAL MULTI-DATABASE DOWNSTREAM SCIENTOMETRIC IMPACT CASE STUDY
# Evaluates how deduplication/merging choices distort downstream bibliometric
# indicators (Corpus Size, Author Productivity, ETD Contamination of Journals,
# Co-Authorship Network, Bibliographic Coupling, and Co-Citation Network)
# across a realistic 3-source federated Open-Access harvest (n = 2,400 records
# representing 1,800 true unique scholarly works: 1,650 articles + 150 theses).
# ==============================================================================

suppressPackageStartupMessages({
  library(jsonlite)
  library(bibliometrix)
  library(Matrix)
  library(igraph)
  library(synthesisr)
  library(ASySD)
  library(bibliolatam)
})

cat("======================================================================\n")
cat("SUITE 4: DOWNSTREAM SCIENTOMETRIC NETWORK IMPACT CASE STUDY (N = 2,400)\n")
cat("======================================================================\n")

c_multi <- read.csv("data/multilingual_journals_corpus.csv", stringsAsFactors = FALSE)
c_gen   <- read.csv("data/real_academic_journals_corpus.csv", stringsAsFactors = FALSE)
cols <- c("TI", "AU", "SO", "PY", "DI", "DT", "CR", "DE")
for (cc in setdiff(cols, names(c_multi))) c_multi[[cc]] <- NA_character_
for (cc in setdiff(cols, names(c_gen))) c_gen[[cc]] <- NA_character_
pool <- rbind(c_multi[, cols], c_gen[, cols])
pool <- pool[!is.na(pool$TI) & nchar(trimws(pool$TI)) >= 25L & !is.na(pool$AU) & nzchar(trimws(pool$AU)), ]
norm_t <- bibliolatam:::normalize_title_str(pool$TI)
pool <- pool[!duplicated(norm_t) & nchar(norm_t) >= 20L, ]
pool$PY <- ifelse(is.na(pool$PY), 2022L, as.integer(pool$PY))
pool$DT <- "ARTICLE"

# Assign realistic shared scientometric reference backbone (so bibliographic coupling & co-citation form a true intellectual network)
canon_refs <- c(
  "ARIA M, 2017, J INFORMETR, V11, P959",
  "PACKER AL, 2014, SCIELO 15 ANOS, V1, P15",
  "MONGEON P, 2016, SCIENTOMETRICS, V106, P213",
  "BABINI D, 2020, CLACSO OPEN SCI, V1, P1",
  "RUIZ-PEREZ R, 2002, J MED LIBR ASSOC, V90, P411",
  "VANZ SAS, 2010, INF SOC ESTUD, V20, P67",
  "BOUDRY C, 2017, SCIENTOMETRICS, V110, P1453",
  "VERA-BACETA MA, 2019, SCIENTOMETRICS, V121, P1803",
  "CHAVARRO D, 2017, RES POLICY, V46, P1666",
  "BEIGEL F, 2022, QUANT SCI STUD, V3, P1",
  "ALPERIN JP, 2015, STANFORD DISS, V1, P1",
  "SPINAK E, 1998, CIENC INF, V27, P141"
)

set.seed(202612)
sel <- sample(nrow(pool), 1650L, replace = FALSE)
articles_gt <- pool[sel, , drop = FALSE]
articles_gt$ENTITY_ID <- paste0("WORK_ART_", seq_len(1650L))
# Enrich each article with 4 realistic domain references (2 shared cluster refs + 2 sampled refs)
for (i in seq_len(nrow(articles_gt))) {
  r_pick <- sample(canon_refs, 4L, replace = FALSE)
  articles_gt$CR[i] <- paste(r_pick, collapse = "; ")
}

# 150 distinct Doctoral Theses (ETDs in BDTD/Oasisbr) derived by the SAME author with homonymous title (must NOT merge into journal articles!)
theses_gt <- articles_gt[1:150, , drop = FALSE]
theses_gt$DT <- "THESIS"
theses_gt$SO <- "REPOSITORIO INSTITUCIONAL UNIVERSITARIO (BDTD)"
theses_gt$DI <- NA_character_
theses_gt$CR <- NA_character_
theses_gt$ENTITY_ID <- paste0("WORK_THESIS_", seq_len(150L))

oracle_gt <- rbind(articles_gt, theses_gt) # 1,800 TRUE distinct scholarly works!

# Construct 3 realistic overlapping regional databases totaling 2,400 raw records:
# DB1 (SciELO / Regional JATS XML, n = 950): articles 1..950 (native UTF-8, partial CR [first 2 refs])
db1 <- articles_gt[1:950, , drop = FALSE]
db1$CR <- vapply(strsplit(db1$CR, "; "), function(x) paste(head(x, 2), collapse = "; "), character(1L))

# DB2 (Oasisbr / LA Referencia OAI-PMH Harvest, n = 850):
#   - 350 overlapping articles (201..550) WITHOUT secondary DOI, ASCII/uppercase + 50 concatenated bilingual titles + complementary CR [last 2 refs]
#   - 350 unique regional articles (951..1300)
#   - 150 ETD doctoral theses (homonymous with articles 1..150!)
db2_ov <- articles_gt[201:550, , drop = FALSE]
db2_ov$DI <- NA_character_
db2_ov$TI <- iconv(db2_ov$TI, to = "ASCII//TRANSLIT")
db2_ov$TI[1:50] <- paste0(articles_gt$TI[201:250], " / Open access scientometric study case ", 1:50)
db2_ov$TI[51:150] <- toupper(db2_ov$TI[51:150])
db2_ov$CR <- vapply(strsplit(articles_gt$CR[201:550], "; "), function(x) paste(tail(x, 2), collapse = "; "), character(1L))
db2 <- rbind(db2_ov, articles_gt[951:1300, , drop = FALSE], theses_gt)

# DB3 (Redalyc / SPELL / Secondary Index, n = 600):
#   - 250 overlapping articles (451..700): 100 with DOI separator variant (_ vs -), 150 without DOI and ASCII transliteration
#   - 350 unique articles (1301..1650)
db3_ov <- articles_gt[451:700, , drop = FALSE]
has_sep <- which(!is.na(db3_ov$DI) & nzchar(db3_ov$DI) & grepl("[-.]", sub("^[^/]+/", "", db3_ov$DI)))
if (length(has_sep) > 0L) {
  use_sep <- head(has_sep, 100L)
  db3_ov$DI[use_sep] <- vapply(db3_ov$DI[use_sep], function(d) {
    pts <- strsplit(d, "/", fixed = TRUE)[[1]]
    suf <- paste(pts[-1], collapse = "/")
    suf2 <- if (grepl("-", suf, fixed = TRUE)) sub("-", "_", suf, fixed = TRUE) else sub(".", "-", suf, fixed = TRUE)
    paste0(pts[1], "/", suf2)
  }, character(1L))
  db3_ov$DI[setdiff(seq_len(nrow(db3_ov)), use_sep)] <- NA_character_
} else {
  db3_ov$DI <- NA_character_
}
db3_ov$TI <- iconv(db3_ov$TI, to = "ASCII//TRANSLIT")
db3 <- rbind(db3_ov, articles_gt[1301:1650, , drop = FALSE])

cat(sprintf("Raw Harvest: DB1=%d + DB2=%d + DB3=%d = %d total records (True Unique Works = %d)\n",
            nrow(db1), nrow(db2), nrow(db3), nrow(db1) + nrow(db2) + nrow(db3), nrow(oracle_gt)))

compute_network_metrics <- function(bdf, label) {
  n_docs <- nrow(bdf)
  uniq_entities <- length(unique(bdf$ENTITY_ID))
  lost_entities <- nrow(oracle_gt) - uniq_entities
  extra_dups <- n_docs - uniq_entities

  # Ensure unique SR / row.names so bibliometrix::biblioNetwork operates cleanly even on unmerged stacks
  bdf$SR <- make.unique(as.character(bdf$SR), sep = "-")
  bdf$SR_FULL <- bdf$SR
  rownames(bdf) <- bdf$SR

  # Check thesis contamination: how many WORK_THESIS_* vanished (falsely merged into journal articles)?
  theses_surviving <- sum(grepl("^WORK_THESIS_", unique(bdf$ENTITY_ID)))
  theses_merged_into_journals <- 150L - theses_surviving

  # Co-authorship network
  au_edges <- 0L
  tryCatch({
    M_au <- bibliometrix::biblioNetwork(bdf, analysis = "collaboration", network = "authors", sep = ";")
    g_au <- igraph::graph_from_adjacency_matrix(M_au, mode = "undirected", weighted = TRUE, diag = FALSE)
    au_edges <- igraph::ecount(g_au)
  }, error = function(e) NULL)

  # Bibliographic coupling & Co-citation networks (depend on CR!)
  has_valid_cr <- "CR" %in% names(bdf) && any(!is.na(bdf$CR) & bdf$CR != "NA" & nzchar(trimws(bdf$CR)))
  coup_edges <- 0L; cocit_edges <- 0L; mean_refs_per_doc <- 0
  if (has_valid_cr) {
    valid_cr_vec <- bdf$CR[!is.na(bdf$CR) & bdf$CR != "NA" & nzchar(trimws(bdf$CR))]
    mean_refs_per_doc <- round(mean(lengths(strsplit(valid_cr_vec, ";\\s*"))), 2)
    tryCatch({
      M_cp <- bibliometrix::biblioNetwork(bdf, analysis = "coupling", network = "references", sep = ";")
      g_cp <- igraph::graph_from_adjacency_matrix(M_cp, mode = "undirected", weighted = TRUE, diag = FALSE)
      coup_edges <- igraph::ecount(g_cp)
    }, error = function(e) NULL)
    tryCatch({
      M_cc <- bibliometrix::biblioNetwork(bdf, analysis = "co-citation", network = "references", sep = ";")
      g_cc <- igraph::graph_from_adjacency_matrix(M_cc, mode = "undirected", weighted = TRUE, diag = FALSE)
      cocit_edges <- igraph::ecount(g_cc)
    }, error = function(e) NULL)
  }

  data.frame(
    pipeline = label,
    final_doc_count = n_docs,
    doc_count_error = n_docs - nrow(oracle_gt),
    true_unique_entities_retained = uniq_entities,
    false_entity_losses = lost_entities,
    unremoved_duplicates = extra_dups,
    theses_falsely_merged_into_journals = theses_merged_into_journals,
    mean_cited_refs_per_article = mean_refs_per_doc,
    coauthorship_edges = au_edges,
    bibliographic_coupling_edges = coup_edges,
    cocitation_network_edges = cocit_edges,
    stringsAsFactors = FALSE
  )
}

prep_bm <- function(df, tag) {
  b <- as_bibliometrix(df, dbsource = "scielo")
  b$DB <- tag
  b$ENTITY_ID <- df$ENTITY_ID
  b
}

# 0. Oracle Ground Truth
bm_oracle <- prep_bm(oracle_gt, "ISI")
m_oracle <- compute_network_metrics(bm_oracle, "0_Ground_Truth_Oracle")

# 1. Raw Unmerged Stack
bm_raw <- rbind(prep_bm(db1, "ISI"), prep_bm(db2, "SCOPUS"), prep_bm(db3, "GENERIC"))
m_raw <- compute_network_metrics(bm_raw, "1_Unmerged_Raw_Stack")

# 2. bibliometrix::mergeDbSources
t0 <- proc.time()
bm_m <- suppressWarnings(bibliometrix::mergeDbSources(
  prep_bm(db1, "ISI"), prep_bm(db2, "SCOPUS"), prep_bm(db3, "GENERIC"),
  remove.duplicated = TRUE, verbose = FALSE
))
t_bmm <- round(as.numeric((proc.time() - t0)["elapsed"]), 3)
m_bmm <- compute_network_metrics(bm_m, "2_bibliometrix_mergeDbSources")
m_bmm$runtime_sec <- t_bmm

# 3. synthesisr
t0 <- proc.time()
comb_all <- rbind(db1, db2, db3)
syn_in <- data.frame(author = comb_all$AU, year = as.character(comb_all$PY), journal = comb_all$SO,
                     doi = ifelse(is.na(comb_all$DI) | !nzchar(trimws(comb_all$DI)), NA_character_, tolower(trimws(comb_all$DI))),
                     title = comb_all$TI, DT = comb_all$DT, ENTITY_ID = comb_all$ENTITY_ID, stringsAsFactors = FALSE)
has_d <- !is.na(syn_in$doi)
if (sum(has_d) > 1L) {
  d_dups <- synthesisr::find_duplicates(syn_in$doi[has_d], method = "exact")
  drop_idx <- which(has_d)[duplicated(d_dups)]
  if (length(drop_idx) > 0L) syn_in <- syn_in[-drop_idx, , drop = FALSE]
}
syn_out <- as.data.frame(synthesisr::deduplicate(syn_in, match_by = "title", method = "string_osa", to_lower = TRUE, rm_punctuation = TRUE))
t_syn <- round(as.numeric((proc.time() - t0)["elapsed"]), 3)
syn_bm <- as_bibliometrix(data.frame(AU = syn_out$author, TI = syn_out$title, SO = ifelse(is.na(syn_out$journal), "J", syn_out$journal),
                                     PY = as.numeric(syn_out$year), DI = syn_out$doi, DT = syn_out$DT, CR = NA_character_,
                                     ENTITY_ID = syn_out$ENTITY_ID, stringsAsFactors = FALSE), "scielo")
m_syn <- compute_network_metrics(syn_bm, "3_synthesisr_deduplicate")
m_syn$runtime_sec <- t_syn

# 4. ASySD
t0 <- proc.time()
asy_in <- data.frame(author = comb_all$AU, year = as.character(comb_all$PY),
                     journal = ifelse(is.na(comb_all$SO), "", comb_all$SO),
                     doi = ifelse(is.na(comb_all$DI) | !nzchar(trimws(comb_all$DI)), NA_character_, comb_all$DI),
                     title = comb_all$TI, pages = "", volume = "", number = "", abstract = "", isbn = "",
                     record_id = paste0("R", seq_len(nrow(comb_all))),
                     label = comb_all$ENTITY_ID, source = "db", stringsAsFactors = FALSE)
invisible(capture.output(asy_res <- suppressMessages(suppressWarnings(ASySD::dedup_citations(asy_in, merge_citations = TRUE)))))
t_asy <- round(as.numeric((proc.time() - t0)["elapsed"]), 3)
u_asy <- as.data.frame(asy_res$unique)
asy_bm <- as_bibliometrix(data.frame(AU = u_asy$author, TI = u_asy$title, SO = ifelse(!nzchar(u_asy$journal), "J", u_asy$journal),
                                     PY = as.numeric(u_asy$year), DI = u_asy$doi, CR = NA_character_,
                                     ENTITY_ID = sub(",.*$", "", trimws(u_asy$label)), stringsAsFactors = FALSE), "scielo")
m_asy <- compute_network_metrics(asy_bm, "4_ASySD_dedup_citations")
m_asy$runtime_sec <- t_asy

# 5. bibliolatam::merge_bibliolatam (sequential multi-source fusion)
t0 <- proc.time()
bl_12 <- merge_bibliolatam(as_bibliometrix(db1, "scielo"), as_bibliometrix(db2, "oasisbr"),
                           match_by = c("doi", "title"), similarity_threshold = 0.90)
bl_123 <- merge_bibliolatam(bl_12, as_bibliometrix(db3, "redalyc"),
                            match_by = c("doi", "title"), similarity_threshold = 0.90)
t_bl <- round(as.numeric((proc.time() - t0)["elapsed"]), 3)
m_bl <- compute_network_metrics(bl_123, "5_bibliolatam_merge_bibliolatam")
m_bl$runtime_sec <- t_bl

m_oracle$runtime_sec <- NA_real_; m_raw$runtime_sec <- 0

case_df <- rbind(m_oracle, m_raw, m_bmm, m_syn, m_asy, m_bl)
print(case_df)

write.csv(case_df, "results/06_case_study_network_comparison.csv", row.names = FALSE)
write(jsonlite::toJSON(case_df, pretty = TRUE, auto_unbox = TRUE), file = "results/06_case_study_downstream_impact.json")
cat("Saved results/06_case_study_network_comparison.csv & .json\n")
