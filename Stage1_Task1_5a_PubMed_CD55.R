# ===== Stage 1, Task 1.5a: PubMed search for CD55 biology =====
# Goal: identify recent (2018-2026) literature linking
#       CD55/complement to retinal/scleral/myopia biology

# Use NCBI E-utilities directly via httr (no extra package install)
library(httr)
library(jsonlite)
library(data.table)

ROOT <- "C:/Projectbulid/Myopia"
PATHY_QC <- file.path(ROOT, "pathy/Stage1_QC")

# Sanity: test NCBI E-utilities reachable?
cat("===== Sanity: NCBI E-utilities reachable? =====\n")
test_url <- "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/einfo.fcgi?db=pubmed"
r_test <- tryCatch(GET(test_url, timeout(30)),
                   error = function(e) NULL)
if (is.null(r_test)) {
  cat("[!] NCBI unreachable. Halt.\n")
  stop("NCBI E-utilities not reachable")
}
cat(sprintf("NCBI status: HTTP %d\n", status_code(r_test)))


# Define 6 search queries (broad to focused)
queries <- list(
  q1 = list(
    label = "CD55_myopia",
    term  = "(CD55[Title/Abstract] OR \"decay accelerating factor\"[Title/Abstract]) AND (myopia[Title/Abstract] OR \"refractive error\"[Title/Abstract])"
  ),
  q2 = list(
    label = "complement_myopia",
    term  = "complement[Title/Abstract] AND (myopia[Title/Abstract] OR \"axial elongation\"[Title/Abstract])"
  ),
  q3 = list(
    label = "CD55_retina",
    term  = "(CD55[Title/Abstract] OR \"decay accelerating factor\"[Title/Abstract]) AND (retina[Title/Abstract] OR retinal[Title/Abstract] OR RPE[Title/Abstract])"
  ),
  q4 = list(
    label = "complement_sclera",
    term  = "complement[Title/Abstract] AND (sclera[Title/Abstract] OR scleral[Title/Abstract] OR \"extracellular matrix\"[Title/Abstract])"
  ),
  q5 = list(
    label = "microglia_myopia",
    term  = "microglia[Title/Abstract] AND (myopia[Title/Abstract] OR \"axial elongation\"[Title/Abstract])"
  ),
  q6 = list(
    label = "complement_AMD_retina",
    term  = "complement[Title/Abstract] AND (\"age-related macular degeneration\"[Title/Abstract] OR AMD[Title/Abstract] OR retina[Title/Abstract]) AND (2018:2026[pdat])"
  )
)

# Helper: search PubMed
search_pubmed <- function(term, max_n = 20) {
  url <- "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
  r <- tryCatch(
    GET(url, query = list(
      db = "pubmed", term = term, retmode = "json",
      retmax = max_n, sort = "relevance"
    ), timeout(60)),
    error = function(e) NULL)
  if (is.null(r) || status_code(r) != 200) return(NULL)
  obj <- fromJSON(content(r, "text", encoding = "UTF-8"))
  if (is.null(obj$esearchresult$idlist) || 
      length(obj$esearchresult$idlist) == 0) return(NULL)
  list(
    count = obj$esearchresult$count,
    ids = obj$esearchresult$idlist
  )
}

# Helper: fetch summary
fetch_summary <- function(pmids) {
  if (length(pmids) == 0) return(NULL)
  url <- "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"
  r <- tryCatch(
    GET(url, query = list(
      db = "pubmed", id = paste(pmids, collapse = ","),
      retmode = "json"
    ), timeout(60)),
    error = function(e) NULL)
  if (is.null(r) || status_code(r) != 200) return(NULL)
  obj <- fromJSON(content(r, "text", encoding = "UTF-8"),
                  simplifyVector = FALSE)
  if (is.null(obj$result)) return(NULL)
  rows <- list()
  for (id in pmids) {
    rec <- obj$result[[id]]
    if (is.null(rec)) next
    rows[[length(rows) + 1L]] <- data.table(
      pmid    = id,
      title   = if (!is.null(rec$title)) rec$title else NA_character_,
      authors = if (!is.null(rec$authors) && length(rec$authors) > 0)
                  paste(sapply(rec$authors[1:min(3, length(rec$authors))],
                               function(a) a$name),
                        collapse = ", ")
                else NA_character_,
      journal = if (!is.null(rec$source)) rec$source else NA_character_,
      pubdate = if (!is.null(rec$pubdate)) rec$pubdate else NA_character_,
      pubtype = if (!is.null(rec$pubtype) && length(rec$pubtype) > 0)
                  paste(rec$pubtype, collapse = "; ")
                else NA_character_
    )
  }
  if (length(rows) == 0) return(NULL)
  rbindlist(rows, fill = TRUE)
}

# Run all queries
cat("\n===== Running PubMed searches =====\n")
all_results <- list()
for (q in queries) {
  cat(sprintf("\n--- %s ---\n", q$label))
  cat(sprintf("Query: %s\n", q$term))
  sr <- search_pubmed(q$term, max_n = 15)
  if (is.null(sr)) {
    cat("No results.\n"); next
  }
  cat(sprintf("Total count: %s; fetching top %d\n",
              sr$count, length(sr$ids)))
  Sys.sleep(0.4)
  smry <- fetch_summary(sr$ids)
  if (!is.null(smry)) {
    smry[, query := q$label]
    all_results[[q$label]] <- smry
    cat(sprintf("Fetched %d summaries.\n", nrow(smry)))
    # Show first 3
    if (nrow(smry) > 0) {
      cat("Top 3:\n")
      print(smry[1:min(3, nrow(smry)),
                 .(pmid, journal, pubdate, title)])
    }
  }
  Sys.sleep(0.4)
}

# Combine and save
if (length(all_results) > 0) {
  combined <- rbindlist(all_results, fill = TRUE)
  combined <- combined[, .SD[1], by = pmid]  # de-dupe across queries
  setorder(combined, -pubdate)
  out_path <- file.path(PATHY_QC, "CD55_biology_pubmed.csv")
  fwrite(combined, out_path)
  cat(sprintf("\n===== Saved: %s (%d unique papers) =====\n",
              out_path, nrow(combined)))
  
  cat("\n===== Top 15 most recent =====\n")
  print(combined[1:min(15, nrow(combined)),
                 .(pmid, journal, pubdate, title)])
}

cat("\n===== Done =====\n")
