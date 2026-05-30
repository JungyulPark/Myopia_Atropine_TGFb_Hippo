# ===== Stage 1, Task 1.5b-1: Fetch full abstract for critical papers =====
# Goal: examine 6 key papers' abstracts to:
#   1. confirm CD55 biology claims
#   2. check IOVS 2024 MR paper overlap with our work
#   3. extract usable quote/evidence for Discussion

library(httr)
library(jsonlite)
library(data.table)

ROOT <- "C:/Projectbulid/Myopia"
PATHY_QC <- file.path(ROOT, "pathy/Stage1_QC")

critical_pmids <- c(
  "38795684",  # Mol Immunol 2024 - CD55 myopia direct
  "39110588",  # IOVS 2024 - MR myopia drug targets [CRITICAL OVERLAP CHECK]
  "39971325",  # Br J Ophthalmol 2025 - TGFB-complement-myopia
  "41002181",  # Sci Prog 2025 - complement myopia
  "40774393",  # Surv Ophthalmol 2026 - complement-microglia-retina
  "26149093"   # Exp Eye Res 2015 - CD55 KO retinal degeneration
)

fetch_abstract <- function(pmid) {
  url <- "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
  r <- tryCatch(
    GET(url, query = list(
      db = "pubmed", id = pmid, retmode = "xml", rettype = "abstract"
    ), timeout(60)),
    error = function(e) NULL)
  if (is.null(r) || status_code(r) != 200) return(NULL)
  content(r, "text", encoding = "UTF-8")
}

cat("===== Fetching abstracts for 6 critical papers =====\n\n")
abstracts <- list()
for (pmid in critical_pmids) {
  cat(sprintf("--- PMID %s ---\n", pmid))
  xml_text <- fetch_abstract(pmid)
  if (is.null(xml_text)) {
    cat("Failed to fetch\n\n"); next
  }
  
  # Extract <ArticleTitle>
  title <- regmatches(xml_text,
                       regexpr("<ArticleTitle[^>]*>([^<]+)</ArticleTitle>",
                               xml_text))
  title <- sub(".*<ArticleTitle[^>]*>", "", title)
  title <- sub("</ArticleTitle>.*", "", title)
  
  # Extract <AbstractText> blocks (may be multiple)
  abs_matches <- regmatches(xml_text,
                             gregexpr("<AbstractText[^>]*>[^<]*</AbstractText>",
                                      xml_text))[[1]]
  abs_clean <- sapply(abs_matches, function(x) {
    label_match <- regmatches(x, regexpr("Label=\"[^\"]+\"", x))
    label <- if (length(label_match) > 0)
      sub("Label=\"", "", sub("\"$", "", label_match)) else ""
    body <- sub("<AbstractText[^>]*>", "", x)
    body <- sub("</AbstractText>", "", body)
    if (label != "") paste0("[", label, "] ", body) else body
  })
  full_abs <- paste(abs_clean, collapse = "\n")
  
  cat(sprintf("TITLE: %s\n\n", title))
  cat(sprintf("ABSTRACT:\n%s\n\n", full_abs))
  
  abstracts[[pmid]] <- list(title = title, abstract = full_abs)
  Sys.sleep(0.4)
}

# Save
out_path <- file.path(PATHY_QC, "CD55_biology_abstracts.txt")
con <- file(out_path, "w", encoding = "UTF-8")
for (pmid in names(abstracts)) {
  writeLines(sprintf("===== PMID %s =====", pmid), con)
  writeLines(paste0("TITLE: ", abstracts[[pmid]]$title), con)
  writeLines("", con)
  writeLines("ABSTRACT:", con)
  writeLines(abstracts[[pmid]]$abstract, con)
  writeLines("\n", con)
}
close(con)
cat(sprintf("===== Saved: %s =====\n", out_path))
