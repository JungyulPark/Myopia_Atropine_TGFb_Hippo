library(httr); library(jsonlite)

# Same query, but show the actual body content
url <- "https://gtexportal.org/api/v2/association/singleTissueEqtl?gencodeId=ENSG00000150457.13&tissueSiteDetailId=Cells_Cultured_fibroblasts&itemsPerPage=10"
r <- GET(url, accept_json())
body <- content(r, "text", encoding="UTF-8")

cat("HTTP:", status_code(r), "\n")
cat("Body length:", nchar(body), "\n")
cat("Body content (full):\n")
cat(body)
cat("\n\n--- parsed ---\n")
obj <- fromJSON(body)
str(obj)

# Try TGFB1 in Whole_Blood as positive control
url2 <- "https://gtexportal.org/api/v2/association/singleTissueEqtl?gencodeId=ENSG00000105329.20&tissueSiteDetailId=Whole_Blood&itemsPerPage=10"
r2 <- GET(url2, accept_json())
body2 <- content(r2, "text", encoding="UTF-8")
cat("\n\n=== TGFB1 Whole_Blood positive control ===\n")
cat("HTTP:", status_code(r2), "\n")
cat("Body length:", nchar(body2), "\n")
cat("Body (first 500 chars):\n")
cat(substr(body2, 1, 500))
cat("\n")

# And try alternative endpoint - maybe it's expression quantile endpoint?
url3 <- "https://gtexportal.org/api/v2/association/singleTissueEqtlByLocation?tissueSiteDetailId=Whole_Blood&chromosome=chr19&start=41330000&end=41331000"
r3 <- GET(url3, accept_json())
body3 <- content(r3, "text", encoding="UTF-8")
cat("\n\n=== Position-based GTEx endpoint ===\n")
cat("HTTP:", status_code(r3), "\n")
cat("Body length:", nchar(body3), "\n")
cat("Body (first 500 chars):\n")
cat(substr(body3, 1, 500))
cat("\n")
