library(httr); library(jsonlite); library(data.table)

# LATS2 cis-window in fibroblast
url <- "https://www.ebi.ac.uk/eqtl/api/v2/datasets/QTD000216/associations?pos=13:20561603-21561603&size=10"
r <- GET(url, accept_json())
df <- fromJSON(content(r, "text", encoding="UTF-8"))
setDT(df)

cat("Columns:", names(df), "\n")
cat("\nSample 3 rows:\n")
print(df[1:3])

cat("\nUnique gene_ids in this 10-row sample:\n")
print(unique(df$gene_id))

cat("\nCheck if 'ENSG00000150457' (LATS2) appears anywhere in this region:\n")

url2 <- "https://www.ebi.ac.uk/eqtl/api/v2/datasets/QTD000216/associations?pos=13:20561603-21561603&size=1000&start=0"
r2 <- GET(url2, accept_json())
df2 <- fromJSON(content(r2, "text", encoding="UTF-8"))
setDT(df2)

unique_genes <- unique(df2$gene_id)
cat(sprintf("Total unique gene_ids in first 1000 rows: %d\n", length(unique_genes)))
cat(sprintf("Sample gene_ids: %s\n", paste(head(unique_genes, 20), collapse=", ")))
cat(sprintf("\nAny gene_id starts with 'ENSG00000150457'? %s\n",
            any(startsWith(unique_genes, "ENSG00000150457"))))
cat(sprintf("Any gene_id == exactly 'ENSG00000150457'? %s\n",
            any(unique_genes == "ENSG00000150457")))
cat(sprintf("Any gene_id contains '150457'? %s\n",
            any(grepl("150457", unique_genes))))
