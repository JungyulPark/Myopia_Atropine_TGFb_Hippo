library(httr); library(jsonlite); library(data.table)

# Same query, but inspect position range covered
url <- "https://www.ebi.ac.uk/eqtl/api/v2/datasets/QTD000216/associations?pos=13:20561603-21561603&size=1000&start=0"
r <- GET(url, accept_json())
df <- fromJSON(content(r, "text", encoding="UTF-8"))
setDT(df)

cat(sprintf("Page 0 (size 1000): n_rows=%d\n", nrow(df)))
cat(sprintf("Position range covered: %d - %d\n",
            min(df$position), max(df$position)))
cat(sprintf("LATS2 TSS = 21,061,603 -- covered? %s\n",
            ifelse(21061603 >= min(df$position) & 21061603 <= max(df$position),
                   "YES", "NO")))

# Check pages until we cover whole window
page <- 0
total <- 0
max_pos_seen <- 0
target_window_end <- 21561603
while (max_pos_seen < target_window_end & page < 200) {
  url <- sprintf("https://www.ebi.ac.uk/eqtl/api/v2/datasets/QTD000216/associations?pos=13:20561603-21561603&size=1000&start=%d", page * 1000)
  r <- tryCatch(GET(url, accept_json(), timeout(60)), error = function(e) NULL)
  if (is.null(r) || status_code(r) != 200) break
  
  df_p <- tryCatch(fromJSON(content(r, "text", encoding="UTF-8")), error = function(e) NULL)
  if (!is.data.frame(df_p) || nrow(df_p) == 0) break
  setDT(df_p)
  total <- total + nrow(df_p)
  cur_max <- max(df_p$position)
  if (cur_max > max_pos_seen) max_pos_seen <- cur_max
  
  # Check if LATS2 found
  has_lats2 <- any(df_p$gene_id == "ENSG00000150457")
  if (has_lats2) {
    cat(sprintf("** LATS2 FOUND at page %d! Position range: %d-%d\n",
                page, min(df_p$position), max(df_p$position)))
    n_lats2 <- sum(df_p$gene_id == "ENSG00000150457")
    cat(sprintf("** LATS2 SNP count in this page: %d\n", n_lats2))
    cat("** LATS2 sample row:\n")
    print(df_p[gene_id == "ENSG00000150457"][1])
    break
  }
  page <- page + 1
  if (page %% 10 == 0) {
    cat(sprintf("Page %d: total rows so far = %d, max position = %d (LATS2 TSS = 21061603)\n",
                page, total, cur_max))
  }
  Sys.sleep(0.1)
}

cat(sprintf("\n=== FINAL ===\n"))
cat(sprintf("Total pages explored: %d\n", page))
cat(sprintf("Total rows explored: %d\n", total))
cat(sprintf("Max position reached: %d (target window end: 21,561,603)\n", max_pos_seen))
cat(sprintf("Coverage: %.1f%%\n",
            100 * (max_pos_seen - 20561603) / 1000000))
