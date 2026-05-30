# Day 2d: GWAS Catalog REST API lookup
library(httr)
library(jsonlite)

snps <- c("rs891376", "rs56108400", "rs1722846", "rs924816", "rs1963413")
cat("--- GWAS Catalog Lookup for 5 Anchor SNPs ---\n")

results <- list()

for (snp in snps) {
  cat(sprintf("Querying GWAS Catalog for %s...\n", snp))
  url <- sprintf("https://www.ebi.ac.uk/gwas/rest/api/singleNucleotidePolymorphisms/%s/associations", snp)
  
  r <- GET(url)
  if(status_code(r) == 200) {
    data <- fromJSON(content(r, "text", encoding="UTF-8"))
    
    if("_embedded" %in% names(data) && "associations" %in% names(data$`_embedded`)) {
      assocs <- data$`_embedded`$associations
      traits <- sapply(assocs$diseaseTrait, function(x) if(is.data.frame(x)) x$trait[1] else NA)
      pvalues <- assocs$pvalue
      
      df <- data.frame(SNP = snp, Trait = traits, P_value = pvalues, stringsAsFactors = FALSE)
      df_myopia <- df[grepl("myopia|refractive|diopter|spherical", df$Trait, ignore.case=TRUE), ]
      
      if(nrow(df_myopia) > 0) {
        cat(sprintf("  [SUCCESS] Found %d Myopia/Refractive error associations!\n", nrow(df_myopia)))
        print(df_myopia)
        results[[snp]] <- df_myopia
      } else {
        cat("  [INFO] No myopia/refractive error associations found. (Other traits exist)\n")
      }
    } else {
      cat("  [INFO] No associations found in the GWAS Catalog for this SNP.\n")
    }
  } else {
    cat(sprintf("  [ERROR] API request failed (HTTP %d).\n", status_code(r)))
  }
}

if(length(results) > 0) {
  final_df <- do.call(rbind, results)
  write.csv(final_df, "gwas_catalog_5anchor.csv", row.names = FALSE)
  cat("\n[SUCCESS] Saved combined results to gwas_catalog_5anchor.csv\n")
} else {
  cat("\n[INFO] No myopia associations found in GWAS Catalog for the 5 SNPs.\n")
  cat("This suggests the 5 anchors might be novel findings not yet indexed under 'myopia' or 'refractive error' in the catalog.\n")
}
