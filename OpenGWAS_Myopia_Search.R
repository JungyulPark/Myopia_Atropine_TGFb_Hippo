library(ieugwasr)
ao <- available_outcomes()

cat("\n--- 1. CREAM/Tedja ---\n")
print(ao[grep("CREAM|Tedja|GCST00608", paste(ao$author, ao$id, ao$trait, sep=";"), 
              ignore.case=TRUE), c("id", "trait", "author", "sample_size")])

cat("\n--- 2. Refractive error / myopia non-UKB ---\n")
myopia_outcomes <- ao[grep("myopia|refractive", ao$trait, ignore.case=TRUE), ]
non_ukb_myopia <- myopia_outcomes[!grepl("ukb-|UK Biobank", paste(myopia_outcomes$id, 
                                                                   myopia_outcomes$consortium)), ]
print(non_ukb_myopia[, c("id", "trait", "sample_size", "consortium")])

cat("\n--- 3. FinnGen myopia ---\n")
finngen <- ao[grep("finngen", ao$id, ignore.case=TRUE), ]
print(finngen[grep("myopia|refraction", finngen$trait, ignore.case=TRUE), 
              c("id", "trait", "sample_size")])

cat("\n--- 4. BBJ ---\n")
bbj <- ao[grep("bbj-", ao$id, ignore.case=TRUE), ]
print(bbj[grep("myopia|refraction|eye", bbj$trait, ignore.case=TRUE), 
          c("id", "trait", "sample_size")])
