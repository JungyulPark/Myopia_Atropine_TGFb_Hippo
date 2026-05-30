cat("--- Myopia Folder ---\n")
print(list.files(path = "C:/Projectbulid/Myopia", pattern = "CREAM|Tedja|refractive", recursive = TRUE, ignore.case = TRUE))

cat("\n--- Pathy Folder ---\n")
print(list.files(path = "C:/Projectbulid/Myopia/pathy", recursive = TRUE)[1:50])
