# ===== Stage 1, Task 1.2 FIX v2: Case fix + PanelB raw numeric =====

library(data.table)

ROOT  <- "C:/Projectbulid/Myopia"
DATA  <- file.path(ROOT, "CP6_assembly/data")
PATHY <- file.path(ROOT, "pathy")

# 1. Load existing suppl table
suppl <- fread(file.path(PATHY, "Stage1_QC", "Suppl_TableS_full_denominator.csv"))
cat(sprintf("Current rows: %d\n", nrow(suppl)))

# 2. PanelA - case fix (Gene not gene)
panelA <- fread(file.path(DATA, "17_Table2_PanelA_UVMR.csv"))
cat("\n===== PanelA full content (8-gene UVMR) =====\n")
print(panelA)

# 3. PanelB - TGFB1 validation
panelB <- fread(file.path(DATA, "17_Table2_PanelB_TGFB1.csv"))
cat("\n===== PanelB full content (TGFB1 validation) =====\n")
print(panelB)

# 4. Check master_numbers_v3 for TGFB1
m <- fread(file.path(DATA, "26_master_numbers_v3.csv"))
cat("\n===== 26_master_numbers_v3.csv TGFB1 entries =====\n")
tgfb1_rows <- m[grepl("TGFB1", Field, ignore.case = TRUE)]
print(tgfb1_rows)

cat("\n===== ===== =====\n")
cat("Above output gives us the verified TGFB1 numbers. Stop here.\n")
cat("Next step (separate run): construct TGFB1 row with confirmed values.\n")
