# Reproducible example demonstrating the clone indexing bug
#
# Bug pattern (WRONG):
#   clone_opt = clone[which.max(p)],
#   GT_opt = GT[clone_opt],  # Uses clone VALUE as index!
#   p_opt = p[which.max(p)]
#
# Correct pattern:
#   clone_opt = clone[which.max(p)],
#   GT_opt = GT[which.max(p)],  # Uses same INDEX as clone_opt
#   p_opt = p[which.max(p)]

library(dplyr)

# Simulate clone posterior data similar to what numbat generates
# Key insight: clone IDs may not be 1, 2, 3, ... - they could be 2, 5, 8, etc.

set.seed(42)

# ============================================================================
# CASE 1: Clone IDs don't start at 1
# ============================================================================
cat("=== CASE 1: Clone IDs don't start at 1 ===\n\n")

# Simulated data for one cell with clones 2, 3, 4 (no clone 1!)
df_case1 <- data.frame(
  clone = c(2, 3, 4),
  GT = c("2+1", "1+1", "2+0"),  # Different genotypes for each clone
  p = c(0.1, 0.8, 0.1)          # Clone 3 has highest probability
)

print(df_case1)
cat("\nClone with highest probability (p=0.8): clone 3 with GT='1+1'\n\n")

# BUGGY CODE
buggy_result <- df_case1 %>%
  mutate(
    clone_opt = clone[which.max(p)],
    GT_opt_BUGGY = GT[clone_opt],  # BUG: uses clone value (3) as index
    p_opt = p[which.max(p)]
  ) %>%
  slice(1)

# CORRECT CODE  
correct_result <- df_case1 %>%
  mutate(
    clone_opt = clone[which.max(p)],
    GT_opt_CORRECT = GT[which.max(p)],  # CORRECT: uses index (2)
    p_opt = p[which.max(p)]
  ) %>%
  slice(1)

cat("Buggy result:\n")
cat(sprintf("  clone_opt = %d\n", buggy_result$clone_opt))
cat(sprintf("  GT_opt = %s  (WRONG! Got row 3's GT, which is clone 4's genotype)\n", 
            buggy_result$GT_opt_BUGGY))
cat(sprintf("  p_opt = %.1f\n\n", buggy_result$p_opt))

cat("Correct result:\n")
cat(sprintf("  clone_opt = %d\n", correct_result$clone_opt))
cat(sprintf("  GT_opt = %s  (CORRECT! Got clone 3's genotype)\n", 
            correct_result$GT_opt_CORRECT))
cat(sprintf("  p_opt = %.1f\n\n", correct_result$p_opt))

# ============================================================================
# CASE 2: Clone IDs aren't sequential
# ============================================================================
cat("=== CASE 2: Clone IDs aren't sequential ===\n\n")

# Simulated data with non-sequential clone IDs
df_case2 <- data.frame(
  clone = c(1, 5, 10),           # Non-sequential IDs
  GT = c("1+1", "2+1", "3+0"),   # Different genotypes
  p = c(0.05, 0.90, 0.05)        # Clone 5 has highest probability
)

print(df_case2)
cat("\nClone with highest probability (p=0.90): clone 5 with GT='2+1'\n\n")

# BUGGY CODE - will cause ERROR because there is no row 5!
cat("Buggy code attempts to access GT[5] but there are only 3 rows:\n")
tryCatch({
  buggy_result2 <- df_case2 %>%
    mutate(
      clone_opt = clone[which.max(p)],
      GT_opt_BUGGY = GT[clone_opt],  # BUG: tries to access GT[5]
      p_opt = p[which.max(p)]
    )
  cat(sprintf("  GT_opt = %s  (WRONG! Got NA because row 5 doesn't exist)\n\n", 
              buggy_result2$GT_opt_BUGGY[1]))
}, error = function(e) {
  cat(sprintf("  ERROR: %s\n\n", e$message))
})

# CORRECT CODE
correct_result2 <- df_case2 %>%
  mutate(
    clone_opt = clone[which.max(p)],
    GT_opt_CORRECT = GT[which.max(p)],  # CORRECT: uses index (2)
    p_opt = p[which.max(p)]
  ) %>%
  slice(1)

cat("Correct result:\n")
cat(sprintf("  clone_opt = %d\n", correct_result2$clone_opt))
cat(sprintf("  GT_opt = %s  (CORRECT!)\n", correct_result2$GT_opt_CORRECT))
cat(sprintf("  p_opt = %.2f\n\n", correct_result2$p_opt))

# ============================================================================
# CASE 3: Rows sorted differently than clone ID order
# ============================================================================
cat("=== CASE 3: Rows not sorted by clone ID ===\n\n")

# Data where rows are NOT sorted by clone ID
df_case3 <- data.frame(
  clone = c(3, 1, 2),            # Unsorted clone IDs
  GT = c("3+0", "1+1", "2+1"),   # GT values in same row order
  p = c(0.1, 0.7, 0.2)           # Clone 1 (row 2) has highest probability
)

print(df_case3)
cat("\nClone with highest probability (p=0.7): clone 1 (in row 2) with GT='1+1'\n\n")

# BUGGY CODE
buggy_result3 <- df_case3 %>%
  mutate(
    clone_opt = clone[which.max(p)],
    GT_opt_BUGGY = GT[clone_opt],  # BUG: accesses GT[1] (row 1)
    p_opt = p[which.max(p)]
  ) %>%
  slice(1)

# CORRECT CODE
correct_result3 <- df_case3 %>%
  mutate(
    clone_opt = clone[which.max(p)],
    GT_opt_CORRECT = GT[which.max(p)],  # CORRECT: accesses GT[2] (row 2)
    p_opt = p[which.max(p)]
  ) %>%
  slice(1)

cat("Buggy result:\n")
cat(sprintf("  clone_opt = %d\n", buggy_result3$clone_opt))
cat(sprintf("  GT_opt = %s  (WRONG! Got row 1's GT which is clone 3's genotype)\n", 
            buggy_result3$GT_opt_BUGGY))
cat(sprintf("  p_opt = %.1f\n\n", buggy_result3$p_opt))

cat("Correct result:\n")
cat(sprintf("  clone_opt = %d\n", correct_result3$clone_opt))
cat(sprintf("  GT_opt = %s  (CORRECT! Got clone 1's genotype)\n", 
            correct_result3$GT_opt_CORRECT))
cat(sprintf("  p_opt = %.1f\n\n", correct_result3$p_opt))

# ============================================================================
# SUMMARY
# ============================================================================
cat("=== SUMMARY ===\n\n")
cat("The bug occurs because:\n")
cat("  - clone[which.max(p)] returns the CLONE ID/VALUE (e.g., 3, 5, 10)\n")
cat("  - GT[clone_opt] uses that VALUE as a ROW INDEX\n")
cat("  - This only works when clone IDs happen to equal row positions\n\n")
cat("The fix is simple: use the same index for both:\n")
cat("  clone_opt = clone[which.max(p)]  # Gets the clone VALUE\n")
cat("  GT_opt = GT[which.max(p)]        # Uses the same INDEX\n")
cat("  p_opt = p[which.max(p)]          # Uses the same INDEX\n")
