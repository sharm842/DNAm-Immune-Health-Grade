# End-to-end synthetic smoke test; no participant data.
library(data.table)
library(FlowSorted.Blood.EPIC)

workflow <- normalizePath("DNAm_IHG_workflow.R")
test_dir <- tempfile("ihg-test-")
dir.create(test_dir)
setwd(test_dir)

data("IDOLOptimizedCpGs.compTable", package = "FlowSorted.Blood.EPIC")
ref <- as.matrix(IDOLOptimizedCpGs.compTable)
weights <- rbind(
  S001 = c(CD8T=.10, CD4T=.30, NK=.10, Bcell=.10, Mono=.10, Neu=.30),
  S002 = c(CD8T=.10, CD4T=.30, NK=.10, Bcell=.10, Mono=.10, Neu=.30),
  S003 = c(CD8T=.35, CD4T=.20, NK=.10, Bcell=.10, Mono=.10, Neu=.15),
  S004 = c(CD8T=.35, CD4T=.20, NK=.10, Bcell=.10, Mono=.10, Neu=.15),
  S005 = c(CD8T=.10, CD4T=.30, NK=.10, Bcell=.10, Mono=.10, Neu=.30)
)
weights <- weights[, colnames(ref), drop = FALSE]

# Generate methylation profiles from known synthetic cell mixtures.
beta <- ref %*% t(weights)
set.seed(42)
beta <- beta + matrix(rnorm(length(beta), sd=.0001), nrow=nrow(beta))
beta[beta < 0] <- 0
beta[beta > 1] <- 1
beta[1, 1] <- NA_real_   # partially missing CpG
beta[2, ] <- NA_real_    # fully missing CpG
fwrite(data.table(CpG=rownames(beta), beta), "beta_idol_slim.csv")

# CBC counts: shuffled order intentionally; S005 has no CBC match.
wbc <- c(6, 1.2, 8, 2)
lymph <- wbc * rowSums(weights[1:4, c("CD4T", "CD8T", "NK", "Bcell")])
cbc <- data.table(sample_id=rownames(weights)[1:4], PWBC=wbc, PALYM=lymph)
fwrite(cbc[c(3, 1, 4, 2)], "CBC_data.csv")

expected <- c("IHG-I", "IHG-II", "IHG-III", "IHG-IV", NA_character_)

check_output <- function(method, env) {
  x <- fread("IHG_DNAm_CBC_output.csv", na.strings = c("", "NA"))
  x <- x[match(rownames(weights), sample_id)]
  y <- env$merged_IHG[match(rownames(weights), sample_id)]
  print(y[, .(sample_id, CBC_per_uL, CD4_count_dnam, CD8_count_dnam, CD4CD8_ratio, IHG)])
  print(x[, .(sample_id, IHG)])
  stopifnot(nrow(x) == 5L,
            identical(as.character(y$IHG), expected),
            identical(x$sample_id, rownames(weights)),
            identical(as.character(x$IHG), expected),
            all(abs(rowSums(x[, colnames(ref), with=FALSE]) - 1) < 1e-6),
            is.na(x$CD4_count_dnam[5]),
            is.na(x$IHG[5]))
  cat("PASS:", method, "- all four IHG grades, matched IDs, missing CBC and cell fraction sums.\n")
}

# Run the original script with its default lymphocyte configuration.
e <- new.env()
source(workflow, local=e)
check_output("lymphocyte", e)

# Run the same script with only the two configuration values changed.
code <- readLines(workflow)
code <- sub('^cbc_count_col <- "PALYM"', 'cbc_count_col <- "PWBC"', code)
code <- sub('^count_source <- "lymphocyte"', 'count_source <- "wbc"', code)
e <- new.env()
source(textConnection(code), local=e)
check_output("wbc", e)
cat("All synthetic smoke tests passed.\n")
