options(repos = c(CRAN = "https://cloud.r-project.org"))
if (!requireNamespace("babelgene", quietly = TRUE)) {
  install.packages("babelgene", quiet = TRUE)
}
ok <- requireNamespace("babelgene", quietly = TRUE)
cat("babelgene:", ok, "\n")
if (ok) {
  library(babelgene)
  m <- orthologs(genes = c("Car1","Car2","Car4","Car9","Car12"), species = "rat", human = FALSE)
  print(m[, c("human_symbol","rat_symbol","support_n")])
}
