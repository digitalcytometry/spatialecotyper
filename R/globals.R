## Column names used inside dplyr / ggplot2 calls (non-standard evaluation).
## Declaring them silences R CMD check's "no visible binding for global
## variable" notes; it does not change any behaviour.
utils::globalVariables(c(
  "CID", "CellType", "Cophenetic", "Frac", "Fracs", "Gene", "InitSE", "K",
  "SE", "Sample", "SpotID", "X", "Y", "Zscore", "frac", "group.by", "tmp"
))
