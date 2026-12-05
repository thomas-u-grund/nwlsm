# Reference AUC of pROC for the check of the cross-validation score of nwlsmselect, cv(): Rscript dev/ref_auc.R (pairs of score and outcome in dev/ref/auc_pairs.csv)
suppressMessages(library(pROC)); d <- read.csv("dev/ref/auc_pairs.csv")
cat(sprintf("%.12f\n", as.numeric(auc(roc(d$y, d$p, quiet = TRUE, direction = "<")))))
