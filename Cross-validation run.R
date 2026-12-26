
library(readr); library(dplyr); library(tidyr)

source("cwm_mcem_general.R")   # model code (cwm_em, compute_zig, ...)
source("cv_cwm.R")               # cross-validation code

data = read_tsv("clinical_data.tsv")

X = as.matrix(data %>% dplyr::select(
  "Diagnosis Age", "Aneuploidy Score", "Buffa Hypoxia Score",
  "Fraction Genome Altered", "MSI MANTIS Score", "MSIsensor Score",
  "Mutation Count", "Tumor Break Load", "TMB (nonsynonymous)",
  "Winter Hypoxia Score"))
colnames(X) = paste0("x", 1:10)
X = scale(X)

Y = data %>%
  dplyr::select(time = `Overall Survival (Months)`) %>%
  mutate(
    delta = ifelse(data$`Overall Survival Status` == "0:LIVING", 0, 1),
    G = case_when(data$`Person Neoplasm Cancer Status` == "With Tumor"  ~ 1,
                  data$`Person Neoplasm Cancer Status` == "Tumor Free"  ~ 2,
                  TRUE ~ 3),
    X_obs = X) %>%
  filter(!is.na(time))                       # patients without survival time

lab_d = Y %>% filter(G < 3)                  # recorded tumour status
unl_d = Y %>% filter(G == 3)                 # unrecorded tumour status

# cross-validation ---------------------------
cv = cv_cwm(U = sqrt(lab_d$time), delta = lab_d$delta, X = lab_d$X_obs,
            lab = lab_d$G, K = 5, repeats = 20, G = 2, cens_type = "right",
            pos_label = 1,          # 1 = With Tumor
            ncores = 4, seed = 2026)

print(cv$fit_info)                  # failures / convergence / iterations
print(t(cv$summary), digits = 3)    # mean and SD over the repeats
write.csv(cv$folds,   "cv_fold_results.csv",  row.names = FALSE)
write.csv(cv$summary, "cv_summary.csv",       row.names = FALSE)

# final fit on all labelled patients, assign unlabelled ones ----------
fin = assign_new(U = sqrt(lab_d$time), delta = lab_d$delta, X = lab_d$X_obs,
                 lab = lab_d$G,
                 U_new = log(unl_d$time), delta_new = unl_d$delta,
                 X_new = unl_d$X_obs, G = 2, cens_type = "right", pos_label = 1)
fin$map; fin$train_MCR; fin$assignment; fin$mean_max_posterior

# how different are labelled and unlabelled patients? -----------------
rbind(describe_group(log(lab_d$time), lab_d$delta, lab_d$X_obs, "recorded"),
      describe_group(log(unl_d$time), unl_d$delta, unl_d$X_obs, "unrecorded"))
