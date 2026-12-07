suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(sf)
  library(sae)
})

set.seed(42)

DIRECT_PATH <- "data/processed/direct_estimates_dept.csv"
NDVI_PATH <- "data/processed/ndvi_dept.csv"
# Out-of-fold predictions from the cross-validation by department: each cluster is
# predicted by a model that never saw its department. The file used until 2026-12-07
# came from a model retrained on all 476 clusters and applied to the same clusters,
# so the covariate already contained the outcome.
CNN_PATH <- "outputs/tables/cnn_predictions.csv"
ADM2_PATH <- "data/raw/ner_admin2.shp"
CLUSTERS_PATH <- "data/processed/clusters_gps.csv"
OUT_RESULTS <- "outputs/tables/fh_results_comparison.csv"
OUT_DETAILS <- "outputs/tables/fh_results_details.csv"
OUT_FIG_DIR <- "outputs/figures"

dir.create(OUT_FIG_DIR, showWarnings = FALSE, recursive = TRUE)

# 1. Charger les donnees
cat("=== 1. Chargement des donnees ===\n")
direct <- read.csv(DIRECT_PATH, stringsAsFactors = FALSE)

# NDVI
ndvi <- NULL
if (file.exists(NDVI_PATH)) {
  ndvi <- read.csv(NDVI_PATH, stringsAsFactors = FALSE)
  cat("NDVI charge :", nrow(ndvi), "departements\n")
} else {
  cat("NDVI non trouve\n")
}

# CNN predictions
cnn_cluster <- NULL
if (file.exists(CNN_PATH)) {
  cnn_cluster <- read.csv(CNN_PATH, stringsAsFactors = FALSE)
  cat("Predictions CNN chargees :", nrow(cnn_cluster), "clusters\n")
} else {
  cat("Predictions CNN non trouvees\n")
}

admin2 <- sf::st_read(ADM2_PATH, quiet = TRUE) %>%
  mutate(dept_id = adm2_pcode)

clusters <- read.csv(CLUSTERS_PATH, stringsAsFactors = FALSE)

# 2. Agregation CNN par departement
cat("\n=== 2. Agregation CNN par departement ===\n")
cnn_dept <- NULL
if (!is.null(cnn_cluster)) {
  cnn_dept <- clusters %>%
    dplyr::select(cluster, dept_id) %>%
    distinct() %>%
    inner_join(cnn_cluster, by = "cluster") %>%
    group_by(dept_id) %>%
    summarise(
      cnn_score = mean(wealth_pred, na.rm = TRUE),
      cnn_n     = n(),
      .groups   = "drop"
    )
  cat("CNN agrege :", nrow(cnn_dept), "departements\n")
}

# 3. Fusion
cat("\n=== 3. Fusion des tables ===\n")
sae <- direct %>%
  left_join(ndvi[, c("dept_id", "ndvi_mean")], by = "dept_id")

if (!is.null(cnn_dept)) {
  sae <- sae %>% left_join(cnn_dept, by = "dept_id")
}

# Remplacer NA par la moyenne
sae$ndvi_mean[is.na(sae$ndvi_mean)] <- mean(sae$ndvi_mean, na.rm = TRUE)
if (!is.null(cnn_dept)) {
  sae$cnn_score[is.na(sae$cnn_score)] <- mean(sae$cnn_score, na.rm = TRUE)
} else {
  sae$cnn_score <- 0
}

cat("Table SAE fusionnee :", nrow(sae), "departements\n")

# A department with one cluster, or where every sampled household is poor (or none
# is), has a sampling variance of zero. Fay-Herriot would then treat its direct
# estimate as exact, which it is not. These departments are reported, not modelled.
not_estimable <- sae %>% filter(n_clusters < 2 | psi == 0)
cat("Departements exclus (1 cluster ou variance nulle) :", nrow(not_estimable), "\n")
# No estimate is written for them: with a single cluster, it would be one DHS cluster's value.
not_estimable$reason <- ifelse(not_estimable$n_clusters < 2, "one cluster", "zero sampling variance")
write.csv(not_estimable[, c("dept_id", "dept_name", "n_clusters", "reason")],
          "outputs/tables/fh_not_estimable.csv", row.names = FALSE)
sae <- sae %>% filter(n_clusters >= 2, psi > 0)

# Flag departements a 1 seul cluster
sae$flag_1cluster <- ifelse(sae$n_clusters == 1, 1, 0)
cat("Departements avec 1 cluster :", sum(sae$flag_1cluster), "/", nrow(sae), "\n")

# Matrice de correlation entre les predicteurs
cat("\n=== Matrice de correlation (predicteurs) ===\n")
cor_vars <- sae %>% dplyr::select(urban_pct, ndvi_mean, cnn_score) %>% na.omit()
cor_matrix <- cor(cor_vars)
print(round(cor_matrix, 3))

# 4. Modeles FH
cat("\n=== 4. Ajustement des modeles FH ===\n")

fit_model <- function(formula, label) {
  tryCatch({
    fit <- sae::eblupFH(
      formula = formula,
      vardir = psi,
      data = sae,
      method = "REML"
    )
    mse <- sae::mseFH(
      formula = formula,
      vardir = psi,
      data = sae,
      method = "REML"
    )

    sigma2_v <- as.numeric(fit$fit$refvar)
    eblup <- as.numeric(fit$eblup)
    se_eblup <- sqrt(as.numeric(mse$mse))
    gamma_vals <- sigma2_v / (sigma2_v + sae$psi)
    gamma_vals <- pmin(pmax(gamma_vals, 0), 1)

    aic <- as.numeric(fit$fit$goodness["AIC"])
    bic <- as.numeric(fit$fit$goodness["BIC"])

    cv_eblup <- 100 * se_eblup / abs(eblup)

    cat(sprintf("  %s : sigma2_v=%.4f, AIC=%.1f, BIC=%.1f, gamma_moyen=%.3f, CV median=%.1f%%\n",
                label, sigma2_v, aic, bic, mean(gamma_vals), median(cv_eblup, na.rm = TRUE)))

    list(
      label = label,
      formula = formula,
      sigma2_v = sigma2_v,
      aic = aic,
      bic = bic,
      gamma_mean = mean(gamma_vals),
      eblup = eblup,
      se_eblup = se_eblup,
      gamma = gamma_vals,
      cv_eblup = cv_eblup,
      resid = sae$direct_mean - eblup
    )
  }, error = function(e) {
    cat(sprintf("  %s : ECHEC (%s)\n", label, e$message))
    NULL
  })
}

# Definir tous les modeles
models <- list()

models[[1]] <- fit_model(direct_mean ~ 1, "FH-0 (moyenne seule)")
models[[2]] <- fit_model(direct_mean ~ urban_pct, "FH-1 (urban_pct)")
models[[3]] <- fit_model(direct_mean ~ urban_pct + ndvi_mean, "FH-1b (urban_pct + ndvi)")

if (!is.null(cnn_dept) && any(sae$cnn_score != 0)) {
  models[[4]] <- fit_model(direct_mean ~ urban_pct + cnn_score, "FH-1c (urban_pct + cnn)")
  models[[5]] <- fit_model(
    direct_mean ~ urban_pct + ndvi_mean + cnn_score,
    "FH-2 (urban_pct + ndvi + cnn)"
  )
} else {
  models[[4]] <- fit_model(direct_mean ~ urban_pct + ndvi_mean, "FH-2 (urban_pct + ndvi)")
}

models <- Filter(Negate(is.null), models)

# 5. Bootstrap IC pour le CV du meilleur modele
cat("\n=== 5. Bootstrap IC pour le CV ===\n")
cv_means <- sapply(models, function(m) median(m$cv_eblup, na.rm = TRUE))
best_idx <- which.min(cv_means)
best_formula <- models[[best_idx]]$formula
cat(sprintf("Meilleur modele : %s (CV = %.1f%%)\n", models[[best_idx]]$label, cv_means[best_idx]))
n_boot <- 1000
boot_cv <- numeric(n_boot)

for (b in 1:n_boot) {
  idx <- sample(nrow(sae), replace = TRUE)
  boot_data <- sae[idx, ]
  boot_cv[b] <- tryCatch({
    fit <- sae::eblupFH(
      formula = best_formula,
      vardir = psi,
      data = boot_data,
      method = "REML"
    )
    mse <- sae::mseFH(
      formula = best_formula,
      vardir = psi,
      data = boot_data,
      method = "REML"
    )
    eblup <- as.numeric(fit$eblup)
    se <- sqrt(as.numeric(mse$mse))
    median(100 * se / abs(eblup), na.rm = TRUE)
  }, error = function(e) NA)
}

boot_cv <- na.omit(boot_cv)
cv_ci <- quantile(boot_cv, probs = c(0.025, 0.975), na.rm = TRUE)
cat(sprintf("Bootstrap (%d iterations) :\n", length(boot_cv)))
cat(sprintf("  CV median = %.1f%%\n", median(boot_cv)))
cat(sprintf("  IC 95%%  = [%.1f%%, %.1f%%]\n", cv_ci[1], cv_ci[2]))

# 6. Tableau comparatif
cat("\n=== 6. Tableau comparatif ===\n")
comparison <- do.call(rbind, lapply(models, function(m) {
  data.frame(
    modele = m$label,
    sigma2_v = round(m$sigma2_v, 4),
    AIC = round(m$aic, 1),
    BIC = round(m$bic, 1),
    gamma_moyen = round(m$gamma_mean, 3),
    cv_median_eblup = round(median(m$cv_eblup, na.rm = TRUE), 1),
    stringsAsFactors = FALSE
  )
}))
# Ajouter l'IC du bootstrap au meilleur modele
comparison$cv_ic_bas <- NA
comparison$cv_ic_haut <- NA
comparison$cv_ic_bas[best_idx] <- round(cv_ci[1], 1)
comparison$cv_ic_haut[best_idx] <- round(cv_ci[2], 1)

print(comparison)
write.csv(comparison, OUT_RESULTS, row.names = FALSE)

# 7. Tableau detaille du meilleur modele
cat("\n=== 7. Meilleur modele : details par departement ===\n")
best <- models[[best_idx]]
results_dept <- sae %>%
  mutate(
    eblup    = best$eblup,
    se_eblup = best$se_eblup,
    gamma    = best$gamma,
    cv_eblup = 100 * se_eblup / abs(eblup),
    cv_gain  = cv_direct - cv_eblup,
    resid    = best$resid
  ) %>%
  dplyr::select(dept_id, dept_name, n_clusters, flag_1cluster,
                urban_pct, ndvi_mean,
                direct_mean, eblup, se_direct, se_eblup,
                cv_direct, cv_eblup, gamma, cv_gain, resid) %>%
  arrange(desc(cv_gain))

print(head(results_dept, 15))
write.csv(results_dept, OUT_DETAILS, row.names = FALSE)

# 8. Diagnostics
cat("\n=== 8. Diagnostics ===\n")

# QQ-plot des residus standardises
resid_std <- scale(best$resid)
df_qq <- data.frame(
  theoretical = qnorm(ppoints(length(resid_std))),
  sample = sort(resid_std)
)
p_qq <- ggplot(df_qq, aes(x = theoretical, y = sample)) +
  geom_point(color = "#1f77b4", size = 2.5) +
  geom_abline(intercept = 0, slope = 1, color = "red", linetype = "dashed") +
  labs(title = paste0("Q-Q plot of standardized residuals (", best$label, ")"),
       x = "Theoretical quantiles (normal)",
       y = "Standardized residuals") +
  theme_bw()
ggsave(file.path(OUT_FIG_DIR, "diag_qqplot.png"), p_qq, width = 6, height = 5, dpi = 200)
cat("  Q-Q plot : outputs/figures/diag_qqplot.png\n")

# Residus vs valeurs ajustees
df_resid <- data.frame(
  fitted = best$eblup,
  resid = best$resid
)
p_resid <- ggplot(df_resid, aes(x = fitted, y = resid)) +
  geom_point(size = 2.5, alpha = 0.7, color = "#1f77b4") +
  geom_hline(yintercept = 0, linetype = "dashed", color = "red") +
  labs(title = paste0("Residuals vs fitted values (", best$label, ")"),
       x = "Fitted values (EBLUP)",
       y = "Residuals") +
  theme_bw()
ggsave(file.path(OUT_FIG_DIR, "diag_resid_fitted.png"), p_resid, width = 6, height = 5, dpi = 200)
cat("  Residus vs fitted : outputs/figures/diag_resid_fitted.png\n")

# 8b. Analyse de sensibilite : retirer Arlit
cat("\n=== 8b. Analyse de sensibilite : retirer Arlit ===\n")
arlit_dept <- sae %>% filter(grepl("Arlit", dept_name, ignore.case = TRUE))
if (nrow(arlit_dept) > 0) {
  cat("Departement identifie :", arlit_dept$dept_name, "(", arlit_dept$dept_id, ")\n")
  cat("  Direct estimate :", round(arlit_dept$direct_mean, 3), "\n")
  cat("  EBLUP (FH-1c)   :", round(results_dept$eblup[results_dept$dept_id == arlit_dept$dept_id], 3), "\n")
  resid_arlit <- results_dept$resid[results_dept$dept_id == arlit_dept$dept_id]
  cat("  Resid standardise:", round(resid_arlit / sd(best$resid), 2), "\n")
  cat("  Gamma           :", round(results_dept$gamma[results_dept$dept_id == arlit_dept$dept_id], 3), "\n\n")

  # Re-estimer FH-1c sans Arlit
  sae_save <- sae
  sae <- sae %>% filter(dept_id != arlit_dept$dept_id)

  m_no_arlit <- fit_model(direct_mean ~ urban_pct + cnn_score, "FH-1c (sans Arlit)")

  cat("CV FH-1c (avec Arlit)   :", round(median(best$cv_eblup, na.rm = TRUE), 1), "%\n")
  cat("CV FH-1c (sans Arlit)   :", round(median(m_no_arlit$cv_eblup, na.rm = TRUE), 1), "%\n")
  cat("sigma2_v (avec)         :", round(best$sigma2_v, 4), "\n")
  cat("sigma2_v (sans)         :", round(m_no_arlit$sigma2_v, 4), "\n")
  cat("Shapiro-Wilk p (avec)   :", round(shapiro.test(best$resid)$p.value, 4), "\n")
  cat("Shapiro-Wilk p (sans)   :", round(shapiro.test(m_no_arlit$resid)$p.value, 4), "\n")

  # Retablir
  sae <- sae_save
  rm(sae_save)
}

# 9. Figures existantes (cartes, comparaison)
cat("\n=== 9. Figures ===\n")

# Both maps share one style. White means no estimate, said on the figure itself so the
# map reads without the README.
poverty_map <- function(data, subtitle) {
  ggplot(data) +
    geom_sf(aes(fill = value), color = "grey65", linewidth = 0.15) +
    scale_fill_gradient(low = "#E3EEF7", high = "#0B5C93", limits = c(0, 1),
                        labels = scales::percent, name = "Poor households",
                        na.value = "white") +
    labs(title = "Poverty rate by department, Niger 2012",
         subtitle = paste0(subtitle, ", ", sum(!is.na(data$value)), " departments"),
         caption = paste("White: not estimated. Poor: two poorest national wealth quintiles.",
                         "Source: DHS Niger 2012; boundaries OCHA COD-AB.", sep = "\n")) +
    theme_void(base_size = 12) +
    theme(legend.position = "bottom", legend.key.width = unit(2.5, "cm"),
          plot.caption = element_text(hjust = 0, colour = "grey30"),
          plot.margin = margin(10, 10, 10, 10))
}

# Departments with one cluster stay white: their value would be that single cluster's.
cat("  Carte directe...\n")
admin2_direct <- admin2 %>%
  left_join(direct %>% filter(n_clusters >= 2) %>% dplyr::select(dept_id, value = direct_mean), by = "dept_id")
ggsave(file.path(OUT_FIG_DIR, "carte_poverty_direct.png"),
       poverty_map(admin2_direct, "Survey alone (direct estimate)"),
       width = 8, height = 7, dpi = 300, bg = "white")

cat("  Carte EBLUP...\n")
covariates <- sub("^FH-[0-9a-z]+ \\((.*)\\)$", "\\1", best$label)
covariates <- gsub(" \\+ ", ", ", covariates)
covariates <- gsub("urban_pct", "urban share", gsub("cnn", "satellite score", gsub("ndvi", "NDVI", covariates)))
admin2_eblup <- admin2 %>%
  left_join(sae %>% mutate(value = best$eblup) %>% dplyr::select(dept_id, value), by = "dept_id")
ggsave(file.path(OUT_FIG_DIR, "carte_poverty_eblup.png"),
       poverty_map(admin2_eblup, paste0("Fay-Herriot model (", covariates, ")")),
       width = 8, height = 7, dpi = 300, bg = "white")

# Comparaison des CV entre modeles
cat("  Comparaison des CV...\n")
cv_data <- do.call(rbind, lapply(models, function(m) {
  data.frame(
    modele = m$label,
    cv = m$cv_eblup,
    dept_id = sae$dept_id,
    stringsAsFactors = FALSE
  )
}))
cv_summary <- cv_data %>%
  group_by(modele) %>%
  summarise(cv_moyen = mean(cv, na.rm = TRUE), .groups = "drop")

p3 <- ggplot(cv_summary, aes(x = modele, y = cv_moyen, fill = modele)) +
  geom_col(alpha = 0.8, width = 0.6) +
  geom_text(aes(label = sprintf("%.1f%%", cv_moyen)), vjust = -0.5, size = 3.5) +
  scale_fill_brewer(palette = "Set2") +
  labs(title = "Mean CV comparison across models",
       subtitle = "CV = SE / |mean| * 100",
       x = "", y = "Mean CV (%)") +
  theme_bw() +
  theme(legend.position = "none",
        axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(file.path(OUT_FIG_DIR, "comparaison_modeles.png"), p3,
       width = 8, height = 5, dpi = 200)

# Gamma vs nombre de clusters
cat("  Gamma vs taille...\n")
gamma_data <- data.frame(
  n_clusters = sae$n_clusters,
  gamma = best$gamma,
  dept_name = sae$dept_name
)

p4 <- ggplot(gamma_data, aes(x = n_clusters, y = gamma)) +
  geom_point(size = 2.5, alpha = 0.7, color = "#1f77b4") +
  geom_hline(yintercept = 0.5, linetype = "dashed", color = "#d62728", alpha = 0.5) +
  geom_smooth(method = "loess", se = FALSE, color = "#2ca02c", linewidth = 0.8) +
  labs(title = "Shrinkage factor gamma vs number of clusters",
       subtitle = "gamma close to 1 = trust in direct estimate",
       x = "Number of clusters per department",
       y = expression(gamma[i])) +
  theme_bw()
ggsave(file.path(OUT_FIG_DIR, "shrinkage_vs_taille.png"), p4,
       width = 7, height = 5, dpi = 200)

cat("\nTermine.\n")
cat("Resultats :", OUT_RESULTS, "\n")
cat("Details   :", OUT_DETAILS, "\n")
cat("Figures   :", OUT_FIG_DIR, "/*.png\n")
