#' @title missing generation method by Lazar et al. 2016
#' @name genMiss_Lazar
genMiss_Lazar <- function(X, mr = 0.3, mnar = 0.25, seed = 42) {
  set.seed(seed)
  df <- as.data.frame(X) %>% rownames_to_column("feature")
  long_data <- df %>% pivot_longer(-feature, names_to = "sample", values_to = "value")
  mask <- complete.cases(long_data)
  N_mnar <- as.integer(sum(mask) * mr * mnar)
  N_mar <- as.integer(sum(mask) * mr * (1 - mnar))

  # MNAR
  mu <- qnorm(mr, mean = mean(long_data$value, na.rm = TRUE), sd = sd(long_data$value, na.rm = TRUE))
  sd <- 0.3 * sd(long_data$value, na.rm = TRUE)
  threshold_vec <- rnorm(nrow(long_data), mean = mu, sd = sd)
  mnar_vec <- (long_data$value < threshold_vec) %>% ifelse(is.na(.), FALSE, .)
  if (sum(mnar_vec) > N_mnar) {
    mnar_index <- sample(rownames(long_data)[mnar_vec], N_mnar)
  } else {
    mnar_index <- rownames(long_data)[mnar_vec]
  }
  mnar_mask <- mutate(long_data, value = rownames(long_data) %in% mnar_index) %>%
    pivot_wider(names_from = "sample", values_from = "value") %>%
    column_to_rownames("feature") %>%
    as.matrix()

  # MAR
  mar_index <- sample(rownames(long_data)[!(rownames(long_data) %in% mnar_index) & mask], N_mar)
  mar_mask <- mutate(long_data, value = rownames(long_data) %in% mar_index) %>%
    pivot_wider(names_from = "sample", values_from = "value") %>%
    column_to_rownames("feature") %>%
    as.matrix()

  # total missing
  wide_data <- pivot_wider(long_data, names_from = "sample", values_from = "value") %>%
    column_to_rownames("feature")
  wide_data[mnar_mask | mar_mask] <- NA
  return(list(data = wide_data, mnar_mask = mnar_mask, mar_mask = mar_mask))
}




#' @title Calculate rmsd between imputed and true values
#' @name calcRMSD
calcRMSD <- function(x1, x2) {
  sqrt(sum((x1 - x2)^2) / length(x1))
}




#' @title BPCA imputation
#' @name bpcaImpute
bpcaImpute <- function(X, nPCs = NULL, transpose = FALSE, seed = NULL) {
  if (transpose) X <- t(X)
  if (is.null(nPCs)) nPCs <- ncol(X) - 1

  resBPCA <- pcaMethods::pca(X, method = "bpca", nPcs = nPCs, verbose = FALSE, seed = seed)

  if (transpose) {
    return(t(pcaMethods::completeObs(resBPCA)))
  } else {
    return(pcaMethods::completeObs(resBPCA))
  }
}




#' @title MOFA2 imputation
#' @name mofaImpute
mofaImpute <- function(X, nFac = NULL, drop_factor_threshold = -1, seed = 42) {
  mofaData <- MultiAssayExperiment::MultiAssayExperiment(
    experiments = list(X = X)
  )
  MOFAobject <- MOFA2::create_mofa_from_MultiAssayExperiment(mofaData)

  if (!is.null(nFac)) {
    modelOpt <- MOFA2::get_default_model_options(MOFAobject)
    modelOpt$num_factors <- nFac
  } else {
    modelOpt <- NULL
  }

  if (drop_factor_threshold > 0 | !is.null(seed)) {
    trainOpt <- MOFA2::get_default_training_options(MOFAobject)
    trainOpt$drop_factor_threshold <- drop_factor_threshold
    trainOpt$seed <- seed
  } else {
    trainOpt <- NULL
  }

  MOFAobject <- MOFA2::prepare_mofa(MOFAobject, model_options = modelOpt, training_options = trainOpt)
  MOFAres <- MOFA2::run_mofa(MOFAobject, use_basilisk = TRUE)
  objImpute <- MOFA2::impute(MOFAres, views = "X")
  X_impute <- MOFA2::get_imputed_data(objImpute, views = "X")
  if (drop_factor_threshold > 0) {
    return(list(X_impute[[1]][[1]], objImpute@dimensions$K))
  } else {
    return(X_impute[[1]][[1]])
  }
}




#' @title Feature-wise imputation
#' @name meanImpute
meanImpute <- function(X) {
  row_mean <- rowMeans(X, na.rm = TRUE)
  mean_mat <- matrix(rep(row_mean, ncol(X)), nrow = nrow(X), ncol = ncol(X))
  X_imp <- X
  X_imp[is.na(X_imp)] <- mean_mat[is.na(X_imp)]
  return(X_imp)
}




#' @title Plot protein-wise errors in terms of overestimation and underestimation with the one-on-one method comparison
#' @name proteinErr_boxplot
proteinErr_boxplot <- function(impute1, impute2, name1, name2, X_ground, missMat, sep = "rank", ylim = c(-5,5)){
  X_true <- X_ground
  X_true[!missMat] <- NA

  proteinErr_df <- tibble(
    impute1 = impute1[missMat] - X_true[missMat],
    impute2 = impute2[missMat] - X_true[missMat],
    Abundance = X_true[missMat]
  ) %>% setNames(c(name1, name2, "Abundance"))

  if (sep == "abundance"){
    min_max <- c(as.integer(min(X_true, na.rm = TRUE)), as.integer(max(X_true, na.rm = TRUE) + 1))
    bins <- seq(min_max[1], min_max[2], 1)
    group_tags <- cut(proteinErr_df$Abundance, breaks = bins, include.lowest = TRUE, right = FALSE)
    proteinErr_df$protGroup <- group_tags

    n_prots <- proteinErr_df$protGroup %>%
      table() %>%
      as.data.frame() %>%
      setNames(c("protGroup", "n_prots")) %>%
      mutate(protGroup = as.factor(protGroup))
    protNames <- left_join(proteinErr_df, n_prots)  %>%
      mutate(protNames = paste0(protGroup, " q=", (round(n_prots/nrow(.), 4) * 100), "% ")) %>%
      select(c("protGroup", "protNames")) %>%
      unique()
    proteinErr_df <- protNames %>%
      mutate(protNames = factor(protNames, levels = column_to_rownames(., "protGroup")[levels(group_tags), ])) %>%
      left_join(proteinErr_df, .)
  } else if (sep == "rank"){
    bins <- seq(0, 1, 0.1)
    group_tags <- cut(percent_rank(proteinErr_df$Abundance), breaks = bins, include.lowest = TRUE, right = FALSE)
    proteinErr_df$protNames <- group_tags
  }

  proteinErr_df %>%
    select(c(name1, name2, protNames)) %>%
    pivot_longer(-protNames, names_to = "Method", values_to = "Differences") %>%
    mutate(Estimation = factor(ifelse(Differences > 0, "Overestimation", "Underestimation"))) %>%
    ggplot(aes(x = protNames, y = Differences, fill = Method)) +
    geom_boxplot(outlier.size = 0.1, outlier.shape = NA) +
    facet_wrap(~Estimation, nrow = 1) +
    theme_bw() +
    theme(
      axis.text.x = element_text(size = 10, angle = 90, hjust = 1),
      axis.text.y = element_text(size = 14),
      axis.title.y = element_text(size = 14, face = "bold"),
      axis.title.x = element_text(size = 14, face = "bold"),
      legend.title = element_blank(),
      legend.text = element_text(size = 14),
      legend.position = "right",
      strip.text = element_text(size = 14)
    ) +
    scale_fill_manual(values = c("msBayesImpute" = "#D51317FF", "PIMMS" = "#31B7BCFF")) +
    # scale_color_manual(values = c("Underestimation" = "blue", "Overestimation" = "darkred")) +
    xlab(sep) +
    ylim(ylim)
}

#' @title Calculate the error of sample medians between imputed and true data
#' @name calcInterDiff
calcInterDiff <- function(impData, refData){
  refData <- refData[rownames(impData), ]
  missMat <- is.na(refData)
  impData[missMat] <- NA
  res <- apply(impData, 2, median, na.rm = TRUE) - apply(refData, 2, median, na.rm = TRUE)
  return(res)
}
