#' @title global colors for plots
frontier_colors <- ggsci::pal_frontiers()(10)
METHOD_COLORS <- c(
  "msBayesImpute" = frontier_colors[1],
  "msImpute" = frontier_colors[2],
  "missForest" = frontier_colors[3],
  "BPCA" = frontier_colors[4],
  "MOFA2" = frontier_colors[5],
  "PIMMS" = frontier_colors[6],
  "proDA" = frontier_colors[7],
  "MinDet" = "#197EC0FF",
  "KNN" = frontier_colors[8],
  "QRILC" = frontier_colors[9],
  "Mean" = frontier_colors[10],
  "DPC" = "darkslategray",
  "BPCA_py" = "darkseagreen",
  "no impute" = "black"
)
# ggsci::pal_frontiers()


#' @title two-strategies tools
impute_first_tools <- c("msBayesImpute", "MOFA2", "KNN", "MinDet", "Mean", "DPC", "msImpute")
normalize_first_tools <- c("PIMMS", "BPCA", "QRILC", "missForest")


#' @title customized theme for ggplot
plot_theme <- theme(
  panel.grid = element_blank(),
  plot.title = element_text(size = 12, hjust = 0.5),
  strip.text = element_text(size = 12),
  axis.title = element_text(size = 12, face = "bold"),
  axis.text = element_text(size = 12),
  legend.title = element_text(size = 12),
  legend.text = element_text(size = 12)
)

#' @title the second customized theme for ggplot
plot_theme2 <- theme(
  plot.title = element_text(hjust = 0.5, size = 14),
  strip.text = element_text(size = 14),
  axis.text = element_text(size = 14),
  axis.title = element_text(size = 14, face = "bold"),
  legend.text = element_text(size = 14),
  legend.title = element_text(size = 14)
)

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


#' @title BPCA in Python
#' @name bpcaImputePy
bpcaImputePy <- function(X, nPCs = NULL) {
  bpca_py <- import("bpca")
  bpca_model <- bpca_py$BPCA(n_components = as.integer(nPCs))
  z <- bpca_model$fit_transform(t(X))
  w <- bpca_model$components_
  mu <- as.vector(bpca_model$mu)
  X_impute <- data.frame(t(z %*% w) + mu, row.names = rownames(X)) |>
    setNames(colnames(X))
  return(X_impute)
}


#' @title MOFA2 imputation
#' @name mofaImpute
mofaImpute <- function(X, nFac = NULL, drop_factor_threshold = -1, seed = 42, use_basilisk = TRUE) {
  mofaData <- MultiAssayExperiment::MultiAssayExperiment(
    experiments = list(X = X)
  )
  MOFAobject <- MOFA2::create_mofa_from_MultiAssayExperiment(mofaData)

  if (!is.null(nFac)) {
    modelOpt <- MOFA2::get_default_model_options(MOFAobject)
    modelOpt$num_factors <- nFac
    drop_factor_threshold <- -1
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
  MOFAres <- MOFA2::run_mofa(MOFAobject, use_basilisk = use_basilisk)
  objImpute <- MOFA2::impute(MOFAres, views = "X")
  X_impute <- MOFA2::get_imputed_data(objImpute, views = "X")

  return(X_impute[[1]][[1]])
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


#' @title A generalized way to select specific tool for imputation
#' @name perform_imputation
perform_imputation <- function(tool, X_miss, nPCs = NULL, colmax = 0.8, method = "v2-mnar", group = NULL, seed = 42) {
  X_miss <- as.matrix(X_miss)
  if (tool == "msBayesImpute") data <- runMsBayesImpute(X_miss)$data
  if (tool == "PIMMS") data <- pimmsImpute(as.data.frame(t(X_miss))) %>% t()
  if (tool == "MOFA2") data <- mofaImpute(X_miss, drop_factor_threshold = 0.01, nFac = nPCs, use_basilisk = FALSE, seed = seed)
  if (tool == "BPCA") data <- bpcaImpute(X_miss, transpose = TRUE, nPCs = nPCs, seed = seed)
  if (tool == "KNN") data <- MsCoreUtils::impute_knn(X_miss, colmax = colmax)
  if (tool == "QRILC") data <- MsCoreUtils::impute_QRILC(X_miss)
  if (tool == "MinDet") data <- MsCoreUtils::impute_MinDet(X_miss)
  if (tool == "Mean") data <- meanImpute(X_miss)
  if (tool == "BPCA_python") data <- bpcaImputePy(X_miss, nPCs = nPCs)
  if (tool == "DPC") data <- limpa::dpcQuant(X_miss, rownames(X_miss), dpc = limpa::dpcCN(X_miss))$E
  if (tool == "missForest") data <- missForest::missForest(t(X_miss))$ximp %>% t()
  if (tool == "msImpute") data <- msImpute::msImpute(y = as.matrix(X_miss), method = method, group = group)
  return(data)
}


#' @title Impute across a list of tools
#' @name impute_all
impute_all <- function(tool_names, X_miss, nPCs = NULL, colmax = 0.8, method = "v2-mnar", group = NULL, seed = 42) {
  res <- lapply(tool_names, function(tool) {
    if (tool == "missForest") {
      X_miss <- X_miss[rowSums(!is.na(X_miss)) > 1, ]
    } else if (tool == "msImpute") {
      X_miss <- X_miss[rowSums(!is.na(X_miss)) > 3, ]
    }

    data <- perform_imputation(tool, X_miss,
      nPCs = nPCs, colmax = colmax,
      method = method, group = group, seed = seed
    )
  })
  names(res) <- tool_names
  return(res)
}


#' @title Plot the missingness function of abundance
#' @name plot_missPat
plot_missPat <- function(missingness, abundance) {
  data.frame("Missingness" = missingness, "Abundance" = abundance) %>%
    ggplot(aes(x = abundance, y = missingness)) +
    geom_point(color = "lightblue") +
    theme_bw() +
    theme(
      panel.grid = element_blank(),
      axis.text = element_text(size = 14),
      axis.title = element_text(size = 14, face = "bold"),
      plot.title = element_text(hjust = 0.5, size = 14)
    ) +
    ylim(0, 1) +
    labs(x = "Protein abundance", y = "Missing rate")
}


#' @title Plot protein-wise errors in terms of overestimation and underestimation with the one-on-one method comparison
#' @name proteinErr_boxplot
proteinErr_boxplot <- function(impute1, impute2, name1, name2, X_ground, missMat, sep = "Rank", ylim = c(-5, 5)) {
  X_true <- X_ground
  X_true[!missMat] <- NA

  proteinErr_df <- tibble(
    impute1 = impute1[missMat] - X_true[missMat],
    impute2 = impute2[missMat] - X_true[missMat],
    Abundance = X_true[missMat]
  ) %>% setNames(c(name1, name2, "Abundance"))

  if (sep == "Abundance") {
    min_max <- c(as.integer(min(X_true, na.rm = TRUE)), as.integer(max(X_true, na.rm = TRUE) + 1))
    bins <- seq(min_max[1], min_max[2], 1)
    group_tags <- cut(proteinErr_df$Abundance, breaks = bins, include.lowest = TRUE, right = FALSE)
    proteinErr_df$protGroup <- group_tags

    n_prots <- proteinErr_df$protGroup %>%
      table() %>%
      as.data.frame() %>%
      setNames(c("protGroup", "n_prots")) %>%
      mutate(protGroup = as.factor(protGroup))
    protNames <- left_join(proteinErr_df, n_prots) %>%
      mutate(protNames = paste0(protGroup, " q=", (round(n_prots / nrow(.), 4) * 100), "% ")) %>%
      select(c("protGroup", "protNames")) %>%
      unique()
    proteinErr_df <- protNames %>%
      mutate(protNames = factor(protNames, levels = column_to_rownames(., "protGroup")[levels(group_tags), ])) %>%
      left_join(proteinErr_df, .)
  } else if (sep == "Rank") {
    bins <- seq(0, 1, 0.1)
    group_tags <- cut(percent_rank(proteinErr_df$Abundance), breaks = bins, include.lowest = TRUE, right = FALSE)
    proteinErr_df$protNames <- group_tags
  }

  proteinErr_df %>%
    select(c(name1, name2, protNames)) %>%
    pivot_longer(-protNames, names_to = "Method", values_to = "Difference") %>%
    mutate(Estimation = factor(ifelse(Difference > 0, "Overestimation", "Underestimation"))) %>%
    ggplot(aes(x = protNames, y = Difference, fill = Method)) +
    geom_boxplot(outlier.size = 0.1, outlier.shape = NA) +
    geom_hline(yintercept = 0, color = "black", linetype = "dashed") +
    facet_wrap(~Estimation, nrow = 2) +
    theme_bw() +
    plot_theme2 +
    theme(
      panel.grid = element_blank(),
      strip.background = element_blank(),
      axis.text.x = element_text(size = 10, angle = 60, hjust = 1),
      legend.position = "bottom"
    ) +
    scale_fill_manual(values = c("msBayesImpute" = "#D51317FF", "PIMMS" = "#31B7BCFF")) +
    # scale_color_manual(values = c("Underestimation" = "blue", "Overestimation" = "darkred")) +
    labs(x = sep) +
    ylim(ylim)
}


#' @title Calculate rmsd between imputed and true values
#' @name calcRMSD
calcRMSD <- function(x1, x2) {
  sqrt(sum((x1 - x2)^2) / length(x1))
}


#' @title Calculate probabilities with parameters of rho, zeta and abundance values, x
#' @name calcProb
calcProb <- function(rho, zeta, values) {
  prob <- pnorm(values, mean = rho, sd = zeta, lower.tail = FALSE)
  return(prob)
}


#' @title Calculate the error of sample medians between imputed and true data and centered
#' @name calcInterDiff
calcInterDiff <- function(impData, refData) {
  refData <- refData[rownames(impData), ]
  missMat <- is.na(refData)
  impData[missMat] <- NA
  res <- apply(impData, 2, median, na.rm = TRUE) - apply(refData, 2, median, na.rm = TRUE)
  res <- res - median(res)
  return(res)
}


#' @title Sample median normalization
#' @name median_normalize
median_normalize <- function(df) {
  apply(df, 2, function(data) {
    data <- data - median(data - rowMeans(df, na.rm = TRUE), na.rm = TRUE)
    return(data)
  })
}

#' @title Function to format floats
#' @name formatNum
formatNum <- function(i, limit = 0.01, digits = 1, format="e") {
  r <- sapply(i, function(n) {
    if (n < limit) {
      formatC(n, digits = digits, format = format)
    } else {
      format(n, digits = digits)
    }
  })
  return(r)
}
