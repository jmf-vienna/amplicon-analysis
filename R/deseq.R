deseq <- function(se, ...) {
  se |>
    purrr::pluck(attr_getter("analyze"), "category") |>
    purrr::map(\(x) run_deseq(se, x, ...))
}

run_deseq <- function(se, var, log2fc_threshold = 0.0, pseudocount = 0L, min_per_group_prevalence = 0.0, min_features = 3L, p_value = 0.05) {
  loadNamespace(class(se))

  if (nrow(se) < min_features) {
    cli::cli_alert_warning("{.field {provenance_as_short_title(se)}}: DESeq2 skipped on {.var {var}}: ≥{min_features} feature{?s} required (found {nrow(se)})")
    return(invisible())
  }

  SummarizedExperiment::colData(se)[[var]] <-
    SummarizedExperiment::colData(se)[[var]] |>
    fortify()

  vi <- se_variable_info(se, var)

  if (!vi[["two_levels"]]) {
    cli::cli_alert_danger("{.field {provenance_as_short_title(se)}}: DESeq2 skipped on {.var {var}}: must have exactly two levels")
    return(invisible())
  }

  if (!vi[["testable"]]) {
    cli::cli_alert_warning(
      "{.field {provenance_as_short_title(se)}}: DESeq2 skipped on {.var {var}}: must have at least two groups with at least two replicates each"
    )
    return(invisible())
  }

  cli::cli_alert("{.field {provenance_as_short_title(se)}}: running DESeq2 with {.var {var}}")

  prevalence <-
    se |>
    mia::meltSE(add.col = TRUE) |>
    summarise(total = n(), non_zero = sum(counts > 0L), .by = c(FeatureID, all_of(var))) |>
    mutate(FeatureID = as.character(FeatureID), prevalence = non_zero / total) |>
    # `signif` for reproducibility. Keeping six digits is already overkill.
    summarise(max_prevalence = prevalence |> max() |> signif(), .by = FeatureID)
  stopifnot(identical(pull(prevalence, FeatureID), rownames(se)))
  prevalence |>
    pull(max_prevalence) |>
    is_double(finite = TRUE) |>
    stopifnot()
  non_prevalent_features <-
    prevalence |>
    dplyr::filter(max_prevalence < min_per_group_prevalence) |>
    pull(FeatureID)

  dds <- DESeq2::DESeqDataSetFromMatrix(
    countData = SummarizedExperiment::assay(se) + pseudocount,
    colData = SummarizedExperiment::colData(se),
    design = as.formula(stringr::str_c("~ ", var))
  )

  size_factors <- "default"
  if ("absabundance" %in% SummarizedExperiment::assayNames(se)) {
    abs_factor_var <- S4Vectors::metadata(se)[["absolute_abundance_factor"]]
    abs_factor <- SummarizedExperiment::colData(se)[[abs_factor_var]]
    # "stabilize size factors to have geometric mean of 1" (https://github.com/thelovelab/DESeq2/blob/devel/R/core.R#L575)
    DESeq2::sizeFactors(dds) <- abs_factor / exp(mean(log(abs_factor)))
    stopifnot(isTRUE(all.equal(
      exp(mean(log(DESeq2::sizeFactors(dds)))),
      1.0
    )))
    size_factors <- glue::glue("{abs_factor_var} / geometric_mean({abs_factor_var})")
  }

  dds <- DESeq2::DESeq(
    dds,
    quiet = !interactive(),
    fitType = "local",
    warnOutliers = Inf
  )

  groups <- levels(SummarizedExperiment::colData(se)[[var]])

  row_data <-
    se |>
    SummarizedExperiment::rowData() |>
    as_full_tibble("Feature_ID") |>
    dplyr::select(Feature_ID, Lineage)

  results <- DESeq2::results(dds, lfcThreshold = log2fc_threshold, alpha = p_value)
  results[non_prevalent_features, "pvalue"] <- NA
  results <- DESeq2:::pvalueAdjustment(results, independentFiltering = TRUE, alpha = p_value, pAdjustMethod = "BH") # nolint: undesirable_operator_linter.

  res <-
    results |>
    as_full_tibble("Feature_ID") |>
    dplyr::select(Feature_ID, `log2 fold change` = log2FoldChange, `p-value` = padj, `uncorrected p-value` = pvalue) |>
    dplyr::filter(`p-value` <= p_value) |>
    # `signif` for reproducibility. Keeping six digits is already overkill.
    dplyr::mutate(`log2 fold change` = signif(`log2 fold change`)) |>
    tibble::add_column(
      test = "DESeq2",
      `variable of interest` = var,
      group1 = groups[[1L]],
      group2 = groups[[2L]],
      covariates = NA_character_,
      subjects = NA_character_,
      .before = "Feature_ID"
    ) |>
    bind_cols(x = provenance_as_tibble(se), y = _) |>
    dplyr::left_join(prevalence, by = join_by(Feature_ID == FeatureID)) |>
    dplyr::left_join(row_data, by = "Feature_ID")

  attr(res, "pseudocount") <- pseudocount
  attr(res, "min_per_group_prevalence") <- min_per_group_prevalence
  attr(res, "log2fc_threshold") <- log2fc_threshold
  attr(res, "p_value_filter") <- p_value
  attr(res, "size_factors") <- size_factors
  attr(res, "deseq") <- dds
  attr(res, "results") <- results

  res
}

collect_daa_results <- function(raw_results) {
  res <-
    raw_results |>
    bind_rows()

  if (vec_is_empty(res)) {
    res <- res |>
      dplyr::mutate(
        test = NA_character_,
        `variable of interest` = NA_character_,
        group1 = NA_character_,
        group2 = NA_character_,
        covariates = NA_character_,
        subjects = NA_character_,
        Feature_ID = NA_character_,
        `log2 fold change` = NA_real_,
        `p-value` = NA_character_,
        `uncorrected p-value` = NA_character_
      )
  }

  res
}

split_by_rank <- function(data, se, provenance) {
  this_rank <-
    se |>
    get_provenance() |>
    purrr::chuck("rank")

  # if there is no rank column, the data is likely empty
  if (rlang::has_name(data, "rank")) {
    data <- data |> dplyr::filter(rank %in% this_rank)
  }

  data |> update_provenance(se, new = provenance)
}

plot_daa <- function(plot_data, se, main_category, theme) {
  if (vec_is_empty(plot_data)) {
    return(invisible())
  }

  # Assertion: one data point per facet/x/y:
  stopifnot(identical(
    nrow(plot_data),
    nrow(distinct(plot_data, subset, `variable of interest`, group1, group2, Lineage))
  ))

  features <-
    plot_data |>
    pull(Feature_ID) |>
    jmf::uniques()

  n_tests <-
    plot_data |>
    distinct(across(!Feature_ID:last_col())) |>
    nrow()

  lin_len <-
    plot_data |>
    pull(Lineage) |>
    unique() |>
    nchar() |>
    max()

  p <-
    ggplot(
      data = plot_data,
      mapping = aes(
        x = str_c(`variable of interest`, ":\n", group2, "\nvs\n", group1),
        y = Lineage |> fct_rev(),
        size = abs(`log2 fold change`),
        fill = `log2 fold change` |> sign() |> factor(c("-1", "1")) |> fct_recode("↓" = "-1", "↑" = "1")
      )
    ) +
    geom_point(
      shape = 21L
    ) +
    scale_size_area() +
    scale_fill_manual(
      values = c("↓" = "white", "↑" = "black")
    ) +
    facet_grid(
      cols = vars(
        str_replace(subset, ": ", ":\n"),
        str_c("covariates: ", covariates, " | subjects: ", subjects) |>
          str_replace("^covariates:  \\| subjects: $", "") |>
          str_replace_na("")
      ),
      scales = "free",
      space = "free"
    ) +
    labs(
      x = NULL,
      y = NULL,
      fill = "Change",
      size = "|log\u2082FC|"
    ) +
    theme +
    theme(
      legend.position = "bottom"
    )

  p <-
    p |>
    update_provenance(plot_data) |>
    plot_titles(title = "{test} differential abundance analyses", center = TRUE, test = zap())

  height_per_feature <- 0.2

  if (is_string(main_category)) {
    loadNamespace("mia")

    assay_type <- ifelse("absabundance" %in% SummarizedExperiment::assayNames(se), "absabundance", "relabundance")

    se_data <-
      se[features] |>
      mia::meltSE(assay.type = assay_type, add.row = TRUE, add.col = TRUE) |>
      dplyr::mutate(across(all_of(main_category), fct_rev)) |>
      dplyr::mutate(across(any_of("relabundance"), \(x) x * 100L)) # nolint: consecutive_mutate_linter.

    p2 <-
      ggplot(
        data = se_data,
        mapping = aes(
          x = .data[[assay_type]],
          y = Lineage |> fct_rev(),
          colour = .data[[main_category]]
        )
      ) +
      geom_boxplot(
        outlier.size = 0.5
      ) +
      labs(
        x = "Relative abundance (%)",
        y = NULL
      ) +
      guides(
        colour = guide_legend(reverse = TRUE)
      ) +
      theme +
      theme(
        legend.position = "bottom",
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank()
      )

    if (assay_type == "absabundance") {
      p2 <- p2 + labs(x = "Absolute abundance")
    }

    height_per_feature <- 0.5
    p <-
      (p + p2 + plot_layout(widths = c(1L, 1L))) |>
      update_provenance(p)
  }

  attr(p, "output") <- list(
    width = 0.06 * lin_len + 2.2 * max(n_tests, 1L) + vec_size(main_category) * 10.0,
    height = 2.5 + height_per_feature * max(vec_size(features), 1L)
  )

  p
}
