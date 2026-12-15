maaslin <- function(se, ...) {
  se |>
    purrr::pluck(attr_getter("analyze"), "category") |>
    purrr::map(\(x) run_maaslin(se, x, ...))
}

run_maaslin <- function(
  se,
  variable_of_interest,
  output_folder = fs::path("results"),
  log2fc_threshold = 0.0,
  p_value = 0.05,
  min_prevalence = 0.1,
  p_adjust_method = "fdr"
) {
  analyze <- purrr::pluck(se, attr_getter("analyze"))

  if (is.null(analyze)) {
    return(invisible())
  }

  covariates <- purrr::pluck(analyze, "covariates")
  subjects <- purrr::pluck(analyze, "subjects")

  fixed_effects <- c(variable_of_interest, covariates)
  random_effects <- subjects
  cli::cli_alert("{.field {provenance_as_short_title(se)}}: running MaAsLin2 with {.var {c(fixed_effects, random_effects)}}")

  loadNamespace(class(se))

  row_data <-
    se |>
    SummarizedExperiment::rowData() |>
    as_full_tibble("Feature_ID") |>
    dplyr::select(Feature_ID, Lineage) |>
    dplyr::mutate(feature = make.names(Feature_ID))

  if (identical(purrr::pluck(analyze, "na"), "drop")) {
    before <- ncol(se)
    se <- se[, !is.na(se[[variable_of_interest]])] |> tidy()
    after <- ncol(se)
    if (after < before) {
      cli::cli_alert_info("{.field {provenance_as_short_title(se)}}: MaAsLin2: {.val {before-after}} NA{?s} dropped from {.field {variable_of_interest}}")
    }
  }

  input_metadata <-
    se |>
    SummarizedExperiment::colData() |>
    as_full_tibble() |>
    mutate(across(all_of(c(fixed_effects, random_effects)), fortify))

  vi <- se_variable_info(se, variable_of_interest)

  if (!vi[["testable"]]) {
    cli::cli_alert_warning(c(
      "{.field {provenance_as_short_title(se)}}: ",
      "MaAsLin2 skipped on {.var {variable_of_interest}}: ",
      "must have at least two groups with at least two replicates each"
    ))
    return(invisible())
  }

  group1 <-
    input_metadata |>
    summarise(across(all_of(fixed_effects), \(x) {
      x |>
        levels() |>
        first()
    })) |>
    t() |>
    as.data.frame() |>
    rownames_to_column("metadata") |>
    rename(group1 = V1)

  full_output_folder <- fs::path(output_folder, "MaAsLin2", provenance_as_file_name(se), variable_of_interest)
  dir_create(full_output_folder)
  usethis::write_union(fs::path(output_folder, "MaAsLin2", ".gitignore"), c("maaslin2.log", "*.rds"), quiet = TRUE)

  obj <- purrr::quietly(Maaslin2::Maaslin2)(
    input_data = se |> SummarizedExperiment::assay() |> as.data.frame(),
    input_metadata = input_metadata |> tibble::column_to_rownames(),
    output = full_output_folder,
    min_prevalence = min_prevalence,
    fixed_effects = fixed_effects,
    random_effects = random_effects,
    max_significance = p_value,
    plot_heatmap = FALSE,
    plot_scatter = FALSE
  )$result

  res <-
    obj$results |>
    tibble::as_tibble() |>
    dplyr::left_join(row_data, by = "feature") |>
    dplyr::left_join(group1, by = "metadata") |>
    dplyr::mutate(
      test = "MaAsLin2",
      `variable of interest` = metadata,
      group1,
      group2 = value,
      covariates = stringr::str_flatten(covariates, ", "),
      subjects = stringr::str_flatten(subjects, ", "),
      Feature_ID,
      `log2 fold change` = coef,
      `p-value` = qval,
      `uncorrected p-value` = pval,
      Lineage,
      .keep = "none"
    ) |>
    dplyr::filter(abs(`log2 fold change`) > log2fc_threshold) |>
    dplyr::mutate(`p-value` = p.adjust(`uncorrected p-value`, method = p_adjust_method), .by = `variable of interest`) |>
    dplyr::filter(`p-value` <= p_value) |>
    bind_cols(x = provenance_as_tibble(se), y = _) |>
    dplyr::filter(`variable of interest` %in% variable_of_interest)

  stopifnot(!anyNA(res$Lineage))

  attr(res, "min_prevalence") <- min_prevalence
  attr(res, "log2fc_threshold") <- log2fc_threshold
  attr(res, "p_value_filter") <- p_value
  attr(res, "maaslin") <- obj

  res
}
