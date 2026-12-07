make_col_data <- function(tables) {
  tables <- purrr::keep(tables, \(x) !vctrs::vec_is_empty(x))
  suppressMessages(
    purrr::reduce(tables, dplyr::inner_join)
  )
}

taxonomy_fallback <- function(taxonomy, features_info) {
  if (ncol(taxonomy) == 0L) {
    cli::cli_alert_warning("falling back to empty taxonomy")
    fallback <-
      features_info |>
      dplyr::select(1L) |>
      tibble::add_column(
        Domain = "Unclassified",
        Phylum = NA_character_,
        Class = NA_character_,
        Order = NA_character_,
        Family = NA_character_,
        Genus = NA_character_,
        Species = NA_character_,
        .before = 1L
      )
    return(fallback)
  }

  taxonomy
}

detect_taxonomy_ranks <- function(taxonomy) {
  ranks <-
    taxonomy |>
    names() |>
    str_subset("^[A-Z]")
  cli::cli_alert("taxonomy ranks detected: {.val {ranks}}")
  ranks
}

make_row_data <- function(taxonomy, features_info = NULL, feature_annotation = NULL) {
  by <- features_info |> first_name()

  res <- taxonomy

  if (!is.null(features_info)) {
    res <- dplyr::left_join(res, features_info, by = by)
  }

  if (!is.null(feature_annotation)) {
    res <- dplyr::left_join(res, feature_annotation, by = by)
  }

  res
}

make_assay_data <- function(counts) {
  names <- counts |> names()
  feature_column <- names[[1L]]
  samples_column <- names[[2L]]
  count_column <- names[[3L]]

  counts |>
    dplyr::arrange(across(all_of(samples_column))) |>
    tidyr::pivot_wider(
      id_cols = all_of(feature_column),
      names_from = all_of(samples_column),
      values_from = all_of(count_column),
      values_fill = 0L
    ) |>
    dplyr::arrange(across(all_of(feature_column))) |>
    tibble::column_to_rownames(feature_column) |>
    as.matrix()
}

add_lineage <- function(se, trim = TRUE) {
  row_data <-
    se |>
    SummarizedExperiment::rowData() |>
    tibble::as_tibble() |>
    tidyr::unite("Lineage", all_of(taxonomy_ranks(se)), sep = " ‣ ", remove = FALSE) |>
    dplyr::relocate(all_of(taxonomy_ranks(se, "initial")), .before = "Lineage") |>
    dplyr::mutate(Lineage = str_replace_all(Lineage, "( ‣) NA", "\\1"))

  if (trim) {
    # trim DADA2-style multi species entries (except on last rank)
    row_data <- dplyr::mutate(row_data, Lineage = multi_taxa_trim(Lineage))
  }

  # Assertion: Lineage must be unique.
  row_data |>
    pull(Lineage) |>
    anyDuplicated() |>
    identical(0L) |>
    stopifnot()

  SummarizedExperiment::rowData(se) <- row_data

  se
}

multi_taxa_trim <- function(x) {
  str_replace(x, "( ‣ [a-zA-Z0-9.-]+/)([a-zA-Z0-9.-]+/){2,}([a-zA-Z0-9.-]+ ‣ )", "\\1…/\\3")
}

make_se <- function(counts, col_data, row_data, ranks, provenance, absolute_abundance_factor = NULL) {
  sample_id_var <- col_data |> first_id_name()
  feature_id_var <- ranks |> dplyr::last()
  provenance <-
    provenance |>
    list_modify(
      rank = feature_id_var
    )

  cli::cli_alert("ID variable names: sample = {.field {sample_id_var}} and feature = {.field {feature_id_var}}")

  col_data <-
    col_data |>
    dplyr::filter(.data[[sample_id_var]] %in% colnames(counts))

  row_data <-
    row_data |>
    dplyr::filter(.data[[feature_id_var]] %in% rownames(counts))

  missing_samples <- setdiff(colnames(counts), dplyr::pull(col_data, sample_id_var))
  if (!vec_is_empty(missing_samples)) {
    cli_alert_danger("Sample metadata is missing for {.val {missing_samples}}.")
    # stop() is called by assertion below
  }

  stopifnot(
    identical(
      dplyr::pull(col_data, sample_id_var),
      if (ncol(counts) > 0L) colnames(counts) else character()
    ),
    identical(
      dplyr::pull(row_data, feature_id_var),
      if (nrow(counts) > 0L) rownames(counts) else character()
    )
  )

  SingleCellExperiment::SingleCellExperiment(
    assays = list(counts = counts),
    colData = col_data,
    rowData = row_data,
    metadata = list(
      version = get_se_version(),
      taxonomy_ranks = list(
        initial = ranks,
        current = ranks
      ),
      absolute_abundance_factor = absolute_abundance_factor
    )
  ) |>
    set_provenance(provenance) |>
    add_lineage()
}

get_failed_libraries <- function(se, negative_controls, pass_libraries_yield_min, failed_samples) {
  failed_libraries <-
    se |>
    col_sums() |>
    dplyr::filter(!sample_id %in% negative_controls, count < pass_libraries_yield_min) |>
    dplyr::pull(sample_id)

  if (!vec_is_empty(failed_libraries)) {
    cli::cli_alert("failed librar{?y/ies} (not enough yield): {.field {failed_libraries}}")
  }

  failed_libraries_via_sample <-
    se |>
    SummarizedExperiment::colData() |>
    as_full_tibble() |>
    dplyr::filter(
      .data[[library_id_var_name(se)]] %in% failed_samples | .data[[biosample_id_var_name(se)]] %in% failed_samples
    ) |>
    dplyr::pull(1L)

  if (!vec_is_empty(failed_libraries_via_sample)) {
    cli::cli_alert("failed librar{?y/ies} (marked via failed samples): {.field {failed_libraries_via_sample}}")
  }

  union(failed_libraries, failed_libraries_via_sample)
}

add_decontam <- function(se, negative_controls, failed_libraries = character()) {
  loadNamespace(class(se))

  if (nrow(se) > 1L && ncol(se) > 1L) {
    se_ready <- se[, !colnames(se) %in% failed_libraries]

    assay <- se_ready |> SummarizedExperiment::assay()
    nc <- colnames(assay) %in% negative_controls

    decontam_result <- decontam::isContaminant(t(assay), neg = nc) |> suppressWarnings()
    stopifnot(identical(rownames(assay), rownames(decontam_result)))

    p <- decontam_result[["p"]]
  } else {
    cli::cli_alert_warning("skipped decontam (less than two features or two libraries)")
    p <- rep(NA_real_, nrow(se))
  }

  # `signif` for reproducibility. Keeping six digits is already overkill for decontam anyway.
  SummarizedExperiment::rowData(se)[["decontam_p_value"]] <- signif(p)

  se
}

merge_cols <- function(se, by, keep_names, provenance = list()) {
  loadNamespace("mia")

  lib_id <-
    se |>
    SummarizedExperiment::colData() |>
    first_id_name()

  lib_counts <-
    se |>
    SummarizedExperiment::colData() |>
    as_full_tibble() |>
    dplyr::group_by(across(all_of(by))) |>
    dplyr::summarise(
      .Number_of_libraries = dplyr::n(),
      .Libraries = .data[[lib_id]] |> str_flatten(" ")
    )

  # clr can not be agglomerated, so delete beforehand to avoid warnings
  SummarizedExperiment::assay(se, "clr") <- NULL

  se <-
    mia::agglomerateByVariable(se, "cols", by) |>
    update_provenance(se, provenance)

  SummarizedExperiment::assay(se, "counts") <-
    SummarizedExperiment::assay(se, "counts") |>
    apply(c(1L, 2L), as.integer)

  SummarizedExperiment::colData(se) <-
    SummarizedExperiment::colData(se) |>
    as_full_tibble() |>
    dplyr::select(all_of(keep_names)) |>
    dplyr::inner_join(lib_counts, by = by) |>
    S4Vectors::DataFrame(row.names = colnames(se))

  # in case agglomeration does not happen (i.e., same ncol before and after), the colnames are not updated, so do this manually:
  colnames(se) <- SummarizedExperiment::colData(se)[[by]]

  se
}

get_pseudocount <- function(se, assay = "clr") {
  se |>
    SummarizedExperiment::assay(assay) |>
    purrr::pluck(purrr::attr_getter("parameters"), "pseudocount", .default = 0L)
}

add_absolute_abundance <- function(se) {
  abs_factor_var <- S4Vectors::metadata(se)[["absolute_abundance_factor"]]

  if (is.null(abs_factor_var)) {
    return(se)
  }

  abs_factor <- SummarizedExperiment::colData(se)[[abs_factor_var]]

  if (anyNA(abs_factor)) {
    return(se)
  }

  SummarizedExperiment::assay(se, "absabundance") <-
    SummarizedExperiment::assay(se, "relabundance") |>
    sweep(2L, abs_factor, "*")

  SummarizedExperiment::assay(se, "log10(absabundance+1)") <- log10(SummarizedExperiment::assay(se, "absabundance") + 1L)

  se
}

add_assays <- function(se, clr_pseudocount = 0.5) {
  se_orig <- se

  if (nrow(se) > 0L) {
    # drop old versions to avoid warnings (verbose = FALSE would also work)
    SummarizedExperiment::assay(se, "relabundance") <- NULL
    SummarizedExperiment::assay(se, "clr") <- NULL

    if (min(SummarizedExperiment::assay(se)) > 0L) {
      # a pseudo count is not allowed by mia if there are no zeros
      clr_pseudocount <- FALSE
    }

    se <-
      se |>
      mia::transformAssay(method = "relabundance") |>
      mia::transformAssay(method = "clr", pseudocount = clr_pseudocount) |>
      add_absolute_abundance()
  } else {
    SummarizedExperiment::assay(se, "relabundance") <- SummarizedExperiment::assay(se, "counts")
    SummarizedExperiment::assay(se, "clr") <- SummarizedExperiment::assay(se, "counts")
  }

  se <-
    se |>
    update_provenance(se_orig)

  S4Vectors::metadata(se)[["clr_pseudocount"]] <- get_pseudocount(se)

  se
}

#### Overrides ####
# override these functions for project-specific logic

tidy_counts <- function(x) {
  x
}

tidy_samples <- function(x) {
  x
}

tidy_sublibraries <- function(x) {
  x
}

tidy_libraries <- function(x) {
  x
}

tidy_prior_metrics <- function(x) {
  x
}

tidy_taxonomy <- function(x) {
  x
}

tidy_features_info <- function(x) {
  x
}


# Taxonomic ranks

agglomerate_by_rank <- function(se, rank, trim = FALSE) {
  if (rank == feature_id_var_name(se)) {
    return(se)
  }

  loadNamespace(class(se))

  all_ranks <- taxonomy_ranks(se)

  rank_name <- ifelse(trim, str_c("only ", rank), rank)

  # clr can not be agglomerated, so delete beforehand to avoid warnings, then re-add
  SummarizedExperiment::assay(se, "clr") <- NULL
  res <-
    se |>
    mia::agglomerateByRank(rank, empty.rm = trim) |>
    update_provenance(se, list(rank = rank_name)) |>
    tidy() |>
    add_assays()

  SummarizedExperiment::assay(res, "counts") <-
    SummarizedExperiment::assay(res, "counts") |>
    apply(c(1L, 2L), as.integer)

  next_rank <- all_ranks[match(rank, all_ranks) + 1L]
  remove <-
    res |>
    SummarizedExperiment::rowData() |>
    as_tibble() |>
    dplyr::select(all_of(next_rank):last_col()) |>
    names()
  SummarizedExperiment::rowData(res)[, remove] <- NA

  res <- set_taxonomy_ranks(res, ranks = setdiff(all_ranks, remove))

  sorted_rownames <-
    res |>
    SummarizedExperiment::rowData() |>
    as_full_tibble("Feature_ID") |>
    arrange(across(all_of(all_ranks))) |>
    pull(Feature_ID)

  res[sorted_rownames, ] |>
    add_lineage()
}
