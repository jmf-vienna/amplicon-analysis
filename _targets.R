library(targets)

jmf::quiet()
options(warn = as.integer(Sys.getenv("R_OPTIONS_WARN", "2")))
tar_option_set(
  packages = c("cli", "dplyr", "forcats", "fs", "purrr", "readr", "rlang", "stringr", "tibble", "tidyr", "vctrs"),
  format = "qs",
  iteration = "list"
)

tar_config_get("script") |>
  fs::path_dir() |>
  fs::path("R") |>
  tar_source()

if (fs::dir_exists("R")) {
  tar_source()
}

if (fs::file_exists("customize.R")) {
  tar_source("customize.R")
}

list(
  tar_target(pipeline_version, get_pipeline_version(), cue = tar_cue(mode = "always")),
  tar_target(theme, ggplot_theme()),

  # config ----
  tar_target(config_file, Sys.getenv("R_CONFIG_FILE", "config.yaml"), format = "file"),
  tar_target(config, config::get(config = Sys.getenv("DATASET", Sys.getenv("TAR_PROJECT", "default")), file = config_file)),
  tar_target(project_name, config |> pluck("project", "name", .default = "SOME PROJECT")),
  tar_target(gene_name, config |> pluck("gene", "name", .default = "SOME GENE")),
  tar_target(base_provenance, list(project = project_name, gene = gene_name)),

  ## io ----
  tar_target(data_dir_name, config |> pluck("path", "data", .default = "data")),
  tar_target(results_dir_name, config |> pluck("path", "results", .default = "results")),
  tar_target(plots_dir_name, config |> pluck("path", "plots", .default = "plots")),
  tar_target(rd_dir_name, config |> pluck("path", "rd", .default = "rd")),
  tar_target(file_prefix, base_provenance |> as_file_name()),
  tar_target(counts_file_pattern, config |> pluck("path", "pattern", .default = "")),

  ## refinement ----
  tar_target(negative_controls, config |> pluck("filter", "negative controls", .default = character())),
  tar_target(remove_negative_controls, !isFALSE(pluck(config, "filter", "remove", "negative controls"))),
  tar_target(desirables, config |> pluck("filter", "desirable", .default = list())),
  tar_target(undesirables, config |> pluck("filter", "undesirable", .default = list())),
  tar_target(goods_coverage_min, config |> pluck("filter", "goods coverage", "min", .default = 0.0)),
  tar_target(yield_min, config |> pluck("filter", "yield", "min", .default = 1000L)),
  tar_target(yield_max, config |> pluck("filter", "yield", "max", .default = Inf)),
  tar_target(yield_cap, config |> pluck("filter", "yield", "cap", .default = Inf)),
  tar_target(pass_libraries_yield_min, config |> pluck("filter", "pass", "yield", "min", .default = 0L)),
  tar_target(decontam_threshold, config |> pluck("filter", "decontam", .default = 0.0)),
  tar_target(length_min, config |> pluck("filter", "length", "min", .default = 0L)),
  tar_target(length_max, config |> pluck("filter", "length", "max", .default = Inf)),
  tar_target(failed_samples, config |> pluck("filter", "failed samples", .default = character())),
  tar_target(remove_failed_samples, !isFALSE(pluck(config, "filter", "remove", "failed samples"))),
  tar_target(prevalence_filter, config |> pluck("filter", "prevalence", .default = 0.0)),
  tar_target(ra_filter, config |> pluck("filter", "relative abundance", .default = 0.0)),

  ## sample data column names ----
  tar_target(sample_label_from, config |> pluck("annotation", "sample", "variable name")),
  tar_target(discrete_variables_of_interest, config |> pluck("analyze", "category", .default = "Group")),
  tar_target(continuous_variables_of_interest, config |> pluck("analyze", "continuous", .default = "dummy_continuous")),
  tar_target(absolute_abundance_factor, config |> pluck("analyze", "absolute abundance factor")),
  # for visualization only:
  tar_target(main_category, config |> pluck("annotation", "category", "main")),
  tar_target(facet_categories, config |> pluck("annotation", "category", "facets", .default = main_category)),
  tar_target(rank_to_highlight, config |> pluck("annotation", "rank")),
  # always include feature ID, as targets can not run with an empty pattern
  tar_target(ranks_of_interest, config |> pluck("analyze", "ranks") |> union(feature_id_var)),
  tar_target(ranks_of_interest_trim, config |> pluck("analyze", "rank trimming", .default = c(FALSE, TRUE))),
  tar_target(two_sample_test, config |> pluck("analyze", "two sample test", .default = "wilcox")),
  tar_target(p_adjust_method, config |> pluck("analyze", "p-value correction", .default = "fdr")),
  tar_target(log2fc_threshold, config |> pluck("analyze", "log2FC threshold", .default = 0.0)),
  tar_target(deseq_pseudocount, config |> pluck("analyze", "DESeq2 pseudocount", .default = 0L)),
  tar_target(deseq_min_per_group_prevalence, config |> pluck("analyze", "group prevalence threshold", .default = 0.0)),

  ## analysis ----
  tar_target(
    alpha_diversity_indexes,
    config |> pluck("analyze", "alpha diversity", "indexes", .default = c("chao1", "shannon"))
  ),
  tar_target(
    alpha_diversity_yield_threshold,
    config |> pluck("analyze", "alpha diversity", "yield threshold", .default = yield_min)
  ),

  ## limits ----
  tar_target(
    limits,
    list(
      sample = config |> pluck("annotation", "sample", "limit", .default = 10L),
      variable_of_interest = config |> pluck("annotation", "category", "limit", .default = 10L)
    )
  ),

  ## subsets ----
  tar_target(
    subsets,
    list_c(list(
      list(NULL),
      config |> pluck("subsets")
    ))
  ),

  # column data > samples ----
  tar_target(samples_file, "Samples.tsv", format = "file"),
  tar_target(samples, samples_file |> smart_read_tsv() |> tidy_samples()),
  tar_target(samples_col_data, make_col_data(list(samples))),

  # column data > sublibraries ----
  tar_target(sublibraries_file, "Sublibraries.tsv", format = "file"),
  tar_target(sublibraries, sublibraries_file |> smart_read_tsv() |> tidy_sublibraries()),

  # column data > libraries ----
  tar_target(libraries_file, "Libraries.tsv", format = "file"),
  tar_target(libraries, libraries_file |> smart_read_tsv() |> tidy_libraries()),
  tar_target(libraries_col_data, make_col_data(list(sublibraries, libraries, samples))),

  # assay data (counts) ----
  tar_target(counts_file, find_counts_file(data_dir_name, counts_file_pattern), format = "file"),
  tar_target(counts, counts_file |> smart_read_tsv() |> auto_integer() |> tidy_counts()),
  tar_target(assay_data, make_assay_data(counts)),

  # metrics from previous steps ----
  tar_target(prior_library_metrics_file, find_prior_metrics_file(data_dir_name, counts_file_pattern), format = "file"),
  tar_target(
    prior_library_metrics,
    prior_library_metrics_file |>
      smart_read_tsv() |>
      tidy_prior_metrics() |>
      bind_cols(base_provenance |> as_tibble(), second_argument = _)
  ),

  # row data ----
  ## features annotation ----
  tar_target(features_annotation_file, "Features.tsv", format = "file"),
  tar_target(features_annotation, smart_read_tsv(features_annotation_file, skip_empty = TRUE)),
  ## features info ----
  tar_target(features_info_file, find_features_info_file(data_dir_name), format = "file"),
  tar_target(features_info, smart_read_tsv(features_info_file) |> tidy_features_info()),
  ## taxonomy ----
  tar_target(taxonomy_file, find_taxonomy_file(data_dir_name, config |> pluck("taxonomy")), format = "file"),
  tar_target(taxonomy, smart_read_tsv(taxonomy_file, guess_max = Inf) |> tidy_taxonomy() |> taxonomy_fallback(features_info)),
  tar_target(ranks, detect_taxonomy_ranks(taxonomy)),
  ## merge ----
  tar_target(row_data, make_row_data(taxonomy, features_info, features_annotation)),

  # variable names ----
  tar_target(library_id_var, libraries_col_data |> first_name()),
  tar_target(biosample_id_var, samples |> first_name()),
  tar_target(feature_id_var, ranks |> last()),

  # SEs ----
  ## library SEs ----
  ### raw ----
  tar_target(se_libs_raw_provenance, modifyList(base_provenance, list(resolution = "libraries", state = "raw"))),
  tar_target(
    se_libs_rawer,
    make_se(
      assay_data,
      libraries_col_data,
      row_data,
      ranks,
      se_libs_raw_provenance,
      absolute_abundance_factor
    )
  ),
  tar_target(failed_libraries, get_failed_libraries(se_libs_rawer, negative_controls, pass_libraries_yield_min, failed_samples)),
  tar_target(se_libs_raw, se_libs_rawer |> add_decontam(negative_controls, failed_libraries)),

  ### clean (filter features) ----
  tar_target(
    se_libs_clean,
    se_libs_raw |>
      filter_by_length(length_min, length_max) |>
      filter_contaminants(decontam_threshold) |>
      keep_desirable_features(desirables) |>
      filter_undesirable_features(undesirables) |>
      update_provenance(new = list(state = "clean")) |>
      tidy()
  ),

  ### filtered features table ----
  tar_target(filtered_features_table, make_filtered_features_table(se_final)),
  tar_target(
    filtered_features_file,
    write_tsv(
      filtered_features_table,
      path(results_dir_name, str_c(file_prefix, "filtered_features", sep = "_"), ext = "tsv"),
      na = "explicit"
    ),
    format = "file"
  ),

  ### pass (filter failed libraries) ----
  tar_target(
    se_libs_pass,
    se_libs_clean |>
      remove_cols(failed_libraries, remove_failed_samples) |>
      remove_cols(negative_controls, remove_negative_controls) |>
      update_provenance(new = list(state = "pass")) |>
      tidy() |>
      add_assays()
  ),

  ## sample SEs ----
  ### raw (not used later on) ----
  tar_target(
    se_raw,
    merge_cols(
      se_libs_raw,
      biosample_id_var,
      samples |> names(),
      list(resolution = "samples")
    )
  ),

  ### refined ----
  tar_target(
    se_refined,
    merge_cols(
      se_libs_pass,
      biosample_id_var,
      samples |> names(),
      list(resolution = "samples", state = "refined")
    ) |>
      add_assays()
  ),

  ### filtered (filter features by prevalence and r.a.) ----
  tar_target(
    se_filtered,
    se_refined |>
      filter_prevalence_ra(prevalence_filter, ra_filter, negative_controls) |>
      tidy()
  ),

  ### deep (filter samples) ----
  tar_target(
    se_deep,
    se_filtered |>
      filter_samples_by_goods_coverage(goods_coverage_min) |>
      filter_samples_by_sum(yield_min, yield_max) |>
      tidy()
  ),

  ### final tweaks ----
  tar_target(
    se_final,
    se_deep |>
      cap_yield(yield_cap) |>
      tidy()
  ),

  ## filtered samples table ----
  tar_target(
    filtered_samples_table,
    make_filtered_samples_table(list(
      list(se_libs_raw, se_libs_clean),
      list(se_libs_clean, se_libs_pass),
      list(se_refined, se_filtered),
      list(se_filtered, se_deep),
      list(se_deep, se_final)
    ))
  ),
  tar_target(
    filtered_samples_table_file,
    write_tsv(
      filtered_samples_table,
      path(results_dir_name, str_c(file_prefix, "filtered_samples", sep = "_"), ext = "tsv")
    ),
    format = "file"
  ),

  ## agglomerated SEs ----
  tar_target(
    se_libs_ranks_raw,
    agglomerate_by_rank(se_libs_pass, ranks_of_interest, ranks_of_interest_trim),
    pattern = cross(ranks_of_interest, ranks_of_interest_trim)
  ),
  # remove double feature ID SEs, as `ranks_of_interest_trim` has not effect here.
  tar_target(se_libs_ranks, unique(se_libs_ranks_raw)),
  tar_target(
    se_ranks_raw,
    agglomerate_by_rank(se_final, ranks_of_interest, ranks_of_interest_trim),
    pattern = cross(ranks_of_interest, ranks_of_interest_trim)
  ),
  tar_target(se_ranks, unique(se_ranks_raw)),

  ## subset SEs ----
  tar_target(se_subsets, make_se_subsets(se_ranks, subsets), pattern = cross(se_ranks, subsets)),

  ## all SEs ----
  tar_target(
    lib_se,
    list_c(list(
      list(se_libs_raw, se_libs_clean),
      se_libs_ranks
    ))
  ),
  tar_target(
    sam_se,
    list(
      list(
        se_raw,
        se_refined,
        # only keep se_filtered if there were changes compared to se_refined
        se_filtered,
        se_deep
        # only keep se_final if there were changes compared to se_deep
      ),
      se_subsets
    ) |>
      list_c() |>
      unique()
  ),
  tar_target(all_se, list_c(list(lib_se, sam_se))),

  # add alpha diversity ----
  tar_target(se_alpha_diversty, add_alpha_diversity(all_se, alpha_diversity_indexes, alpha_diversity_yield_threshold), pattern = map(all_se)),

  # final SEs
  tar_target(se, se_alpha_diversty),

  # export SEs ----
  tar_target(se_file, export_se(se, rd_dir_name), format = "file", pattern = map(se)),
  tar_target(se_flat_file, export_flattened(se, results_dir_name), format = "file", pattern = map(se)),

  # phyloseq objects ----
  tar_target(ps_assay_type, c("counts", if (!is.null(absolute_abundance_factor)) "log10(absabundance+1)")),
  tar_target(ps, as_phyloseq(se, ps_assay_type), pattern = cross(se, ps_assay_type)),
  tar_target(ps_counts, keep(ps, \(x) identical(x |> get_provenance() |> pluck("assay type"), "counts"))),
  tar_target(ps_file, export_ps(ps_counts, rd_dir_name), format = "file", pattern = map(ps_counts)),

  # library metrics ----
  tar_target(se_library_metrics, make_library_metrics(lib_se, library_id_var), pattern = map(lib_se)),
  tar_target(
    library_metrics,
    se_library_metrics |>
      smart_bind_rows() |>
      bind_rows(prior_library_metrics, second_argument = _) |>
      inner_join(
        select(libraries_col_data, all_of(c(library_id_var, biosample_id_var, sample_label_from))),
        by = library_id_var
      ) |>
      relocate(all_of(c(library_id_var, biosample_id_var, sample_label_from, "count", "features", "Good’s Coverage")), .after = last_col()) |>
      smart_arrange() |>
      arrange(across(all_of(library_id_var)))
  ),
  tar_target(
    library_metrics_file,
    write_tsv(library_metrics, path(results_dir_name, str_c(file_prefix, "library_metrics", sep = "_"), ext = "tsv")),
    format = "file"
  ),

  # biosample metrics ----
  tar_target(se_biosample_metrics, make_biosample_metrics(sam_se, biosample_id_var), pattern = map(sam_se)),
  tar_target(
    biosample_metrics,
    se_biosample_metrics |>
      smart_bind_rows() |>
      add_column(phase = NA_character_, .after = "state") |>
      inner_join(
        select(samples_col_data, all_of(c(biosample_id_var, sample_label_from))),
        by = biosample_id_var
      ) |>
      list(
        library_metrics |>
          group_by(across(!c(all_of(library_id_var), count, features, `Good’s Coverage`))) |>
          summarise(
            libraries = NA_integer_,
            count = sum(count),
            features = scalar_or_na(features),
            `Good’s Coverage` = scalar_or_na(`Good’s Coverage`),
            .groups = "drop"
          ),
        second_argument = _
      ) |>
      smart_bind_rows() |>
      relocate(libraries, count, features, `Good’s Coverage`, .after = last_col()) |>
      smart_arrange() |>
      arrange(across(all_of(biosample_id_var)))
  ),
  tar_target(
    biosample_metrics_file,
    write_tsv(biosample_metrics, path(results_dir_name, str_c(file_prefix, "biosample_metrics", sep = "_"), ext = "tsv")),
    format = "file"
  ),

  ## sample last seen ----
  tar_target(
    biosample_metrics_last,
    biosample_metrics |>
      filter(
        is.na(rank) | rank == feature_id_var,
        if_all(any_of("subset"), is.na),
        !(resolution == "samples" & state == "raw")
      ) |>
      group_by(across(all_of(biosample_id_var))) |>
      slice_tail(n = 1L) |>
      arrange(count) |>
      arrange(across(1L:rank)) |>
      arrange(across(c(rank:all_of(biosample_id_var) & !all_of(biosample_id_var)), \(x) !is.na(x)))
  ),
  tar_target(
    biosample_metrics_last_file,
    write_tsv(biosample_metrics_last, path(results_dir_name, str_c(file_prefix, "biosample_last_seen", sep = "_"), ext = "tsv")),
    format = "file"
  ),

  # summary rows ----
  tar_target(se_summary_rows, summary_as_row(se), pattern = map(se)),
  tar_target(se_summary, se_summary_rows |> bind_rows()),
  tar_target(
    metrics_summary,
    make_metrics_summary(library_metrics, biosample_metrics, library_id_var, biosample_id_var, se_summary) |>
      set_provenance(base_provenance)
  ),
  tar_target(
    metrics_summary_file,
    write_tsv(metrics_summary, path(results_dir_name, str_c(file_prefix, "summary", sep = "_"), ext = "tsv")),
    format = "file"
  ),

  # summary plot ----
  tar_target(
    metrics_summary_plot,
    plot_metrics_summary(metrics_summary, theme),
    packages = "ggplot2"
  ),
  tar_target(metrics_summary_plot_file, save_plot(metrics_summary_plot, plots_dir_name), format = "file"),

  # plot metrics ----
  tar_target(se_metrics, list_c(list(se_library_metrics, se_biosample_metrics))),
  tar_target(
    metrics_plot,
    plot_metrics(se_metrics, sample_label_from, main_category, c(yield_min, yield_max), theme),
    pattern = map(se_metrics),
    packages = c("ggplot2", "patchwork")
  ),
  tar_target(metrics_plot_file, save_plot(metrics_plot, plots_dir_name), format = "file", pattern = map(metrics_plot)),

  # bubble plot ----
  tar_target(bubble_plot_data, se |> fill_unclassified() |> smart_agglomerate(), pattern = map(se)),
  tar_target(bubble_plot_data_file, save_table(bubble_plot_data, results_dir_name), pattern = map(bubble_plot_data), format = "file"),
  tar_target(
    bubble_plot,
    smart_bubble_plot(bubble_plot_data, sample_label_from, facet_categories, rank_to_highlight, theme = theme),
    pattern = map(bubble_plot_data),
    packages = c("ggplot2", "patchwork")
  ),
  tar_target(bubble_plot_file, save_plot(bubble_plot, plots_dir_name), pattern = map(bubble_plot), format = "file"),

  # alpha diversity ----
  tar_target(alpha_diversity_all, get_alpha_diversity(se), pattern = map(se)),
  tar_target(
    alpha_diversity_file,
    write_tsv(alpha_diversity_all, path(results_dir_name, provenance_as_file_name(alpha_diversity_all), ext = "tsv")),
    format = "file",
    pattern = map(alpha_diversity_all)
  ),

  ## tests ----
  tar_target(
    alpha_diversity,
    dplyr::filter(alpha_diversity_all, Index != "Good’s Coverage"),
    pattern = map(alpha_diversity_all)
  ),
  tar_target(
    alpha_diversity_test_raw,
    test_alpha_diversity(alpha_diversity, discrete_variables_of_interest, two_sample_test, p_adjust_method),
    pattern = cross(alpha_diversity, discrete_variables_of_interest)
  ),
  tar_target(
    alpha_diversity_test,
    format_alpha_diversity_test(alpha_diversity_test_raw),
    pattern = map(alpha_diversity_test_raw)
  ),

  ## plots ----
  tar_target(
    alpha_diversity_plot,
    plot_alpha_diversity(alpha_diversity, alpha_diversity_test_raw, discrete_variables_of_interest, theme),
    pattern = map(cross(alpha_diversity, discrete_variables_of_interest), alpha_diversity_test_raw),
    packages = "ggplot2"
  ),
  tar_target(alpha_diversity_plot_file, save_plot(alpha_diversity_plot, plots_dir_name), format = "file", pattern = map(alpha_diversity_plot)),

  # beta diversity ----
  tar_target(ps_distance, calulcate_distance(ps), pattern = map(ps)),
  ## tests ----
  tar_target(permanova, test_distance(ps_distance, discrete_variables_of_interest), pattern = cross(ps_distance, discrete_variables_of_interest)),
  tar_target(
    beta_diversity_test,
    format_beta_diversity_test(permanova),
    pattern = map(permanova)
  ),

  ## ordination ----
  tar_target(ps_ordination, calulcate_ordination(ps_distance), pattern = map(ps_distance)),
  tar_target(
    ordination_plot_raw,
    plot_ordination(ps_ordination, discrete_variables_of_interest, sample_label_from, limits, theme),
    pattern = cross(ps_ordination, discrete_variables_of_interest)
  ),
  tar_target(ordination_plot, plot_ordination_with_tests(ordination_plot_raw, permanova), pattern = map(ordination_plot_raw, permanova)),
  tar_target(ordination_plot_file, save_plot(ordination_plot, plots_dir_name), format = "file", pattern = map(ordination_plot)),

  # tests summary table
  tar_target(
    tests,
    list(beta_diversity_test, alpha_diversity_test) |>
      list_c() |>
      smart_bind_rows() |>
      finalize_tests_table() |>
      dplyr::relocate(`assay type`, .before = metric)
  ),
  tar_target(
    tests_file,
    write_tsv(tests, path(results_dir_name, str_c(file_prefix, "tests", sep = "_"), ext = "tsv")),
    format = "file"
  ),

  # DAA ----
  ## MaAsLin2 ----
  tar_target(
    maaslin_raw_results,
    maaslin(
      se,
      output_folder = results_dir_name
    ),
    pattern = map(se)
  ),
  tar_target(maaslin_combined_results, collect_deseq_results(maaslin_raw_results)),
  tar_target(maaslin_results, finalize_tests_table(maaslin_combined_results)),
  tar_target(
    maaslin_plot_data,
    split_by_rank(
      maaslin_results,
      se_ranks,
      provenance = list(
        test = "maaslin2",
        .maaslin2_filter = str_c(
          ifelse(
            maaslin_pseudocount > 0L,
            str_c("pseudocount=+", maaslin_pseudocount, ", "),
            ""
          ),
          ifelse(
            attr(maaslin_results, "size_factors") != "default",
            str_c("size_factors = ", attr(maaslin_results, "size_factors"), ", "),
            ""
          ),
          "|log₂FC| >",
          log2fc_threshold,
          ", p-value ≤",
          attr(maaslin_results, "p_value_filter"),
          ifelse(
            attr(maaslin_results, "min_per_group_prevalence") > 0.0,
            str_c(", per-group-prevalence ≥", attr(maaslin_results, "min_per_group_prevalence") * 100.0, "%"),
            ""
          )
        )
      )
    ),
    pattern = map(se_ranks)
  ),
  tar_target(
    maaslin_plot,
    plot_deseq(maaslin_plot_data, se_ranks, main_category, theme),
    pattern = map(maaslin_plot_data, se_ranks),
    packages = c("ggplot2", "patchwork")
  ),
  tar_target(maaslin_plot_file, save_plot(maaslin_plot, plots_dir_name), pattern = map(maaslin_plot), format = "file"),

  ## DESeq2 ----
  tar_target(
    deseq_raw_results,
    deseq(
      se,
      log2fc_threshold = log2fc_threshold,
      pseudocount = deseq_pseudocount,
      min_per_group_prevalence = deseq_min_per_group_prevalence
    ),
    pattern = map(se)
  ),
  tar_target(deseq_combined_results, collect_deseq_results(deseq_raw_results)),
  tar_target(deseq_results, finalize_tests_table(deseq_combined_results)),
  tar_target(
    deseq_plot_data,
    split_by_rank(
      deseq_results,
      se_ranks,
      provenance = list(
        test = "DESeq2",
        .DESeq2_filter = str_c(
          ifelse(
            deseq_pseudocount > 0L,
            str_c("pseudocount=+", deseq_pseudocount, ", "),
            ""
          ),
          ifelse(
            attr(deseq_results, "size_factors") != "default",
            str_c("size_factors = ", attr(deseq_results, "size_factors"), ", "),
            ""
          ),
          "|log₂FC| >",
          log2fc_threshold,
          ", p-value ≤",
          attr(deseq_results, "p_value_filter"),
          ifelse(
            attr(deseq_results, "min_per_group_prevalence") > 0.0,
            str_c(", per-group-prevalence ≥", attr(deseq_results, "min_per_group_prevalence") * 100.0, "%"),
            ""
          )
        )
      )
    ),
    pattern = map(se_ranks)
  ),
  tar_target(
    deseq_plot,
    plot_deseq(deseq_plot_data, se_ranks, main_category, theme),
    pattern = map(deseq_plot_data, se_ranks),
    packages = c("ggplot2", "patchwork")
  ),
  tar_target(deseq_plot_file, save_plot(deseq_plot, plots_dir_name), pattern = map(deseq_plot), format = "file"),

  ## Final ----
  tar_target(feature_tests, dplyr::bind_rows(deseq_results, maaslin_results)),
  tar_target(
    feature_tests_file,
    write_tsv(feature_tests, path(results_dir_name, str_c(file_prefix, "feature_tests", sep = "_"), ext = "tsv")),
    format = "file"
  ),

  # summary report ----
  tar_target(
    summary_report,
    make_summary_report(
      base_provenance,
      pipeline_version,
      list(
        samples = samples_file,
        libraries = libraries_file,
        counts = counts_file,
        `library metrics` = prior_library_metrics_file,
        taxonomy = taxonomy_file
      ),
      list(
        vars = list(
          `library ID` = library_id_var,
          `biosample ID` = biosample_id_var,
          `feature ID` = feature_id_var,
          `absolute abundance factor` = absolute_abundance_factor
        ),
        desirables = desirables,
        undesirables = undesirables,
        goods_coverage_min = goods_coverage_min,
        yield_min = yield_min,
        yield_max = yield_max,
        prevalence_filter = prevalence_filter,
        ra_filter = ra_filter
      ),
      config,
      se_summary
    )
  ),
  tar_target(
    summary_report_file,
    write_text(summary_report, path(results_dir_name, str_c(file_prefix, "summary", sep = "_"), ext = "md")),
    format = "file"
  ),

  # phony targets ----
  tar_target(
    essentials,
    list(
      filtered_features_file,
      filtered_samples_table_file,
      se_file,
      se_flat_file,
      ps_file,
      library_metrics_file,
      biosample_metrics_file,
      biosample_metrics_last_file,
      metrics_summary_file,
      metrics_summary_plot_file,
      metrics_plot_file,
      bubble_plot_data_file,
      bubble_plot_file,
      alpha_diversity_file,
      summary_report_file,
      feature_tests_file,
      deseq_plot_file
    )
  )
)
