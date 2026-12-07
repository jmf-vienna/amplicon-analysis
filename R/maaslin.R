maaslin <- function(se, output_folder = fs::path("results")) {
  analyze <- purrr::pluck(se, attr_getter("analyze"))

  if (is.null(analyze)) {
    return(invisible())
  }

  loadNamespace(class(se))

  full_output_folder <- fs::path(output_folder, "MaAsLin2", provenance_as_file_name(se))
  dir_create(full_output_folder)
  usethis::use_git_ignore(c("maaslin2.log", "*.rds", "*.pdf", "*.png"), fs::path(output_folder, "MaAsLin2"))

  obj <- Maaslin2::Maaslin2(
    input_data = se |> SummarizedExperiment::assay() |> as.data.frame(),
    input_metadata = se |> SummarizedExperiment::colData() |> as.data.frame(),
    output = full_output_folder,
    fixed_effects = purrr::pluck(analyze, "category")
  )

  print(obj)
}
