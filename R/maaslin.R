maaslin <- function(se) {
  analyze <- purrr::pluck(se, attr_getter("analyze"))

  if (is.null(analyze)) {
    return(invisible())
  }

  loadNamespace(class(se))

  obj <- Maaslin2::Maaslin2(
    input_data = se |> SummarizedExperiment::assay() |> as.data.frame(),
    input_metadata = se |> SummarizedExperiment::colData() |> as.data.frame(),
    output = "test",
    fixed_effects = purrr::pluck(analyze, "category")
  )

  print(obj)
}
