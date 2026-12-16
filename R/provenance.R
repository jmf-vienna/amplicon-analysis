get_provenance <- function(x) {
  attr(x, "provenance", exact = TRUE) |> as.list()
}

set_provenance <- function(x, provenance) {
  attr(x, "provenance") <- provenance
  invisible(x)
}

update_provenance <- function(x, source = NULL, new = list()) {
  get_provenance(x) |>
    modifyList(get_provenance(source)) |>
    modifyList(new) |>
    set_provenance(x, provenance = _)
}

provenance_as_short_title <- function(x, collapse = "/") {
  x |>
    get_provenance() |>
    unlist() |>
    tail(-2L) |>
    stringr::str_c(collapse = collapse)
}

provenance_as_tibble <- function(x) {
  x |>
    get_provenance() |>
    purrr::list_flatten(name_spec = "{outer} {inner}") |>
    tibble::as_tibble()
}

get_trimmed_provenance <- function(x) {
  x |>
    get_provenance() |>
    purrr::discard(\(x) rlang::is_scalar_character(x) && stringr::str_ends(x, "_ID")) |>
    purrr::imap(\(x, n) if (n == "assay type" && x == "counts") NULL else x) |>
    purrr::compact()
}

provenance_as_file_name <- function(x) {
  x |>
    get_trimmed_provenance() |>
    # remove "hidden" names, e.g., .DESeq2_filter
    purrr::discard_at(\(x) stringr::str_starts(x, "[.]")) |>
    as_file_name()
}

as_file_name <- function(x) {
  x |>
    purrr::map(\(x) {
      stringr::str_c(
        names(x),
        x |> stringr::str_remove(" \\(.+\\)$"),
        sep = "_",
        collapse = "_"
      )
    }) |>
    stringr::str_flatten("_") |>
    stringr::str_replace_all("Good’s Coverage ≥", "min GC") |>
    stringr::str_replace_all("≤", "lte") |>
    stringr::str_replace_all("≥", "gte") |>
    stringr::str_replace_all("\\+", " plus ") |>
    force_valid_file_name()
}

as_title <- function(x, collapse = " | ") {
  x <-
    x |>
    unlist()

  n <-
    x |>
    names() |>
    stringr::str_remove("^[^.]+[.]") |>
    # remove "hidden" names, e.g., .DESeq2_filter
    stringr::str_remove("^[.].+")

  stringr::str_c(n, dplyr::if_else(stringr::str_length(n) > 0L, ": ", ""), x) |>
    stringr::str_replace("(≤|≥): ", "\\1") |>
    stringr::str_flatten(collapse)
}

plot_titles <- function(plot, title_n = 2L, title = NULL, subtitle = NULL, subtitles = NULL, center = FALSE, ...) {
  provenance <-
    plot |>
    get_trimmed_provenance() |>
    list_assign(
      aesthetics = zap(),
      ...
    )

  # trim "project:" from the title
  names(provenance)[[1L]] <- ""

  title_text <-
    provenance |>
    head(title_n) |>
    c(glue::glue_data(get_provenance(plot), title)) |>
    as_title()

  subtitle_text <- c(
    provenance |> tail(-title_n) |> c(subtitle) |> as_title(),
    c(glue::glue_data(get_provenance(plot), subtitles))
  ) |>
    stringr::str_flatten("\n")

  plot <- plot + ggplot2::labs(title = title_text)

  if (stringr::str_length(subtitle_text) > 0L) {
    plot <- plot + ggplot2::labs(subtitle = subtitle_text)
  }

  if (isTRUE(center)) {
    plot <- plot +
      theme(
        plot.title = element_text(hjust = 0.5),
        plot.subtitle = element_text(hjust = 0.5)
      )
  }

  plot
}
