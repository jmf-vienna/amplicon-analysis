force_valid_file_name <- function(x) {
  x |>
    stringr::str_replace_all("[^a-zA-Z0-9.-]+", "_") |>
    stringr::str_remove("_$")
}

find_one_file <- function(path, glob = NULL, regexp = NULL, verbose = TRUE) {
  res <- dir_ls(path, type = c("file", "symlink"), glob = glob, regexp = regexp)

  if (!is_string(res)) {
    cli_abort("Expected exactly one file matching the pattern {.arg {glob}{regexp}} in {.path {path}}, but found {?/none/}{.file {res}} instead!")
  }

  if (verbose) {
    cli_alert("found {.file {res}}")
  }

  res
}

smart_read_tsv <- function(file, ..., bool = "character", skip_empty = FALSE) {
  res <- readr::read_tsv(file, ...)

  if (skip_empty && vctrs::vec_is_empty(res)) {
    cli::cli_alert_warning("{.file {file}} is empty")
    return()
  }

  if (identical(bool, "character")) {
    res <- dplyr::mutate(res, across(where(is.logical), as.character))
  }

  res
}

dir_create <- function(path) {
  fs::dir_create(path, mode = Sys.getenv("DIR_CREATE_MODE", "u=rwx,go=rx"))
}

prepare_export <- function(file) {
  file |>
    fs::path_dir() |>
    dir_create()
}

write_rd <- function(x, file) {
  res <- write_qs2(x, fs::path(file, ext = "qs2"))

  if (identical(Sys.getenv("EXPORT_RDS"), "yes")) {
    res <- c(
      res,
      write_rds(x, fs::path(file, ext = "rds"))
    )
  }

  res
}

write_rds <- function(x, file) {
  prepare_export(file)
  saveRDS(x, file)
  cli::cli_alert("RDS saved to {.file {file}}")
  file
}

write_qs2 <- function(x, file) {
  prepare_export(file)
  qs2::qs_save(x, file)
  cli::cli_alert("QS2 saved to {.file {file}}")
  file
}

write_tsv <- function(x, file, na = "invisible") {
  if (is.null(x)) {
    return()
  }

  prepare_export(file)

  rlang::arg_match0(na, c("invisible", "explicit"))
  na <- dplyr::case_when(
    na == "invisible" ~ "",
    na == "explicit" ~ "NA"
  )

  readr::write_tsv(x, file, na = na)
  cli::cli_alert("table saved to {.file {file}}")
  file
}

save_table <- function(x, dir_name, ...) {
  if (is.null(x)) {
    return(invisible())
  }

  file <- fs::path(dir_name, provenance_as_file_name(x), ext = "tsv")
  prepare_export(file)

  invisible(write_tsv(x, file, ...))
}

write_text <- function(x, file) {
  prepare_export(file)
  cat(x, file = file)
  cli::cli_alert("text saved to {.file {file}}")
  file
}
