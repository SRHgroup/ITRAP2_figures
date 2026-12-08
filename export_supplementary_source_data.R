# Shared CSV export for the numerical source data of Supplementary Figures 1-5.
# Called after plotting; this does not modify the inputs or plot calculations.
write_supplementary_source_tables <- function(figure, tables, descriptions, panels,
                                      project_root = ".", notes = character()) {
  if (!requireNamespace("readr", quietly = TRUE)) stop("CSV export requires readr.")
  stopifnot(length(figure) == 1L, figure %in% 1:5, is.list(tables), length(tables) > 0L)
  prefix <- paste0("SupplementaryFigure", figure)
  stems <- names(tables)
  if (is.null(stems) || anyDuplicated(stems) ||
      any(!grepl(paste0("^", prefix, "[A-Za-z0-9_]+$"), stems))) {
    stop("Source-table names must be unique filename stems beginning with ", prefix)
  }
  if (!all(stems %in% names(descriptions)) || !all(stems %in% names(panels))) {
    stop("Every source table needs a description and panel identifier.")
  }
  output_dir <- file.path(project_root, "supplementary_tables")
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  stage <- tempfile(paste0(".", prefix, "_csv_"), tmpdir = output_dir)
  dir.create(stage)
  on.exit(unlink(stage, recursive = TRUE), add = TRUE)
  missing_token <- "__MISSING__"
  schema <- list()
  write_checked <- function(tab, filename) {
    if (!is.data.frame(tab)) stop(filename, " must be an explicit data.frame.")
    if (is.null(names(tab)) || anyDuplicated(names(tab)) || any(!nzchar(names(tab)))) {
      stop("Missing or duplicate column names in ", filename)
    }
    tab <- as.data.frame(tab, stringsAsFactors = FALSE, check.names = FALSE)
    tab[] <- lapply(tab, function(x) if (is.factor(x)) as.character(x) else x)
    types <- vapply(tab, typeof, character(1))
    if (any(!types %in% c("character", "integer", "double", "logical"))) {
      stop("Flatten list/unsupported columns before export: ", filename)
    }
    if (any(vapply(tab, function(x) is.character(x) && any(x == missing_token, na.rm = TRUE), logical(1)))) {
      stop("Reserved missing-value token found in ", filename)
    }
    target <- file.path(stage, filename)
    readr::write_csv(tab, target, na = missing_token, quote = "needed")
    collectors <- lapply(types, function(type) switch(type,
      character = readr::col_character(), integer = readr::col_integer(),
      double = readr::col_character(), logical = readr::col_logical()))
    reread <- readr::read_csv(target, na = missing_token, trim_ws = FALSE,
      col_types = do.call(readr::cols, collectors), name_repair = "minimal",
      show_col_types = FALSE, progress = FALSE)
    if (nrow(readr::problems(reread)) || !identical(names(tab), names(reread)) || nrow(tab) != nrow(reread)) {
      stop("CSV structure/readback failure: ", filename)
    }
    # readr's fast double parser can lose several ULPs for small p-values.
    # Validate the emitted decimal strings using R's full-precision parser.
    for (nm in names(tab)[types == "double"]) reread[[nm]] <- as.numeric(reread[[nm]])
    for (nm in names(tab)) {
      a <- tab[[nm]]; b <- reread[[nm]]
      if (is.double(a)) {
        ok <- identical(is.na(a), is.na(b)) && identical(is.nan(a), is.nan(b)) &&
          identical(is.infinite(a), is.infinite(b)) &&
          all(a[is.infinite(a)] == b[is.infinite(b)])
        finite <- is.finite(a)
        ok <- ok && all(abs(a[finite] - b[finite]) <=
          1e-15 * pmax(abs(a[finite]), abs(b[finite]), .Machine$double.xmin))
      } else ok <- identical(a, b)
      if (!isTRUE(ok)) stop("CSV value/readback failure: ", filename, " / ", nm)
    }
    data.frame(filename = filename, column = names(tab), storage_type = unname(types),
      missing_values = vapply(tab, function(x) sum(is.na(x)), integer(1)),
      stringsAsFactors = FALSE)
  }
  for (stem in stems) schema[[stem]] <- write_checked(tables[[stem]], paste0(stem, ".csv"))
  index <- data.frame(figure = figure, panel = unname(panels[stems]),
    filename = paste0(stems, ".csv"), description = unname(descriptions[stems]),
    rows = vapply(tables, nrow, integer(1)), columns = vapply(tables, ncol, integer(1)),
    generated_by = paste0(prefix, ".R"),
    md5 = unname(tools::md5sum(file.path(stage, paste0(stems, ".csv")))),
    stringsAsFactors = FALSE, row.names = NULL)
  notes <- unique(c(
    "These files contain the numerical data used to plot this supplementary figure.",
    "Rows retain source order. For heatmaps, use the explicit row/column index and key tables to restore display order.",
    "__MISSING__ denotes a missing value; literal NA labels and empty character strings are retained. Import identifier columns as text using the column schema.",
    "Numeric values are exported without display rounding. Readback checks preserve identifiers exactly and numeric values to relative tolerance 1e-15.",
    notes))
  write_checked(do.call(rbind, schema), paste0(prefix, "_source_data_columns.csv"))
  write_checked(data.frame(note = notes), paste0(prefix, "_source_data_notes.csv"))
  write_checked(index, paste0(prefix, "_source_data_index.csv"))
  # Publish the index last; it identifies this figure's complete generated set.
  files <- c(paste0(stems, ".csv"), paste0(prefix, "_source_data_columns.csv"),
             paste0(prefix, "_source_data_notes.csv"), paste0(prefix, "_source_data_index.csv"))
  for (filename in files) {
    if (!file.rename(file.path(stage, filename), file.path(output_dir, filename))) {
      stop("Unable to publish CSV: ", filename)
    }
  }
  message(prefix, ": wrote and verified ", length(stems), " source tables plus index, column schema and notes in ", output_dir)
  invisible(index)
}
