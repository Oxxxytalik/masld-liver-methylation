# =============================================================================
# R/fn_utils.R
#
# Purpose
#   Helpers shared by every step: run bookkeeping (step headers, decision log,
#   key numbers), defensive checks, GEO download and sample-annotation
#   parsing. Nothing here is specific to methylation or expression.
#
# Conventions
#   - Functions never read global analysis objects; paths come from config.R
#     (RUN_DECISIONS, KEY_NUMBERS, DIRS) or are passed as arguments.
#   - A function that can fail stops with a message that says what was
#     expected, what was found and what to do next.
# =============================================================================

suppressPackageStartupMessages({
  library(data.table)    # fread() for large tables
})

# ---- Run bookkeeping -----------------------------------------------------------

#' Announce a step and reset its automatic records.
#'
#' Removes the decisions that an earlier run of the same step wrote to
#' RUN_DECISIONS, so that re-running a step never leaves stale or duplicated
#' entries. Returns the start time for `step_end()`.
#'
#' @param id    two-character step number, e.g. "04"
#' @param title short description shown in the console
step_start <- function(id, title) {
  message("\n", strrep("=", 78), "\nStep ", id, ": ", title, "\n", strrep("=", 78))
  if (file.exists(RUN_DECISIONS)) {
    old <- read.csv(RUN_DECISIONS, stringsAsFactors = FALSE, colClasses = "character")
    write.csv(old[old$step != id, , drop = FALSE], RUN_DECISIONS, row.names = FALSE)
  }
  set.seed(PARAMS$seed)   # each step is reproducible on its own, not only inside run_all.R
  Sys.time()
}

#' Close a step: report run time and save the session information.
#'
#' The session file records R and package versions used for this step, so a
#' result can always be traced to the software that produced it.
step_end <- function(id, t0) {
  writeLines(capture.output(utils::sessionInfo()),
             file.path(DIRS$logs, paste0("session_", id, ".txt")))
  message(sprintf("Step %s finished in %.1f min.",
                  id, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  invisible(TRUE)
}

#' Record a data-driven decision made by the pipeline.
#'
#' Example: "disc_liver: removed GSM1 (recorded sex disagrees with X/Y signal)".
#' Design decisions made by a person belong in docs/decision_log.csv instead.
log_decision <- function(step, decision, reason) {
  row <- data.frame(time = format(Sys.time(), "%Y-%m-%d %H:%M"), step = step,
                    decision = decision, reason = reason, stringsAsFactors = FALSE)
  write.table(row, RUN_DECISIONS, sep = ",", row.names = FALSE, qmethod = "double",
              append = file.exists(RUN_DECISIONS), col.names = !file.exists(RUN_DECISIONS))
  message("  [decision] ", decision, " | ", reason)
  invisible(row)
}

#' Record a number that will be quoted in the thesis.
#'
#' Keeps one row per (step, key): running a step again overwrites its numbers.
#' Writing numbers here, instead of copying them from the console, keeps the
#' text and the analysis in agreement.
record_number <- function(step, key, value, note = "") {
  old <- if (file.exists(KEY_NUMBERS)) {
    read.csv(KEY_NUMBERS, stringsAsFactors = FALSE, colClasses = "character")
  } else NULL
  if (!is.null(old)) old <- old[!(old$step == step & old$key == key), , drop = FALSE]
  row <- data.frame(step = step, key = key, value = as.character(value), note = note,
                    stringsAsFactors = FALSE)
  write.csv(rbind(old, row), KEY_NUMBERS, row.names = FALSE)
  invisible(row)
}

# ---- Defensive checks ------------------------------------------------------------

#' Stop unless a file produced by an earlier step exists.
#' @param path file to check
#' @param made_by the script that creates it, named in the error message
assert_file <- function(path, made_by) {
  if (!file.exists(path)) {
    stop("Missing input: ", path, "\nIt is created by ", made_by, ". Run that step first.",
         call. = FALSE)
  }
  invisible(path)
}

#' Stop unless a data frame has all the named columns.
assert_columns <- function(df, cols, what = "table") {
  miss <- setdiff(cols, names(df))
  if (length(miss)) {
    stop("The ", what, " lacks expected column(s): ", paste(miss, collapse = ", "),
         "\nColumns present: ", paste(names(df), collapse = ", "), call. = FALSE)
  }
  invisible(TRUE)
}

#' Stop with a clear message unless a condition holds.
assert_that <- function(condition, ...) {
  if (!isTRUE(condition)) stop(..., call. = FALSE)
  invisible(TRUE)
}

#' Stop unless the packages are installed, naming the step that needs them.
require_packages <- function(pkgs, why = "") {
  miss <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(miss)) {
    stop("Package(s) not installed: ", paste(miss, collapse = ", "),
         if (nzchar(why)) paste0(" (needed for ", why, ")"),
         "\nRun scripts/00_install.R.", call. = FALSE)
  }
  invisible(TRUE)
}

# ---- Small helpers ---------------------------------------------------------------

#' Convert to numeric without warnings; text such as "NA" becomes NA.
to_number <- function(x) suppressWarnings(as.numeric(x))

#' Column of a data frame, or NA when the column does not exist.
#' GEO series differ in which characteristics they report.
column_or_na <- function(df, name) {
  if (name %in% names(df)) df[[name]] else rep(NA_character_, nrow(df))
}

#' Map the diagnosis spellings used in GEO to the labels in STATUS_LEVELS.
#'
#' The comparison ignores case, spaces and punctuation, so "Healthy Obese",
#' "Healthy obese" and "HealthyObese" are the same. Any spelling that is not
#' recognised becomes "Unknown" and is reported, so that a new spelling cannot
#' pass silently.
harmonise_status <- function(x) {
  key <- gsub("[^a-z]", "", tolower(x))
  map <- c(control = "Control", normal = "Control", normalcontrol = "Control",
           healthyobese = "HealthyObese",
           nafld = "NAFLD", steatosis = "NAFLD",
           nash = "NASH",
           pbc = "PBC", psc = "PSC",
           unknown = "Unknown", na = "Unknown")
  out <- unname(map[key])
  unmapped <- unique(x[is.na(out) & !is.na(x)])
  if (length(unmapped)) {
    warning("Diagnosis labels not recognised and set to Unknown: ",
            paste(unmapped, collapse = ", "), call. = FALSE)
  }
  out[is.na(out)] <- "Unknown"
  out
}

#' Save a base-graphics figure as PNG. The plotting code is passed as `expr`.
save_png <- function(path, expr, width = 1600, height = 1200, res = 200) {
  png(path, width = width, height = height, res = res)
  on.exit(dev.off())
  force(expr)
  invisible(path)
}

# ---- GEO: locations --------------------------------------------------------------

# GEO stores series in folders of a thousand: GSE61258 lives under GSE61nnn.
geo_series_dir <- function(acc) sub("\\d{1,3}$", "nnn", acc)

geo_suppl_url <- function(acc, file) {
  sprintf("https://ftp.ncbi.nlm.nih.gov/geo/series/%s/%s/suppl/%s", geo_series_dir(acc), acc, file)
}

geo_matrix_url <- function(acc) {
  sprintf("https://ftp.ncbi.nlm.nih.gov/geo/series/%s/%s/matrix/%s_series_matrix.txt.gz",
          geo_series_dir(acc), acc, acc)
}

# ---- GEO: download with a manifest -------------------------------------------------

#' Download a file unless it is already present.
#'
#' The download goes to a temporary ".part" file that is renamed only when
#' complete, so an interrupted download is never mistaken for a finished one.
#'
#' @param min_bytes a smaller file is treated as a failed download (GEO
#'   returns a short error page instead of a missing file)
download_if_missing <- function(url, dest, min_bytes = 1000) {
  if (file.exists(dest) && file.size(dest) >= min_bytes) {
    message(sprintf("  present: %s (%.1f MB)", basename(dest), file.size(dest) / 1e6))
    return(invisible(dest))
  }
  dir.create(dirname(dest), showWarnings = FALSE, recursive = TRUE)
  message("  downloading: ", basename(dest))
  old <- options(timeout = max(3600, getOption("timeout")))   # large files need more than 60 s
  on.exit(options(old))
  tmp <- paste0(dest, ".part")
  ok <- tryCatch({
    utils::download.file(url, tmp, mode = "wb", quiet = TRUE); TRUE
  }, error = function(e) { message("  download error: ", conditionMessage(e)); FALSE })
  if (!ok || !file.exists(tmp) || file.size(tmp) < min_bytes) {
    if (file.exists(tmp)) file.remove(tmp)
    stop("Could not download ", url,
         "\nCheck the network connection. The file can also be downloaded in a browser ",
         "and placed in ", dirname(dest), call. = FALSE)
  }
  file.rename(tmp, dest)
  message(sprintf("  done: %.1f MB", file.size(dest) / 1e6))
  invisible(dest)
}

#' Record downloaded files in a manifest and verify files recorded earlier.
#'
#' The manifest (file, size, MD5 checksum, date) documents exactly which input
#' files an analysis used. On later runs the checksum is recomputed: a file
#' that changed on disk stops the pipeline, because results could then not be
#' reproduced from the recorded inputs.
#'
#' @param files paths of downloaded files
#' @param manifest path of the manifest CSV
#' @param root paths are stored relative to this folder
update_manifest <- function(files, manifest, root) {
  files <- files[file.exists(files)]
  rel <- sub(paste0("^", gsub("([\\W])", "\\\\\\1", normalizePath(root, winslash = "/"), perl = TRUE), "/?"),
             "", normalizePath(files, winslash = "/"))
  now <- data.frame(file = rel, bytes = file.size(files),
                    md5 = unname(tools::md5sum(files)), stringsAsFactors = FALSE)
  if (file.exists(manifest)) {
    old <- read.csv(manifest, stringsAsFactors = FALSE)
    both <- merge(old, now, by = "file", suffixes = c("_recorded", "_now"))
    changed <- both$file[both$md5_recorded != both$md5_now]
    if (length(changed)) {
      stop("Input file(s) differ from the manifest: ", paste(changed, collapse = ", "),
           "\nDelete the file to download it again, or delete its manifest row if the ",
           "change is intended.", call. = FALSE)
    }
    new_rows <- now[!now$file %in% old$file, , drop = FALSE]
    if (nrow(new_rows)) new_rows$recorded <- format(Sys.Date())
    out <- rbind(old, new_rows)
  } else {
    now$recorded <- format(Sys.Date())
    out <- now
  }
  write.csv(out[order(out$file), ], manifest, row.names = FALSE)
  invisible(out)
}

# ---- GEO: sample annotation ---------------------------------------------------------

#' Sample annotation of a GEO series, one row per sample.
#'
#' Reads the "brief text" view of all samples of a series (about 150 KB), which
#' avoids a dependency on GEOquery. The text is cached, so later runs work
#' offline and always see the same annotation.
#'
#' @return data frame with columns gsm, title, platform, source, series and one
#'   column per sample characteristic. Characteristic names are lower-cased,
#'   e.g. "bmi", "diseasestatus", "bariatric surgery".
geo_sample_annotation <- function(acc, cache_dir) {
  cache <- file.path(cache_dir, paste0(acc, "_samples.txt"))
  if (file.exists(cache)) {
    lines <- readLines(cache, warn = FALSE, encoding = "UTF-8")
  } else {
    url <- sprintf("https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=%s&targ=gsm&form=text&view=brief", acc)
    lines <- readLines(url, warn = FALSE, encoding = "UTF-8")
    dir.create(cache_dir, showWarnings = FALSE, recursive = TRUE)
    writeLines(lines, cache)
  }
  parse_geo_sample_annotation(lines, acc)
}

#' Parse the GEO text format: blocks that start with "^SAMPLE = GSM...".
#'
#' Each "!Sample_characteristics_ch1 = key: value" line becomes a column named
#' by the lower-cased key. Samples that lack a characteristic get NA.
parse_geo_sample_annotation <- function(lines, acc = "") {
  lines <- sub("\r$", "", lines)
  starts <- grep("^\\^SAMPLE", lines)
  if (!length(starts)) {
    stop("GEO returned no samples for ", acc, ". Check the network connection or proxy.", call. = FALSE)
  }
  ends <- c(starts[-1] - 1, length(lines))
  records <- lapply(seq_along(starts), function(i) {
    block <- lines[starts[i]:ends[i]]
    first <- function(tag) {
      v <- grep(paste0("^!Sample_", tag, "\\s*="), block, value = TRUE)
      if (length(v)) trimws(sub("^[^=]*=\\s*", "", v[1])) else NA_character_
    }
    rec <- list(gsm = trimws(sub("^\\^SAMPLE\\s*=\\s*", "", block[1])),
                title = first("title"), platform = first("platform_id"),
                source = first("source_name_ch1"))
    chars <- sub("^!Sample_characteristics_ch1\\s*=\\s*", "",
                 grep("^!Sample_characteristics_ch1", block, value = TRUE))
    for (ch in chars) {
      key <- tolower(trimws(sub(":.*$", "", ch)))
      rec[[key]] <- trimws(sub("^[^:]*:\\s*", "", ch))
    }
    rec
  })
  all_keys <- unique(unlist(lapply(records, names)))
  out <- as.data.frame(lapply(setNames(all_keys, all_keys), function(k) {
    vapply(records, function(r) if (is.null(r[[k]])) NA_character_ else as.character(r[[k]]), character(1))
  }), check.names = FALSE, stringsAsFactors = FALSE)
  out$series <- acc
  out
}

# ---- GEO: first rows of a series matrix ---------------------------------------------

#' Sample identifiers, titles and the first data rows of a series matrix.
#'
#' Why this exists: the signal-intensity tables label their columns with the
#' authors' own names ("Sample3", "7"), not with GEO sample identifiers. The
#' series matrix holds the beta values GEO shows for each GSM. Comparing a few
#' rows of both tells which column is which sample (see
#' match_columns_by_value() in fn_methylation.R).
#'
#' Only the beginning of the file is read; a 450K series matrix is 50-250 MB.
#' The result is cached as a small .rds file so later runs work offline.
#'
#' @param local_file optional path of an already downloaded series matrix
#' @return list(gsm, title = named by gsm, values = matrix probes x gsm)
series_matrix_head <- function(acc, cache_dir, local_file = NULL, n_rows = 30) {
  cache <- file.path(cache_dir, paste0(acc, "_matrix_head.rds"))
  if (file.exists(cache)) return(readRDS(cache))

  con <- if (!is.null(local_file) && file.exists(local_file)) {
    gzcon(file(local_file, open = "rb"))
  } else {
    gzcon(url(geo_matrix_url(acc), open = "rb"))
  }
  on.exit(close(con))

  titles <- gsm <- header <- NULL
  rows <- character(0)
  in_table <- FALSE
  repeat {
    chunk <- readLines(con, n = 500, warn = FALSE)
    if (!length(chunk)) break
    for (l in chunk) {
      if (!in_table) {
        if (startsWith(l, "!Sample_title")) titles <- strsplit(l, "\t")[[1]][-1]
        if (startsWith(l, "!Sample_geo_accession")) gsm <- strsplit(l, "\t")[[1]][-1]
        if (startsWith(l, "!series_matrix_table_begin")) in_table <- TRUE
      } else if (is.null(header)) {
        header <- strsplit(l, "\t")[[1]]
      } else {
        if (startsWith(l, "!series_matrix_table_end")) break
        rows <- c(rows, l)
        if (length(rows) >= n_rows) break
      }
    }
    if (length(rows) >= n_rows || (in_table && length(chunk) < 500)) break
  }
  assert_that(!is.null(gsm) && length(rows) > 0,
              "Could not read the series matrix of ", acc, ": no sample identifiers or no data rows found.")

  unquote <- function(v) gsub('"', "", v)
  gsm <- unquote(gsm); titles <- unquote(titles); header <- unquote(header)
  fields <- strsplit(rows, "\t")
  ids <- unquote(vapply(fields, `[`, "", 1))
  values <- do.call(rbind, lapply(fields, function(r) to_number(unquote(r[-1]))))
  dimnames(values) <- list(ids, header[-1])

  out <- list(gsm = gsm, title = setNames(titles, gsm), values = values)
  dir.create(cache_dir, showWarnings = FALSE, recursive = TRUE)
  saveRDS(out, cache)
  out
}
