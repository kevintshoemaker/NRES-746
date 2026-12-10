# md_table(): print a data frame (usually a tribble) as a markdown table
#
# Cells are passed to pandoc as markdown, so math ($...$), `code`, and
# [links](url) work in HTML, PDF, and Word alike. Write cells that contain a
# backslash as raw strings, r"($\sigma_e$)", so LaTeX needs no doubling.
#
#   widths  relative column widths (any units); default: longest cell
#   align   "l", "c", or "r", one value or one per column
md_table <- function(x, widths = NULL, align = "l") {
  x <- as.data.frame(lapply(x, as.character), check.names = FALSE,
                     stringsAsFactors = FALSE, col.names = names(x))
  names(x) <- trimws(names(x))
  esc <- function(v) gsub("(?<!\\\\)\\|", "\\\\|", v, perl = TRUE)
  x[] <- lapply(x, esc)
  if (is.null(widths)) {
    widths <- vapply(seq_along(x), function(j) max(nchar(c(names(x)[j], x[[j]]))), 1)
  }
  stopifnot(length(widths) == ncol(x))
  align <- rep_len(align, ncol(x))
  rule <- vapply(seq_along(x), function(j) {
    dashes <- strrep("-", max(3, widths[j]))
    switch(align[j], l = paste0(":", dashes), r = paste0(dashes, ":"),
           c = paste0(":", dashes, ":"), dashes)
  }, "")
  row <- function(v) paste0("| ", paste(v, collapse = " | "), " |")
  lines <- c(row(esc(names(x))), paste0("|", paste(rule, collapse = "|"), "|"),
             apply(x, 1, row))
  knitr::asis_output(paste0("\n", paste(lines, collapse = "\n"), "\n"))
}
