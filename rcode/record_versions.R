# Record the software versions behind the rendered site (writes VERSIONS.md)

files <- c(Sys.glob("Week*.Rmd"), Sys.glob("Bonus*.Rmd"), "index.Rmd", "schedule.Rmd",
           Sys.glob("lecture_notes/*.R"), Sys.glob("lecture_notes/*.Rmd"), Sys.glob("rcode/sim_*.R"),
           Sys.glob("labs/*.Rmd"), Sys.glob("labs/answer_keys/*.Rmd"), Sys.glob("wod/*.Rmd"), Sys.glob("wod/answer_keys/*.Rmd"))
txt <- unlist(lapply(files, readLines, warn = FALSE, encoding = "UTF-8"))
pk <- unique(c(unlist(regmatches(txt, gregexpr("(?<=library\\()[A-Za-z0-9.]+|(?<=require\\()[A-Za-z0-9.]+|\\b[A-Za-z][A-Za-z0-9.]+(?=::)", txt, perl = TRUE))),
               "rmarkdown", "knitr", "tibble", "htmltools"))
ip <- installed.packages()
base_pk <- rownames(ip)[!is.na(ip[, "Priority"]) & ip[, "Priority"] == "base"]
pk <- sort(setdiff(pk, base_pk))
have <- pk %in% rownames(ip)
ver <- ifelse(have, ip[match(pk, rownames(ip)), "Version"], "NOT INSTALLED")
cmd <- tryCatch(as.character(cmdstanr::cmdstan_version()), error = function(e) "not found")
tex <- tryCatch(system("pdflatex --version", intern = TRUE)[1], error = function(e) "not found")
out <- c("# Software versions, Fall 2026",
  "", paste0("Recorded ", format(Sys.Date(), "%b. %d, %Y"), " on the machine that rendered the course site"),
  "and handouts. Regenerate with `rcode/record_versions.R`.", "",
  paste0("- ", R.version.string), paste0("- Platform: ", R.version$platform, ", ", Sys.info()[["sysname"]], " ", Sys.info()[["release"]]),
  paste0("- pandoc ", as.character(rmarkdown::pandoc_version())),
  paste0("- CmdStan ", cmd), paste0("- LaTeX: ", tex), "",
  "## R packages used by the pages, scripts, and handouts", "",
  "| Package | Version |", "|:--------|:--------|", paste0("| ", pk, " | ", ver, " |"), "")
writeLines(out, "VERSIONS.md")
cat(sum(have), "packages;", sum(!have), "not installed:", pk[!have], "\n")
