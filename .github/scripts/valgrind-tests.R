library(testthat)
library(IntegMultiReg)

group <- Sys.getenv("IMR_VALGRIND_GROUP")
stopifnot(group %in% c("cv", "other"))
output_dir <- Sys.getenv("IMR_VALGRIND_OUTPUT_DIR", Sys.getenv("RUNNER_TEMP"))
stopifnot(nzchar(output_dir), dir.exists(output_dir))
writeLines(as.character(Sys.getpid()), file.path(output_dir, "valgrind-r.pid"))

all_files <- list.files("testthat", pattern = "^test.*\\.[rR]$")
selected_files <- if (group == "cv") "test-cv.R" else setdiff(all_files, "test-cv.R")
stopifnot(length(selected_files) > 0L, all(selected_files %in% all_files))
cat("Valgrind group:", group, "\n")
cat("Selected files:", paste(selected_files, collapse = ", "), "\n")
flush.console()

TimedReporter <- R6::R6Class(
  "TimedReporter",
  inherit = testthat::SummaryReporter,
  public = list(
    started = NULL,
    start_test = function(context, test) {
      self$started <- proc.time()[["elapsed"]]
      cat("\nSTART ", context, ": ", test, "\n", sep = "")
      flush.console()
    },
    end_test = function(context, test) {
      elapsed <- proc.time()[["elapsed"]] - self$started
      cat("\nDONE ", context, ": ", test, " (",
          sprintf("%.2f", elapsed), " s)\n", sep = "")
      flush.console()
    }
  )
)

result <- test_check(
  "IntegMultiReg", reporter = TimedReporter$new(),
  filter = "^cv$", invert = identical(group, "other"),
  stop_on_failure = TRUE, stop_on_warning = TRUE
)
detail <- as.data.frame(result)
stopifnot(setequal(selected_files, unique(detail$file)))
counts <- colSums(detail[c("failed", "warning", "skipped", "passed")])
print(counts)
write.csv(detail[, setdiff(names(detail), "result")],
          file.path(output_dir, paste0("valgrind-", group, "-test-timings.csv")),
          row.names = FALSE)
write.csv(data.frame(group = group, as.list(counts), check.names = FALSE),
          file.path(output_dir, paste0("valgrind-", group, "-test-counts.csv")),
          row.names = FALSE)
write.csv(data.frame(group = group, file = selected_files),
          file.path(output_dir, paste0("valgrind-", group, "-test-files.csv")),
          row.names = FALSE)
stopifnot(counts[["failed"]] == 0L, counts[["warning"]] == 0L,
          counts[["skipped"]] == 0L, counts[["passed"]] > 0L)
