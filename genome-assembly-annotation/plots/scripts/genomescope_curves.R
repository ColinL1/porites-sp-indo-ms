#!/usr/bin/env Rscript
# GenomeScope2 with the curves of its linear plot as a table (linear_plot.curves.tsv) and the statistics line of every
# plot as text (<plot>.title.txt). Both are recorded from GenomeScope's own drawing calls.
# usage: genomescope_curves.R <kmer_db.meryl.hist> <out folder> <k> <ploidy> <initial k-mer coverage> [<W> or <W>x<H>]
#        W, H: size of the plots in pixels instead of GenomeScope's 2000 x 2000
# env: container quay.io/biocontainers/genomescope2:2.1.0--py313r44hdfd78af_0
args <- commandArgs(trailingOnly = TRUE)
hist_file <- args[1]
outdir    <- args[2]
k         <- args[3]
ploidy    <- args[4]
coverage  <- args[5]
plot_size <- if (length(args) >= 6 && nzchar(args[6])) as.numeric(strsplit(args[6], "x")[[1]]) else NA
if (length(plot_size) == 1) plot_size <- rep(plot_size, 2)

# colours of the curves in GenomeScope's linear plot
curve_names <- c("#56B4E9" = "observed", "black" = "model", "#F0E442" = "unique", "#D55E00" = "errors")

## ---- histogram: the first two columns

dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
clean_hist <- file.path(outdir, "kmer_db.meryl.hist.clean")
write.table(read.table(hist_file)[, 1:2], clean_hist, sep = " ", quote = FALSE, row.names = FALSE, col.names = FALSE)

## ---- drawing calls, recorded with the file of the active device

recorded <- new.env()
recorded$calls     <- list()
recorded$titles    <- list()
recorded$files     <- list()   # device number -> file name
recorded$plot_size <- plot_size

active_file <- function() {
  file <- recorded$files[[as.character(grDevices::dev.cur())]]
  if (is.null(file)) "" else file
}
record_call <- function(call, x, y, colour = NA_character_) {
  recorded$calls[[length(recorded$calls) + 1]] <-
    data.frame(file = active_file(), call = call, col = colour, x = x, y = y)
}

# y of lines(x, ...) and points(x, ...) is a named argument or the first unnamed one
record_curve <- function(call, x, dots) {
  unnamed <- dots[is.null(names(dots)) | names(dots) %in% c("", NA)]
  y  <- if ("y" %in% names(dots)) dots$y else if (length(unnamed)) unnamed[[1]] else NULL
  xy <- grDevices::xy.coords(x, y)
  record_call(call, xy$x, xy$y, if (is.null(dots$col)) NA_character_ else as.character(dots$col)[1])
}

trace("png", print = FALSE,
      tracer = quote(if (!anyNA(recorded$plot_size)) {
        width  <- recorded$plot_size[1]
        height <- recorded$plot_size[2]
      }),
      exit = quote(recorded$files[[as.character(grDevices::dev.cur())]] <- basename(filename)))
trace("lines", quote(record_curve("lines", x, list(...))), print = FALSE)
trace("points", quote(record_curve("points", x, list(...))), print = FALSE)
trace("abline", quote(if (!is.null(v)) record_call("abline", v, NA)), print = FALSE)
trace("title", quote(if (is.character(main) && grepl("len:", main[1])) recorded$titles[[active_file()]] <- main[1]),
      print = FALSE)

## ---- GenomeScope's command line script, run with the arguments of this script

genomescope <- readLines(Sys.which("genomescope2"))
parse_line  <- "arguments <- parser$parse_args()"
if (sum(genomescope == parse_line) != 1) {
  stop("unexpected genomescope2 script: no single '", parse_line, "' line")
}
genomescope[genomescope == parse_line] <- sprintf(
  "arguments <- parser$parse_args(c('-i', '%s', '-o', '%s', '-k', '%s', '-p', '%s', '-l', '%s'))",
  clean_hist, outdir, k, ploidy, coverage)
eval(parse(text = genomescope), envir = globalenv())

## ---- output

for (file in names(recorded$titles)) {
  writeLines(sub("^\\n+", "", recorded$titles[[file]]), file.path(outdir, sub("\\.png$", ".title.txt", file)))
}

curves <- do.call(rbind, recorded$calls)
curves <- curves[curves$file == "linear_plot.png", ]
curves$curve <- ifelse(curves$call == "abline", "peak", unname(curve_names[curves$col]))
curves <- curves[!is.na(curves$curve), c("curve", "x", "y")]
write.table(curves, file.path(outdir, "linear_plot.curves.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("curves:", paste(names(table(curves$curve)), table(curves$curve), collapse = ", "), "\n")
