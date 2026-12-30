# Test the VMR workflow on six larvae per group across three plates.
# Open this file in RStudio and click Source, or run Rscript run_example.R.
# The example refits all corrections. Its results are illustrative only.

local({
  # Find the two sample files relative to this script, including in RStudio.
  files <- unlist(lapply(rev(sys.frames()), function(f) {
    if (is.character(f$ofile) && length(f$ofile) == 1L) f$ofile
  }), use.names = FALSE)
  args <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  paths <- c(files, gsub("~+~", " ", sub("^--file=", "", args), fixed = TRUE))
  roots <- unique(c(dirname(as.character(paths)), getwd()))
  ok <- roots[file.exists(file.path(roots, "sample_data", "Figure7.csv")) &
              file.exists(file.path(roots, "sample_data", "VMR_S4.csv"))]
  if (!length(ok)) stop("Extract the entire repository and run run_example.R from it.")
  root <- normalizePath(ok[1], winslash = "/")

  scripts <- file.path(root, "full_analysis", c("Figure7.R", "VMR_S4.R"))
  if (!all(file.exists(scripts))) stop("Keep the full_analysis folder beside run_example.R.")
  required <- c("Hotelling", "corpcor", "openxlsx")
  missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) {
    stop('First install packages in the R console with install.packages(c("',
         paste(missing, collapse = '", "'), '"))', call. = FALSE)
  }
  # Never overwrite an earlier run.
  out <- file.path(root, "example_output")
  i <- 1L
  while (file.exists(out)) {
    i <- i + 1L
    out <- file.path(root, paste0("example_output_", i))
  }
  if (!dir.create(out)) stop("Choose a writable location for the extracted repository.")

  # Figure 7
  run_fig7_sample <- function(root, out) {
    # Load definitions from the archived script without running its private-file I/O.
    src <- parse(file = file.path(root, "full_analysis", "Figure7.R"), keep.source = FALSE)
    stopifnot(length(src) == 1L, identical(src[[1]][[1]], quote(local)))
    study <- new.env(parent = globalenv())
    design <- c("drugs", "doses", "groups", "windows", "window_names", "value_cols",
                "pairs_ij", "times", "plate_codes", "bins", "cols")
    for (e in as.list(src[[1]][[2]])[-1]) {
      if (is.call(e) && identical(e[[1]], quote(`<-`)) && is.symbol(e[[2]]) &&
          (as.character(e[[2]]) %in% design || is.call(e[[3]]) &&
           identical(e[[3]][[1]], quote(`function`)))) eval(e, study)
    }
    stopifnot(all(design %in% ls(study)))

    # The sample CSV combines tracking records, plate assignments and light levels.
    d <- read.csv(file.path(root, "sample_data", "Figure7.csv"),
                  stringsAsFactors = FALSE, na.strings = c("", "NA"))
    d$id <- paste(d$series, d$plate, d$well, sep = "_")
    light <- unique(d[c("well", "well_light")])
    fish <- unique(d[c("id", "series", "plate", "group")])
    stopifnot(nrow(fish) == 66L, !anyDuplicated(fish$id), !anyDuplicated(light$well),
              all(is.finite(light$well_light)), all(light$well_light > 0),
              all(d$series %in% study$drugs), all(d$plate %in% 1:3),
              all(grepl("^[A-H](0[1-9]|1[012])$", d$well)), !"ART_1_D02" %in% fish$id,
              all(d$pn %in% study$bins), !anyDuplicated(d[c("id","pn")]),
              all(table(d$id) == length(study$bins)), all(is.finite(d$distance_mm)),
              all(d$distance_mm >= 0), all(is.na(d$lardur) == (d$series == "ART")))
    study$intensity <- setNames(light$well_light, light$well)
    study$read_run <- function(k, b) {
      x <- d[d$series == study$drugs[k] & d$plate == b, ]
      codes <- sub("\u00b5", "u", study$plate_codes[[k]], fixed = TRUE)
      g <- match(x$group, codes)
      wells <- !duplicated(x$well)
      stopifnot(!anyNA(g), all(tabulate(g[wells], length(codes)) == 2L))
      data.frame(batch = b, well = x$well, g = g, pn = x$pn,
                 mm = x$distance_mm, duration = x$lardur)
    }
    obs <- do.call(rbind, lapply(1:3, study$rebuild))
    study$sample_keys <- fish$id[!fish$group %in% c("4 uM", "0.06 uM")]
    study$sample_bins <- nrow(obs)
    stopifnot(length(study$sample_keys) == 54L)
    csv <- file.path(out, "Figure7_data.csv")
    write.csv(obs, csv, row.names = FALSE)

    # Exact in-memory substitutions for cohort checks and presentation only.
    # Fail if an expected expression changes in the archived study script.
    adapt <- function(name, before, after, expected = 1L) {
      hits <- 0L
      walk <- function(x) {
        if (identical(x, before)) {
          hits <<- hits + 1L
          return(after)
        }
        if (is.call(x)) as.call(lapply(x, walk)) else x
      }
      f <- study[[name]]
      body(f) <- walk(body(f))
      if (hits != expected) stop("Unexpected expression in Figure7.R: ", name)
      study[[name]] <- f
    }
    adapt("load_data", 34902L, quote(sample_bins))
    adapt("load_data", 575L, 54L)
    adapt("load_data", 562L, 54L)
    adapt("load_data", quote(all(c("ART_2_D02", "ART_3_A03", "DHA_3_H05") %in% key)),
          quote(setequal(key, sample_keys)))
    adapt("validate_vmrs", quote(rbind(c(60,68,64), c(61,62,60), c(66,67,67))), matrix(6L,3,3))
    adapt("validate_vmrs", quote(rbind(c(55,66,61), c(58,62,60), c(66,67,67))), matrix(6L,3,3))
    adapt("validate_vmrs", 34902, quote(sample_bins))
    adapt("save_tables", 575L, 54L, 3L)
    adapt("save_tables", 562L, 54L)
    adapt("save_tables", quote(span(sh, 3, 2:n, sh, note)),
          quote(span(sh, 3, 2:n, "Example only | Six larvae per group", note)))
    adapt("save_tables", paste0("Each drug included three batches. DHA used batches 1\u20133. ",
          "ART excluded one vehicle-treated mutant (batch 1, D02)."),
          "Two larvae per group were selected from each of three plates. These tests illustrate the workflow.")

    # Analyze the refitted subset. Preserve all study windows
    # and tests, including all 27 profile tests and all three BH families.
    res <- study$analyze_vmrs(study$load_data(csv), do_profiles = TRUE)
    study$validate_vmrs(res)
    stopifnot(all(is.finite(res$hotelling$T2)), all(is.finite(res$curves$sem_mm)),
              all(is.finite(res$summary$kw_p)), all(res$hotelling$p_raw >= 0),
              all(res$dunn$p_raw >= 0), all(res$box_statistics$n == 6L))

    # The full-cohort panel E axis break is specific to the full data.
    adapt("draw_boxes", quote(split <- (k == 2)), quote(split <- FALSE))
    adapt("draw_boxes", quote(yt <- c(0,2,4,6)),
          quote(yt <- pretty(range(0, data$box_statistics[data$box_statistics$drug == drugs[k],
                                                          c("min","max")]), n = 5)))
    adapt("draw_boxes", quote(if (k == 1) c(0,6.22) else c(-.10,6.55)),
          quote(extendrange(yt, f = .03)))
    adapt("draw_curve", quote(list(seq(1.5, 3, .5), 2:4, seq(.5, 2.5, .5))[[k]]),
          quote(pretty(extent, n = 5)))
    adapt("draw_figure", "Panel E uses a split y-axis. The 11\u201320 s window was exploratory.",
          "Example only: six real larvae per group.")
    study$draw_figure(res, file.path(out, "Figure7_R.pdf"))
    study$save_tables(res, out)
    invisible(res)
  }

  # Supplementary Figure 4. Adapt the input and output of the archived script in
  # memory. The study file is unchanged and its full-cohort runner is never called.
  run_s4_sample <- function(root, out) {
    old <- options(OutDec = ".", digits = 15)
    on.exit(options(old), add = TRUE)
    src <- readLines(file.path(root, "full_analysis", "VMR_S4.R"), encoding = "UTF-8")
    edit <- function(from, to) {
      pos <- grep(from, src, fixed = TRUE)
      if (length(pos) != 1L) stop("Unexpected VMR_S4.R source near ", from)
      src[pos] <<- sub(from, to, src[pos], fixed = TRUE)
    }

    # The original approximate F test requires p < nx + ny - 1. Only the
    # 50-bin comparison fails this condition. Retain its rows for the workbook.
    guard <- "stopifnot(p == ncol(y), nx + ny - 1 > p, nx > 1, ny > 1)"
    edit(guard, paste(
      "if (p == 50L && ncol(y) == 50L && nx == 6L && ny == 6L)",
      "  return(data.frame(T2=NA_real_, F=NA_real_, df1=p, df2=NA_real_, raw_p=NA_real_))",
      guard, sep = "\n"))
    edit('p.adjust(p, method = "BH")', 'p.adjust(p, method = "BH", n = sum(!is.na(p)))')

    # Adapt the fixed study layout to the sample. Keep all axis checks.
    edit("a$sem_mm > 0.6", "a$sem_mm > lo_a")
    edit("a$sem_mm < 3.65", "a$sem_mm < hi_a")
    edit("(mm - 0.6) * (bottom - 347) / (3.65 - 0.6)",
         "(mm - lo_a) * (bottom - 347) / (hi_a - lo_a)")
    edit("seq(1, 3.5, by = 0.5)", "ticks_a")
    edit("  panel_a()", '  lab("Supplementary Fig. 4  |  Test subset, six larvae per group", 298, 292, 11, TRUE)\n  panel_a()')
    edit("Supplementary Fig. 4\" else", "Fig. S4 subset (n = 6/group)\" else")
    edit("keepNA = FALSE", 'keepNA = TRUE, na.string = "NA"')
    edit("covers three windows", "covers only 1-3 s and 4-10 s")
    reason <- "NA = no Hotelling test for 11-60 s. This window has 50 bins. With six larvae per group, the F approximation allows at most ten."
    edit('The 11\\u201360 s profile comparison is exploratory. It uses 50 time points and a shrinkage estimate of covariance.', reason)
    edit('Only Dunn labels appear on the box plots.', 'NA = 50 bins exceed the sample limit for Hotelling. BH covers the two early windows per pair.')
    edit("e, c(72,144)", "e, which(diff(e$run) != 0)")

    code <- parse(text = src)
    stopifnot(identical(code[[length(code)]], quote(VMR_S4_results <- run_s4())))
    api <- new.env(parent = globalenv())
    eval(code[-length(code)], envir = api)
    api$dot_layout <- lapply(api$dot_layout, function(win) lapply(win, head, 6L))

    # Adapt the combined CSV to the original reader's output. Retain lardur
    # for the original 0.9-s tracking filter and all measurement bins for fitting.
    api$s4_read <- function(root) {
      u <- read.csv(file.path(root, "sample_data", "VMR_S4.csv"), stringsAsFactors = FALSE)
      groups <- c(WT = "Gmc500", "19ins" = "Pde6b19ins", "20ins" = "Pde6b20ins")
      ids <- unique(u[c("plate", "well", "group", "well_light")])
      bins <- c(1740:1799, 5340:5460)
      stopifnot(!anyNA(u), all(u$series == "fish-water"), setequal(ids$plate, 1:3),
                setequal(ids$group, names(groups)), all(table(ids$plate, ids$group) == 2L),
                !anyDuplicated(ids[c("plate","well")]), !anyDuplicated(u[c("plate","well","pn")]),
                nrow(u) == 18L * length(bins), setequal(u$pn, bins),
                all(is.finite(u$distance_mm)), all(u$distance_mm >= 0), all(is.finite(u$lardur)),
                all(is.finite(u$well_light)), all(u$well_light > 0))
      d <- data.frame(run = u$plate, well = u$well, group = unname(groups[u$group]),
                      pn = u$pn, lardur = u$lardur, lardist = u$distance_mm, well_light = u$well_light)
      d[order(d$run, d$pn, d$well), ]
    }
    x <- api$s4_analyse(root)
    tables <- api$s4_tables(x)
    late <- x$hotelling$window == "11-60 s"
    stopifnot(nrow(x$per_fish) == 18L, all(x$eligibility$late_box), all(x$median_ci$n == 6L),
              !anyNA(x$plot_data), sum(x$curves$n) == nrow(x$plot_data),
              nrow(x$dunn) == 9L, all(is.finite(x$dunn$holm_p)), sum(late) == 3L,
              sum(!late) == 6L, all(is.na(x$hotelling$raw_p) == late),
              all(is.na(x$hotelling$bh_p) == late), all(is.finite(x$hotelling$bh_p[!late])))
    bounds <- with(x$curves, range(mean_mm - sem_mm, mean_mm + sem_mm))
    api$lo_a <- floor(2 * bounds[1]) / 2 - 0.05
    api$hi_a <- ceiling(2 * bounds[2]) / 2 + 0.05
    api$ticks_a <- seq(api$lo_a + 0.05, api$hi_a - 0.05, by = if (diff(bounds) > 5) 1 else 0.5)
    write.csv(x$plot_data, file.path(out, "VMR_S4_data.csv"), row.names = FALSE, na = "")
    api$draw_s4(out, x$curves, x$per_fish, x$box_summary, x$dunn)
    api$s4_excel(x, tables, file.path(out, "VMR_S4_results.xlsx"))
    invisible(c(x, tables))
  }

  message("Analyzing Figure 7 ...")
  fig <- run_fig7_sample(root, out)
  message("Analyzing Supplementary Figure 4 ...")
  sup <- run_s4_sample(root, out)
  expected <- c("Figure7_R.pdf", "VMR_S4_BG_A4.pdf", "Figure7_data.csv",
                "VMR_S4_data.csv", "Figure7_results.xlsx", "VMR_S4_results.xlsx")
  stopifnot(all(file.size(file.path(out, expected)) > 0),
            nrow(fig$hotelling) == 27L, nrow(fig$dunn) == 27L,
            all(is.finite(fig$hotelling$p_raw)), all(is.finite(fig$dunn$p_raw)),
            all(is.finite(sup$dunn$holm_p)))
  common <- c("Box plots", "Pairwise", "Larvae", "Curves")
  stopifnot(setequal(openxlsx::getSheetNames(file.path(out, expected[5])),
                    c(common, "Figure 7", "Peaks")),
            setequal(openxlsx::getSheetNames(file.path(out, expected[6])),
                    c(common, "Comparison", "Description", "Tracking QC")))
  message("PASS - sample analysis completed. Two PDFs, two workbooks and two CSV files in ", out)
  message("Example only. Supplementary Figure 4: 11-60 s Hotelling tests are NA ",
          "(50 bins, six larvae per group). All window-mean tests are included.")
  invisible(NULL)
})
