# Test the VMR workflow on five larvae per group across three plates.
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
  if (!length(ok)) stop("Keep run_example.R and the sample_data folder together.")
  root <- normalizePath(ok[1], winslash = "/")
  read_sample <- function(file) {
    d <- read.csv(file.path(root, "sample_data", file), stringsAsFactors = FALSE,
                  na.strings = c("", "NA"))
    bins <- c(1740:1799, 5340:5460)
    d$id <- paste(d$series, d$plate, d$well, sep = "_")
    stopifnot(!anyDuplicated(d[c("id", "pn")]), all(d$pn %in% bins),
              all(table(d$id) == length(bins)), all(d$plate %in% 1:3),
              all(is.finite(d$well_light)), all(d$well_light > 0),
              all(is.na(d$lardur) == (d$series == "ART")))
    d
  }
  data <- rbind(read_sample("Figure7.csv"), read_sample("VMR_S4.csv"))
  plot_groups <- list("17-AAG" = c("WT", "Mut", "2 uM"),
                      "DHA" = c("WT", "Mut", "0.125 uM"),
                      "ART" = c("WT", "Mut", "50 uM"),
                      "fish-water" = c("WT", "19ins", "20ins"))
  stopifnot(setequal(unique(data$series), names(plot_groups)))

  # The sample includes five distinct fish per group across all three runs.
  sample_fish <- unique(data[c("id", "series", "group", "plate")])
  sample_counts <- with(sample_fish, table(interaction(series, group, drop = TRUE), plate))
  if (anyDuplicated(sample_fish$id) || nrow(sample_counts) != 14L ||
      !all(rowSums(sample_counts) == 5L) || any(sample_counts == 0L)) {
    stop("Expected five larvae per group across three plates. Check both sample CSV files.")
  }

  # Normalize each series separately. Include the additional dose groups
  # during fitting, then retain only the three groups plotted for each series.
  normalize <- function(x) {
    valid <- is.finite(x$distance_mm) & x$distance_mm >= 0 &
             (x$series == "ART" | x$lardur >= 0.9)
    dark <- x[valid & x$pn < 1800, ]
    d <- x[valid & x$pn >= 5340, ]
    d$second <- d$pn - 5400L
    pre <- d$second < 0
    ref <- tapply(dark$distance_mm, dark$group, mean)
    residual <- d$distance_mm - as.numeric(ref[d$group])
    for (g in unique(d$group)) {
      i <- pre & d$group == g
      fit <- lm(distance_mm ~ well_light, data = d[i, ])
      residual[i] <- residuals(fit)
    }
    light <- residual + abs(min(residual[pre]))
    centered <- light - ave(light, d$group, d$plate, FUN = mean)
    batch <- centered + abs(min(centered))
    baseline <- tapply(batch[pre], d$group[pre], mean)
    d$normalized_mm <- batch - as.numeric(baseline[d$group]) + mean(baseline)
    aligned <- tapply(d$normalized_mm[pre], d$group[pre], mean)
    stopifnot(all(is.finite(d$normalized_mm)), diff(range(aligned)) < 1e-10)
    d
  }

  # Pooled ranks account for ties. Adjust the three two-sided Dunn tests
  # within each window of each series, as in the original analyses.
  compare_groups <- function(y, group, groups) {
    g <- factor(group, levels = groups)
    n <- as.numeric(table(g))
    stopifnot(all(n > 1))
    ranks <- rank(y, ties.method = "average")
    means <- as.numeric(tapply(ranks, g, mean))
    i <- c(1L, 2L, 1L)
    j <- c(2L, 3L, 3L)
    z <- (means[i] - means[j]) / sqrt(var(ranks) * (1/n[i] + 1/n[j]))
    p <- 2 * pnorm(-abs(z))
    data.frame(kw_p = kruskal.test(y, g)$p.value,
               group1 = groups[i], group2 = groups[j], n1 = n[i], n2 = n[j],
               dunn_p = p, dunn_holm_p = p.adjust(p, method = "holm"))
  }

  analyse <- function(series) {
    groups <- plot_groups[[series]]
    water <- series == "fish-water"
    span <- if (water) -60:60 else -30:30
    late_end <- if (water) 60L else 20L
    windows <- list(1:3, 4:10, 11:late_end)
    d <- normalize(data[data$series == series, ])
    d <- d[d$group %in% groups & d$second %in% span, ]
    fish <- unique(d[c("id", "series", "plate", "well", "group")])
    mat <- matrix(NA_real_, nrow(fish), length(span),
                  dimnames = list(fish$id, as.character(span)))
    mat[cbind(match(d$id, fish$id), match(d$second, span))] <- d$normalized_mm
    # Require all seconds from 1 to 10. Later missing bins affect only the late window.
    keep <- complete.cases(mat[, as.character(1:10), drop = FALSE])
    mat <- mat[keep, , drop = FALSE]
    fish <- fish[keep, , drop = FALSE]
    points <- d[d$id %in% fish$id,
                c("series", "plate", "well", "group", "second", "normalized_mm")]
    message(series, ": ", nrow(fish), " larvae eligible for the response curves.")

    curves <- do.call(rbind, lapply(groups, function(g) {
      m <- mat[fish$group == g, , drop = FALSE]
      n <- colSums(!is.na(m))
      stopifnot(all(n >= 2))
      data.frame(series = series, group = g, second = span, n = n,
                 mean_mm = colMeans(m, na.rm = TRUE),
                 sem_mm = apply(m, 2, sd, na.rm = TRUE) / sqrt(n))
    }))
    means <- tests <- list()
    for (i in seq_along(windows)) {
      s <- windows[[i]]
      label <- sprintf("%d-%d s", min(s), max(s))
      y <- rowMeans(mat[, as.character(s), drop = FALSE])
      good <- is.finite(y)
      means[[i]] <- data.frame(fish[, -1], window = label, mean_mm = y)
      tests[[i]] <- data.frame(series = series, window = label,
                               compare_groups(y[good], fish$group[good], groups))
    }
    peaks <- NULL
    if (!water) {
      peak_block <- mat[, as.character(0:12), drop = FALSE]
      first <- apply(peak_block, 1L, which.max)
      peaks <- data.frame(fish[, -1], peak_s = first - 1L,
                          peak_mm = peak_block[cbind(seq_len(nrow(fish)), first)])
    }
    list(normalized = points, curves = curves, window_means = do.call(rbind, means),
         rank_tests = do.call(rbind, tests), peaks = peaks)
  }
  results <- lapply(names(plot_groups), analyse)

  # Check the supplied test case before creating any files.
  for (i in seq_along(results)) {
    r <- results[[i]]
    window_n <- with(r$window_means, table(group, window))
    stopifnot(identical(dim(window_n), c(3L, 3L)), all(window_n == 5L),
              all(is.finite(r$window_means$mean_mm)),
              all(is.finite(r$normalized$normalized_mm)),
              all(is.finite(r$curves$mean_mm)), all(is.finite(r$curves$sem_mm)),
              nrow(r$rank_tests) == 9L,
              all(r$rank_tests$dunn_holm_p >= 0 & r$rank_tests$dunn_holm_p <= 1))
    if (names(plot_groups)[i] != "fish-water") {
      stopifnot(nrow(r$peaks) == 15L, all(r$peaks$peak_s %in% 0:12),
                all(is.finite(r$peaks$peak_mm)))
    }
  }

  # Show mean displacement with a shaded band of one SEM on either side.
  draw_curves <- function(path) {
    pdf(path, width = 11, height = 7.5, useDingbats = FALSE)
    on.exit(dev.off(), add = TRUE)
    par(mfrow = c(2, 2), mar = c(4.1, 4.5, 2.3, 1.2), oma = c(0.2, 0.1, 2.8, 0.1),
        las = 1, bty = "l", mgp = c(2.6, 0.8, 0), family = "sans")
    colors <- c("#242424", "#BF3C37", "#007F95")
    for (i in seq_along(results)) {
      d <- results[[i]]$curves
      series <- names(plot_groups)[i]
      groups <- plot_groups[[i]]
      title <- if (series == "fish-water") "Supplementary Figure 4   |   Fish water" else
        paste("Figure 7   |  ", series)
      top <- max(d$mean_mm + d$sem_mm)
      bottom <- min(0, d$mean_mm - d$sem_mm)
      plot(range(d$second), c(bottom, top + 0.24 * (top - bottom)), type = "n",
           main = title, xlab = "Time from light-off (s)", ylab = "Displacement (mm)")
      abline(v = 0, col = "gray55", lty = 2)
      for (j in seq_along(groups)) {
        z <- d[d$group == groups[j], ]
        polygon(c(z$second, rev(z$second)),
                c(z$mean_mm - z$sem_mm, rev(z$mean_mm + z$sem_mm)),
                border = NA, col = adjustcolor(colors[j], alpha.f = 0.14))
        lines(z$second, z$mean_mm, col = colors[j], lwd = 1.35)
      }
      labels <- groups
      if (series != "fish-water") labels[3] <- paste("Mut +", series, groups[3])
      legend("topleft", legend = labels, col = colors, lwd = 2, horiz = TRUE,
             bty = "n", cex = 0.78)
    }
    mtext("Sample wells only   |   Mean +/- SEM   |   Light-off at 0 s",
          side = 3, outer = TRUE, line = 0.7, font = 2, cex = 1.03)
  }

  out <- file.path(root, "example_output")
  run <- 1L
  while (file.exists(out)) {
    run <- run + 1L
    out <- file.path(root, paste0("example_output_", run))
  }
  if (!dir.create(out)) stop("Cannot create ", out)
  for (item in names(results[[1]])) {
    rows <- do.call(rbind, lapply(results, function(x) x[[item]]))
    write.csv(rows, file.path(out, paste0(item, ".csv")), row.names = FALSE, na = "")
  }
  draw_curves(file.path(out, "sample_curves.pdf"))
  expected <- c("sample_curves.pdf", "normalized.csv", "curves.csv",
                "window_means.csv", "rank_tests.csv", "peaks.csv")
  sizes <- file.size(file.path(out, expected))
  stopifnot(all(is.finite(sizes)), all(sizes > 0))
  message("PASS - sample analysis completed")
  message("Five larvae per group. Test outputs saved in ", out)
})
