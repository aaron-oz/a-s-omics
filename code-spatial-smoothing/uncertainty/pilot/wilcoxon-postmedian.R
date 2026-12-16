## Added 2026-12-14. Does the upward bias of the plug-in map (minimum of the two posterior medians)
## explain part of what the rank-sum comparator finds? For the seven example pairs and the 13 frozen
## region comparisons (91 instances), run the same two-sided Wilcoxon rank-sum test, bins treated as
## independent, on three maps:
##   plug_pub  : the published plug-in map, Mpub / total count (the map the manuscript's test used)
##   plug_draw : the plug-in map rebuilt from the refit draws, pmin(median_d lambda_L, median_d lambda_R)
##   post_med  : the per-bin posterior median of the interaction field, median_d pmin(lambda_L, lambda_R)
## plug_draw against post_med isolates the plug-in bias (same draws, same scale); plug_pub against
## plug_draw shows what the refit itself changes. This is the example-pairs subset only, not the
## 1,477-pair run, so it cannot replace the 90% figure of the manuscript.
## Output: results-wilcoxon-postmedian.csv. Run from this directory:
##   OMP_NUM_THREADS=1 distrobox enter emacs-r -- Rscript wilcoxon-postmedian.R
source("/var/home/aoz/Dropbox/genetics/a-s-omics/code-spatial-smoothing/uncertainty/pilot/compare-lib.R")
D <- readRDS(file.path(UDIR, "design/design-regions.rds"))
showcase <- c("CALR-ITGA2B", "NID1-ITGB1", "ADAM12-ITGB1", "WNT4-FZD6", "RSPO1-LGR6", "DHH-PTCH1", "VEGFA-KDR")
tc <- readRDS(file.path(REPO, "data-outputs/mouse-embryo-raw/2025-04-10/prediction-objects/Cd44-pred-poi.rds"))$lambda
key <- paste(tc$x, tc$y, sep = ".")
mn <- readRDS(file.path(REPO, "code-spatial-smoothing/controls/sweep/m-est-min-matrix.rds"))
keep <- !grepl("conflicted", mn$features); Mpub <- mn$counts[keep, ]; rownames(Mpub) <- mn$features[keep]
stopifnot(all(colnames(Mpub) == key))
idx <- lapply(D$regions, function(r) match(paste(r$x, r$y, sep = "."), key))
cmp <- rbind(data.table(r1 = c("box-heart-1", "box-cord-1", "box-heart-1"), r2 = c("box-heart-2", "box-cord-2", "box-liver")),
             as.data.table(t(combn(grep("^anat-", names(idx), value = TRUE), 2)))[, .(r1 = V1, r2 = V2)])
rmed <- function(X) apply(X, 1, median)
wt <- function(v, k1, k2) suppressWarnings(wilcox.test(v[k1], v[k2])$p.value)
out <- rbindlist(lapply(showcase, function(f) {
  lr <- gene_case(strsplit(f, "-")[[1]]); L <- load_draws(lr[1]); R <- load_draws(lr[2])
  stopifnot(nrow(L) == 26000, nrow(R) == 26000)
  M <- pmin(L, R)
  maps <- list(plug_pub = Mpub[f, ] / tc$total.count, plug_draw = pmin(rmed(L), rmed(R)), post_med = rmed(M))
  cat(f, " overstatement of plug_draw over post_med, median:", round(median(maps$plug_draw / maps$post_med - 1), 4),
      " share of bins > 10%:", round(mean(maps$plug_draw / maps$post_med - 1 > 0.10), 3),
      " Spearman(plug_draw, post_med):", round(cor(maps$plug_draw, maps$post_med, method = "spearman"), 4), "\n")
  rbindlist(lapply(seq_len(nrow(cmp)), function(i) { k1 <- idx[[cmp$r1[i]]]; k2 <- idx[[cmp$r2[i]]]
    s <- summ_contrast(area_contrast(M, k1, k2))
    data.table(pair = f, r1 = cmp$r1[i], r2 = cmp$r2[i],
               p_plug_pub = wt(maps$plug_pub, k1, k2), p_plug_draw = wt(maps$plug_draw, k1, k2), p_post_med = wt(maps$post_med, k1, k2),
               ratio_plug_pub = mean(maps$plug_pub[k1]) / mean(maps$plug_pub[k2]),
               ratio_plug_draw = mean(maps$plug_draw[k1]) / mean(maps$plug_draw[k2]),
               ratio_post_med = mean(maps$post_med[k1]) / mean(maps$post_med[k2]),
               post_ratio = s$post_ratio, lo = s$lo, hi = s$hi, credible = s$credible) }))
}))
fwrite(out, "results-wilcoxon-postmedian.csv")
sig <- function(p) p < 0.05
cat("\ninstances:", nrow(out), "\nWilcoxon p < 0.05 on: published plug-in", sum(sig(out$p_plug_pub)), "| draw-based plug-in", sum(sig(out$p_plug_draw)),
    "| posterior median", sum(sig(out$p_post_med)), "| joint posterior credible", sum(out$credible), "\n")
cat("calls that differ, draw-based plug-in vs posterior median:", sum(sig(out$p_plug_draw) != sig(out$p_post_med)),
    " | published plug-in vs posterior median:", sum(sig(out$p_plug_pub) != sig(out$p_post_med)),
    " | published vs draw-based plug-in:", sum(sig(out$p_plug_pub) != sig(out$p_plug_draw)), "\n")
cat("significant by Wilcoxon on the posterior-median map but not credible:", sum(sig(out$p_post_med) & !out$credible),
    " | same on the draw-based plug-in map:", sum(sig(out$p_plug_draw) & !out$credible), "\n")
print(out[sig(p_plug_draw) != sig(p_post_med), .(pair, r1, r2, p_plug_draw = signif(p_plug_draw, 2), p_post_med = signif(p_post_med, 2), credible)])
cat("regional ratio, posterior median over draw-based plug-in (log, median abs):", round(median(abs(log(out$ratio_post_med / out$ratio_plug_draw))), 4), "\n")
