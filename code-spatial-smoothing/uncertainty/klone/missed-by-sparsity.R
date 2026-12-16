## Added 2026-12-15. Share of the credible regional differences that the rank-sum test on the observed
## scores (minimum, raw-wilcoxon.R) misses, by the share of bins with a nonzero score in the two regions.
## Post hoc: run after the main results were known. The joint posterior is the reference, not the truth.
## Undefined tests (all bins zero) count as missed. Table B of S11 Appendix.
## Run: OMP_NUM_THREADS=1 distrobox enter emacs-r -- Rscript missed-by-sparsity.R   (seconds)
suppressMessages(library(data.table))
ud <- "/var/home/aoz/Dropbox/genetics/a-s-omics/code-spatial-smoothing/uncertainty"
n <- sapply(readRDS(file.path(ud, "klone/stage/design-index.rds"))$regions, length)
m <- merge(fread(file.path(ud, "klone/results/regional.csv")), fread(file.path(ud, "klone/results/regional-rawwilcox.csv")), by = c("pair", "r1", "r2"))
stopifnot(nrow(m) == 19201)
m[, share := ((1 - zero_share_1) * n[r1] + (1 - zero_share_2) * n[r2]) / (n[r1] + n[r2])]
m[, missed := is.na(raw_wilcox_p) | raw_wilcox_p >= .05]
m[, bin := fcase(share < 1e-9, "0 none", share <= .001, "1 up to 0.1%", share <= .002, "2 0.1-0.2%", share <= .005, "3 0.2-0.5%",
                 share <= .01, "4 0.5-1%", share <= .05, "5 1-5%", default = "6 over 5%")]
print(m[credible == TRUE, .(credible = .N, missed = sum(missed), pct = round(100 * mean(missed)), median_ratio = round(exp(median(abs(log(post_med)))), 2)), keyby = bin])
cat("total credible", m[, sum(credible)], "missed", m[credible == TRUE, sum(missed)], "\n")
