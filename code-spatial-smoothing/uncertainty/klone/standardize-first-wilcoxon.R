## Added 2026-12-15. Rank-sum tests on RAW per-bin scores built from genes that are standardized
## BEFORE the ligand and the receptor are combined, which is close to what Sam Raredon's lab does
## (relayed by AOZ; the exact recipe is not yet known, so these are candidate versions).
## All 1,477 pairs x 13 frozen region comparisons, two-sided Wilcoxon, bins as independent, 0.05.
##   depth_min    : min(y_L, y_R)/N, reproduces regional-rawwilcox.csv (checked below)
##   lognorm_prod : product of log1p(1e4 * y/N)
##   z_min, z_prod, z_mean : minimum, product, mean of the log-normalized counts z-scored per gene
##                  over the whole field of view (the agent's guess at the recipe)
## "Missed" and "not credible" take the joint posterior (regional.csv) as the reference, not as truth.
## Output: results/regional-standardize-first-wilcox.csv (p-values; NA = all values tied).
## Run: OMP_NUM_THREADS=1 distrobox enter emacs-r -- Rscript standardize-first-wilcoxon.R  (about 90 s, 4 cores)
suppressMessages(library(data.table)); setDTthreads(1)
repo <- "/var/home/aoz/Dropbox/genetics/a-s-omics"; ud <- file.path(repo, "code-spatial-smoothing/uncertainty")
I <- readRDS(file.path(ud, "klone/stage/design-index.rds")); P <- fread(file.path(ud, "klone/stage/pairs.csv"))
tc <- readRDS(file.path(repo, "data-outputs/mouse-embryo-raw/2025-04-10/prediction-objects/Cd44-pred-poi.rds"))$lambda
key <- paste(tc$x, tc$y, sep = ".")
sub <- readRDS(file.path(repo, "data-outputs/mouse-embryo-raw/controls/bin50-subregion-raw.rds")); sub[, k := paste(x, y, sep = ".")]
genes <- unique(c(P$Lg, P$Rg)); sub <- sub[feat %in% genes]; setkey(sub, feat)
R <- lapply(setNames(genes, genes), function(g) { d <- sub[.(g)]; stopifnot(nrow(d) == 26000); (d$feat.count / d$total.count)[match(key, d$k)] })
LN <- lapply(R, function(r) log1p(1e4 * r)); Z <- lapply(LN, function(v) (v - mean(v)) / sd(v))
reg <- fread(file.path(ud, "klone/results/regional.csv")); raw0 <- fread(file.path(ud, "klone/results/regional-rawwilcox.csv"))
cmp <- unique(reg[, .(r1, r2)]); stopifnot(nrow(cmp) == 13)
pv <- function(s, a, b) { x <- s[a]; y <- s[b]; if (length(unique(c(x, y))) == 1) NA_real_ else suppressWarnings(wilcox.test(x, y)$p.value) }
one <- function(i) { l <- P$Lg[i]; r <- P$Rg[i]
  S <- list(depth_min = pmin(R[[l]], R[[r]]), lognorm_prod = LN[[l]] * LN[[r]], z_min = pmin(Z[[l]], Z[[r]]), z_prod = Z[[l]] * Z[[r]], z_mean = (Z[[l]] + Z[[r]]) / 2)
  rbindlist(lapply(seq_len(13), function(j) { a <- I$regions[[cmp$r1[j]]]; b <- I$regions[[cmp$r2[j]]]
    c(list(pair = P$pair[i], r1 = cmp$r1[j], r2 = cmp$r2[j]), lapply(S, pv, a, b)) })) }
out <- rbindlist(parallel::mclapply(seq_len(nrow(P)), one, mc.cores = 4))
out <- merge(out, reg[, .(pair, r1, r2, credible)], by = c("pair", "r1", "r2")); stopifnot(nrow(out) == 19201)
m <- merge(out, raw0[, .(pair, r1, r2, raw_wilcox_p)], by = c("pair", "r1", "r2"))
cat("check: depth_min matches stored raw test:", isTRUE(all.equal(m$depth_min, m$raw_wilcox_p)), "\n")
for (v in c("depth_min", "lognorm_prod", "z_min", "z_prod", "z_mean")) { p <- out[[v]]; s <- !is.na(p) & p < .05
  cat(sprintf("%-13s undefined %5d | different %5d (%.0f%%) | of those not credible %5d (%.0f%%) | credible missed %5d of %d (%.0f%%)\n", v, sum(is.na(p)), sum(s), 100*mean(s), sum(s & !out$credible), 100*sum(s & !out$credible)/sum(s), sum(!s & out$credible), sum(out$credible), 100*sum(!s & out$credible)/sum(out$credible))) }
fwrite(out, file.path(ud, "klone/results/regional-standardize-first-wilcox.csv"))
