## Added 2026-12-15. Sensitivity of the 91 regional comparisons (and Cd44) to the scale of the field.
##   share  : M(s) = min(lambda_L, lambda_R), the paper's scale, per unit of total counts
##   amount : M(s) * N(s), expected counts per bin given the OBSERVED total count N(s)
## N(s) mixes capture efficiency with the mRNA content of the tissue, so neither scale is simply right.
## Uncertainty in N(s) is not included. Joint posterior draws of the refits, 1,000 per gene.
## Run: OMP_NUM_THREADS=1 distrobox enter emacs-r -- Rscript amount-scale.R
source("compare-lib.R")
D <- readRDS(file.path(UDIR, "design/design-regions.rds"))
fields <- c("CALR-ITGA2B", "NID1-ITGB1", "ADAM12-ITGB1", "WNT4-FZD6", "RSPO1-LGR6", "DHH-PTCH1", "VEGFA-KDR", "Cd44")
tc <- readRDS(file.path(REPO, "data-outputs/mouse-embryo-raw/2025-04-10/prediction-objects/Cd44-pred-poi.rds"))$lambda
key <- paste(tc$x, tc$y, sep = "."); N <- tc$total.count
xy <- readRDS(file.path(DDIR, "Cd44-lambda-draws.rds"))$xy; stopifnot(identical(paste(xy[, 1], xy[, 2], sep = "."), key))
idx <- lapply(D$regions, function(r) match(paste(r$x, r$y, sep = "."), key))
old <- fread("results-regional.csv")
out <- rbindlist(lapply(fields, function(f) {
  g <- if (f == "Cd44") "Cd44" else gene_case(strsplit(f, "-")[[1]])
  M <- Reduce(pmin, lapply(g, load_draws)); A <- M * N; cmp <- unique(old[field == f, .(r1, r2)])
  r <- rbindlist(lapply(seq_len(nrow(cmp)), function(i) { a <- idx[[cmp$r1[i]]]; b <- idx[[cmp$r2[i]]]
    s <- summ_contrast(area_contrast(M, a, b)); m <- summ_contrast(area_contrast(A, a, b))
    data.table(field = f, cmp[i], N_ratio = mean(N[a]) / mean(N[b]), share_ratio = s$post_ratio, share_lo = s$lo, share_hi = s$hi, share_credible = s$credible,
               amount_ratio = m$post_ratio, amount_lo = m$lo, amount_hi = m$hi, amount_credible = m$credible) }))
  rm(M, A); gc(); r }))
chk <- merge(out, old[, .(field, r1, r2, credible)], by = c("field", "r1", "r2")); stopifnot(all(chk$share_credible == chk$credible))
fwrite(out, "results-regional-amount.csv")
p <- out[field != "Cd44"]
cat("pairs:", nrow(p), " credible share:", sum(p$share_credible), " amount:", sum(p$amount_credible), " both:", p[, sum(share_credible & amount_credible)],
    " only share:", p[, sum(share_credible & !amount_credible)], " only amount:", p[, sum(!share_credible & amount_credible)],
    " both but opposite direction:", p[, sum(share_credible & amount_credible & (share_ratio > 1) != (amount_ratio > 1))], "\n")
print(p[, .(N_ratio = round(N_ratio[1], 2), share = sum(share_credible), amount = sum(amount_credible), changed = sum(share_credible != amount_credible)), by = .(r1, r2)])
print(p[, .(share = sum(share_credible), amount = sum(amount_credible)), by = field])
cat("Cd44 share:", out[field == "Cd44", sum(share_credible)], " amount:", out[field == "Cd44", sum(amount_credible)], "\n")
