# Supporting Information: what is staged here, and what stays on FigShare

Rewritten 2026-12-21 to match `../plos-port/paper-plos-2026-12-15.tex`. Earlier versions of this
file (2026-07-27, 2026-10-08, 2026-10-23) are in git history; they describe the eight-archive
numbering of the original submission and the S9 to S16 numbering of the October draft.

## Staged for upload (S6 to S11)

| Item | File here | Built from |
|---|---|---|
| S6 Appendix | `S6_Appendix.pdf` | `../plos-port/S6-model-details.tex` (pdflatex twice), then copy the PDF here |
| S7 Fig | `S7_Fig.png` | `../figures-regenerated/S11_Fig_design.png`, a composite of `design-regions.png` and `threshold-examples.png` from `code-spatial-smoothing/uncertainty/design/` |
| S8 Fig | `S8_Fig.png` | `magick fig-regions-all-SI.png fig-crossfield-SI.png -append S8_Fig.png`, both inputs from `code-spatial-smoothing/uncertainty/paper-figs/make-main-figs.R` (written to `../figures-regenerated/`) |
| S9 File | `S9_File.zip` (contents in `S9_File/`, not tracked) | `code-spatial-smoothing/uncertainty/klone/make-S9-S10.R`, then `zip -r -X S9_File.zip S9_File`. About 7.5 MB. Column definitions are in `S9_File/README.txt` |
| S10 Table | `S10_Table.pdf` | `S10_Table.tex`, which the same script writes (pdflatex twice) |
| S11 Appendix | `S11_Appendix.pdf` | `../plos-port/S11-verification-appendix.tex` (pdflatex twice), then copy the PDF here |

Changes on 2026-12-21, apart from the renumbering:

- S8 Fig was rebuilt. The staged copy dated from 2026-10-22, before the region panels were given a
  shared ratio axis (2026-10-29), so it no longer matched the main-text region figure.
- `regional.csv` in S9 File gained four columns, `obs_min_p`, `obs_prod_p`, `obs_z_min_p` and
  `obs_z_prod_p`: the rank-sum tests on the observed scores, from
  `klone/results/regional-standardize-first-wilcox.csv`. With them the file reproduces every row of
  Table 2 of the manuscript and Table A of S11 Appendix. Checked on 2026-12-21 by counting p < 0.05:
  17,320 (plug-in map), 7,300 and 7,317 (observed scores, minimum and product), 13,790 and 13,685
  (z-scored), with 8,915 credible and 3,086 undefined.
- The text of S10 Table and of the S9 File README says "stored fits" where it said "published
  fits", as the manuscript does. No number changed.

No longer staged: the notation-to-code table (old S9 Table, now Table A of S6 Appendix), the
controls figure (old S10 Fig), the operator comparison (old S15 Fig) and the old S16 Appendix.
These belonged to the tissue-domain analysis and are no longer part of the submission; the
figures remain in `../figures-regenerated/` and the appendix source in
`../plos-port/S16-controls-appendix.tex`. The response letter summarizes the three controls in
its reply on controls and baselines.

## Kept on FigShare (S1 to S5 File)

These are research data archives, not supplementary documents, and they are too large to upload as
Supporting Information. Sizes were measured on 2026-07-27. Together the five are about 13 GB across
8,088 files (sum of the rows below), and the largest single file is 3.7 GB.

| Item | Title | Size | Files | Largest file | Link cited in the manuscript |
|---|---|---|---|---|---|
| S1 File | Raw-to-bin | 3.6 GB | 9 | 3.7 GB | https://figshare.com/s/e921e8e36296cd8c57da |
| S2 File | Feature refining | 1.3 GB | 2,926 | 569 MB | https://figshare.com/s/6656c05d4552a59afa05 |
| S3 File | Raw vs norm, selected features | 37 MB | 24 | 17 MB | https://figshare.com/s/4885d58ba45b2f2e7689 |
| S4 File | Model comparison, all features | 2.6 GB | 3,648 | 2.2 MB | https://figshare.com/s/9d266d5f0fd39632986d |
| S5 File | Morphogen fields (S8 File of the original submission) | 5.5 GB | 1,481 | 3.8 MB | https://figshare.com/s/2f66def6d22f1549b312 |

The S1 File row gives a total smaller than its largest file; that is how the 2026-07-27 inventory
recorded it (probably a difference between GB and GiB), and it has not been remeasured.

Three archives of the original submission belonged to the tissue-domain analysis and are no longer
cited in the manuscript: HD embeddings (38 GB, its S5 File), ELSA analysis (322 MB, its S6 File)
and Clusters vs features (2.2 GB, its S7 File).

The `figshare.com/s/<hash>` links are private shares, not published DOIs. They are suitable for
review and should be converted to public, DOI-minted items on acceptance, as the response letter
(JR-5) undertakes.

## Where each item is cited in the manuscript

| Item | Cited at |
|---|---|
| S1 File | Dataset preprocessing, binning |
| S2 File | Dataset preprocessing, feature-selection threshold; Results, raw against normalized |
| S3 File | Model section, latent total-count paragraph; Results, raw against normalized |
| S4 File | Results, likelihood comparison |
| S5 File | Code availability |
| S6 Appendix | Model section, priors paragraph |
| S7 Fig | Methods, Regions and transects, and the threshold comparator |
| S8 Fig | Results, region comparisons |
| S9 File | Results, comparisons between two fields; S10 Table entry |
| S10 Table | Methods, Joint posterior draws; Results, verification; Table 3 caption |
| S11 Appendix | Methods and Results, throughout the uncertainty-aware comparison; Limitations |
