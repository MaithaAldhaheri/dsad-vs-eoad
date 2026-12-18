# Analysis decisions

## Single-nucleus RNA-seq

**The donor is the unit of replication, not the nucleus.** Counts are summed
per donor and cell type before testing. Testing every nucleus as a separate
sample treats thousands of nuclei from one person as independent, which makes
the number of significant genes follow the number of nuclei. The report shows
this for the published results.

**A cell type is tested only if every group has at least 3 donors with 20 or
more nuclei.** A sum built from fewer nuclei is too noisy, and fewer than 3
donors per group cannot support a group comparison. T cells fail this rule.

**Covariates are dropped only when the model cannot hold them.** Every test is
adjusted for age at death, post-mortem interval and sex. If a cell type has too
few donors for all three, sex is dropped first, then age and post-mortem
interval.

**Significant genes are checked for ambient RNA.** RNA from abundant cell types
can leak into rare ones. Genes that may come from another cell type are
flagged, and the enrichment is repeated without them.

**Every result is rerun with each donor left out.** With 4 EOAD donors, one
unusual donor can change the result. Genes that stay significant in nearly
every refit are reported separately.

## Proteomics

**Two donors were down-weighted.** EOAD3 and DSAD6 had visibly
different abundance distributions and sat apart on PCA. With only three EOAD
donors, dropping one leaves two, which cannot support a group comparison. And
dropping a donor for looking unusual, when unusual has not been shown to mean
wrong, selects for the expected result. `limma::arrayWeights()` estimates one
weight per donor from how noisy it is across all proteins, so a noisy donor
counts in proportion to how reliable it is. Both flagged donors are also among
the donors with the fewest nuclei in the single-nucleus data.

**Counts of significant proteins are not treated as results.** When the model
is refitted with each donor left out, the count moves by an order of magnitude
while the effect sizes barely change. Effect sizes, directions and proteins
that survive every check are reported instead.

## Gene sets

**Gene set membership was fixed before any test was run.** The CAA and ARIA
sets were built from the literature, with every gene traced to a source. They are kept in `config/` so they can be read without
opening the code. 
BACE1 was left out because it is named only as the enzyme in a mechanism,
not as a risk gene. RUNX1 and ALDH18A1 were left out because their
association is with dementia in a Down syndrome cohort, not with ARIA or CAA.
SORL1 was kept in the microglial set as listed by Besin et al. (2025),
although it is better known as an Alzheimer's dementia gene.

**A negative control set was included.** COL4A1, COL4A2 and NOTCH3 cause small
vessel diseases that look like CAA on scans but are not CAA. If the CAA sets
were significant and these were not, the signal would be specific to amyloid.

**fgsea is run with a fixed seed and one core.** It uses random permutations,
so without this its p-values would change slightly from run to run.

## Reproducibility

**Data are downloaded from the original sources, not copied into the
repository.** Each file is pinned (the GitHub files to one commit) and checked
against a SHA-256 checksum, so the analysis always runs on the same data.

**The STRING network is not part of `reproduce`.** It uses the STRING website,
which can change or be unavailable, so its results cannot be guaranteed to
repeat. It is a separate task, `pixi run string`.
