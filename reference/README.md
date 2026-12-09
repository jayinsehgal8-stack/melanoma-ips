# Original IPS source provenance

The full original IPS implementation is attributable to the Charoentong et al. (2017) Immunophenoscore authors. The supplied historical R script and gene definitions were inspected locally, but are not redistributed here until original licensing/redistribution permissions are reviewed.

Reference: Charoentong P et al. Pan-cancer immunogenomic analyses reveal genotype-immunophenotype relationships and predictors of response to checkpoint blockade. *Cell Reports*. 2017;18:248-262.

Important distinctions:
- The original R code computes 26 intermediate feature groups and four immune pillars; simplistic direct averaging of every constituent gene is not a faithful general replacement.
- CP contains ten features, with eight negative and two positive weights.
- Original R `sd()` uses sample standard deviation, `ddof=1`.
- Original R missing-gene handling requires exact review, particularly fully absent features.
- Original IPS outputs include a discretized 0-10 display score; reported AUROC uses the underlying raw aggregate.

Please recover the author's official repository, version information, and redistribution terms before including upstream files.
