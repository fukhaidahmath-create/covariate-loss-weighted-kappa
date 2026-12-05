# Required clarification — historical binary-covariate grid (R26/R37/R38)

The recovered Python source (`historical_v19/python/v19_prevalence_weight_grid.py`, `one_sample`) independently selects the shared uniform for each test, with probability rho=0.25 **per test**. Let a and b be the two conditional test-positive probabilities given D and X. Both tests select the common uniform with probability rho^2=0.0625. Otherwise their uniforms are independent. Hence the exact joint-positive probability is

    P(T1=1,T2=1 | D,X) = ab + rho^2 [min(a,b) - ab].

This is distinct from the independent R grid (`Reviewer49_ONE_CLICK_FULL.R`, `paired_shared`): T1 always uses the common uniform, and T2 chooses it with probability 0.25. Its joint-positive probability is ab + 0.25[min(a,b)-ab]. The mixture parameter is not a Pearson binary correlation. The conditional covariance of paired test results is therefore not generally the same across the two grids. The two experiments share the conditional margins and population kappa contrast, but not the joint law or sampling stream. The historical Python file and protocol are preserved byte-for-byte; the wording in the original protocol is clarified here rather than modifying the historical generator. The new independent R grid is a complementary stress test, not a same-law cross-language replication.

This correction changes the description of the data-generating mechanism, not the archived numerical results or analytical sign identity, which depends on the marginal conditional probabilities. The historical Python results were independently reproduced again in full (324 cells, 400 datasets per n/p, seven matching output files). Do not regenerate the historic grid with a modified coupling and call the result the historical output.

## Textual replacements (incorporated into the CONFIRMED review documents; archived AUDITED copies are unchanged)

**Supplement Appendix N.1, paragraph beginning “For each sample size...”** — replace only the dependence description and retain all preceding definitions/equations:

> In the historical Python experiment, each test independently selects a common uniform random variable with probability rho = 0.25 and otherwise selects its own independent uniform variable. Both tests therefore use the common uniform with probability rho² = 0.0625. The resulting coupling preserves each conditional test margin; rho is a per-test mixture parameter, not a binary correlation coefficient.

**Supplement Appendix O.5, sentence describing paired-test dependence** — replace with:

> The conditional test margins vary with X; in the historical Python design the shared uniform is selected independently for each test with probability 0.25 (joint selection probability 0.0625), as specified in Appendix N.1.

**Supplement Appendix P.4, comparison of the R and Python grids** — add after the sentence identifying the independent R grid:

> The two generators also differ in conditional dependence: the historical Python code selects the common uniform independently for each test, whereas in the R grid the first test always uses it and the second selects it with probability 0.25. Thus the experiments have identical conditional margins and analytical targets, but different paired dependence laws.

**Point-by-point response, R37/R38** — add:

> We checked the archived generating program and clarified the exact shared-uniform selection mechanism. The R grid is a separate validation design with a different dependence law. The original Python generator was rerun without modification, and all seven generated output files matched the local archived V19 files byte for byte in an independent preparation environment. On the original user's host, numeric agreement rather than byte agreement was recorded. These findings are distinguished from verification of the contents of the public DOI.

The existing AUDITED manuscript and response files in the private dossier are preserved unchanged. The addendum has been incorporated into the CONFIRMED manuscript, supplement, response and index; retain this file as the documentation of the correction. No new R runs are required for this wording correction.
