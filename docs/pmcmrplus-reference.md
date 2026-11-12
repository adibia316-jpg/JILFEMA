# PMCMRplus reference review (1.0.9)

PMCMRplus is a scientific reference; JILFEMA still runs locally without R.

## Added methods

- **Dunn (Holm)**: rank all control and treatment observations together, average ties,
  use tie-corrected pooled rank variance and one-sided standard-normal p-values, then
  Holm-adjust across all treatment/control comparisons. This is an asymptotic test;
  small sample sizes and many ties can limit its approximation and power.
- **Welch (Holm)**: separate-variance, Welch–Satterthwaite t-tests for each treatment
  against control, followed by Holm adjustment. This assumes independent observations
  and approximately normal group responses; it is not Tamhane-Dunnett.

Choose the effect direction before examining results. The lowest concentration is
used as control and is disclosed, with a warning when nonzero. Independent biological
replicates are needed; repeated instrument readings do not increase biological n.
MDD is now displayed only for Dunnett. Other tests require their own power analysis.
Normality/variance tests are diagnostic, not automatic rules for choosing a test.
These comparisons do not by themselves establish OECD guideline compliance.

## References and verification

- [PMCMRplus](https://CRAN.R-project.org/package=PMCMRplus)
- [Dunn many-to-control](https://search.r-project.org/CRAN/refmans/PMCMRplus/html/kwManyOneDunnTest.html)
- [Welch many-to-control](https://search.r-project.org/CRAN/refmans/PMCMRplus/html/welchManyOneTTest.html)

The Python implementations follow the documented mathematical procedures. Regression
checks independently calculate tied-rank examples and Welch degrees of freedom for
unequal sample sizes, verify reversed direction, and exercise invalid input handling.
No direct R-package numerical equivalence validation was performed for these additions.
The existing trout dataset benchmark for Dunnett/Williams/Jonckheere remains in place.
Shirley–Williams, Conover and blocked/repeated-measure procedures have not been added;
they require separate design handling and reference validation.
