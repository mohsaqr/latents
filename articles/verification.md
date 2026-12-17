# Verification and validation of finite mixture models within the latents R package

Finite mixture models are widely used to represent unobserved
heterogeneity in statistical data. Their estimation, however, presents
substantial challenges for software verification. Mixture likelihoods
may contain multiple local maxima, class labels are arbitrary, estimates
may lie on the boundary of the parameter space, and statistical
quantities can depend on implementation-specific conventions.
Consequently, agreement between software packages cannot be assumed to
establish computational correctness, nor can a successful fit
demonstrate that a method recovers the parameters of the process that
generated the data.

This article presents a systematic verification and validation study of
latents version 1.5.24, a software package for latent class, latent
profile, multilevel, transition, regression mixture and related models.
The assessment compares latents with commercial statistical programs, R
packages, published analyses and independently generated data with known
parameters. It also employs metamorphic tests, adversarial test cases,
independent reconstruction of likelihood derivatives, argument sweeps
and explicit tests of invalid inputs.

At the current build, 46,162 current checks compare latents with 4
commercial programs, 38 R packages and 19 published analyses across 681
distinct datasets. Parameter recovery is assessed using 650 simulated
datasets. A further 17,049 checks address properties that do not require
a second software implementation.

## Challenges of verifying mixture models

Three characteristics of finite mixture models present particular
challenges for software verification. First, the likelihood function may
exhibit multiple local maxima, allowing an estimation algorithm to
converge to a suboptimal solution rather than the global maximum.
Second, mixture models are subject to label switching, whereby
equivalent solutions may differ solely in the permutation of class
labels despite representing the same underlying model. Third, parameter
estimates may occur on the boundary of the admissible parameter space,
where the assumptions underlying conventional inferential procedures may
no longer hold.

Together, these characteristics complicate the assessment of agreement
between statistical software implementations, since differences in
standard errors, information criteria, classification statistics,
missing-data procedures, and convergence criteria may reflect
differences in computational strategies or statistical conventions
rather than errors in implementation. Conversely, numerical agreement
between programs does not necessarily establish correctness, as
different implementations may share the same methodological limitations
or computational defects. This concern is illustrated by a comparison of
three established programs for latent class cluster analysis, which
produced three distinct solutions when applied to the same dataset.

To address these limitations, latents employs an extensive verification
and validation framework that does not rely exclusively on agreement
with other software implementations. In addition to comparisons with
independent statistical programs, R packages, and published results, the
framework incorporates simulation-based recovery of known parameters,
metamorphic testing, adversarial test cases, independent reconstruction
of likelihoods and their derivatives, and systematic testing of function
arguments and invalid inputs. These complementary procedures provide
independent means of assessing computational behaviour and detecting
errors that might otherwise remain undetected when software
implementations share common assumptions, algorithms, or methodological
limitations. Accordingly, the reliability of latents is evaluated
through multiple, complementary sources of evidence rather than inferred
from cross-software agreement alone.

## Standards of validation

Verification and validation address two complementary aspects of
software reliability (Oberkampf and Roy 2010). Verification determines
whether a program correctly implements its mathematical and
computational specifications, including likelihoods, parameter
estimates, standard errors, and derived statistics. Validation evaluates
whether the implemented method recovers the underlying data-generating
process, for example through simulations with known parameters (Cook,
Gelman and Rubin 2006). latents applies both principles across its
exported functionality.

latents is developed within Dynalytics, a framework for rigorous
analysis of dynamical systems in which analytical claims must be
supported by evidence appropriate to their scope and complexity (Saqr,
López-Pernas and Misiejuk 2026). This principle extends to software
verification through independent benchmarks, predefined numerical
tolerances, and simulation-based validation. It also underpins CarmNote,
Dynalytics’ portable analytical environment, whose computational engines
are evaluated against R, Python, SPSS, Mplus, NIST reference datasets,
and published results (Saqr and López-Pernas 2026). This article
documents the application of these principles to latents version 1.5.24.

The verification framework follows six principles. First, independence:
references must be independently implemented, with each function
compared against an R package, Mplus, and Latent GOLD; published
analyses and Stata and SAS provide additional evidence. Second,
predefined criteria: numerical tolerances and simulation criteria are
established before reference results are examined. Third, completeness:
comparisons cover all reported estimates, standard errors, likelihoods,
information criteria, posterior probabilities, and classification
statistics, as well as function arguments and composite operations.
Fourth, explained differences: a difference from a reference is accepted
only when the documented behaviour of that reference accounts for it,
and the explanation expires when the difference disappears. Fifth,
currency: every result is tied to the source code that produced it, and
a change to the code withdraws its credit until the comparison is rerun.
Sixth, falsifiability: tests run on a separate machine, and a skipped or
failing test earns no credit. The subsections below state these
principles in detail.

### Independent reference sources

A function family is considered verified when it agrees with four
required references, an R package, Mplus, Latent GOLD, and
simulation-based recovery of known parameters. These references serve
different purposes. An R package provides an independently implemented
computational comparison. Mplus and Latent GOLD provide established
implementations of the same statistical models. Simulation-based
recovery evaluates whether the estimates correspond to the parameters
used to generate the data.

Published analyses and output from Stata and SAS provide additional
evidence. A program is counted as one source regardless of how many of
its outputs are included in the comparison. Agreement on a single-class
model is reported and does not count as a source, because such a model
confirms the arithmetic of a regression or a probability density and
leaves the estimation of a mixture untested.

A reference is independent when it is produced by other authors,
reported in a publication, or computed from the definition of a quantity
with code that shares no implementation with latents. Calculations
reconstructed from mathematical definitions are reported separately and
do not count as independent software sources.

### Numerical tolerances and comparison criteria

Comparison tolerances are established before reference values are
examined. Mplus prints three decimal places and Latent GOLD prints four,
so numerical agreement is assessed at half a unit of the last printed
digit, with a small additional allowance for the point at which each
program terminates its search. For simulation-based validation, the
criteria for parameter bias and confidence-interval coverage are fixed
before the first replicate is generated.

The comparison includes every quantity the reference implementation
reports. These quantities are the log likelihood, the number of
parameters, the parameter estimates, the standard errors, the
information criteria, the posterior probabilities and the classification
statistics. Because the labels of latent classes are arbitrary, fitted
classes are matched to the reference classes by the single permutation
that brings the two solutions closest, so that a difference in class
order is never read as a difference in the estimated model.

### Treatment of differences

A numerical difference is accepted only when its cause is explained by
the documented behaviour of the reference implementation. Examples are
convergence to a local maximum, a stopping rule that terminates before
the maximum is reached, and a different definition of a statistic. Each
accepted difference is recorded in a register alongside the comparison,
and the entry expires when the difference no longer occurs. A difference
in the number of estimated parameters is never accepted, because it
indicates that the programs are fitting different models.

### Reproducibility and currency of evidence

Every comparison is stored with checksums of the latents source code. A
result remains current only while those checksums match the present
source. A change to the source code withdraws the credit of every result
obtained before it until the relevant comparisons have been rerun. Tests
are executed on a machine separate from the one used to write the code,
and skipped and failing tests contribute no credit. The record is
therefore conditional on the actual version of the software, and
previously obtained results are never treated as permanently valid
(Oberkampf and Roy 2010).

## Layers of evidence

The framework combines complementary evidence, since no single
verification method can identify every class of error. Cross-software
comparisons establish agreement with independent implementations, while
simulation studies assess recovery of known parameters. Additional
testing examines computational properties that external comparisons
alone cannot establish. These include metamorphic tests, adversarial
datasets, independent reconstruction of likelihoods and derivatives,
systematic argument testing, and validation of invalid-input handling. A
function is considered verified only when it satisfies the applicable
requirements across these evidence layers.

The evidence is organised in ten layers. The first three compare latents
with independent sources, the fourth tests the recovery of known
parameters, the next five need no second implementation, and the last is
the examination of the evidence by researchers.

1.  Comparison with commercial statistical software
2.  Comparison with R packages
3.  Reproduction of published analyses
4.  Recovery of known parameters
5.  Metamorphic testing
6.  Adversarial testing
7.  Invalid-input testing
8.  Argument sweeps
9.  Identity of composite functions with their core fits
10. Manual verification by researchers

Agreement between software packages cannot identify an error that the
compared implementations share, which is the purpose of layers 5 to 9.
They contribute 17,049 current checks and are reported separately from
the independent reference sources.

### 1. Commercial statistical software

The comparison includes Latent GOLD 6.1, Mplus, Stata and SAS. Latent
GOLD is run on the datasets fitted by latents, and its syntax, listings
and classification files are retained with the corresponding inputs.
Mplus evidence is obtained from runs of the demonstration version, from
the output accompanying the examples of the Mplus User’s Guide (Muthén
and Muthén 1998–2017), and from examples published by the UCLA
Statistical Methods and Data Analytics group. Stata comparisons use the
examples of the `gsem` manual. SAS comparisons use output from PROC LCA,
PROC FMM and PROC TRAJ as reported in documentation and tutorials.

The commercial programs account for 30,827 current checks. Of these,
3,678 come from the retained runs of the programs, and the others from
the harness and the detailed comparisons described below. 20 registers
of explained differences hold 59 entries.

### 2. R packages

38 R packages estimate models that latents also implements, among them
poLCA, glca, multilevLCA, depmixS4, mclust, LMest, seqHMM, flexmix,
mixtools and lcmm. A harness of 24 suites runs latents and the
corresponding packages on shared datasets and compares every output
column, which contributes 10,928 current checks. A further set of
detailed comparisons examines individual models against one reference
implementation at a time and contributes 20,152 checks.

The growth mixture models are compared with lcmm, which agrees with
latents on their likelihoods, their estimates and their predictions. The
subject-specific predictions are compared on every person of the fitted
data, for each class and averaged over the classes.

### 3. Published analyses

Published numerical results are a reference independent of the current
software implementations. The comparison reproduces numbers reported in
papers and books from the corresponding data. These analyses include
Goodman’s latent class models and the worked examples published with
poLCA, mclust, LMest and lcmm. Published results anchor the comparison
to analyses that their authors have already presented and defended.

#### Summary of reference sources

| Reference | Kind | Function families | Current checks |
|:---|:---|---:|---:|
| Mplus | commercial program | 7 | 17,953 |
| Latent GOLD | commercial program | 11 | 12,482 |
| SAS | commercial program | 5 | 296 |
| Stata | commercial program | 2 | 96 |
| mclust | R package | 4 | 3,083 |
| depmixS4 | R package | 5 | 2,474 |
| poLCA | R package | 2 | 2,016 |
| glca | R package | 3 | 625 |
| multilevLCA | R package | 3 | 592 |
| lcmm | R package | 3 | 585 |
| flexmix | R package | 3 | 561 |
| LMest | R package | 1 | 398 |
| mitools | R package | 1 | 166 |
| pgmm | R package | 1 | 129 |
| MoEClust | R package | 2 | 104 |
| OpenMx | R package | 1 | 98 |
| Rmixmod | R package | 3 | 90 |
| mixtools | R package | 3 | 89 |
| mice | R package | 1 | 62 |
| survival | R package | 2 | 62 |
| sandwich | R package | 1 | 56 |
| BayesLCA | R package | 1 | 44 |
| msm | R package | 1 | 38 |
| lavaan | R package | 2 | 37 |
| teigen | R package | 1 | 36 |
| MASS | R package | 3 | 34 |
| randomLCA | R package | 3 | 33 |
| EMCluster | R package | 1 | 30 |
| stats lm/glm | R package | 1 | 21 |
| mitml | R package | 1 | 20 |
| AER | R package | 2 | 19 |
| GLMMadaptive | R package | 1 | 15 |
| pscl | R package | 2 | 15 |
| seqHMM | R package | 1 | 12 |
| Stan | R package | 2 | 12 |
| crimCV | R package | 2 | 10 |
| censReg | R package | 1 | 9 |
| lme4 | R package | 1 | 6 |
| nnet | R package | 1 | 6 |
| mixsmsn | R package | 1 | 5 |
| survey | R package | 1 | 5 |
| ordinal | R package | 1 | 2 |
| Published analyses | published | 8 | 196 |
| simulab (known parameters) | simulation recovery | 11 | 559 |

References against which latents is verified and validated. {.table}

### 4. Recovery of known parameters

The simulab package generates data from latent class, latent profile,
two-level, hidden Markov, regression mixture and growth mixture models
with known parameters. Each simulation design is replicated between 10
and 100 times with fixed random seeds. latents is fitted to every
replicate, and the estimates are compared with the generating values.

A parameter is considered recovered when the mean estimate lies within
3.5 Monte Carlo standard errors of its true value (Morris, White and
Crowther 2019) and when the proportion of 95% confidence intervals that
contain the true parameter lies within the central 99.9% binomial range.
Functions that select the number of classes are evaluated by how often
they select the generating number. At this build 278 recovery checks
across 650 simulated datasets are current.

Simulation also provides evidence about the behaviour of statistical
methods. The three-step estimator of covariate effects, implemented by
[`r3step()`](https://pak.dynasite.org/latents/reference/r3step.md) and
corresponding to R3STEP in Mplus, produced confidence intervals for the
class intercepts that covered the true values in 84% and 88% of
replicates. The estimator treats the classification from the first step
as fixed, and its standard errors therefore omit the uncertainty of that
step (Bakk, Oberski and Vermunt 2014). The standard errors produced by
latents agree with those of Mplus to every printed digit. The coverage
shortfall is consequently reported as a property of the method.
Verification establishes that a method has been implemented
consistently, and validation can then reveal a limitation of the method
itself.

### 5. Metamorphic testing

Metamorphic testing examines transformations of the input whose effect
on the output is known in advance (Segura et al. 2016). The model is
refitted after rows are permuted, after groups, categories and
indicators are renamed, and after measurement units are changed by scale
factors from $`10^{-5}`$ to $`10^{6}`$. Further transformations
duplicate every unit or add groups of zero weight. The output tables of
the refitted model must equal the original output carried through the
same transformation. These tests contribute 885 checks.

### 6. Adversarial testing

Adversarial suites examine data configurations that are known to
challenge mixture-model software. The cases include a category observed
in only three rows, a class of nine rows, weakly separated classes,
nearly singular covariance matrices, indicators that differ by eleven
orders of magnitude, and likelihood functions with many local maxima.
Each case separates the behaviour of the computation from the behaviour
of the search. Initialized at a reference solution, latents must remain
at that maximum. Initialized by its own search, it must reach a maximum
at least as high as the reference’s. The likelihood, its gradient and
its information matrix are also reconstructed from the fitted tables
with independent code and numerical differentiation. These tests
contribute 1,325 checks.

### 7. Invalid-input testing

Invalid inputs are rejected through classed conditions, of which latents
defines 108. Of the 1,829 assertions in the test suites that require an
input to be rejected, 1,612 specify the expected class, so a rejection
for the wrong reason fails the assertion. The tests therefore verify
that an invalid input is refused and that the software identifies the
nature of the failure.

### 8. Argument sweeps

The argument sweep fits every function at each option of each argument,
on several datasets. Every combination is checked against a reference
that does not use the likelihood code of latents. The sweep comprises 12
modules and 8,312 current checks.

### 9. Composite functions

Class enumeration and the pooling of multiply imputed analyses estimate
no model of their own. Every model fitted within them must equal the
direct fit of the corresponding core function exactly, so that the
evidence for the core function also applies to the composite procedure.
Their additional computations are compared with independent
implementations. Information criteria and classification statistics are
compared with Latent GOLD, Mplus, mclust and poLCA, and Rubin’s rules
with mice, mitools and mitml.

### 10. Manual verification by researchers

The evidence is also examined by researchers. It is held in Prova, a
verification record that documents every comparison extensively. Each
comparison is kept there as a case in which the two implementations are
listed side by side, with the code of each, the data, the raw output of
each program, and every compared number with its difference and its
tolerance. Researchers who work with Latent GOLD and Mplus inspect the
cases, question the settings that were used, and can repeat any analysis
from the files of its case.

## Coverage across function families

The table reports, for each function family, the number of datasets on
which each required reference agrees with latents, the number of
independent sources, the number of current checks and the number of
failed checks. Composite functions satisfy the R, Mplus and Latent GOLD
requirements through their core functions.

| Function | R | Mplus | Latent GOLD | simulab recovery | Sources | Checks | Failed |
|:---|---:|---:|---:|---:|---:|---:|---:|
| [`lpa()`](https://pak.dynasite.org/latents/reference/lpa.md) | 81 | 212 | 213 | 100 | 17 | 16,799 | 0 |
| [`multilpa()`](https://pak.dynasite.org/latents/reference/multilpa.md) | 3 | 56 | 85 | 40 | 6 | 8,843 | 0 |
| [`lca()`](https://pak.dynasite.org/latents/reference/lca.md) | 76 | no | 71 | 100 | 11 | 8,019 | 0 |
| [`multilca()`](https://pak.dynasite.org/latents/reference/multilca.md) | 8 | 16 | 18 | 40 | 4 | 6,163 | 0 |
| [`lta()`](https://pak.dynasite.org/latents/reference/lta.md) | 23 | 5 | 6 | 100 | 6 | 3,648 | 0 |
| [`mixture_regression()`](https://pak.dynasite.org/latents/reference/mixture_regression.md) | 16 | 2 | 9 | 100 | 14 | 2,631 | 0 |
| `mixture_regression(random =)` | 7 | 5 | 5 | 50 | 8 | 2,350 | 0 |
| `three_step() / r3step()` | 3 | 70 | 79 | 100 | 7 | 3,157 | 0 |
| `bootstrap_lrt() / VLMR` | 1 | no | 62 | 30 | 3 | 5,495 | 0 |
| `enumerate_*() / compare_models()` | 6 | via core fits (345) | yes | 60 | 10 | 390 | 0 |
| [`pool_imputations()`](https://pak.dynasite.org/latents/reference/pool_imputations.md) | 2 | via core fits (56) | via core fits (85) | 30 | 3 | 766 | 0 |
| `fmm() / enumerate_fmm()` | 2 | no | yes | no | 5 | 675 | 0 |

Required references by function: datasets on which each agrees. {.table
style="width:100%;"}

Across function families the evidence covers 681 distinct datasets and
650 simulated datasets from 12 simulation designs and seed sets. The
table also shows the depth of the evidence. Some functions are compared
on many datasets, and others have fewer direct comparisons and rely on
their verified core functions.

## Estimation conventions

Agreement between statistical programs is conditional on their
conventions. Before numbers are compared, the relevant convention is
reproduced, or the comparison is restricted to a quantity that the
programs define alike. The conventions are stated here with their
treatment.

### Mplus

The MLR standard errors of Mplus omit the small-sample factor
$`n/(n-1)`$ of the sandwich estimator. For comparison, the robust
standard errors of latents are scaled by $`\sqrt{(n-1)/n}`$. TECH11
constructs its null model by deleting the first class and weights the
statistic differently, so the likelihood-ratio statistics are compared
and the p-values are left out.

### Latent GOLD

Latent GOLD defines its entropy R² as
``` math
1-\frac{EN}{nH},
```
where $`EN`$ is the entropy of the classification and $`H`$ the entropy
of the class sizes (Vermunt and Magidson 2016). latents and Mplus report
``` math
1-\frac{EN}{n\log K}.
```
The comparison therefore uses $`EN`$, and Latent GOLD’s statistic is
reconstructed from its definition.

### SAS

PROC LCA stops its EM algorithm when no parameter changes by more than
$`10^{-6}`$. On a flat likelihood surface this may occur before the
maximum is reached, and an EM algorithm with the same stopping rule
reproduces every printed estimate to the fourth decimal place. PROC LCA
reports its criteria on the deviance scale, and they are reproduced from
the log likelihood of latents. PROC TRAJ reports standard errors that
carry an undocumented factor $`\sqrt{N/(N-q)}`$, which is measured to
every printed digit and applied in the comparison.

### R packages

The Gaussian M-step of flexmix divides the residual sum of squares by
$`n`$ minus the rank of the design, so its fixed point differs from the
maximum-likelihood estimate. The step is replaced in the comparison, and
the Gaussian regression mixtures are also compared with mixtools.

### Search for the maximum

A program can stop at a maximum lower than the one another program
reaches. This occurs in Mplus and Stata at some numbers of classes, and
in the equal-variance grids of SAS PROC FMM. These cases are registered
when latents reaches the higher maximum, and latents is then also
evaluated at the reference’s solution, where it must reproduce the
reference’s likelihood.

## Missing data

latents estimates profile, class, multilevel and transition models from
incomplete indicators by full-information maximum likelihood, in which
each unit contributes through its observed indicators. Mplus uses the
same approach by default. Latent GOLD uses it under the option
`missing includeall`, and its option `missing excludeall` removes every
case that has a missing value. Comparisons on complete data carry
`missing excludeall`, which removes no observation there. Comparisons
that involve missing values use `missing includeall`.

### Missing indicators

A set of 7 simulated datasets with missing values extends the comparison
to the models built on the mixture. They include a distal outcome
estimated in three steps, a direct effect of a covariate on an
indicator, ordinal items, and two-level models with nominal and mixed
indicators. All 61 comparisons agree. The log likelihoods differ from
those of Latent GOLD by at most 3.6e-05 and from those of Mplus by at
most 2.4e-04, within the precision each program prints. Posterior
probabilities differ from those of Latent GOLD by at most 3.2e-06.

### Units with no observed indicator

The programs differ in their treatment of a unit for which no indicator
is observed. Latent GOLD retains such a unit, includes it in the sample
size and the information criteria, and assigns it posterior
probabilities equal to the class proportions. Mplus and latents omit the
unit because it holds no information about its class.
`drop_empty = FALSE` reproduces the Latent GOLD counts.

### Missing distal outcomes

When a distal outcome is missing for some units, those units cannot
contribute to the class means, and all three programs exclude them from
those means. The correction for classification error (Vermunt 2010)
requires the probabilities with which a unit of each class is assigned
to each class. Latent GOLD and Mplus estimate these probabilities from
all units classified in the first step, and
`three_step(missing = "exclude")` does the same. The resulting class
means differ from those of Latent GOLD by at most 4.7e-05 and from those
of Mplus by at most 4.8e-04.

Mixture regression and growth mixture models use the complete cases
under `missing = "omit"` and agree on those cases with mixtools and
lcmm.

## Scope and limits

The verification covers every exported function that estimates a model
or computes a statistic from a model. Plots, printed summaries and
argument handling are covered by the unit tests in `tests/testthat/`,
which comprise 304 files and examine the structure of the output and the
refusal of invalid inputs.

Several limits qualify the results. The Mplus comparisons use the
demonstration version, which permits at most six dependent variables, so
larger models are compared with Mplus through its published examples.
The Stata and SAS comparisons are based on printed output, which
restricts them to the datasets and models of their documentation.
Agreement is established at the precision each program prints, three
decimal places for Mplus and four for Latent GOLD. The comparisons with
commercial programs run from listings retained in a private repository,
outside the checks of the package on CRAN, and the package depends on
none of these programs.

Verification and validation do not establish that every possible model,
dataset or numerical configuration has been tested. The evidence applies
to the functions, datasets, simulation designs, conventions and
source-code version documented here.

All comparisons are documented in Prova and listed side by side. Each is
retained as a case that contains the code of both implementations, the
data, the raw output of both programs, and every compared number with
its tolerance. Each reported figure can therefore be traced to the two
values behind it.

## References

Bakk, Z., Oberski, D. L., & Vermunt, J. K. (2014). Relating latent class
assignments to external variables: Standard errors for correct
inference. *Political Analysis*, 22(4), 520–540.
<https://doi.org/10.1093/pan/mpu003>

Cook, S. R., Gelman, A., & Rubin, D. B. (2006). Validation of software
for Bayesian models using posterior quantiles. *Journal of Computational
and Graphical Statistics*, 15(3), 675–692.
<https://doi.org/10.1198/106186006X136976>

Haughton, D., Legrand, P., & Woolford, S. (2009). Review of three latent
class cluster analysis packages: Latent Gold, poLCA, and MCLUST. *The
American Statistician*, 63(1), 81–91.
<https://doi.org/10.1198/tast.2009.0016>

McLachlan, G. J., & Peel, D. (2000). *Finite mixture models*. Wiley.
<https://doi.org/10.1002/0471721182>

Morris, T. P., White, I. R., & Crowther, M. J. (2019). Using simulation
studies to evaluate statistical methods. *Statistics in Medicine*,
38(11), 2074–2102. <https://doi.org/10.1002/sim.8086>

Muthén, L. K., & Muthén, B. O. (1998–2017). *Mplus user’s guide* (8th
ed.). Los Angeles, CA: Muthén & Muthén.

Oberkampf, W. L., & Roy, C. J. (2010). *Verification and validation in
scientific computing*. Cambridge University Press.
<https://doi.org/10.1017/CBO9780511760396>

Saqr, M., & López-Pernas, S. (2026). CarmNote: A portable, reproducible,
single-file computational software purely in JavaScript. In *Proceedings
of the 26th International Symposium on Computers in Education (SIIE
2026)*.

Saqr, M., López-Pernas, S., & Misiejuk, K. (2026). Dynalytics: The birth
of a framework for rigorous analytics of dynamical systems. In M. Saqr,
K. Misiejuk, & S. López-Pernas (Eds.), *Innovations in analytics of
learning dynamics* (pp. 3–17). Communications in Computer and
Information Science. Springer.
<https://doi.org/10.1007/978-3-032-34157-0_1>

Segura, S., Fraser, G., Sánchez, A. B., & Ruiz-Cortés, A. (2016). A
survey on metamorphic testing. *IEEE Transactions on Software
Engineering*, 42(9), 805–824. <https://doi.org/10.1109/TSE.2016.2532875>

Vermunt, J. K., & Magidson, J. (2016). *Technical guide for Latent GOLD
5.1: Basic, advanced, and syntax*. Belmont, MA: Statistical Innovations
Inc.

Vermunt, J. K. (2010). Latent class modeling with covariates: Two
improved three-step approaches. *Political Analysis*, 18(4), 450–469.
<https://doi.org/10.1093/pan/mpq025>
