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
latents (Saqr et al. 2026), a software package for latent class, latent
profile, multilevel, transition, regression mixture and related models.
The assessment compares latents with commercial statistical programs, R
packages, published analyses and independently generated data with known
parameters. It also employs metamorphic tests, adversarial test cases,
independent reconstruction of likelihood derivatives, argument sweeps
and explicit tests of invalid inputs. The comparisons were run on
latents 1.8.3 and 1.8.18.

The evidence comprises 621,315 tests and runs of latents functions, each
counted once, in which 6,939,380 numbers are compared, on 87,454
distinct datasets. Of these, 39,850 tests compare latents with 4
commercial programs, 53 R packages and 22 published analyses on 2,615
datasets (27,060 against the commercial programs, 12,496 against R
packages and 294 against published analyses). Parameter recovery is
assessed in 4,602 tests and 3,631 runs on 3,635 simulated datasets, and
simulation studies contribute 554,948 runs on 81,283 further simulated
datasets. A run is one fit or call of one latents function on one
simulated dataset whose result is compared with the generating values or
with a nominal rate. A further 18,284 tests address properties that do
not require a second software implementation: 10,912 against independent
code written for the verification, 807 of components and 6,565 of
invariance, identities and refusals.

## Challenges of verifying mixture models

Three characteristics of finite mixture models present particular
challenges for software verification. First, the likelihood function may
exhibit multiple local maxima, allowing an estimation algorithm to
converge to a suboptimal solution rather than the global maximum.
Second, mixture models are subject to label switching (McLachlan and
Peel 2000), whereby equivalent solutions may differ solely in the
permutation of class labels despite representing the same underlying
model. Third, parameter estimates may occur on the boundary of the
admissible parameter space, where the assumptions underlying
conventional inferential procedures may no longer hold.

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
produced three distinct solutions when applied to the same dataset
(Haughton, Legrand and Woolford 2009).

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
and published results (Saqr and López-Pernas 2026a). This article
documents the application of these principles to latents.

The verification framework follows four principles. First, independence:
references must be independently implemented, with each function
compared against an R package, Mplus, and Latent GOLD; published
analyses and Stata and SAS provide additional evidence. Second,
predefined criteria: numerical tolerances and simulation criteria are
established before reference results are examined. Third, completeness:
comparisons cover all reported estimates, standard errors, likelihoods,
information criteria, posterior probabilities, and classification
statistics, as well as function arguments and composite operations.
Fourth, falsifiability: tests run on a separate machine, and a failing
test earns no credit. The subsections below state these principles in
detail.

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

### Reproducibility

Every comparison is stored with the version and the checksums of the
latents source code it was run on. When a comparison is run again on a
later version, the new result replaces the earlier one. Tests are
executed on a machine separate from the one used to write the code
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
They contribute 18,284 checks and are reported separately from the
independent reference sources.

### 1. Commercial statistical software

The comparison includes Latent GOLD 6.1 (Vermunt and Magidson 2016),
Mplus, Stata and SAS. Latent GOLD is run on the datasets fitted by
latents, and its syntax, listings and classification files are retained
with the corresponding inputs. Mplus evidence is obtained from runs of
Mplus 9.1.1, from the output accompanying the examples of the Mplus
User’s Guide (Muthén and Muthén 1998–2017), and from examples published
by the UCLA Statistical Methods and Data Analytics group. Stata
comparisons use the examples of the `gsem` manual. SAS comparisons use
output from PROC LCA, PROC FMM and PROC TRAJ as reported in
documentation and tutorials.

The commercial programs account for 27,060 checks. Of these, 3,678 come
from the retained runs of the programs, and the others from the harness
and the detailed comparisons described below.

### 2. R packages

53 R packages (R Core Team 2025) estimate models that latents also
implements, among them poLCA, glca, multilevLCA, depmixS4, mclust,
LMest, seqHMM, flexmix, mixtools and lcmm. A harness of 24 suites runs
latents and the corresponding packages on shared datasets and compares
every output column, which contributes 10,928 checks. A further set of
detailed comparisons examines individual models against one reference
implementation at a time and contributes 24,391 checks.

The growth mixture models are compared with lcmm, which agrees with
latents on their likelihoods, their estimates and their predictions. The
subject-specific predictions are compared on every person of the fitted
data, for each class and averaged over the classes.

| Package         | Checks | Failed | Reference                               |
|:----------------|-------:|-------:|:----------------------------------------|
| mclust          |  3,165 |      0 | Scrucca et al. 2023                     |
| depmixS4        |  2,523 |      0 | Visser and Speekenbrink 2010            |
| poLCA           |  2,022 |      0 | Linzer and Lewis 2011                   |
| lcmm            |    656 |      0 | Proust-Lima, Philipps and Liquet 2017   |
| glca            |    625 |      0 | Kim et al. 2022                         |
| multilevLCA     |    592 |      0 | Di Mari and Lyrvall 2023                |
| flexmix         |    567 |      0 | Grün and Leisch 2008                    |
| LMest           |    398 |      0 | Bartolucci, Pandolfi and Pennoni 2017   |
| mitools         |    166 |      0 | Lumley 2004b                            |
| sandwich        |    157 |      0 | Zeileis, Köll and Graham 2020           |
| MoEClust        |    138 |      0 | Murphy and Murphy 2020                  |
| pgmm            |    129 |      0 | McNicholas et al. 2011                  |
| survival        |    122 |      0 | Therneau and Grambsch 2000              |
| msm             |    107 |      0 | Jackson 2011                            |
| stats           |    105 |      0 | R Core Team 2025                        |
| OpenMx          |     98 |      0 | Neale et al. 2016                       |
| Rmixmod         |     90 |      0 | Lebret et al. 2015                      |
| mixtools        |     89 |      0 | Benaglia et al. 2009                    |
| Stan            |     82 |      0 | Carpenter et al. 2017                   |
| lavaan          |     73 |      0 | Rosseel 2012                            |
| mice            |     66 |      0 | van Buuren and Groothuis-Oudshoorn 2011 |
| survey          |     57 |      0 | Lumley 2004a                            |
| randomLCA       |     46 |      0 | Beath 2017                              |
| teigen          |     46 |      0 | Andrews et al. 2018                     |
| BayesLCA        |     44 |      0 | White and Murphy 2014                   |
| nlme            |     42 |      0 | Pinheiro and Bates 2000                 |
| GLMMadaptive    |     41 |      0 | Rizopoulos 2018                         |
| lme4            |     37 |      0 | Bates et al. 2015                       |
| MASS            |     34 |      0 | Venables and Ripley 2002                |
| betareg         |     30 |      0 | Cribari-Neto and Zeileis 2010           |
| EMCluster       |     30 |      0 | Chen and Maitra 2012                    |
| tidySEM         |     30 |      0 | Van Lissa 2020                          |
| pscl            |     23 |      0 | Zeileis, Kleiber and Jackman 2008       |
| mitml           |     20 |      0 | Grund, Robitzsch and Luedtke 2015       |
| VGAM            |     20 |      0 | Yee 2010                                |
| AER             |     19 |      0 | Kleiber and Zeileis 2008                |
| effectsize      |     14 |      0 | Ben-Shachar, Lüdecke and Makowski 2020  |
| mixsmsn         |     13 |      0 | Prates, Cabral and Lachos 2013          |
| seqHMM          |     12 |      0 | Helske and Helske 2019                  |
| flexsurv        |     10 |      0 | Jackson 2016                            |
| nnet            |     10 |      0 | Venables and Ripley 2002                |
| censReg         |      9 |      0 | Henningsen 2010                         |
| crimCV          |      8 |      0 | Nielsen 2011                            |
| fpc             |      8 |      0 | Hennig 2003                             |
| overlapping     |      8 |      0 | Pastore 2018                            |
| tna             |      5 |      0 | Tikka, López-Pernas and Saqr 2025       |
| glmmTMB         |      4 |      0 | Brooks et al. 2017                      |
| glmnet          |      4 |      0 | Friedman, Hastie and Tibshirani 2010    |
| expm            |      3 |      0 | Maechler, Dutang and Goulet 2010        |
| mirt            |      3 |      0 | Chalmers 2012                           |
| psych           |      3 |      0 | Revelle 2007                            |
| marginaleffects |      2 |      0 | Arel-Bundock, Greifer and Heiss 2024    |
| ordinal         |      2 |      0 | Christensen 2010                        |

R packages compared with latents. {.table}

### 3. Published analyses

Published numerical results are a reference independent of the current
software implementations. The comparison reproduces numbers reported in
papers and books (McCutcheon 1987; Agresti and Lang 1993; Dayton 1998;
Andruff et al. 2009; Zhou and Lange 2010; Masyn 2013; Asparouhov and
Muthén 2014; Muthén and Asparouhov 2022) from the corresponding data.
These analyses include Goodman’s latent class models (Goodman 1974,
2002) and the worked examples published with poLCA, mclust, LMest
(Pennoni, Pandolfi and Bartolucci 2024) and lcmm. Published results
anchor the comparison to analyses that their authors have already
presented and defended.

### 4. Recovery of known parameters

The simulab package (Saqr and López-Pernas 2026b) generates data from
latent class, latent profile, two-level, hidden Markov, regression
mixture and growth mixture models with known parameters. Each simulation
design is replicated between 10 and 100 times with fixed random seeds.
latents is fitted to every replicate, and the estimates are compared
with the generating values.

A parameter is considered recovered when the mean estimate lies within
3.5 Monte Carlo standard errors of its true value (Morris, White and
Crowther 2019) and when the proportion of 95% confidence intervals that
contain the true parameter lies within the central 99.9% binomial range.
Functions that select the number of classes are evaluated by how often
they select the generating number. The evidence holds 4,602 recovery
checks across 3,635 simulated datasets.

Larger simulation studies examine bias, the calibration of standard
errors, interval coverage and the size of tests over a grid of
conditions, with up to 1,000 replicates in each condition. Every
replicate is a dataset drawn with its own seed, and every fit of latents
to it is a run. The studies hold 554,948 runs, first-step fits included,
on 81,283 datasets, in which 2,781,359 estimates are compared with their
generating values.

| Study | Function | Runs | Compared with |
|:---|:---|---:|:---|
| three-step multilevel LPA simulation | three_step | 431,998 | known parameters and nominal 95% coverage |
| three-step multilevel LPA simulation | multilpa | 36,000 | known parameters and nominal 95% coverage |
| three-step step-one coverage | three_step | 25,582 | known parameters and nominal 95% coverage |
| additive simulation | multilpa | 11,000 | known parameters: bias and 95% interval coverage |
| three-step categorical coverage | three_step | 6,416 | known parameters and nominal 95% coverage |
| families simulation | multilpa | 4,000 | known parameters: bias and 95% interval coverage |
| growth simulation | mixture_regression | 3,993 | known parameters: bias and 95% interval coverage |
| lta simulation | lta | 4,000 | known parameters: bias and 95% interval coverage |
| growth simulation | r3step | 3,982 | known parameters: bias and 95% interval coverage |
| three-step categorical coverage | lpa | 3,200 | known parameters and nominal 95% coverage |
| three-step step-one coverage | lpa | 3,198 | known parameters and nominal 95% coverage |
| factor rotation simulation | fmm | 1,500 | known parameters |
| blrt separation | enumerate_regressions | 1,395 | nominal 5% size of the bootstrap LRT |
| lrt size | compare_models | 1,200 | nominal 5% and 10% size of the likelihood-ratio test |
| lrt size | lpa | 1,200 | nominal 5% and 10% size of the likelihood-ratio test |
| three-step survival recovery | three_step | 1,199 | known parameters and 95% coverage |
| lrt orientation | lpa | 1,000 | nominal size (uniform p-values, KS test) |
| multilevel parametric recovery | mixture_regression | 797 | known parameters and 95% coverage |
| lrt size | lca | 600 | nominal 5% and 10% size of the likelihood-ratio test |
| lrt size | lta | 600 | nominal 5% and 10% size of the likelihood-ratio test |
| lta group partial simulation | lta | 600 | known parameters and coverage |
| multilevel lcga recovery | mixture_regression | 600 | known parameters and 95% coverage |
| survival mixtures recovery | mixture_regression | 600 | known parameters |
| lrt orientation | compare_models | 500 | nominal size (uniform p-values, KS test) |
| class tree simulation | class_tree | 400 | known tree: leaves and splits found (BIC selection, no nominal rate); known parameters, over the replicates with the true shape |
| class variables simulation | lca | 400 | known parameters |
| discrete factors simulation | lca | 400 | known parameters and 95% coverage |
| growth cluster random simulation | mixture_regression | 399 | known parameters and 95% coverage |
| growth distal recovery | mixture_regression | 400 | known parameters and 95% coverage |
| lasso dif simulation | lca | 400 | known direct effects: rate of selecting the true effect and each null effect (BIC selection, no nominal rate) |
| lpa distribution simulation | lpa | 400 | known parameters |
| lta occasion profiles simulation | lta | 400 | known parameters and 95% coverage |
| multivariate outcomes recovery | mixture_regression | 400 | known parameters (per-replicate estimates not saved; recovery.csv holds summaries) |
| response style simulation | lca | 400 | known parameters |
| ri-lta simulation | lta | 400 | known parameters and 95% coverage |
| survey design simulation | multilpa | 400 | finite-population parameters and 95% coverage of the design-based intervals |
| transition bootstrap lrt size | lta | 400 | nominal size (uniform p-values) |
| two-level fmm simulation | fmm | 400 | known parameters and 95% coverage |
| three-step survival recovery | lpa | 300 | known parameters and 95% coverage |
| three-step survival recovery | mixture_regression | 300 | known parameters and 95% coverage |
| lta completion recovery | lta | 250 | known parameters and 95% coverage |
| structural fmm simulation | fmm | 240 | known parameters and 95% coverage |
| bayes simulation | lca | 200 | known parameters and 95% coverage |
| bayes simulation | lpa | 200 | known parameters and 95% coverage |
| continuous-time lta recovery | lta | 200 | known parameters and 95% coverage |
| fmm categorical recovery | fmm | 199 | known parameters |
| growth integrated recovery | mixture_regression | 200 | known parameters and 95% coverage |
| joint survival recovery | mixture_regression | 200 | known parameters |
| known-class simulation | lta | 200 | known parameters and 95% coverage |
| known-class simulation | mixture_regression | 200 | known parameters and 95% coverage |
| lta two-level random simulation | lta | 200 | known parameters and 95% coverage |
| moment tests simulation | goodness_of_fit | 200 | nominal 5% size of the skewness and kurtosis tests |
| moment tests simulation | lpa | 200 | nominal 5% size of the skewness and kurtosis tests |
| transition bootstrap coverage | lta | 200 | generating parameters and nominal 95% bootstrap coverage |
| transition bootstrap coverage | parameter_inference | 200 | generating parameters and nominal 95% bootstrap coverage |
| transition bootstrap lrt size | bootstrap_lrt | 200 | nominal size (uniform p-values) |
| multilevel parametric recovery | multilca | 100 | known parameters and 95% coverage |
| multilevel parametric recovery | multilpa | 100 | known parameters and 95% coverage |
| growth two-part recovery | mixture_regression | 50 | known parameters and 95% coverage |
| ri-lta weights recovery | lta | 50 | known parameters and 95% coverage |

Simulation studies: runs of each function and what a run is compared
with. {.table}

The tests and runs of each function family follow. A test that concerns
several families appears in each of their rows, and a run belongs to one
family.

| Function family | Tests against programs, packages and papers | Internal tests | Recovery tests | Recovery runs | Simulation runs | Datasets | Failed |
|:---|---:|---:|---:|---:|---:|---:|---:|
| three_step() / r3step() | 1,336 | 2,128 | 48 | 6 | 469,193 | 48,152 | 0 |
| multilpa() | 7,107 | 3,948 | 140 | 54 | 51,500 | 51,841 | 0 |
| lpa() | 16,200 | 4,831 | 441 | 831 | 9,898 | 10,374 | 0 |
| lca() | 8,524 | 1,198 | 572 | 1,026 | 2,800 | 3,953 | 0 |
| lta() | 4,088 | 687 | 599 | 193 | 7,700 | 7,432 | 0 |
| mixture_regression(random =) | 2,782 | 393 | 397 | 160 | 5,850 | 6,147 | 0 |
| bootstrap_lrt() / VLMR | 2,101 | 3,442 | 4 | 30 | 1,595 | 1,729 | 0 |
| mixture_regression() | 2,894 | 563 | 395 | 912 | 2,300 | 3,386 | 0 |
| multilca() | 6,210 | 151 | 65 | 40 | 100 | 338 | 0 |
| fmm() / enumerate_fmm() | 1,276 | 254 | 1,963 | 208 | 2,340 | 2,650 | 0 |
| enumerate\_\*() / compare_models() | 471 | 173 | 26 | 146 | 1,700 | 1,908 | 0 |
| pool_imputations() | 248 | 705 | 17 | 30 | 0 | 37 | 0 |

Tests and runs by function family. {.table style="width:100%;"}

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
contribute 1,906 checks.

### 7. Invalid-input testing

Invalid inputs are rejected through classed conditions, of which latents
defines 136. Of the 2,979 assertions in the test suites that require an
input to be rejected, 2,729 specify the expected class, so a rejection
for the wrong reason fails the assertion. The tests therefore verify
that an invalid input is refused and that the software identifies the
nature of the failure.

### 8. Argument sweeps

The argument sweep fits every function at each option of each argument,
on several datasets. Every combination is checked against a reference
that does not use the likelihood code of latents. The sweep comprises 12
modules and 8,312 checks.

### 9. Composite functions

Class enumeration and the pooling of multiply imputed analyses estimate
no model of their own. Every model fitted within them must equal the
direct fit of the corresponding core function exactly, so that the
evidence for the core function also applies to the composite procedure.
Their additional computations are compared with independent
implementations. Information criteria and classification statistics are
compared with Latent GOLD, Mplus, mclust and poLCA, and Rubin’s rules
(Rubin 1987) with mice, mitools and mitml.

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
independent sources, the number of checks that agree and the number that
failed. A check fails when a value lies outside the tolerance and no
cause is identified, or when the test stops with an error; differences
with an identified cause are described under Scope and limits. Composite
functions satisfy the R, Mplus and Latent GOLD requirements through
their core functions.

| Function | R | Mplus | Latent GOLD | simulab recovery | Sources | Checks | Failed |
|:---|---:|---:|---:|---:|---:|---:|---:|
| [`lpa()`](https://pak.dynasite.org/latents/reference/lpa.md) | 152 | 448 | 340 | 1,334 | 24 | 18,204 | 0 |
| [`multilpa()`](https://pak.dynasite.org/latents/reference/multilpa.md) | 16 | 214 | 225 | 54 | 7 | 9,146 | 0 |
| [`lca()`](https://pak.dynasite.org/latents/reference/lca.md) | 130 | 352 | 260 | 1,032 | 13 | 9,054 | 0 |
| [`multilca()`](https://pak.dynasite.org/latents/reference/multilca.md) | 22 | 167 | 135 | 46 | 5 | 6,277 | 0 |
| [`lta()`](https://pak.dynasite.org/latents/reference/lta.md) | 101 | 172 | 84 | 193 | 11 | 4,456 | 0 |
| [`mixture_regression()`](https://pak.dynasite.org/latents/reference/mixture_regression.md) | 65 | 120 | 53 | 914 | 17 | 3,277 | 0 |
| `mixture_regression(random =)` | 45 | 101 | 48 | 160 | 7 | 3,043 | 0 |
| `three_step() / r3step()` | 10 | 141 | 90 | 6 | 9 | 3,426 | 0 |
| `bootstrap_lrt() / VLMR` | 5 | 98 | 63 | 30 | 4 | 5,503 | 0 |
| `enumerate_*() / compare_models()` | 18 | 39 | 9 | 146 | 13 | 494 | 0 |
| [`pool_imputations()`](https://pak.dynasite.org/latents/reference/pool_imputations.md) | 7 | via core fits (214) | via core fits (225) | 30 | 3 | 766 | 0 |
| `fmm() / enumerate_fmm()` | 28 | 96 | 31 | 207 | 7 | 1,486 | 0 |

Required references by function: datasets on which each agrees. {.table}

Across function families the evidence covers 2,615 distinct datasets,
3,635 simulated datasets from 226 simulation designs and seed sets, and
81,283 replicate datasets of the simulation studies; 79 datasets serve
both comparison and recovery. The table also shows the depth of the
evidence. Some functions are compared on many datasets, and others have
fewer direct comparisons and rely on their verified core functions.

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
which comprise 447 files and examine the structure of the output and the
refusal of invalid inputs.

Several limits qualify the results. The Stata and SAS comparisons are
based on printed output, which restricts them to the datasets and models
of their documentation. Agreement is established at the precision each
program prints, three decimal places for Mplus and four for Latent GOLD.
The comparisons with commercial programs run from listings retained in a
private repository, outside the checks of the package on CRAN, and the
package depends on none of these programs.

Verification and validation do not establish that every possible model,
dataset or numerical configuration has been tested. The evidence applies
to the functions, datasets, simulation designs, conventions and versions
documented here.

Programs that fit the same model can make different computational
choices: when the search stops, how many starting values it tries,
whether a probability may reach exactly 0 or 1, and how the last digit
is rounded. In 42 models such implementation differences led to
different values. In many of these cases latents reaches a better
solution, with a higher likelihood than the reference.

All comparisons are documented in Prova and listed side by side. Each is
retained as a case that contains the code of both implementations, the
data, the raw output of both programs, and every compared number with
its tolerance. Each reported figure can therefore be traced to the two
values behind it.

## Appendix: the verification matrix

The matrix was built on 2026-12-27 from the saved evidence of latents
1.8.3 and 1.8.18: 39,850 checks (3,366,280 values) against other
programs, packages and papers.

### Verification by function

| function | R | Mplus | Latent GOLD | simulab recovery | strength | sources | papers | datasets | checks |
|----|----|----|----|----|----|----|----|----|----|
| [`lpa()`](https://pak.dynasite.org/latents/reference/lpa.md) | yes (152) | yes (448) | yes (340) | yes (1,334) | ++++++​++++++​++++++​++++++ PPP | 24 | 3 | 509 | 18,204 |
| [`multilpa()`](https://pak.dynasite.org/latents/reference/multilpa.md) | yes (16) | yes (214) | yes (225) | yes (54) | ++++++​+ P | 7 | 1 | 287 | 9,146 |
| [`lca()`](https://pak.dynasite.org/latents/reference/lca.md) | yes (130) | yes (352) | yes (260) | yes (1,032) | ++++++​++++++​+ PPPPPP​PPP | 13 | 9 | 421 | 9,054 |
| [`multilca()`](https://pak.dynasite.org/latents/reference/multilca.md) | yes (22) | yes (167) | yes (135) | yes (46) | +++++ P | 5 | 1 | 192 | 6,277 |
| [`lta()`](https://pak.dynasite.org/latents/reference/lta.md) | yes (101) | yes (172) | yes (84) | yes (193) | ++++++​+++++ PPP | 11 | 3 | 245 | 4,456 |
| [`mixture_regression()`](https://pak.dynasite.org/latents/reference/mixture_regression.md) | yes (65) | yes (120) | yes (53) | yes (914) | ++++++​++++++​+++++ PPPP | 17 | 4 | 173 | 3,277 |
| `mixture_regression(random =)` | yes (45) | yes (101) | yes (48) | yes (160) | ++++++​+ P | 7 | 1 | 137 | 3,043 |
| `three_step() / r3step()` | yes (10) | yes (141) | yes (90) | yes (6) | ++++++​+++ P | 9 | 1 | 1,455 | 3,426 |
| `bootstrap_lrt() / VLMR` | yes (5) | yes (98) | yes (63) | yes (30) | ++++ | 4 | 0 | 104 | 5,503 |
| `enumerate_*() / compare_models()` | yes (18) | yes (39) | yes (9) | yes (146) | ++++++​++++++​+ | 13 | 0 | 62 | 494 |
| [`pool_imputations()`](https://pak.dynasite.org/latents/reference/pool_imputations.md) | yes (7) | via core fits (214) | via core fits (225) | yes (30) | +++ | 3 | 0 | 7 | 766 |
| `fmm() / enumerate_fmm()` | yes (28) | yes (96) | yes (31) | yes (207) | ++++++​+ P | 7 | 1 | 108 | 1,486 |

### Legend

- **Required references**: every function needs an R package, Mplus and
  Latent GOLD that agree with it on the same models and data, and
  recovery of known parameters from data simulated with simulab. Each
  cell is *yes* with the number of datasets (none shown when the checks
  use inline data), or *no*; recovery counts the simulated datasets (the
  replicates of every simulab design). Published papers, Stata and SAS
  add sources but are not required. *Via core fits*: a composite
  function (the enumeration functions; pool_imputations()) runs core
  functions and adds a layer; with a current check that every fit inside
  it is the direct core fit, it meets the R, Mplus and Latent GOLD
  requirements through the core functions, and its layer is checked
  against independent references of its own.
- **Strength**: one `+` per *source*, an independent program or package
  (another R package, Mplus, Latent GOLD, Stata, Python) whose results
  agree for a model with two or more classes; one `P` per published
  paper whose printed numbers are reproduced. `++++ PP` is four sources
  and two papers.
- **Not counted**: agreement on one-class reductions only (marked “(1
  class)”), our own independent code, component checks and internal
  checks.
- **Datasets**: distinct datasets on which the function was compared
  with a source or a paper, for models with two or more classes (the
  harness, the sweep, the kits and the testthat simulation kits that the
  other program ran). A dataset used by several kits counts once; tests
  with small inline data are not counted, so this is a lower bound.
- **Checks**: harness quantities, kit quantities, argument-sweep checks
  and passed testthat expectations that agree with a reference other
  than latents itself.

## References

Agresti, A., & Lang, J. B. (1993). Quasi-Symmetric Latent Class Models,
with Application to Rater Agreement. *Biometrics*, 49(1), 131.
<https://doi.org/10.2307/2532608>

Andrews, J. L., Wickins, J. R., Boers, N. M., & McNicholas, P. D.
(2018). teigen: An R Package for Model-Based Clustering and
Classification via the Multivariate t Distribution. *Journal of
Statistical Software*, 83(7). <https://doi.org/10.18637/jss.v083.i07>

Andruff, H., Carraro, N., Thompson, A., Gaudreau, P., & Louvet, B.
(2009). Latent Class Growth Modelling: A Tutorial. *Tutorials in
Quantitative Methods for Psychology*, 5(1), 11–24.
<https://doi.org/10.20982/tqmp.05.1.p011>

Arel-Bundock, V., Greifer, N., & Heiss, A. (2024). How to Interpret
Statistical Models Using marginaleffects for R and Python. *Journal of
Statistical Software*, 111(9). <https://doi.org/10.18637/jss.v111.i09>

Asparouhov, T., & Muthén, B. (2014). Auxiliary Variables in Mixture
Modeling: Three-Step Approaches Using Mplus. *Structural Equation
Modeling: A Multidisciplinary Journal*, 21(3), 329–341.
<https://doi.org/10.1080/10705511.2014.915181>

Bartolucci, F., Pandolfi, S., & Pennoni, F. (2017). LMest: An R Package
for Latent Markov Models for Longitudinal Categorical Data. *Journal of
Statistical Software*, 81(4). <https://doi.org/10.18637/jss.v081.i04>

Bates, D., Mächler, M., Bolker, B., & Walker, S. (2015). Fitting Linear
Mixed-Effects Models Using lme4. *Journal of Statistical Software*,
67(1). <https://doi.org/10.18637/jss.v067.i01>

Beath, K. J. (2017). randomLCA: An R Package for Latent Class with
Random Effects Analysis. *Journal of Statistical Software*, 81(13).
<https://doi.org/10.18637/jss.v081.i13>

Benaglia, T., Chauveau, D., Hunter, D. R., & Young, D. (2009). mixtools:
An R Package for Analyzing Finite Mixture Models. *Journal of
Statistical Software*, 32(6). <https://doi.org/10.18637/jss.v032.i06>

Ben-Shachar, M., Lüdecke, D., & Makowski, D. (2020). effectsize:
Estimation of Effect Size Indices and Standardized Parameters. *Journal
of Open Source Software*, 5(56), 2815.
<https://doi.org/10.21105/joss.02815>

Brooks, M., Kristensen, K., van Benthem, K. J., Magnusson, A., Berg, C.,
Nielsen, A., Skaug, H., Mächler, M., & Bolker, B. (2017). glmmTMB
Balances Speed and Flexibility Among Packages for Zero-inflated
Generalized Linear Mixed Modeling. *The R Journal*, 9(2), 378.
<https://doi.org/10.32614/RJ-2017-066>

Carpenter, B., Gelman, A., Hoffman, M. D., Lee, D., Goodrich, B.,
Betancourt, M., Brubaker, M., Guo, J., Li, P., & Riddell, A. (2017).
Stan: A Probabilistic Programming Language. *Journal of Statistical
Software*, 76(1). <https://doi.org/10.18637/jss.v076.i01>

Chalmers, R. P. (2012). mirt: A Multidimensional Item Response Theory
Package for the R Environment. *Journal of Statistical Software*, 48(6).
<https://doi.org/10.18637/jss.v048.i06>

Chen, W.-C., & Maitra, R. (2012). *EMCluster: EM Algorithm for
Model-Based Clustering of Finite Mixture Gaussian Distribution*. R
package. <https://doi.org/10.32614/CRAN.package.EMCluster>

Christensen, R. H. B. (2010). *ordinal: Regression Models for Ordinal
Data*. R package. <https://doi.org/10.32614/CRAN.package.ordinal>

Cook, S. R., Gelman, A., & Rubin, D. B. (2006). Validation of software
for Bayesian models using posterior quantiles. *Journal of Computational
and Graphical Statistics*, 15(3), 675–692.
<https://doi.org/10.1198/106186006X136976>

Cribari-Neto, F., & Zeileis, A. (2010). Beta Regression in R. *Journal
of Statistical Software*, 34(2). <https://doi.org/10.18637/jss.v034.i02>

Dayton, C. (1998). *Latent Class Scaling Analysis*. SAGE Publications.
<https://doi.org/10.4135/9781412984720>

Di Mari, R., & Lyrvall, J. (2023). *multilevLCA: Estimates and Plots
Single-Level and Multilevel Latent Class Models*. R package.
<https://doi.org/10.32614/CRAN.package.multilevLCA>

Friedman, J., Hastie, T., & Tibshirani, R. (2010). Regularization Paths
for Generalized Linear Models via Coordinate Descent. *Journal of
Statistical Software*, 33(1). <https://doi.org/10.18637/jss.v033.i01>

Goodman, L. A. (1974). Exploratory latent structure analysis using both
identifiable and unidentifiable models. *Biometrika*, 61(2), 215–231.
<https://doi.org/10.1093/biomet/61.2.215>

Goodman, L. A. (2002). Latent Class Analysis: The Empirical Study of
Latent Types, Latent Variables, and Latent Structures. In J. A.
Hagenaars & A. L. McCutcheon (Eds.), *Applied Latent Class Analysis*
(pp. 3–55). Cambridge University Press.
<https://doi.org/10.1017/CBO9780511499531.002>

Grün, B., & Leisch, F. (2008). FlexMix Version 2: Finite Mixtures with
Concomitant Variables and Varying and Constant Parameters. *Journal of
Statistical Software*, 28(4). <https://doi.org/10.18637/jss.v028.i04>

Grund, S., Robitzsch, A., & Luedtke, O. (2015). *mitml: Tools for
multiple imputation in multilevel modeling*. R package.
<https://doi.org/10.32614/CRAN.package.mitml>

Haughton, D., Legrand, P., & Woolford, S. (2009). Review of three latent
class cluster analysis packages: Latent Gold, poLCA, and MCLUST. *The
American Statistician*, 63(1), 81–91.
<https://doi.org/10.1198/tast.2009.0016>

Helske, S., & Helske, J. (2019). Mixture Hidden Markov Models for
Sequence Data: The seqHMM Package in R. *Journal of Statistical
Software*, 88(3). <https://doi.org/10.18637/jss.v088.i03>

Hennig, C. (2003). *fpc: Flexible Procedures for Clustering*. R package.
<https://doi.org/10.32614/CRAN.package.fpc>

Henningsen, A. (2010). *censReg: Censored Regression (Tobit) Models*. R
package. <https://doi.org/10.32614/CRAN.package.censReg>

Jackson, C. (2016). flexsurv: A Platform for Parametric Survival
Modeling in R. *Journal of Statistical Software*, 70(8).
<https://doi.org/10.18637/jss.v070.i08>

Jackson, C. H. (2011). Multi-State Models for Panel Data: The msm
Package for R. *Journal of Statistical Software*, 38(8).
<https://doi.org/10.18637/jss.v038.i08>

Kim, Y., Jeon, S., Chang, C., & Chung, H. (2022). glca: An R Package for
Multiple-Group Latent Class Analysis. *Applied Psychological
Measurement*, 46(5), 439–441.
<https://doi.org/10.1177/01466216221084197>

Kleiber, C., & Zeileis, A. (2008). *Applied Econometrics with R*.
Springer New York. <https://doi.org/10.1007/978-0-387-77318-6>

Lebret, R., Iovleff, S., Langrognet, F., Biernacki, C., Celeux, G., &
Govaert, G. (2015). Rmixmod: The R Package of the Model-Based
Unsupervised, Supervised, and Semi-Supervised Classification Mixmod
Library. *Journal of Statistical Software*, 67(6).
<https://doi.org/10.18637/jss.v067.i06>

Linzer, D. A., & Lewis, J. B. (2011). poLCA: An R Package for Polytomous
Variable Latent Class Analysis. *Journal of Statistical Software*,
42(10). <https://doi.org/10.18637/jss.v042.i10>

Lumley, T. (2004a). Analysis of Complex Survey Samples. *Journal of
Statistical Software*, 9(8). <https://doi.org/10.18637/jss.v009.i08>

Lumley, T. (2004b). *mitools: Tools for Multiple Imputation of Missing
Data*. R package. <https://doi.org/10.32614/CRAN.package.mitools>

Maechler, M., Dutang, C., & Goulet, V. (2010). *expm: Matrix
Exponential, Log, ‘etc’*. R package.
<https://doi.org/10.32614/CRAN.package.expm>

Masyn, K. E. (2013). Latent Class Analysis and Finite Mixture Modeling.
In T. D. Little (Ed.), *The Oxford handbook of quantitative methods*.
Oxford University Press.
<https://doi.org/10.1093/oxfordhb/9780199934898.013.0025>

McCutcheon, A. (1987). *Latent Class Analysis*. SAGE Publications.
<https://doi.org/10.4135/9781412984713>

McLachlan, G. J., & Peel, D. (2000). *Finite mixture models*. Wiley.
<https://doi.org/10.1002/0471721182>

McNicholas, P. D., ElSherbiny, A., McDaid, A. F., & Murphy, T. B.
(2011). *pgmm: Parsimonious Gaussian Mixture Models*. R package.
<https://doi.org/10.32614/CRAN.package.pgmm>

Morris, T. P., White, I. R., & Crowther, M. J. (2019). Using simulation
studies to evaluate statistical methods. *Statistics in Medicine*,
38(11), 2074–2102. <https://doi.org/10.1002/sim.8086>

Murphy, K., & Murphy, T. B. (2020). Gaussian parsimonious clustering
models with covariates and a noise component. *Advances in Data Analysis
and Classification*, 14(2), 293–325.
<https://doi.org/10.1007/s11634-019-00373-8>

Muthén, B., & Asparouhov, T. (2022). Latent transition analysis with
random intercepts (RI-LTA). *Psychological Methods*, 27(1), 1–16.
<https://doi.org/10.1037/met0000370>

Muthén, L. K., & Muthén, B. O. (1998–2017). *Mplus user’s guide* (8th
ed.). Los Angeles, CA: Muthén & Muthén.

Neale, M. C., Hunter, M. D., Pritikin, J. N., Zahery, M., Brick, T. R.,
Kirkpatrick, R. M., Estabrook, R., Bates, T. C., Maes, H. H., & Boker,
S. M. (2016). OpenMx 2.0: Extended Structural Equation and Statistical
Modeling. *Psychometrika*, 81(2), 535–549.
<https://doi.org/10.1007/s11336-014-9435-8>

Nielsen, J. D. (2011). *crimCV: Group-based modelling of longitudinal
data*. R package. <https://doi.org/10.32614/CRAN.package.crimCV>

Oberkampf, W. L., & Roy, C. J. (2010). *Verification and validation in
scientific computing*. Cambridge University Press.
<https://doi.org/10.1017/CBO9780511760396>

Pastore, M. (2018). Overlapping: a R package for Estimating Overlapping
in Empirical Distributions. *Journal of Open Source Software*, 3(32),
1023. <https://doi.org/10.21105/joss.01023>

Pennoni, F., Pandolfi, S., & Bartolucci, F. (2024). LMest: An R Package
for Estimating Generalized Latent Markov Models. *The R Journal*, 16(4),
74–101. <https://doi.org/10.32614/RJ-2024-036>

Pinheiro, J. C., & Bates, D. M. (2000). *Mixed-Effects Models in S and
S-PLUS*. Springer-Verlag. <https://doi.org/10.1007/b98882>

Prates, M. O., Cabral, C. R. B., & Lachos, V. H. (2013). mixsmsn:
Fitting Finite Mixture of Scale Mixture of Skew-Normal Distributions.
*Journal of Statistical Software*, 54(12).
<https://doi.org/10.18637/jss.v054.i12>

Proust-Lima, C., Philipps, V., & Liquet, B. (2017). Estimation of
Extended Mixed Models Using Latent Classes and Latent Processes: The R
Package lcmm. *Journal of Statistical Software*, 78(2).
<https://doi.org/10.18637/jss.v078.i02>

R Core Team. (2025). *R: A language and environment for statistical
computing*. R Foundation for Statistical Computing.
<https://www.R-project.org/>

Revelle, W. (2007). *psych: Procedures for Psychological, Psychometric,
and Personality Research*. R package.
<https://doi.org/10.32614/CRAN.package.psych>

Rizopoulos, D. (2018). *GLMMadaptive: Generalized Linear Mixed Models
using Adaptive Gaussian Quadrature*. R package.
<https://doi.org/10.32614/CRAN.package.GLMMadaptive>

Rosseel, Y. (2012). lavaan: An R Package for Structural Equation
Modeling. *Journal of Statistical Software*, 48(2).
<https://doi.org/10.18637/jss.v048.i02>

Rubin, D. B. (1987). *Multiple Imputation for Nonresponse in Surveys*.
Wiley. <https://doi.org/10.1002/9780470316696>

Saqr, M., & López-Pernas, S. (2026a). CarmNote: A portable,
reproducible, single-file computational software purely in JavaScript.
In *Proceedings of the 26th International Symposium on Computers in
Education (SIIE 2026)*.

Saqr, M., & López-Pernas, S. (2026b). *simulab: Simulates a wide variety
of data shapes, sizes and distributions*. R package.
<https://pak.dynasite.org/simulab/>

Saqr, M., López-Pernas, S., & Misiejuk, K. (2026). Dynalytics: The birth
of a framework for rigorous analytics of dynamical systems. In M. Saqr,
K. Misiejuk, & S. López-Pernas (Eds.), *Innovations in analytics of
learning dynamics* (pp. 3–17). Communications in Computer and
Information Science. Springer.
<https://doi.org/10.1007/978-3-032-34157-0_1>

Saqr, M., López-Pernas, S., Tetzlaff, L., & Vogelsmeier, L. V. D. E.
(2026). latents: An R package for multilevel latent profile, latent
class, and latent transition analysis. *Applied Psychological
Measurement*. Advance online publication.
<https://doi.org/10.1177/01466216261519788>

Scrucca, L., Fraley, C., Murphy, T. B., & Raftery, A. E. (2023).
*Model-Based Clustering, Classification, and Density Estimation Using
mclust in R*. Chapman and Hall/CRC.
<https://doi.org/10.1201/9781003277965>

Segura, S., Fraser, G., Sánchez, A. B., & Ruiz-Cortés, A. (2016). A
survey on metamorphic testing. *IEEE Transactions on Software
Engineering*, 42(9), 805–824. <https://doi.org/10.1109/TSE.2016.2532875>

Therneau, T. M., & Grambsch, P. M. (2000). *Modeling Survival Data:
Extending the Cox Model*. Springer New York.
<https://doi.org/10.1007/978-1-4757-3294-8>

Tikka, S., López-Pernas, S., & Saqr, M. (2025). tna: An R Package for
Transition Network Analysis. *Applied Psychological Measurement*, 49(6),
326–328. <https://doi.org/10.1177/01466216251348840>

van Buuren, S., & Groothuis-Oudshoorn, K. (2011). mice: Multivariate
Imputation by Chained Equations in R. *Journal of Statistical Software*,
45(3). <https://doi.org/10.18637/jss.v045.i03>

Van Lissa, C. J. (2020). *tidySEM: Tidy Structural Equation Modeling*. R
package. <https://doi.org/10.32614/CRAN.package.tidySEM>

Venables, W. N., & Ripley, B. D. (2002). *Modern Applied Statistics with
S*. Springer New York. <https://doi.org/10.1007/978-0-387-21706-2>

Vermunt, J. K., & Magidson, J. (2016). *Technical guide for Latent GOLD
5.1: Basic, advanced, and syntax*. Belmont, MA: Statistical Innovations
Inc.

Vermunt, J. K. (2010). Latent class modeling with covariates: Two
improved three-step approaches. *Political Analysis*, 18(4), 450–469.
<https://doi.org/10.1093/pan/mpq025>

Visser, I., & Speekenbrink, M. (2010). depmixS4: An R Package for Hidden
Markov Models. *Journal of Statistical Software*, 36(7).
<https://doi.org/10.18637/jss.v036.i07>

White, A., & Murphy, T. B. (2014). BayesLCA: An R Package for Bayesian
Latent Class Analysis. *Journal of Statistical Software*, 61(13).
<https://doi.org/10.18637/jss.v061.i13>

Yee, T. W. (2010). The VGAM Package for Categorical Data Analysis.
*Journal of Statistical Software*, 32(10).
<https://doi.org/10.18637/jss.v032.i10>

Zeileis, A., Kleiber, C., & Jackman, S. (2008). Regression Models for
Count Data in R. *Journal of Statistical Software*, 27(8).
<https://doi.org/10.18637/jss.v027.i08>

Zeileis, A., Köll, S., & Graham, N. (2020). Various Versatile Variances:
An Object-Oriented Implementation of Clustered Covariances in R.
*Journal of Statistical Software*, 95(1).
<https://doi.org/10.18637/jss.v095.i01>

Zhou, H., & Lange, K. L. (2010). On the Bumpy Road to the Dominant Mode.
*Scandinavian Journal of Statistics*, 37(4), 612–631.
<https://doi.org/10.1111/j.1467-9469.2009.00681.x>

## How to cite this article

Saqr, M., & López-Pernas, S. (2026). *Verification and validation of
finite mixture models within the latents R package*. latents.
<https://doi.org/10.5281/zenodo.24726159>
