<!-- README.md is generated from README.Rmd. Please edit that file and rebuild
     from the repository root with:
     Rscript -e 'pkgload::load_all(".", quiet = TRUE); knitr::knit("README.Rmd", "README.md")' -->



# latents <img src="man/figures/logo.png" align="right" height="139" alt="latents logo" />

<!-- badges: start -->
[![CRAN status](https://www.r-pkg.org/badges/version/latents)](https://CRAN.R-project.org/package=latents)
<!-- badges: end -->

## How to cite

If you use `latents` in your work, please cite the paper:

> Saqr, M., López-Pernas, S., Tetzlaff, L., & Vogelsmeier, L. V. D. E. (2026). latents: An R package for multilevel latent profile, latent class, and latent transition analysis. *Applied Psychological Measurement*. Advance online publication. <https://doi.org/10.1177/01466216261519788>

## Vignettes and guides

**Vignettes**

- [Multilevel latent profile analysis](https://pak.dynasite.org/latents/articles/lpa.html)
- [Two-level latent class analysis](https://pak.dynasite.org/latents/articles/lca.html)
- [Latent transition analysis](https://pak.dynasite.org/latents/articles/lta.html)
- [Class enumeration](https://pak.dynasite.org/latents/articles/enumeration.html)

**Guides**

- [Latent profile analysis: a complete workflow](https://pak.dynasite.org/latents/articles/workflow-lpa.html)
- [Latent class analysis: a complete workflow](https://pak.dynasite.org/latents/articles/workflow-lca.html)
- [Evaluating a multilevel latent profile model](https://pak.dynasite.org/latents/articles/evaluation.html)
- [Covariates, outcomes and staged estimation](https://pak.dynasite.org/latents/articles/covariates.html)
- [Mixture regression](https://pak.dynasite.org/latents/articles/mixture-regression.html)
- [Latent class growth analysis: classes of trajectories](https://pak.dynasite.org/latents/articles/trajectory-classes.html)
- [Growth mixture models: classes of trajectories](https://pak.dynasite.org/latents/articles/growth-mixture.html)
- [Group-class and cross-level models: classes of groups from raw ratings](https://pak.dynasite.org/latents/articles/additive.html)

**Case studies**

- [Multilevel latent profile analysis of course engagement](https://pak.dynasite.org/latents/articles/case-engagement-profiles.html)
- [Evaluating multilevel latent profile models](https://pak.dynasite.org/latents/articles/case-engagement-evaluation.html)
- [Covariates and staged estimation in multilevel LPA](https://pak.dynasite.org/latents/articles/case-engagement-covariates.html)
- [Latent transition analysis of course engagement](https://pak.dynasite.org/latents/articles/case-engagement-transitions.html)

**Verification**

- [Verification and validation against Latent GOLD, Mplus, R packages and simulated data](https://pak.dynasite.org/latents/articles/verification.html)

## Overview

The `latents` R package provides functions for fitting multilevel latent profile analysis, latent class, and latent transition models for continuous, categorical, and mixed-type variables. Models are estimated by expectation-maximization, handle missing data, and provide standard and robust standard errors. Model selection is supported by information criteria, entropy, classification diagnostics, and a parametric bootstrap likelihood ratio test. Covariates can be related to latent class membership using three-step methods with correction for classification error. Latent transition models estimate transitions between latent profiles across ordered occasions and are compatible with the 'tna' package for network and sequence analysis. The multilevel mixture formulation follows Vermunt (2003) [doi:10.1111/j.0081-1750.2003.t01-1-00131.x](https://doi.org/10.1111/j.0081-1750.2003.t01-1-00131.x).

## Multilevel latent profile analysis (MLPA)

Multilevel latent profile analysis (MLPA) is a model-based method for identifying unobserved subgroups in continuous multivariate data when observations are nested within higher-level units. It is applicable to designs such as repeated measurements within individuals, students within schools, and patients within clinics. In these settings, observations from the same unit may be dependent, and the distribution of latent profiles may vary systematically between units.

Ordinary latent profile analysis represents heterogeneity among observations through a finite mixture of distributions. Each component, or latent profile, is characterized by a set of indicator means and variances. The two-level formulation implemented in `multilpa()` extends this representation by introducing latent classes at the group level. Observation-level profiles describe patterns in the indicators; group-level classes describe differences in the probabilities of those profiles. This allows the analysis to distinguish variation among observations from variation in profile composition across groups.

For example, in repeated measurements of student engagement, an observation-level profile may represent a pattern of relatively high activity across several indicators. A student-level class may then represent students whose observations frequently belong to that profile. Membership in this student class does not require every observation from a student to have the same engagement profile. The distinction is useful whenever within-person variation is itself part of the research question.

The `latents` package provides estimation, result extraction, visualization, and diagnostic procedures for this two-level mixture. Its extensions include categorical and mixed indicators, membership covariates, missing-indicator likelihoods, staged estimation, and latent transition analysis. This tutorial develops the continuous two-level model first, then examines these extensions in relation to their analytical purposes.

## Model formulation and scope

### Observation-level profiles and group-level classes

Let $\mathbf{y}_{ij}$ denote the vector of $D$ continuous indicators for observation $i$ in group $j$. Let $C_{ij}$ denote its latent profile, with $K$ possible values, and let $G_j$ denote the latent class of the group, with $H$ possible values. In the Gaussian measurement model,

$$
\mathbf{Y}_{ij} \mid C_{ij}=k \sim
\mathcal{N}_D(\boldsymbol{\mu}_k,\boldsymbol{\Sigma}_k).
$$

The mean vector $\boldsymbol{\mu}_k$ describes the location of profile $k$ across indicators, and $\boldsymbol{\Sigma}_k$ describes variation within that profile. At the group level, the parameters

$$
\pi_{hk}=P(C_{ij}=k\mid G_j=h),
\qquad \eta_h=P(G_j=h)
$$

describe the conditional profile probabilities and group-class proportions, respectively. The profile probabilities sum to one within each group class, and the group-class proportions sum to one across classes.

Under the model's conditional independence assumptions, the contribution of group $j$ to the likelihood is

$$
L_j = \sum_{h=1}^{H}\eta_h
\prod_{i=1}^{n_j}
\left\lbrace \sum_{k=1}^{K}\pi_{hk}
\phi_D(\mathbf{y}_{ij};\boldsymbol{\mu}_k,\boldsymbol{\Sigma}_k)\right\rbrace.
$$

This expression makes the two levels explicit. The inner mixture combines the observation-level profiles. The outer mixture combines the group classes, each with its own distribution over those profiles. Observations in a group share the same latent group class; integrating over that class induces dependence among them.

### Measurement assumptions

The measurement parameters are shared across group classes. Thus, profile $k$ has the same indicator means and covariance matrix in every class. This measurement-invariance assumption gives the conditional profile probabilities a common interpretation: differences between group classes concern the prevalence of the same profiles.

By default, the covariance matrices are diagonal. For Gaussian indicators, this implies that indicators are independent conditional on profile membership, an assumption commonly called local independence. A full covariance specification permits residual associations within profiles. The choice affects both the interpretation of the profiles and the number of profiles that may be needed to describe the data.

The basic MLPA model also assumes independence of observations within a group conditional on its latent group class, after marginalizing over the observation profiles. It describes a group's composition without estimating a direct dependence on the preceding observation. A latent transition model introduces this temporal dependence explicitly.

### When the model is appropriate

MLPA is relevant when the research objective concerns both multivariate profiles at the lower level and systematic differences in profile composition at the higher level. The choice of levels follows the study design: an observation might be a measurement occasion, a student, or a clinical encounter, while its group might be a person, a school, or a clinic.

The model implemented here represents higher-level heterogeneity through discrete latent classes. It therefore entails a substantive assumption about how group differences can be represented. The presence of clustering alone does not establish that a particular number of latent group classes is warranted. That specification must be evaluated together with the measurement model and the observed data.

## Installation and data preparation

The released version can be installed from CRAN, and the development version from GitHub. These installation commands are provided for reference and are not evaluated when the tutorial is rendered.


``` r
install.packages("latents")

# development version
install.packages("remotes")
remotes::install_github("mohsaqr/latents")
```

### Example data and variables

The tutorial uses `course_engagement`, a simulated dataset containing 1,422 course enrolments from 106 students across 32 courses. Each row represents one student's enrolment in one course, with up to fifteen enrolments per student. Enrolments form Level 1 and students form Level 2.


``` r
library(latents)
vars <- c("browse", "lectures", "forum_read", "forum_post", "attendance")
```

``` r
head(course_engagement)
#>   student course sequence browse lectures forum_read forum_post attendance previous_grade
#> 1       1     23        1   0.73    -0.08       0.30       0.67       0.72           0.54
#> 2       1     19        2   0.68     0.53      -0.02      -0.55       0.70          -0.71
#> 3       1      4        3  -1.51    -0.51      -0.91      -0.80      -0.97           1.98
#> 4       1     18        4   0.64    -1.02      -1.62      -1.20      -1.26          -1.42
#> 5       1     16        5  -0.94    -0.37      -0.71      -0.28      -1.52          -0.67
#> 6       1     29        6  -0.36    -0.46      -0.77      -0.43      -1.34          -0.40
#>   engagement student_type
#> 1    engaged     wavering
#> 2    engaged     wavering
#> 3 disengaged     wavering
#> 4 disengaged     wavering
#> 5 disengaged     wavering
#> 6 disengaged     wavering
```

Five indicators describe browsing, lecture activity, forum reading, forum posting, and attendance. The indicators were simulated as continuous values, with parameters intended to represent activity on a log-count scale, and then standardized within course and rounded to two decimal places. The simulation does not generate raw event counts or apply a `log1p()` transformation. An indicator value of zero therefore corresponds to the course average; a value of one corresponds to one standard deviation above that average. The estimated profiles describe engagement relative to other enrolments in the same course.

The `student` variable identifies the groups used in the likelihood. The `sequence` variable records the ordering of enrolments within each student and will be used for the longitudinal extension. The variable `previous_grade` records achievement before the enrolment and will be introduced as an external variable in subsequent analyses.

The generating labels, `engagement` and `student_type`, are also available because the dataset is simulated. They are excluded from estimation and used only to examine recovery of the known structure. In empirical applications, the latent classifications generally have no directly observed equivalent.

### Data structure and initial inspection

Data should be arranged with one row per Level-1 observation, indicator variables in columns, and an identifier linking observations to their Level-2 units. Indicator selection determines the dimensions along which profiles can differ. The choice should follow the construct being studied, with inspection of distributions, transformations, missingness, and potentially redundant indicators before estimation.

The `descriptives()` function provides indicator summaries and intraclass correlations when a group identifier is supplied.


``` r
descriptives(course_engagement, vars = vars, id = "student")
#>     variable    n n_missing      mean    sd   min  max n_distinct n_groups    icc
#> 1     browse 1422         0 -2.81e-05 0.989 -3.14 2.49        398      106 0.1923
#> 2   lectures 1422         0 -4.22e-05 0.989 -2.91 3.22        399      106 0.0878
#> 3 forum_read 1422         0  7.03e-05 0.989 -2.73 2.81        400      106 0.2240
#> 4 forum_post 1422         0 -2.11e-05 0.989 -2.61 3.10        397      106 0.1503
#> 5 attendance 1422         0  7.74e-05 0.989 -2.45 2.41        401      106 0.2215
```

The ICC summarizes the proportion of variation in an indicator attributable to between-group differences. The nonzero ICCs in this example indicate variation between students in their indicator levels. This is useful descriptive evidence of clustering, although it does not identify the number or nature of latent student classes. Limited between-group variation in individual indicator means also does not exclude differences in more complex multivariate patterns.

Course enrolments additionally share course membership. The model below uses student as its grouping variable and does not estimate a crossed student-by-course structure. Standardization within course defines the indicator scale but does not in general account for every source of course-related dependence.

## Specifying and estimating a two-level model

The initial specification contains two observation-level profiles and two group-level classes. The purpose of this fit is to establish an interpretable reference model before comparing alternative specifications.


``` r
fit <- multilpa(
  data = course_engagement,
  vars = vars,
  id = "student",
  n_profiles = 2,
  n_group_classes = 2,
  variance_model = "varying",
  n_starts = 10,
  seed = 1
)
get_results(fit)
#>    profile  indicator   mean variance standard_deviation mean_standard_error
#> 1        1     browse  0.540    0.590              0.768              0.0271
#> 2        1   lectures  0.427    0.845              0.919              0.0325
#> 3        1 forum_read  0.620    0.481              0.694              0.0247
#> 4        1 forum_post  0.530    0.689              0.830              0.0295
#> 5        1 attendance  0.649    0.384              0.620              0.0223
#> 6        2     browse -0.766    0.528              0.727              0.0312
#> 7        2   lectures -0.606    0.538              0.734              0.0309
#> 8        2 forum_read -0.879    0.363              0.603              0.0262
#> 9        2 forum_post -0.753    0.421              0.649              0.0277
#> 10       2 attendance -0.921    0.374              0.611              0.0264
#>    variance_standard_error
#> 1                   0.0295
#> 2                   0.0421
#> 3                   0.0244
#> 4                   0.0348
#> 5                   0.0196
#> 6                   0.0322
#> 7                   0.0321
#> 8                   0.0228
#> 9                   0.0261
#> 10                  0.0228
```

The arguments `n_profiles` and `n_group_classes` specify $K$ and $H$, respectively. Setting `n_group_classes = 1` reduces the model to a single-level profile analysis: there is then one common distribution over profiles, and no latent group-class heterogeneity.

With `variance_model = "varying"`, each profile has its own indicator variances. With `variance_model = "equal"`, the variance of a given indicator is constrained to be equal across profiles, while different indicators can retain different variances. In the default diagonal model, both specifications set within-profile covariances to zero.

Estimation uses the expectation-maximization algorithm. Its expectation step evaluates latent membership probabilities under the current parameters, and its maximization step updates parameters using those probabilities. Iteration continues until the convergence criterion is met or the iteration limit is reached.

Because mixture likelihoods can have local maxima, estimation is repeated from multiple starting values. Here, `n_starts = 10` specifies ten starts and `seed = 1` makes the starting procedure reproducible for the same input and row order. Convergence and replication across starts are inspected below; a converged fit alone does not establish that the best attainable likelihood has been found. With many starts, a profile can collapse on a single observation with its variances at the lower bound, a degenerate solution whose likelihood is set by `min_variance`; `boundary = "exclude"` sets such starts aside. A profile with fewer effective members than its own means and variances is reported by a `latents_thin_profiles` warning: its means and variances rest on few observations, so inspect its covariance diagnostics before interpreting it.

## Inspecting and interpreting the estimated structure

### Measurement profiles

`get_results(fit)` returns the measurement parameters, with one row for each profile and indicator. Means describe the location of a profile, while variances describe dispersion within it. The default plot displays the profile means across indicators.


``` r
plot_profiles(fit)
```

<div class="figure" style="text-align: center">
<img src="man/figures/README-profile-plot-1.png" alt="plot of chunk profile-plot" width="100%" />
<p class="caption">plot of chunk profile-plot</p>
</div>

In this solution, profile 1 has the higher engagement pattern and profile 2 the lower engagement pattern. Because the indicators were standardized within course, the separation concerns relative activity within courses. The interpretation should be based on the configuration of means across all indicators, together with within-profile dispersion, rather than on a single indicator or the numerical profile label.

Profile numbers are arbitrary identifiers. A different initialization or model specification can reverse their numbering without changing the substantive solution. Comparisons between fits therefore require matching the measurement patterns before comparing class-specific parameters.

### Conditional profile probabilities

The higher-level structure is inspected through the probabilities of the observation profiles within each group class.


``` r
get_results(fit, "profile_probabilities")
#>   group_class profile probability group_class_probability
#> 1           1       1       0.170                   0.325
#> 2           1       2       0.830                   0.325
#> 3           2       1       0.786                   0.675
#> 4           2       2       0.214                   0.675
plot_prevalence(fit)
```

<div class="figure" style="text-align: center">
<img src="man/figures/README-probabilities-1.png" alt="plot of chunk probabilities" width="100%" />
<p class="caption">plot of chunk probabilities</p>
</div>

The `probability` column contains the estimates of $\pi_{hk}$. Student class 1 assigns approximately 83% probability to the less engaged profile, whereas student class 2 assigns approximately 79% probability to the more engaged profile. These classes describe different engagement compositions among students while retaining a shared definition of engagement at the enrolment level.

The `group_class_probability` column contains the estimates of $\eta_h$, or the proportion of students in each class. These are group-level proportions. They should be distinguished from enrolment-level profile proportions, particularly when students contribute different numbers of observations.

### Posterior membership and classification

The fitted model yields posterior probabilities at both levels. Observation-level probabilities quantify membership in each profile using the fitted multilevel structure; group-level probabilities quantify membership in each student class using the observations belonging to that student. Observation-level probabilities incorporate uncertainty in the group's class.


``` r
head(get_results(fit, "posteriors", format = "wide"))
#>   row group profile posterior_profile_1 posterior_profile_2
#> 1   1     1       1            1.00e+00            0.000444
#> 2   2     1       1            9.85e-01            0.014854
#> 3   3     1       2            2.42e-06            0.999998
#> 4   4     1       2            3.86e-06            0.999996
#> 5   5     1       2            5.75e-06            0.999994
#> 6   6     1       2            2.28e-05            0.999977
head(get_results(fit, "assignments", data = course_engagement))
#>   student course sequence browse lectures forum_read forum_post attendance previous_grade
#> 1       1     23        1   0.73    -0.08       0.30       0.67       0.72           0.54
#> 2       1     19        2   0.68     0.53      -0.02      -0.55       0.70          -0.71
#> 3       1      4        3  -1.51    -0.51      -0.91      -0.80      -0.97           1.98
#> 4       1     18        4   0.64    -1.02      -1.62      -1.20      -1.26          -1.42
#> 5       1     16        5  -0.94    -0.37      -0.71      -0.28      -1.52          -0.67
#> 6       1     29        6  -0.36    -0.46      -0.77      -0.43      -1.34          -0.40
#>   engagement student_type profile group_class uncertainty posterior_profile_1
#> 1    engaged     wavering       1           1    4.44e-04            1.00e+00
#> 2    engaged     wavering       1           1    1.49e-02            9.85e-01
#> 3 disengaged     wavering       2           1    2.42e-06            2.42e-06
#> 4 disengaged     wavering       2           1    3.86e-06            3.86e-06
#> 5 disengaged     wavering       2           1    5.75e-06            5.75e-06
#> 6 disengaged     wavering       2           1    2.28e-05            2.28e-05
#>   posterior_profile_2
#> 1            0.000444
#> 2            0.014854
#> 3            0.999998
#> 4            0.999996
#> 5            0.999994
#> 6            0.999977
get_results(fit, "entropy")
#>         level n_classes n_units entropy_sum relative_entropy
#> 1 individuals         2    1422       60.94            0.938
#> 2      groups         2     106        4.43            0.940
```

The assignments table records the most probable profile and group class. Such modal assignments simplify presentation but discard part of the posterior information. An observation with profile probabilities 0.51 and 0.49 has substantially more classification uncertainty than one with probabilities 0.99 and 0.01, although both receive a single assigned profile.

Relative entropy summarizes separation at each level. Values approaching one indicate more concentrated posterior membership probabilities. In this example, relative entropy is approximately 0.94 at both levels. Entropy characterizes classification precision under the fitted model; it does not establish the adequacy of the measurement assumptions or select the correct class count.


``` r
get_results(fit, "counts")
#>         level class effective_count effective_proportion
#> 1 individuals     1           834.1                0.587
#> 2 individuals     2           587.9                0.413
#> 3      groups     1            34.5                0.325
#> 4      groups     2            71.5                0.675
```

Effective class counts are obtained by summing posterior membership probabilities. They need not be integers and differ conceptually from counts based on modal assignments. Small effective classes may provide limited information for estimating means, variances, and membership parameters, and should be evaluated for stability and substantive plausibility.

### Recovery of the generating structure

For simulated data, classification can additionally be compared with the known generating labels.


``` r
get_results(fit, "assignments", data = course_engagement,
            truth = c("engagement", "student_type"))
#>    assignment class        truth      value   n proportion
#> 1     profile     1   engagement disengaged  16     0.0274
#> 2     profile     2   engagement disengaged 569     0.9726
#> 3     profile     1   engagement    engaged 820     0.9797
#> 4     profile     2   engagement    engaged  17     0.0203
#> 5 group_class     1 student_type  committed   1     0.0161
#> 6 group_class     2 student_type  committed  61     0.9839
#> 7 group_class     1 student_type   wavering  34     0.7727
#> 8 group_class     2 student_type   wavering  10     0.2273
```

The enrolment-level comparison uses `engagement`, and the student-level comparison uses `student_type`, counting each student once. Agreement is interpreted after allowing for arbitrary label permutations. This analysis describes recovery under the specific simulation conditions; in empirical data, validation instead relies on the fitted structure, diagnostics, substantive evidence, and, where available, replication.

## Evaluating the model

### Convergence and stability across initializations

The starts table records the optimization results for the fitted model.


``` r
get_results(fit, "starts")
#>    start log_likelihood converged iterations error boundary
#> 1      1          -8440      TRUE          9  <NA>    FALSE
#> 2      2          -8440      TRUE         12  <NA>    FALSE
#> 3      3          -8440      TRUE          9  <NA>    FALSE
#> 4      4          -8440      TRUE          9  <NA>    FALSE
#> 5      5          -8440      TRUE          9  <NA>    FALSE
#> 6      6          -8440      TRUE          9  <NA>    FALSE
#> 7      7          -8440      TRUE          9  <NA>    FALSE
#> 8      8          -8440      TRUE         12  <NA>    FALSE
#> 9      9          -8440      TRUE          9  <NA>    FALSE
#> 10    10          -8440      TRUE          9  <NA>    FALSE
```

The relevant evidence includes whether the selected solution converged, how often the best log likelihood was attained, and whether competing solutions have materially different likelihoods or classifications. Repeated attainment of the best value supports numerical stability. A solution attained only once may require additional starts or a closer examination of the fitted parameters.

The `sensitivity()` function extends this inspection by refitting under different seeds and comparing the resulting solutions.


``` r
sensitivity(fit, seeds = 1:3)
#>   seed log_likelihood converged iterations optimum best agreement
#> 1    1          -8440      TRUE          9       1 TRUE         1
#> 2    2          -8440      TRUE          9       1 TRUE         1
#> 3    3          -8440      TRUE          9       1 TRUE         1
```

Replication across seeds strengthens confidence in the numerical solution without proving a global maximum. The number of starts should be increased when the candidate model is difficult to estimate or the best likelihood is poorly replicated.

### Local dependence and covariance specification

Under a diagonal measurement model, the latent profiles account for all modeled associations between indicators. Residual associations assess the dependence that remains after fitting the profiles.


``` r
get_results(fit, "residuals", by = "overall")
#>    profile indicator_1 indicator_2     kind observed expected residual effective_n statistic
#> 1  overall  forum_read  attendance gaussian  0.21588        0  0.21588        1422    8.2620
#> 2  overall    lectures  attendance gaussian  0.19234        0  0.19234        1422    7.3369
#> 3  overall      browse  attendance gaussian  0.18077        0  0.18077        1422    6.8850
#> 4  overall  forum_post  attendance gaussian  0.17239        0  0.17239        1422    6.5594
#> 5  overall      browse  forum_read gaussian  0.06265        0  0.06265        1422    2.3632
#> 6  overall      browse  forum_post gaussian -0.02511        0 -0.02511        1422   -0.9461
#> 7  overall      browse    lectures gaussian -0.02126        0 -0.02126        1422   -0.8009
#> 8  overall  forum_read  forum_post gaussian  0.01986        0  0.01986        1422    0.7483
#> 9  overall    lectures  forum_post gaussian  0.01710        0  0.01710        1422    0.6440
#> 10 overall    lectures  forum_read gaussian  0.00193        0  0.00193        1422    0.0725
#>    df  p_value p_adjusted
#> 1  NA 1.43e-16   1.43e-15
#> 2  NA 2.19e-13   1.09e-12
#> 3  NA 5.78e-12   1.93e-11
#> 4  NA 5.40e-11   1.35e-10
#> 5  NA 1.81e-02   3.62e-02
#> 6  NA 3.44e-01   5.68e-01
#> 7  NA 4.23e-01   5.68e-01
#> 8  NA 4.54e-01   5.68e-01
#> 9  NA 5.20e-01   5.77e-01
#> 10 NA 9.42e-01   9.42e-01
```

In this simulation, attendance was constructed from activity measures, making residual association substantively plausible. Residuals should be interpreted by their magnitude and pattern as well as their inferential summaries. Persistent association involving particular indicators can motivate reconsideration of the measurement specification.

A full covariance model estimates within-profile associations explicitly while retaining the same number of profiles and group classes.


``` r
dependent <- multilpa(
  course_engagement, vars, "student",
  n_profiles = 2, n_group_classes = 2,
  variance_model = "varying", covariance_model = "full",
  n_starts = 10, seed = 1
)
compare_models(diagonal = fit, full = dependent)
#> Model comparison
#>
#> Model     Profiles  Group classes   k    LogLik       BIC    ΔBIC  Weight       ICL  Entropy  Min AvePP  < 0.8  Group entropy  Group min AvePP
#> --------  --------  -------------  --  --------  --------  ------  ------  --------  -------  ---------  -----  -------------  ---------------
#> diagonal         2              2  23  -8439.82  16986.89  160.14   0.000  17175.69     0.94       0.98      0           0.94             0.97
#> full             2              2  43  -8313.11  16826.75    0.00   1.000  17128.35     0.91       0.97      0           0.94             0.97
get_results(dependent, "residuals", by = "overall")
#>    profile indicator_1 indicator_2     kind observed expected residual effective_n statistic
#> 1  overall  forum_post  attendance gaussian  0.18790  0.18790 1.06e-08        1422  4.13e-07
#> 2  overall  forum_read  forum_post gaussian  0.02435  0.02435 9.66e-09        1422  3.64e-07
#> 3  overall      browse  forum_post gaussian -0.01867 -0.01867 7.66e-09        1422  2.88e-07
#> 4  overall  forum_read  attendance gaussian  0.24179  0.24179 6.82e-09        1422  2.73e-07
#> 5  overall      browse  attendance gaussian  0.20383  0.20383 5.24e-09        1422  2.06e-07
#> 6  overall    lectures  forum_post gaussian  0.02007  0.02007 4.81e-09        1422  1.81e-07
#> 7  overall      browse  forum_read gaussian  0.07442  0.07442 4.11e-09        1422  1.56e-07
#> 8  overall    lectures  attendance gaussian  0.20502  0.20502 3.02e-09        1422  1.19e-07
#> 9  overall    lectures  forum_read gaussian  0.00885  0.00885 2.62e-09        1422  9.88e-08
#> 10 overall      browse    lectures gaussian -0.01381 -0.01381 2.09e-09        1422  7.86e-08
#>    df p_value p_adjusted
#> 1  NA       1          1
#> 2  NA       1          1
#> 3  NA       1          1
#> 4  NA       1          1
#> 5  NA       1          1
#> 6  NA       1          1
#> 7  NA       1          1
#> 8  NA       1          1
#> 9  NA       1          1
#> 10 NA       1          1
```

`compare_models()` places the two fits side by side: the information criteria compare improvement in likelihood with the additional parameters required by the full covariance model. The residual table indicates how much of the observed association the revised specification accounts for. Near-zero residuals are expected when those associations are directly fitted and do not independently establish overall model adequacy.

Covariance specification and class enumeration are related. Additional diagonal profiles can approximate associations that a more flexible covariance structure represents within profiles. Consequently, the number of profiles should be interpreted in the context of the measurement assumptions under which it was selected.

### Selecting the numbers of profiles and group classes

Class enumeration evaluates candidate values of both $K$ and $H$. The following analysis fits two to four observation profiles and one to three group classes under the diagonal specification.


``` r
candidates <- enumerate_classes(
  course_engagement, vars, "student",
  n_profiles = 2:4, n_group_classes = 1:3, model = "VVI",
  n_starts = 10, seed = 1
)
candidates
#> Class enumeration: 9 candidate models (LPA)
#>          candidate n_profiles n_group_classes model log_likelihood n_parameters   aic
#>  profiles2_groups1          2               1   VVI          -8615           21 17272
#>  profiles3_groups1          3               1   VVI          -8537           32 17137
#>  profiles4_groups1          4               1   VVI          -8501           43 17088
#>  profiles2_groups2          2               2   VVI          -8440           23 16926
#>  profiles3_groups2          3               2   VVI          -8365           35 16799
#>  profiles4_groups2          4               2   VVI          -8326           47 16746
#>  profiles2_groups3          2               3   VVI          -8421           25 16892
#>  profiles3_groups3          3               3   VVI          -8348           38 16773
#>  profiles4_groups3          4               3   VVI          -8307           51 16716
#>  bic_groups bic_individual icl_individual profile_entropy group_entropy avepp_min avepp_max
#>       17328          17383          17537           0.922            NA     0.974     0.982
#>       17222          17306          18017           0.772            NA     0.832     0.964
#>       17203          17314          18359           0.735            NA     0.803     0.849
#>       16987          17047          17176           0.938         0.940     0.982     0.985
#>       16892          16983          17646           0.790         0.943     0.849     0.979
#>       16872          16994          18027           0.739         0.937     0.791     0.859
#>       16959          17024          17180           0.940         0.816     0.982     0.986
#>       16874          16973          17663           0.792         0.797     0.843     0.978
#>       16852          16985          18045           0.739         0.823     0.801     0.853
#>  avepp_mean avepp_below group_avepp_min group_avepp_max group_avepp_mean group_avepp_below
#>       0.978           0              NA              NA               NA                NA
#>       0.886           0              NA              NA               NA                NA
#>       0.835           0              NA              NA               NA                NA
#>       0.983           0           0.969           0.992            0.980                 0
#>       0.893           0           0.977           0.992            0.985                 0
#>       0.835           1           0.975           0.990            0.983                 0
#>       0.984           0           0.900           0.962            0.923                 0
#>       0.892           0           0.864           0.977            0.913                 0
#>       0.836           0           0.861           0.981            0.922                 0
#>  converged boundary n_best_replicated
#>       TRUE    FALSE                10
#>       TRUE    FALSE                10
#>       TRUE    FALSE                 8
#>       TRUE    FALSE                10
#>       TRUE    FALSE                10
#>       TRUE    FALSE                10
#>       TRUE    FALSE                10
#>       TRUE    FALSE                10
#>       TRUE    FALSE                10
#> Every column, unrounded: as.data.frame(x).
#> No candidate is selected automatically. Compare one convention consistently.
get_results(candidates, "best")
#>    criterion  convention         candidate n_profiles n_group_classes model value
#> 1        aic        <NA> profiles4_groups3          4               3   VVI 16716
#> 2        kic        <NA> profiles4_groups3          4               3   VVI 16770
#> 3        bic      groups profiles4_groups3          4               3   VVI 16852
#> 4        bic individuals profiles3_groups3          3               3   VVI 16973
#> 5      sabic      groups profiles4_groups3          4               3   VVI 16691
#> 6      sabic individuals profiles4_groups3          4               3   VVI 16823
#> 7       caic      groups profiles4_groups3          4               3   VVI 16903
#> 8       caic individuals profiles3_groups3          3               3   VVI 17011
#> 9        awe      groups profiles2_groups2          2               2   VVI 17292
#> 10       awe individuals profiles2_groups2          2               2   VVI 17412
#> 11       icl      groups profiles2_groups3          2               3   VVI 17115
#> 12       icl individuals profiles2_groups2          2               2   VVI 17176
#> 13       clc      groups profiles2_groups3          2               3   VVI 16998
#> 14       clc individuals profiles2_groups3          2               3   VVI 16998
plot_enumeration(candidates)
```

<div class="figure" style="text-align: center">
<img src="man/figures/README-enumeration-1.png" alt="plot of chunk enumeration" width="100%" />
<p class="caption">plot of chunk enumeration</p>
</div>

Information criteria balance the fitted likelihood against model complexity; smaller values are preferred within a given criterion. For example, BIC takes the form $-2\ell + p\log(n)$, where $\ell$ is the maximized log likelihood and $p$ is the number of estimated parameters. In a multilevel mixture, the choice of sample size in the penalty requires attention. The package reports criteria under both group-count and observation-count conventions. For the single-level LPA specification, the individual-count BIC is the relevant version.

Candidate models should be assessed jointly for information criteria, convergence, replication of the likelihood, effective class sizes, residual dependence, and substantive interpretability. A criterion that continues to improve at the boundary of the grid indicates that the examined grid has not located an interior optimum for that criterion. It does not by itself justify adopting the largest fitted model.

An individual candidate can be retrieved for the same inspection applied to the initial fit.


``` r
candidate <- get_candidate(candidates, n_profiles = 2, n_group_classes = 2)
get_results(candidate)
#>    profile  indicator   mean variance standard_deviation mean_standard_error
#> 1        1     browse  0.540    0.590              0.768              0.0271
#> 2        1   lectures  0.427    0.845              0.919              0.0325
#> 3        1 forum_read  0.620    0.481              0.694              0.0247
#> 4        1 forum_post  0.530    0.689              0.830              0.0295
#> 5        1 attendance  0.649    0.384              0.620              0.0223
#> 6        2     browse -0.766    0.528              0.727              0.0312
#> 7        2   lectures -0.606    0.538              0.734              0.0309
#> 8        2 forum_read -0.879    0.363              0.603              0.0262
#> 9        2 forum_post -0.753    0.421              0.649              0.0277
#> 10       2 attendance -0.921    0.374              0.611              0.0264
#>    variance_standard_error
#> 1                   0.0295
#> 2                   0.0421
#> 3                   0.0244
#> 4                   0.0348
#> 5                   0.0196
#> 6                   0.0322
#> 7                   0.0321
#> 8                   0.0228
#> 9                   0.0261
#> 10                  0.0228
```

For supported nested models differing by one class at one level, `bootstrap_lrt()` provides a parametric bootstrap likelihood-ratio comparison. It simulates data from the smaller model and estimates both models for each replicate, constructing an empirical reference distribution for the likelihood-ratio statistic. The following optional example is not evaluated during rendering because it requires hundreds of additional fits.


``` r
smaller <- multilpa(course_engagement, vars, "student",
                    n_profiles = 2, n_group_classes = 2, seed = 1)
larger <- multilpa(course_engagement, vars, "student",
                   n_profiles = 3, n_group_classes = 2, seed = 1)
bootstrap_lrt(smaller, larger, iter = 199, seed = 42)
```

Both models must be fitted by maximum likelihood to the same data. FIML fits are supported by preserving the missingness pattern; this bootstrap assumes missingness independent of indicators and latent classes conditional on fixed covariates, and is not generally calibrated under indicator-dependent MAR. The package reports invalid replicates and withholds the p-value when fewer than half the requested replicates pass validation; otherwise the p-value uses the valid replicates. For membership-covariate replicates, likelihood convergence is sufficient even when separated logits continue to drift; this is recorded in `logits_settled`.

## Parameter uncertainty

Parameter uncertainty is assessed after specifying the model. `parameter_inference()` provides standard errors and Wald intervals using the observed information matrix by default.


``` r
inference <- parameter_inference(fit)
head(inference)
#>         level   outcome       term parameter estimate standard_error statistic   p_value
#> 1 measurement profile_1     browse      mean    0.540         0.0271      19.9  3.37e-88
#> 2 measurement profile_1   lectures      mean    0.427         0.0325      13.2  1.56e-39
#> 3 measurement profile_1 forum_read      mean    0.620         0.0247      25.1 1.25e-138
#> 4 measurement profile_1 forum_post      mean    0.530         0.0295      18.0  3.71e-72
#> 5 measurement profile_1 attendance      mean    0.649         0.0223      29.2 8.03e-187
#> 6 measurement profile_2     browse      mean   -0.766         0.0312     -24.5 7.17e-133
#>   p_adjusted conf_low conf_high
#> 1   3.37e-88    0.486     0.593
#> 2   1.56e-39    0.364     0.491
#> 3  1.25e-138    0.571     0.668
#> 4   3.71e-72    0.473     0.588
#> 5  8.03e-187    0.605     0.693
#> 6  7.17e-133   -0.827    -0.704
```

`confint(fit)` provides confidence intervals, while `parameter_inference(fit, vcov_type = "robust")` requests a sandwich covariance estimator clustered by the observed groups. These procedures quantify uncertainty conditional on the fitted class count and measurement specification. They do not incorporate uncertainty from choosing among candidate models.

Inference requires an adequately identified solution. A variance estimate at its lower bound or a non-positive-definite information matrix can prevent the package from reporting intervals. Such results should prompt examination of class sizes, parameter constraints, and solution stability. The latent transition models described below report standard errors for their initial and transition probabilities as well as for the measurement model.

## Covariates and external variables

External variables can be incorporated during estimation or related to an established classification afterward. The distinction concerns whether those variables contribute to estimation of the profile definitions.

### Joint estimation of membership regressions

Membership covariates enter through multinomial logistic regressions. In this example, `previous_grade` varies across enrolments and is specified as a predictor of observation-profile membership.


``` r
with_predictors <- multilpa(
  course_engagement, vars, "student",
  n_profiles = 2, n_group_classes = 2,
  profile_covariates = "previous_grade",
  n_starts = 10, seed = 1
)
get_results(with_predictors, "coefficients")
#>     level       outcome           term parameter estimate
#> 1 profile     profile_1  group_class_1     logit   -1.538
#> 2 profile     profile_1  group_class_2     logit    1.268
#> 3 profile     profile_1 previous_grade     logit    0.422
#> 4   group group_class_1    (Intercept)     logit   -0.762
```

A membership coefficient represents the change in log odds of a profile relative to the reference profile for a one-unit increase in the covariate. Its exponentiation gives the corresponding odds ratio. Interpretation requires identifying the reference category and the measurement pattern associated with each profile. Since previous grade is standardized, a one-unit difference represents one standard deviation on that covariate's scale.

The joint model estimates membership regression and measurement parameters simultaneously, allowing profile definitions to change when covariates are introduced. For covariates measured at the group level and constant within groups, `group_covariates` specifies the corresponding regression for group-class membership. The temporal ordering of previous grade supports its use as a prior predictor, but these coefficients remain model-based associations.

### Classification-error-corrected three-step analysis

Three-step procedures retain an established measurement solution and account for classification error when relating classes to external variables. `three_step()` applies the BCH approach to estimating class-specific means; `r3step()` estimates a corrected membership regression.


``` r
three_step(fit, data = course_engagement, outcome = "previous_grade")
#> Distal outcome by class (bch, 95% CI)
#>
#> Class   Mean          95% CI     SE  Effective n
#> -----  -----  --------------  -----  -----------
#>     1   0.22  [ 0.15,  0.29]  0.035       810.27
#>     2  -0.31  [-0.39, -0.24]  0.036       564.36
r3step(fit, data = course_engagement, covariates = "previous_grade")
#>         level   outcome           term estimate standard_error statistic  p_value p_adjusted
#> 1 individuals profile_1    (Intercept)    0.376         0.1309      2.87 4.08e-03         NA
#> 2 individuals profile_1 previous_grade    0.575         0.0596      9.64 5.24e-22   5.24e-22
#>   conf_low conf_high
#> 1    0.119     0.633
#> 2    0.458     0.692
```

The first call compares previous-grade means between enrolment profiles. The argument name `outcome` identifies the variable whose means are estimated; it does not imply that engagement precedes or causes previous grade. The second call estimates the association of previous grade with profile membership while preserving the original profile definitions.

Differences from the jointly estimated regression are therefore expected: the two procedures use different constraints on the measurement solution. `three_step()` clusters its variance estimates by group by default, while `r3step()` uses a sandwich covariance clustered by group by default and offers observed-information inference through `vcov_type = "observed"`.

The supplied data must preserve the original observation order and include the external variables. The package uses shared fitted columns to check alignment between the data and the stored fit.

## Missing indicators

Observed-data likelihood estimation is available through `missing = "fiml"`. The example below removes attendance measurements after each student's twelfth enrolment and fits a full covariance model to the remaining observed information.


``` r
engagement_with_na <- transform(
  course_engagement,
  attendance = ifelse(sequence > 12, NA, attendance)
)
descriptives(engagement_with_na, vars = vars, id = "student")
#>     variable    n n_missing      mean    sd   min  max n_distinct n_groups    icc
#> 1     browse 1422         0 -2.81e-05 0.989 -3.14 2.49        398      106 0.1923
#> 2   lectures 1422         0 -4.22e-05 0.989 -2.91 3.22        399      106 0.0878
#> 3 forum_read 1422         0  7.03e-05 0.989 -2.73 2.81        400      106 0.2240
#> 4 forum_post 1422         0 -2.11e-05 0.989 -2.61 3.10        397      106 0.1503
#> 5 attendance 1261       161  5.17e-03 0.992 -2.45 2.41        395      106 0.2233
missing_fit <- multilpa(
  engagement_with_na, vars, "student",
  n_profiles = 2, n_group_classes = 2,
  covariance_model = "full", missing = "fiml",
  n_starts = 10, seed = 1
)
get_results(missing_fit)
#>    profile  indicator   mean variance standard_deviation mean_standard_error
#> 1        1     browse  0.531    0.600              0.775              0.0281
#> 2        1   lectures  0.419    0.847              0.921              0.0331
#> 3        1 forum_read  0.611    0.493              0.702              0.0260
#> 4        1 forum_post  0.522    0.698              0.836              0.0308
#> 5        1 attendance  0.634    0.406              0.637              0.0248
#> 6        2     browse -0.769    0.524              0.724              0.0328
#> 7        2   lectures -0.607    0.544              0.737              0.0323
#> 8        2 forum_read -0.885    0.357              0.597              0.0278
#> 9        2 forum_post -0.757    0.413              0.643              0.0288
#> 10       2 attendance -0.927    0.398              0.631              0.0307
#>    variance_standard_error
#> 1                   0.0308
#> 2                   0.0426
#> 3                   0.0259
#> 4                   0.0365
#> 5                   0.0227
#> 6                   0.0335
#> 7                   0.0334
#> 8                   0.0237
#> 9                   0.0270
#> 10                  0.0272
```

Each observation contributes the density of its observed indicators, obtained by marginalizing over its missing components. Estimation therefore uses partially observed indicator vectors without imputing values. The resulting inference assumes that the missingness mechanism is ignorable for the fitted analysis; the likelihood option itself does not establish that assumption.

Missing-data handling should be described together with the pattern and extent of missingness and the information available to explain it. Without `missing = "fiml"`, missing indicators produce an error. Membership-covariate models accept `missing = "fiml"` for their indicators, but the covariates themselves must be complete or imputed before fitting with `pool_imputations()`. The FIML bootstrap likelihood-ratio test preserves the observed missingness mask, subject to the calibration assumptions described above.

## Ordered observations and latent transitions

Repeated measurements support distinct questions about profile composition and temporal dynamics. MLPA describes differences between groups in the prevalence of profiles. Latent transition analysis additionally estimates dependence between successive latent profiles.

### Inspecting profile sequences

Providing `time` to `multilpa()` allows ordered profile assignments to be extracted.


``` r
over_time <- multilpa(
  course_engagement, vars, "student",
  n_profiles = 2, n_group_classes = 2,
  time = "sequence", n_starts = 10, seed = 1
)
head(get_results(over_time, "sequences", format = "wide"))
#>   group group_class sequence_1 sequence_2 sequence_3 sequence_4 sequence_5 sequence_6
#> 1     1           1          1          1          2          2          2          2
#> 2     2           1          2          2          2          2          2          2
#> 3     3           2          1          1          1          1          1          1
#> 4     4           2          1          1          1          1          1          1
#> 5     5           1          2          2          2          2          2          2
#> 6     6           2          1          2          2          2          1          1
#>   sequence_7 sequence_8 sequence_9 sequence_10 sequence_11 sequence_12 sequence_13 sequence_14
#> 1          2          2          2           2           2           2           2        <NA>
#> 2          2          2          2           2           2           2           2        <NA>
#> 3          1          1          1           1           1           1           1           1
#> 4          1          1          1           1           1           1           1        <NA>
#> 5          2          1          2           2           2           2           2           2
#> 6          1          2          2           1           1           1        <NA>        <NA>
#>   sequence_15
#> 1        <NA>
#> 2        <NA>
#> 3        <NA>
#> 4        <NA>
#> 5        <NA>
#> 6        <NA>
```

These sequences are descriptive summaries based on modal assignments. They facilitate inspection of individual histories but do not estimate a transition process or preserve the complete posterior uncertainty about each sequence.

### Estimating a latent transition model

`lta()` estimates initial profile probabilities and transition probabilities across ordered observations. With multiple group classes, both sets of probabilities may differ between classes.


``` r
moves <- lta(
  course_engagement, vars, "student",
  n_profiles = 2, n_group_classes = 2,
  time = "sequence", seed = 1
)
get_results(moves, "initial")
#>   group_class profile probability prevalence group_class_probability
#> 1           1       1       0.276       0.23                   0.352
#> 2           1       2       0.724       0.77                   0.352
#> 3           2       1       0.816       0.78                   0.648
#> 4           2       2       0.184       0.22                   0.648
get_results(moves, "transitions")
#>   group_class from to probability expected_count origin_expected_count supported stable
#> 1           1    1  1      0.7420           80.1                   108      TRUE   TRUE
#> 2           1    1  2      0.2580           27.9                   108      TRUE  FALSE
#> 3           1    2  1      0.0692           24.6                   355      TRUE  FALSE
#> 4           1    2  2      0.9308          330.2                   355      TRUE   TRUE
#> 5           2    1  1      0.8778          586.8                   668      TRUE   TRUE
#> 6           2    1  2      0.1222           81.7                   668      TRUE  FALSE
#> 7           2    2  1      0.4130           76.3                   185      TRUE  FALSE
#> 8           2    2  2      0.5870          108.4                   185      TRUE   TRUE
#>   estimated group_class_probability
#> 1      TRUE                   0.352
#> 2      TRUE                   0.352
#> 3      TRUE                   0.352
#> 4      TRUE                   0.352
#> 5      TRUE                   0.648
#> 6      TRUE                   0.648
#> 7      TRUE                   0.648
#> 8      TRUE                   0.648
plot_transitions(moves)
```

<div class="figure" style="text-align: center">
<img src="man/figures/README-transitions-1.png" alt="plot of chunk transitions" width="100%" />
<p class="caption">plot of chunk transitions</p>
</div>

For group class $h$, a transition probability can be expressed as $P(C_{j,t}=l\mid C_{j,t-1}=k,G_j=h)$. Each row of a transition matrix conditions on the preceding profile and sums to one across possible destination profiles. Diagonal entries quantify persistence; off-diagonal entries quantify transitions to other profiles.

By default the model is first order and time homogeneous: the next profile depends on the preceding profile, with transition probabilities held constant across sequence positions within each group class. Measurement parameters are invariant across occasions, ensuring that a transition refers to movement between profiles with stable definitions. Each of these assumptions can be relaxed: `order = 2` gives a second-order chain, `transitions = "occasion"` a separate transition matrix for each move, `measurement = "occasion"` occasion-specific profiles, and `transition_covariates` and `initial_covariates` let covariates shift the transition and starting probabilities.

In this dataset, consecutive observations are successive course enrolments. A transition therefore concerns adjacent observed enrolments, which need not be separated by equal calendar intervals. This distinction is part of the substantive interpretation of the estimated transition probabilities.

The fitted transitions can be exported through `get_tna()` and `get_group_tna()` for further analysis with `tna`. `parameter_inference()` reports standard errors and intervals for every transition-model parameter. `enumerate_classes()` with `time` compares numbers of profiles and group classes, and `bootstrap_lrt()` with `data` tests a transition model against a nested one.

## Categorical and mixed measurement models

For categorical indicators, the measurement model estimates category-response probabilities within profiles. Specifying all indicators as categorical yields two-level latent class analysis. Specifying a subset yields a mixture of Gaussian and categorical measurement components.

The `student_esm` dataset provides repeated reports of leisure activities nested within students. The following example uses prompts from the first week, selected by `day <= 6`, and fits a two-level latent class model with `multilca()`, which treats every indicator as categorical.


``` r
activities <- c("time_with_friends", "on_social_media", "tv_video_games",
                "listened_music", "sports", "walking", "reading",
                "part_time_job")
first_week <- subset(student_esm, day <= 6)
lca <- multilca(
  first_week, activities, "student",
  n_profiles = 2, n_group_classes = 2,
  n_starts = 10, seed = 1
)
get_results(lca, "responses")
#>    profile         indicator category probability threshold probability_standard_error
#> 1        1 time_with_friends       no      0.9368     2.696                    0.01281
#> 2        2 time_with_friends       no      0.8324     1.603                    0.01525
#> 3        1 time_with_friends      yes      0.0632        NA                    0.01281
#> 4        2 time_with_friends      yes      0.1676        NA                    0.01525
#> 5        1   on_social_media       no      0.3364    -0.679                    0.04592
#> 6        2   on_social_media       no      0.9235     2.491                    0.02663
#> 7        1   on_social_media      yes      0.6636        NA                    0.04592
#> 8        2   on_social_media      yes      0.0765        NA                    0.02663
#> 9        1    tv_video_games       no      0.6313     0.538                    0.02892
#> 10       2    tv_video_games       no      0.8664     1.870                    0.01605
#> 11       1    tv_video_games      yes      0.3687        NA                    0.02892
#> 12       2    tv_video_games      yes      0.1336        NA                    0.01605
#> 13       1    listened_music       no      0.6464     0.603                    0.03167
#> 14       2    listened_music       no      0.9406     2.762                    0.01420
#> 15       1    listened_music      yes      0.3536        NA                    0.03167
#> 16       2    listened_music      yes      0.0594        NA                    0.01420
#> 17       1            sports       no      0.9406     2.762                    0.01208
#> 18       2            sports       no      0.9159     2.388                    0.01053
#> 19       1            sports      yes      0.0594        NA                    0.01208
#> 20       2            sports      yes      0.0841        NA                    0.01053
#> 21       1           walking       no      0.8865     2.056                    0.01657
#> 22       2           walking       no      0.8365     1.633                    0.01423
#> 23       1           walking      yes      0.1135        NA                    0.01657
#> 24       2           walking      yes      0.1635        NA                    0.01423
#> 25       1           reading       no      0.8790     1.983                    0.01685
#> 26       2           reading       no      0.8917     2.108                    0.01190
#> 27       1           reading      yes      0.1210        NA                    0.01685
#> 28       2           reading      yes      0.1083        NA                    0.01190
#> 29       1     part_time_job       no      0.9838     4.103                    0.00625
#> 30       2     part_time_job       no      0.9587     3.144                    0.00730
#> 31       1     part_time_job      yes      0.0162        NA                    0.00625
#> 32       2     part_time_job      yes      0.0413        NA                    0.00730
plot_responses(lca)
```

<div class="figure" style="text-align: center">
<img src="man/figures/README-categorical-1.png" alt="plot of chunk categorical" width="100%" />
<p class="caption">plot of chunk categorical</p>
</div>

The response table describes the probability of each answer conditional on profile membership. These probabilities define the activity profiles. As in the continuous model, `get_results(lca, "profile_probabilities")` describes how the distribution of those profiles varies between student classes.

A mixed model adds affect ratings as continuous indicators while retaining categorical measurement for the activities.


``` r
mixed <- multilpa(
  first_week, c("happy", "relaxed", "exhausted", activities), "student",
  n_profiles = 2, n_group_classes = 2,
  categorical = activities, n_starts = 10, seed = 1
)
get_results(mixed)
#>   profile indicator mean variance standard_deviation mean_standard_error
#> 1       1     happy 3.90    1.963              1.401              0.0653
#> 2       1   relaxed 3.66    1.946              1.395              0.0601
#> 3       1 exhausted 4.10    2.842              1.686              0.0696
#> 4       2     happy 5.98    0.659              0.812              0.0396
#> 5       2   relaxed 5.77    1.016              1.008              0.0536
#> 6       2 exhausted 2.32    1.976              1.406              0.0672
#>   variance_standard_error
#> 1                  0.1076
#> 2                  0.1043
#> 3                  0.1503
#> 4                  0.0414
#> 5                  0.0742
#> 6                  0.1379
```

This specification treats the affect ratings as approximately Gaussian within profiles. The measurement table describes their means and variances, while `get_results(mixed, "responses")` provides the activity-response probabilities. Including affect changes the dimensions represented by the model and can consequently change the substantive meaning of its profiles.

Categorical measurement uses freely estimated category probabilities, so ordered categories given in `categorical` do not impose an ordinal structure. Ordered ratings can instead be named in `ordinal`, an adjacent-category logit with category intercepts shared by every profile and one location per profile, and counts in `count`. The choice between continuous and categorical treatment of a rating scale should therefore reflect both its distribution and the measurement assumptions appropriate to the analysis.

## Staged estimation

Joint estimation allows the higher-level structure to contribute to estimation of the observation profiles. Staged estimation instead establishes the measurement profiles first and then estimates group classes with those measurement parameters held fixed.


``` r
staged <- fit_staged(
  course_engagement, vars, "student",
  n_profiles = 2, n_group_classes = 2, seed = 1
)
get_results(staged, "stages")
#>         stage group_classes            fixed log_likelihood parameters
#> 1 measurement             1             <NA>          -8615         21
#> 2  membership             2 means, variances          -8440          3
#>   parameters_with_measurement converged
#> 1                          21      TRUE
#> 2                          23      TRUE
```

This separation is useful when a common observation-level representation is to be retained while examining heterogeneity in its distribution across groups. It also connects to the distinction between state diversity and person heterogeneity discussed in the VaSSTra approach. The `fit_staged()` procedure specifically implements staged estimation of the package's multilevel mixture; its output should be interpreted within that model.

Standard errors and information criteria from the staged fit are conditional on the fixed measurement parameters. Uncertainty from estimating those parameters in the first stage is not propagated, which should be stated when reporting inferential results.

## Mixture regression

`mixture_regression()` fits regressions whose coefficients differ across latent classes, for continuous (`"gaussian"`), binary or binomial (`"binomial"`), count (`"poisson"`, `"negative_binomial"`) and ordered (`"ordinal"`) outcomes. The class can belong to each row, to a whole group (`class_level = "group"`), or to each row with a second-level group class that shifts how often each regression class occurs within a group (`n_group_classes`). Covariates can predict class membership (`membership`, `group_membership`), and terms can share one coefficient across classes (`common`). Random effects within classes (`random`) give growth mixture models.


``` r
regressions <- mixture_regression(score ~ hours, data = study_hours, n_classes = 2,
                                  n_starts = 3, seed = 1)
get_results(regressions, "coefficients")
#> Regression coefficients (95% CI)
#>
#> Class    Term       Estimate          95% CI      p
#> -------  ---------  --------  --------------  -----
#> Class 1  Intercept     34.36  [32.95, 35.77]  <.001
#> Class 1  hours          4.57  [ 4.36,  4.77]  <.001
#> Class 2  Intercept     54.90  [52.76, 57.04]  <.001
#> Class 2  hours          0.81  [ 0.48,  1.14]  <.001
```

`enumerate_regressions()` compares numbers of classes, with an optional parametric bootstrap likelihood-ratio test. Standard errors come from analytic scores, with observed-information, sandwich and outer-product estimators. Single-level and group-level models reproduce `flexmix`'s likelihood at the same parameters; the [mixture regression article](https://pak.dynasite.org/latents/articles/mixture-regression.html) walks through every nesting.

## Retrieving results and reporting an analysis

The package provides a consistent result interface across supported model families. `get_results(fit)` retrieves the primary measurement table, and the `what` argument selects other available tables. The names of those tables can be inspected directly.


``` r
names(get_results(fit, "all"))
#>  [1] "profiles"              "responses"             "covariances"
#>  [4] "gaussian_diagnostics"  "profile_probabilities" "counts"
#>  [7] "posteriors"            "group_posteriors"      "assignments"
#> [10] "classification"        "average_posteriors"    "classification_errors"
#> [13] "bch_weights"           "entropy"               "replication"
#> [16] "residuals"             "information_criteria"  "model"
#> [19] "stages"                "starts"                "data"
```

Result tables are returned as base R data frames. `get_results(fit, "all")` returns them as a named list, `summary(fit)` provides a printed overview, and `report(fit)` combines summaries, diagnostics, and plots. These interfaces support both detailed inspection and preparation of tables for reporting.

A methodological report should identify the Level-1 observations and Level-2 units, describe indicator selection and scaling, state the measurement and covariance constraints, and explain treatment of missingness. The estimation account should specify candidate class counts, starting values, convergence criteria, and evidence that the selected likelihood was replicated.

Interpretation should then distinguish the measurement profiles from the higher-level composition classes. Profile means or response probabilities establish the meaning of the observation-level classes; conditional profile probabilities establish the meaning of the group-level classes. Effective class sizes, posterior classification uncertainty, residual diagnostics, and the rationale for selecting the final model provide the evidence needed to assess that interpretation.

The package vignettes cover the main model families.


``` r
vignette("lpa", package = "latents")
vignette("lca", package = "latents")
citation("latents")
```

Further guides are on the [package website](https://pak.dynasite.org/latents/articles/): [class enumeration](https://pak.dynasite.org/latents/articles/enumeration.html), [latent transition analysis](https://pak.dynasite.org/latents/articles/lta.html), complete workflows for [latent profile](https://pak.dynasite.org/latents/articles/workflow-lpa.html) and [latent class](https://pak.dynasite.org/latents/articles/workflow-lca.html) analysis, [model evaluation](https://pak.dynasite.org/latents/articles/evaluation.html), [covariates and staged estimation](https://pak.dynasite.org/latents/articles/covariates.html), [mixture regression](https://pak.dynasite.org/latents/articles/mixture-regression.html), [latent class growth analysis](https://pak.dynasite.org/latents/articles/trajectory-classes.html), [growth mixture models](https://pak.dynasite.org/latents/articles/growth-mixture.html) and [group-class and cross-level models](https://pak.dynasite.org/latents/articles/additive.html).

## Authors and citation

`latents` is written by [Mohammed Saqr](https://saqr.me), [Sonsoles López-Pernas](https://sonsoles.me/), [Leonard Tetzlaff](https://orcid.org/0000-0002-1791-7064) and [Leonie Vogelsmeier](https://orcid.org/0000-0002-1666-7112). Mohammed Saqr maintains the package. Questions and bug reports can be submitted through the [repository issue tracker](https://github.com/mohsaqr/latents/issues).

The source repository contains further worked examples and software comparison studies. To cite the package, please use the paper below; `citation("latents")` gives it with a BibTeX entry.

Saqr, M., López-Pernas, S., Tetzlaff, L., & Vogelsmeier, L. V. D. E. (2026). latents: An R package for multilevel latent profile, latent class, and latent transition analysis. *Applied Psychological Measurement*. Advance online publication. <https://doi.org/10.1177/01466216261519788>

### Vignettes

Saqr, M., & López-Pernas, S. (2026). *Multilevel latent profile analysis with the latents R package*. latents. <https://doi.org/10.5281/zenodo.24532395> · [HTML](https://pak.dynasite.org/latents/articles/lpa.html) · [PDF](https://pak.dynasite.org/latents/pdf/lpa.pdf)

Saqr, M., & López-Pernas, S. (2026). *Multilevel latent class analysis with the latents R package*. latents. <https://doi.org/10.5281/zenodo.24532393> · [HTML](https://pak.dynasite.org/latents/articles/lca.html) · [PDF](https://pak.dynasite.org/latents/pdf/lca.pdf)

Saqr, M., & López-Pernas, S. (2026). *Latent transition analysis with the latents R package*. latents. <https://doi.org/10.5281/zenodo.24532430> · [HTML](https://pak.dynasite.org/latents/articles/lta.html) · [PDF](https://pak.dynasite.org/latents/pdf/lta.pdf)

Saqr, M., & López-Pernas, S. (2026). *Class enumeration for finite mixture models with the latents R package*. latents. <https://doi.org/10.5281/zenodo.24532420> · [HTML](https://pak.dynasite.org/latents/articles/enumeration.html) · [PDF](https://pak.dynasite.org/latents/pdf/enumeration.pdf)

### Guides

#### Complete workflows

Saqr, M., & López-Pernas, S. (2026). *A complete latent profile analysis workflow with the latents R package*. latents. <https://doi.org/10.5281/zenodo.24532447> · [HTML](https://pak.dynasite.org/latents/articles/workflow-lpa.html) · [PDF](https://pak.dynasite.org/latents/pdf/workflow-lpa.pdf)

Saqr, M., & López-Pernas, S. (2026). *A complete latent class analysis workflow with the latents R package*. latents. <https://doi.org/10.5281/zenodo.24532443> · [HTML](https://pak.dynasite.org/latents/articles/workflow-lca.html) · [PDF](https://pak.dynasite.org/latents/pdf/workflow-lca.pdf)

#### Choosing and evaluating a model

Saqr, M., & López-Pernas, S. (2026). *Selecting the number of classes in mixture models with the latents R package*. latents. <https://doi.org/10.5281/zenodo.24532434> · [HTML](https://pak.dynasite.org/latents/articles/model-selection.html) · [PDF](https://pak.dynasite.org/latents/pdf/model-selection.pdf)

Saqr, M., & López-Pernas, S. (2026). *Tree plots of how classes split as their number increases with the latents R package*. latents. <https://doi.org/10.5281/zenodo.24532440> · [HTML](https://pak.dynasite.org/latents/articles/tree-plot.html) · [PDF](https://pak.dynasite.org/latents/pdf/tree-plot.pdf)

Saqr, M., & López-Pernas, S. (2026). *Evaluating a multilevel latent profile model with the latents R package*. latents. <https://doi.org/10.5281/zenodo.24532426> · [HTML](https://pak.dynasite.org/latents/articles/evaluation.html) · [PDF](https://pak.dynasite.org/latents/pdf/evaluation.pdf)

#### Covariates and group-level classes

Saqr, M., & López-Pernas, S. (2026). *Covariates and distal outcomes of latent profiles and classes with the latents R package*. latents. <https://doi.org/10.5281/zenodo.24532418> · [HTML](https://pak.dynasite.org/latents/articles/covariates.html) · [PDF](https://pak.dynasite.org/latents/pdf/covariates.pdf)

Saqr, M., & López-Pernas, S. (2026). *Group-level classes estimated from raw ratings with the latents R package*. latents. <https://doi.org/10.5281/zenodo.24532397> · [HTML](https://pak.dynasite.org/latents/articles/additive.html) · [PDF](https://pak.dynasite.org/latents/pdf/additive.pdf)

#### Regression and growth models

Saqr, M., & López-Pernas, S. (2026). *Mixture regression with the latents R package*. latents. <https://doi.org/10.5281/zenodo.24532432> · [HTML](https://pak.dynasite.org/latents/articles/mixture-regression.html) · [PDF](https://pak.dynasite.org/latents/pdf/mixture-regression.pdf)

Saqr, M., & López-Pernas, S. (2026). *Latent class growth analysis with the latents R package*. latents. <https://doi.org/10.5281/zenodo.24532437> · [HTML](https://pak.dynasite.org/latents/articles/trajectory-classes.html) · [PDF](https://pak.dynasite.org/latents/pdf/trajectory-classes.pdf)

Saqr, M., & López-Pernas, S. (2026). *Growth mixture models with the latents R package*. latents. <https://doi.org/10.5281/zenodo.24532428> · [HTML](https://pak.dynasite.org/latents/articles/growth-mixture.html) · [PDF](https://pak.dynasite.org/latents/pdf/growth-mixture.pdf)

### Case studies

Saqr, M., & López-Pernas, S. (2026). *Case study: Multilevel latent profile analysis of course engagement with the latents R package*. latents. <https://doi.org/10.5281/zenodo.24532405> · [HTML](https://pak.dynasite.org/latents/articles/case-engagement-profiles.html) · [PDF](https://pak.dynasite.org/latents/pdf/case-engagement-profiles.pdf)

Saqr, M., & López-Pernas, S. (2026). *Case study: Evaluating multilevel latent profile models of course engagement with the latents R package*. latents. <https://doi.org/10.5281/zenodo.24532403> · [HTML](https://pak.dynasite.org/latents/articles/case-engagement-evaluation.html) · [PDF](https://pak.dynasite.org/latents/pdf/case-engagement-evaluation.pdf)

Saqr, M., & López-Pernas, S. (2026). *Case study: Covariates and staged estimation in course engagement profiles with the latents R package*. latents. <https://doi.org/10.5281/zenodo.24532399> · [HTML](https://pak.dynasite.org/latents/articles/case-engagement-covariates.html) · [PDF](https://pak.dynasite.org/latents/pdf/case-engagement-covariates.pdf)

Saqr, M., & López-Pernas, S. (2026). *Case study: Latent transition analysis of course engagement with the latents R package*. latents. <https://doi.org/10.5281/zenodo.24532408> · [HTML](https://pak.dynasite.org/latents/articles/case-engagement-transitions.html) · [PDF](https://pak.dynasite.org/latents/pdf/case-engagement-transitions.pdf)

### Verification

Saqr, M., & López-Pernas, S. (2026). *Verification and validation of finite mixture models within the latents R package*. latents. <https://doi.org/10.5281/zenodo.24726159> · [HTML](https://pak.dynasite.org/latents/articles/verification.html) · [PDF](https://pak.dynasite.org/latents/pdf/verification.pdf)


