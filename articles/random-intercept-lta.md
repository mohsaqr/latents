# Random-intercept latent transition analysis with the latents R package

Latent transition analysis (LTA) describes change as movement between
latent states (Collins & Lanza, 2010). Its measurement model gives every
unit in a state the same expected responses, so two persons in the same
state differ only by error. Persons, however, also differ in ways that
do not change over the study: some report more positive affect than
others at every occasion. A transition model has one place for such a
difference, the states, and represents a person with a stable high level
as a person who remains in the high state. Random-intercept latent
transition analysis (RI-LTA; Muthén & Asparouhov, 2022) adds a second
place: a continuous person-level intercept that shifts all responses of
a person by the same amount at every occasion. The states then describe
change within persons, and the intercept describes stable differences
between them, the separation that the random-intercept cross-lagged
panel model makes for continuous variables (Hamaker et al., 2015).
[`lta()`](https://pak.dynasite.org/latents/reference/lta.md) fits the
model with `random_intercept = TRUE`. This article fits it to
experience-sampling data and compares it with the transition model
without the intercept.

## The model

With $`S_{jt}`$ the state of person $`j`$ at occasion $`t`$ and
$`\eta_j`$ the person’s intercept, indicator $`d`$ has the linear
predictor

``` math
\nu_{sd} + \lambda_d \, \eta_j, \qquad \eta_j \sim N(0, 1),
```

when $`S_{jt} = s`$. The state intercepts $`\nu_{sd}`$ define the
states, as the means or response probabilities of an LTA do. The loading
$`\lambda_d`$ is the amount by which a difference of one standard
deviation between persons moves indicator $`d`$; it does not depend on
the state or the occasion. The initial and transition probabilities are
those of the LTA. With every loading at zero the model is the LTA, so
the two are nested.

The linear predictor is read on the scale of the indicator, and the
argument that names an indicator selects that scale.

| Indicator | Named in | The linear predictor is |
|----|----|----|
| continuous | `vars` only | the mean; the residual variance follows `variance_model` |
| binary | `categorical` | the logit of the second category |
| ordinal | `ordinal` | the slope of the adjacent-category logits |
| count | `count` | the log of the Poisson mean |

Indicators of different kinds can be combined in one model. The
likelihood integrates over $`\eta_j`$ numerically and is maximised from
several starting values
([`?lta`](https://pak.dynasite.org/latents/reference/lta.md), section
*Random intercept*).

## Data

`student_esm` comes from an experience-sampling study of university
students (Neubauer & Schmiedek, 2024) and contains 2,582 prompts from
100 students, 15 to 51 per student;
[`?student_esm`](https://pak.dynasite.org/latents/reference/student_esm.md)
describes the source and the selection of prompts. At each prompt the
students rated how `happy`, `relaxed`, `worried` and `exhausted` they
felt, from 1 to 7.
[`lta()`](https://pak.dynasite.org/latents/reference/lta.md) needs the
order of the occasions in one variable, built here from the day and the
prompt of the day.

``` r

library(latents)
esm <- transform(student_esm, prompt = 10 * day + beep)
affect <- c("happy", "relaxed", "worried", "exhausted")
summary(subset(esm, select = affect))
#>      happy         relaxed        worried       exhausted   
#>  Min.   :1.00   Min.   :1.00   Min.   :1.00   Min.   :1.00  
#>  1st Qu.:4.00   1st Qu.:4.00   1st Qu.:1.00   1st Qu.:2.00  
#>  Median :5.00   Median :5.00   Median :2.00   Median :3.00  
#>  Mean   :4.88   Mean   :4.63   Mean   :2.29   Mean   :3.31  
#>  3rd Qu.:6.00   3rd Qu.:6.00   3rd Qu.:3.00   3rd Qu.:5.00  
#>  Max.   :7.00   Max.   :7.00   Max.   :7.00   Max.   :7.00
```

The rating of `worried` is 1, the lowest value, at 49.7% of the prompts
([`?student_esm`](https://pak.dynasite.org/latents/reference/student_esm.md)),
so it is treated as ordinal; the other three are treated as continuous,
with one residual variance per indicator (`variance_model = "equal"`).
The retained prompts are not equally spaced, and a transition is the
move between two consecutive retained prompts of a student.

## The transition model without the intercept

The comparison model is the LTA with two states.

``` r

plain <- lta(esm, vars = affect, id = "student", time = "prompt",
             n_profiles = 2, ordinal = "worried", variance_model = "equal",
             n_starts = 10, seed = 1)
plain
#> Latent transition model: 2 profiles, 1 group class (homogeneous transitions)
#> 100 groups, 2582 observations, 51 occasions; log-likelihood -17230.994, 19 parameters, BIC 34549.486
#> converged: yes
#> Also ordinal worried (adjacent-category logit; get_results(x, "ordinal"))
#> Smallest standardized Gaussian eigenvalue: 0.5487 (profiles, profile_1); Gaussian mass: 1093; weight effective n: 1194.
#> Tables: get_results(x, what = ), e.g. "transitions", "transition_coefficients", "profiles"; summary(x).
```

## The model with the intercept

`random_intercept = TRUE` adds the intercept and its four loadings to
the same specification.

``` r

ri <- lta(esm, vars = affect, id = "student", time = "prompt",
          n_profiles = 2, ordinal = "worried", variance_model = "equal",
          random_intercept = TRUE, n_starts = 4, seed = 1)
ri
#> Latent transition model with a random intercept: 2 profiles (homogeneous transitions)
#> 100 groups, 2582 observations, 51 occasions; log-likelihood -16305.655, 23 parameters, BIC 32717.229
#> Without the random intercept: log-likelihood -17230.994, 19 parameters
#> converged: yes; 121 quadrature nodes
#> Tables: get_results(x, what = ), e.g. "transitions", "loadings", "ordinal"; summary(x).
```

The model has local maxima, so the `"starts"` table is read before any
estimate.

``` r

get_results(ri, "starts")
#>   start log_likelihood converged iterations n_nodes error selected
#> 1     1         -16306      TRUE        168     121  <NA>     TRUE
#> 2     2         -16306      TRUE        200     121  <NA>    FALSE
#> 3     3         -16306      TRUE        168     121  <NA>    FALSE
#> 4     4         -16306      TRUE        167     121  <NA>    FALSE
```

All four starts converge to the same log likelihood. The `"fit"` table
adds the accuracy of the numerical integration and the fit of the model
without the intercept.

``` r

get_results(ri, "fit")
#>   n_profiles log_likelihood n_parameters   aic   bic bic_individual n_groups n_observations
#> 1          2         -16306           23 32657 32717          32792      100           2582
#>   n_occasions converged boundary n_best_replicated n_nodes quadrature_error max_score
#> 1          51      TRUE    FALSE                 4     121         1.71e-07   6.5e-11
#>   lta_log_likelihood lta_n_parameters lta_converged
#> 1             -17231               19          TRUE
```

The integral used 121 nodes, and doubling them would move the log
likelihood by less than a millionth (`quadrature_error`); the largest
derivative of the log likelihood at the estimates (`max_score`) is zero
to eleven decimals, and no estimate is on a boundary. The four loadings
raise the log likelihood from -17231 to -16306 and lower the BIC from
34549 to 32717. The data therefore contain stable differences between
students that two states do not represent.

## What the intercept measures

The `"loadings"` table reports $`\lambda_d`$ with Wald standard errors
and confidence intervals.

``` r

get_results(ri, "loadings")
#>   indicator estimate standard_error statistic  p_value conf_low conf_high
#> 1     happy    1.097         0.0811      13.5 1.18e-41    0.938     1.256
#> 2   relaxed    1.005         0.0759      13.2 4.93e-40    0.856     1.154
#> 3   worried   -0.467         0.0459     -10.2 2.61e-24   -0.557    -0.377
#> 4 exhausted   -0.645         0.0574     -11.2 2.71e-29   -0.758    -0.533
```

The loadings of `happy` (1.10) and `relaxed` (1.00) are positive and
those of `worried` (-0.47) and `exhausted` (-0.65) negative: the
intercept is a stable level of well-being, on which students differ at
every prompt whatever their state. The loadings of the continuous
indicators are in rating points. A student one standard deviation above
the average reports happiness 1.10 points higher in either state, which
is about as much as the residual standard deviation of the rating within
a state (the square root of 1.05, below). For `worried` the loading is
on the scale of the adjacent-category logits.

Standard errors from the sandwich estimator are available through
`vcov_type`.

``` r

get_results(ri, "loadings", vcov_type = "robust")
#>   indicator estimate standard_error statistic  p_value conf_low conf_high
#> 1     happy    1.097         0.1097     10.00 1.51e-23    0.882     1.312
#> 2   relaxed    1.005         0.0996     10.09 5.97e-24    0.810     1.200
#> 3   worried   -0.467         0.0918     -5.09 3.58e-07   -0.647    -0.287
#> 4 exhausted   -0.645         0.0845     -7.64 2.24e-14   -0.811    -0.480
```

They are larger than the model-based ones (0.110 against 0.081 for
`happy`), and every interval still excludes zero.

## The states

The `"profiles"` table reports the state means of the continuous
indicators and their residual variances; the `"ordinal"` table reports
the response probabilities of the ordinal indicator for a student with
an average intercept.

``` r

get_results(ri, "profiles")
#>   profile indicator mean standard_error conf_low conf_high variance variance_standard_error
#> 1       1     happy 3.88         0.1216     3.65      4.12     1.05                  0.0340
#> 2       2     happy 5.46         0.1153     5.24      5.69     1.05                  0.0340
#> 3       1   relaxed 3.46         0.1130     3.24      3.68     1.27                  0.0416
#> 4       2   relaxed 5.29         0.1071     5.08      5.50     1.27                  0.0416
#> 5       1 exhausted 4.27         0.0883     4.09      4.44     2.51                  0.0727
#> 6       2 exhausted 2.78         0.0771     2.63      2.93     2.51                  0.0727
get_results(ri, "ordinal")
#>    profile indicator category probability standard_error conf_low conf_high
#> 1        1   worried        1    0.094679       1.35e-02 7.13e-02  0.124763
#> 2        1   worried        2    0.104394       9.82e-03 8.67e-02  0.125270
#> 3        1   worried        3    0.174375       1.22e-02 1.52e-01  0.199567
#> 4        1   worried        4    0.163869       1.20e-02 1.42e-01  0.188740
#> 5        1   worried        5    0.252896       1.72e-02 2.21e-01  0.288104
#> 6        1   worried        6    0.149640       1.61e-02 1.21e-01  0.183995
#> 7        1   worried        7    0.060148       1.09e-02 4.20e-02  0.085345
#> 8        2   worried        1    0.721354       1.73e-02 6.86e-01  0.753885
#> 9        2   worried        2    0.181669       9.51e-03 1.64e-01  0.201056
#> 10       2   worried        3    0.072367       7.41e-03 5.91e-02  0.088298
#> 11       2   worried        4    0.016842       3.05e-03 1.18e-02  0.024000
#> 12       2   worried        5    0.006635       1.77e-03 3.93e-03  0.011169
#> 13       2   worried        6    0.001024       3.80e-04 4.95e-04  0.002119
#> 14       2   worried        7    0.000109       5.38e-05 4.12e-05  0.000287
```

Profile 2 is a state of ease: a rating of 1 on `worried` has probability
0.72, happiness averages 5.46, relaxation 5.29 and exhaustion 2.78.
Profile 1 is a worried state: ratings of `worried` spread over the
scale, with 5 the most probable (0.25), and happiness (3.88) and
relaxation (3.46) are lower and exhaustion (4.27) higher.

The intercept changes the definition of the states. Without it the
states are 2.16 points apart on `happy` (3.64 and 5.80); with it they
are 1.58 points apart. Part of the contrast between the states of the
LTA was a contrast between students, which the intercept now carries.

``` r

get_results(plain, "profiles")
#>   occasion   profile indicator mean variance
#> 1       NA profile_1     happy 3.64     1.38
#> 2       NA profile_2     happy 5.80     1.38
#> 3       NA profile_1   relaxed 3.37     1.57
#> 4       NA profile_2   relaxed 5.55     1.57
#> 5       NA profile_1 exhausted 4.37     2.44
#> 6       NA profile_2 exhausted 2.53     2.44
```

## Transitions

The `"transitions"` table reports the probability of each move with its
standard error, the expected number of such moves, and the expected
number of moves out of the origin state.

``` r

get_results(ri, "transitions")
#>   from to probability standard_error conf_low conf_high expected_count origin_expected_count stable
#> 1    1  1      0.8785         0.0140   0.8483    0.9035            762                   867   TRUE
#> 2    1  2      0.1215         0.0140   0.0965    0.1517            105                   867  FALSE
#> 3    2  1      0.0628         0.0075   0.0497    0.0792            101                  1615  FALSE
#> 4    2  2      0.9372         0.0075   0.9208    0.9503           1513                  1615   TRUE
get_results(plain, "transitions")
#>     group_class occasion      from        to probability origin_expected_count supported estimated
#> 1 group_class_1       NA profile_1 profile_1      0.8686                  1054      TRUE      TRUE
#> 2 group_class_1       NA profile_1 profile_2      0.1314                  1054      TRUE      TRUE
#> 3 group_class_1       NA profile_2 profile_1      0.0898                  1428      TRUE      TRUE
#> 4 group_class_1       NA profile_2 profile_2      0.9102                  1428      TRUE      TRUE
```

A worried student is still worried at the next prompt with probability
0.879 and a student at ease remains at ease with probability 0.937. The
LTA gives 0.869 and 0.910. In these data the intercept does not make the
states less persistent; it changes who occupies them. The LTA places
1,054 of the 2,482 moves in the worried state and the model with the
intercept 867: prompts of students with a low stable level, which the
LTA could only represent as worried prompts, are now prompts of ease for
a student whose level is low. Entering the worried state is
correspondingly rarer (0.063 against 0.090 per prompt).

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) displays the
transition matrix.

``` r

plot(ri)
```

![](random-intercept-lta_files/figure-html/transition-plot-1.png)

The `"initial"` table reports the distribution of the states at the
first prompt and their prevalence over all prompts.

``` r

get_results(ri, "initial")
#>   profile probability standard_error conf_low conf_high prevalence
#> 1       1       0.411         0.0563    0.306     0.524       0.35
#> 2       2       0.589         0.0563    0.476     0.694       0.65
```

A student starts in the worried state with probability 0.411, and 35% of
all prompts are in that state.

## The students’ intercepts

The `"random_intercepts"` table reports, for each student, the posterior
mean of the intercept and its posterior standard deviation.

``` r

head(get_results(ri, "random_intercepts"))
#>   student estimate standard_deviation
#> 1       1    0.487              0.200
#> 2       2   -1.371              0.121
#> 3       3   -2.443              0.106
#> 4       4    0.495              0.238
#> 5       5    0.484              0.270
#> 6       6    0.320              0.157
summary(get_results(ri, "random_intercepts"))
#>     student         estimate      standard_deviation
#>  Min.   :  1.0   Min.   :-3.715   Min.   :0.101     
#>  1st Qu.: 25.8   1st Qu.:-0.612   1st Qu.:0.134     
#>  Median : 50.5   Median : 0.164   Median :0.153     
#>  Mean   : 50.5   Mean   : 0.000   Mean   :0.170     
#>  3rd Qu.: 75.2   3rd Qu.: 0.782   3rd Qu.:0.181     
#>  Max.   :100.0   Max.   : 1.627   Max.   :0.701
```

The estimates range from -3.7 to 1.6, with a long lower tail: a few
students report a level of well-being far below the others at all of
their prompts. With 15 to 51 prompts per student the intercepts are
estimated precisely, the median posterior standard deviation being 0.15.

## Classification

The `"entropy"` table reports the relative entropy of the assignment of
prompts to states (Ramaswamy et al., 1993), and the `"assignments"`
table the most probable state of each prompt with its posterior
probabilities.

``` r

get_results(ri, "entropy")
#>         level n_classes n_units entropy_sum relative_entropy
#> 1 individuals         2    2582         200            0.888
head(get_results(ri, "assignments"))
#>   student day beep time_with_friends on_social_media tv_video_games listened_music sports walking
#> 1       1   0    3               yes             yes            yes             no    yes      no
#> 2       1   0    5                no              no            yes             no     no      no
#> 3       1   1    1                no              no             no             no     no      no
#> 4       1   1    3                no              no            yes             no     no      no
#> 5       1   1    4                no              no            yes             no     no      no
#> 6       1   2    3                no              no             no             no     no      no
#>   reading part_time_job happy relaxed worried exhausted prompt profile uncertainty
#> 1     yes            no     5       6       5         3      3       1    0.017717
#> 2      no            no     5       6       2         5      5       1    0.035628
#> 3      no            no     3       3       2         7     11       1    0.004066
#> 4      no            no     6       5       2         4     13       1    0.067538
#> 5      no            no     4       5       1         6     14       1    0.036083
#> 6      no            no     5       4       5         7     23       1    0.000116
#>   posterior_profile_1 posterior_profile_2
#> 1               0.982            0.017717
#> 2               0.964            0.035628
#> 3               0.996            0.004066
#> 4               0.932            0.067538
#> 5               0.964            0.036083
#> 6               1.000            0.000116
```

The relative entropy is 0.888: given a student’s intercept and
neighbouring prompts, the state of most prompts is determined with
little uncertainty, as the posterior probabilities of the first
student’s prompts show.

## Transition network

[`get_tna()`](https://pak.dynasite.org/latents/reference/get_tna.md)
returns the fitted transitions as a
[tna](https://cran.r-project.org/package=tna) object (Tikka et al.,
2025), which can be plotted and analysed with tna.

``` r

plot(get_tna(ri))
```

![](random-intercept-lta_files/figure-html/network-1.png)

## Scope

- The model is the basic one: one group class, the same transition
  probabilities at every move, invariant measurement, and no covariates,
  weights or stayer class.
  [`lta()`](https://pak.dynasite.org/latents/reference/lta.md) refuses
  the arguments that request these together with
  `random_intercept = TRUE`.
- An indicator in `categorical` has two categories, counts are Poisson,
  and continuous indicators are uncorrelated within a state.
- [`enumerate_classes()`](https://pak.dynasite.org/latents/reference/enumerate_classes.md)
  does not take the argument; candidate numbers of states are fitted one
  at a time and compared through their `"information_criteria"` tables.
- A continuous indicator with many tied values can attract a state to a
  single value. Fitted with `worried` as a continuous indicator and
  state-specific variances, these data end with a state on the rating 1,
  its variance at the lower bound `min_variance`, and a
  `latents_boundary` warning. An ordinal treatment of such a rating, as
  here, or `variance_model = "equal"` gives a regular solution.
- The fit takes minutes where the LTA takes seconds, because the
  likelihood is integrated numerically for every student.
- The estimator was compared with Latent GOLD and Mplus on simulated and
  real data in the package’s equivalence tests.

## References

Collins, L. M., & Lanza, S. T. (2010). *Latent class and latent
transition analysis*. Wiley.

Hamaker, E. L., Kuiper, R. M., & Grasman, R. P. P. P. (2015). A critique
of the cross-lagged panel model. *Psychological Methods*, 20(1),
102–116. <https://doi.org/10.1037/a0038889>

Muthén, B., & Asparouhov, T. (2022). Latent transition analysis with
random intercepts (RI-LTA). *Psychological Methods*, 27(1), 1–16.
<https://doi.org/10.1037/met0000370>

Neubauer, A. B., & Schmiedek, F. (2024). Approaching academic adjustment
on multiple time scales. *Zeitschrift für Erziehungswissenschaft*,
27(1), 147–168. <https://doi.org/10.1007/s11618-023-01182-8>

Ramaswamy, V., DeSarbo, W. S., Reibstein, D. J., & Robinson, W. T.
(1993). An empirical pooling approach for estimating marketing mix
elasticities with PIMS data. *Marketing Science*, 12, 103–124.

Tikka, S., López-Pernas, S., & Saqr, M. (2025). tna: An R package for
transition network analysis. *Applied Psychological Measurement, 49*(6),
326–328. <https://doi.org/10.1177/01466216251348840>
