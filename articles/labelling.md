# Naming and colouring profiles and group classes with the latents R package

[`label_profiles()`](https://pak.dynasite.org/latents/reference/label_profiles.md)
and
[`label_groups()`](https://pak.dynasite.org/latents/reference/label_profiles.md)
give the profiles and the group classes of a fitted model names and,
optionally, colours. The names are for display: the estimates and the
order of the classes do not change.

## Fit and read the numbers

``` r

library(latents)

indicators <- c("browse", "lectures", "forum_read", "forum_post", "attendance")
fit <- multilpa(course_engagement, indicators, "student", n_profiles = 3,
                n_group_classes = 2, n_starts = 4, seed = 1)
fit
#> Two-level latent profile analysis: 3 profiles, 2 group classes
#> 1422 individuals in 106 groups; varying diagonal residual covariance (VVI)
#> Log likelihood: -8364.520143 | AIC: 16799.040 | BIC (groups): 16892.261
#> Converged: TRUE | iterations: 30 | best log likelihood reached by 4 of 4 starts (4 converged)
#> Smallest standardized Gaussian eigenvalue: 0.2 (profiles, profile_1); Gaussian mass: 469.5; weight effective n: 597.6.
#> 
#> Class sizes   profile_1 33.0% (470)   profile_2 40.1% (570)   profile_3 26.9% (383)
#> Group classes group_class_1 32.8% (35)   group_class_2 67.2% (71)
#> 
#> Means
#>   indicator profile_1 profile_2 profile_3
#>      browse     0.376    -0.782     0.704
#>    lectures     0.166    -0.613     0.709
#>  forum_read     0.434    -0.898     0.806
#>  forum_post     0.321    -0.765     0.744
#>  attendance     0.239    -0.946     1.116
#> 
#> Variances and standard errors: get_results(x, "profiles").
#> Every other table: get_results(x, what = ), or get_results(x, "all").
```

Profile 2 is low on every indicator, profile 3 is high, and profile 1
lies between them.

``` r

get_results(fit, "profile_probabilities")
#>   group_class profile probability group_class_probability
#> 1           1       1      0.0843                   0.328
#> 2           1       2      0.8174                   0.328
#> 3           1       3      0.0983                   0.328
#> 4           2       1      0.4493                   0.672
#> 5           2       2      0.1989                   0.672
#> 6           2       3      0.3518                   0.672
```

Group class 1 is mostly profile 2; group class 2 spreads over the three.

## Name them

Names are given in the order of the numbers.

``` r

named <- label_profiles(fit, c("Moderate", "Disengaged", "Engaged"))
named <- label_groups(named, c("Stable low", "Mixed"))
named
#> Two-level latent profile analysis: 3 profiles, 2 group classes
#> 1422 individuals in 106 groups; varying diagonal residual covariance (VVI)
#> Log likelihood: -8364.520143 | AIC: 16799.040 | BIC (groups): 16892.261
#> Converged: TRUE | iterations: 30 | best log likelihood reached by 4 of 4 starts (4 converged)
#> Smallest standardized Gaussian eigenvalue: 0.2 (profiles, Moderate); Gaussian mass: 469.5; weight effective n: 597.6.
#> 
#> Class sizes   Moderate 33.0% (470)   Disengaged 40.1% (570)   Engaged 26.9% (383)
#> Group classes Stable low 32.8% (35)   Mixed 67.2% (71)
#> Names         profile_1 = Moderate, profile_2 = Disengaged, profile_3 = Engaged, group_class_1 = Stable low, group_class_2 = Mixed
#> 
#> Means
#>   indicator Moderate Disengaged Engaged
#>      browse    0.376     -0.782   0.704
#>    lectures    0.166     -0.613   0.709
#>  forum_read    0.434     -0.898   0.806
#>  forum_post    0.321     -0.765   0.744
#>  attendance    0.239     -0.946   1.116
#> 
#> Variances and standard errors: get_results(x, "profiles").
#> Every other table: get_results(x, what = ), or get_results(x, "all").
```

They can also be given by number, in any order:
`label_profiles(fit, c("2" = "Disengaged", "3" = "Engaged", "1" = "Moderate"))`.

Every table shows the names.

``` r

get_results(named, "profile_probabilities")
#>   group_class    profile probability group_class_probability
#> 1  Stable low   Moderate      0.0843                   0.328
#> 2  Stable low Disengaged      0.8174                   0.328
#> 3  Stable low    Engaged      0.0983                   0.328
#> 4       Mixed   Moderate      0.4493                   0.672
#> 5       Mixed Disengaged      0.1989                   0.672
#> 6       Mixed    Engaged      0.3518                   0.672
get_results(named, "classification")
#>         level      class n_modal proportion_modal estimated_n estimated_proportion
#> 1 individuals   Moderate     472            0.332       469.5                0.330
#> 2 individuals Disengaged     570            0.401       569.8                0.401
#> 3 individuals    Engaged     380            0.267       382.6                0.269
#> 4      groups Stable low      35            0.330        34.8                0.328
#> 5      groups      Mixed      71            0.670        71.2                0.672
#>   average_posterior odds_correct_classification
#> 1             0.849                        11.4
#> 2             0.979                        68.9
#> 3             0.851                        15.5
#> 4             0.977                        87.8
#> 5             0.992                        62.1
head(get_results(named, "assignments"))
#>   student course sequence browse lectures forum_read forum_post attendance previous_grade
#> 1       1     23        1   0.73    -0.08       0.30       0.67       0.72           0.54
#> 2       1     19        2   0.68     0.53      -0.02      -0.55       0.70          -0.71
#> 3       1      4        3  -1.51    -0.51      -0.91      -0.80      -0.97           1.98
#> 4       1     18        4   0.64    -1.02      -1.62      -1.20      -1.26          -1.42
#> 5       1     16        5  -0.94    -0.37      -0.71      -0.28      -1.52          -0.67
#> 6       1     29        6  -0.36    -0.46      -0.77      -0.43      -1.34          -0.40
#>   engagement student_type    profile group_class uncertainty posterior_Moderate
#> 1    engaged     wavering    Engaged  Stable low    4.83e-01           4.83e-01
#> 2    engaged     wavering   Moderate  Stable low    3.03e-01           6.97e-01
#> 3 disengaged     wavering Disengaged  Stable low    6.83e-06           6.83e-06
#> 4 disengaged     wavering Disengaged  Stable low    4.27e-06           4.27e-06
#> 5 disengaged     wavering Disengaged  Stable low    2.36e-06           2.36e-06
#> 6 disengaged     wavering Disengaged  Stable low    1.49e-05           1.49e-05
#>   posterior_Disengaged posterior_Engaged
#> 1             0.000301          5.17e-01
#> 2             0.011655          2.91e-01
#> 3             0.999993          8.87e-11
#> 4             0.999996          3.09e-11
#> 5             0.999998          1.53e-11
#> 6             0.999985          2.50e-10
```

On a named fit these columns hold text, so a comparison is written
`profile == "Engaged"`.

## Colour them

Without colours, profiles are coloured by size from the Okabe-Ito
palette and group classes from a separate palette, so a group class
never has the colour of a profile. `colours` fixes the colour of each
profile in every plot.

``` r

named <- label_profiles(named, colours = c("#E69F00", "#D55E00", "#009E73"))
```

``` r

plot_profiles(named)
```

![](labelling_files/figure-html/plot-profiles-1.png)

``` r

plot(named, what = "probabilities")
```

![](labelling_files/figure-html/plot-prevalence-1.png)

``` r

plot_avepp(named)
```

![](labelling_files/figure-html/plot-avepp-1.png)![](labelling_files/figure-html/plot-avepp-2.png)

## Where the names appear

In every table and plot of the fit, and in
[`summary()`](https://rdrr.io/r/base/summary.html),
[`diagnostics()`](https://pak.dynasite.org/latents/reference/diagnostics.md),
[`descriptives()`](https://pak.dynasite.org/latents/reference/descriptives.md),
[`predict()`](https://rdrr.io/r/stats/predict.html),
[`three_step()`](https://pak.dynasite.org/latents/reference/three_step.md),
[`r3step()`](https://pak.dynasite.org/latents/reference/r3step.md),
[`parameter_inference()`](https://pak.dynasite.org/latents/reference/parameter_inference.md)
and, for a transition model,
[`get_tna()`](https://pak.dynasite.org/latents/reference/get_tna.md).

``` r

head(parameter_inference(named))
#>         level    outcome       term parameter estimate standard_error statistic   p_value
#> 1 measurement   Moderate     browse      mean    0.376         0.0460      8.18  2.93e-16
#> 2 measurement   Moderate   lectures      mean    0.166         0.0564      2.94  3.23e-03
#> 3 measurement   Moderate forum_read      mean    0.434         0.0443      9.78  1.37e-22
#> 4 measurement   Moderate forum_post      mean    0.321         0.0536      5.99  2.07e-09
#> 5 measurement   Moderate attendance      mean    0.239         0.0486      4.93  8.30e-07
#> 6 measurement Disengaged     browse      mean   -0.782         0.0315    -24.87 1.57e-136
#>   p_adjusted conf_low conf_high
#> 1   2.93e-16   0.2857     0.466
#> 2   3.23e-03   0.0555     0.276
#> 3   1.37e-22   0.3467     0.520
#> 4   2.07e-09   0.2162     0.426
#> 5   8.30e-07   0.1442     0.335
#> 6  1.57e-136  -0.8439    -0.721
```

``` r

descriptives(named, by = "profile")
#>       profile   variable   n n_missing   mean    sd   min  max n_distinct n_groups sd_within
#> 1    Moderate     browse 472         0  0.370 0.781 -2.31 2.44        238       94     0.773
#> 2    Moderate   lectures 472         0  0.130 0.865 -2.13 2.20        250       94     0.872
#> 3    Moderate forum_read 472         0  0.425 0.660 -1.58 2.52        211       94     0.660
#> 4    Moderate forum_post 472         0  0.308 0.846 -2.16 3.10        251       94     0.852
#> 5    Moderate attendance 472         0  0.200 0.388 -1.03 1.21        150       94     0.396
#> 6  Disengaged     browse 570         0 -0.791 0.719 -3.14 1.52        252       93     0.721
#> 7  Disengaged   lectures 570         0 -0.609 0.730 -2.91 1.43        246       93     0.724
#> 8  Disengaged forum_read 570         0 -0.905 0.587 -2.73 1.15        218       93     0.592
#> 9  Disengaged forum_post 570         0 -0.766 0.645 -2.61 1.59        224       93     0.645
#> 10 Disengaged attendance 570         0 -0.949 0.596 -2.45 0.83        226       93     0.600
#> 11    Engaged     browse 380         0  0.727 0.700 -1.63 2.49        201       92     0.685
#> 12    Engaged   lectures 380         0  0.752 0.889 -1.70 3.22        214       92     0.861
#> 13    Engaged forum_read 380         0  0.831 0.679 -1.21 2.81        197       92     0.688
#> 14    Engaged forum_post 380         0  0.766 0.752 -1.59 3.10        211       92     0.768
#> 15    Engaged attendance 380         0  1.176 0.394  0.09 2.41        145       92     0.395
#>    sd_between      icc
#> 1       0.404  0.02044
#> 2       0.498 -0.01582
#> 3       0.344 -0.00142
#> 4       0.446 -0.01296
#> 5       0.201 -0.04456
#> 6       0.390 -0.00526
#> 7       0.409  0.01638
#> 8       0.305 -0.02033
#> 9       0.355 -0.00156
#> 10      0.311 -0.01205
#> 11      0.406  0.04415
#> 12      0.586  0.06161
#> 13      0.372 -0.02580
#> 14      0.386 -0.04331
#> 15      0.241 -0.00204
```

[`align_labels()`](https://pak.dynasite.org/latents/reference/align_labels.md)
moves the names with the classes when it reorders them.

## Where the numbers stay

[`coef()`](https://rdrr.io/r/stats/coef.html),
[`vcov()`](https://rdrr.io/r/stats/vcov.html) and
[`confint()`](https://rdrr.io/r/stats/confint.html) keep the numbered
parameter names (`profile_1`). A new fit, from
[`update()`](https://rdrr.io/r/stats/update.html), an enumeration or a
bootstrap, is not named: name a solution after reading it.
