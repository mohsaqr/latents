# Argument sweep, latents 1.7.0

1044 cases, 8815 checks.

| module | status | checks |
|---|---|---|
| categorical | agrees | 505 |
| covariates | agrees | 63 |
| discrete | agrees | 379 |
| families | agrees | 1251 |
| gaussian | agrees | 3276 |
| growth | agrees | 171 |
| lta | agrees | 405 |
| plots | agrees | 464 |
| pooling | agrees | 804 |
| postfit | agrees | 327 |
| regression | agrees | 319 |
| twolevel | agrees | 810 |
| growth | disagrees | 1 |
| postfit | disagrees | 1 |
| categorical | known difference | 1 |
| families | no reference | 32 |
| gaussian | no reference | 3 |
| lta | no reference | 3 |

## Disagreements and errors (2)

- `growth` / `refusals` / random effects with a binomial outcome: difference 1 (tolerance 0). no error
- `postfit` / `refusals` / parameter_inference(): an unknown method: difference 1 (tolerance 0). no error
