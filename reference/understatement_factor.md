# Pooled-variance understatement factor for a two-group contrast

The true variance of a difference in group means divided by the variance
a pooled analysis reports: \$\$R = \frac{r / n_1 + 1 / n_0}{s^2\_{pool}
(1 / n_1 + 1 / n_0)}, \quad s^2\_{pool} = \frac{(n_1 - 1) r + (n_0 -
1)}{n_1 + n_0 - 2},\$\$ where \\r\\ is the case/control variance ratio.
\\R \> 1\\ means pooled standard errors are too small. \\R = 1\\
whenever the groups have equal sizes.

## Usage

``` r
understatement_factor(ratio, n_case, n_control)
```

## Arguments

- ratio:

  Case/control variance ratio.

- n_case, n_control:

  Group sizes.

## Value

The factor, a single number.

## Examples

``` r
understatement_factor(4, 6, 14)
#> [1] 1.690909
understatement_factor(4, 10, 10)
#> [1] 1
```
