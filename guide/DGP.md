# Example data generating process

As an example, suppose we are interested in estimating the effect of large, destructive storms on county-level employment. Storms can exhibit complex dependence across units because a single storm can hit multiple counties at the same time, and some counties that are closer to the coast are more likely to be hit by a storm in any given year.

The package provides `simulate_storms()` to generate a panel dataset with these features. This is the example used in the [README](../README.md):

```r
library(ccvariance)

set.seed(1)
panel <- simulate_storms(n_counties = 40, n_years = 15, tau = -2)
head(panel)
#>   county year           storm hit employment
#> 1      1    1         storm_1   1   48.24893
#> 2      2    1         storm_1   1   50.49931
#> 3      3    1 storm_1;storm_3   1   50.95185
#> 4      4    1         storm_1   1   50.99166
#> 5      5    1         storm_1   1   52.37828
#> 6      6    1         storm_1   1   51.84993
```

Here, `county` and `year` are the group and time units, respectively. The `storm` column gives the names of the large storms that hit each county, `hit` indicates treatment when a county is hit by a storm in that year, and `employment` is the percentage employment rate in that county-year. `tau` is the percentage point effect of county-level employment from being hit by a storm.

## How storms are assigned

Counties are numbered from the coast inland. Each year has five storms by default, and each storm hits a contiguous stretch of counties. Its centre is more likely to be near the coast, and its radius is drawn uniformly from zero to `max_radius`, which defaults to three counties.

A drawn storm has its centre at county $c$ with probability $p_c \propto \exp(-3c / n_{counties})$ and covers every county within its radius, so with $R$ equal to `max_radius` it hits county $i$ with probability

$$
\Pr(\text{storm hits } i) = \sum_{c \,:\, |i - c| \le R} p_c \, \frac{R + 1 - |i - c|}{R + 1}.
$$

A single storm can therefore hit several neighbouring counties. A county can also be hit by several storms in the same year, in which case their names are separated by `;` in the `storm` column. If no storm hits a county-year, `storm` is `NA`. The treatment variable `hit` is one if at least one storm hits, and zero otherwise.

This means that treatment is correlated across counties, and that coastal counties are more likely to be treated. We can change the number of storms per year with `storms_per_year` and the largest storm radius with `max_radius`.

## How employment is generated

Employment follows an additive model:

$$
\text{employment}_{it} = \alpha_i + \gamma_t + \tau\,\text{hit}_{it} + e_{it}.
$$

The county effect $\alpha_i$ rises from the coast inland, following $50 + 20i / n_{counties}$. Coastal counties therefore have lower baseline employment as well as a greater chance of being hit. A simple difference in employment between treated and untreated observations can reflect both the effect of storms and these underlying county differences.

The year effects $\gamma_t$ are independent standard normal draws. The observation-level errors $e_{it}$ are independent normal draws with mean zero and standard deviation `sd`, which defaults to one. The treatment effect is constant across counties and years. In our example, `tau = -2` means that being hit by at least one storm reduces employment by two percentage points, regardless of how many storms hit that year.

## Estimating the treatment effect

The first piece that you would bring is an estimate of the treatment effect of being hit by a large storm on county employment. For example, you may estimate this with a two-way fixed effects model using the `fixest` package:

```r
library(fixest)

fit <- feols(employment ~ hit | county + year, data = panel)
```

The second piece you need to provide is the treatment assignment process so that the package can construct the treatment dependence structure. That is, you need to be able to understand how treatment was assigned across units.

For our storm example, we might assume that any given storm could occur in any year, but would always hit the same counties. This means that storms are exchangeable across years.

```r
des <- cc_design(panel, hit ~ year | storm, unit = "county")
```

This says that the `hit` variable is the treatment whose dependence we need to establish, the treatment is exchangeable across years, and the footprint of the `storm`, which can affect multiple counties, is the underlying driver of any unit-level treatment. Under alternative assignments, the storms keep their footprints and each year keeps the same number of storms.

Now that we've specified the design, `cc_summary(fit, des)` reports the regression's coefficients with CC standard errors, p-values, and confidence sets.

```r
cc_summary(fit, des)
```

For additional details on specifying different designs see [Describing the design](designs.md). For other methods of inputting the treatment design see [Design input](design_input.md).
