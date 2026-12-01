# Methods of specifying treatment design

Treatment may arise from complicated assignment processes where units have complicated dependence patterns. This package allows for three ways of inputting the treatment design for the calculation of CC standard errors.

## Exchangeable treatment

Often we may consider that treatment can be exchangeable across some dimension of our panel data. For example, in the example in the [`README`](../README.md), we consider that storms randomly arrive in years, but would affect the same counties. This means that storms are exchangeable across years.

When this is the case, we can use the data itself to calculate the dependency structure of treatment in the panel.

So if our data is a panel of counties by year with the storms that hit them:

```r
head(panel)
#>   county year           storm hit employment
#> 1      1    1         storm_1   1   48.24893
#> 2      2    1         storm_1   1   50.49931
#> 3      3    1 storm_1;storm_3   1   50.95185
#> 4      4    1         storm_1   1   50.99166
#> 5      5    1         storm_1   1   52.37828
#> 6      6    1         storm_1   1   51.84993
```

Then we can specify the design process with the formula:

```r
des <- cc_design(panel, hit ~ year | storm, unit = "county")
```

This says that the `hit` variable is the treatment whose dependence we need to establish, the treatment is exchangeable across years, and the footprint of the `storm`, which can affect multiple counties, is the underlying driver of any unit-level treatment.

With this, the package will calculate the underlying joint probability matrix of treatment over each of the units based on permutations of the observed treatment and design.

For additional details on specifying different exchangeability designs, for example cluster or stratified randomization, see: [Describing the exchangeability design](designs.md)

## Simulated draws

Some treatment may arise from complex assignment processes that can be simulated using knowledge of the underlying treatment assignment process.

For example, hurricanes arise from complex weather systems, but alternative weather patterns and hurricane assignment may be able to be simulated from weather simulator tools.

If you have simulations of the treatment, you can provide a dataset where each row is a draw-group-time triple. For example, if we had a weather simulator for when a storm was to hit a county in a year, over many draws, we could provide the simulated data:

```r
head(draws, 12)
#>    draw county year hit
#> 1     1      1    1   1
#> 2     1      2    1   1
#> 3     1      3    1   0
#> 4     1      4    1   0
#> 5     1      5    1   0
#> 6     1      6    1   0
#> 7     1      1    2   0
#> 8     1      2    2   0
#> 9     1      3    2   1
#> 10    1      4    2   1
#> 11    1      5    2   1
#> 12    1      6    2   0
```

To provide the design as a set of simulated draws, the draws dataframe must have:

- A row for each draw-group-time triple
- A `draw` column, which shows the simulation index
- Columns that match the group and time variable names, in this case `county` and `year`
- A column that matches the treatment variable name, in this case `hit`

Then we can specify the design process with these draws directly:

```r
des <- cc_design(draws = draws, unit = "county", period = "year", treatment = "hit")
```

Then, the package will calculate the underlying joint probability matrix of treatment over each of the units.

## Probability matrix

If you know the underlying joint treatment distribution, then you can provide the package the joint treatment probability matrix $P$ directly.

The joint treatment probability matrix shows the probability of individual treatment on the diagonal, and joint treatment on the off-diagonal:

```r
P
#>      A    B
#> A 0.30 0.15
#> B 0.15 0.20

des <- cc_design(probs = P, unit = "county", treatment = "hit")
```

In this example, County A has a 30% chance of being treated, and there's a 15% chance that A and B are both treated.

`P` needs to be square and symmetric, with matching row and column names, where the names match the group names in the unit variable. It can be provided as either a dense matrix or a `Matrix` object.
