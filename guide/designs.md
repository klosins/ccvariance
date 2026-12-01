# Exchangeable treatment design

When providing `ccvariance` the treatment design under the assumption of exchangeability, there are many ways treatment could be exchanged across time, across groups and within blocks. The following sets out how to specify the exchangeability formula for each of these exchangeability assumptions.

The examples below use a school trial, with one row per student (`id`) per `year`, where students are within a hierarchy of school district, school, and class block. We are interested in the treatment (`d`) on test scores.

```r
head(trial, 12)
#>    id district school   block year school_year d score
#> 1   1    North      1 grade_1 2001      1_2001 1    59
#> 2   1    North      1 grade_1 2002      1_2002 0    53
#> 3   2    North      1 grade_2 2001      1_2001 1    65
#> 4   2    North      1 grade_2 2002      1_2002 0    71
#> 5   3    North      1 grade_3 2001      1_2001 1    57
#> 6   3    North      1 grade_3 2002      1_2002 0    50
#> 7   4    North      1 grade_4 2001      1_2001 1    77
#> 8   4    North      1 grade_4 2002      1_2002 0    61
#> 9   5    North      2 grade_1 2001      2_2001 0    63
#> 10  5    North      2 grade_1 2002      2_2002 1    78
#> 11  6    North      2 grade_2 2001      2_2001 0    53
#> 12  6    North      2 grade_2 2002      2_2002 1    59
```

Each school is treated in one of the years, and `school_year` is the school in a given year.

Under exchangeability, `cc_design()` takes a statement showing how alternative treatment assignments could have happened.

The following table has the design type and the general form of how to specify the design:

| Design                        | Formula                         |
| ----------------------------- | ------------------------------- |
| Complete randomization        | `d ~ 1`                       |
| Stratified or matched pairs   | `d ~ 1`, `within = "block"` |
| Cluster randomization         | `d ~ 1 \| school_year`         |
| Footprints shuffled over time | `d ~ year \| school`           |

## Formula components

The formula takes the form `treatment ~ across | together`. The variable on the left is the binary treatment whose dependence across units we need to establish.

The `across` part specifies thee variable over which the treatment is exchangeable. For example, `d ~ 1` allows treatment to be shuffled across units and time without restriction, while specifying `d ~ year` says that treatment is exchangeable across years.

The `together` part specifies what moves as one piece when treatment is reassigned. For example, if all students in a school are treated together, we use the school to describe this dependence, for example `d ~ 1 | school`.

We can also provide the `within` argument to restrict treatment assignment to within each stratum. For example, `within = "district"` says that treatment can be exchanged only within a school district.

## Complete randomisation

In this example, we assume that treatment could have been assigned to any student-year in the data. The observed treatment labels are shuffled across rows, while keeping the total number of treated student-years the same.

```r
des <- cc_design(data = trial, formula = d ~ 1, unit = "id", period = "year")
```

## Stratified treatment

If treatment was assigned within blocks, we can use `within` to describe this restriction. In our example, treatment is shuffled within each class block, while keeping the number treated in each block the same. Treatment assignments in different blocks are independent of one another.

```r
des <- cc_design(data = trial, formula = d ~ 1, within = "block", unit = "id", period = "year")
```

## Cluster randomisation

In this example, we assume that every student in a school is treated together in a given year. Treatment is shuffled across school-years, so each school-year is a component of the treatment design. In the second call, we also restrict this shuffle to school-years within the same district.

```r
des <- cc_design(data = trial, formula = d ~ 1 | school_year, unit = "id", period = "year")
des <- cc_design(data = trial, formula = d ~ 1 | school_year, within = "district", unit = "id", period = "year")
```

Because students in a school-year are treated together, they must all have the same treatment value. When using `within`, each school-year must also belong to a single stratum.

## Footprints are fixed over time

For our school example, we might assume that each school could have been treated in any year, but would always treat the same students. The students are the school's footprint, and they are all treated in the same year.

```r
des <- cc_design(trial, d ~ year | school, unit = "id")
```

Under this design, we shuffle the year in which each school is treated, while keeping the number of treated schools in each year the same. Students must stay in the same school, and each school must be treated in a single year.
