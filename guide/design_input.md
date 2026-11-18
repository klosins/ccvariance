# Methods of specifying treatment design

- Treatment may arise from complicated assignment processes

## Treatment shuffled over units

- Useful for when treatment assignment process has a closed form formula

```r
des <- cc_design(panel, hit ~ year | storm, unit = "county")
```

- Each storm has a fixed footprint: the counties it hit in the data.
- The year each storm struck is shuffled. Every year keeps its number of storms.
- A county-year is hit when a storm landing in that year covers the county.
- Conditions on the observed footprints. A storm cannot move to different counties.
- `storm` is `NA` for county-years not hit. Several storms on one county-year separated by `;`.
- Each storm must sit in a single year.

## Simulated draws

- Some treatment may arise from complex assignment processes and alternative treatment assignments  may be able to be simulated
- For example, hurricanes arise from complex weather systems, but alternative weather patterns and hurricane assignment may be able to be simulated from weather simulators
- For purposes where you have simulations of the treatment, which shows for a number of simulated treatment paths, the treatment assignment for each unit

- [Show example of simulated draws]
- Then can specify the design process with these draws directly

```r
des <- cc_design(draws = draws, unit = "county", period = "year", treatment = "hit")
```


## Probability matrix

- Useful for when treatment assignment has a known underlying distribution
- Specify the joint treatment probability matrix $P$
- [Show example of treatment matrix]

```r
des <- cc_design(probs = P, unit = "county", period = "year", treatment = "hit")
```

- `P` is square and symmetric. Diagonal is the probability each unit-period is treated, off-diagonal is the joint probability
- Row and column names are `unit:period`, or just the unit with no period
- Dense matrix or a `Matrix` object
