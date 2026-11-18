# Describing the design as a formula

[Overall explanation that treatment design specifies how treatment is allocated across units]

- `cc_design()` takes a statement of which treatment assignments could have happene
- Lot of different ways that a treatment assignment could occur
- The following table has the design type and the general form of how to specify the design

| Design | Call | 
|---|---|---|
| Complete randomisation | `d ~ 1` | 
| Stratified or matched pairs | `d ~ 1`, `within = "block"` | 
| Cluster randomisation | `d ~ 1 \| school` | 
| Footprints shuffled over time | `hit ~ year \| storm` | 

## Formula components

- `treatment ~ across | together`
- Left hand variable is the 0/1 treatment column.
- `across`: over what variable is the treatment exchangeable. `1` for unrestricted, a period column for time, etc
- `together`: what moves as one piece, eg, treatment of a storm, treatment of a school
- `within`: an argument. Restricts the shuffle to inside each stratum.

## Complete randomisation

```r
des <- cc_design(trial, d ~ 1, unit = "id")
```

- Observed treatment labels shuffled across rows
- Number treated held at its observed value


## Stratified and matched pairs

```r
des <- cc_design(trial, d ~ 1, within = "block", unit = "id")
```

- Treatment is shuffled inside each block. Number treated per block held fixed.
- Blocks independent of each other
- Matched pairs are blocks of two with one treated - with each pair as a component
- A block that is all treated or all untreated has no variation. Its rows are held fixed.

## Cluster randomisation

```r
des <- cc_design(trial, d ~ 1 | school, unit = "id")
des <- cc_design(trial, d ~ 1 | school, within = "district", unit = "id")
```

- Treatment shuffled across schools, with every row of a school treated together.
- Each school is a component
- Error if treatment varies inside a school, or a school spans two strata
