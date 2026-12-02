# cea-synth-lag

A synthetic calibration problem built on a Markov cohort cost-effectiveness model
of a cancer that develops from a precancerous lesion. The parameters are invented
and the calibration target is generated from the model itself at a known parameter
set, so a calibration's result can be checked against the true answer.

The defining feature of this problem is the **lag** between the calibrated
parameters and the target: a lesion can only regress in its first two years, and a
committed lesion takes eight years to be diagnosed. Each age group's cancer incidence
therefore depends mostly on the regression probability two age groups earlier, so
some parameters are only weakly identified and the last one is not identified at all.

## The model

A cohort is followed from age 20 to 80 in six-month cycles, with no screening: every
cancer is diagnosed when it gives symptoms.

```
Healthy ──onset──▶ New lesion ──(2 years, no regression)──┬──(p = 0.92)──▶ Persistent lesion (stable)
   ▲                   │                                  │
   └───regression──────┘                                  └──(p = 0.08)──▶ Committed lesion
                                                                                 │ 8 years
                                                                                 ▼
                                                                             Diagnosed

Everyone alive can also die of other causes (Gompertz mortality).
```

| State | Description |
|---|---|
| Healthy | No lesion. The whole cohort starts here at age 20. |
| New lesion | A lesion in its first two years; it can regress to healthy with the regression probability of the current age. |
| Persistent lesion | A lesion that did not regress within two years. It no longer regresses and stays stable unless committed. |
| Committed lesion | A persistent lesion committed to become a cancer, on a fixed eight-year course to diagnosis. |
| Diagnosed | A cancer diagnosed after symptoms. |
| Other-cause death | Death from any other cause. |

The model reports cancer incidence per 100,000 person-years (among those never
diagnosed) by five-year age group, plus discounted costs (€) and QALYs. See
[`overview.md`](overview.md) for the full list of parameters and their base values.

## Calibration problem

- **Calibrated parameters:** `p.lesion.regress`, the annual probability that a new
  lesion regresses, one value per five-year age group from 30-34 to 75-79 (ten
  values). All start at 0.4.
- **Target:** cancer incidence per 100,000 person-years in eight age groups, from
  40-44 to 75-79 ([`data/targets.csv`](data/targets.csv)).
- **Error:** sum of squared differences between simulated and target incidence.
  Parameter sets that make the simulation fail get an infinite error.

Two calibration schemes are defined:

| Scheme | Constraint |
|---|---|
| `standard` | None. |
| `constrained` | The regression probability does not increase with age. |

### Ground truth

The target was produced by running the model with the regression curve in
[`data/true_parameters.csv`](data/true_parameters.csv), which falls from 0.578 at
30-34 to 0.28 from 60-64 onwards, and rounding incidence to 0.01 per 100,000. The
true curve is non-increasing, so it is feasible under both schemes; its error
against the rounded target is about 2e-5.

### Identifiability

Because of the two-year regression window and the eight-year course to diagnosis:

- the incidence at 40-44 and 45-49 depends on the regression probabilities at 30-34
  to 40-44;
- the probability at 70-74 only reaches the incidence at 75-79;
- the probability at 75-79 does not affect any target.

## Repository layout

| File | Contents |
|---|---|
| [`model.R`](model.R) | The cohort model: states, transition probabilities, `simulate.cohort()`, and the outputs compared with data. |
| [`thalassa_interface.R`](thalassa_interface.R) | Parameters, strategies, model diagram, calibration target, error function, constraints and calibration schemes, exposed through the `get.*()` interface functions. |
| [`overview.md`](overview.md) | A description of the model and calibration problem, returned by `get.overview()`. |
| [`data/make_targets.R`](data/make_targets.R) | Regenerates the synthetic target and the true parameters. |
| [`data/targets.csv`](data/targets.csv) | Calibration target: cancer incidence by age group. |
| [`data/true_parameters.csv`](data/true_parameters.csv) | The regression probabilities that generated the target. |
