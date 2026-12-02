# Natural history of a lesion-derived cancer with a delayed onset

A Markov cohort model of a cancer that develops from a precancerous lesion, with
invented parameters and a synthetic calibration target. It follows a cohort from age
20 to age 80 in six-month cycles, with no screening: every cancer is diagnosed when it
gives symptoms.

## States

- **Healthy**: no lesion. The whole cohort starts here at age 20.
- **New lesion**: a lesion in its first two years. In each cycle it can regress to
  healthy, with the regression probability of the current age.
- **Persistent lesion**: a lesion that has not regressed after two years. It no longer
  regresses, and it stays stable for life unless it is committed.
- **Committed lesion**: a persistent lesion committed to become a cancer, with a fixed
  probability of 0.08. It follows a fixed course of eight years through in situ and
  preclinical invasive disease and is then diagnosed.
- **Diagnosed**: a cancer diagnosed after symptoms.
- **Other-cause death**: everyone alive runs the same Gompertz risk of dying of
  something else.

## Parameters

| Parameter | Base value | Meaning |
|---|---|---|
| `p.lesion.regress` | 0.4 in every age group | Annual probability that a new lesion regresses, one value per five-year age group from 30-34 to 75-79. Calibrated. |
| `p.regress.under.30` | 0.6 | The same under age 30. |
| `p.lesion.onset` | 0.04 | Annual probability that a healthy person develops a lesion. |
| `p.persistent.commit` | 0.08 | Probability that a persistent lesion is committed to become a cancer. |
| `years.regression.window` | 2 | Years after onset within which a new lesion can regress. |
| `years.committed.to.diagnosis` | 8 | Years from a committed lesion to the diagnosis of its cancer. |
| `mortality.other.base`, `mortality.other.rate` | 0.0005, 0.085 | Gompertz curve of other-cause mortality from age 20. |
| `cost.diagnosis` | 25,000 | Cost of diagnosing and treating a cancer, in euros. |
| `utility.after.diagnosis` | 0.75 | Utility of a year lived after a diagnosis. |
| `discount` | 0.03 | Discount rate for costs and effects. |

## Calibration

Both schemes calibrate the ten regression probabilities, starting from 0.4 in every
age group, against cancer incidence per 100,000 person-years among those never
diagnosed, in eight age groups from 40-44 to 75-79. The error is the sum of squared
differences between simulated and target incidence; parameter sets that make the
simulation fail get an infinite error.

| Scheme | Constraint |
|---|---|
| `standard` | None. |
| `constrained` | The regression probability does not increase with age. |

The target is synthetic: `data/make_targets.R` runs the model at a known regression
curve, kept in `data/true_parameters.csv`, which falls from 0.578 at 30-34 to 0.28 from
60-64 onwards, and rounds the incidence to 0.01 per 100,000. The curve does not
increase with age, so it is feasible under both schemes, and its error is about
2e-5, from the rounding.

Since a lesion can only regress in its first two years and a committed lesion is
diagnosed eight years later, the incidence of an age group depends mostly on the
regression probability two age groups earlier, and to a lesser extent on that of the
previous age group. The incidence at 40-44 and 45-49 depends on the regression
probabilities at 30-34 to 40-44, the probability at 70-74 reaches only the incidence
at 75-79, and the probability at 75-79 does not affect any target.
