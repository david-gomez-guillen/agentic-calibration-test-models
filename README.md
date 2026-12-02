# Synthetic calibration problems for disease simulation models

Four simulation models of the natural history of cancer, each with a synthetic
calibration target and one or more calibration schemes. The models use invented
parameter values and their targets were generated from the models themselves, so
they can be shared freely and a calibration result can be checked against a known
answer. Each one presents a different difficulty for a calibration method: Monte
Carlo noise, a narrow valley of good fits, a high-dimensional parameter space, or
a delay between the parameters and the targets they affect.

These four problems are used in the article *Agentic Calibration of Grey-Box
Simulation Models Using Large Language Models*, by David Gómez-Guillén, Mireia
Díaz, Josep Lluis Arcos and Jesús Cerquides: in its Supplementary Note 10, the lag
model, and in Supplementary Note 11, the constrained schemes of all four.

## The problems

| Folder | Name in the article | Calibrated values | Targets | Constraints of the `constrained` scheme |
|---|---|---|---|---|
| [`cea-synth-noisy`](cea-synth-noisy) | Noisy | 16 | 16 | 4 linear |
| [`cea-valley`](cea-valley) | Valley | 21 | 18 | 19 linear |
| [`cea-synth-highdim`](cea-synth-highdim) | Highdim | 60 | 24 | 50 linear |
| [`cea-synth-lag`](cea-synth-lag) | Lag | 10 | 8 | 9 linear |

**Noisy.** A cancer develops from a precancerous lesion through a preclinical
stage. The model calibrates the onset, regression and progression of lesions and
the probability that a preclinical cancer causes symptoms, in four age groups,
against clinical incidence, lesion prevalence, preclinical cancer prevalence and
lesion persistence. Its outputs are Monte Carlo estimates, so two evaluations of
the same parameters give slightly different results unless the random state is
the same. In the constrained scheme, regression plus progression must be at most
0.18 in every age group. In the article, a run on this model is scored by the
error, without noise, of the point it reports as best.

**Valley.** Cancer arises through a slow pathway of low- and high-grade lesions or
through a fast one. The model calibrates the onset of low-grade lesions, the onset
of fast-pathway lesions and the progression of high-grade lesions, each in seven
ten-year age groups, against cancer incidence, lesion prevalence and the share of
cancers diagnosed at an advanced stage, each in six age groups. Since only the
late-stage share separates the two pathways, the good fits lie in a thin valley
with several local minima. In the constrained scheme each parameter must be
non-decreasing with age and total fast-pathway onset must be at most 35% of
low-grade onset.

**Highdim.** A cancer caused by a sexually acquired infection, followed in two
cohorts, women and men. The model calibrates five transitions of the natural
history in each of twelve strata, sex by six age groups, against cancer incidence
and lesion prevalence by sex and age group. In the constrained scheme,
neighbouring age groups of the same sex may differ by at most a step proper to
each transition. A third scheme, `failures`, removes the correction that keeps
exit probabilities below 1, so that some parameter sets make the simulation fail.

**Lag.** A lesion can regress only in its first two years, and a lesion committed
to become a cancer is diagnosed eight years later. The model calibrates the
regression probability in ten five-year age groups, from 30-34 to 75-79, against
cancer incidence in eight, from 40-44 to 75-79. Each target therefore depends
mostly on the parameter of an earlier age group, a relation written only in the
model code, and the last parameter affects no target at all. In the constrained
scheme the regression probability must not increase with age. The true parameters
are in [`cea-synth-lag/data/true_parameters.csv`](cea-synth-lag/data/true_parameters.csv).

Each folder's `overview.md` describes its model, parameters, targets, error
function and schemes in full.

## Layout of each problem

| File | Contents |
|---|---|
| `model.R` | The simulation model. |
| `thalassa_interface.R` | Parameters, strata, strategies, calibration targets, error function, constraints and calibration schemes, exposed through `get.*()` functions. It sources `model.R`. |
| `overview.md` | Description of the model and the calibration problem, also returned by `get.overview()`. |
| `data/` | Calibration targets and, for the lag model, the script that generates them and the true parameters. The valley model keeps its targets in `thalassa_interface.R`. |

## Citation

If you use these problems, please cite the article above.
