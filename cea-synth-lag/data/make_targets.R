# Writes data/targets.csv, the calibration target of the model, by running it
# at a known set of regression probabilities. Run from the directory of the
# model:
#
#   Rscript data/make_targets.R
#
# The target is synthetic. Every parameter keeps its base value except the
# annual regression probability of a new lesion, which falls from about 0.58 at
# ages 30-34 to 0.28 from ages 60-64 onwards, most of the fall between 40 and
# 54. The incidence it gives is rounded to 0.01 cases per 100,000 person-years.

# The interface reads the target when it is loaded, so the first run needs a
# file to read, even an empty one.
if (!file.exists('data/targets.csv')) writeLines('"series","label","value"', 'data/targets.csv')
source('thalassa_interface.R')

ages <- seq(32, 77, by = 5)
TRUE.REGRESSION <- round(0.28 + 0.30 / (1 + exp((ages - 47) / 3)), 3)
names(TRUE.REGRESSION) <- MODEL.STRATA

pars <- default.parameters()
pars$p.lesion.regress <- as.list(TRUE.REGRESSION)
incidence <- run.simulation('no_intervention', pars)$outputs$no_intervention$`Cancer incidence`
groups <- MODEL.STRATA[3:10]

targets <- data.frame(series = 'Cancer incidence', label = groups,
                      value = round(unname(incidence[groups]), 2))
write.csv(targets, 'data/targets.csv', row.names = FALSE)
write.csv(data.frame(stratum = MODEL.STRATA, p.lesion.regress = unname(TRUE.REGRESSION)),
          'data/true_parameters.csv', row.names = FALSE)
print(targets)
