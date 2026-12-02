source('model.R')

get.overview <- function() {
  paste(readLines('overview.md'), collapse = '\n')
}

get.strategies <- function() {
  list(
    list(name = 'no_intervention', display.name = 'No intervention',
         description = 'Natural history only: cancers are diagnosed when they give symptoms.')
  )
}

get.strata <- function() {
  MODEL.STRATA
}

get.model.settings <- function() {
  list(cost.unit = '€', effectiveness.unit = 'QALY')
}

# A parameter with one value per age stratum, as one entry per stratum.
stratified.parameter <- function(name, display.name, values, class) {
  lapply(seq_along(MODEL.STRATA), function(i) {
    list(name = name, display.name = display.name, base.value = values[i],
         stratum = MODEL.STRATA[i], class = class, distribution = 'beta',
         min.value = 0, max.value = 1)
  })
}

probability <- function(name, display.name, base.value, class) {
  list(name = name, display.name = display.name, base.value = base.value,
       class = class, distribution = 'beta', min.value = 0, max.value = 1)
}

duration <- function(name, display.name, base.value, class) {
  list(name = name, display.name = display.name, base.value = base.value,
       class = class, min.value = 0.5, max.value = 30)
}

# Base value of the regression probability in every stratum, which is where
# the calibration starts.
BASE.LESION.REGRESS <- rep(0.4, length(MODEL.STRATA))

MODEL.PARAMETERS <- c(
  stratified.parameter('p.lesion.regress',
                       'Annual probability that a new lesion regresses',
                       BASE.LESION.REGRESS, 'Natural history'),
  list(
    probability('p.regress.under.30',
                'Annual probability that a new lesion regresses, under age 30',
                0.6, 'Natural history'),
    probability('p.lesion.onset',
                'Annual probability that a healthy person develops a lesion',
                0.04, 'Natural history'),
    probability('p.persistent.commit',
                'Probability that a persistent lesion is committed to become a cancer',
                0.08, 'Natural history'),
    duration('years.regression.window',
             'Years after onset within which a new lesion can regress',
             2, 'Natural history'),
    duration('years.committed.to.diagnosis',
             'Years from a committed lesion to the diagnosis of its cancer',
             8, 'Cancer progression'),
    probability('mortality.other.base', 'Annual probability of other-cause death at age 20',
                0.0005, 'General'),
    list(name = 'mortality.other.rate', display.name = 'Gompertz rate of other-cause mortality',
         base.value = 0.085, class = 'General', distribution = 'lognormal', min.value = 0),
    list(name = 'cost.diagnosis', display.name = 'Cost of diagnosing and treating a cancer',
         base.value = 25000, class = 'Costs', distribution = 'gamma',
         min.value = 0, max.value = Inf),
    probability('utility.after.diagnosis', 'Utility of a year lived after a cancer diagnosis',
                0.75, 'Utilities'),
    list(name = 'discount', display.name = 'Discount rate for costs and effects',
         base.value = 0.03, class = 'General', min.value = 0, max.value = 1)
  )
)

get.parameters <- function() {
  MODEL.PARAMETERS
}

# The base values in the shape simulate() expects: a named list, a stratified
# parameter being itself a list named by stratum.
default.parameters <- function() {
  pars <- list()
  for (p in MODEL.PARAMETERS) {
    if (is.null(p$stratum)) {
      pars[[p$name]] <- p$base.value
    } else {
      if (is.null(pars[[p$name]])) pars[[p$name]] <- list()
      pars[[p$name]][[p$stratum]] <- p$base.value
    }
  }
  pars
}

get.model.states <- function() {
  list(
    nodes = data.frame(
      id = c('healthy', 'new.lesion', 'persistent', 'committed', 'diagnosed', 'dead.other'),
      label = c('Healthy', 'New\nlesion', 'Persistent\nlesion', 'Committed\nlesion',
                'Diagnosed', 'Other-cause\ndeath'),
      description = c('No lesion. The whole cohort starts here at age 20.',
                      'A lesion in its first two years, which can regress.',
                      'A lesion that did not regress and will not progress.',
                      'A lesion on its fixed course to a diagnosed cancer.',
                      'Cancer diagnosed after symptoms.', 'Death from other causes.'),
      level = c(1, 2, 3, 3, 4, 5)
    ),
    edges = data.frame(
      from = c('healthy', 'new.lesion', 'new.lesion', 'new.lesion', 'committed'),
      to = c('new.lesion', 'healthy', 'persistent', 'committed', 'diagnosed'),
      label = c('Onset', 'Regression', 'Persistence', 'Commitment', 'Diagnosis'),
      description = c('p.lesion.onset', 'p.lesion.regress', 'years.regression.window',
                      'p.persistent.commit', 'years.committed.to.diagnosis')
    )
  )
}

get.code.sample <- function() {
  list(`model.R` = paste(readLines('model.R'), collapse = '\n'))
}

run.simulation <- function(strategies, pars) {
  simulate(strategies, pars)
}

read.targets <- function(file = 'data/targets.csv') {
  rows <- read.csv(file, stringsAsFactors = FALSE, check.names = FALSE)
  target <- list()
  for (series in unique(rows$series)) {
    block <- rows[rows$series == series, ]
    target[[series]] <- as.list(setNames(block$value, block$label))
  }
  target
}

CALIB.TARGET <- read.targets()
CALIB.PARAMS <- 'p.lesion.regress'

# Sum of squared differences between simulated and target incidence, per
# 100,000 person-years, over the age groups of the target.
calibration.output.error <- function(output, target) {
  target.inc <- unlist(target$`Cancer incidence`)
  sum((output$`Cancer incidence`[names(target.inc)] - target.inc)^2)
}

calibration.error <- function(pars, target) {
  strategy <- 'no_intervention'
  target.inc <- unlist(target$`Cancer incidence`)
  tryCatch({
    simulated <- run.simulation(strategy, pars)$outputs[[strategy]]
    output <- list(`Cancer incidence` = simulated$`Cancer incidence`[names(target.inc)])
    error <- calibration.output.error(output, target)
    if (!is.finite(error)) stop('the simulation gave no usable output')
    list(error = error, output = output)
  }, error = function(e) {
    list(error = Inf,
         output = list(`Cancer incidence` = setNames(rep(NA_real_, length(target.inc)),
                                                     names(target.inc))))
  })
}

initial.guess <- function() {
  unname(unlist(default.parameters()$p.lesion.regress)[MODEL.STRATA])
}

# The initial guess scaled by a uniform factor per value, within [0, 1].
generate.training.dataset <- function(initial_guess, n, ...) {
  variation <- list(...)$variation
  if (is.null(variation)) variation <- 1
  k <- length(initial_guess)
  factors <- matrix(runif(n * k, min = max(0, 1 - variation), max = 1 + variation), nrow = n)
  pmin(pmax(sweep(factors, 2, initial_guess, `*`), 0), 1)
}

# Draws as above, each sorted so that it does not increase with age.
generate.monotone.training.dataset <- function(initial_guess, n, ...) {
  dataset <- generate.training.dataset(initial_guess, n, ...)
  t(apply(dataset, 1, sort, decreasing = TRUE))
}

# The regression probability does not increase with age: every step from one
# stratum to the next is zero or negative, in the c(x) <= 0 convention. A
# partial vector is scored on the steps it already holds, with a padding
# constant so that a single value still has a constraint.
calibration.constraints <- function(x, partial = FALSE) {
  x <- as.numeric(x)
  if (partial) return(c(-1, diff(x)))
  diff(x)
}

calibration.constraints.llm <- function() {
  'The annual probability that a new lesion regresses does not increase with age.'
}

# The regression probability by age group, as the evaluation holds it.
plot.regression <- function(data) {
  if (!requireNamespace('ggplot2', quietly = TRUE)) return(NULL)
  prefix <- 'p.lesion.regress.'
  values <- data[startsWith(names(data), prefix)]
  if (length(values) == 0) return(NULL)
  strata <- sub(prefix, '', names(values), fixed = TRUE)
  df <- data.frame(stratum = factor(strata, levels = MODEL.STRATA),
                   value = as.numeric(values))
  df$text <- sprintf('%s: %.4f', df$stratum, df$value)
  ggplot2::ggplot(df, ggplot2::aes(x = stratum, y = value, group = 1, text = text)) +
    ggplot2::geom_point() +
    ggplot2::geom_line() +
    ggplot2::labs(x = 'Age group', y = 'Annual probability of lesion regression') +
    ggplot2::theme_minimal()
}

get.calibration.schemes <- function() {
  list(
    standard = list(
      description = 'Lesion regression by age group against cancer incidence by age group',
      parameters = CALIB.PARAMS,
      target = CALIB.TARGET,
      strata = MODEL.STRATA,
      initial_guess = initial.guess(),
      error_function = calibration.error,
      output_error = calibration.output.error,
      latent_space_training_set = generate.training.dataset,
      evaluation.plots = list(`Lesion regression by age` = plot.regression)
    ),
    constrained = list(
      description = 'Lesion regression by age group, not increasing with age, against cancer incidence by age group',
      parameters = CALIB.PARAMS,
      target = CALIB.TARGET,
      strata = MODEL.STRATA,
      initial_guess = initial.guess(),
      error_function = calibration.error,
      output_error = calibration.output.error,
      constraints = calibration.constraints,
      constraints_description = calibration.constraints.llm,
      latent_space_training_set = generate.monotone.training.dataset,
      evaluation.plots = list(`Lesion regression by age` = plot.regression)
    )
  )
}
