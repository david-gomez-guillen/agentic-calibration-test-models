# A Markov cohort model of a cancer that grows out of a precancerous lesion.
#
#   Cycle:    six months
#   Horizon:  from age 20 to age 80
#   Strategy: natural history only, cancers are diagnosed when they give symptoms
#
# A healthy person can develop a lesion. A new lesion either clears or becomes
# persistent within its first two years: in each cycle of that window it
# regresses with the regression probability of the current age, and a lesion
# that has not regressed by the end of the window no longer regresses. A
# persistent lesion either stays stable for life or, with a fixed probability,
# is committed to become a cancer. A committed lesion follows a fixed course of
# eight years through in situ and preclinical invasive disease, after which the
# cancer gives symptoms and is diagnosed. Everyone alive runs the same risk of
# dying of other causes.
#
# The file reads top to bottom: the states and age groups, the transition
# probabilities, simulate.cohort(), which runs them, and the outputs the
# calibration compares with data.


# ---- States and age groups ----------------------------------------------------

MODEL.AGE.START <- 20
MODEL.AGE.END <- 80
CYCLES.PER.YEAR <- 2
MODEL.CYCLE.AGES <- seq(MODEL.AGE.START, MODEL.AGE.END - 1 / CYCLES.PER.YEAR,
                        by = 1 / CYCLES.PER.YEAR)

# The age strata of the regression probability, as the years of age each holds.
# Below age 30 the regression probability takes a single value of its own.
MODEL.STRATA.AGES <- lapply(seq(30, 75, by = 5), function(a) a:(a + 4))
names(MODEL.STRATA.AGES) <- sapply(MODEL.STRATA.AGES, function(a) paste0(a[1], '-', a[5]))
MODEL.STRATA <- names(MODEL.STRATA.AGES)

# The age groups cancer incidence is reported at.
INCIDENCE.GROUPS <- MODEL.STRATA.AGES

MODEL.STATES <- c('healthy', 'new.lesion', 'persistent', 'committed', 'diagnosed', 'dead.other')

# Everyone never diagnosed with cancer, over whom incidence is measured.
AT.RISK <- c('healthy', 'new.lesion', 'persistent', 'committed')


# ---- Transition probabilities ---------------------------------------------------

# An annual probability as the probability over one cycle.
per.cycle <- function(p.annual) {
  1 - (1 - p.annual)^(1 / CYCLES.PER.YEAR)
}

# Annual probability of dying of something other than this cancer: a Gompertz
# curve, taken from life tables rather than calibrated.
other.cause.mortality <- function(age, base, rate) {
  pmin(1, base * exp(rate * (age - MODEL.AGE.START)))
}

# The annual regression probability of a new lesion at each cycle: the value of
# the stratum holding that age, or the value for under 30.
regression.by.age <- function(by.stratum, under.30) {
  by.stratum <- unlist(by.stratum)
  sapply(floor(MODEL.CYCLE.AGES), function(age) {
    if (age < 30) return(as.numeric(under.30))
    for (stratum in MODEL.STRATA)
      if (age %in% MODEL.STRATA.AGES[[stratum]]) return(as.numeric(by.stratum[[stratum]]))
    NA_real_
  })
}

# The probabilities of every transition over one cycle, one value per cycle,
# and the lengths, in cycles, of the two fixed-duration courses.
transition.probabilities <- function(p) {
  n <- length(MODEL.CYCLE.AGES)
  list(
    onset = rep(per.cycle(unlist(p$p.lesion.onset)), n),
    regress = per.cycle(regression.by.age(p$p.lesion.regress, p$p.regress.under.30)),
    commit = as.numeric(unlist(p$p.persistent.commit)),
    death.other = per.cycle(other.cause.mortality(MODEL.CYCLE.AGES,
                                                  unlist(p$mortality.other.base),
                                                  unlist(p$mortality.other.rate))),
    window = round(CYCLES.PER.YEAR * unlist(p$years.regression.window)),
    course = round(CYCLES.PER.YEAR * unlist(p$years.committed.to.diagnosis))
  )
}


# ---- The cohort ---------------------------------------------------------------

# Runs the cohort from age 20 to 80. Returns, for each cycle, the share of the
# cohort in each state at its start and the cancers diagnosed during it.
#
# A new lesion is tracked by the number of cycles it has lasted, and a committed
# lesion by the number of cycles it has been on its course: `new.lesion[d]` is
# the share of the cohort with a lesion in its d-th cycle, and `committed[k]`
# the share with a committed lesion in the k-th cycle of its course.
simulate.cohort <- function(p) {
  tp <- transition.probabilities(p)
  probs <- unlist(tp[c('onset', 'regress', 'commit', 'death.other')])
  if (any(!is.finite(probs)) || any(probs < 0) || any(probs > 1))
    stop('every transition probability must lie in [0, 1]')
  if (tp$window < 1 || tp$course < 1)
    stop('the regression window and the course to diagnosis must last a cycle or more')

  n <- length(MODEL.CYCLE.AGES)
  trace <- matrix(0, nrow = n, ncol = length(MODEL.STATES),
                  dimnames = list(MODEL.CYCLE.AGES, MODEL.STATES))
  diagnosed.now <- numeric(n)

  healthy <- 1
  new.lesion <- numeric(tp$window)
  persistent <- 0
  committed <- numeric(tp$course)
  diagnosed <- 0
  dead <- 0
  for (i in seq_len(n)) {
    trace[i, ] <- c(healthy, sum(new.lesion), persistent, sum(committed), diagnosed, dead)
    alive <- 1 - tp$death.other[i]

    onset <- healthy * tp$onset[i]
    regress <- new.lesion * tp$regress[i]
    remaining <- new.lesion - regress
    # The lesions that reach the end of the window without regressing become
    # persistent, and some of those are committed to become a cancer.
    ends.window <- remaining[tp$window]
    found <- committed[tp$course]

    new.lesion <- c(onset, remaining[-tp$window])
    committed <- c(ends.window * tp$commit, committed[-tp$course])
    healthy <- healthy - onset + sum(regress)
    persistent <- persistent + ends.window * (1 - tp$commit)
    diagnosed <- diagnosed + found
    diagnosed.now[i] <- alive * found

    living <- healthy + sum(new.lesion) + persistent + sum(committed) + diagnosed
    dead <- dead + (1 - alive) * living
    healthy <- alive * healthy
    new.lesion <- alive * new.lesion
    persistent <- alive * persistent
    committed <- alive * committed
    diagnosed <- alive * diagnosed
  }
  list(trace = trace, diagnosed = diagnosed.now)
}


# ---- Outputs ------------------------------------------------------------------

# What the calibration compares with data:
#   Cancer incidence:  diagnoses per 100,000 person-years among those never
#                      diagnosed, by age group
cohort.outputs <- function(cohort) {
  ages <- floor(MODEL.CYCLE.AGES)
  person.years <- rowSums(cohort$trace[, AT.RISK, drop = FALSE]) / CYCLES.PER.YEAR
  incidence <- sapply(INCIDENCE.GROUPS, function(group)
    1e5 * sum(cohort$diagnosed[ages %in% group]) / sum(person.years[ages %in% group]))
  list(`Cancer incidence` = incidence)
}

# Costs and QALYs of the cohort, discounted, for the cost-effectiveness tabs: a
# cost for every diagnosis and a lower utility for every year lived after one.
cohort.summary <- function(cohort, p) {
  years <- MODEL.CYCLE.AGES - MODEL.AGE.START
  discount <- (1 + unlist(p$discount))^-years
  undiagnosed <- rowSums(cohort$trace[, AT.RISK, drop = FALSE])
  qalys <- (undiagnosed + unlist(p$utility.after.diagnosis) * cohort$trace[, 'diagnosed']) /
    CYCLES.PER.YEAR
  c(C = sum(discount * cohort$diagnosed * unlist(p$cost.diagnosis)), E = sum(discount * qalys))
}

# Runs the cohort once for each strategy. There is only natural history to
# simulate, so every strategy gives the same results.
simulate <- function(strategies, p) {
  cohort <- simulate.cohort(p)
  outputs <- cohort.outputs(cohort)
  totals <- cohort.summary(cohort, p)
  summary <- data.frame(strategy = strategies, C = unname(totals[['C']]),
                        E = unname(totals[['E']]))
  list(summary = summary,
       outputs = setNames(rep(list(outputs), length(strategies)), strategies),
       cohort = cohort)
}
