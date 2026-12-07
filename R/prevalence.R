INCIDENCE_MARGIN <- 1.5
MIN_INCIDENCE <- 10

#' Estimate point prevalence at one or more index dates.
#'
#' Point prevalence at one or more index dates is estimated using contributions
#' from available registry data and Monte Carlo simulations of the incidence and
#' survival processes, following Crouch et al. (2014) (see References).
#'
#' The \code{index} argument accepts one date or a vector of dates. Dates are
#' parsed, deduplicated, and sorted chronologically. The
#' \code{num_years_to_estimate} argument specifies how many years before each
#' index date contribute to the prevalence estimate. Prevalence is estimated
#' for every combination of index date and estimation period. Observed registry
#' cases are counted where available, and incident cases before the registry
#' start are supplied by Monte Carlo simulation.
#'
#' When simulation is required, each bootstrap iteration fits the incidence and
#' survival models once and draws one incident population spanning from the
#' earliest index date minus the longest period in
#' \code{num_years_to_estimate} through the latest index date. Each simulated
#' individual is assigned one random threshold, \eqn{xi_i \sim U(0, 1)}, drawn
#' uniformly between 0 and 1 and retained across all index dates. The individual
#' is classified as alive at an index date when \eqn{xi_i} is no greater than
#' their predicted survival probability at that date. This shared-threshold
#' construction extends the single-index simulation of Crouch et al. (2014) and
#' produces temporally consistent survival indicators across the ordered dates.
#'
#' Prevalence arises from two stochastic processes: incidence and survival.
#' This is reflected in the function arguments by multiple options for
#' each of these processes.
#'
#' The incidence process is specified by an object
#' that has an associated \code{draw_incident_population} method, which produces the new
#' incident population. The default implementation is a homogeneous Poisson process,
#' whereby interarrival times are distributed according to an exponential distribution.
#' The \code{inc_formula} argument specifies the nature of this process, see the
#' description for more details. See the vignette for guidance on providing a custom incidence
#' object.
#'
#' The survival process is characterised by a method \code{predict_survival_probability},
#' that estimates the probability of a given individual being alive at the index date.
#' The default object is a parametric distribution with the functional form being specified
#' in \code{surv_formula} and distribution given in \code{dist}. See the vignette for guidance
#' on providing a custom survival model.
#'
#' @param index A single date or vector of dates at which to estimate point
#'   prevalence. Dates may be supplied as character values in \code{YYYYMMDD} or
#'   \code{YYYY-MM-DD} format, or as an R \code{Date} vector created, for
#'   example, with \code{as.Date(c("2011-01-01", "2012-01-01"))}. Dates are
#'   deduplicated and sorted chronologically before estimation; any unparseable
#'   value produces an error.
#' @param data A data frame containing the columns referenced by the incidence
#'   and survival models and by the column-name arguments.
#' @param num_years_to_estimate Number of years preceding each index date during
#'   which incident cases are included in the prevalence estimate. For example,
#'   a value of 5 includes cases incident during the five years preceding each
#'   index date. Multiple estimation periods can be supplied in a vector and are
#'   evaluated for every normalized index date. The part of an estimation period
#'   before the registry start is supplied by simulation.
#' @param inc_formula A formula specifying the columns used in the incidence process.
#'     The LHS should be the name of the column holding the incident dates,
#'     with the RHS specifying any variables that should be stratified by, or 1 if no
#'     stratification. For example, with the supplied \code{prevsim} data set, it could
#'     be used as follows:
#'
#'     \code{entrydate ~ 1} for a non-stratified process.
#'     \code{entrydate ~ sex} for a process that will stratify incidence by sex.
#'
#' @param inc_model An object that has a \code{draw_incident_population}
#'     method. See the vignette for further guidance.
#' @param surv_formula A survival-model formula accepted by
#'   \code{flexsurvreg}, specified as \code{Surv(time, status) ~ predictors}.
#' @param dist The distribution used by the default parametric survival model:
#'   \code{"exponential"}, \code{"weibull"}, or \code{"lognormal"}.
#' @param surv_model An object that has a \code{predict_survival_probability}
#'     method. See the vignette for further guidance.
#' @param registry_start_date The starting date of the registry. If not supplied
#'   then defaults to the earliest incidence date in the supplied data set.
#' @param death_column A string providing the name of the column which holds the death
#'     date information. If not provided then prevalence cannot be counted and estimates
#'     will be solely derived from simulation.
#' @param incident_column A string providing the name of the column which holds the diagnosis
#'     date. If not provided either in this argument or in \code{inc_formula},
#'     then prevalence cannot be counted and estimates will be solely derived from simulation.
#' @param age_column A string providing the name of the column that holds patient age. If provided
#'     then patients alive at \code{age_dead} are set to die. This helps combat 'immortal' patients.
#' @param age_dead The age at which patients are set to be dead if they are still alive, to prevent
#'     'immortal' patients. Used in conjunction with \code{age_column}.
#' @param status_column A string providing the name of the column that holds patient event status at
#'     the event time. If not provided in \code{surv_formula} or in this argument then prevalence
#'     cannot be counted.
#' @param N_boot Number of bootstrapped calculations to perform.
#' @param population_size Integer corresponding to the size of the population at
#'   risk.
#' @param proportion The population ratio to estimate prevalence for.
#' @param level Double representing the desired confidence interval width.
#' @param precision Integer representing the number of decimal places required.
#'
#' @return A \code{prevalence} object containing the following attributes:
#'   \item{estimates}{A named list with one element for each estimation period
#'     specified in \code{num_years_to_estimate} (for example, \code{y5}). Each
#'     element is a data frame with one row per normalized index date and columns
#'     for \code{index_date}, absolute prevalence, and, when
#'     \code{population_size} is supplied, the prevalence rate and confidence
#'     limits.}
#'   \item{simulated}{A \code{data.table} of simulated incident cases from all
#'     bootstrap iterations, or \code{NULL} when simulation is not required.
#'     The \code{sim} column identifies the bootstrap iteration.
#'     \code{alive_k###} records survival at the corresponding position in
#'     \code{index_dates}, and \code{prev_<years>yr_k###} records contribution
#'     to the corresponding estimation period and index date.}
#'   \item{counted}{A numeric vector of registry-counted prevalent cases named
#'     by index date, or \code{NULL} when registry prevalence cannot be counted.}
#'   \item{full_surv_model}{The survival model fitted to the complete registry
#'     data, or the supplied custom survival model.}
#'   \item{full_inc_model}{The incidence model fitted to the complete registry
#'     data, or the supplied custom incidence model, when simulation is
#'     performed; otherwise \code{NULL}.}
#'   \item{surv_models}{A list containing one survival model refitted to each
#'     bootstrap sample when simulation is performed, otherwise \code{NULL}.}
#'   \item{inc_models}{A list containing one incidence model refitted to each
#'     bootstrap sample when simulation is performed, otherwise \code{NULL}.}
#'   \item{index_dates}{The sorted, unique index dates as a \code{Date} vector.}
#'   \item{est_years}{The requested prevalence estimation periods in years.}
#'   \item{counted_incidence_rate}{The overall incidence rate in the registry data set.}
#'   \item{registry_start}{The date the registry was identified at starting at.}
#'   \item{proportion}{The denominator to use for estimating prevalence rates.}
#'   \item{status_col}{The column in the registry data containing the survival status.}
#'   \item{N_boot}{The number of bootstrap iterations that were run.}
#'   \item{means}{Covariate means and modes used by \code{survfit}, or
#'     \code{NULL} when simulation is not performed.}
#'   \item{max_event_time}{When incident and death columns are available, the
#'     maximum observed time to event in days, used by \code{survfit} to define
#'     the time axis for predicted survival curves.}
#'   \item{pval}{A goodness-of-fit measure used to assess whether simulated
#'     prevalence is consistent with registry-counted prevalence. When
#'     simulation is performed, it contains the p-value from a Poisson test
#'     comparing the two over the registry-covered period. A single value is
#'     returned for one index date and a named vector for multiple index dates.}
#'
#' @references Crouch, Simon, et al. "Determining disease prevalence from
#'   incidence and survival using simulation techniques." Cancer epidemiology
#'   38.2 (2014): 193-199. \doi{10.1016/j.canep.2014.02.005}.
#' @examples
#' data(prevsim)
#'
#' \dontrun{
#' set.seed(123)
#'
#' single_index <- prevalence(
#'     index = "2012-01-01",
#'     num_years_to_estimate = c(5, 10),
#'     data = prevsim,
#'     inc_formula = entrydate ~ sex,
#'     surv_formula = Surv(time, status) ~ age + sex,
#'     dist = "weibull",
#'     N_boot = 100,
#'     population_size = 1e6,
#'     death_column = "eventdate")
#'
#' # Input dates are deduplicated and sorted before estimation.
#' multi_index <- prevalence(
#'     index = c("2012-01-01", "2010-01-01", "2011-01-01", "2011-01-01"),
#'     num_years_to_estimate = c(5, 10),
#'     data = prevsim,
#'     inc_formula = entrydate ~ sex,
#'     surv_formula = Surv(time, status) ~ age + sex,
#'     dist = "weibull",
#'     N_boot = 100,
#'     population_size = 1e6,
#'     death_column = "eventdate")
#'
#' print(multi_index)
#' summary(multi_index)
#' }
#'
#' @family prevalence functions
#' @import data.table
#' @export
prevalence <- function(index, num_years_to_estimate,
                       data,
                       inc_formula=NULL,
                       inc_model=NULL,
                       surv_formula=NULL,
                       surv_model=NULL,
                       registry_start_date=NULL,
                       death_column=NULL,
                       incident_column=NULL,
                       age_column='age',
                       age_dead=100,
                       status_column='status',
                       N_boot=1000,
                       population_size=NULL, proportion=1e5,
                       level=0.95,
                       dist=c('exponential', 'weibull', 'lognormal'),
                       precision=2) {

    # Needed for CRAN check
    incident_date <- NULL

    if (is.null(incident_column)) {
        if (!is.null(inc_formula)) {
            incident_column <- all.vars(update(inc_formula, .~0))
        }
    }

    dist <- match.arg(dist)

    # Is it right for surv_formula to have precedence over surv_formula?
    if (!is.null(surv_formula)) {
        surv_LHS <- all.vars(update(surv_formula, .~0))
        status_column <- surv_LHS[length(surv_LHS)]
    }

    # Form formula for counted prevalence
    # extract entry column from incidence formula
    if (is.null(death_column)) {
        message("death_column not provided so prevalence cannot be counted over the registry. Estimates will be solely from simulation.")
        counted_formula <- NULL
    } else if (is.null(incident_column)) {
        message("incident_column not provided so prevalence cannot be counted over the registry. Estimates will be solely from simulation.")
        counted_formula <- NULL
    } else {
        counted_formula <- as.formula(paste(death_column, incident_column, sep='~'))
    }

    if (!is.null(incident_column)) {
        if (!incident_column %in% colnames(data)) {
            stop("Error: Cannot find incident column '", incident_column, "' in supplied data set.")
        }
        data[[incident_column]] <- lubridate::ymd(data[[incident_column]])
    }
    if (!is.null(death_column)) {
        if (!death_column %in% colnames(data)) {
            warning("Death column '", death_column, "' not found in supplied data set so estimates will be solely from simulation.")
            death_column <- NULL
        } else {
            data[[death_column]] <- lubridate::ymd(data[[death_column]])
        }
    }

    # This argument allows the user to specify when their registry started. I.e. it could have
    # started a month before received first incident case, in which case would want that taking into account when
    # estimating incidence rate and prevalence
    if (is.null(registry_start_date)) {
        if (is.null(incident_column)) {
            stop("Error: Unknown registry starting date. Please either provide 'registry_start_date' or the incident column in 'inc_formula'.")
        }
        registry_start_date <- min(data[[incident_column]])
    }

    raw_index <- index
    index_dates <- suppressWarnings(lubridate::ymd(index))
    if (any(is.na(index_dates))) {
        bad_inputs <- raw_index[is.na(index_dates)]
        stop("Error: Index date(s) '", paste(bad_inputs, collapse=", "),
             "' cannot be parsed as a date. Please enter it as a string in %Y%m%d or %Y-%m-%d format.")
    }
    index_dates <- sort(unique(index_dates))
    registry_start_date <- lubridate::ymd(registry_start_date)
    sim_start_date <- min(index_dates) - lubridate::years(max(num_years_to_estimate))

    # NEED SIMULATION:
    #   - have N years > R registry years available
    #   - haven't provided date of death for registry data (not always available)
    if (!((sim_start_date >= registry_start_date) & (!is.null(death_column)))) {

        # Incidence models
        if (is.null(inc_model) & is.null(inc_formula)) {
            stop("Error: Please provide one of inc_model and inc_formula.")
        }
        if (!is.null(inc_model) & !(is.null(inc_formula))) {
            stop("Error: Please provide only one of inc_model and inc_formula.")
        }
        if (is.null(inc_model)) {
            inc_model <- fit_exponential_incidence(inc_formula, data)
        }

        # Survival models
        if (!is.null(surv_model) & !(is.null(surv_formula))) {
            warning("warning: both surv_model and surv_formula provided, survival model will be built using surv_model and surv_formula ignored.")
        }

        if (missing(surv_model) & missing (surv_formula)) {
            stop("Error: Please provide one of surv_model or surv_formula.")
        }

        if (!missing(surv_formula)) {
            surv_model <- build_survreg(surv_formula, data, dist)
        }

        prev_sim <- sim_prevalence(data, index_dates, sim_start_date,
                                   inc_model, surv_model,
                                   age_column=age_column,
                                   age_dead=age_dead,
                                   N_boot=N_boot)

        # Create columns indicating contribution to prevalence for each index date and year of interest
        for (year in num_years_to_estimate) {
            for (k in seq_along(index_dates)) {
                index_k <- index_dates[k]
                starting_incident_date <- index_k - lubridate::years(year)
                alive_col <- sprintf("alive_k%03d", k)
                col_name <- sprintf("prev_%dyr_k%03d", year, k)
                prev_sim$results[, (col_name) := as.numeric((incident_date > starting_incident_date &
                                                             incident_date < index_k) &
                                                            get(alive_col) == 1)]
            }
        }

    } else {
        prev_sim <- NULL
    }

    # Determine point estimates of prevalence by combining simulated and counted values
    sim_results <- if (!is.null(prev_sim)) prev_sim$results else NULL
    names <- sapply(num_years_to_estimate, function(x) paste('y', x, sep=''))
    estimates <- lapply(setNames(num_years_to_estimate, names),
                        new_point_estimate_multi,
                        sim_results, index_dates, data,
                        counted_formula,
                        registry_start_date,
                        status_column,
                        population_size, proportion, level, precision)

    full_surv_model <- if (!is.null(prev_sim)) prev_sim$full_surv_model else NULL
    full_inc_model <- if (!is.null(prev_sim)) prev_sim$full_inc_model else NULL
    surv_models <- if (!is.null(prev_sim)) prev_sim$surv_models else NULL
    inc_models <- if (!is.null(prev_sim)) prev_sim$inc_models else NULL

    if (!is.null(counted_formula)) {
        if (!status_column %in% colnames(data)) {
            stop("Error: cannot find status column '", status_column, "' in data frame.")
        }
        counted_prev <- vapply(index_dates,
                               function(idx) counted_prevalence(counted_formula, idx, data, registry_start_date, status_column),
                               numeric(1))
        names(counted_prev) <- as.character(index_dates)
    } else {
        counted_prev <- NULL
    }
    object <- list(estimates=estimates,
                   simulated=sim_results,
                   counted=counted_prev,
                   full_surv_model=surv_model,
                   full_inc_model=full_inc_model,
                   surv_models=surv_models,
                   inc_models=inc_models,
                   index_dates=index_dates,
                   est_years=num_years_to_estimate,
                   counted_incidence_rate = nrow(data) / as.numeric(difftime(max(index_dates),
                                                                             registry_start_date,
                                                                             units='days')),
                   registry_start=registry_start_date,
                   proportion=proportion,
                   status_col=status_column,
                   N_boot=N_boot)

    # Calculate covariate averages for survfit later on
    if (!is.null(prev_sim)) {
        covars <- extract_covars(surv_model)
        # Obtain if continuous or categorical
        is_factor <- sapply(covars, function(x) is.factor(data[[x]]) || is.character(data[[x]]))
        fact_cols <- covars[is_factor]
        cont_cols <- covars[!is_factor]
        cont_means <- sapply(cont_cols, function(x) mean(data[[x]]))
        cat_modes <- sapply(fact_cols, function(x) names(which.max(table(data[[x]]))))

        # Save into data frame
        means <- data.frame()
        for (var in cont_cols) {
            means[1, var] <- cont_means[var]
        }
        for (var in fact_cols) {
            means[1, var] <- cat_modes[var]
            means[[var]] <- factor(means[[var]], levels=levels(data[[var]]))
        }
        object$means <- means
    } else {
        object$means <- NULL
    }

    # Add max time if possible
    if (!is.null(incident_column) & !is.null(death_column)) {
        object$max_event_time <- max(as.numeric(difftime(data[[death_column]],
                                              data[[incident_column]],
                                              units='days')))
    }


    if (!is.null(prev_sim)) {
        object$pval <- test_prevalence_fit(object)
    }

    attr(object, 'class') <- 'prevalence'
    object

}

#' Count prevalence from registry data.
#'
#' Counts contribution to prevalence at a specific index from each year of a
#' registry. A person is included as contributing to disease prevalence if they
#' are incident within the specified time-span, and are either alive or censored
#' at the index date. The rationale for including censored cases in prevalence
#' estimation is that such cases have typically been lost to follow-up, and are
#' often more likely to have been alive at the index date than not.
#'
#' @inheritParams prevalence
#' @param formula A formula of the form <event date column> ~ <entry date column>.
#' @param start_date The initial date to start counting prevalence from as a \code{Date} object.
#'     Typically the index date - (Nyears * 365.25). Allows for non-whole year prevalence estimations.
#' @param status_col The name of the column holding a binary indicator variable
#'     of whether the individual experienced an event at their event time or was
#'     censored.
#'
#' @return The number of prevalent cases at the specified
#' index date as a single integer.
counted_prevalence <- function(formula, index, data, start_date, status_col) {
    death_col <- all.vars(update(formula, .~0))
    entry_col <- all.vars(update(formula, 0~.))

    incident <- data[[entry_col]] >= start_date & data[[entry_col]] < index

    # Use dead at index as it's a simpler boolean operation that just needs negating
    dead_at_index <- !(data[[death_col]] > index) & (data[[status_col]] == 1)

    sum(incident & !dead_at_index)
}

#' Estimate prevalence using Monte Carlo simulation.
#'
#' Estimates prevalent cases at a specific index date by use of Monte Carlo
#' simulation. Simulated cases are marked with age and sex to enable agreement
#' with population survival data where a cure model is used, and calculation of
#' the posterior distributions of each.
#' @inheritParams prevalence
#' @param index_dates The date(s) at which to estimate point prevalence as \code{Date} values.
#' @param starting_date The initial date to start simulating prevalence from as a \code{Date} object.
#'     Typically the earliest index date - (Nyears * 365.25). Allows for non-whole year prevalence estimations.
#'
#' @return A list with the following attributes:
#'   \item{results}{A data.table containing the simulated incident populations from each
#'   simulation along with their covariates and survival status at the index.}
#'   \item{full_surv_model}{The survival model built on the full registry data set.}
#'   \item{full_inc_model}{The incidence model built on the full registry data set.}
#'   \item{surv_models}{A list containing survival models built on each bootstrap sample.}
#'   \item{inc_models}{A list containing incidence models built on each bootstrap sample.}
#' @importFrom survival survfit
sim_prevalence <- function(data, index_dates, starting_date,
                           inc_model, surv_model,
                           age_column='age',
                           N_boot=1000,
                           age_dead=100)
                           {

    # Needed for CRAN check
    xi <- NULL

    data <- data[complete.cases(data), ]
    full_data <- data

    number_incident_days <- as.numeric(difftime(max(index_dates), starting_date, units='days'))

    run_sample <- function() {
        # bootstrap dataset
        data <- full_data[sample(seq(nrow(full_data)), replace=T), ]

        # fit incidence and survival models.
        bs_inc <- eval(inc_model$call)
        bs_surv <- eval(surv_model$call)

        # Draw the incident population using the fitted model and predict their death times
        incident_population <- draw_incident_population(bs_inc, full_data, number_incident_days, extract_covars(bs_surv))
        data.table::setDT(incident_population)

        incident_date <- as.Date(starting_date + incident_population[[1]])
        covar_data <- as.data.frame(incident_population[, -1, with=FALSE])
        if (ncol(covar_data) == 0) {
            covar_data <- data.frame(row.names=seq_len(nrow(incident_population)))
        }
        xi <- if (length(index_dates) > 1) runif(nrow(incident_population)) else NULL

        for (k in seq_along(index_dates)) {
            time_to_index_k <- as.numeric(difftime(index_dates[k], incident_date, units='days'))
            mask <- time_to_index_k >= 0
            surv_prob_k <- numeric(nrow(incident_population))
            if (any(mask)) {
                surv_prob_k[mask] <- predict_survival_probability(bs_surv,
                                                                  covar_data[mask, , drop=FALSE],
                                                                  time_to_index_k[mask])
            }
            if (length(index_dates) == 1) {
                alive_k <- rbinom(length(surv_prob_k), size=1, prob=surv_prob_k)
            } else {
                alive_k <- integer(length(xi))
                alive_k[mask] <- as.integer(xi[mask] <= surv_prob_k[mask])
            }
            col_k <- sprintf("alive_k%03d", k)
            incident_population[, (col_k) := alive_k]

            if (!is.null(age_column) && age_column %in% colnames(incident_population)) {
                too_old <- (incident_population[[age_column]]*DAYS_IN_YEAR + time_to_index_k) > age_dead * DAYS_IN_YEAR
                incident_population[too_old, (col_k) := 0L]
            }
        }

        incident_population[, 'incident_date' := incident_date]

        list(pop=incident_population,
             surv=bs_surv,
             inc=bs_inc)
    }

    # TODO Implement this and turn into user facing argument
    n_cores <- 1
    if (n_cores > 1) {
        message("Multi-core functionality not currently implemented, defaulting to single-core.")
    }
    all_results <- replicate(N_boot, run_sample(), simplify=FALSE)

    # Combine incident population into single table
    results <- data.table::rbindlist(lapply(all_results, function(x) x$pop), idcol='sim')

    # Force death at 100 if possible
    if (!is.null(age_column) & age_column %in% colnames(results)) {
        for (k in seq_along(index_dates)) {
            time_to_index_k <- as.numeric(difftime(index_dates[k], results$incident_date, units='days'))
            alive_col <- sprintf("alive_k%03d", k)
            results[(get(age_column)*DAYS_IN_YEAR + time_to_index_k) > age_dead * DAYS_IN_YEAR, (alive_col) := 0L]
        }
    } else {
        message("No column found for age in ", age_column, ", so cannot assume death at 100 years of age. Be careful of 'infinite' survival times.")
    }

    # These intermediary columns aren't useful for the user and would just clutter up the output
    helper_cols <- intersect(c('time_to_index', 'time_to_entry'), names(results))
    if (length(helper_cols) > 0) {
        results[, (helper_cols) := NULL]
    }

    list(results=results,
         full_surv_model=surv_model,
         full_inc_model=inc_model,
         surv_models=lapply(all_results, function(x) x$surv),
         inc_models=lapply(all_results, function(x) x$inc))
}

#' @export
print.prevalence <- function(x, ...) {
    cat("Estimated prevalence:\n")
    rows <- list()
    for (item in names(x$estimates)) {
        year <- strsplit(item, 'y')[[1]][2]
        est <- x$estimates[[item]]
        if (is.null(x$index_dates) || length(x$index_dates) == 0) {
            stop("Error: prevalence object must contain non-empty 'index_dates'.")
        }

        if (!is.data.frame(est)) {
            stop("Error: prevalence object estimates must be data.frame entries.")
        }
        if (!"index_date" %in% names(est)) {
            stop("Error: prevalence object estimate data.frame must contain 'index_date'.")
        }

        make_rows <- function(df) {
            df$years <- as.numeric(year)
            abs_cols <- grep("^absolute", names(df), value=TRUE)
            other_cols <- setdiff(names(df), c("index_date", "years", abs_cols))
            df <- df[, c("index_date", "years", abs_cols, other_cols), drop=FALSE]
            df
        }
        rows[[item]] <- make_rows(est)
    }
    table_out <- do.call(rbind, rows)
    table_out <- table_out[order(table_out$index_date, table_out$years), , drop=FALSE]
    print(table_out, row.names=FALSE)
}

#' @export
summary.prevalence <- function(object, ...) {

    # Required to pass R CMD CHECK
    incident_date <- NULL
    sim <- NULL
    V1 <- NULL

    cat("Prevalence \n~~~~~~~~~~\n")
    print(object)
    cat("\n")

    cat("Registry Data\n~~~~~~~~~~~~~\n")
    index_dates <- object$index_dates
    if (is.null(index_dates) || length(index_dates) == 0) {
        stop("Error: prevalence object must contain non-empty 'index_dates'.")
    }
    cat("Index date(s):", paste(as.character(index_dates), collapse=", "), "\n")
    cat("Start date:", as.character(object$registry_start), "\n")
    cat("Overall incidence rate:", round(object$counted_incidence_rate, 3), "\n")
    if (!is.null(object$counted)) {
        if (length(object$counted) > 1) {
            cat("Counted prevalent cases:\n")
            print(data.frame(index_date=names(object$counted),
                             counted=as.numeric(object$counted)),
                  row.names=FALSE)
        } else {
            cat("Counted prevalent cases:\n")
            print(data.frame(index_date=as.character(index_dates[1]),
                             counted=as.numeric(object$counted)),
                  row.names=FALSE)
        }
    } else {
        cat("Counted prevalent cases: NA\n")
    }

    if (!is.null(object$simulated)) {
        cat("\nSimulation\n~~~~~~~~~~\n")
        cat("Iterations:", object$N_boot, "\n")
        cat("Average incidence rate:",
            round(object$simulated[, length(incident_date), by=sim][, mean(V1)] / (max(object$est_years)*DAYS_IN_YEAR), 3),
            "\n")
        if (!is.null(object$pval) && any(!is.na(object$pval))) {
            if (length(object$pval) == 1) {
                cat("P-value:", object$pval)
            } else {
                cat("P-values:\n")
                print(data.frame(index_date=names(object$pval), pval=object$pval), row.names=FALSE)
            }
        }
    }
}
