## File: PKmodel.R
## Description: Contains core pharmacokinetic (PK) modeling functions for oral prep simulations.
## NOTE: Functions cover PK parameter setup, sampling, ODE wrappers, dosing schedules, and simulation orchestration.

# import libraries
library(deSolve) #ODE Package
library(data.table) # Helps to organize data 
library(ggplot2)
library(dplyr)

# Setup model parameters from drug definitions
setup.pk.model.params <- function(drug.params) {
  # Initialize an empty list to store individual parameter tables
  params.tables <- list()
  
  # Loop through each drug in the list
  for (drug.param in drug.params) {
    # Create the parameters table for the current drug
    params.table <- data.table(
      parameter = names(drug.param$mean),
      drug = rep(drug.param$name, each = length(drug.param$mean)),
      mean = drug.param$mean,
      cv = drug.param$cv
    )
    
    # Calculate sigma and mu
    params.table[, sig := sqrt(log(1 + (cv / 100)^2))]
    params.table[, mu := log(mean) - sig^2 / 2]
    
    # Append the current parameter table to the list
    params.tables[[drug.param$name]] <- params.table
  }
  
  # Combine all individual parameter tables into one
  combined.params.table <- rbindlist(params.tables)
  
  return(combined.params.table)
}

# Sample parameters based on log-normal distribution
generate.pk.params <- function(params.table, N) {
  set.seed(12345)
  params.table[, {
    value = exp(rnorm(N, mean = mu, sd = sig))
    iter = seq(N)
    .(value, iter)
  }, by = .(drug, parameter)]
}

# Extracts drug parameter info as data table 
get.drug.params.dt <- function(drug.params){
  rbindlist(lapply(drug.params, function(x) {
    data.table(drug = x$name, standard_mass = x$info["standard.mass"], molar_mass = x$info["mass.metabolite"])
  }), use.names = TRUE, fill = TRUE)
}

# Check if parameters are well sampled
check.sampled.pk.params <- function(params.sampled, params.table) {
  # Filter only non-zero CV combinations for comparison
  non_zero_cv_combinations <- params.table[cv != 0, ]
  
  # Match sampled parameters with these combinations
  filtered_params_table <- params.sampled[.(non_zero_cv_combinations$drug, non_zero_cv_combinations$parameter), 
                                          on = .(drug, parameter)]
  # Plot the histograms for the sampled data
  p <- ggplot(filtered_params_table, aes(x = value)) +
    geom_histogram(position = "identity", alpha = 0.7, fill = "blue") +
    facet_wrap(~drug + parameter, scales = "free", labeller = label_both) +
    theme_minimal() +
    labs(
      title = "Sampled Parameter Histograms by Drug and Parameter",
      x = "Value",
      y = "Frequency"
    ) +
    theme(
      legend.position = "none",
      strip.text = element_text(size = 8)
    )
  
  print(p)
  
  # Compare sampled statistics with clinical reference statistics
  comparison_table <- filtered_params_table[, .(
    sampled_mean = round(mean(value), 3),
    sampled_cv = round(sd(value) / mean(value) * 100, 2),
    sample_q025 = round(quantile(value, 0.025), 4),
    sample_q975 = round(quantile(value, 0.975), 4)
  ), by = .(drug, parameter)]
  
  # Merge with clinical data for comparison
  comparison_table <- merge(
    comparison_table,
    non_zero_cv_combinations[, .(drug, parameter, mean, cv)],
    by = c("drug", "parameter"),
    all.x = TRUE
  )
  
  # Format statistics for clarity
  comparison_table[, `:=`(
    sampled_mean = format(sampled_mean),
    sampled_cv = format(sampled_cv)
  )]
  
  # Return a cleaned summary table
  final_comparison <- comparison_table[, .(
    drug, parameter, clinical_mean = mean, clinical_cv = cv, 
    sampled_mean, sampled_cv
  )]
  
  return(final_comparison)
}

# ODE wrapper function for a single pill (unitless)
run.pk.ode.singlepill=function(
    pk.ode, # function to call
    pk.state.table, # Initial condition
    parameters, #ODE parameter names
    values, #ODE parameter values,
    tmax = 240, #max time (in hours)
    tstep = 1 #time step for output (in hours)
){
  
  names(values) = parameters
  
  x0 = setNames(rep(0, nrow(pk.state.table)), pk.state.table$state)  # Set all states to 0
  x0["Depot"]=1  # Set only "Depot" to 1
  
  # Run the ODE
  out.ode=data.table(
    ode(x0,
        times=seq(0,tmax,by=tstep),
        func=pk.ode,
        parms=values))
  
  # Reshape to long output
  reshape(out.ode, 
          direction = "long", 
          varying = names(x0),
          v.names = "value",
          timevar = "state",
          times = names(x0),
          idvar = c("time")
  )->out.ode.long
  
}

# Creates weekly dosing schedule for simulation
dosing.schedule.weekly = function(
    doses.per.week,
    drug.params, 
    delta_T = 1, #time step in hours
    tmax = 240 #max time in hours
){
  
  #Create evenly spaced dosing times
  dose_times = seq(0, tmax / delta_T, by = 168/(doses.per.week * delta_T))
  dose_times = round(dose_times) * delta_T
  
  # Create dosing schedule data table
  dose.amounts = sapply(drug.params, function(x) x$info["standard.mass"])
  names(dose.amounts) <- sapply(drug.params, function(x) x$name)
  
  data.table(
    drug = rep(names(dose.amounts), each = length(dose_times)),
    dose.amount = rep(dose.amounts, each = length(dose_times)),
    dose.time = rep(dose_times, length(dose.amounts))
  )
}

# ODE wrapper function for multiple pills
run.pk.ode.multipill=function(single.pill.output, #PK parameters (for format see generate.pk.params.devanathan)
                              pk.state.table, # Table to join
                              dosing.schedule, #Dosing schedule (for format see dosing.schedule.weekly)
                              tmax = 240, #max time (in hours)
                              tstep = 1 #time step for output (in hours)
){
  
  #Create a copy for each dose
  single.pill.output[dosing.schedule, on = "drug", 
                     allow.cartesian = T]->.temp
  
  #Time shift the output
  .temp[,truetime:=dose.time + time,]
  
  #Scale each dose and add together outputs
  .temp[,.(value = sum(value * dose.amount)),
        .(drug, time = truetime, state, iter)
  ][time<=max(single.pill.output$time)]->.temp
  
  #Sort columns (for readability)
  setkey(.temp, iter, drug, state, time)
  
  #Join with state table to label compartments
  pk.state.table[.temp, on = c("state")]
}

# Low-memory equivalent of run.pk.ode.multipill.
# The original cartesian-joins ALL doses with the WHOLE single-pill profile (1000 iters)
# at once, so peak memory ~ (n_doses x 1000_iters x grid) — huge for daily users.
# This version splits by ITER (simulations are independent), processing iter.batch
# simulations at a time, so peak memory ~ (n_doses x iter.batch x grid). Because each
# iter's full dose-sum is computed within a single group-by, the result is BIT-IDENTICAL
# to the original (no re-aggregation across batches, no floating-point reordering).
# Smaller iter.batch -> less memory, more passes (slightly slower).
run.pk.ode.multipill.lowmem = function(single.pill.output,
                                       pk.state.table,
                                       dosing.schedule,
                                       tmax = 240,
                                       tstep = 1,
                                       iter.batch = 50L) {
  maxt  <- max(single.pill.output$time)
  iters <- unique(single.pill.output$iter)
  if (length(iters) == 0L || nrow(dosing.schedule) == 0L) {
    ## 0-dose individual: return an empty result with the SAME columns as the normal
    ## path (drug,time,state,iter,value) — crucially WITHOUT Vc, so the later
    ## merge(., sampled.vc, by=c("iter","drug")) doesn't collide into Vc.x/Vc.y.
    empty <- single.pill.output[0L, .(drug, time, state, iter, value)]
    return(pk.state.table[empty, on = c("state")])
  }

  grps  <- split(iters, ceiling(seq_along(iters) / iter.batch))
  parts <- vector("list", length(grps))
  for (k in seq_along(grps)) {
    spk <- single.pill.output[iter %in% grps[[k]]]
    spk[dosing.schedule, on = "drug", allow.cartesian = TRUE] -> .temp
    .temp[, truetime := dose.time + time]
    parts[[k]] <- .temp[truetime <= maxt,
                        .(value = sum(value * dose.amount)),
                        .(drug, time = truetime, state, iter)]
    rm(spk, .temp)
  }
  acc <- rbindlist(parts)
  setkey(acc, iter, drug, state, time)
  pk.state.table[acc, on = c("state")]
}


# Sample parameters for each drug/iteration combination
run.simulation <- function(N_people, drug.params, pk.ode, pk.state.table, delta_T, tmax, multi.dosing.schedule=NA){
  params.table <- setup.pk.model.params(drug.params)
  params.sampled <- generate.pk.params(params.table, N_people)
  params.vc <- params.sampled[parameter == "Vc", .(iter, drug, Vc = value)]
  
  # Check sampling results and compare with original statistics
  check.sampled.pk.params(params.sampled, params.table)
  
  # Run single pill outcome once
  single.pill.output = params.sampled[,run.pk.ode.singlepill(pk.ode,pk.state.table, parameter, value, tmax = tmax, tstep =delta_T), .(iter, drug)]
  single.pill.output <- merge(single.pill.output, params.vc, by = c("iter", "drug"))
  
  # Run Pharmacokinetic ODE
  if(any(!is.na(multi.dosing.schedule))){
    print("running with multi dosing schedule")
    multi.pill.output = run.pk.ode.multipill(single.pill.output, pk.state.table, multi.dosing.schedule, tmax = tmax, tstep = delta_T)
    multi.pill.output <- merge(multi.pill.output, params.vc,  by = c("iter", "drug"))
    return(list(single.pill.output=single.pill.output, multi.pill.output=multi.pill.output))
  } else{
    return(list(single.pill.output=single.pill.output))
  }
}
