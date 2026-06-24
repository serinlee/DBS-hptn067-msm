## File: param.devanathans.R
## Description: Contains parameter definitions, PK modeling functions, and routines for running the Devanathans et al. model (DBS).
## Source: Devanathan, Aaron S., et al. "A novel algorithm to improve PrEP adherence monitoring using dried blood spots." Clinical Pharmacology & Therapeutics 113.4 (2023): 896-903.

source("R/PKmodel.R")

# Drug parameter definitions. params from devanathan et al. version for DBS
devanathan.drug.params <- list(
  tfv = list(
    name = "tfv",
    mean = c(ka = 0.097, Vc = 32.4, ke = 0.0017),
    cv = c(ka = 0, Vc=6.5, ke = 1.9), #percentage values
    info = c(standard.mass = 0.245, mass.org = 288.1, mass.metabolite = 447.17) # standard dosage (g), mass (g/mol)
  ),
  ftc = list(
    name = "ftc",
    mean = c(ka = 0.326, Vc = 21.0, ke = 0.01),
    cv = c(ka = 0, Vc=0, ke = 3.2),
    info = c(standard.mass = 0.2, mass.org = 247.25, mass.metabolite = 635.5) # standard dosage (g), mass (g/mol)
  )
  
)

devanathan.drug.params.dt <- get.drug.params.dt(devanathan.drug.params)

# Define pk state variables
devanathan.pk.state.table = 
  data.table(
    state = c("Depot", "DBS"),
    name = c("Depot", "DBS")
  )

# Define the PK ODE from devanathan et al.
pk.ode.devanathan <- function(t, y, p) {
  with(as.list(c(y, p)), {
    dDepot = -ka * Depot
    dDBS = ka * Depot - ke * DBS
    
    # Return ODEs
    list(c(dDepot, dDBS))
  })
}

#Needed for devanathan's schedule
devanathan.delta_T = 12
devanathan.tmax = 24*180
dosing.schedule <- dosing.schedule.weekly(7, devanathan.drug.params, tmax = 24*89, delta_T = devanathan.delta_T) #Seven pills per week
dosing.schedule.2 <- dosing.schedule.weekly(3, devanathan.drug.params, tmax = 24*90, delta_T = devanathan.delta_T) #Seven pills per week
dosing.schedule.2$dose.time <- dosing.schedule.2$dose.time + 24*90
devanathan.multi.dosing.schedule <- rbind(dosing.schedule, dosing.schedule.2)
devanathan.multi.dosing.schedule <- devanathan.multi.dosing.schedule[order(devanathan.multi.dosing.schedule$drug, devanathan.multi.dosing.schedule$dose.time), ]

main <- function() {
  # Run simulationi with single and multi pill outcomes
  set.seed(1234)
  devanathan.output <- run.simulation(N_people=1000, devanathan.drug.params, pk.ode.devanathan, devanathan.pk.state.table, devanathan.delta_T, devanathan.tmax, devanathan.multi.dosing.schedule)
  devanathan.single.pill.output <- devanathan.output$single.pill.output
  devanathan.multi.pill.output <- devanathan.output$multi.pill.output
  
  # Single pill output
  # figure1_unit <-1e6
  # figure1_state <- 'DBS'
  # figure1.devanathan.outcomes <- merge(devanathan.single.pill.output, devanathan.drug.params.dt, by = "drug", all.x = TRUE)
  # figure1.devanathan.outcomes <- figure1.devanathan.outcomes[state == figure1_state, transformed_value := value*standard_mass/Vc*figure1_unit]
  # figure1.devanathan.outcomes <- calculate_target_outcomes(figure1.devanathan.outcomes, c(figure1_state), rep='mean')
  # plot.outcomes(figure1.devanathan.outcomes[drug=='tfv' & time > 0,], xlim=c(0,800), ylim = c(1e2, 1e5), is_log_scaled = TRUE, unit='ng/ml')
  # plot.outcomes(figure1.devanathan.outcomes[drug=='ftc' & time > 0,], xlim=c(0,80),ylim=c(1e3,1e4), is_log_scaled = TRUE, unit='ng/ml')
  # 
  # # Figure 2 outcomes
  # figure2_unit <- 1
  # figure2_state <- 'DBS'
  # figure2.devanathan.outcomes <- merge(devanathan.multi.pill.output, devanathan.drug.params.dt, by = "drug", all.x = TRUE)
  # figure2.devanathan.outcomes <- figure2.devanathan.outcomes[state == figure2_state, transformed_value := value/Vc/molar_mass]
  # figure2.devanathan.outcomes <- calculate_target_outcomes(figure2.devanathan.outcomes, c(figure2_state))
  # plot.outcomes(figure2.devanathan.outcomes, CI=TRUE, by_drug = TRUE, unit='mol/L')
}

if (!sys.nframe()) {
  main()
}
