## File: param.burns.R
## Description: Contains parameter definitions, PK modeling functions, and routines for running the Burns et al. model (Plasma/PBMC).
## Source: Burns, Rebecca N., Craig W. Hendrix, and Ayyappa Chaturvedula. "Population pharmacokinetics of tenofovir and tenofovir‐diphosphate in healthy women." The Journal of Clinical Pharmacology 55.6 (2015): 629-638.

source('R/PKmodel.R')

# Drug parameter definitions. params from burns et al. version
burns.drug.params <- list(
  tfv = list(
    name = "tfv",
    mean = c(ka = 9.79, t_lag = 0.5, k20 = 0.13, k23 = 0.631, k32 = 0.396, k24 = 0.017, k40 = 0.013, Vc = 385.71),
    cv = c(ka = 160.2, t_lag = 0.0, k20 = 36.22, k23 = 0, k32 = 0, k24 = 159.49, k40 = 0, Vc = 19.3),
    info = c(standard.mass = 0.136, mass.org = 288.1, mass.metabolite = 447.17) # standard dosage in TFV (g), mass (g/mol)
  )
)
burns.drug.params.dt <- get.drug.params.dt(burns.drug.params)

# Define pk state variables
burns.pk.state.table = 
  data.table(
    state = c("Depot", "X2", "X3", "X4"),
    name = c("Depot", "Plasma", "Peripheral", "PBMC")
  )

# Define the PK ODE from burns et al. for plasma and pbmc model
pk.ode.burns <- function(t, y, p) {
  with(as.list(c(y, p)), {
    # Lag time check
    if (t < t_lag) {
      dDepot = 0  # No absorption until after lag time
      dX2 = 0
      dX3 = 0
      dX4 = 0
    } else {
      dDepot = -ka * Depot
       # Central compartment (Plasma)
      dX2 = ka * Depot - (k20 + k23 + k24) * X2 + k32 * X3
  
      # Peripheral compartment
      dX3 = k23 * X2 - k32 * X3
  
      # PBMC compartment
      dX4 = k24 * X2 - k40 * X4
    }
    # Return ODEs
    list(c(dDepot, dX2, dX3, dX4))
  })
}

# Design Dosing Schedule
burns.delta_T = 1
burns.tmax = 24*16
burns.multi.dosing.schedule = dosing.schedule.weekly(7, burns.drug.params, 
                                                     tmax = burns.tmax, delta_T = burns.delta_T) #Seven pills per week

main <- function() {
  set.seed(1234)
  # Run model
  burns.output <- run.simulation(N_people=1000, burns.drug.params, pk.ode.burns, 
                                 burns.pk.state.table, burns.delta_T, burns.tmax, burns.multi.dosing.schedule)
  burns.single.pill.output <- burns.output$single.pill.output
  burns.multi.pill.output <- burns.output$multi.pill.output
  
  # Unit (derived from Hughes et al. for PBMC)
  plasma_unit <- 1e6
  pbmc_unit <- (1e6/447.17)*282
  
  # Update transformed_value based on state conditions
  burns.multi.pill.output[state == 'X2', transformed_value := value /Vc* plasma_unit]
  burns.multi.pill.output[state == 'X4', transformed_value := value /Vc* pbmc_unit]
  
  # Calculate target outcomes
  # figure2.burns.outcomes <- merge(burns.multi.pill.output, burns.drug.params.dt, by = "drug", all.x = TRUE)
  # figure2.burns.outcomes.plasma <- calculate_target_outcomes(figure2.burns.outcomes, c('X2'))
  # figure2.burns.outcomes.pbmc <- calculate_target_outcomes(figure2.burns.outcomes, c('X4'))
  # 
  # # Single pill outcomes
  # plot_outcomes(figure2.burns.outcomes.plasma, xlim=c(0,9), ylim = c(0, 600), unit='ng/ml', CI=TRUE)
  # plot_outcomes(figure2.burns.outcomes.pbmc, xlim=c(0,8), ylim = c(0, 200), unit='fmol/million cells', CI=TRUE)
  # 
  # # Multi pill outcomes
  # plot_outcomes(figure2.burns.outcomes.plasma, xlim=c(0,400), ylim = c(0, 500), unit='ng/ml', CI=TRUE)
  # plot_outcomes(figure2.burns.outcomes.pbmc, xlim=c(0,400), ylim = c(0, 300),  unit='fmol/million cells', CI=TRUE)
  
}

if (!sys.nframe()) {
  main()
}
