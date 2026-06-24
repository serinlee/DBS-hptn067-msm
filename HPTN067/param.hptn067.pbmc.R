## Runs a 1,000 PK simulation for PBMC/plasma using Burns model parameters (single dose outputs and volume of distribution) and save results

source("R/PKmodel.R")
source("R/util.R")
source("R/param.burns.R")

# Define units and states for PBMC. LLOQ based on Hughes' paper
measures <- list(
  list(drug = 'TFV', spcode = 'Plasma', state = 'X2', unit = 1e6, LLOQ = 0.31),
  list(drug = 'TFVDP', spcode = 'PBMC', state = 'X4', unit = (1e6 / 447.17) * 282, LLOQ = 0.6)
)

drug.params <- burns.drug.params['tfv']
drug.params.dt <- get.drug.params.dt(drug.params)
pk.state.table <- burns.pk.state.table
pk.ode.model <- pk.ode.burns

N_people <- 1000
delta_T <- 1
tmax <- 4370

main <- function() {
  # Read data
  loc = 'harlem'
  dir = paste0("HPTN067/Data/HPTN067_cleaned_",loc,".csv")
  cleaned.data <- get.dosing.schedules.from.ct(dir, measures)
  ct.data <- cleaned.data$ct.data
  dosing.schedules <- cleaned.data$dosing.schedules
  
  set.seed(1234)
  # Run simulation - initialization only
  single.pill.output <- run.simulation(N_people, drug.params, pk.ode.model, pk.state.table, delta_T, tmax)[[1]][state %in% c('X2','X4'), ]
  vc <- unique(single.pill.output[state %in% c('X2','X4'), .(iter, drug, Vc)])
  saveRDS(single.pill.output, file = paste0("HPTN067/Results_",loc,"/",loc,"_pbmc_single_pill_output.rds"))
  saveRDS(vc, file = paste0("HPTN067/Results_",loc,"/",loc,"_pbmc_vc.rds"))
}

if (!sys.nframe()) {
  main()
}