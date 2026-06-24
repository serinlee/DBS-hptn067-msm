## Runs a 1,000 PK simulation for TFV-DP in DBS using Devanathan model parameters (single dose outputs and volume of distribution) and save results

source("R/PKmodel.R")
source("R/util.R")
source("R/param.devanathans.R")


# Define units and states for DBS. Assume LLOq is 0
# I originally 1.1185*1e4 which was derived approximately from dosage (g) / Volume (L) * 1/447.17 (mol/g) *1e15 (fmol/mol) *50*1e-6 (L/punch),
# But it would be 7902.64 from Anderon_DBS calibration.
measures <- list(
  list(drug = 'TFVDP', spcode = 'DBS', state = 'DBS', unit = 1.1185*1e4, LLOQ = 0) 
)

# Define input parameters
N_people <- 1000
delta_T <- 1
tmax <- 4366
drug.params <- devanathan.drug.params['tfv']
drug.params.dt <- get.drug.params.dt(drug.params)
pk.state.table <- devanathan.pk.state.table
pk.ode.dbs <- pk.ode.devanathan

main <- function() {
  # Run simulation - initialization only
  loc = 'harlem'
  set.seed(1234)
  dir = paste0("HPTN067/Data/HPTN067_cleaned_",loc,".csv")
  cleaned.data <- get.dosing.schedules.from.ct(dir, measures)
  dosing.schedules <- cleaned.data$dosing.schedules
  
  single.pill.output <- run.simulation(N_people, drug.params, pk.ode.dbs, pk.state.table, delta_T, tmax)[[1]][state == 'DBS', ]
  vc <- unique(single.pill.output[state == 'DBS', .(iter, drug, Vc)])
  saveRDS(single.pill.output, file = paste0("HPTN067/Results_",loc,"/",loc,"_dbs_single_pill_output.rds"))
  saveRDS(vc, file = paste0("HPTN067/Results_",loc,"/",loc,"_dbs_vc.rds"))
}

if (!sys.nframe()) {
  main()
}
