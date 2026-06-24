## Run Anderson schedule from Devanathan's (DBS)
# Just modify dosing schedule
# Source: Anderson, Peter L., et al. "Intracellular tenofovir-diphosphate and emtricitabine-triphosphate in dried blood spots following directly observed therapy." Antimicrobial agents and chemotherapy 62.1 (2018): 10-1128.

source("R/PKmodel.R")
source("R/param.devanathans.R")

measures <- list(
  list(drug = 'TFVDP', spcode = 'DBS', state = 'DBS', unit = 1, LLOQ = 0)
)

anderson.drug.params <- devanathan.drug.params
anderson.drug.params.dt <- devanathan.drug.params.dt
anderson.pk.state.table <- devanathan.pk.state.table
anderson.delta_T = 12
anderson.tmax = 24*84
anderson.multi.dosing.schedule <- dosing.schedule.weekly(7, anderson.drug.params, tmax = anderson.tmax, delta_T = anderson.delta_T) 