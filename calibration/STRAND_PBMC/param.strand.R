## Run strand schedule from burn's (pbmc)
# Just modify dosing schedule
# Source: Anderson, Peter L., et al. "Emtricitabine-tenofovir concentrations and pre-exposure prophylaxis efficacy in men who have sex with men." Science translational medicine 4.151 (2012): 151ra125-151ra125.

source("R/PKmodel.R")
source("R/util.R")
source("R/param.burns.R")

measures <- list(
  list(drug = 'TFV', spcode = 'Plasma', state = 'X2', unit = 1e6, LLOQ = 0.31, sd = 0.2748),
  list(drug = 'TFVDP', spcode = 'PBMC', state = 'X4', unit = (1e6 / 447.17) * 282, LLOQ = 0.6, sd=0.3118)
)

strand.drug.params <- burns.drug.params['tfv']
strand.drug.params.dt <- burns.drug.params.dt
strand.pk.state.table <- burns.pk.state.table
strand.delta_T = 1
strand.tmax = 24*(7*6+1)
strand.multi.dosing.schedule <- dosing.schedule.weekly(7, strand.drug.params, tmax = strand.tmax, delta_T = strand.delta_T) 