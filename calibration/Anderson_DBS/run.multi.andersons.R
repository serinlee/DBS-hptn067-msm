## Description: Run standard dosing regimen results, based on DBS single pill outcomes
# Source: Anderson, Peter L., et al. "Intracellular tenofovir-diphosphate and emtricitabine-triphosphate in dried blood spots following directly observed therapy." Antimicrobial agents and chemotherapy 62.1 (2018): 10-1128.

source("R/PKmodel.R")
source("R/util.R")
source("calibration/Anderson_DBS/param.andersons.R")

set.seed(12345)  # for reproducibility
## DBS single-pill profiles are location-independent (same devanathan model + seed), and the
## HPTN067 output (delta_T=1, tmax=4366) is a finer/longer superset of what Anderson needs
## (delta_T=12, tmax=2016). So reuse the HPTN067 dbs single-pill output instead of a separate
## calibration/Anderson_DBS/dbs_single_pill_output.rds. bangkok and harlem are byte-identical.
.sp_candidates <- c("HPTN067/Results_bangkok/bangkok_dbs_single_pill_output.rds",
                    "HPTN067/Results_harlem/harlem_dbs_single_pill_output.rds")
.sp_file <- .sp_candidates[file.exists(.sp_candidates)][1]
if (is.na(.sp_file)) stop("DBS single_pill_output not found; generate HPTN067 dbs first (param.hptn067.dbs.R).")
message("Anderson calibration using DBS single-pill: ", .sp_file)
anderson.single.pill.output <- readRDS(.sp_file)
## Subsample the fine (delta_T=1) HPTN067 grid down to Anderson's output grid (delta_T=12).
## deSolve's ode() uses adaptive internal stepping, so tstep is only the OUTPUT spacing —
## these rows are value-identical to a delta_T=12 generation, just 12x smaller/faster.
anderson.single.pill.output <- anderson.single.pill.output[time %% anderson.delta_T == 0]

schedule.2dose <- dosing.schedule.weekly(2, anderson.drug.params, tmax = anderson.tmax, delta_T = anderson.delta_T) 
schedule.4dose <- dosing.schedule.weekly(4, anderson.drug.params, tmax = anderson.tmax, delta_T = anderson.delta_T) 
schedule.7dose <- dosing.schedule.weekly(7, anderson.drug.params, tmax = anderson.tmax, delta_T = anderson.delta_T) 
schedule.33.int <- schedule.7dose[dose.time%%(3*24)==0,] # 1 days on, 2 days off
schedule.67.int <- schedule.7dose[dose.time%%(3*24) %in% c(0,24),] # 2 days on, 1 day off
schedule.33.hol <- schedule.7dose[dose.time%%(3*7*24)<=7*24,] # 1 week on, 2 weeks off
schedule.67.hol <- schedule.7dose[dose.time%%(3*7*24)>7*24,] # 2 weeks on, 1 week off

anderson.multi.dosing.list <- list(
  "2dose"    = schedule.2dose,
  "4dose"    = schedule.4dose,
  "7dose"    = schedule.7dose,
  "33.int"   = schedule.33.int,
  "67.int"   = schedule.67.int,
  "33.hol"   = schedule.33.hol,
  "67.hol"   = schedule.67.hol
)

Vc_values_unique <- unique(anderson.single.pill.output[, .(iter, drug, Vc)])

anderson.multi.pill.outcomes <- list()

# Loop over each dosing schedule
for (name in names(anderson.multi.dosing.list)) {
  cat("Processing:", name, "\n")
  dosing_schedule <- anderson.multi.dosing.list[[name]]
  
  # Run simulation (low-memory, iter-batched: bit-identical to run.pk.ode.multipill but
  # far less RAM/time — needed because the reused HPTN067 single-pill is a fine, long grid)
  pk_output <- run.pk.ode.multipill.lowmem(
    anderson.single.pill.output,
    anderson.pk.state.table,
    dosing_schedule,
    tmax = anderson.tmax,
    tstep = anderson.delta_T,
    iter.batch = as.integer(Sys.getenv("ITER_BATCH", "50"))
  )
  
  # Merge Vc
  pk_output <- merge(pk_output, Vc_values_unique, by = c("iter", "drug"), all.x = TRUE)
  
  # Transform and add residual variability
  for (measure in measures) {
    state <- measure$state
    unit <- measure$unit
    
    n <- pk_output[state == state, .N]
    error <- rnorm(n, mean = 0, sd = 0.178)
    
    pk_output[state == state, transformed_value := (value / Vc * unit) * exp(error)]
  }
  
  # Summarize
  summarized <- calculate.target.outcomes(pk_output, state_ = c("DBS"), 
                            probs = c(0.03, 0.1, 0.25, 0.5, 0.75, 0.9, 0.97), 
                            include_mean = TRUE)
  
  # Save and clean
  anderson.multi.pill.outcomes[[name]] <- summarized
  rm(dosing_schedule, pk_output, summarized)
  gc()
}

saveRDS(anderson.multi.pill.outcomes, file = "calibration/Anderson_DBS/multi.outcomes.rds")


