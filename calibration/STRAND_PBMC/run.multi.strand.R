## Description: Run standard dosing regimen results, based on PBMC single pill outcomes
# Source: Anderson, Peter L., et al. "Emtricitabine-tenofovir concentrations and pre-exposure prophylaxis efficacy in men who have sex with men." Science translational medicine 4.151 (2012): 151ra125-151ra125.

source("R/PKmodel.R")
source("R/util.R")
source("calibration/STRAND_PBMC/param.strand.R")

set.seed(12345)  # for reproducibility
## PBMC single-pill profiles are location-independent (same burns model + seed); reuse the
## HPTN067 pbmc single-pill output instead of a separate pbmc_single_pill_output.rds.
## bangkok and harlem are byte-identical. The filter below keeps only what STRAND needs.
.sp_candidates <- c("HPTN067/Results_bangkok/bangkok_pbmc_single_pill_output.rds",
                    "HPTN067/Results_harlem/harlem_pbmc_single_pill_output.rds")
.sp_file <- .sp_candidates[file.exists(.sp_candidates)][1]
if (is.na(.sp_file)) stop("PBMC single_pill_output not found; generate HPTN067 pbmc first (param.hptn067.pbmc.R).")
message("STRAND calibration using PBMC single-pill: ", .sp_file)
strand.single.pill.output <- readRDS(.sp_file)
## Keep only what STRAND needs, and subsample the fine grid to STRAND's output spacing
## (delta_T): value-identical to a native delta_T generation (deSolve adaptive stepping), faster.
strand.single.pill.output <- strand.single.pill.output[time <= strand.tmax & state == 'X4' & time %% strand.delta_T == 0, ]

schedule.7dose <- dosing.schedule.weekly(7, strand.drug.params, tmax = strand.tmax-24, delta_T = strand.delta_T)
schedule.2dose <- schedule.7dose[floor(dose.time / 24) %% 7 %in% c(1, 2), ]  # days 1 and 2 per week
schedule.4dose <- schedule.7dose[floor(dose.time / 24) %% 7 %in% c(0, 1, 3, 4), ]  # days 0,1,3,4 per week

strand.multi.dosing.list <- list(
  "2dose"    = schedule.2dose,
  "4dose"    = schedule.4dose,
  "7dose"    = schedule.7dose
)

Vc_values_unique <- unique(strand.single.pill.output[, .(iter, drug, Vc)])

strand.multi.pill.outcomes <- list()

# Loop over each dosing schedule
for (name in names(strand.multi.dosing.list)) {
  cat("Processing:", name, "\n")
  dosing_schedule <- strand.multi.dosing.list[[name]]
  
  # Run simulation (low-memory, iter-batched: bit-identical, far less RAM/time)
  pk_output <- run.pk.ode.multipill.lowmem(
    strand.single.pill.output,
    strand.pk.state.table,
    dosing_schedule,
    tmax = strand.tmax,
    tstep = strand.delta_T,
    iter.batch = as.integer(Sys.getenv("ITER_BATCH", "50"))
  )
  
  # Merge Vc
  pk_output <- merge(pk_output, Vc_values_unique, by = c("iter", "drug"), all.x = TRUE)
  
  # Transform and add residual variability
  for (measure in measures) {
    state <- measure$state
    unit <- measure$unit
    sd <- measure$sd
    
    n <- pk_output[state == state, .N]
    error <- rnorm(n, mean = 0, sd = sd)
    
    pk_output[state == state, transformed_value := (value / Vc * unit) * exp(error)]
  }
  
  # Summarize
  summarized <- calculate.target.outcomes(pk_output, state_ = c("X4"), 
                            probs = c(0.1, 0.25, 0.5, 0.75, 0.9), 
                            include_mean = TRUE)
  
  # Save and clean
  strand.multi.pill.outcomes[[name]] <- summarized
  rm(dosing_schedule, pk_output, summarized)
  gc()
}

saveRDS(strand.multi.pill.outcomes, file = "calibration/STRAND_PBMC/multi.outcomes.rds")


