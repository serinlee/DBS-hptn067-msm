## run.hptn067.R
## Multi-dose PK simulation per individual, parallel + CHECKPOINTED.
## Runs on one multi-core machine: parallel::mclapply spreads individuals across cores.
## Each individual is saved as soon as it finishes (Results_<loc>/ckpt_<type>/<pub_id>.rds),
## so if the job stops you just re-run the SAME command — only the missing individuals run.
## When every individual is done, the per-individual files are assembled into the final
##   Results_<loc>/<loc>_<type>_multi_pill_output.rds
##
## Usage (from repo root):
##   Rscript HPTN067/run.hptn067.R <loc> <type> [<cores>] [<iter_batch>]
##   e.g. Rscript HPTN067/run.hptn067.R bangkok pbmc 32 25
##   env equivalents: LOC, TYPE, CORES (or SLURM_CPUS_PER_TASK), ITER_BATCH
##
## Memory knob: ITER_BATCH = simulations processed per pass (BIGGER = faster + more RAM).
##   per-worker RAM ~ max_doses x ITER_BATCH x grid.  total RAM ~ cores x per-worker.
##   Keep total under your machine's RAM. Good starting points: pbmc 25, dbs 50.

source("R/util.R")
suppressPackageStartupMessages(library(parallel))

getenv <- function(k, d) { v <- Sys.getenv(k); if (nzchar(v)) v else d }
args   <- commandArgs(trailingOnly = TRUE)

loc        <- if (length(args) >= 1) args[1] else getenv("LOC", "harlem")
type       <- if (length(args) >= 2) args[2] else getenv("TYPE", "pbmc")
n_cores    <- as.integer(if (length(args) >= 3) args[3] else getenv("CORES", getenv("SLURM_CPUS_PER_TASK", as.character(detectCores()))))
iter_batch <- as.integer(if (length(args) >= 4) args[4] else getenv("ITER_BATCH", "25"))
if (is.na(n_cores)    || n_cores    < 1) n_cores    <- 1L
if (is.na(iter_batch) || iter_batch < 1) iter_batch <- 25L

cat(sprintf("[run] loc=%s type=%s cores=%d iter_batch=%d\n", loc, type, n_cores, iter_batch))

## ---------- inputs ----------
source(paste0("HPTN067/param.hptn067.", type, ".R"))
## re-assert loc/type from the args AFTER sourcing param (defensive: a sourced param file
## must never silently change which location we run).
loc  <- if (length(args) >= 1) args[1] else getenv("LOC", "harlem")
type <- if (length(args) >= 2) args[2] else getenv("TYPE", "pbmc")

sp_path <- paste0("HPTN067/Results_", loc, "/", loc, "_", type, "_single_pill_output.rds")
vc_path <- paste0("HPTN067/Results_", loc, "/", loc, "_", type, "_vc.rds")
cl_path <- paste0("HPTN067/Data/HPTN067_cleaned_", loc, ".csv")
cat(sprintf("[run] inputs: %s | %s\n", sp_path, cl_path))   # so you can SEE which loc is read
sampled.single.pill.output <- readRDS(sp_path)
sampled.vc                 <- readRDS(vc_path)
dosing.schedules <- get.dosing.schedules.from.ct(cl_path, measures)$dosing.schedules
pub_ids <- dosing.schedules$pub_id
num_tot <- length(pub_ids)

## ---------- checkpoint dir ----------
res_root <- paste0("HPTN067/Results_", loc)
ckpt_dir <- file.path(res_root, paste0("ckpt_", type))
dir.create(ckpt_dir, recursive = TRUE, showWarnings = FALSE)
ckpt_file <- function(p) file.path(ckpt_dir, paste0(p, ".rds"))

done <- file.exists(vapply(pub_ids, ckpt_file, ""))
todo <- which(!done)
cat(sprintf("[run] %d individuals: %d done, %d to run\n", num_tot, sum(done), length(todo)))

## ---------- per-individual computation + checkpoint ----------
run_one <- function(i) {
  out_f <- ckpt_file(pub_ids[i])
  if (file.exists(out_f)) return(TRUE)                       # already checkpointed
  sched <- dosing.schedule.dynamic(dosing.schedules$pill_times[[i]], drug.params, delta_T, tmax)
  out   <- run.pk.ode.multipill.lowmem(sampled.single.pill.output, pk.state.table, sched, tmax, delta_T, iter.batch = iter_batch)
  out   <- merge(out, sampled.vc, by = c("iter", "drug"))
  for (measure in measures) { state <- measure$state; unit <- measure$unit
    out[state == state, transformed_value := value / Vc * unit] }
  res <- calculate.target.outcomes(out, sapply(measures, function(x) x$state))
  tmp <- paste0(out_f, ".tmp")                               # atomic write
  saveRDS(res, tmp); file.rename(tmp, out_f)
  TRUE
}

if (length(todo) > 0) {
  t0 <- Sys.time()
  status <- mclapply(todo,
                     function(i) tryCatch({ run_one(i); "ok" },
                                          error = function(e) paste0("ERR:", conditionMessage(e))),
                     mc.cores = n_cores, mc.preschedule = FALSE)
  el <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  fails <- todo[!vapply(status, function(s) identical(s, "ok"), logical(1))]
  cat(sprintf("[run] ran %d individuals in %.1f min (%d failed)\n", length(todo), el, length(fails)))
  if (length(fails)) {
    cat("[run] failures (re-run to retry — finished ones are kept):\n")
    for (j in seq_along(fails)) cat(sprintf("   %s : %s\n", pub_ids[fails[j]], status[[which(todo == fails[j])]]))
  }
}

## ---------- assemble final file once everything is done ----------
done <- file.exists(vapply(pub_ids, ckpt_file, ""))
if (all(done)) {
  res_all <- lapply(pub_ids, function(p) readRDS(ckpt_file(p)))
  names(res_all) <- pub_ids
  final <- file.path(res_root, paste0(loc, "_", type, "_multi_pill_output.rds"))
  saveRDS(res_all, final)
  cat(sprintf("[run] ALL %d done -> wrote %s\n", num_tot, final))
  cat(sprintf("[run] (checkpoints kept in %s — delete to force a fresh run)\n", ckpt_dir))
} else {
  cat(sprintf("[run] %d/%d done. Re-run the SAME command to resume the remaining %d.\n",
              sum(done), num_tot, sum(!done)))
}
