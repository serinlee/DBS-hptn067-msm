## clean_hptn067.R
## ---------------------------------------------------------------------------
## Build the pipeline's cleaned input  ->  HPTN067/Data/HPTN067_cleaned_<loc>.csv
## from the two public HPTN 067 raw tables:
##   (A) PK concentrations  : UID, SITE, RANARM, VISIT, COLLTIME, SPCODE, DRUG,
##                            CONC, CONCUNIT, COLL_DAY
##   (B) Dosing/sex diary    : UID, SITE, RANARM, N_PILL, N_SEX_A, N_SEX_V,
##                            FUP_DAY, PILL_DAY, PILL_TIME*, SEX_V_TIME*, SEX_A_TIME*, ...
##
## Output is the LONG, one-row-per-event table consumed by
## get.dosing.schedules.from.ct() (R/util.R) and analysis.hptn067.*.R:
##   pub_id, RANarm, event_seconds, TYPE, drug, spcode, conc
##   TYPE in {"pill", "sexA", "sexV", "data collection"}
##
## TEMPLATE NOTE: the public column names/units are not final yet. Everything
## you may need to adjust lives in the CONFIG block below — edit the column-name
## maps to match the released files, then run from the repo root:
##     Rscript R/clean_hptn067.R harlem
## ---------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(readr)
})

# ============================== CONFIG =====================================
loc <- if (length(commandArgs(TRUE))) commandArgs(TRUE)[1] else "bangkok"

cfg <- list(
  # --- raw input files (edit paths to the released data) ---
  pk_file    = "HPTN067/Data/hptn067_pk_fmt.csv",     # table (A)
  diary_file = "HPTN067/Data/hptn067_pt_sa_fmt.csv",  # table (B)
  out_file   = sprintf("HPTN067/Data/HPTN067_cleaned_%s.csv", loc),

  # --- column-name maps (LHS = role used here, RHS = raw column name) ---
  pk_cols = c(uid = "UID", ranarm = "RANARM", spcode = "SPCODE",
              drug = "DRUG", conc = "CONC", unit = "CONCUNIT",
              day = "COLL_DAY", time = "COLLTIME"),
  diary_cols = c(uid = "UID", ranarm = "RANARM", day = "FUP_DAY",
                 n_pill = "N_PILL", n_sexA = "N_SEX_A", n_sexV = "N_SEX_V"),

  # --- site filtering: raw tables hold all sites; keep only this loc's SITE ---
  site_col = "SITE",
  site_map = c(harlem = "C", bangkok = "B"),
  # wide time columns (regex); 1 col per act. Leave a pattern empty if absent.
  pill_time_pattern = "^PILL_TIME[0-9]*$",
  sexA_time_pattern = "^SEX_A_TIME[0-9]*$",
  sexV_time_pattern = "^SEX_V_TIME[0-9]*$",

  # --- which (drug, specimen) the TFV model uses; others are dropped ---
  keep_measures = tibble::tribble(
    ~drug,    ~spcode,   ~expect_unit,
    "TFVDP",  "DBS",     "FMOL/PUNCH",       # DBS TFV-DP
    "TFVDP",  "PBMC",    "FMOL/10^6 CELLS",  # PBMC TFV-DP
    "TFV",    "Plasma",  "NG/ML"             # plasma TFV
  ),

  # --- specimen label normalisation (raw SPCODE -> canonical spcode used above) ---
  # e.g. Harlem (site C) records DBS as "Dried Blood Spot"; the model expects "DBS".
  spcode_map = c("Dried Blood Spot" = "DBS"),

  # --- RANarm label normalisation (raw -> pipeline label) ---
  ranarm_map = c("daily"        = "daily usage",
                 "event-driven" = "event-driven usage",
                 "time-driven"  = "time-driven usage"),

  # --- default clock time (seconds since midnight) for events with no time ---
  default_pill_seconds = 12 * 3600,  # noon
  default_sex_seconds  = 12 * 3600
)
# ===========================================================================

# hh:mm (or hh:mm:ss) -> seconds since midnight; NA-safe
hhmm_to_seconds <- function(x) {
  x <- trimws(as.character(x))
  x[x %in% c("", ".", "NA", "Unknown")] <- NA
  parts <- str_split(x, ":", simplify = TRUE)
  if (ncol(parts) < 2) return(rep(NA_real_, length(x)))
  h <- suppressWarnings(as.numeric(parts[, 1]))
  m <- suppressWarnings(as.numeric(parts[, 2]))
  s <- if (ncol(parts) >= 3) suppressWarnings(as.numeric(parts[, 3])) else 0
  s[is.na(s)] <- 0
  h * 3600 + m * 60 + s
}

# day number + clock-seconds -> absolute event_seconds (per-person zero is set
# later inside get.dosing.schedules.from.ct, so any consistent origin is fine)
to_event_seconds <- function(day, clock_seconds, default_seconds) {
  cs <- clock_seconds
  cs[is.na(cs)] <- default_seconds
  as.numeric(day) * 86400 + cs
}

map_ranarm <- function(x) {
  key <- tolower(trimws(as.character(x)))
  out <- unname(cfg$ranarm_map[key])
  ifelse(is.na(out), x, out)   # pass through unrecognised labels untouched
}

# keep only rows whose SITE matches the requested loc (harlem=C, bangkok=B)
filter_site <- function(df) {
  tgt <- cfg$site_map[[loc]]
  if (is.null(tgt) || !(cfg$site_col %in% names(df))) {
    warning("No SITE filter applied for loc='", loc, "' (site col/map missing).")
    return(df)
  }
  keep <- trimws(as.character(df[[cfg$site_col]])) == tgt
  df[keep & !is.na(keep), , drop = FALSE]
}

# ---- 1. PILL / SEX events from the diary table (B) -------------------------
build_diary_events <- function() {
  d  <- filter_site(read.csv(cfg$diary_file, check.names = FALSE, stringsAsFactors = FALSE))
  cc <- cfg$diary_cols
  pick_time_cols <- function(pat) if (nzchar(pat)) grep(pat, names(d), value = TRUE) else character(0)

  base <- tibble(
    pub_id = d[[cc["uid"]]],
    RANarm = map_ranarm(d[[cc["ranarm"]]]),
    day    = suppressWarnings(as.numeric(d[[cc["day"]]])),
    n_pill = suppressWarnings(as.numeric(d[[cc["n_pill"]]])),
    n_sexA = suppressWarnings(as.numeric(d[[cc["n_sexA"]]])),
    n_sexV = suppressWarnings(as.numeric(d[[cc["n_sexV"]]]))
  )

  # generic expander: one event row per recorded act, using wide time columns
  expand_events <- function(type_label, count_col, time_cols, default_sec) {
    rows <- which(base[[count_col]] >= 1 & !is.na(base[[count_col]]))
    if (!length(rows)) return(NULL)
    out <- lapply(rows, function(i) {
      n  <- base[[count_col]][i]
      tv <- if (length(time_cols))
        hhmm_to_seconds(unlist(d[i, time_cols], use.names = FALSE)) else numeric(0)
      tv <- tv[!is.na(tv)]
      if (!length(tv)) tv <- rep(default_sec, n)         # no time -> default
      if (length(tv) < n) tv <- c(tv, rep(default_sec, n - length(tv)))
      tibble(pub_id = base$pub_id[i], RANarm = base$RANarm[i],
             event_seconds = to_event_seconds(base$day[i], tv[seq_len(n)], default_sec),
             TYPE = type_label, drug = NA_character_, spcode = NA_character_,
             conc = NA_real_)
    })
    bind_rows(out)
  }

  bind_rows(
    expand_events("pill", "n_pill", pick_time_cols(cfg$pill_time_pattern), cfg$default_pill_seconds),
    expand_events("sexA", "n_sexA", pick_time_cols(cfg$sexA_time_pattern), cfg$default_sex_seconds),
    expand_events("sexV", "n_sexV", pick_time_cols(cfg$sexV_time_pattern), cfg$default_sex_seconds)
  )
}

# ---- 2. DATA-COLLECTION (measurement) events from the PK table (A) ---------
build_pk_events <- function() {
  p  <- filter_site(read.csv(cfg$pk_file, check.names = FALSE, stringsAsFactors = FALSE))
  cc <- cfg$pk_cols
  tibble(
    pub_id = p[[cc["uid"]]],
    RANarm = map_ranarm(p[[cc["ranarm"]]]),
    day    = suppressWarnings(as.numeric(p[[cc["day"]]])),
    clock  = hhmm_to_seconds(p[[cc["time"]]]),
    drug   = toupper(trimws(p[[cc["drug"]]])),
    spcode = { sp <- trimws(p[[cc["spcode"]]])                       # normalise specimen labels
               m <- cfg$spcode_map[sp]; ifelse(is.na(m), sp, unname(m)) },
    conc   = suppressWarnings(as.numeric(p[[cc["conc"]]])),
    unit   = toupper(trimws(p[[cc["unit"]]]))
  ) %>%
    # keep only the (drug, specimen) the model uses
    semi_join(cfg$keep_measures %>% mutate(drug = toupper(drug)),
              by = c("drug", "spcode")) %>%
    # TODO: if released units differ from `expect_unit`, convert `conc` here.
    mutate(
      TYPE = "data collection",
      event_seconds = to_event_seconds(day, clock, cfg$default_pill_seconds)
    ) %>%
    select(pub_id, RANarm, event_seconds, TYPE, drug, spcode, conc)
}

# ---- 3. Combine, order, write ---------------------------------------------
main <- function() {
  stopifnot(file.exists(cfg$pk_file), file.exists(cfg$diary_file))
  cleaned <- bind_rows(build_diary_events(), build_pk_events()) %>%
    filter(!is.na(pub_id), !is.na(event_seconds)) %>%
    arrange(RANarm, pub_id, event_seconds) %>%
    select(pub_id, RANarm, event_seconds, TYPE, drug, spcode, conc)

  # Drop individuals with NO dosing events (0 pills): they have nothing to simulate and
  # produce empty/degenerate outcomes downstream.
  dosed_ids <- cleaned %>% filter(TYPE == "pill") %>% distinct(pub_id) %>% pull(pub_id)
  n_drop <- dplyr::n_distinct(cleaned$pub_id) - length(dosed_ids)
  if (n_drop > 0) cat("  dropping", n_drop, "individual(s) with 0 dosing events\n")
  cleaned <- cleaned %>% filter(pub_id %in% dosed_ids)

  dir.create(dirname(cfg$out_file), recursive = TRUE, showWarnings = FALSE)
  write.csv(cleaned, cfg$out_file, row.names = FALSE)

  # ---- sanity report ----
  req <- c("pub_id", "RANarm", "event_seconds", "TYPE", "drug", "spcode", "conc")
  cat("Wrote", cfg$out_file, "\n")
  cat("  rows        :", nrow(cleaned), "\n")
  cat("  individuals :", dplyr::n_distinct(cleaned$pub_id), "\n")
  cat("  TYPE counts :", paste(names(table(cleaned$TYPE)),
                               table(cleaned$TYPE), sep = "=", collapse = ", "), "\n")
  miss <- setdiff(req, names(cleaned))
  if (length(miss)) stop("Missing required columns: ", paste(miss, collapse = ", "))
  if (!any(cleaned$TYPE == "pill"))
    warning("No 'pill' events produced — check diary column map / N_PILL.")
  invisible(cleaned)
}

if (!interactive()) main()
