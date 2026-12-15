#!/usr/bin/env Rscript
# Goat River observations, VIC simulations and climate records
#
#   Rscript get_data.R
#   Rscript get_data.R --input=study_inputs --refresh
#
# Keep analysis.R beside this script. Both use the same file readers,
# model names, climate calendars and station coordinates.

project_dir <- local({
  paths <- unlist(lapply(rev(sys.frames()), function(frame) {
    path <- if (!is.null(frame$ofile)) frame$ofile else frame$file
    if (is.character(path) && length(path) == 1L) path
  }))
  arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  paths <- c(paths, sub("^--file=", "", arg))
  paths <- c(paths, gsub("~+~", " ", paths, fixed = TRUE))
  paths <- paths[file.exists(paths) & !dir.exists(paths)]
  if (length(paths)) dirname(normalizePath(paths[1L])) else getwd()
})

study <- new.env(parent = globalenv())
analysis_path <- file.path(project_dir, "analysis.R")
if (!file.exists(analysis_path)) {
  stop("Keep analysis.R and get_data.R in the same folder.")
}
sys.source(analysis_path, envir = study)

get_data <- function(input_dir = file.path(project_dir, "study_inputs"), refresh = FALSE) {
  required <- c("jsonlite", "xml2", "curl", "ncdf4", "sf", "png")
  missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) {
    stop("Missing R packages: ", paste(missing, collapse = ", "))
  }

  dir.create(input_dir, recursive = TRUE, showWarnings = FALSE)
  root <- normalizePath(input_dir, mustWork = TRUE)
  obs <- file.path(root, "Fresh_Observations")
  dir.create(obs, recursive = TRUE, showWarnings = FALSE)

  if (refresh || !creston_cache_complete(root)) {
    message("Getting the Creston climate records.")
    fetch_creston(obs, refresh = refresh)
  }
  if (refresh || !gauge_cache_complete(root)) {
    message("Getting daily discharge for the Goat River, Arrow Creek and Sullivan Creek.")
    fetch_wsc(obs, refresh = refresh)
  }
  check_station_files(root)
  target <- study$creston_target(obs)
  message("Matching climate and routed discharge for both SSP archives.")
  download_cmip6(file.path(root, "Goat_CMIP6_Inputs"), refresh = refresh, target = target)
  cache_figure_inputs(root)
  message("Inputs saved in ", root)
  message("Run Rscript analysis.R ", shQuote(root))
  invisible(root)
}

# Routed VIC discharge and realizations ----
#
# Sources:
# Hydrology: Pacific Climate Impacts Consortium, University of Victoria (May 2026),
# VIC-GL-Raven MBCn CMIP6: Vector Hydrologic Model Output.
# https://www.uvic.ca/pcic/data-analysis-tools/data-portal/hydrology-vector/
# https://services.pacificclimate.org/hydromosaic/outlets/5025197
# Canadian Lake and River Hydrofabric v1.1 matches WSC 08NH004 to SubId
# 5025197 (modelled drainage 1,210.40 km2; gauge drainage 1,210 km2):
# https://hydrology.uwaterloo.ca/CLRH/data/08NH004.zip
# Climate: ECCC/PCIC CanDCS-M6 daily point data via PAVICS.
# https://climate-scenarios.canada.ca/?page=CanDCS6-notes
# https://climatedata.ca/resource/snowfall-data-user-guide/
# https://open.canada.ca/data/en/dataset/f8a8af92-3478-4653-8340-fcc0cd665e10

flow_publish <- function(source, target) {
  if (!file.rename(source, target)) {
    stop("Could not replace ", target, " with a validated file.")
  }
}

flow_cached <- function(url, path, validate, refresh, expected_md5 = NULL) {
  if (file.exists(path) && !refresh) {
    cached <- tryCatch(
      {
        if (!is.null(expected_md5) && !identical(unname(tools::md5sum(path)), expected_md5)) {
          stop("File checksum differs from the previous successful run.")
        }
        validate(path)
      },
      error = function(e) {
        message("Replacing invalid flow cache ", basename(path), ": ", conditionMessage(e))
        NULL
      }
    )
    if (!is.null(cached)) return(cached)
  }
  temporary <- tempfile("pcic-flow-", tmpdir = dirname(path))
  on.exit(unlink(temporary), add = TRUE)
  for (attempt in seq_len(3L)) {
    result <- tryCatch(
      {
        status <- suppressWarnings(utils::download.file(
          url,
          temporary,
          quiet = TRUE,
          method = "libcurl",
          mode = "wb"
        ))
        if (status != 0L || file.size(temporary) == 0) {
          stop("Empty or unsuccessful download.")
        }
        validate(temporary)
      },
      error = identity
    )
    if (!inherits(result, "error")) {
      flow_publish(temporary, path)
      return(result)
    }
    if (attempt < 3L) Sys.sleep(2^(attempt - 1L))
  }
  stop("Could not obtain valid flow data from ", url, ": ", conditionMessage(result))
}

flow_catalog <- function(file, reach) {
  doc <- jsonlite::fromJSON(file)
  if (!identical(as.character(doc$id), reach)) {
    stop("Reach catalog ID mismatch.")
  }
  x <- doc$timeseries
  fields <- c("id", "data_uri", "start_time", "end_time", "num_times", "model", "scenario", "variable")
  if (!is.data.frame(x) || !all(fields %in% names(x))) {
    stop("Unrecognized reach catalog.")
  }
  model_names <- study$ARCHIVE_MODELS
  is_reference <- x$model == "PNWNAmet" & x$scenario == "historical"
  is_projection <- x$model %in%
    model_names &
    x$scenario %in% c("historical, ssp245", "historical, ssp585")
  x <- x[x$variable == "streamflow" & (is_reference | is_projection), , drop = FALSE]
  scenario <- sub("^historical, ", "", x$scenario)
  series <- paste(x$model, scenario, sep = "_")
  expected <- c(
    "PNWNAmet_historical",
    as.vector(outer(model_names, c("ssp245", "ssp585"), paste, sep = "_"))
  )
  if (anyDuplicated(series) || !setequal(series, expected)) {
    stop("Missing or duplicated expected streamflow series in the PCIC catalog.")
  }
  is_reference <- x$model == "PNWNAmet"
  end <- ifelse(is_reference, "2012-12-31", "2100-12-31")
  expected_n <- as.integer(as.Date(end) - as.Date("1950-01-01")) + 1L
  id <- as.character(x$id)
  uri <- paste0("/outlets/", reach, "/timeseries/", id, "/data")
  if (
    anyDuplicated(id) ||
      any(!grepl("^[0-9]+$", id)) ||
      any(x$data_uri != uri) ||
      any(x$start_time != "1950-01-01") ||
      any(x$end_time != end) ||
      any(x$num_times != expected_n)
  ) {
    stop("Unexpected streamflow series identifier, dates or day count in reach catalog.")
  }
  out <- data.frame(
    Reach = reach,
    Model = x$model,
    Scenario = scenario,
    Series = series,
    CatalogScenario = x$scenario,
    TimeSeriesID = id,
    Start = x$start_time,
    End = x$end_time,
    Days = expected_n,
    Units = "m3/s",
    SourceURL = paste0("https://services.pacificclimate.org/hydromosaic", uri, "?format=csv"),
    stringsAsFactors = FALSE
  )
  out[order(out$Scenario, out$Model), , drop = FALSE]
}

fetch_flow <- function(out_dir, refresh = FALSE, reach_id = "5025197", models = NULL, workers = 1L) {
  if (!requireNamespace("jsonlite", quietly = TRUE)) {
    stop("Install the R package jsonlite.")
  }
  reach <- as.character(reach_id)
  if (length(reach) != 1L || !grepl("^[0-9]+$", reach)) {
    stop("Invalid PCIC reach ID.")
  }
  if (is.null(models)) {
    models <- study$ARCHIVE_MODELS
  }
  if (
    !length(models) || anyNA(models) || anyDuplicated(models) || !all(models %in% study$ARCHIVE_MODELS)
  ) {
    stop("Unrecognized, duplicated, or empty model selection.")
  }
  if (length(workers) != 1L || is.na(workers) || workers < 1 || workers != as.integer(workers)) {
    stop("workers must be a positive integer.")
  }
  old_options <- options(timeout = max(180, getOption("timeout", 60)))
  on.exit(options(old_options), add = TRUE)
  dest <- file.path(out_dir, "Flow")
  raw_dir <- file.path(dest, "raw", reach)
  if (!dir.exists(raw_dir) && !dir.create(raw_dir, recursive = TRUE)) {
    stop("Cannot create ", raw_dir)
  }
  catalog_url <- paste0("https://services.pacificclimate.org/hydromosaic/outlets/", reach)
  catalog_file <- file.path(raw_dir, "catalog.json")
  manifest <- flow_cached(catalog_url, catalog_file, function(file) flow_catalog(file, reach), refresh)
  manifest <- manifest[manifest$Model %in% c("PNWNAmet", models), , drop = FALSE]
  manifest$RawFile <- file.path(
    "raw",
    reach,
    paste0(manifest$Series, "_", manifest$TimeSeriesID, ".csv")
  )
  manifest$CatalogURL <- catalog_url
  manifest$Product <- "PCIC VIC-GL-Raven MBCn CMIP6 Vector Hydrologic Model Output (2026)"
  previous_file <- file.path(dest, "flow_manifest.csv")
  prior <- if (file.exists(previous_file)) {
    tryCatch(utils::read.csv(previous_file, stringsAsFactors = FALSE), error = function(e) NULL)
  }
  staged <- tempfile("flow-results-", tmpdir = dest)
  if (!dir.create(staged)) {
    stop("Cannot stage flow files.")
  }
  on.exit(unlink(staged, recursive = TRUE), add = TRUE)
  fetch <- function(i) {
    row <- manifest[i, , drop = FALSE]
    raw_path <- file.path(dest, row$RawFile)
    expected_md5 <- NULL
    if (!is.null(prior) && all(c("RawFile", "MD5") %in% names(prior))) {
      j <- match(row$RawFile, prior$RawFile)
      if (!is.na(j)) expected_md5 <- prior$MD5[j]
    }
    message("Flow ", row$Series)
    x <- flow_cached(
      row$SourceURL,
      raw_path,
      function(file) study$read_pcic_flow(file, row),
      refresh,
      expected_md5
    )
    part <- file.path(staged, paste0(row$Series, ".rds"))
    saveRDS(x, part, compress = FALSE)
    unname(tools::md5sum(raw_path))
  }
  n <- seq_len(nrow(manifest))
  checks <- if (workers > 1L && .Platform$OS.type != "windows") {
    parallel::mclapply(n, fetch, mc.cores = min(as.integer(workers), length(n)), mc.preschedule = FALSE)
  } else {
    lapply(n, fetch)
  }
  failed <- !vapply(
    checks,
    function(x) is.character(x) && !inherits(x, "try-error") && length(x) == 1L,
    logical(1)
  )
  if (any(failed)) {
    stop("Incomplete flow downloads: ", paste(manifest$Series[failed], collapse = ", "))
  }
  manifest$MD5 <- unlist(checks, use.names = FALSE)
  manifest$RawBytes <- file.size(file.path(dest, manifest$RawFile))
  write_daily <- function(indices, filename) {
    con <- gzfile(file.path(staged, filename), "wt")
    on.exit(close(con), add = TRUE)
    for (j in seq_along(indices)) {
      i <- indices[j]
      x <- readRDS(file.path(staged, paste0(manifest$Series[i], ".rds")))
      utils::write.table(x, con, sep = ",", row.names = FALSE, col.names = j == 1L, quote = FALSE)
    }
  }
  reference <- manifest$Model == "PNWNAmet"
  write_daily(which(reference), "streamflow_reference.csv.gz")
  write_daily(which(!reference), "streamflow_scenarios.csv.gz")
  utils::write.csv(manifest, file.path(staged, "flow_manifest.csv"), row.names = FALSE)
  for (name in c("streamflow_reference.csv.gz", "streamflow_scenarios.csv.gz", "flow_manifest.csv")) {
    flow_publish(file.path(staged, name), file.path(dest, name))
  }
  row.names(manifest) <- NULL
  manifest
}

# Identify the CMIP6 forcing member directly from PCIC's native routed-flow file.
# All MetadataFile paths in the manifest are relative to out_dir.
member_read <- function(path, row, csv_flow) {
  nc <- ncdf4::nc_open(path)
  on.exit(ncdf4::nc_close(nc), add = TRUE)
  a <- ncdf4::ncatt_get(nc, 0)
  field <- function(name) {
    x <- a[[name]]
    if (length(x) != 1L || is.na(x) || !nzchar(as.character(x))) {
      stop("Missing native NetCDF attribute ", name)
    }
    as.character(x)
  }
  prefix <- "hydromodel__downscaling__GCM__"
  if (
    field("project_id") != "CMIP6" ||
      field(paste0(prefix, "model_id")) != row$Model ||
      field(paste0(prefix, "experiment_id")) != row$CatalogScenario ||
      field("hydromodel__downscaling__method_id") != "MBCn" ||
      field("method_id") != "Raven"
  ) {
    stop("Native product, model, scenario or method differs from the requested series")
  }
  # PCIC spells its initialization attribute "initializaton_index".
  init <- if (paste0(prefix, "initializaton_index") %in% names(a)) {
    "initializaton_index"
  } else {
    "initialization_index"
  }
  keys <- paste0(prefix, c("realization", init, "physics_index", "forcing_index"))
  ind <- vapply(keys, field, character(1), USE.NAMES = FALSE)
  if (!all(grepl("^[1-9][0-9]*$", ind))) {
    stop("Invalid CMIP6 variant indices")
  }
  member <- paste0(c("r", "i", "p", "f"), ind, collapse = "")
  history <- field("history")
  matches <- gregexpr("streamflow_day_[A-Za-z0-9_-]+[.]nc", history, perl = TRUE)
  files <- unique(regmatches(history, matches)[[1]])
  expected <- sprintf(
    "streamflow_day_Raven_%s_%s_%s_%s-%s_%s.nc",
    row$Model,
    row$Scenario,
    member,
    substr(row$Start, 1, 4),
    substr(row$End, 1, 4),
    tolower(field("domain"))
  )
  if (!identical(files, expected)) {
    stop("Native history filename disagrees with the model, scenario or member attributes")
  }
  if (!identical(as.character(ncdf4::ncvar_get(nc, "basin_name")), as.character(row$Reach))) {
    stop("Native NetCDF outlet differs from requested reach")
  }
  expected_time <- seq_len(row$Days) - 1L
  if (
    nc$dim$time$units != paste("days since", row$Start, "00:00:00") ||
      nc$dim$time$calendar != "gregorian" ||
      !identical(as.numeric(ncdf4::ncvar_get(nc, "time")), as.numeric(expected_time)) ||
      ncdf4::ncatt_get(nc, "streamflow", "units")$value != "m**3 s**-1"
  ) {
    stop("Unexpected native daily time axis or units")
  }
  q <- as.numeric(ncdf4::ncvar_get(nc, "streamflow"))
  # The two source encodings, decimal text and doubles, can differ by one ULP.
  if (
    length(q) != length(csv_flow) ||
      any(!is.finite(q)) ||
      any(abs(q - csv_flow) > 4 * .Machine$double.eps * pmax(1, abs(q)))
  ) {
    stop("Native daily streamflow values disagree with the outlet CSV")
  }
  data.frame(
    Series = row$Series,
    Model = row$Model,
    Scenario = row$Scenario,
    FlowRealization = member,
    FlowSourceFilename = files,
    Reach = as.character(row$Reach),
    TimeSeriesID = row$TimeSeriesID,
    NativeExperiment = field(paste0(prefix, "experiment_id")),
    RoutingModel = field("method_id"),
    HydrologicModel = field("hydromodel__method_id"),
    Downscaling = field("hydromodel__downscaling__method_id"),
    ForcingPostprocessing = field("hydromodel__downscaling__postprocessing_method_id"),
    VerifiedFlowDays = length(q),
    stringsAsFactors = FALSE
  )
}

fetch_members <- function(out_dir, flow, refresh = FALSE) {
  for (pkg in c("curl", "jsonlite", "ncdf4")) {
    if (!requireNamespace(pkg, quietly = TRUE)) stop("Install the R package ", pkg)
  }
  flow <- flow[flow$Scenario %in% c("ssp245", "ssp585"), , drop = FALSE]
  if (!nrow(flow) || anyDuplicated(flow$Series)) {
    stop("Need unique scenario rows from the flow manifest")
  }
  endpoint <- "https://services.pacificclimate.org/hydromosaic/bulk-downloads"
  fetch <- function(i) {
    row <- flow[i, , drop = FALSE]
    rel <- file.path("Flow", "raw", as.character(row$Reach), "native", paste0(row$Series, ".nc"))
    path <- file.path(out_dir, rel)
    dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
    raw_csv <- file.path(out_dir, "Flow", row$RawFile)
    csv_flow <- utils::read.csv(raw_csv, skip = 7, header = FALSE, colClasses = c("NULL", "numeric"))[[
      1
    ]]
    if (length(csv_flow) != row$Days || any(!is.finite(csv_flow))) {
      stop("Invalid flow CSV ", raw_csv)
    }
    validate <- function(file) member_read(file, row, csv_flow)
    request <- jsonlite::toJSON(
      list(
        subids = list(as.character(row$Reach)),
        model = row$Model,
        scenario = row$CatalogScenario,
        variable = "streamflow",
        format = "netcdf"
      ),
      auto_unbox = TRUE
    )
    result <- if (file.exists(path) && !refresh) {
      tryCatch(validate(path), error = function(e) {
        message("Replacing invalid native flow file for ", row$Series, ": ", conditionMessage(e))
        NULL
      })
    }
    if (is.null(result)) {
      tmp <- tempfile("pcic-native-", tmpdir = dirname(path), fileext = ".nc")
      on.exit(unlink(tmp), add = TRUE)
      for (attempt in seq_len(3L)) {
        result <- tryCatch(
          {
            h <- curl::new_handle(
              postfields = as.character(request),
              timeout = 240L,
              connecttimeout = 30L
            )
            curl::handle_setheaders(
              h,
              "Content-Type" = "application/json",
              "Accept" = "application/x-netcdf"
            )
            response <- curl::curl_fetch_disk(endpoint, tmp, handle = h)
            if (response$status_code != 200L) {
              stop("PCIC bulk HTTP status ", response$status_code)
            }
            validate(tmp)
          },
          error = identity
        )
        if (!inherits(result, "error")) {
          break
        }
        if (attempt < 3L) Sys.sleep(2^(attempt - 1L))
      }
      if (inherits(result, "error")) {
        stop("Could not verify native member for ", row$Series, ": ", conditionMessage(result))
      }
      if (!file.rename(tmp, path)) stop("Could not commit native NetCDF ", path)
    }
    result$MetadataFile <- rel
    result$MetadataMD5 <- unname(tools::md5sum(path))
    result$MetadataEndpoint <- endpoint
    result$MetadataPOST <- as.character(request)
    result
  }
  manifest <- do.call(rbind, lapply(seq_len(nrow(flow)), fetch))
  dest <- file.path(out_dir, "Flow")
  tmp <- tempfile("members-", tmpdir = dest)
  on.exit(unlink(tmp), add = TRUE)
  utils::write.csv(manifest, tmp, row.names = FALSE)
  if (!file.rename(tmp, file.path(dest, "flow_member_manifest.csv"))) {
    stop("Could not commit the native member manifest")
  }
  manifest
}


# Climate series in the native model calendars ----
#
# Process 360-day records before matching years to Gregorian dates.
# Amounts are millimetres of water equivalent. Leave fractions undefined on dry days.
precip_phase <- function(daily) {
  total <- daily$Precip_mm
  solid <- daily$Snow_mm
  if (
    !is.numeric(total) ||
      !is.numeric(solid) ||
      !length(total) ||
      length(total) != length(solid) ||
      any(!is.finite(total)) ||
      any(!is.finite(solid))
  ) {
    stop("Invalid total or solid precipitation in the daily climate download.")
  }
  # Allow for finite storage precision of independently encoded daily fields.
  tolerance <- 1e-4 + 1e-6 * abs(total)
  if (any(total < 0) || any(solid < -tolerance | solid - total > tolerance)) {
    stop("Solid and total precipitation violate mass balance. Verify the input fields and units.")
  }
  # Preserve archived precipitation as read, and constrain only derived quantities.
  snow_for_balance <- pmax(0, pmin(total, solid))
  daily$Rain_mm <- total - snow_for_balance
  wet <- total > 0
  daily$Snow_fraction <- NA_real_
  daily$Rain_fraction <- NA_real_
  daily$Snow_fraction[wet] <- snow_for_balance[wet] / total[wet]
  daily$Rain_fraction[wet] <- daily$Rain_mm[wet] / total[wet]
  daily
}

# CanDCS-M6 daily point climate, matched to the requested routed-flow model/SSP.
# The PAVICS NetCDF Subset Service returns physical units and native-calendar dates.
# Output files are relative to the selected output directory.
climate_download <- function(url, dest) {
  last_error <- NULL
  for (attempt in 1:3) {
    last_error <- tryCatch(
      {
        status <- utils::download.file(url, dest, method = "libcurl", mode = "wb", quiet = TRUE)
        if (status != 0L || !file.exists(dest) || file.size(dest) == 0) {
          stop("Empty response")
        }
        NULL
      },
      error = identity
    )
    if (is.null(last_error)) {
      return(invisible(dest))
    }
    if (attempt < 3L) Sys.sleep(attempt * 2)
  }
  stop("Download failed: ", url, "\n", conditionMessage(last_error), call. = FALSE)
}

climate_replace <- function(staged, path) {
  if (!file.rename(staged, path)) stop("Cannot publish climate file ", path)
}

climate_axis <- function(doc, name) {
  node <- xml2::xml_find_first(doc, sprintf("//axis[@name='%s']/values", name))
  meta <- xml2::xml_attrs(node)
  if (!identical(unname(meta["spacing"]), "regularPoint")) {
    stop("Irregular ", name, " axis")
  }
  vals <- as.numeric(meta[c("start", "end", "resolution", "npts")])
  if (any(!is.finite(vals)) || vals[3] <= 0 || vals[4] < 1) {
    stop("Invalid ", name, " axis")
  }
  list(start = vals[1], end = vals[2], step = vals[3], size = vals[4])
}

climate_nearest <- function(value, axis) {
  index <- round((value - axis$start) / axis$step)
  if (index < 0 || index >= axis$size) {
    stop("Point outside CanDCS grid")
  }
  axis$start + index * axis$step
}

climate_input <- function(path, dates, latitude, longitude) {
  # NCSS headers identify units and the nearest grid cell returned. The subset
  # is a single point. NCSS can truncate coordinate labels to three decimals.
  x <- utils::read.csv(
    path,
    check.names = FALSE,
    colClasses = c("character", "NULL", "numeric", "numeric", rep("numeric", 4)),
    stringsAsFactors = FALSE
  )
  expected <- c(
    "time",
    "latitude[unit=degrees_north]",
    "longitude[unit=degrees_east]",
    "pr[unit=kg m-2 d-1]",
    "prsn[unit=kg m-2 d-1]",
    "tasmax[unit=degC]",
    "tasmin[unit=degC]"
  )
  if (!identical(names(x), expected)) {
    stop("Unexpected NCSS variables, order or units: ", paste(names(x), collapse = ", "))
  }
  if (!identical(substr(x[[1]], 1, 10), dates)) {
    stop("Incomplete or unordered native-calendar climate series")
  }
  if (anyNA(x) || !all(is.finite(as.matrix(x[-1])))) {
    stop("Missing or invalid values at climate point")
  }
  if (any(abs(x[[2]] - latitude) > 0.001001) || any(abs(x[[3]] - longitude) > 0.001001)) {
    stop("NCSS returned a different grid cell from the nearest source cell")
  }
  if (any(x[[7]] > x[[6]])) {
    stop("Minimum temperature exceeds maximum temperature")
  }
  data.frame(Date = dates, Precip_mm = x[[4]], Snow_mm = x[[5]], Tmin_C = x[[7]], Tmax_C = x[[6]])
}

climate_identity <- function(lines, model, scenario, realization) {
  attr <- function(name) {
    prefix <- paste0('String driving_', name, ' "')
    hits <- trimws(lines)
    hits <- hits[startsWith(hits, prefix)]
    if (length(hits) != 1L) {
      stop("Missing climate GCM attribute: ", name)
    }
    sub('";$', '', substring(hits, nchar(prefix) + 1L))
  }
  variant <- paste0(
    "r",
    attr("realization_index"),
    "i",
    attr("initialization_index"),
    "p",
    attr("physics_index"),
    "f",
    attr("forcing_index")
  )
  if (
    !identical(model, attr("model_id")) ||
      !identical(paste("historical", scenario, sep = ","), attr("experiment_id")) ||
      !identical(realization, variant)
  ) {
    stop("Native climate GCM/SSP/variant disagrees with the catalog: ", model, " ", scenario)
  }
  invisible(variant)
}

climate_zero <- function(das_lines, variable, values) {
  first <- which(trimws(das_lines) == paste(variable, "{"))
  if (length(first) != 1L) {
    stop("Missing packed metadata for ", variable)
  }
  rest <- das_lines[(first + 1L):length(das_lines)]
  block <- trimws(rest[seq_len(match("}", trimws(rest)) - 1L)])
  attribute <- function(name) {
    hit <- grep(paste0("^[A-Za-z0-9]+ ", name, " "), block, value = TRUE)
    if (length(hit) != 1L) {
      stop("Expected one packing attribute: ", name)
    }
    as.numeric(sub(";.*$", "", sub("^[A-Za-z0-9]+ [A-Za-z0-9_]+ ", "", hit)))
  }
  step <- attribute("scale_factor")
  offset <- attribute("add_offset")
  stored_zero <- round(-offset / step) * step + offset
  if (!is.finite(stored_zero) || step <= 0 || any(values < -step / 2)) {
    stop("Invalid precipitation packing")
  }
  values[abs(values - stored_zero) < step / 1000] <- 0
  values
}

climate_member <- function(job, out_dir, latitude, longitude, refresh) {
  model <- job$Model
  scenario <- job$Scenario
  series <- paste(model, scenario, sep = "_")
  dest <- file.path("Climate", "daily", paste0(series, ".csv.gz"))
  daily_file <- file.path(out_dir, dest)
  metadata_dir <- file.path(out_dir, "Climate", "metadata")
  sidecar <- file.path(metadata_dir, paste0(series, ".csv"))
  packed_file <- file.path(metadata_dir, paste0(series, ".das"))
  station_match <- function(x) {
    isTRUE(all.equal(as.numeric(x), c(latitude, longitude), tolerance = 1e-12))
  }
  if (!refresh && file.exists(sidecar) && file.exists(daily_file) && file.exists(packed_file)) {
    m <- utils::read.csv(sidecar, stringsAsFactors = FALSE)
    if (
      nrow(m) == 1L &&
        identical(m$DatasetPath, job$DatasetPath) &&
        identical(m$CatalogModified, job$CatalogModified) &&
        identical(m$DailyFile, dest) &&
        station_match(unlist(m[c("RequestedLatitude", "RequestedLongitude")])) &&
        identical(m$MD5, unname(tools::md5sum(daily_file))) &&
        identical(m$SchemaVersion, 2L)
    ) {
      climate_identity(readLines(packed_file, warn = FALSE), model, scenario, job$Realization)
      return(m)
    }
  }
  message("Climate point: ", series)
  root <- "https://pavics.ouranos.ca/twitcher/ows/proxy/thredds"
  dataset <- gsub("+", "%2B", job$DatasetPath, fixed = TRUE)
  base_url <- paste(root, "ncss/grid", dataset, sep = "/")
  metadata_url <- paste0(base_url, "/dataset.xml")
  packing_url <- paste(root, "dodsC", paste0(dataset, ".das"), sep = "/")
  meta_tmp <- tempfile(tmpdir = metadata_dir)
  packed_tmp <- tempfile(tmpdir = metadata_dir)
  raw_tmp <- tempfile(fileext = ".csv")
  daily_tmp <- tempfile(tmpdir = dirname(daily_file), fileext = ".gz")
  side_tmp <- tempfile(tmpdir = metadata_dir)
  on.exit(unlink(c(meta_tmp, packed_tmp, raw_tmp, daily_tmp, side_tmp)), add = TRUE)
  climate_download(metadata_url, meta_tmp)
  climate_download(packing_url, packed_tmp)
  xml <- xml2::read_xml(meta_tmp)
  time_axis <- climate_axis(xml, "time")
  attr_node <- function(name) {
    xml2::xml_find_first(
      xml,
      sprintf(
        "//*[local-name()='axis' and @name='time']/*[local-name()='attribute' and @name='%s']",
        name
      )
    )
  }
  calendar <- xml2::xml_attr(attr_node("calendar"), "value")
  dates <- study$climate_dates(calendar)
  if (
    time_axis$start != 0 ||
      time_axis$step != 1 ||
      time_axis$size != length(dates) ||
      time_axis$end != length(dates) - 1 ||
      !startsWith(xml2::xml_attr(attr_node("units"), "value"), "days since 1950-01-01")
  ) {
    stop("Unexpected daily time axis for ", series)
  }
  lat_axis <- climate_axis(xml, "lat")
  lon_axis <- climate_axis(xml, "lon")
  cell_lat <- climate_nearest(latitude, lat_axis)
  cell_lon <- climate_nearest(longitude, lon_axis)
  point_url <- paste0(
    base_url,
    "?var=pr,prsn,tasmax,tasmin&latitude=",
    format(latitude, digits = 12, trim = TRUE),
    "&longitude=",
    format(longitude, digits = 12, trim = TRUE),
    "&time_start=",
    dates[1],
    "T12:00:00Z&time_end=",
    tail(dates, 1),
    "T12:00:00Z&accept=csv"
  )
  climate_download(point_url, raw_tmp)
  daily <- climate_input(raw_tmp, dates, cell_lat, cell_lon)
  das <- readLines(packed_tmp, warn = FALSE)
  climate_identity(das, model, scenario, job$Realization)
  daily$Precip_mm <- climate_zero(das, "pr", daily$Precip_mm)
  daily$Snow_mm <- climate_zero(das, "prsn", daily$Snow_mm)
  daily <- precip_phase(daily)
  connection <- gzfile(daily_tmp, "wt")
  tryCatch(utils::write.csv(daily, connection, row.names = FALSE, na = ""), finally = close(connection))
  record <- data.frame(
    Model = model,
    Scenario = scenario,
    Series = series,
    Realization = job$Realization,
    Calendar = calendar,
    FirstDate = dates[1],
    LastDate = tail(dates, 1),
    Days = length(dates),
    RequestedLatitude = latitude,
    RequestedLongitude = longitude,
    GridLatitude = round(cell_lat, 7),
    GridLongitude = round(cell_lon, 7),
    GridLatitudeOrigin = lat_axis$start,
    GridLongitudeOrigin = lon_axis$start,
    GridLatitudeStep = lat_axis$step,
    GridLongitudeStep = lon_axis$step,
    DailyFile = dest,
    DatasetPath = job$DatasetPath,
    CatalogModified = job$CatalogModified,
    SourceURL = point_url,
    GridMetadataURL = metadata_url,
    PackingMetadataURL = packing_url,
    MD5 = unname(tools::md5sum(daily_tmp)),
    SchemaVersion = 2L,
    stringsAsFactors = FALSE
  )
  utils::write.csv(record, side_tmp, row.names = FALSE)
  climate_replace(daily_tmp, daily_file)
  climate_replace(packed_tmp, packed_file)
  climate_replace(side_tmp, sidecar)
  record
}

fetch_climate <- function(out_dir, models, target, refresh = FALSE) {
  latitude <- target$Latitude
  longitude <- target$Longitude
  if (!requireNamespace("xml2", quietly = TRUE)) {
    stop("Install the R package xml2 to read the THREDDS catalog.")
  }
  if (!is.character(models) || !length(models) || anyNA(models) || anyDuplicated(models)) {
    stop("Specify unique climate model names")
  }
  if (length(latitude) != 1 || length(longitude) != 1 || !all(is.finite(c(latitude, longitude)))) {
    stop("Specify the coordinates of the primary Creston climate station.")
  }
  prev <- options(timeout = max(180, getOption("timeout", 60)))
  on.exit(options(prev), add = TRUE)
  metadata_dir <- file.path(out_dir, "Climate", "metadata")
  dir.create(metadata_dir, showWarnings = FALSE, recursive = TRUE)
  dir.create(file.path(out_dir, "Climate", "daily"), showWarnings = FALSE, recursive = TRUE)
  catalog_url <- paste0(
    "https://pavics.ouranos.ca/twitcher/ows/proxy/thredds/catalog/",
    "datasets/simulations/bias_adjusted/cmip6/pcic/CanDCS-M6/catalog.xml"
  )
  catalog <- file.path(metadata_dir, "CanDCS-M6_catalog.xml")
  if (!file.exists(catalog) || refresh) {
    staged <- tempfile(tmpdir = metadata_dir)
    on.exit(unlink(staged), add = TRUE)
    climate_download(catalog_url, staged)
    xml2::read_xml(staged)
    climate_replace(staged, catalog)
  }
  nodes <- xml2::xml_find_all(xml2::read_xml(catalog), "//*[@urlPath]")
  paths <- xml2::xml_attr(nodes, "urlPath")
  modified <- xml2::xml_text(xml2::xml_find_first(
    nodes,
    "./*[local-name()='date' and @type='modified']"
  ))
  jobs <- lapply(models, function(model) {
    lapply(c("ssp245", "ssp585"), function(scenario) {
      key <- paste0("day_MBCn+PCIC-Blend_", model, "_historical+", scenario, "_")
      hits <- which(startsWith(basename(paths), key) & endsWith(paths, ".ncml"))
      if (length(hits) != 1L) {
        stop("Expected exactly one CanDCS-M6 file for ", model, " ", scenario)
      }
      path <- paths[hits]
      realization <- sub("_.*", "", substring(basename(path), nchar(key) + 1L))
      if (!grepl("^r[0-9]+i[0-9]+p[0-9]+f[0-9]+$", realization)) {
        stop("Unrecognized CMIP6 member: ", path)
      }
      list(
        Model = model,
        Scenario = scenario,
        DatasetPath = path,
        Realization = realization,
        CatalogModified = modified[hits]
      )
    })
  })
  jobs <- do.call(c, jobs)
  # Limit active requests. Windows uses the same retrieval code sequentially.
  workers <- if (.Platform$OS.type == "windows") 1L else min(3L, length(jobs))
  records <- parallel::mclapply(
    jobs,
    climate_member,
    out_dir = out_dir,
    latitude = latitude,
    longitude = longitude,
    refresh = refresh,
    mc.cores = workers,
    mc.preschedule = FALSE
  )
  failures <- !vapply(records, is.data.frame, logical(1))
  if (any(failures)) {
    stop("Climate retrieval incomplete: ", paste(records[failures], collapse = "\n"))
  }
  manifest <- do.call(rbind, records)
  manifest$TargetClimateID <- target$ClimateID
  manifest$TargetStationID <- target$StationID
  manifest$TargetStationName <- target$StationName
  study$check_climate_target(manifest, target)
  manifest_file <- file.path(out_dir, "Climate", "Climate_manifest.csv")
  tmp <- tempfile(tmpdir = dirname(manifest_file))
  on.exit(unlink(tmp), add = TRUE)
  utils::write.csv(manifest, tmp, row.names = FALSE)
  climate_replace(tmp, manifest_file)
  manifest
}

matched_runs <- function(flow, members, climate, models) {
  scenarios <- c("ssp245", "ssp585")
  want <- expand.grid(Model = models, Scenario = scenarios, stringsAsFactors = FALSE)
  want$Series <- paste(want$Model, want$Scenario, sep = "_")
  routed <- flow[flow$Scenario %in% scenarios, , drop = FALSE]
  align <- function(rows, product) {
    keys <- paste(rows$Model, rows$Scenario, sep = "_")
    if (
      anyDuplicated(keys) || !setequal(keys, want$Series) || !identical(as.character(rows$Series), keys)
    ) {
      stop(product, " is missing a requested GCM/SSP or has inconsistent pair identifiers.")
    }
    rows[match(want$Series, keys), , drop = FALSE]
  }
  routed <- align(routed, "Streamflow")
  members <- align(members, "Routed NetCDF metadata")
  climate <- align(climate, "Climate")
  variant <- as.character(climate$Realization)
  if (
    anyNA(variant) ||
      any(!grepl("^r[0-9]+i[0-9]+p[0-9]+f[0-9]+$", variant)) ||
      !identical(variant, as.character(members$FlowRealization))
  ) {
    stop(
      "Climate and routed flow disagree on the CMIP6 realization for: ",
      paste(
        want$Series[
          is.na(variant) | is.na(members$FlowRealization) | variant != members$FlowRealization
        ],
        collapse = ", "
      )
    )
  }
  want$ClimateRealization <- variant
  want$FlowRealization <- members$FlowRealization
  want$FlowSourceFilename <- members$FlowSourceFilename
  want$FlowMetadataFile <- members$MetadataFile
  want$MatchBasis <- "GCM, SSP, and CMIP6 variant label verified from both archives"
  want$HistoricalThroughYear <- 2014L
  want$ScenarioFromYear <- 2015L
  want$WSCStation <- "08NH004"
  want$FlowReach <- routed$Reach
  want$FlowSeriesID <- routed$TimeSeriesID
  want$FlowCalendar <- "gregorian"
  want$ClimateCalendar <- climate$Calendar
  want$ClimateStart <- climate$FirstDate
  want$ClimateEnd <- climate$LastDate
  want$ClimateDays <- climate$Days
  want$ClimateTargetID <- climate$TargetClimateID
  want$ClimateTargetName <- climate$TargetStationName
  want$ClimateStationLatitude <- climate$RequestedLatitude
  want$ClimateStationLongitude <- climate$RequestedLongitude
  want$ClimateGridLatitude <- climate$GridLatitude
  want$ClimateGridLongitude <- climate$GridLongitude
  want$FlowStart <- routed$Start
  want$FlowEnd <- routed$End
  want$FlowDays <- routed$Days
  want$FlowSource <- routed$SourceURL
  want$ClimateSource <- climate$SourceURL
  want$ClimateFile <- climate$DailyFile
  want$FlowFile <- "Flow/streamflow_scenarios.csv.gz"
  want
}

download_cmip6 <- function(
  out_dir = "Goat_CMIP6_Inputs",
  models = study$ARCHIVE_MODELS,
  refresh = FALSE,
  target = study$creston_target(file.path(dirname(out_dir), "Fresh_Observations"))
) {
  if (!is.character(out_dir) || length(out_dir) != 1L || is.na(out_dir) || !nzchar(out_dir)) {
    stop("Supply an output directory.")
  }
  if (!is.logical(refresh) || length(refresh) != 1L || is.na(refresh)) {
    stop("refresh must be TRUE or FALSE.")
  }
  if (
    !length(models) || anyNA(models) || anyDuplicated(models) || !all(models %in% study$ARCHIVE_MODELS)
  ) {
    stop("Supply distinct model names from: ", paste(study$ARCHIVE_MODELS, collapse = ", "))
  }
  packages <- c("jsonlite", "xml2", "curl", "ncdf4")
  missing <- packages[!vapply(packages, requireNamespace, quietly = TRUE, FUN.VALUE = logical(1))]
  if (length(missing)) {
    stop(
      "Install the required R packages: install.packages(c(",
      paste(sprintf('"%s"', missing), collapse = ", "),
      "))"
    )
  }
  if (!dir.exists(out_dir) && !dir.create(out_dir, recursive = TRUE)) {
    stop("Cannot create output directory.")
  }
  out_dir <- normalizePath(out_dir, mustWork = TRUE)
  # The run index is a completion marker. Remove a previous one before updating
  # either source so an interrupted refresh cannot advertise a completed pair.
  index_path <- file.path(out_dir, "matched_runs.csv")
  if (file.exists(index_path) && !file.remove(index_path)) {
    stop("Cannot update the existing run index.")
  }
  message("Downloading ", length(models), " GCM(s) under SSP2-4.5 and SSP5-8.5 to ", out_dir)
  flow <- fetch_flow(out_dir, models = models, refresh = refresh)
  members <- fetch_members(out_dir, flow, refresh = refresh)
  climate <- fetch_climate(out_dir, models = models, target = target, refresh = refresh)
  runs <- matched_runs(flow, members, climate, models)
  wanted_files <- file.path(
    out_dir,
    c(runs$ClimateFile, unique(runs$FlowFile), "Flow/streamflow_reference.csv.gz")
  )
  if (!all(file.exists(wanted_files))) {
    stop("A manifest entry points to a missing daily file.")
  }
  temporary <- tempfile(".matched-", tmpdir = out_dir)
  on.exit(unlink(temporary), add = TRUE)
  utils::write.csv(runs, temporary, row.names = FALSE, na = "")
  if (!file.rename(temporary, index_path)) {
    stop("Could not publish the completed run index.")
  }
  message(
    "Verified ",
    nrow(runs),
    " GCM/SSP pairs and the separate historical flow reference. Index: ",
    index_path
  )
  invisible(runs)
}

# Environment and Climate Change Canada station data ----

fetch_creston <- function(observations_dir, as_of = Sys.Date(), refresh = FALSE) {
  as_of <- as.Date(as_of)
  stopifnot(length(as_of) == 1L, !is.na(as_of))
  dir.create(observations_dir, recursive = TRUE, showWarnings = FALSE)
  stage <- tempfile("Creston_fetch_", tmpdir = observations_dir)
  dir.create(stage)
  on.exit(unlink(stage, recursive = TRUE), add = TRUE)
  for (folder in c("source/stations", "source/daily", "daily")) {
    dir.create(file.path(stage, folder), recursive = TRUE)
  }
  ids <- c("1142160", "114B1F0", "1142161", "1142164", "1148790")
  geomet <- "https://api.weather.gc.ca/collections"
  station_url <- function(id) {
    sprintf("%s/climate-stations/items?CLIMATE_IDENTIFIER=%s&f=csv", geomet, id)
  }
  previous_timeout <- getOption("timeout")
  options(timeout = max(240, previous_timeout))
  on.exit(options(timeout = previous_timeout), add = TRUE)
  get_csv <- function(url, rel) {
    path <- file.path(stage, rel)
    previous <- file.path(observations_dir, "Creston", rel)
    if (
      !refresh && file.exists(previous) && is.finite(file.size(previous)) && file.size(previous) > 0L
    ) {
      cached <- tryCatch(
        utils::read.csv(
          previous,
          colClasses = "character",
          check.names = FALSE,
          na.strings = character(),
          fileEncoding = "UTF-8-BOM"
        ),
        error = function(e) NULL
      )
      if (!is.null(cached)) {
        dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
        if (!file.copy(previous, path, overwrite = TRUE)) {
          stop("Cannot reuse Creston source: ", previous)
        }
        return(list(data = cached, stamp = "cached"))
      }
      message("Invalid cached Creston file; re-fetching ", basename(previous))
    }
    for (attempt in seq_len(3L)) {
      got <- tryCatch(
        {
          status <- utils::download.file(url, path, quiet = TRUE, mode = "wb", method = "libcurl")
          if (status != 0L) {
            stop("Download returned status ", status)
          }
          if (file.info(path)$size == 0L) {
            stop("Empty download")
          }
          dat <- utils::read.csv(
            path,
            colClasses = "character",
            check.names = FALSE,
            na.strings = character(),
            fileEncoding = "UTF-8-BOM"
          )
          list(data = dat, stamp = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"))
        },
        error = function(e) e
      )
      if (!inherits(got, "error")) {
        return(got)
      }
      if (attempt < 3L) Sys.sleep(attempt)
    }
    stop(url, ": ", conditionMessage(got))
  }
  manifest_row <- function(id, kind, rel, url, stamp, n, first, last) {
    path <- file.path(stage, rel)
    data.frame(
      ClimateID = id,
      Source = kind,
      File = rel,
      URL = url,
      RetrievedUTC = stamp,
      Rows = n,
      FirstDate = first,
      LastDate = last,
      Bytes = file.info(path)$size,
      MD5 = unname(tools::md5sum(path)),
      stringsAsFactors = FALSE
    )
  }
  run_tasks <- function(xs, fn) {
    jobs <- if (.Platform$OS.type == "windows") 1L else min(5L, length(xs))
    result <- if (jobs > 1L) {
      parallel::mclapply(xs, fn, mc.cores = jobs, mc.preschedule = FALSE)
    } else {
      lapply(xs, fn)
    }
    failures <- vapply(result, function(x) is.null(x) || inherits(x, "try-error"), logical(1))
    if (any(failures)) {
      stop(
        "One or more ECCC station requests failed: ",
        paste(unlist(result[failures]), collapse = "; ")
      )
    }
    result
  }
  inventory <- run_tasks(ids, function(id) {
    rel <- file.path("source/stations", paste0(id, ".csv"))
    url <- station_url(id)
    got <- get_csv(url, rel)
    x <- got$data
    stopifnot(nrow(x) == 1L, x$CLIMATE_IDENTIFIER == id, !is.na(as.Date(x$DLY_FIRST_DATE)))
    entry <- manifest_row(
      id,
      "station inventory",
      rel,
      url,
      got$stamp,
      1L,
      substr(x$DLY_FIRST_DATE, 1, 10),
      substr(x$DLY_LAST_DATE, 1, 10)
    )
    list(row = x, entry = entry)
  })
  stations <- do.call(rbind, lapply(inventory, "[[", "row"))
  entries <- lapply(inventory, "[[", "entry")
  bounds <- run_tasks(ids, function(id) {
    take <- function(sortby, tag) {
      url <- sprintf(
        "%s/climate-daily/items?CLIMATE_IDENTIFIER=%s&sortby=%s&limit=1&f=csv",
        geomet,
        id,
        sortby
      )
      rel <- file.path("source/stations", paste0(id, "_daily_", tag, ".csv"))
      got <- get_csv(url, rel)
      x <- got$data
      stopifnot(nrow(x) == 1L, x$CLIMATE_IDENTIFIER == id)
      dt <- as.Date(x$LOCAL_DATE)
      list(
        date = dt,
        entry = manifest_row(
          id,
          paste("daily service", tag),
          rel,
          url,
          got$stamp,
          1L,
          format(dt),
          format(dt)
        )
      )
    }
    list(first = take("LOCAL_DATE", "first"), last = take("-LOCAL_DATE", "last"))
  })
  stations$DailyServiceFirst <- as.Date(vapply(bounds, function(x) format(x$first$date), ""))
  stations$DailyServiceLast <- as.Date(vapply(bounds, function(x) format(x$last$date), ""))
  for (b in bounds) {
    entries <- c(entries, list(b$first$entry, b$last$entry))
  }
  write_csv <- function(x, path) utils::write.csv(x, file.path(stage, path), row.names = FALSE, na = "")
  write_csv(stations, "station_inventory.csv")
  jobs <- list()
  for (i in seq_len(nrow(stations))) {
    first <- stations$DailyServiceFirst[i]
    last <- min(as_of, stations$DailyServiceLast[i])
    if (first > last) {
      next
    }
    for (year in seq(as.integer(format(first, "%Y")), as.integer(format(last, "%Y")), by = 8L)) {
      lo <- max(first, as.Date(sprintf("%04d-01-01", year)))
      hi <- min(last, as.Date(sprintf("%04d-12-31", year + 7L)))
      jobs[[length(jobs) + 1L]] <- list(
        id = stations$CLIMATE_IDENTIFIER[i],
        stn = stations$STN_ID[i],
        start = lo,
        end = hi
      )
    }
  }
  selected <- c(
    "MEAN_TEMPERATURE",
    "MIN_TEMPERATURE",
    "MAX_TEMPERATURE",
    "TOTAL_PRECIPITATION",
    "TOTAL_RAIN",
    "TOTAL_SNOW",
    "SNOW_ON_GROUND"
  )
  standard <- c("Tmean_C", "Tmin_C", "Tmax_C", "Precip_mm", "Rain_mm", "NewSnow_cm", "SnowOnGround_cm")
  flags <- c(
    "TmeanFlag",
    "TminFlag",
    "TmaxFlag",
    "PrecipFlag",
    "RainFlag",
    "NewSnowFlag",
    "SnowOnGroundFlag"
  )
  requests <- run_tasks(jobs, function(job) {
    url <- sprintf(
      "%s/climate-daily/items?CLIMATE_IDENTIFIER=%s&datetime=%s/%s&limit=7500&sortby=LOCAL_DATE&f=csv",
      geomet,
      job$id,
      job$start,
      job$end
    )
    rel <- file.path("source/daily", sprintf("%s_%s_%s.csv", job$id, job$start, job$end))
    got <- get_csv(url, rel)
    x <- got$data
    need <- c("LOCAL_DATE", "CLIMATE_IDENTIFIER", "STN_ID", selected, paste0(selected, "_FLAG"))
    stopifnot(all(need %in% names(x)), nrow(x) < 7500L)
    dd <- as.Date(x$LOCAL_DATE)
    stopifnot(
      all(x$CLIMATE_IDENTIFIER == job$id),
      all(x$STN_ID == job$stn),
      !anyNA(dd),
      !is.unsorted(dd, strictly = TRUE),
      all(dd >= job$start & dd <= job$end)
    )
    list(
      path = rel,
      entry = manifest_row(
        job$id,
        "daily observations",
        rel,
        url,
        got$stamp,
        length(dd),
        if (length(dd)) format(min(dd)) else "",
        if (length(dd)) format(max(dd)) else ""
      )
    )
  })
  entries <- do.call(rbind, c(entries, lapply(requests, "[[", "entry")))
  write_csv(entries, "source_manifest.csv")
  counts <- list()
  periods <- list()
  for (id in ids) {
    items <- entries[entries$ClimateID == id & entries$Source == "daily observations", ]
    if (!nrow(items)) {
      next
    }
    src <- do.call(
      rbind,
      lapply(items$File, function(f) {
        read.csv(
          file.path(stage, f),
          colClasses = "character",
          check.names = FALSE,
          na.strings = character()
        )
      })
    )
    if (!nrow(src)) {
      stop("No ECCC daily data for station ", id)
    }
    d <- data.frame(
      Date = as.Date(src$LOCAL_DATE),
      ClimateID = src$CLIMATE_IDENTIFIER,
      StationID = src$STN_ID
    )
    for (i in seq_along(standard)) {
      val <- src[[selected[i]]]
      d[[standard[i]]] <- as.numeric(val)
      stopifnot(all(val == "" | is.finite(d[[standard[i]]])))
      d[[flags[i]]] <- src[[paste0(selected[i], "_FLAG")]]
    }
    d <- d[order(d$Date), c("Date", "ClimateID", "StationID", standard, flags)]
    stopifnot(all(d$Date <= as_of), !anyDuplicated(d$Date), nrow(d) == sum(items$Rows))
    target <- gzfile(file.path(stage, "daily", paste0(id, ".csv.gz")), "wt")
    tryCatch(utils::write.csv(d, target, row.names = FALSE, na = ""), finally = close(target))
    met <- sapply(d[standard], is.finite)
    e <- data.frame(
      ClimateID = id,
      StationID = d$StationID[1],
      StationName = src$STATION_NAME[1],
      Start = min(d$Date),
      End = max(d$Date),
      Rows = nrow(d),
      RowsWithCoreMeasurement = sum(rowSums(met) > 0),
      t(colSums(met)),
      check.names = FALSE
    )
    counts[[id]] <- e
    yr <- as.integer(format(d$Date, "%Y"))
    mo <- as.integer(format(d$Date, "%m"))
    for (y in seq.int(min(yr), as.integer(format(as_of, "%Y")))) {
      if (as.Date(sprintf("%d-09-30", y)) > as_of) {
        next
      }
      z <- d[yr == y & mo == 9L, , drop = FALSE]
      vals <- z[standard]
      nn <- vapply(vals, function(v) sum(is.finite(v)), 0L)
      periods[[length(periods) + 1L]] <- data.frame(
        ClimateID = id,
        Year = y,
        SeptemberRows = nrow(z),
        t(stats::setNames(nn, paste0(standard, "_days"))),
        SeptemberPrecip_mm = if (nn["Precip_mm"] == 30L) sum(z$Precip_mm) else NA_real_,
        WithinReturnedDateRange = as.Date(sprintf("%d-09-01", y)) >= min(d$Date) &
          as.Date(sprintf("%d-09-30", y)) <= max(d$Date),
        WithinCoreMeasurementSpan = if (any(rowSums(met) > 0)) {
          as.Date(sprintf("%d-09-01", y)) >= min(d$Date[rowSums(met) > 0]) &
            as.Date(sprintf("%d-09-30", y)) <= max(d$Date[rowSums(met) > 0])
        } else {
          FALSE
        }
      )
    }
  }
  write_csv(do.call(rbind, counts), "coverage.csv")
  write_csv(do.call(rbind, periods), "september_coverage.csv")
  cat(
    "ECCC Creston daily weather records, retrieved live.\nEach station is separate. source/stations and source/daily retain each complete provider CSV with all native fields and flags.\ndaily holds selected variables and measurement flags for each station, in the units shown by the column names. NewSnow_cm is depth of newly fallen snow. A depth in cm does not provide its water equivalent.\nThe coverage table counts station rows and finite values per variable, including trace amounts with their original flag. A row can lack every selected measurement.\nSeptember totals require 30 nonmissing daily precipitation observations. WithinReturnedDateRange describes the span of dated rows. WithinCoreMeasurementSpan tests the span where the station reports at least one selected element. Placeholder dates after observations ended remain in the raw and normalized data. element_coverage.csv identifies the actual last observation of each native meteorological element.\n",
    file = file.path(stage, "README.txt")
  )
  creston_elements(stage)
  destination <- file.path(observations_dir, "Creston")
  old <- NULL
  if (dir.exists(destination)) {
    old <- tempfile("Creston_previous_", tmpdir = observations_dir)
    if (!file.rename(destination, old)) stop("Could not stage existing Creston output")
  }
  if (!file.rename(stage, destination)) {
    if (!is.null(old)) {
      file.rename(old, destination)
    }
    stop("Could not publish verified Creston observations")
  }
  if (!is.null(old)) {
    unlink(old, recursive = TRUE)
  }
  invisible(file.path(destination, "daily", "1142160.csv.gz"))
}

# Coverage of every numeric meteorological element from the full native response.
creston_elements <- function(station_dir) {
  m <- utils::read.csv(file.path(station_dir, "source_manifest.csv"), colClasses = "character")
  info <- list()
  for (id in unique(m$ClimateID)) {
    src <- m$File[m$ClimateID == id & m$Source == "daily observations"]
    if (!length(src)) {
      next
    }
    raw <- do.call(
      rbind,
      lapply(src, function(path) {
        read.csv(
          file.path(station_dir, path),
          colClasses = "character",
          check.names = FALSE,
          na.strings = character()
        )
      })
    )
    dates <- as.Date(raw$LOCAL_DATE)
    fields <- sub("_FLAG$", "", names(raw)[endsWith(names(raw), "_FLAG")])
    for (field in fields) {
      good <- is.finite(as.numeric(raw[[field]]))
      info[[length(info) + 1L]] <- data.frame(
        ClimateID = id,
        StationID = raw$STN_ID[1],
        Element = field,
        N = sum(good),
        FirstObservation = if (any(good)) format(min(dates[good])) else "",
        LatestObservation = if (any(good)) format(max(dates[good])) else ""
      )
    }
  }
  utils::write.csv(
    do.call(rbind, info),
    file.path(station_dir, "element_coverage.csv"),
    row.names = FALSE,
    na = ""
  )
}

# Water Survey of Canada records ----

wsc_file_sha256 <- function(path) {
  choices <- Sys.which(c("sha256sum", "shasum", "openssl"))
  if (nzchar(choices[1])) {
    result <- system2(choices[1], shQuote(path), stdout = TRUE)
  } else if (nzchar(choices[2])) {
    result <- system2(choices[2], c("-a", "256", shQuote(path)), stdout = TRUE)
  } else if (nzchar(choices[3])) {
    result <- system2(choices[3], c("dgst", "-sha256", shQuote(path)), stdout = TRUE)
  } else if (requireNamespace("openssl", quietly = TRUE)) {
    con <- file(path, "rb")
    on.exit(close(con))
    return(as.character(openssl::sha256(con)))
  } else {
    message("SHA-256 utility not available; hashes in this refresh manifest will be blank.")
    return(NA_character_)
  }
  pattern <- "[a-fA-F0-9]{64}"
  match <- regmatches(result[1], regexpr(pattern, result[1]))
  if (length(match) != 1L) {
    stop("SHA-256 command failed for ", path)
  }
  tolower(match)
}

wsc_read_recent <- function(path, station) {
  x <- utils::read.csv(
    path,
    check.names = FALSE,
    stringsAsFactors = FALSE,
    colClasses = "character",
    fileEncoding = "UTF-8-BOM",
    na.strings = character(0)
  )
  names(x) <- trimws(names(x))
  if (
    ncol(x) != 9L ||
      !identical(names(x)[1:2], c("ID", "Date")) ||
      !startsWith(names(x)[7], "Approval/") ||
      !startsWith(names(x)[8], "Grade/") ||
      any(x[[1]] != station) ||
      any(x[[3]] != "6")
  ) {
    stop("Unexpected daily mean response for ", station)
  }
  # Both active gauges use UTC-07 local standard time. The service time-stamps the start of the day in UTC.
  if (any(!grepl("T07:00:00Z$", x[[2]]))) {
    stop("Check daily timestamp alignment for ", station)
  }
  days <- substr(x[[2]], 1, 10)
  if (any(is.na(as.Date(days))) || anyDuplicated(days)) {
    stop("Invalid or duplicate recent daily dates for ", station)
  }
  keep <- nzchar(trimws(x[[4]]))
  val <- as.numeric(x[[4]][keep])
  if (any(!is.finite(val)) || any(val < 0)) {
    stop("Invalid recent daily discharge for ", station)
  }
  approval <- sub("/.*", "", x[[7]][keep])
  if (any(!nzchar(approval))) {
    stop("Missing provider approval classification for ", station)
  }
  data.frame(
    Date = days[keep],
    Flow = val,
    Status = approval,
    Flag = x[[6]][keep],
    Grade = x[[8]][keep],
    Qualifiers = x[[9]][keep],
    Qualifier = x[[5]][keep],
    SourceApproval = x[[7]][keep],
    Source = rep("Real-time daily mean", sum(keep)),
    stringsAsFactors = FALSE
  )
}

fetch_wsc <- function(observations_dir = "Fresh_Observations", as_of = Sys.Date(), refresh = FALSE) {
  dir.create(observations_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(observations_dir, "WSC_raw"), showWarnings = FALSE)
  as_of <- as.Date(as_of)
  if (length(as_of) != 1L || is.na(as_of)) {
    stop("Provide a single valid as_of date")
  }
  end <- format(as_of, "%Y-%m-%d")
  stations <- c("08NH004", "08NH084", "08NH115")
  newfiles <- tempfile("wsc-refresh-", tmpdir = observations_dir)
  dir.create(file.path(newfiles, "WSC_raw"), recursive = TRUE)
  on.exit(unlink(newfiles, recursive = TRUE), add = TRUE)
  saved <- list()
  get_one <- function(station, kind, address, first, last) {
    filename <- paste0(station, "_WSC_", kind, "_daily.csv")
    name <- file.path("WSC_raw", filename)
    tmp <- file.path(newfiles, name)
    prior <- file.path(observations_dir, name)
    cached <- NULL
    if (!refresh && file.exists(prior) && is.finite(file.size(prior)) && file.size(prior) > 0L) {
      cached <- tryCatch(
        if (kind == "historical") {
          study$wsc_read_historical(prior, station)
        } else {
          wsc_read_recent(prior, station)
        },
        error = function(e) NULL
      )
    }
    if (!is.null(cached)) {
      if (!file.copy(prior, tmp, overwrite = TRUE)) {
        stop("Cannot reuse WSC source: ", prior)
      }
      x <- cached
    } else {
      code <- utils::download.file(address, tmp, mode = "wb", quiet = TRUE, method = "libcurl")
      if (!identical(as.integer(code), 0L)) {
        stop("WSC download failed for ", station)
      }
      x <- if (kind == "historical") {
        study$wsc_read_historical(tmp, station)
      } else {
        wsc_read_recent(tmp, station)
      }
    }
    if (any(x$Date < first | x$Date > last)) {
      stop("WSC returned dates outside the request")
    }
    meta <- data.frame(
      Station = station,
      SourceURL = address,
      Source = kind,
      RetrievedUTC = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
      StartQuery = first,
      EndQuery = last,
      Bytes = file.info(tmp)$size,
      SHA256 = wsc_file_sha256(tmp),
      File = name,
      Rows = nrow(x),
      First = if (nrow(x)) min(x$Date) else "",
      Last = if (nrow(x)) max(x$Date) else "",
      stringsAsFactors = FALSE
    )
    list(x = x, meta = meta)
  }
  for (station in stations) {
    address <- paste0(
      "https://wateroffice.ec.gc.ca/services/daily_data/csv/inline?stations%5B%5D=",
      station,
      "&parameters%5B%5D=flow&start_date=1900-01-01&end_date=",
      end
    )
    archive <- get_one(station, "historical", address, "1900-01-01", end)
    saved[[length(saved) + 1L]] <- archive$meta
    normalized <- archive$x
    if (station %in% c("08NH084", "08NH115")) {
      # Request one month of overlap, with a maximum look-back of five years (the service retention).
      first <- max(as.Date(max(normalized$Date)) - 30L, seq(as_of, by = "-5 years", length.out = 2)[2])
      first <- format(first, "%Y-%m-%d")
      address <- paste0(
        "https://wateroffice.ec.gc.ca/services/real_time_data/csv/inline?stations%5B%5D=",
        station,
        "&parameters%5B%5D=6&start_date=",
        first,
        "%2000%3A00%3A00&end_date=",
        end,
        "%2023%3A59%3A59"
      )
      recent <- get_one(station, "realtime", address, first, end)
      saved[[length(saved) + 1L]] <- recent$meta
      # Historical archive values always supersede real-time versions of the same date.
      extra <- recent$x[!recent$x$Date %in% normalized$Date, ]
      normalized <- rbind(normalized, extra)
      normalized <- normalized[order(normalized$Date), ]
    }
    utils::write.csv(
      normalized,
      file.path(newfiles, paste0("daily_", station, ".csv")),
      row.names = FALSE,
      na = ""
    )
  }
  manifest <- do.call(rbind, saved)
  utils::write.csv(
    manifest,
    file.path(newfiles, "WSC_download_manifest.csv"),
    row.names = FALSE,
    na = ""
  )
  for (name in c(manifest$File, paste0("daily_", stations, ".csv"), "WSC_download_manifest.csv")) {
    if (!file.copy(file.path(newfiles, name), file.path(observations_dir, name), overwrite = TRUE)) {
      stop("Could not install ", name)
    }
  }
  invisible(manifest)
}

# Local station files ----

creston_cache_complete <- function(root) {
  ids <- c("1142160", "114B1F0", "1142161", "1142164", "1148790")
  creston <- file.path(root, "Fresh_Observations", "Creston")
  required <- file.path(
    creston,
    c("source_manifest.csv", "station_inventory.csv", file.path("daily", paste0(ids, ".csv.gz")))
  )
  if (!all(file.exists(required)) || any(file.size(required) <= 0L)) {
    return(FALSE)
  }
  manifest <- tryCatch(
    utils::read.csv(file.path(creston, "source_manifest.csv"), stringsAsFactors = FALSE),
    error = function(e) NULL
  )
  if (
    is.null(manifest) ||
      !all(c("File", "MD5", "ClimateID", "Source") %in% names(manifest)) ||
      !all(ids %in% manifest$ClimateID) ||
      anyDuplicated(manifest$File) ||
      !all(file.exists(file.path(creston, manifest$File))) ||
      any(file.size(file.path(creston, manifest$File)) <= 0L)
  ) {
    return(FALSE)
  }
  TRUE
}

gauge_cache_complete <- function(root) {
  obs <- file.path(root, "Fresh_Observations")
  ids <- c("08NH004", "08NH084", "08NH115")
  needed <- file.path(obs, paste0("daily_", ids, ".csv"))
  if (!all(file.exists(needed)) || any(file.size(needed) <= 0L)) {
    return(FALSE)
  }
  valid <- vapply(
    seq_along(ids),
    function(i) {
      tryCatch(
        {
          x <- utils::read.csv(needed[i], nrows = 4L, stringsAsFactors = FALSE)
          all(c("Date", "Flow", "Status", "Source") %in% names(x)) && nrow(x) > 0L
        },
        error = function(e) FALSE
      )
    },
    logical(1)
  )
  all(valid)
}

check_station_files <- function(root) {
  if (!creston_cache_complete(root)) {
    stop("Creston observation cache is incomplete. Check Fresh_Observations/Creston.")
  }
  if (!gauge_cache_complete(root)) {
    stop("The discharge cache is incomplete. Check Fresh_Observations.")
  }
  invisible(TRUE)
}

# Inputs for the map and PNWNAmet comparison ----
# The map sets its own extent. Reuse that geometry when requesting imagery.

cache_figure_inputs <- function(root) {
  temp <- tempfile("Goat_map_")
  dir.create(temp)
  on.exit(unlink(temp, recursive = TRUE), add = TRUE)
  out <- file.path(temp, "Ellipsoids")
  dir.create(out)
  study$read_pnwnamet(root, out, fetch = download_pnwnamet)
  study$plot_study_area(
    root,
    data_dir = temp,
    out_pdf = file.path(temp, "map.pdf"),
    table_dir = file.path(temp, "Map"),
    fetch_map = download_imagery,
    fetch_network = download_hydrofabric
  )
  invisible(TRUE)
}

download_pnwnamet <- function(url, path, check) {
  cache <- dirname(path)
  part <- tempfile(tmpdir = cache)
  on.exit(unlink(part), add = TRUE)
  last_error <- ""
  for (i in seq_len(5L)) {
    ok <- tryCatch(
      {
        handle <- curl::new_handle(
          timeout = 600L,
          connecttimeout = 30L,
          useragent = "GoatRiver-manuscript/1.0"
        )
        curl::curl_download(url, part, handle = handle, quiet = TRUE)
        isTRUE(check(part))
      },
      error = function(e) {
        last_error <<- conditionMessage(e)
        FALSE
      }
    )
    if (ok) {
      if (!file.rename(part, path)) {
        stop("Cannot publish verified PNWNAmet input.")
      }
      return(path)
    }
    if (i < 5L) Sys.sleep(min(20, 2^i))
  }
  stop("PCIC PNWNAmet subset failed validation or download: ", url, " ", last_error)
}

download_hydrofabric <- function(source_url, zipfile, valid_zip) {
  cache <- dirname(zipfile)
  tmp <- tempfile("hydrofabric-", tmpdir = cache, fileext = ".zip")
  on.exit(unlink(tmp), add = TRUE)
  utils::download.file(source_url, tmp, mode = "wb", quiet = TRUE)
  if (!valid_zip(tmp) || !file.rename(tmp, zipfile)) stop("Could not load the CLRH upstream network.")
}

download_imagery <- function(ext, name, width, height, query_bounds, cache_file, valid) {
  cache <- dirname(cache_file)
  size <- paste(width, height, sep = ",")
  parameters <- c(
    bbox = paste(format(query_bounds, scientific = FALSE, trim = TRUE, digits = 13), collapse = ","),
    bboxSR = "3005",
    imageSR = "3005",
    size = size,
    format = "png24",
    transparent = "false",
    f = "json"
  )
  qs <- paste(
    names(parameters),
    vapply(parameters, utils::URLencode, "", reserved = TRUE),
    sep = "=",
    collapse = "&"
  )
  hosts <- c("server.arcgisonline.com", "services.arcgisonline.com")
  tmp_json <- tempfile("world-meta-", tmpdir = cache)
  tmp_png <- tempfile("world-rgb-", tmpdir = cache)
  tmp_rds <- tempfile("world-cache-", tmpdir = cache)
  on.exit(unlink(c(tmp_json, tmp_png, tmp_rds)), add = TRUE)
  messages <- character()
  old_options <- options(timeout = max(120, getOption("timeout")))
  on.exit(options(old_options), add = TRUE)
  for (host in hosts) {
    url <- paste0("https://", host, "/ArcGIS/rest/services/World_Imagery/MapServer/export?", qs)
    img <- tryCatch(
      {
        utils::download.file(url, tmp_json, mode = "wb", quiet = TRUE)
        ans <- jsonlite::fromJSON(tmp_json)
        bb <- ans$extent
        wkid <- if (!is.null(bb$spatialReference$latestWkid)) {
          bb$spatialReference$latestWkid
        } else {
          bb$spatialReference$wkid
        }
        corners <- unname(c(bb$xmin, bb$xmax, bb$ymin, bb$ymax))
        if (
          length(wkid) != 1L ||
            wkid != 3005L ||
            length(corners) != 4L ||
            length(ans$href) != 1L ||
            ans$width != width ||
            ans$height != height ||
            !all(is.finite(corners)) ||
            max(abs(ext - corners)) > 2 * diff(ext[1:2]) / width
        ) {
          stop("Unexpected World Imagery extent, pixel dimensions or coordinate system.")
        }
        utils::download.file(sub("^http:", "https:", ans$href), tmp_png, mode = "wb", quiet = TRUE)
        bytes <- readBin(tmp_png, "raw", n = file.info(tmp_png)$size)
        preview <- png::readPNG(bytes, native = TRUE)
        stopifnot(identical(dim(preview), as.integer(c(height, width))))
        list(
          epsg = 3005L,
          extent = corners,
          bytes = bytes,
          request = url,
          source = "Esri World Imagery",
          retrieved = as.character(Sys.Date()),
          md5 = unname(tools::md5sum(tmp_png)),
          width = width,
          height = height
        )
      },
      error = function(e) {
        messages <<- c(messages, conditionMessage(e))
        NULL
      }
    )
    if (valid(img)) break
  }
  if (!valid(img)) {
    stop(
      "Could not retrieve the Esri satellite imagery for panel ",
      name,
      ". ",
      paste(messages, collapse = " / ")
    )
  }
  saveRDS(img, tmp_rds, compress = FALSE)
  if (!file.rename(tmp_rds, cache_file)) {
    stop("Could not publish the cached Esri image.")
  }

  img
}

# Command line ----

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (any(args %in% c("--help", "-h"))) {
    cat(
      "Rscript get_data.R [--input=study_inputs] [--refresh]\n",
      "Use the saved records when available. --refresh requests the provider records again.\n",
      "Then run Rscript analysis.R with the same input directory.\n",
      sep = ""
    )
  } else {
    paths <- startsWith(args, "--input=")
    refresh <- args == "--refresh"
    if (sum(paths) > 1L || sum(refresh) > 1L || any(!paths & !refresh) || any(args == "--input=")) {
      stop("Usage: Rscript get_data.R [--input=study_inputs] [--refresh]")
    }
    directory <- if (any(paths)) {
      sub("^--input=", "", args[paths])
    } else {
      file.path(project_dir, "study_inputs")
    }
    get_data(directory, refresh = any(refresh))
  }
}
