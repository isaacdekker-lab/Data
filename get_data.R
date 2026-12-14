#!/usr/bin/env Rscript
# Goat River source downloader. Run before Manuscript.R.
# From Paper_1: Rscript Downloader.R
# All input data are held in a persistent Paper_1/study_inputs directory.
# Later runs use cached data; --refresh forces re-download of provider records.
# Manuscript.R produces figures and NEVER downloads data.
# Keep Downloader.R and Manuscript.R in the same directory.
# Required packages: jsonlite, xml2, curl, ncdf4, sf, png.

# Flow and climate inputs
# A pair must agree on GCM, SSP, and variant label (e.g. r1i1p1f2). This is
# checked in the routed NetCDF and the climate archive. Each pair retains its full
# historical-to-future series in each archive and its own time axis. Historical
# emissions apply through 2014. The two SSPs cover 2015-2100. Read the
# native climate Date column as character for the 360-day calendar. Aggregate
# by native calendar year or month before comparing to Gregorian flow.
# Public daily climate values characterize the single grid cell nearest the primary Creston climate station (ECCC 1142160).
# Daily precipitation and snowfall are in mm water equivalent. Rain is total
# precipitation minus snowfall. Snow and rain fractions are blank on dry days.
# VIC-GL uses spatial meteorology further processed by MetSim.
# Both SSPs' histories are retained. The PNWNAmet-driven historical simulation
# is a separate flow reference for the Goat River reach. The daily station
# coordinates select the GCM climate cell; WSC gauges support calibration and evaluation.
#
# Outputs in the requested directory:
#   matched_runs.csv                        one row per successful GCM/SSP pair
#   Climate/daily/<Model>_<ssp>.csv.gz      point climate in native calendar
#   Flow/streamflow_scenarios.csv.gz        routed daily discharge, m3/s
#   Flow/streamflow_reference.csv.gz        PNWNAmet-driven discharge, m3/s
# The component manifests and cached source files provide provenance.
# The default command downloads fresh inputs. Each model member is verified before analysis.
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

# PCIC VIC-GL–Raven daily streamflow, in cubic metres per second, for a
# channel reach. The source CSV has a metadata preamble ahead of its table.
goat_flow_models <- function() {
  c("CNRM-ESM2-1", "FGOALS-g3", "IPSL-CM6A-LR", "MIROC-ES2L",
    "MPI-ESM1-2-HR", "MRI-ESM2-0", "NorESM2-LM", "TaiESM1", "UKESM1-0-LL")
}

goat_flow_publish <- function(source, target) {
  if (!file.rename(source, target)) {
    stop("Could not replace ", target, " with a validated file.")
  }
}

goat_flow_cached <- function(url, path, validate, refresh, expected_md5 = NULL) {
  if (file.exists(path) && !refresh) {
    cached <- tryCatch({
      if (!is.null(expected_md5) && !identical(unname(tools::md5sum(path)), expected_md5)) {
        stop("File checksum differs from the previous successful run.")
      }
      validate(path)
    }, error = function(e) {
      message("Replacing invalid flow cache ", basename(path), ": ", conditionMessage(e))
      NULL
    })
    if (!is.null(cached)) return(cached)
  }
  temporary <- tempfile("pcic-flow-", tmpdir = dirname(path))
  on.exit(unlink(temporary), add = TRUE)
  for (attempt in seq_len(3L)) {
    result <- tryCatch({
      status <- suppressWarnings(utils::download.file(url, temporary, quiet = TRUE,
                                                       method = "libcurl", mode = "wb"))
      if (status != 0L || file.size(temporary) == 0) stop("Empty or unsuccessful download.")
      validate(temporary)
    }, error = identity)
    if (!inherits(result, "error")) {
      goat_flow_publish(temporary, path)
      return(result)
    }
    if (attempt < 3L) Sys.sleep(2^(attempt - 1L))
  }
  stop("Could not obtain valid flow data from ", url, ": ", conditionMessage(result))
}

goat_flow_catalog <- function(file, reach) {
  doc <- jsonlite::fromJSON(file)
  if (!identical(as.character(doc$id), reach)) stop("Reach catalog ID mismatch.")
  x <- doc$timeseries
  fields <- c("id", "data_uri", "start_time", "end_time", "num_times", "model", "scenario", "variable")
  if (!is.data.frame(x) || !all(fields %in% names(x))) stop("Unrecognized reach catalog.")
  model_names <- goat_flow_models()
  is_reference <- x$model == "PNWNAmet" & x$scenario == "historical"
  is_projection <- x$model %in% model_names & x$scenario %in% c("historical, ssp245", "historical, ssp585")
  x <- x[x$variable == "streamflow" & (is_reference | is_projection), , drop = FALSE]
  scenario <- sub("^historical, ", "", x$scenario)
  series <- paste(x$model, scenario, sep = "_")
  expected <- c("PNWNAmet_historical", as.vector(outer(model_names, c("ssp245","ssp585"), paste, sep = "_")))
  if (anyDuplicated(series) || !setequal(series, expected)) stop("Missing or duplicated expected streamflow series in the PCIC catalog.")
  is_reference <- x$model == "PNWNAmet"
  end <- ifelse(is_reference, "2012-12-31", "2100-12-31")
  expected_n <- as.integer(as.Date(end) - as.Date("1950-01-01")) + 1L
  id <- as.character(x$id)
  uri <- paste0("/outlets/", reach, "/timeseries/", id, "/data")
  if (anyDuplicated(id) || any(!grepl("^[0-9]+$", id)) || any(x$data_uri != uri) ||
      any(x$start_time != "1950-01-01") || any(x$end_time != end) || any(x$num_times != expected_n)) {
    stop("Unexpected streamflow series identifier, dates or day count in reach catalog.")
  }
  out <- data.frame(Reach = reach, Model = x$model, Scenario = scenario, Series = series,
                    CatalogScenario = x$scenario, TimeSeriesID = id, Start = x$start_time,
                    End = x$end_time, Days = expected_n, Units = "m3/s",
                    SourceURL = paste0("https://services.pacificclimate.org/hydromosaic", uri, "?format=csv"),
                    stringsAsFactors = FALSE)
  out[order(out$Scenario, out$Model), , drop = FALSE]
}

goat_flow_read <- function(file, row) {
  header <- readLines(file, n = 7L, warn = FALSE)
  expected_header <- c("Attribute, Value", "Variable, streamflow", paste("Outlet,", row$Reach),
                       paste("Scenario,", row$CatalogScenario), paste("Model,", row$Model),
                       "", "Time, streamflow (m**3 s**-1)")
  if (!identical(trimws(header), expected_header)) stop("Wrong reach, scenario, model, variable or units in CSV preamble.")
  values <- utils::read.csv(file, skip = 7L, header = FALSE, col.names = c("datetime", "Flow"),
                            colClasses = c("character", "character"), strip.white = TRUE)
  dates <- seq.Date(as.Date(row$Start), as.Date(row$End), by = "day")
  if (nrow(values) != row$Days || !identical(values$datetime, paste(dates, "00:00:00"))) {
    stop("Daily timestamps do not match the complete catalog interval.")
  }
  # Validate numerically, then write PCIC's original decimals without rounding.
  q <- suppressWarnings(as.numeric(values$Flow))
  if (any(!is.finite(q)) || any(q < 0)) stop("Invalid or missing daily streamflow.")
  data.frame(Model = row$Model, Scenario = row$Scenario, Series = row$Series,
             Date = as.character(dates), Flow = values$Flow, stringsAsFactors = FALSE)
}

goat_fetch_flow <- function(out_dir, refresh = FALSE, reach_id = "5025197", models = NULL, workers = 1L) {
  if (!requireNamespace("jsonlite", quietly = TRUE)) stop("Install the R package jsonlite.")
  reach <- as.character(reach_id)
  if (length(reach) != 1L || !grepl("^[0-9]+$", reach)) stop("Invalid PCIC reach ID.")
  if (is.null(models)) models <- goat_flow_models()
  if (!length(models) || anyNA(models) || anyDuplicated(models) || !all(models %in% goat_flow_models())) {
    stop("Unrecognized, duplicated, or empty model selection.")
  }
  if (length(workers) != 1L || is.na(workers) || workers < 1 || workers != as.integer(workers)) {
    stop("workers must be a positive integer.")
  }
  old_options <- options(timeout = max(180, getOption("timeout", 60)))
  on.exit(options(old_options), add = TRUE)
  dest <- file.path(out_dir, "Flow")
  raw_dir <- file.path(dest, "raw", reach)
  if (!dir.exists(raw_dir) && !dir.create(raw_dir, recursive = TRUE)) stop("Cannot create ", raw_dir)
  catalog_url <- paste0("https://services.pacificclimate.org/hydromosaic/outlets/", reach)
  catalog_file <- file.path(raw_dir, "catalog.json")
  manifest <- goat_flow_cached(catalog_url, catalog_file, function(file) goat_flow_catalog(file, reach), refresh)
  manifest <- manifest[manifest$Model %in% c("PNWNAmet", models), , drop = FALSE]
  manifest$RawFile <- file.path("raw", reach, paste0(manifest$Series, "_", manifest$TimeSeriesID, ".csv"))
  manifest$CatalogURL <- catalog_url
  manifest$Product <- "PCIC VIC-GL-Raven MBCn CMIP6 Vector Hydrologic Model Output (2026)"
  previous_file <- file.path(dest, "flow_manifest.csv")
  prior <- if (file.exists(previous_file)) {
    tryCatch(utils::read.csv(previous_file, stringsAsFactors = FALSE), error = function(e) NULL)
  }
  staged <- tempfile("flow-results-", tmpdir = dest)
  if (!dir.create(staged)) stop("Cannot stage flow files.")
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
    x <- goat_flow_cached(row$SourceURL, raw_path, function(file) goat_flow_read(file, row),
                          refresh, expected_md5)
    # A private staging file lets concurrent downloads finish in any order.
    part <- file.path(staged, paste0(row$Series, ".rds"))
    saveRDS(x, part, compress = FALSE)
    unname(tools::md5sum(raw_path))
  }
  n <- seq_len(nrow(manifest))
  checks <- if (workers > 1L && .Platform$OS.type != "windows") {
    parallel::mclapply(n, fetch, mc.cores = min(as.integer(workers), length(n)), mc.preschedule = FALSE)
  } else lapply(n, fetch)
  failed <- !vapply(checks, function(x) is.character(x) && !inherits(x, "try-error") && length(x)==1L, logical(1))
  if (any(failed)) stop("Incomplete flow downloads: ", paste(manifest$Series[failed], collapse = ", "))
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
    goat_flow_publish(file.path(staged, name), file.path(dest, name))
  }
  row.names(manifest) <- NULL
  manifest
}

# Identify the CMIP6 forcing member directly from PCIC's native routed-flow file.
# All MetadataFile paths in the manifest are relative to out_dir.
goat_member_read <- function(path, row, csv_flow) {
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
  if (field("project_id") != "CMIP6" || field(paste0(prefix, "model_id")) != row$Model ||
      field(paste0(prefix, "experiment_id")) != row$CatalogScenario ||
      field("hydromodel__downscaling__method_id") != "MBCn" || field("method_id") != "Raven") {
    stop("Native product, model, scenario or method differs from the requested series")
  }
  # PCIC spells its initialization attribute "initializaton_index".
  init <- if (paste0(prefix, "initializaton_index") %in% names(a)) "initializaton_index" else "initialization_index"
  keys <- paste0(prefix, c("realization", init, "physics_index", "forcing_index"))
  ind <- vapply(keys, field, character(1), USE.NAMES = FALSE)
  if (!all(grepl("^[1-9][0-9]*$", ind))) stop("Invalid CMIP6 variant indices")
  member <- paste0(c("r", "i", "p", "f"), ind, collapse = "")
  history <- field("history")
  matches <- gregexpr("streamflow_day_[A-Za-z0-9_-]+[.]nc", history, perl = TRUE)
  files <- unique(regmatches(history, matches)[[1]])
  expected <- sprintf("streamflow_day_Raven_%s_%s_%s_%s-%s_%s.nc",
                      row$Model, row$Scenario, member, substr(row$Start, 1, 4),
                      substr(row$End, 1, 4), tolower(field("domain")))
  if (!identical(files, expected)) stop("Native history filename disagrees with the model, scenario or member attributes")
  if (!identical(as.character(ncdf4::ncvar_get(nc, "basin_name")), as.character(row$Reach))) {
    stop("Native NetCDF outlet differs from requested reach")
  }
  expected_time <- seq_len(row$Days) - 1L
  if (nc$dim$time$units != paste("days since", row$Start, "00:00:00") ||
      nc$dim$time$calendar != "gregorian" ||
      !identical(as.numeric(ncdf4::ncvar_get(nc, "time")), as.numeric(expected_time)) ||
      ncdf4::ncatt_get(nc, "streamflow", "units")$value != "m**3 s**-1") {
    stop("Unexpected native daily time axis or units")
  }
  q <- as.numeric(ncdf4::ncvar_get(nc, "streamflow"))
  # The two source encodings, decimal text and doubles, can differ by one ULP.
  if (length(q) != length(csv_flow) || any(!is.finite(q)) ||
      any(abs(q - csv_flow) > 4 * .Machine$double.eps * pmax(1, abs(q)))) {
    stop("Native daily streamflow values disagree with the outlet CSV")
  }
  data.frame(Series = row$Series, Model = row$Model, Scenario = row$Scenario,
             FlowRealization = member, FlowSourceFilename = files, Reach = as.character(row$Reach),
             TimeSeriesID = row$TimeSeriesID, NativeExperiment = field(paste0(prefix, "experiment_id")),
             RoutingModel = field("method_id"), HydrologicModel = field("hydromodel__method_id"),
             Downscaling = field("hydromodel__downscaling__method_id"),
             ForcingPostprocessing = field("hydromodel__downscaling__postprocessing_method_id"),
             VerifiedFlowDays = length(q), stringsAsFactors = FALSE)
}

goat_fetch_members <- function(out_dir, flow, refresh = FALSE) {
  for (pkg in c("curl", "jsonlite", "ncdf4")) {
    if (!requireNamespace(pkg, quietly = TRUE)) stop("Install the R package ", pkg)
  }
  flow <- flow[flow$Scenario %in% c("ssp245", "ssp585"), , drop = FALSE]
  if (!nrow(flow) || anyDuplicated(flow$Series)) stop("Need unique scenario rows from the flow manifest")
  endpoint <- "https://services.pacificclimate.org/hydromosaic/bulk-downloads"
  fetch <- function(i) {
    row <- flow[i, , drop = FALSE]
    rel <- file.path("Flow", "raw", as.character(row$Reach), "native", paste0(row$Series, ".nc"))
    path <- file.path(out_dir, rel)
    dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
    raw_csv <- file.path(out_dir, "Flow", row$RawFile)
    csv_flow <- utils::read.csv(raw_csv, skip = 7, header = FALSE, colClasses = c("NULL", "numeric"))[[1]]
    if (length(csv_flow) != row$Days || any(!is.finite(csv_flow))) stop("Invalid flow CSV ", raw_csv)
    validate <- function(file) goat_member_read(file, row, csv_flow)
    request <- jsonlite::toJSON(list(subids = list(as.character(row$Reach)), model = row$Model,
                                    scenario = row$CatalogScenario, variable = "streamflow", format = "netcdf"),
                                auto_unbox = TRUE)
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
        result <- tryCatch({
          h <- curl::new_handle(postfields = as.character(request), timeout = 240L, connecttimeout = 30L)
          curl::handle_setheaders(h, "Content-Type" = "application/json", "Accept" = "application/x-netcdf")
          response <- curl::curl_fetch_disk(endpoint, tmp, handle = h)
          if (response$status_code != 200L) stop("PCIC bulk HTTP status ", response$status_code)
          validate(tmp)
        }, error = identity)
        if (!inherits(result, "error")) break
        if (attempt < 3L) Sys.sleep(2^(attempt - 1L))
      }
      if (inherits(result, "error")) stop("Could not verify native member for ", row$Series, ": ", conditionMessage(result))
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
  if (!file.rename(tmp, file.path(dest, "flow_member_manifest.csv"))) stop("Could not commit the native member manifest")
  manifest
}

# Precipitation phase: ECCC/PCIC CanDCS-M6 prsn is the liquid-water equivalent
# of new snow, in mm/day. Both fractions are undefined on a day with zero total
# precipitation. For a season or year, use sum(Snow_mm)/sum(Precip_mm).
goat_precip_phase <- function(daily) {
  total <- daily$Precip_mm
  solid <- daily$Snow_mm
  if (!is.numeric(total) || !is.numeric(solid) || !length(total) ||
      length(total) != length(solid) || any(!is.finite(total)) || any(!is.finite(solid))) {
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
goat_climate_download <- function(url, dest) {
  last_error <- NULL
  for (attempt in 1:3) {
    last_error <- tryCatch({
      status <- utils::download.file(url, dest, method = "libcurl", mode = "wb", quiet = TRUE)
      if (status != 0L || !file.exists(dest) || file.size(dest) == 0) stop("Empty response")
      NULL
    }, error = identity)
    if (is.null(last_error)) return(invisible(dest))
    if (attempt < 3L) Sys.sleep(attempt * 2)
  }
  stop("Download failed: ", url, "\n", conditionMessage(last_error), call. = FALSE)
}

goat_climate_replace <- function(staged, path) {
  if (!file.rename(staged, path)) stop("Cannot publish climate file ", path)
}

goat_climate_dates <- function(calendar) {
  if (calendar == "360_day") {
    return(sprintf("%04d-%02d-%02d", rep(1950:2100, each = 360),
                   rep(rep(1:12, each = 30), times = 151), rep(1:30, times = 151 * 12)))
  }
  gregorian <- seq.Date(as.Date("1950-01-01"), as.Date("2100-12-31"), by = "day")
  if (calendar %in% c("noleap", "365_day")) {
    gregorian <- gregorian[format(gregorian, "%m-%d") != "02-29"]
  } else if (!calendar %in% c("standard", "gregorian", "proleptic_gregorian")) {
    stop("Unsupported source calendar: ", calendar)
  }
  as.character(gregorian)
}

goat_climate_axis <- function(doc, name) {
  node <- xml2::xml_find_first(doc, sprintf("//axis[@name='%s']/values", name))
  meta <- xml2::xml_attrs(node)
  if (!identical(unname(meta["spacing"]), "regularPoint")) stop("Irregular ", name, " axis")
  vals <- as.numeric(meta[c("start", "end", "resolution", "npts")])
  if (any(!is.finite(vals)) || vals[3] <= 0 || vals[4] < 1) stop("Invalid ", name, " axis")
  list(start = vals[1], end = vals[2], step = vals[3], size = vals[4])
}

goat_climate_nearest <- function(value, axis) {
  index <- round((value - axis$start) / axis$step)
  if (index < 0 || index >= axis$size) stop("Point outside CanDCS grid")
  axis$start + index * axis$step
}

goat_climate_input <- function(path, dates, latitude, longitude) {
  # NCSS headers identify units and the nearest grid cell returned. The subset
  # is a single point. NCSS can truncate coordinate labels to three decimals.
  x <- utils::read.csv(path, check.names = FALSE, colClasses = c("character", "NULL",
                         "numeric", "numeric", rep("numeric", 4)), stringsAsFactors = FALSE)
  expected <- c("time", "latitude[unit=degrees_north]", "longitude[unit=degrees_east]",
                "pr[unit=kg m-2 d-1]", "prsn[unit=kg m-2 d-1]",
                "tasmax[unit=degC]", "tasmin[unit=degC]")
  if (!identical(names(x), expected)) stop("Unexpected NCSS variables, order or units: ", paste(names(x), collapse = ", "))
  if (!identical(substr(x[[1]], 1, 10), dates)) stop("Incomplete or unordered native-calendar climate series")
  if (anyNA(x) || !all(is.finite(as.matrix(x[-1])))) stop("Missing or invalid values at climate point")
  if (any(abs(x[[2]] - latitude) > 0.001001) || any(abs(x[[3]] - longitude) > 0.001001)) {
    stop("NCSS returned a different grid cell from the nearest source cell")
  }
  if (any(x[[7]] > x[[6]])) stop("Minimum temperature exceeds maximum temperature")
  data.frame(Date = dates, Precip_mm = x[[4]], Snow_mm = x[[5]], Tmin_C = x[[7]], Tmax_C = x[[6]])
}

goat_climate_identity <- function(lines, model, scenario, realization) {
  attr <- function(name) {
    prefix <- paste0('String driving_', name, ' "')
    hits <- trimws(lines)
    hits <- hits[startsWith(hits, prefix)]
    if (length(hits) != 1L) stop("Missing climate GCM attribute: ", name)
    sub('";$', '', substring(hits, nchar(prefix) + 1L))
  }
  variant <- paste0("r", attr("realization_index"), "i", attr("initialization_index"),
                    "p", attr("physics_index"), "f", attr("forcing_index"))
  if (!identical(model, attr("model_id")) || !identical(paste("historical", scenario, sep = ","), attr("experiment_id")) ||
      !identical(realization, variant)) stop("Native climate GCM/SSP/variant disagrees with the catalog: ", model, " ", scenario)
  invisible(variant)
}

goat_climate_zero <- function(das_lines, variable, values) {
  first <- which(trimws(das_lines) == paste(variable, "{"))
  if (length(first) != 1L) stop("Missing packed metadata for ", variable)
  rest <- das_lines[(first + 1L):length(das_lines)]
  block <- trimws(rest[seq_len(match("}", trimws(rest)) - 1L)])
  attribute <- function(name) {
    hit <- grep(paste0("^[A-Za-z0-9]+ ", name, " "), block, value = TRUE)
    if (length(hit) != 1L) stop("Expected one packing attribute: ", name)
    as.numeric(sub(";.*$", "", sub("^[A-Za-z0-9]+ [A-Za-z0-9_]+ ", "", hit)))
  }
  step <- attribute("scale_factor")
  offset <- attribute("add_offset")
  stored_zero <- round(-offset / step) * step + offset
  if (!is.finite(stored_zero) || step <= 0 || any(values < -step / 2)) stop("Invalid precipitation packing")
  values[abs(values - stored_zero) < step / 1000] <- 0
  values
}

# ECCC supplies WGS84 decimal coordinates as x/y in its GeoMet station CSV.
# LATITUDE/LONGITUDE in the same file are encoded degrees/minutes/seconds.
goat_creston_target <- function(observed_dir) {
  path <- file.path(observed_dir, "Creston", "source", "stations", "1142160.csv")
  if (!file.exists(path)) stop("Missing downloaded ECCC Creston station metadata: ", path)
  station <- utils::read.csv(path, colClasses="character", stringsAsFactors=FALSE, check.names=FALSE)
  fields <- c("CLIMATE_IDENTIFIER","STN_ID","STATION_NAME","x","y")
  if (!all(fields %in% names(station)) || nrow(station) != 1L ||
      !identical(station$CLIMATE_IDENTIFIER,"1142160") || !identical(station$STN_ID,"1111") ||
      !identical(toupper(trimws(station$STATION_NAME)), "CRESTON")) stop("Invalid primary Creston station metadata.")
  lat <- as.numeric(station$y)
  lon <- as.numeric(station$x)
  if (!is.finite(lat) || !is.finite(lon) || lat < -90 || lat > 90 || lon < -180 || lon > 180) {
    stop("Invalid ECCC decimal geographic coordinates for Creston.")
  }
  data.frame(ClimateID=station$CLIMATE_IDENTIFIER, StationID=station$STN_ID,
             StationName=station$STATION_NAME, Latitude=lat, Longitude=lon, stringsAsFactors=FALSE)
}

goat_check_climate_target <- function(climate, target) {
  fields <- c("TargetClimateID","TargetStationID","RequestedLatitude","RequestedLongitude",
              "GridLatitude","GridLongitude","GridLatitudeOrigin","GridLongitudeOrigin",
              "GridLatitudeStep","GridLongitudeStep")
  err <- function() stop("The climate inputs must use the nearest CanDCS-M6 cell to ECCC Creston 1142160. Run the script in fresh mode.")
  if (!all(fields %in% names(climate)) || !nrow(climate)) err()
  if (!all(is.finite(as.matrix(climate[fields[-(1:2)]]))) ||
      anyNA(climate[fields[1:2]]) || any(as.character(climate$TargetClimateID)!=target$ClimateID) ||
      any(as.character(climate$TargetStationID)!=target$StationID) ||
      any(abs(climate$RequestedLatitude-target$Latitude) > 1e-8) ||
      any(abs(climate$RequestedLongitude-target$Longitude) > 1e-8)) err()
  for (axis in c("Latitude", "Longitude")) {
    at <- climate[[paste0("Grid",axis,"Origin")]]
    step <- climate[[paste0("Grid",axis,"Step")]]
    if (any(step <= 0)) err()
    expected <- at + round((target[[axis]] - at)/step)*step
    center <- climate[[paste0("Grid",axis)]]
    if (any(abs(center - expected)>0.000006) || diff(range(center))>0.00001) err()
  }
  invisible(TRUE)
}

goat_climate_member <- function(job, out_dir, latitude, longitude, refresh) {
  model <- job$Model
  scenario <- job$Scenario
  series <- paste(model, scenario, sep = "_")
  dest <- file.path("Climate", "daily", paste0(series, ".csv.gz"))
  daily_file <- file.path(out_dir, dest)
  metadata_dir <- file.path(out_dir, "Climate", "metadata")
  sidecar <- file.path(metadata_dir, paste0(series, ".csv"))
  packed_file <- file.path(metadata_dir, paste0(series, ".das"))
  station_match <- function(x) isTRUE(all.equal(as.numeric(x), c(latitude, longitude), tolerance = 1e-12))
  if (!refresh && file.exists(sidecar) && file.exists(daily_file) && file.exists(packed_file)) {
    m <- utils::read.csv(sidecar, stringsAsFactors = FALSE)
    if (nrow(m) == 1L && identical(m$DatasetPath, job$DatasetPath) && identical(m$CatalogModified, job$CatalogModified) &&
        identical(m$DailyFile, dest) && station_match(unlist(m[c("RequestedLatitude", "RequestedLongitude")])) &&
        identical(m$MD5, unname(tools::md5sum(daily_file))) && identical(m$SchemaVersion, 2L)) {
      goat_climate_identity(readLines(packed_file, warn = FALSE), model, scenario, job$Realization)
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
  goat_climate_download(metadata_url, meta_tmp)
  goat_climate_download(packing_url, packed_tmp)
  xml <- xml2::read_xml(meta_tmp)
  time_axis <- goat_climate_axis(xml, "time")
  attr_node <- function(name) xml2::xml_find_first(xml,
    sprintf("//*[local-name()='axis' and @name='time']/*[local-name()='attribute' and @name='%s']", name))
  calendar <- xml2::xml_attr(attr_node("calendar"), "value")
  dates <- goat_climate_dates(calendar)
  if (time_axis$start != 0 || time_axis$step != 1 || time_axis$size != length(dates) ||
      time_axis$end != length(dates) - 1 || !startsWith(xml2::xml_attr(attr_node("units"), "value"), "days since 1950-01-01")) {
    stop("Unexpected daily time axis for ", series)
  }
  lat_axis <- goat_climate_axis(xml, "lat")
  lon_axis <- goat_climate_axis(xml, "lon")
  cell_lat <- goat_climate_nearest(latitude, lat_axis)
  cell_lon <- goat_climate_nearest(longitude, lon_axis)
  point_url <- paste0(base_url, "?var=pr,prsn,tasmax,tasmin&latitude=", format(latitude, digits = 12, trim = TRUE),
                      "&longitude=", format(longitude, digits = 12, trim = TRUE),
                      "&time_start=", dates[1], "T12:00:00Z&time_end=", tail(dates, 1), "T12:00:00Z&accept=csv")
  goat_climate_download(point_url, raw_tmp)
  daily <- goat_climate_input(raw_tmp, dates, cell_lat, cell_lon)
  das <- readLines(packed_tmp, warn = FALSE)
  goat_climate_identity(das, model, scenario, job$Realization)
  daily$Precip_mm <- goat_climate_zero(das, "pr", daily$Precip_mm)
  daily$Snow_mm <- goat_climate_zero(das, "prsn", daily$Snow_mm)
  daily <- goat_precip_phase(daily)
  connection <- gzfile(daily_tmp, "wt")
  tryCatch(utils::write.csv(daily, connection, row.names = FALSE, na = ""), finally = close(connection))
  record <- data.frame(Model = model, Scenario = scenario, Series = series, Realization = job$Realization,
       Calendar = calendar, FirstDate = dates[1], LastDate = tail(dates, 1), Days = length(dates),
       RequestedLatitude = latitude, RequestedLongitude = longitude,
       GridLatitude = round(cell_lat, 7), GridLongitude = round(cell_lon, 7),
       GridLatitudeOrigin = lat_axis$start, GridLongitudeOrigin = lon_axis$start,
       GridLatitudeStep = lat_axis$step, GridLongitudeStep = lon_axis$step,
       DailyFile = dest, DatasetPath = job$DatasetPath, CatalogModified = job$CatalogModified, SourceURL = point_url,
       GridMetadataURL = metadata_url, PackingMetadataURL = packing_url, MD5 = unname(tools::md5sum(daily_tmp)),
       SchemaVersion = 2L, stringsAsFactors = FALSE)
  utils::write.csv(record, side_tmp, row.names = FALSE)
  goat_climate_replace(daily_tmp, daily_file)
  goat_climate_replace(packed_tmp, packed_file)
  goat_climate_replace(side_tmp, sidecar)
  record
}

goat_fetch_climate <- function(out_dir, models, target, refresh = FALSE) {
  latitude <- target$Latitude
  longitude <- target$Longitude
  if (!requireNamespace("xml2", quietly = TRUE)) stop("Install the R package xml2 to read the THREDDS catalog.")
  if (!is.character(models) || !length(models) || anyNA(models) || anyDuplicated(models)) stop("Specify unique climate model names")
  if (length(latitude) != 1 || length(longitude) != 1 || !all(is.finite(c(latitude, longitude)))) stop("Specify the coordinates of the primary Creston climate station.")
  prev <- options(timeout = max(180, getOption("timeout", 60)))
  on.exit(options(prev), add = TRUE)
  metadata_dir <- file.path(out_dir, "Climate", "metadata")
  dir.create(metadata_dir, showWarnings = FALSE, recursive = TRUE)
  dir.create(file.path(out_dir, "Climate", "daily"), showWarnings = FALSE, recursive = TRUE)
  catalog_url <- paste0("https://pavics.ouranos.ca/twitcher/ows/proxy/thredds/catalog/",
                        "datasets/simulations/bias_adjusted/cmip6/pcic/CanDCS-M6/catalog.xml")
  catalog <- file.path(metadata_dir, "CanDCS-M6_catalog.xml")
  if (!file.exists(catalog) || refresh) {
    staged <- tempfile(tmpdir = metadata_dir)
    on.exit(unlink(staged), add = TRUE)
    goat_climate_download(catalog_url, staged)
    xml2::read_xml(staged)
    goat_climate_replace(staged, catalog)
  }
  nodes <- xml2::xml_find_all(xml2::read_xml(catalog), "//*[@urlPath]")
  paths <- xml2::xml_attr(nodes, "urlPath")
  modified <- xml2::xml_text(xml2::xml_find_first(nodes, "./*[local-name()='date' and @type='modified']"))
  jobs <- lapply(models, function(model) lapply(c("ssp245", "ssp585"), function(scenario) {
    key <- paste0("day_MBCn+PCIC-Blend_", model, "_historical+", scenario, "_")
    hits <- which(startsWith(basename(paths), key) & endsWith(paths, ".ncml"))
    if (length(hits) != 1L) stop("Expected exactly one CanDCS-M6 file for ", model, " ", scenario)
    path <- paths[hits]
    realization <- sub("_.*", "", substring(basename(path), nchar(key) + 1L))
    if (!grepl("^r[0-9]+i[0-9]+p[0-9]+f[0-9]+$", realization)) stop("Unrecognized CMIP6 member: ", path)
    list(Model = model, Scenario = scenario, DatasetPath = path, Realization = realization, CatalogModified = modified[hits])
  }))
  jobs <- do.call(c, jobs)
  # Limit active requests. Windows uses the same retrieval code sequentially.
  workers <- if (.Platform$OS.type == "windows") 1L else min(3L, length(jobs))
  records <- parallel::mclapply(jobs, goat_climate_member, out_dir = out_dir, latitude = latitude, longitude = longitude,
                                refresh = refresh, mc.cores = workers, mc.preschedule = FALSE)
  failures <- !vapply(records, is.data.frame, logical(1))
  if (any(failures)) stop("Climate retrieval incomplete: ", paste(records[failures], collapse = "\n"))
  manifest <- do.call(rbind, records)
  manifest$TargetClimateID <- target$ClimateID
  manifest$TargetStationID <- target$StationID
  manifest$TargetStationName <- target$StationName
  goat_check_climate_target(manifest, target)
  manifest_file <- file.path(out_dir, "Climate", "Climate_manifest.csv")
  tmp <- tempfile(tmpdir = dirname(manifest_file))
  on.exit(unlink(tmp), add = TRUE)
  utils::write.csv(manifest, tmp, row.names = FALSE)
  goat_climate_replace(tmp, manifest_file)
  manifest
}

goat_matched_runs <- function(flow, members, climate, models) {
  scenarios <- c("ssp245", "ssp585")
  want <- expand.grid(Model = models, Scenario = scenarios, stringsAsFactors = FALSE)
  want$Series <- paste(want$Model, want$Scenario, sep = "_")
  routed <- flow[flow$Scenario %in% scenarios, , drop = FALSE]
  align <- function(rows, product) {
    keys <- paste(rows$Model, rows$Scenario, sep = "_")
    if (anyDuplicated(keys) || !setequal(keys, want$Series) ||
        !identical(as.character(rows$Series), keys)) {
      stop(product, " is missing a requested GCM/SSP or has inconsistent pair identifiers.")
    }
    rows[match(want$Series, keys), , drop = FALSE]
  }
  routed <- align(routed, "Streamflow")
  members <- align(members, "Routed NetCDF metadata")
  climate <- align(climate, "Climate")
  variant <- as.character(climate$Realization)
  if (anyNA(variant) || any(!grepl("^r[0-9]+i[0-9]+p[0-9]+f[0-9]+$", variant)) ||
      !identical(variant, as.character(members$FlowRealization))) {
    stop("Climate and routed flow disagree on the CMIP6 realization for: ",
         paste(want$Series[is.na(variant) | is.na(members$FlowRealization) |
                             variant != members$FlowRealization], collapse = ", "))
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

download_goat_cmip6 <- function(out_dir = "Goat_CMIP6_Inputs",
                                models = goat_flow_models(), refresh = FALSE,
                                target = goat_creston_target(file.path(dirname(out_dir), "Fresh_Observations"))) {
  if (!is.character(out_dir) || length(out_dir) != 1L || is.na(out_dir) || !nzchar(out_dir)) {
    stop("Supply an output directory.")
  }
  if (!is.logical(refresh) || length(refresh) != 1L || is.na(refresh)) stop("refresh must be TRUE or FALSE.")
  if (!length(models) || anyNA(models) || anyDuplicated(models) || !all(models %in% goat_flow_models())) {
    stop("Supply distinct model names from: ", paste(goat_flow_models(), collapse = ", "))
  }
  packages <- c("jsonlite", "xml2", "curl", "ncdf4")
  missing <- packages[!vapply(packages, requireNamespace, quietly = TRUE, FUN.VALUE = logical(1))]
  if (length(missing)) {
    stop("Install the required R packages: install.packages(c(",
         paste(sprintf('"%s"', missing), collapse = ", "), "))")
  }
  if (!dir.exists(out_dir) && !dir.create(out_dir, recursive = TRUE)) stop("Cannot create output directory.")
  out_dir <- normalizePath(out_dir, mustWork = TRUE)
  # The run index is a completion marker. Remove a previous one before updating
  # either source so an interrupted refresh cannot advertise a completed pair.
  index_path <- file.path(out_dir, "matched_runs.csv")
  if (file.exists(index_path) && !file.remove(index_path)) stop("Cannot update the existing run index.")
  message("Downloading ", length(models), " GCM(s) under SSP2-4.5 and SSP5-8.5 to ", out_dir)
  flow <- goat_fetch_flow(out_dir, models = models, refresh = refresh)
  members <- goat_fetch_members(out_dir, flow, refresh = refresh)
  climate <- goat_fetch_climate(out_dir, models = models, target = target, refresh = refresh)
  runs <- goat_matched_runs(flow, members, climate, models)
  wanted_files <- file.path(out_dir, c(runs$ClimateFile, unique(runs$FlowFile), "Flow/streamflow_reference.csv.gz"))
  if (!all(file.exists(wanted_files))) stop("A manifest entry points to a missing daily file.")
  temporary <- tempfile(".matched-", tmpdir = out_dir)
  on.exit(unlink(temporary), add = TRUE)
  utils::write.csv(runs, temporary, row.names = FALSE, na = "")
  if (!file.rename(temporary, index_path)) stop("Could not publish the completed run index.")
  message("Verified ", nrow(runs), " GCM/SSP pairs and the separate historical flow reference. Index: ", index_path)
  invisible(runs)
}

# Download five ECCC Creston station records as separate, unfilled daily series.
# All requests contact the public service each run. CSV source files are retained.
goat_fetch_creston <- function(observations_dir, as_of=Sys.Date(), refresh=FALSE) {
  as_of <- as.Date(as_of)
  stopifnot(length(as_of)==1L, !is.na(as_of))
  dir.create(observations_dir, recursive=TRUE, showWarnings=FALSE)
  stage <- tempfile("Creston_fetch_",tmpdir=observations_dir)
  dir.create(stage)
  on.exit(unlink(stage,recursive=TRUE),add=TRUE)
  for (folder in c("source/stations","source/daily","daily")) dir.create(file.path(stage,folder),recursive=TRUE)
  ids <- c("1142160","114B1F0","1142161","1142164","1148790")
  geomet <- "https://api.weather.gc.ca/collections"
  station_url <- function(id) sprintf("%s/climate-stations/items?CLIMATE_IDENTIFIER=%s&f=csv",geomet,id)
  previous_timeout <- getOption("timeout")
  options(timeout=max(240,previous_timeout))
  on.exit(options(timeout=previous_timeout),add=TRUE)
  get_csv <- function(url,rel) {
    path <- file.path(stage,rel)
    previous <- file.path(observations_dir,"Creston",rel)
    if (!refresh && file.exists(previous) && is.finite(file.size(previous)) && file.size(previous)>0L) {
      cached <- tryCatch(utils::read.csv(previous,colClasses="character",check.names=FALSE,
          na.strings=character(),fileEncoding="UTF-8-BOM"),error=function(e)NULL)
      if (!is.null(cached)) {
        dir.create(dirname(path),recursive=TRUE,showWarnings=FALSE)
        if (!file.copy(previous,path,overwrite=TRUE)) stop("Cannot reuse Creston source: ",previous)
        return(list(data=cached,stamp="cached"))
      }
      message("Invalid cached Creston file; re-fetching ",basename(previous))
    }
    for(attempt in seq_len(3L)) {
      got <- tryCatch({
        status <- utils::download.file(url,path,quiet=TRUE,mode="wb",method="libcurl")
        if(status!=0L) stop("Download returned status ",status)
        if(file.info(path)$size==0L) stop("Empty download")
        dat <- utils::read.csv(path,colClasses="character",check.names=FALSE,na.strings=character(),fileEncoding="UTF-8-BOM")
        list(data=dat,stamp=format(Sys.time(),"%Y-%m-%dT%H:%M:%SZ",tz="UTC"))
      },error=function(e)e)
      if(!inherits(got,"error"))return(got)
      if(attempt<3L) Sys.sleep(attempt)
    }
    stop(url,": ",conditionMessage(got))
  }
  manifest_row <- function(id,kind,rel,url,stamp,n,first,last) {
    path <- file.path(stage,rel)
    data.frame(ClimateID=id,Source=kind,File=rel,URL=url,RetrievedUTC=stamp,
               Rows=n,FirstDate=first,LastDate=last,Bytes=file.info(path)$size,
               MD5=unname(tools::md5sum(path)),stringsAsFactors=FALSE)
  }
  run_tasks <- function(xs,fn) {
    jobs <- if(.Platform$OS.type=="windows")1L else min(5L,length(xs))
    result <- if(jobs>1L)parallel::mclapply(xs,fn,mc.cores=jobs,mc.preschedule=FALSE) else lapply(xs,fn)
    failures <- vapply(result,function(x)is.null(x)||inherits(x,"try-error"),logical(1))
    if(any(failures))stop("One or more ECCC station requests failed: ",paste(unlist(result[failures]),collapse="; "))
    result
  }
  inventory <- run_tasks(ids,function(id) {
    rel <- file.path("source/stations",paste0(id,".csv"))
    url <- station_url(id)
    got <- get_csv(url,rel)
    x <- got$data
    stopifnot(nrow(x)==1L,x$CLIMATE_IDENTIFIER==id,!is.na(as.Date(x$DLY_FIRST_DATE)))
    entry<-manifest_row(id,"station inventory",rel,url,got$stamp,1L,substr(x$DLY_FIRST_DATE,1,10),substr(x$DLY_LAST_DATE,1,10))
    list(row=x,entry=entry)
  })
  stations <- do.call(rbind,lapply(inventory,"[[","row"))
  entries <- lapply(inventory,"[[","entry")
  bounds <- run_tasks(ids,function(id) {
    take <- function(sortby,tag) {
      url <- sprintf("%s/climate-daily/items?CLIMATE_IDENTIFIER=%s&sortby=%s&limit=1&f=csv",geomet,id,sortby)
      rel <- file.path("source/stations",paste0(id,"_daily_",tag,".csv"))
      got <- get_csv(url,rel)
      x <- got$data
      stopifnot(nrow(x)==1L,x$CLIMATE_IDENTIFIER==id)
      dt <- as.Date(x$LOCAL_DATE)
      list(date=dt,entry=manifest_row(id,paste("daily service",tag),rel,url,got$stamp,1L,format(dt),format(dt)))
    }
    list(first=take("LOCAL_DATE","first"),last=take("-LOCAL_DATE","last"))
  })
  stations$DailyServiceFirst <- as.Date(vapply(bounds,function(x)format(x$first$date),""))
  stations$DailyServiceLast <- as.Date(vapply(bounds,function(x)format(x$last$date),""))
  for(b in bounds) entries <- c(entries,list(b$first$entry,b$last$entry))
  write_csv <- function(x,path) utils::write.csv(x,file.path(stage,path),row.names=FALSE,na="")
  write_csv(stations,"station_inventory.csv")
  jobs <- list()
  for (i in seq_len(nrow(stations))) {
    first <- stations$DailyServiceFirst[i]
    last <- min(as_of,stations$DailyServiceLast[i])
    if(first>last)next
    for (year in seq(as.integer(format(first,"%Y")),as.integer(format(last,"%Y")),by=8L)) {
      lo <- max(first,as.Date(sprintf("%04d-01-01",year)))
      hi <- min(last,as.Date(sprintf("%04d-12-31",year+7L)))
      jobs[[length(jobs)+1L]] <- list(id=stations$CLIMATE_IDENTIFIER[i],stn=stations$STN_ID[i],start=lo,end=hi)
    }
  }
  selected <- c("MEAN_TEMPERATURE","MIN_TEMPERATURE","MAX_TEMPERATURE","TOTAL_PRECIPITATION","TOTAL_RAIN","TOTAL_SNOW","SNOW_ON_GROUND")
  standard <- c("Tmean_C","Tmin_C","Tmax_C","Precip_mm","Rain_mm","NewSnow_cm","SnowOnGround_cm")
  flags <- c("TmeanFlag","TminFlag","TmaxFlag","PrecipFlag","RainFlag","NewSnowFlag","SnowOnGroundFlag")
  requests <- run_tasks(jobs,function(job) {
    url <- sprintf("%s/climate-daily/items?CLIMATE_IDENTIFIER=%s&datetime=%s/%s&limit=7500&sortby=LOCAL_DATE&f=csv",geomet,job$id,job$start,job$end)
    rel <- file.path("source/daily",sprintf("%s_%s_%s.csv",job$id,job$start,job$end))
    got <- get_csv(url,rel)
    x <- got$data
    need <- c("LOCAL_DATE","CLIMATE_IDENTIFIER","STN_ID",selected,paste0(selected,"_FLAG"))
    stopifnot(all(need %in% names(x)), nrow(x)<7500L)
    dd <- as.Date(x$LOCAL_DATE)
    stopifnot(all(x$CLIMATE_IDENTIFIER==job$id),all(x$STN_ID==job$stn),
              !anyNA(dd),!is.unsorted(dd,strictly=TRUE),all(dd>=job$start & dd<=job$end))
    list(path=rel,entry=manifest_row(job$id,"daily observations",rel,url,got$stamp,length(dd),
                              if(length(dd))format(min(dd)) else "", if(length(dd))format(max(dd)) else ""))
  })
  entries <- do.call(rbind,c(entries,lapply(requests,"[[","entry")))
  write_csv(entries,"source_manifest.csv")
  counts <- list(); periods <- list()
  for(id in ids) {
    items <- entries[entries$ClimateID==id & entries$Source=="daily observations",]
    if(!nrow(items)) next
    src <- do.call(rbind,lapply(items$File,function(f)read.csv(file.path(stage,f),colClasses="character",check.names=FALSE,na.strings=character())))
    if(!nrow(src)) stop("No ECCC daily data for station ",id)
    d <- data.frame(Date=as.Date(src$LOCAL_DATE),ClimateID=src$CLIMATE_IDENTIFIER,StationID=src$STN_ID)
    for(i in seq_along(standard)) {
      val <- src[[selected[i]]]
      d[[standard[i]]] <- as.numeric(val)
      stopifnot(all(val=="" | is.finite(d[[standard[i]]])))
      d[[flags[i]]] <- src[[paste0(selected[i],"_FLAG")]]
    }
    d <- d[order(d$Date),c("Date","ClimateID","StationID",standard,flags)]
    stopifnot(all(d$Date<=as_of),!anyDuplicated(d$Date),nrow(d)==sum(items$Rows))
    target <- gzfile(file.path(stage,"daily",paste0(id,".csv.gz")),"wt")
    tryCatch(utils::write.csv(d,target,row.names=FALSE,na=""),finally=close(target))
    met <- sapply(d[standard],is.finite)
    e <- data.frame(ClimateID=id,StationID=d$StationID[1],StationName=src$STATION_NAME[1],
         Start=min(d$Date),End=max(d$Date),Rows=nrow(d),
         RowsWithCoreMeasurement=sum(rowSums(met)>0), t(colSums(met)),check.names=FALSE)
    counts[[id]] <- e
    yr <- as.integer(format(d$Date,"%Y")); mo <- as.integer(format(d$Date,"%m"))
    for(y in seq.int(min(yr),as.integer(format(as_of,"%Y")))) {
      if(as.Date(sprintf("%d-09-30",y))>as_of)next
      z <- d[yr==y & mo==9L,,drop=FALSE]; vals<-z[standard]
      nn <- vapply(vals,function(v)sum(is.finite(v)),0L)
      periods[[length(periods)+1L]] <- data.frame(ClimateID=id,Year=y,SeptemberRows=nrow(z),
        t(stats::setNames(nn,paste0(standard,"_days"))),SeptemberPrecip_mm=if(nn["Precip_mm"]==30L)sum(z$Precip_mm) else NA_real_,
        WithinReturnedDateRange=as.Date(sprintf("%d-09-01",y))>=min(d$Date) & as.Date(sprintf("%d-09-30",y))<=max(d$Date),
        WithinCoreMeasurementSpan=if(any(rowSums(met)>0)) as.Date(sprintf("%d-09-01",y))>=min(d$Date[rowSums(met)>0]) & as.Date(sprintf("%d-09-30",y))<=max(d$Date[rowSums(met)>0]) else FALSE)
    }
  }
  write_csv(do.call(rbind,counts),"coverage.csv"); write_csv(do.call(rbind,periods),"september_coverage.csv")
  cat("ECCC Creston daily weather records, retrieved live.\nEach station is separate. source/stations and source/daily retain each complete provider CSV with all native fields and flags.\ndaily holds selected variables and measurement flags for each station, in the units shown by the column names. NewSnow_cm is depth of newly fallen snow. A depth in cm does not provide its water equivalent.\nThe coverage table counts station rows and finite values per variable, including trace amounts with their original flag. A row can lack every selected measurement.\nSeptember totals require 30 nonmissing daily precipitation observations. WithinReturnedDateRange describes the span of dated rows. WithinCoreMeasurementSpan tests the span where the station reports at least one selected element. Placeholder dates after observations ended remain in the raw and normalized data. element_coverage.csv identifies the actual last observation of each native meteorological element.\n",file=file.path(stage,"README.txt"))
  goat_creston_elements(stage)
  destination <- file.path(observations_dir,"Creston")
  old <- NULL
  if(dir.exists(destination)) {
    old <- tempfile("Creston_previous_",tmpdir=observations_dir)
    if(!file.rename(destination,old)) stop("Could not stage existing Creston output")
  }
  if(!file.rename(stage,destination)) {
    if(!is.null(old))file.rename(old,destination)
    stop("Could not publish verified Creston observations")
  }
  if(!is.null(old))unlink(old,recursive=TRUE)
  invisible(file.path(destination,"daily","1142160.csv.gz"))
}


# Coverage of every numeric meteorological element from the full native response.
goat_creston_elements <- function(station_dir) {
  m <- utils::read.csv(file.path(station_dir,"source_manifest.csv"),colClasses="character")
  info <- list()
  for(id in unique(m$ClimateID)) {
    src <- m$File[m$ClimateID==id & m$Source=="daily observations"]
    if(!length(src))next
    raw <- do.call(rbind,lapply(src,function(path)
      read.csv(file.path(station_dir,path),colClasses="character",check.names=FALSE,na.strings=character())))
    dates <- as.Date(raw$LOCAL_DATE)
    fields <- sub("_FLAG$","",names(raw)[endsWith(names(raw),"_FLAG")])
    for(field in fields) {
      good <- is.finite(as.numeric(raw[[field]]))
      info[[length(info)+1L]] <- data.frame(ClimateID=id,StationID=raw$STN_ID[1],Element=field,
        N=sum(good),FirstObservation=if(any(good))format(min(dates[good])) else "",
        LatestObservation=if(any(good))format(max(dates[good])) else "")
    }
  }
  utils::write.csv(do.call(rbind,info),file.path(station_dir,"element_coverage.csv"),row.names=FALSE,na="")
}

# Optional independent live ECCC bulk check of the seven normalized climate
# observations and their quality flags for one full year of the primary station.
goat_check_creston_bulk <- function(observations_dir,year=2000L) {
  root <- file.path(observations_dir,"Creston")
  dir.create(file.path(root,"qa"),showWarnings=FALSE)
  url <- paste0("https://climate.weather.gc.ca/climate_data/bulk_data_e.html?format=csv&stationID=1111&Year=",
                year,"&Month=1&Day=1&timeframe=2&submit=Download%20Data")
  raw <- file.path(root,"qa",sprintf("ECCC_bulk_1111_%d.csv",year))
  utils::download.file(url,raw,mode="wb",quiet=TRUE)
  x <- utils::read.csv(raw,colClasses="character",check.names=FALSE,fileEncoding="UTF-8-BOM",na.strings=character())
  y <- utils::read.csv(file.path(root,"daily","1142160.csv.gz"),colClasses="character",na.strings=character())
  i <- match(x[["Date/Time"]],y$Date)
  stopifnot(!anyNA(i),all(x[["Climate ID"]]=="1142160"),!anyDuplicated(x[["Date/Time"]]),
            nrow(x)==as.integer(as.Date(sprintf("%d-01-01",year+1L))-as.Date(sprintf("%d-01-01",year))))
  val <- c("Mean Temp (°C)"="Tmean_C","Min Temp (°C)"="Tmin_C","Max Temp (°C)"="Tmax_C",
           "Total Precip (mm)"="Precip_mm","Total Rain (mm)"="Rain_mm","Total Snow (cm)"="NewSnow_cm","Snow on Grnd (cm)"="SnowOnGround_cm")
  flag <- c("Mean Temp Flag"="TmeanFlag","Min Temp Flag"="TminFlag","Max Temp Flag"="TmaxFlag",
            "Total Precip Flag"="PrecipFlag","Total Rain Flag"="RainFlag","Total Snow Flag"="NewSnowFlag","Snow on Grnd Flag"="SnowOnGroundFlag")
  for(n in names(val))stopifnot(identical(as.numeric(x[[n]]),as.numeric(y[[val[[n]]]][i])))
  for(n in names(flag))stopifnot(identical(x[[n]],y[[flag[[n]]]][i]))
  z <- data.frame(Station="CRESTON",ClimateID="1142160",Year=year,Rows=nrow(x),MeasurementFields=length(val),
       FlagFields=length(flag),Match=TRUE,SourceURL=url,RetrievedUTC=format(Sys.time(),"%Y-%m-%dT%H:%M:%SZ",tz="UTC"),
       MD5=unname(tools::md5sum(raw)))
  utils::write.csv(z,file.path(root,"qa","independent_bulk_check.csv"),row.names=FALSE)
  invisible(z)
}

# Water Survey of Canada daily discharge

# Retrieve the full published Water Survey of Canada daily mean discharge file for each station.
# Input dates are local calendar dates. Data come from the historical daily service.
# WSC symbols and provider daily quality grades are retained. Recent daily means are separate from the historical archive.
wsc_read_historical <- function(path, station) {
  x <- utils::read.csv(path, check.names=FALSE, stringsAsFactors=FALSE, colClasses="character",
                       fileEncoding="UTF-8-BOM", na.strings=character(0))
  names(x) <- trimws(names(x))
  if (ncol(x) != 5L || !identical(names(x)[1:2],c("ID","Date")) ||
      !startsWith(names(x)[3],"Parameter/") || !startsWith(names(x)[4],"Value/") ||
      !startsWith(names(x)[5],"Symbol/") || nrow(x)==0L || any(x[[1]] != station) ||
      !all(startsWith(x[[3]], "discharge/"))) stop("Unexpected WSC data response for ",station)
  dates <- as.Date(x[[2]],format="%Y-%m-%d")
  val <- suppressWarnings(as.numeric(x[[4]]))
  if (anyNA(dates) || any(x[[2]]!=format(dates,"%Y-%m-%d")) || anyDuplicated(dates) ||
      any(!is.finite(val)) || any(val<0)) stop("Invalid date or daily mean discharge for ",station)
  data.frame(Date=x[[2]], Flow=val, Status="Approved", Flag=x[[5]],
             Grade="",Qualifiers="",Qualifier="",SourceApproval="",Source="Historical",
             stringsAsFactors=FALSE)[order(dates),]
}

wsc_file_sha256 <- function(path) {
  choices <- Sys.which(c("sha256sum","shasum","openssl"))
  if (nzchar(choices[1])) {
    result <- system2(choices[1], shQuote(path), stdout=TRUE)
  } else if (nzchar(choices[2])) {
    result <- system2(choices[2],c("-a","256",shQuote(path)),stdout=TRUE)
  } else if (nzchar(choices[3])) {
    result <- system2(choices[3],c("dgst","-sha256",shQuote(path)),stdout=TRUE)
  } else if (requireNamespace("openssl",quietly=TRUE)) {
    con <- file(path,"rb")
    on.exit(close(con))
    return(as.character(openssl::sha256(con)))
  } else {
    message("SHA-256 utility not available; hashes in this refresh manifest will be blank.")
    return(NA_character_)
  }
  pattern <- "[a-fA-F0-9]{64}"
  match <- regmatches(result[1],regexpr(pattern,result[1]))
  if (length(match)!=1L) stop("SHA-256 command failed for ",path)
  tolower(match)
}

wsc_read_recent <- function(path, station) {
  x <- utils::read.csv(path, check.names=FALSE, stringsAsFactors=FALSE, colClasses="character",
                       fileEncoding="UTF-8-BOM", na.strings=character(0))
  names(x) <- trimws(names(x))
  if(ncol(x)!=9L || !identical(names(x)[1:2],c("ID","Date")) || !startsWith(names(x)[7],"Approval/") ||
     !startsWith(names(x)[8],"Grade/") || any(x[[1]] != station) || any(x[[3]]!="6")) {
    stop("Unexpected daily mean response for ",station)
  }
  # Both active gauges use UTC-07 local standard time. The service time-stamps the start of the day in UTC.
  if(any(!grepl("T07:00:00Z$",x[[2]]))) stop("Check daily timestamp alignment for ",station)
  days <- substr(x[[2]],1,10)
  if(any(is.na(as.Date(days))) || anyDuplicated(days))stop("Invalid or duplicate recent daily dates for ", station)
  keep <- nzchar(trimws(x[[4]]))
  val <- as.numeric(x[[4]][keep])
  if(any(!is.finite(val)) || any(val<0))stop("Invalid recent daily discharge for ",station)
  approval <- sub("/.*","",x[[7]][keep])
  if(any(!nzchar(approval))) stop("Missing provider approval classification for ",station)
  data.frame(Date=days[keep], Flow=val, Status=approval, Flag=x[[6]][keep],
             Grade=x[[8]][keep],Qualifiers=x[[9]][keep],Qualifier=x[[5]][keep],
             SourceApproval=x[[7]][keep],Source=rep("Real-time daily mean",sum(keep)), stringsAsFactors=FALSE)
}

goat_fetch_wsc <- function(observations_dir="Fresh_Observations", as_of=Sys.Date(), refresh=FALSE) {
  dir.create(observations_dir,recursive=TRUE,showWarnings=FALSE)
  dir.create(file.path(observations_dir,"WSC_raw"),showWarnings=FALSE)
  as_of <- as.Date(as_of)
  if(length(as_of)!=1L || is.na(as_of))stop("Provide a single valid as_of date")
  end <- format(as_of,"%Y-%m-%d")
  stations <- c("08NH004","08NH084","08NH115")
  newfiles <- tempfile("wsc-refresh-",tmpdir=observations_dir)
  dir.create(file.path(newfiles,"WSC_raw"),recursive=TRUE)
  on.exit(unlink(newfiles,recursive=TRUE),add=TRUE)
  saved <- list()
  get_one <- function(station,kind,address,first,last) {
    filename <- paste0(station,"_WSC_",kind,"_daily.csv")
    name <- file.path("WSC_raw",filename); tmp <- file.path(newfiles,name)
    prior <- file.path(observations_dir,name)
    cached <- NULL
    if (!refresh && file.exists(prior) && is.finite(file.size(prior)) && file.size(prior)>0L) {
      cached <- tryCatch(if(kind=="historical") wsc_read_historical(prior,station)
                         else wsc_read_recent(prior,station),error=function(e)NULL)
    }
    if (!is.null(cached)) {
      if (!file.copy(prior,tmp,overwrite=TRUE)) stop("Cannot reuse WSC source: ",prior)
      x <- cached
    } else {
      code <- utils::download.file(address,tmp,mode="wb",quiet=TRUE,method="libcurl")
      if(!identical(as.integer(code),0L)) stop("WSC download failed for ",station)
      x <- if(kind=="historical") wsc_read_historical(tmp,station) else wsc_read_recent(tmp,station)
    }
    if(any(x$Date < first | x$Date > last))stop("WSC returned dates outside the request")
    meta <- data.frame(Station=station, SourceURL=address, Source=kind,
              RetrievedUTC=format(Sys.time(),"%Y-%m-%dT%H:%M:%SZ",tz="UTC"),
              StartQuery=first, EndQuery=last, Bytes=file.info(tmp)$size, SHA256=wsc_file_sha256(tmp),
              File=name, Rows=nrow(x), First=if(nrow(x))min(x$Date) else "",
              Last=if(nrow(x)) max(x$Date) else "",stringsAsFactors=FALSE)
    list(x=x,meta=meta)
  }
  for(station in stations) {
    address <- paste0("https://wateroffice.ec.gc.ca/services/daily_data/csv/inline?stations%5B%5D=",
                      station,"&parameters%5B%5D=flow&start_date=1900-01-01&end_date=",end)
    archive <- get_one(station,"historical",address,"1900-01-01",end)
    saved[[length(saved)+1L]] <- archive$meta
    normalized <- archive$x
    if(station %in% c("08NH084","08NH115")) {
      # Request one month of overlap, with a maximum look-back of five years (the service retention).
      first <- max(as.Date(max(normalized$Date))-30L, seq(as_of,by="-5 years",length.out=2)[2])
      first <- format(first,"%Y-%m-%d")
      address <- paste0("https://wateroffice.ec.gc.ca/services/real_time_data/csv/inline?stations%5B%5D=",
                      station,"&parameters%5B%5D=6&start_date=",first,"%2000%3A00%3A00&end_date=",end,
                      "%2023%3A59%3A59")
      recent <- get_one(station,"realtime",address,first,end)
      saved[[length(saved)+1L]] <- recent$meta
      # Historical archive values always supersede real-time versions of the same date.
      extra <- recent$x[!recent$x$Date %in% normalized$Date,]
      normalized <- rbind(normalized,extra)
      normalized <- normalized[order(normalized$Date),]
    }
    utils::write.csv(normalized,file.path(newfiles,paste0("daily_",station,".csv")),
                     row.names=FALSE,na="")
  }
  manifest <- do.call(rbind,saved)
  utils::write.csv(manifest,file.path(newfiles,"WSC_download_manifest.csv"),row.names=FALSE,na="")
  for(name in c(manifest$File,paste0("daily_",stations,".csv"),"WSC_download_manifest.csv")) {
    if(!file.copy(file.path(newfiles,name),file.path(observations_dir,name),overwrite=TRUE))
      stop("Could not install ",name)
  }
  invisible(manifest)
}

# Goat River near Erickson | September low-flow periods from daily PCIC routed VIC-GL–Raven and matched CMIP6 climate.
# Run Run_Goat_From_Source.R to retrieve provider files. This analysis stage reads daily files from disk.
# The analysis uses base R once the daily input files are in place.

# Rebuild observed Goat and Arrow September low-flow minima from downloaded WSC daily records.
goat_observed_gauges <- function(observed_dir) {
  load_gauge <- function(station, output) {
    x <- utils::read.csv(file.path(observed_dir, paste0("daily_", station, ".csv")),
                         stringsAsFactors=FALSE, colClasses="character")
    if (!all(c("Date", "Flow", "Status") %in% names(x)) || anyDuplicated(x$Date)) {
      stop("Invalid WSC daily file for ", station)
    }
    dates <- as.Date(x$Date, format="%Y-%m-%d")
    flow <- as.numeric(x$Flow)
    if (anyNA(dates) || any(x$Date != format(dates,"%Y-%m-%d")) ||
        any(!is.na(flow) & (!is.finite(flow) | flow < 0))) stop("Invalid WSC records for ", station)
    ok <- substr(x$Date,6,7) == "09" & is.finite(flow) & x$Status %in% "Approved"
    v <- data.frame(Date=dates[ok], Flow=flow[ok])
    years <- split(v, format(v$Date,"%Y"))
    minima <- vapply(years, function(g) {
      g <- g[order(g$Date), ]
      if (nrow(g)!=30L || !identical(as.integer(format(g$Date,"%d")), seq_len(30L))) return(NA_real_)
      vals <- vapply(seq_len(26L), function(i) mean(g$Flow[i:(i+4L)]), numeric(1))
      min(vals)
    }, numeric(1))
    out <- data.frame(Year=as.integer(names(minima)), value=as.numeric(minima))
    names(out)[2L] <- output
    out
  }
  g <- load_gauge("08NH004","Goat_m3s")
  a <- load_gauge("08NH084","Arrow_m3s")
  v <- merge(g,a,by="Year",all=TRUE)
  out <- merge(data.frame(Year=seq(min(v$Year), max(v$Year))),v,by="Year",all.x=TRUE)
  out$Arrow_status <- ifelse(is.finite(out$Arrow_m3s), "Approved", NA_character_)
  out
}


goat_split_annual <- function(data_dir) {
  archive <- utils::read.csv(file.path(data_dir, "matched_runs.csv"), stringsAsFactors = FALSE)
  key <- c("Model", "Scenario", "Series", "ClimateRealization", "FlowRealization", "FlowReach")
  if (!all(key %in% names(archive)) || nrow(archive) != 18L ||
      anyDuplicated(archive$Series) || any(archive$FlowReach != 5025197) ||
      anyNA(archive[,key]) || any(archive$ClimateRealization != archive$FlowRealization) ||
      length(unique(archive$Model)) != 9L ||
      any(!archive$Scenario %in% c("ssp245", "ssp585")) ||
      any(table(archive$Model, archive$Scenario) != 1L)) {
    stop("Expected the matched nine-model, two-scenario archive for Goat reach 5025197.")
  }
  annual_minima <- function(file) {
    x <- utils::read.csv(file.path(data_dir, "Flow", file), stringsAsFactors = FALSE,
                         colClasses = c("character", "character", "character", "character", "numeric"))
    stopifnot(identical(names(x), c("Model", "Scenario", "Series", "Date", "Flow")))
    sept <- x[substr(x$Date, 6, 7) == "09", ]
    parts <- lapply(split(sept, sept$Series), function(z) {
      z <- z[order(z$Date), ]
      yr <- unique(as.integer(substr(z$Date, 1, 4)))
      stopifnot(identical(z$Date, sprintf("%04d-09-%02d", rep(yr, each = 30L), 1:30)),
                all(diff(yr) == 1L), all(is.finite(z$Flow)), all(z$Flow >= 0),
                length(unique(z$Model)) == 1L, length(unique(z$Scenario)) == 1L)
      sep_flow <- matrix(z$Flow, nrow = 30L)
      mean5 <- Reduce('+', lapply(0:4, function(k) sep_flow[(1:26) + k, , drop = FALSE])) / 5
      data.frame(Year = yr, Model = z$Model[1], Scenario = z$Scenario[1], Series = z$Series[1],
                 Raw_m3s = apply(mean5, 2, min), stringsAsFactors = FALSE)
    })
    do.call(rbind, unname(parts))
  }
  simulated <- annual_minima("streamflow_scenarios.csv.gz")
  reference <- annual_minima("streamflow_reference.csv.gz")
  stopifnot(setequal(archive$Series, unique(simulated$Series)),
            all(simulated$Series == paste(simulated$Model, simulated$Scenario, sep = "_")),
            all(reference$Series == "PNWNAmet_historical"),
            nrow(reference) == 63L, identical(reference$Year, 1950:2012),
            nrow(simulated) == 18L * 151L, all(simulated$Year %in% 1950:2100))
  annual <- rbind(simulated, reference)
  annual
}

# The observed Goat gauge determines a fixed calibration level and evaluates skill.
# Each candidate uses complete historical seasons and its own chronological split.
goat_period_fit <- function(annual, g) {
  g <- g[order(g$Year), ,drop=FALSE]
  stopifnot(!anyDuplicated(g$Year), !anyDuplicated(annual[c("Series","Year")]))
  historical <- g$Year <= 1994L & is.finite(g$Goat_m3s)
  climate <- annual[annual$Scenario %in% c("ssp245","ssp585"), ]
  complete <- climate[is.finite(climate$Raw_m3s), ]
  common <- Reduce(intersect, split(complete$Year, complete$Series))
  split_years <- function(years) {
    years <- sort(unique(years))
    half <- length(years) %/% 2L
    stopifnot(half >= 3L)
    list(train=head(years,half), test=tail(years,length(years)-half))
  }
  routed <- split_years(g$Year[historical & g$Year %in% common])
  arrow <- split_years(g$Year[historical & is.finite(g$Arrow_m3s)])
  arrow_model <- stats::lm(Goat_m3s ~ Arrow_m3s, data=g[g$Year %in% arrow$train, ])
  g$ArrowGoat_m3s <- as.numeric(predict(arrow_model, newdata=g))
  baseline <- mean(g$Goat_m3s[match(routed$train,g$Year)])
  annual$GoatEstimate_m3s <- NA_real_
  coefficients <- lapply(unique(annual$Series), function(id) {
    member <- annual[annual$Series == id, ]
    raw <- member$Raw_m3s[match(routed$train, member$Year)]
    stopifnot(all(is.finite(raw)), mean(raw)>0)
    data.frame(Series=id, TrainingGoatMean_m3s=baseline, RawTrainingMean_m3s=mean(raw),
               Multiplier=baseline/mean(raw))
  })
  coefficients <- do.call(rbind, coefficients)
  multiplier <- coefficients$Multiplier[match(annual$Series,coefficients$Series)]
  annual$GoatEstimate_m3s <- annual$Raw_m3s * multiplier
  list(annual=annual, gauge=g, fit=arrow_model, train_years=arrow$train,
       vic_train=routed$train, arrow_test=arrow$test, vic_test=routed$test,
       stationary=baseline, design="pairwise", coefficients=coefficients)
}

# Each evaluation window begins after both training blocks. The Arrow interval
# describes a realized period mean under a stable linear transfer with independent,
# homoscedastic normal annual residuals, conditional on the measured Arrow flows.
goat_arrow_interval <- function(z, years) {
  stopifnot(!length(intersect(years,z$train_years)))
  row <- z$gauge[match(years,z$gauge$Year),]
  if (any(!is.finite(row$Arrow_m3s))) return(c(Estimate=NA_real_, Lo=NA_real_, Hi=NA_real_))
  v <- c(1,mean(row$Arrow_m3s))
  estimate <- sum(v*coef(z$fit))
  se <- sqrt(drop(v %*% vcov(z$fit) %*% v) + summary(z$fit)$sigma^2 / length(years))
  margin <- qt(.975,df.residual(z$fit))*se
  c(Estimate=unname(estimate),Lo=unname(estimate-margin),Hi=unname(estimate+margin))
}

# The same resampled calibration years are used for the Goat mean and every GCM.
# Evaluation data and model membership are fixed in this calibration-only bootstrap.
goat_delta_bootstrap <- function(z, B=10000L, seed=64019L) {
  train <- z$vic_train
  g <- z$gauge$Goat_m3s[match(train,z$gauge$Year)]
  raw <- subset(z$annual, Year %in% train & Scenario %in% c("ssp245","ssp585"))
  series <- sort(unique(raw$Series))
  m <- sapply(series, function(s) { d <- raw[raw$Series==s, ]; d$Raw_m3s[match(train,d$Year)] })
  stopifnot(all(is.finite(g)),all(is.finite(m)),all(m>0))
  had_seed <- exists(".Random.seed", envir=.GlobalEnv, inherits=FALSE)
  if (had_seed) old_seed <- get(".Random.seed", envir=.GlobalEnv)
  on.exit({
    if (had_seed) assign(".Random.seed", old_seed, envir=.GlobalEnv)
    else if (exists(".Random.seed", envir=.GlobalEnv, inherits=FALSE)) rm(".Random.seed", envir=.GlobalEnv)
  })
  set.seed(seed)
  weights <- t(rmultinom(B, length(g), rep(1/length(g),length(g))))/length(g)
  numer <- drop(weights %*% g)
  est <- sweep(1/(weights %*% m),1,numer,"*")
  colnames(est) <- series
  est
}


# PNWNAmet is the observation-based weather reference (1950–2012). Under the
# PCIC Vector Hydrologic Model Output user guide, the 18 GCM-driven routed
# series and the associated CanDCS-M6 climate use historical GCM forcing
# through 2014, with SSP forcing from 2015. Keep 2013–2014 explicit.
goat_l1_period_results <- function(z) {
  stopifnot(identical(z$design, "pairwise"))
  blocks <- list(Training = z$vic_train, Holdout = z$vic_test,
                 PNWoverlap = 1995:2012, Transition = 2013:2014, Scenario = 2015:2025,
                 Future1 = 2026:2050, Future2 = 2051:2075, Future3 = 2076:2100,
                 Joint = intersect(z$vic_test, z$arrow_test), Historical = 1995:2014,
                 Pooled = 1995:2025, Portal2013 = 2013:2025,
                 Early40 = 2021:2060, Mid40 = 2041:2080, Final40 = 2061:2100)
  year_table <- do.call(rbind, lapply(names(blocks), function(id) {
    years <- blocks[[id]]
    data.frame(Period = id, Year = years,
               PNWNAmetReferenceAvailable = years >= 1950L & years <= 2012L,
               PCICRoutedGCMExperiment = ifelse(years <= 2014L, "Historical", "SSP"),
               CanDCSClimateExperiment = ifelse(years <= 2014L, "Historical", "SSP"),
               stringsAsFactors = FALSE)
  }))
  cuts <- goat_delta_bootstrap(z, B = 10000L, seed = 64019L)
  cmip <- z$annual[z$annual$Scenario %in% c("ssp245","ssp585"), ]
  pnw <- z$annual[z$annual$Model == "PNWNAmet", ]
  get_complete_mean <- function(values, dates, years) {
    selected <- values[match(years, dates)]
    if (all(is.finite(selected))) mean(selected) else NA_real_
  }
  members <- list()
  totals <- list()
  for (id in names(blocks)) {
    yy <- blocks[[id]]
    stopifnot(!anyDuplicated(yy), all(diff(yy) > 0))
    dat <- cmip[cmip$Year %in% yy, ]
    stopifnot(nrow(dat) == 18L * length(yy), !anyDuplicated(dat[c("Series","Year")]))
    one <- stats::aggregate(cbind(GoatEstimate_m3s,Raw_m3s) ~ Series + Model + Scenario, dat, mean)
    names(one)[names(one) == "GoatEstimate_m3s"] <- "L1"
    one <- data.frame(Period = id, Start = min(yy), End = max(yy), N = length(yy), one)
    members[[id]] <- one
    g <- get_complete_mean(z$gauge$Goat_m3s, z$gauge$Year, yy)
    p <- get_complete_mean(pnw$GoatEstimate_m3s, pnw$Year, yy)
    # The Arrow reconstruction is scored only over wholly held-out periods.
    ar <- if (min(yy) > max(z$train_years)) goat_arrow_interval(z, yy) else rep(NA_real_, 3L)
    totals[[id]] <- do.call(rbind, lapply(c("ssp245","ssp585"), function(s) {
      b <- one[one$Scenario == s, ]
      stopifnot(nrow(b) == 9L, all(b$Series %in% colnames(cuts)))
      ci <- c(NA_real_, NA_real_)
      if (id != "Training") {
        stopifnot(min(yy) > max(z$vic_train))
        # Refit each positive flow multiplier on the resampled training
        # seasons. Evaluation-period flows and membership remain fixed.
        simulated <- drop(cuts[,b$Series,drop=FALSE] %*% b$Raw_m3s) / nrow(b)
        ci <- stats::quantile(simulated, c(.025,.975), names=FALSE)
      }
      data.frame(Period=id, Start=min(yy), End=max(yy), N=length(yy), Scenario=s,
                 Mean=mean(b$L1), Min=min(b$L1), Max=max(b$L1),
                 CalLo=ci[1L], CalHi=ci[2L], Goat=g,
                 Arrow=unname(ar[1L]), ArrowLo=unname(ar[2L]), ArrowHi=unname(ar[3L]),
                 Stationary=z$stationary, PNW=p, stringsAsFactors=FALSE)
    }))
  }
  out <- list(summary=do.call(rbind,totals), members=do.call(rbind,members), years=year_table)
  for (key in names(out)) rownames(out[[key]]) <- NULL
  stopifnot(all(abs(out$members$L1[out$members$Period=="Training"]-z$stationary) < 1e-8))
  out
}

# Climate comes directly from the same realization and scenario as each routed
# member. Calculate September, August–September and January–September totals on the
# climate product's own calendar. All selected flow years have all three seasons.
# Ensemble means give each model equal weight. Amounts are mean totals per
# season. Fractions divide pooled amounts within each run, then average runs.
goat_climate_period_results <- function(data_dir, years) {
  archive <- utils::read.csv(file.path(data_dir, "matched_runs.csv"), stringsAsFactors=FALSE)
  stopifnot(nrow(archive) == 18L, !anyDuplicated(archive$Series),
            all(archive$ClimateRealization == archive$FlowRealization),
            all(table(archive$Model, archive$Scenario) == 1L),
            !anyDuplicated(years[c("Period","Year")]))
  blocks <- split(years$Year,factor(years$Period, levels=unique(years$Period)))
  vars <- c("Precip_mm","Rain_mm","Snow_mm","Tmin_C","Tmax_C")
  results <- list()
  per_year <- list()
  for (i in seq_len(nrow(archive))) {
    source <- archive[i, ]
    d <- utils::read.csv(file.path(data_dir,source$ClimateFile), stringsAsFactors=FALSE)
    stopifnot(nrow(d)==source$ClimateDays, !anyDuplicated(d$Date),
              all(is.finite(as.matrix(d[vars]))))
    y <- as.integer(substr(d$Date,1L,4L))
    m <- as.integer(substr(d$Date,6L,7L))
    for (season in c("September","August-September","January-September")) {
      keep <- switch(season, September = m==9L, "August-September" = m %in% 8:9, "January-September" = m<=9L)
      annual <- rowsum(as.matrix(d[keep,vars]), y[keep], reorder=TRUE)
      days <- as.numeric(table(y[keep]))
      calendar <- source$ClimateCalendar
      yy <- as.integer(rownames(annual))
      leap <- yy%%4L==0L & (yy%%100L!=0L | yy%%400L==0L)
      target_days <- switch(season,
        September = 30L,
        "August-September" = if (calendar=="360_day") 60L else 61L,
        "January-September" = if (calendar=="360_day") 270L else
          if (calendar %in% c("noleap","365_day")) 273L else 273L+leap
      )
      stopifnot(length(yy)==151L,all(days==target_days),all(diff(yy)==1L))
      annual[,c("Tmin_C","Tmax_C")] <- annual[,c("Tmin_C","Tmax_C"),drop=FALSE] / days
      per_year[[length(per_year)+1L]] <- data.frame(Year=yy, Season=season, Model=source$Model,
                                                   Scenario=source$Scenario, annual, row.names=NULL)
      for (id in names(blocks)) {
        selection <- match(blocks[[id]],yy)
        stopifnot(!anyNA(selection))
        avg <- colMeans(annual[selection,,drop=FALSE])
        if (avg[["Precip_mm"]] <= 0) stop("No precipitation in climate period: ",id)
        frac <- avg[c("Rain_mm","Snow_mm")]/avg[["Precip_mm"]]
        out <- data.frame(Period=id, Start=min(blocks[[id]]), End=max(blocks[[id]]), N=length(selection),
                          Season=season, Scenario=source$Scenario, Model=source$Model,
                          Realization=source$ClimateRealization, Calendar=calendar,
                          Latitude=source$ClimateGridLatitude, Longitude=source$ClimateGridLongitude,
                          t(avg), Rain_fraction=unname(frac[1L]), Snow_fraction=unname(frac[2L]))
        results[[length(results)+1L]] <- out
      }
    }
  }
  member <- do.call(rbind,results)
  metrics <- c(vars,"Rain_fraction","Snow_fraction")
  summary <- stats::aggregate(member[metrics],member[c("Period","Start","End","N","Season","Scenario")],mean)
  summary <- summary[order(match(summary$Period,names(blocks)),summary$Season,summary$Scenario), ]
  rownames(summary) <- NULL
  list(summary=summary, members=member, annual=do.call(rbind,per_year))
}

# Eight disjoint reporting periods for the primary Goat River proportional-delta model.
# summary: one row per period and SSP; period_members: one row per GCM/SSP/period.
goat_open_pdf <- function(path, width, height) {
  if (capabilities("cairo")) {
    grDevices::cairo_pdf(path, width=width, height=height, family="sans", onefile=TRUE)
  } else if (capabilities("aqua")) {
    grDevices::quartz(type="pdf", file=path, width=width, height=height, family="Helvetica")
  } else {
    grDevices::pdf(path, width=width, height=height, family="Helvetica", onefile=TRUE)
  }
}

goat_plot_l1_periods <- function(summary, period_members, output=NULL) {
  required <- c("Period","Start","End","Scenario","Mean","Min","Max","CalLo","CalHi",
                "Goat","Arrow","ArrowLo","ArrowHi","PNW","Stationary")
  required_member <- c("Period","Scenario","Model","L1")
  if (!all(required %in% names(summary)) || !all(required_member %in% names(period_members)))
    stop("Missing period summary or member columns.")
  period_ids <- c("Training","Holdout","PNWoverlap","Transition","Scenario","Future1","Future2","Future3")
  scenarios <- c("ssp245", "ssp585")
  colors <- c(ssp245="#13768A",ssp585="#BA522C")
  labels <- c("SSP2-4.5", "SSP5-8.5")
  dat <- lapply(scenarios,function(ssp) {
    z <- summary[summary$Scenario==ssp, ,drop=FALSE]
    key <- z$Period
    if (anyDuplicated(key[key %in% period_ids])) stop("Duplicate reporting periods.")
    ix <- match(period_ids,key)
    if (anyNA(ix)) stop("Missing expected reporting period for ",ssp)
    z[ix, ,drop=FALSE]
  })
  refs <- dat[[1]]
  start <- refs$Start
  end <- refs$End
  for (j in c("Period","Goat","Arrow","ArrowLo","ArrowHi","PNW","Stationary"))
    if (!isTRUE(all.equal(refs[[j]],dat[[2]][[j]],check.attributes=FALSE)))
      stop("Scenario summaries disagree on period or benchmark fields.")
  stationary <- unique(refs$Stationary)
  stopifnot(length(stationary)==1L,is.finite(stationary))
  members <- lapply(seq_along(scenarios),function(j) {
    z <- dat[[j]]
    lapply(seq_along(start),function(i) {
      m <- period_members[as.character(period_members$Period)==as.character(z$Period[i]) &
                          period_members$Scenario==scenarios[j], ,drop=FALSE]
      if(nrow(m)!=9L || anyDuplicated(m$Model) || any(!is.finite(m$L1)) ||
         max(abs(c(mean(m$L1)-z$Mean[i],min(m$L1)-z$Min[i],max(m$L1)-z$Max[i])))>1e-6)
        stop("Member values disagree with period summary.")
      sort(m$L1)
    })
  })
  values <- unlist(lapply(dat,function(z) unlist(z[,c("Min","Max","CalLo","CalHi","Goat","Arrow","ArrowLo","ArrowHi","PNW","Stationary")])))
  values <- values[is.finite(values)]
  ticks <- pretty(range(values), n=5)
  if (min(values)>=0) ticks <- ticks[ticks>=0]
  limits <- range(ticks,values)
  if (max(limits)-min(limits)<1e-5) stop("Empty axis range.")

  if (!is.null(output)) {
    if(!dir.exists(dirname(output))) dir.create(dirname(output),recursive=TRUE)
    if(tolower(tools::file_ext(output))=="pdf") {
      goat_open_pdf(output,width=10.0,height=9.9)
    } else {
      grDevices::png(output,width=1800,height=1782,res=180,bg="white",
                     type=if(capabilities("cairo"))"cairo" else getOption("bitmapType"))
    }
    on.exit(grDevices::dev.off(),add=TRUE)
  }
  graphics::par(mar=rep(0,4),xaxs="i",yaxs="i",family="sans",lend="round",xpd=NA)
  graphics::plot.new()
  graphics::plot.window(c(0,1),c(0,1))
  ink <- "#17313D"
  muted <- "#4F646D"
  grid <- "#E1E8EA"
  label <- function(x,y,s,cex=.94,adj=0,color=ink,bold=FALSE) {
    graphics::text(x,y,s,adj=c(adj,.5),cex=cex,col=color,font=if(bold)2L else 1L)
  }
  cap <- function(lo,hi,y,color,width=1.8) {
    graphics::segments(lo,y,hi,y,col=color,lwd=width)
    graphics::segments(c(lo,hi),y-.0034,c(lo,hi),y+.0034,col=color,lwd=width*.77)
  }
  label(.039,.958,"Goat River September low flow by period",1.84,bold=TRUE)
  label(.041,.911,"L1 is the period mean of the annual September five-day minima (m³/s).",1.07,color=muted)
  graphics::segments(.042,.863,.084,.863,col=colors[1],lwd=1.2)
  graphics::points(c(.043,.055,.070,.083),rep(.863,4),pch=16,col=colors[1],cex=.52)
  graphics::points(.066,.863,pch=23,bg=colors[1],col="white",cex=1,lwd=.8)
  label(.093,.863,"Nine GCMs, full range and mean (diamond)",.89)
  cap(.541,.585,.863,colors[1],2.15)
  label(.595,.863,"95% calibration interval for the ensemble mean",.89)
  graphics::points(.052,.829,pch=22,cex=.85,bg=ink,col=ink)
  label(.068,.829,"Measured Goat",.89)
  cap(.335,.383,.829,muted,1)
  graphics::points(.359,.829,pch=21,cex=1.0,col=ink,bg="white",lwd=1.35)
  label(.395,.829,"Goat estimated from Arrow Creek, with 95% prediction interval",.89)

  graphics::points(.052,.796,pch=24,cex=.92,bg="#73714D",col="#73714D")
  label(.068,.796,"VIC driven by observation-based weather (PNWNAmet, through 2012)",.89)

  top <- .701
  ys <- top-seq.int(0,7)*.073
  left <- c(.232,.613); right <- c(.524,.905); value_x <- c(.565,.946)
  kind <- c(sprintf("Calibration · %d seasons",refs$N[1]),sprintf("Held out · %d seasons",refs$N[2]),"Weather reference ends","GCM historical · 2 years","SSP climate begins",
            "Projection","Projection","Projection")
  label(.042,.749,"Period",1.02,bold=TRUE)
  for(i in seq_along(start)) {
    label(.042,ys[i]+.005,sprintf("%s–%s",start[i],end[i]),1.15,bold=TRUE)
    label(.043,ys[i]-.019,kind[i],.87,color=muted)
    if (i %in% c(2L,3L,5L)) graphics::segments(.041,ys[i]-.042,.958,ys[i]-.042,col="#CFDADD",lwd=1)
  }
  for(j in seq_along(scenarios)) {
    z <- dat[[j]]; color <- colors[[j]]
    xp <- function(v) left[j]+(v-limits[1])/diff(limits)*(right[j]-left[j])
    label(left[j],.749,labels[j],1.15,color=color,bold=TRUE)
    label(value_x[j],.749,"L1",.88,adj=.5,bold=TRUE,color=muted)
    graphics::segments(xp(ticks),.159,xp(ticks),.729,col=grid,lwd=.85)
    graphics::segments(xp(stationary),.159,xp(stationary),.729,col="#91A1A6",lty=2,lwd=1.25)
    for(i in seq_along(start)) {
      y <- ys[i]
      mv <- members[[j]][[i]]
      # The calibration anchor coincides for all nine members in the training period.
      fixed <- max(mv)-min(mv)<1e-7
      graphics::segments(xp(z$Min[i]),y+.009,xp(z$Max[i]),y+.009,col=grDevices::adjustcolor(color,.68),lwd=1.3)
      if(!fixed) {
        # Deterministic vertical separation keeps nearby members individually visible.
        lanes <- c(0,.0035,-.0035,.007,-.007)
        assigned <- numeric(length(mv))
        for(k in seq_along(mv)) {
          neighbours <- which(seq_along(mv)<k & abs(xp(mv)-xp(mv[k]))<.009)
          choices <- lanes[!lanes %in% assigned[neighbours]]
          assigned[k] <- if(length(choices)) choices[1] else 0
        }
        graphics::points(xp(mv),y+.009+assigned,pch=21,cex=.61,bg=color,col="white",lwd=.5)
      }
      graphics::points(xp(z$Mean[i]),y+.009,pch=23,cex=1.21,bg=color,col="white",lwd=.8)
      if(is.finite(z$CalLo[i]) && is.finite(z$CalHi[i]) && z$CalHi[i]-z$CalLo[i]>1e-7)
        cap(xp(z$CalLo[i]),xp(z$CalHi[i]),y-.002,color,2.05)
      label(value_x[j],y+.005,sprintf("%.2f",z$Mean[i]),1.04,adj=.5,color=ink,bold=TRUE)
      if(is.finite(z$PNW[i]))
        graphics::points(xp(z$PNW[i]),y-.027,pch=24,cex=.87,bg="#73714D",col="#73714D")
      if(is.finite(z$Goat[i]))
        graphics::points(xp(z$Goat[i]),y-.014,pch=22,cex=.78,col=ink,bg=ink)
      if(is.finite(z$Arrow[i])) {
        ay <- y-.014
        if(is.finite(z$ArrowLo[i]) && is.finite(z$ArrowHi[i]))
          cap(xp(z$ArrowLo[i]),xp(z$ArrowHi[i]),ay,muted,1.1)
        graphics::points(xp(z$Arrow[i]),ay,pch=21,cex=.93,bg="white",col=ink,lwd=1.5)
      }
    }
    label(xp(ticks),.135,ticks,.88,adj=.5,color=muted)
  }
  label(.57,.096,"Goat September low-flow L1 (m³/s)",1.01,adj=.5)
  graphics::segments(.043,.055,.078,.055,col="#91A1A6",lty=2,lwd=1.3)
  label(.088,.055,sprintf("Stationary Goat training mean  %.2f m³/s",stationary),.86,color=muted)
  label(.043,.032,"The PNWNAmet weather reference ends in 2012. GCM historical forcing continues through 2014 for routed flow and climate.",.83,color=muted)
  label(.043,.014,"SSP forcing begins in 2015. The diamonds follow GCM-driven simulations throughout.",.83,color=muted)
  invisible(output)
}

# Flow figures and observations are drawn directly from the run's results.
goat_period_report <- function(path, z, flow, climate, observed) {
  goat_open_pdf(path,width=10,height=9.9)
  on.exit(grDevices::dev.off(),add=TRUE)
  goat_plot_l1_periods(flow$summary,flow$members,output=NULL)
  graphics::par(mar=rep(0,4),xaxs="i",yaxs="i",family="sans",xpd=NA)
  graphics::plot.new()
  graphics::plot.window(c(0,1),c(0,1))
  ink <- "#17313D"; muted <- "#4F646D"; rule <- "#C5D2D7"
  label <- function(x,y,text,size=1,align=0,bold=FALSE,col=ink) {
    graphics::text(x,y,text,adj=c(align,.5),cex=size,font=if(bold)2L else 1L,col=col)
  }
  line <- function(y) graphics::segments(.043,y,.957,y,col=rule,lwd=.9)
  at <- function(key,ssp="ssp245") flow$summary[flow$summary$Period==key & flow$summary$Scenario==ssp, ]
  fmt <- function(x,digits=2) ifelse(is.finite(x),formatC(x,format="f",digits=digits),"—")
  period_text <- function(row) sprintf("%d–%d",row$Start,row$End)
  compact_years <- function(text) {
    if(is.na(text) || !nzchar(trimws(text))) return("—")
    years <- as.integer(strsplit(text," ",fixed=TRUE)[[1L]])
    runs <- split(years,cumsum(c(TRUE,diff(years)!=1L)))
    paste(vapply(runs,function(x) {
      if(length(x)==1L) as.character(x[1L]) else sprintf("%d–%d",x[1L],tail(x,1L))
    },character(1)),collapse=", ")
  }

  label(.043,.954,"Goat flow and Creston precipitation",1.84,bold=TRUE)
  label(.043,.914,"Historical comparisons using complete seasons and fixed, early-period calibration",1.03,col=muted)
  label(.043,.854,"September low-flow L1",1.25,bold=TRUE)
  label(.043,.821,"Period means in m³/s. The two GCM columns average nine routed simulations each.",.98,col=muted)
  x <- c(.043,.32,.45,.60,.76,.92)
  heads <- c("Period","Goat gauge","Arrow to Goat","PNWNAmet VIC","SSP2-4.5","SSP5-8.5")
  for(k in seq_along(x)) label(x[k],.781,heads[k],.95,if(k==1L)0 else .5,bold=TRUE)
  line(.762)
  blocks <- c("Holdout","Joint","PNWoverlap","Transition","Scenario")
  for(i in seq_along(blocks)) {
    key <- blocks[i]; a <- at(key); b <- at(key,"ssp585"); y <- .740-(i-1L)*.033
    cells <- c(period_text(a),fmt(a$Goat),fmt(a$Arrow),fmt(a$PNW),fmt(a$Mean),fmt(b$Mean))
    for(k in seq_along(x)) label(x[k],y,cells[k],.99,if(k==1L)0 else .5)
  }
  line(.587)
  a <- at("PNWoverlap"); b <- at("Scenario"); c <- at("PNWoverlap","ssp585"); d <- at("Scenario","ssp585")
  label(.043,.562,sprintf("From %s to %s, the Arrow-based estimate changed by %+.2f m³/s.",period_text(a),period_text(b),b$Arrow-a$Arrow),.98)
  label(.043,.537,sprintf("The corresponding ensemble changes were %+.2f under SSP2-4.5 and %+.2f m³/s under SSP5-8.5.",b$Mean-a$Mean,d$Mean-c$Mean),.98)
  label(.043,.512,sprintf("Routed flow used %d training and %d test seasons. Arrow used %d training and %d test seasons.",length(z$vic_train),length(z$vic_test),length(z$train_years),length(z$arrow_test)),.98)

  label(.043,.465,"September precipitation at Creston",1.25,bold=TRUE)
  label(.043,.433,"Mean monthly total (mm). The Creston grid cell and station use the same complete station years.",.97,col=muted)
  cx <- c(.043,.197,.33,.438,.545,.621)
  ch <- c("Period","Seasons","Station","SSP2-4.5","SSP5-8.5","Complete station years")
  for(k in seq_along(cx)) label(cx[k],.394,ch[k],.9,if(k%in%c(1L,6L))0 else .5,bold=TRUE)
  line(.378)
  for(i in seq_along(c("PNWoverlap","Transition","Scenario"))) {
    key <- c("PNWoverlap","Transition","Scenario")[i]
    r <- observed[observed$Period==key & observed$Variable=="Precip_mm" & observed$Season=="September", ]
    stopifnot(nrow(r)==1L)
    values <- c(period_text(r),sprintf("%d/%d",r$CompleteStationSeasons,r$ExpectedSeasons),
                fmt(r$StationMean,1),fmt(r$MatchedYear_SSP245,1),fmt(r$MatchedYear_SSP585,1),
                compact_years(r$CompleteYears))
    y <- .356-(i-1L)*.032
    for(k in seq_along(cx)) label(cx[k],y,values[k],if(k==6L).88 else .97,if(k%in%c(1L,6L))0 else .5)
  }
  line(.273)
  snow <- climate$summary[climate$summary$Season=="January-September", ]
  fraction <- function(k,s) 100*snow$Snow_fraction[snow$Period==k & snow$Scenario==s]
  label(.043,.250,sprintf("At the Creston grid cell, January–September snow shares changed from %.1f%% and %.1f%% in %s",fraction("PNWoverlap","ssp245"),fraction("PNWoverlap","ssp585"),period_text(a)),.97)
  late <- at("Future3")
  label(.043,.226,sprintf("to %.1f%% and %.1f%% in %s (SSP2-4.5 and SSP5-8.5). The shares use modeled snowfall water equivalent.",fraction("Future3","ssp245"),fraction("Future3","ssp585"),period_text(late)),.97)
  label(.043,.202,"The station reports new-snow depth in cm. Routed discharge integrates the upstream watershed.",.97)

  label(.043,.157,"Forcing dates and uncertainty",1.15,bold=TRUE)
  label(.043,.129,"PNWNAmet supplies observation-based weather through 2012. GCM historical forcing extends through 2014. SSPs start in 2015.",.89)
  label(.043,.108,"The range on page 1 spans nine GCMs. The 95% calibration interval resamples training years with membership fixed.",.89)
  label(.043,.087,"The Arrow 95% interval includes fitted transfer uncertainty and assumes independent annual residuals and a stable relationship.",.89)
  line(.065)
  label(.043,.044,"Sources   Water Survey of Canada (Goat and Arrow Creek) · ECCC Historical Climate Data (Creston) · PCIC routed VIC-GL–Raven",.82,col=muted)
  label(.043,.026,"PCIC Vector Hydrologic Model Output User Guide, p. 2 · ECCC/PCIC CanDCS-M6 daily climate via PAVICS",.82,col=muted)
  invisible(path)
}

# Compare the primary Creston station and its nearest climate cell on identical years for
# each variable and season. Use a season only when every daily value is present.
# Canadian new-snow depth is in centimetres, so it has no direct model counterpart.
goat_creston_periods <- function(observed_dir, period_years, climate_annual) {
  path <- file.path(observed_dir, "Creston", "daily", "1142160.csv.gz")
  if (!file.exists(path)) stop("Missing official Creston daily observations: ", path)
  station <- utils::read.csv(path, stringsAsFactors=FALSE)
  variables <- c("Precip_mm", "Rain_mm", "NewSnow_cm", "Tmin_C", "Tmax_C")
  stopifnot(all(c("Date", "ClimateID", variables) %in% names(station)),
            all(as.character(station$ClimateID) == "1142160"),
            !anyNA(station$Date), !anyDuplicated(station$Date))
  eligible <- split(period_years$Year, factor(period_years$Period, levels=unique(period_years$Period)))
  # A period beginning in the future is not an observed period comparison.
  # Retain periods through the stated modern evaluation endpoint, even when
  # the station stops earlier; complete-season counts reveal that limitation.
  eligible <- eligible[vapply(eligible, max, 0L) <= max(period_years$Year[period_years$Period=="Scenario"])]
  eligible_years <- sort(unique(unlist(eligible)))
  start_months <- c(September=9L, "August-September"=8L, "January-September"=1L)
  per_year <- list()
  for (season in names(start_months)) {
    first <- start_months[[season]]
    for (yr in eligible_years) {
      dates <- seq(as.Date(sprintf("%04d-%02d-01",yr,first)), as.Date(sprintf("%04d-09-30",yr)), by="day")
      ix <- match(as.character(dates),station$Date)
      for (var in variables) {
        entries <- station[[var]][ix]
        n <- sum(is.finite(entries))
        value <- NA_real_
        if (n == length(dates)) {
          value <- if (var %in% c("Tmin_C","Tmax_C")) mean(entries) else sum(entries)
        }
        per_year[[length(per_year)+1L]] <- data.frame(
          ClimateID="1142160",Year=yr,Season=season,Variable=var,
          ExpectedDays=length(dates),ObservedDays=n,Value=value)
      }
    }
  }
  observations <- do.call(rbind, per_year)
  period <- list()
  for (id in names(eligible)) {
    for (season in names(start_months)) {
      for (var in variables) {
        observed <- observations[observations$Season == season & observations$Year %in% eligible[[id]] &
                                 observations$Variable == var & is.finite(observations$Value), ]
        observed_mean <- if (nrow(observed)>0L) mean(observed$Value) else NA_real_
        cmip <- c(ssp245=NA_real_, ssp585=NA_real_)
        if (var %in% names(climate_annual) && nrow(observed)>0L) {
          selection <- climate_annual[climate_annual$Year %in% observed$Year & climate_annual$Season == season, ]
          for (s in names(cmip)) {
            member <- selection[selection$Scenario == s, ]
            stopifnot(nrow(member)==9L*nrow(observed), all(is.finite(member[[var]])))
            cmip[[s]] <- mean(member[[var]])
          }
        }
        period[[length(period)+1L]] <- data.frame(ClimateID="1142160",
          Period=id,Start=min(eligible[[id]]),End=max(eligible[[id]]),ExpectedSeasons=length(eligible[[id]]),
          Season=season,Variable=var,CompleteStationSeasons=nrow(observed),
          CompleteYears=paste(observed$Year,collapse=" "),StationMean=observed_mean,
          MatchedYear_SSP245=unname(cmip[1]),MatchedYear_SSP585=unname(cmip[2]))
      }
    }
  }
  list(annual=observations, periods=do.call(rbind,period))
}


goat_period_run <- function(data_dir="Goat_CMIP6_Inputs", out_dir="Goat_Period_Results", observed_dir="Fresh_Observations") {
  if (!file.exists(file.path(data_dir, "matched_runs.csv"))) {
    stop("Model inputs are incomplete. Run this script in fresh mode to populate the model-data directory.")
  }
  if (!dir.exists(out_dir) && !dir.create(out_dir, recursive=TRUE)) stop("Cannot create output directory.")
  write_table <- function(x,name) utils::write.csv(x,file.path(out_dir,name),row.names=FALSE,na="")
  target <- goat_creston_target(observed_dir)
  climate_index <- utils::read.csv(file.path(data_dir,"Climate","Climate_manifest.csv"), stringsAsFactors=FALSE)
  goat_check_climate_target(climate_index, target)
  pairs <- utils::read.csv(file.path(data_dir,"matched_runs.csv"), stringsAsFactors=FALSE)
  i <- match(pairs$Series, climate_index$Series)
  if (!all(c("ClimateTargetID","ClimateGridLatitude","ClimateGridLongitude") %in% names(pairs)) ||
      nrow(pairs) != nrow(climate_index) || anyNA(i) || anyDuplicated(i) ||
      !all(as.character(pairs$ClimateTargetID) == target$ClimateID) ||
      !all(pairs$ClimateGridLatitude == climate_index$GridLatitude[i]) ||
      !all(pairs$ClimateGridLongitude == climate_index$GridLongitude[i]) ||
      !identical(pairs$ClimateFile,climate_index$DailyFile[i])) {
    stop("The climate and flow index disagrees with the verified Creston station cell. Rerun fresh.")
  }
  gauges <- goat_observed_gauges(observed_dir)
  z <- goat_period_fit(goat_split_annual(data_dir), gauges)
  flow <- goat_l1_period_results(z)
  climate <- goat_climate_period_results(data_dir,flow$years)
  measured_climate <- goat_creston_periods(observed_dir,flow$years,climate$annual)
  write_table(measured_climate$annual, "Creston_annual_seasonal_values.csv")
  write_table(measured_climate$periods, "Creston_and_CMIP6_same_years.csv")
  paired <- merge(flow$members, climate$members, by=c("Period","Start","End","N","Scenario","Model"))
  stopifnot(nrow(paired)==nrow(climate$members), !anyDuplicated(paired[c("Period","Scenario","Model","Season")]))
  paired <- paired[order(match(paired$Period, unique(flow$years$Period)), paired$Scenario,paired$Model,paired$Season), ]
  write_table(flow$summary, "L1_period_summary.csv")
  write_table(flow$members, "L1_by_model_period.csv")
  write_table(flow$years, "Period_years.csv")
  write_table(climate$summary, "Climate_period_summary.csv")
  write_table(paired, "Matched_L1_and_climate_by_model_period_season.csv")
  write_table(z$annual, "Annual_routed_September_minima.csv")
  write_table(z$gauge, "Annual_gauge_benchmarks.csv")
  write_table(z$coefficients, "Routed_delta_coefficients.csv")
  write_table(data.frame(Term=names(coef(z$fit)),Estimate=unname(coef(z$fit))),"Arrow_transfer_coefficients.csv")
  split_rows <- function(series,train,test) {
    data.frame(Source=series, Year=c(train,test), Block=rep(c("Train","Test"), c(length(train),length(test))))
  }
  write_table(rbind(split_rows("Routed flow",z$vic_train,z$vic_test),
                    split_rows("Arrow Creek",z$train_years,z$arrow_test)), "Blocked_split_years.csv")
  for (ext in c("png","pdf"))
    goat_plot_l1_periods(flow$summary,flow$members,file.path(out_dir,paste0("Goat_L1_by_Period.",ext)))
  goat_period_report(file.path(out_dir,"Goat_Observation_and_Projection_Report.pdf"), z,flow,climate,measured_climate$periods)
  invisible(list(flow=flow,climate=climate,paired=paired))
}

# Existing input validation is intentionally inexpensive: reuse previously published
# official source files, with the original manifests and detailed format checks
# retained in the provider helpers. Only --refresh downloads all files again.
goat_downloader_cache_ok <- function(root) {
  ids <- c("1142160","114B1F0","1142161","1142164","1148790")
  creston <- file.path(root,"Fresh_Observations","Creston")
  required <- file.path(creston,c("source_manifest.csv","station_inventory.csv",
                         file.path("daily",paste0(ids,".csv.gz"))))
  if (!all(file.exists(required)) || any(file.size(required)<=0L)) return(FALSE)
  manifest <- tryCatch(utils::read.csv(file.path(creston,"source_manifest.csv"),
                        stringsAsFactors=FALSE),error=function(e)NULL)
  if (is.null(manifest) || !all(c("File","MD5","ClimateID","Source") %in% names(manifest)) ||
      !all(ids %in% manifest$ClimateID) ||
      anyDuplicated(manifest$File) ||
      !all(file.exists(file.path(creston,manifest$File))) ||
      any(file.size(file.path(creston,manifest$File))<=0L)) return(FALSE)
  TRUE
}

goat_downloader_wsc_ok <- function(root) {
  obs <- file.path(root,"Fresh_Observations")
  ids <- c("08NH004","08NH084","08NH115")
  needed <- file.path(obs,paste0("daily_",ids,".csv"))
  if (!all(file.exists(needed)) || any(file.size(needed)<=0L)) return(FALSE)
  valid <- vapply(seq_along(ids),function(i) {
    tryCatch({
      x <- utils::read.csv(needed[i],nrows=4L,stringsAsFactors=FALSE)
      all(c("Date","Flow","Status","Source") %in% names(x)) && nrow(x)>0L
    },error=function(e)FALSE)
  },logical(1))
  all(valid)
}

# Extra figure dependencies are pre-fetched here, not during manuscript execution.
# Source Manuscript.R as a library only to reuse its exact input/figure geometry.
# Disable its interactive autorun to avoid accidentally executing the analysis.
goat_downloader_prepare_figure_inputs <- function(root, manuscript_file) {
  if (!file.exists(manuscript_file)) stop("Keep Manuscript.R beside Downloader.R: ",manuscript_file)
  old_option <- options(goat.manuscript.autorun=FALSE, goat.downloader_mode=TRUE)
  on.exit(options(old_option),add=TRUE)
  helpers <- new.env(parent=globalenv())
  sys.source(manuscript_file,envir=helpers,keep.source=FALSE)
  # Recover/verify the three primary WSC stations and Creston observations,
  # reusing normalized files before trying any provider download.
  helpers$focus_ensure_observations(root)
  temp <- tempfile("Goat_downloader_map_preflight_")
  dir.create(temp,recursive=TRUE)
  on.exit(unlink(temp,recursive=TRUE),add=TRUE)
  ellip <- file.path(temp,"Ellipsoids")
  dir.create(ellip)
  message("Caching PNWNAmet precipitation and climate-cell coordinates.")
  helpers$focus_weather_precip(root,ellip)
  message("Caching the watershed hydrofabric and imagery for the manuscript map.")
  helpers$focus_map(root,data_dir=temp,
     out_pdf=file.path(temp,"Downloader_map_preflight.pdf"),
     table_dir=file.path(temp,"Map"))
  invisible(TRUE)
}

goat_downloader_script_folder <- function() {
  arg <- grep("^--file=",commandArgs(FALSE),value=TRUE)
  if (length(arg)) {
    p <- sub("^--file=","",arg[1L]); if(file.exists(p)) return(dirname(normalizePath(p)))
  }
  getwd()
}

run_goat_downloader <- function(input_dir=NULL, refresh=FALSE) {
  base <- goat_downloader_script_folder()
  root <- if (is.null(input_dir)) file.path(base,"study_inputs") else path.expand(input_dir)
  if (!dir.exists(root) && !dir.create(root,recursive=TRUE)) stop("Cannot create ",root)
  root <- normalizePath(root,mustWork=TRUE)
  required_packages <- c("jsonlite","xml2","curl","ncdf4","sf","png")
  missing <- required_packages[!vapply(required_packages,requireNamespace,logical(1),quietly=TRUE)]
  if(length(missing)) stop("Missing R packages: ",paste(missing,collapse=", "))
  obs <- file.path(root,"Fresh_Observations")
  dir.create(obs,recursive=TRUE,showWarnings=FALSE)
  if (!refresh && goat_downloader_cache_ok(root)) {
    message("Reusing cached Creston station records.")
  } else {
    message("Preparing ECCC station records (cached files will be reused).")
    goat_fetch_creston(obs,refresh=refresh)
  }
  if (!refresh && goat_downloader_wsc_ok(root)) {
    message("Reusing cached Goat, Arrow and Sullivan Creek gauge records.")
  } else {
    message("Preparing WSC daily discharge records (cached files will be reused).")
    goat_fetch_wsc(obs,refresh=refresh)
  }
  target <- goat_creston_target(obs)
  message("Checking 9 GCMs x 2 scenarios and PNWNAmet routed flows.")
  download_goat_cmip6(file.path(root,"Goat_CMIP6_Inputs"),refresh=refresh,target=target)
  goat_downloader_prepare_figure_inputs(root,file.path(base,"Manuscript.R"))
  message("Downloader completed. Cached input directory: ",root)
  message("Run next: Rscript Manuscript.R")
  invisible(root)
}

if (sys.nframe()==0L) {
  args <- commandArgs(trailingOnly=TRUE)
  if (any(args %in% c("--help","-h"))) {
    cat("Rscript Downloader.R [--refresh] [--input=study_inputs]\n",
        "Downloads and caches the source inputs used by Manuscript.R.\n",
        "Default stable cache: ./study_inputs, beside Downloader.R.\n",
        "Existing files are reused. --refresh forces an explicit re-download.\n",
        "Run Rscript Manuscript.R after this script completes.\n",sep="")
  } else {
    is_refresh <- args=="--refresh"
    is_input <- startsWith(args,"--input=")
    if(any(!is_refresh & !is_input) || sum(is_input)>1L || any(args=="--input="))
      stop("Usage: Rscript Downloader.R [--refresh] [--input=directory]")
    run_goat_downloader(if(any(is_input))sub("^--input=","",args[is_input][1]) else NULL,
                        refresh=any(is_refresh))
  }
}
