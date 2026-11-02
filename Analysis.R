#!/usr/bin/env Rscript

options(stringsAsFactors = FALSE, scipen = 5)
for (p in c("lmomco", "ncdf4", "sf", "terra", "whitebox", "jsonlite", "png")) {
  if (!requireNamespace(p, quietly = TRUE))
    stop("Missing package '", p, "'. Install with install.packages('", p, "')")
}

parse_inputs <- function(args) {
  opt <- list(root = ".", dem = NULL, pour_point = NULL,
    imagery = NULL, imagery_credit = "User-supplied georeferenced imagery",
    whitebox_exe = Sys.getenv("R_WHITEBOX_EXE_PATH", ""),
    outlet_lon = -116 - 27/60 - 20/3600, outlet_lat = 49 + 5/60 + 21/3600,
    dem_resolution = 30, dem_buffer_km = 8, stream_area_km2 = 2,
    dem_west_km = 55, dem_east_km = 55, dem_north_km = 90, dem_south_km = 30,
    snap_distance = 250, imagery_on = TRUE, self_test = FALSE)
  value_flags <- c("--root", "--dem", "--pour-point", "--imagery",
    "--imagery-credit", "--whitebox-exe", "--outlet-lon", "--outlet-lat",
    "--dem-resolution", "--dem-buffer-km", "--stream-area-km2",
    "--dem-west-km", "--dem-east-km", "--dem-north-km", "--dem-south-km",
    "--snap-distance")
  numeric_flags <- c("outlet_lon", "outlet_lat", "dem_resolution",
    "dem_buffer_km", "stream_area_km2", "snap_distance",
    "dem_west_km", "dem_east_km", "dem_north_km", "dem_south_km")
  i <- 1L
  while (i <= length(args)) {
    a <- args[i]
    if (a %in% c("--vic-csv-dir", "--reuse-vic-csv")) {
      stop("Old VIC discharge CSVs cannot be reused with the Whitebox watershed. ",
           "Remove ", a, "; the script recomputes all models from NetCDFs.", call. = FALSE)
    } else if (a %in% value_flags) {
      if (i == length(args)) stop("Missing value for ", a)
      key <- gsub("-", "_", sub("^--", "", a))
      opt[[key]] <- args[i + 1L]
      if (key %in% numeric_flags)
        opt[[key]] <- suppressWarnings(as.numeric(opt[[key]]))
      i <- i + 2L
    } else if (a == "--rebuild-vic") {
      i <- i + 1L
    } else if (a == "--no-imagery") {
      stop("Figure 1a requires colour imagery; provide --imagery or enable the download.",
           call. = FALSE)
    } else if (a == "--self-test") {
      opt$self_test <- TRUE; i <- i + 1L
    } else if (a == "--help") {
      cat(paste(
        "Run: Rscript Analysis.R [--root paper_1] [options]",
        "Output: R_Analysis/figures.pdf and separate CSVs in R_Analysis/generated_data/",
        "VIC discharge: all 12 RUNOFF + BASEFLOW NetCDFs, clipped to the Whitebox watershed.",
        "Existing discharge CSVs and watershed.json are not used.",
        "  --dem FILE            Georeferenced elevation raster; default Copernicus GLO-30",
        "  --pour-point FILE     A single point in KML/GeoJSON/GPKG/SHP",
        "  --outlet-lon NUM      WGS84 outlet longitude",
        "  --outlet-lat NUM      WGS84 outlet latitude",
        "  --dem-resolution M    Projected DEM cell size (30 m)",
        "  --dem-west-km KM      Initial DEM distance west of outlet (55 km)",
        "  --dem-east-km KM      Initial DEM distance east of outlet (55 km)",
        "  --dem-north-km KM     Initial DEM distance north of outlet (90 km)",
        "  --dem-south-km KM     Initial DEM distance south of outlet (30 km)",
        "  --dem-buffer-km KM    Additional DEM extent padding on all sides (8 km)",
        "  --stream-area-km2 KM2 Extracted stream initiation area (2 km2)",
        "  --snap-distance M     Maximum pour-point snap distance (250 m)",
        "  --imagery FILE        Local georeferenced RGB raster, otherwise Esri World Imagery",
        "  --imagery-credit TXT  Local imagery source name (not drawn on the figure)",
        "  --whitebox-exe FILE   WhiteboxTools executable",
        "  --self-test           Run offline synthetic regression checks",
        "The basin must remain inside the DEM; increase the DEM distances if needed.",
        "The change in watershed boundary changes all VIC low-flow estimates and projections.",
        sep = "\n"), "\n")
      quit(save = "no")
    } else stop("Unknown option: ", a, ". Use --help.")
  }
  for (key in numeric_flags)
    if (length(opt[[key]]) != 1L || !is.finite(opt[[key]]))
      stop("Invalid ", key)
  if (abs(opt$outlet_lon) > 180 || abs(opt$outlet_lat) >= 90)
    stop("Outlet longitude/latitude outside valid WGS84 range")
  for (key in c("dem_resolution", "dem_buffer_km", "stream_area_km2",
                "snap_distance", "dem_west_km", "dem_east_km",
                "dem_north_km", "dem_south_km"))
    if (opt[[key]] <= 0) stop(key, " must be positive")
  opt$root <- normalizePath(path.expand(opt$root), mustWork = TRUE)
  for (key in c("dem", "pour_point", "imagery", "whitebox_exe")) {
    p <- opt[[key]]
    if (is.null(p) || !nzchar(p)) next
    p <- path.expand(p)
    if (!grepl("^(/|[A-Za-z]:)", p)) p <- file.path(opt$root, p)
    opt[[key]] <- normalizePath(p, mustWork = TRUE)
  }
  if (is.null(opt$dem)) {
    local_dem <- file.path(opt$root, c("dem.tif", "DEM.tif", "Input/dem.tif", "Input/DEM.tif"))
    local_dem <- local_dem[file.exists(local_dem)]
    if (length(local_dem)) opt$dem <- normalizePath(local_dem[1L])
  }
  env_num <- function(k, fallback) {
    z <- suppressWarnings(as.numeric(Sys.getenv(k, as.character(fallback))))
    if (length(z) != 1L || !is.finite(z)) stop("Invalid setting: ", k)
    z
  }
  c(opt, list(out_dir = file.path(opt$root, "R_Analysis"),
    report_file = file.path(opt$root, "R_Analysis", "figures.pdf"),
    data_dir = file.path(opt$root, "R_Analysis", "generated_data"),
    vic_dir = file.path(opt$root, "hydro_model_data"),
    precip_dir = Sys.getenv("PR_DIR", file.path(opt$root, "precip")),
    climate_path = file.path(opt$root, "filtered_CRESTON_climate_data.csv"),
    flow_path = file.path(opt$root, "daily_20231214T2129.csv"),
    curves_path = file.path(opt$root, "lmom_ratio_constants.csv"),
    flow_month = 9L, flow_days = 5L, flow_mode = "min", threshold = env_num("THRESH", 2.7),
    predictor_months = c(8L, 9L), future_end = as.integer(env_num("FUTURE_END", 2099)),
    target_lat = env_num("TARGET_LAT", 49.1), target_lon = env_num("TARGET_LON", -116.5),
    vic_chunk = as.integer(env_num("VIC_CHUNK_DAYS", 90)),
    window_grid = seq(15L, 55L, by = 5L), split_grid = seq(0.1, 0.5, by = 0.1),
    dists = c("GEV", "GLO", "GNO", "PE3", "GPA")))
}

info <- function(...) cat(format(Sys.time(), "[%H:%M:%S] "), ..., "\n", sep = "")
warn <- function(...) warning(paste0(..., collapse = ""), call. = FALSE, immediate. = TRUE)
assert_file <- function(path) if (!file.exists(path)) stop("Required file missing: ", path)
cf_time <- function(values, units, calendar = "standard") {
  calendar <- tolower(if (is.null(calendar) || is.na(calendar) || !nzchar(calendar)) "standard" else calendar)
  units <- trimws(units)
  # CF dates can legitimately have unpadded months/days, e.g.
  #   "days since 1945-1-1 00:00:00" (used by the VIC NetCDFs).
  # Normalize the origin before passing it to POSIXct or the CF calendar math.
  m <- regexec("(?i)^(seconds?|minutes?|hours?|days?)\\s+since\\s+([0-9]{4})-([0-9]{1,2})-([0-9]{1,2})(?:[ T]([0-9]{2}:[0-9]{2}:[0-9]{2}))?", units, perl = TRUE)
  g <- regmatches(units, m)[[1L]]
  if (length(g) < 5L) stop("Unsupported CF time units: ", units)
  scale <- switch(tolower(sub("s$", "", g[2L])),
                  second = 1, minute = 60, hour = 3600, day = 86400,
                  stop("Unsupported CF time unit: ", units))
  yr0 <- as.integer(g[3L]); mo0 <- as.integer(g[4L]); dy0 <- as.integer(g[5L])
  if (is.na(mo0) || mo0 < 1L || mo0 > 12L || is.na(dy0) || dy0 < 1L || dy0 > 31L)
    stop("Invalid CF time origin: ", units)
  org <- sprintf("%04d-%02d-%02d", yr0, mo0, dy0)
  clock <- if (length(g) >= 6L && nzchar(g[6L])) g[6L] else "00:00:00"
  if (calendar %in% c("standard", "gregorian", "proleptic_gregorian", "julian", "none", "")) {
    timestamp <- as.POSIXct(paste(org, clock), tz = "UTC", format = "%Y-%m-%d %H:%M:%S") + values * scale
    return(data.frame(Date = format(timestamp, "%Y-%m-%d", tz = "UTC"),
                      Year = as.integer(format(timestamp, "%Y", tz = "UTC")),
                      Month = as.integer(format(timestamp, "%m", tz = "UTC")),
                      Day = as.integer(format(timestamp, "%d", tz = "UTC"))))
  }
  mlen <- switch(calendar,
                 "365_day" = c(31L, 28L, 31L, 30L, 31L, 30L, 31L, 31L, 30L, 31L, 30L, 31L),
                 "noleap" = c(31L, 28L, 31L, 30L, 31L, 30L, 31L, 31L, 30L, 31L, 30L, 31L),
                 "360_day" = rep(30L, 12L),
                 "all_leap" = c(31L, 29L, 31L, 30L, 31L, 30L, 31L, 31L, 30L, 31L, 30L, 31L),
                 "366_day" = c(31L, 29L, 31L, 30L, 31L, 30L, 31L, 31L, 30L, 31L, 30L, 31L),
                 stop("Unsupported CF calendar: ", calendar))
  origin_year <- as.integer(substr(org, 1, 4))
  origin_month <- as.integer(substr(org, 6, 7))
  origin_day <- as.integer(substr(org, 9, 10))
  origin_doy <- sum(mlen[seq_len(origin_month - 1L)]) + origin_day - 1L
  annual_days <- sum(mlen)
  offset <- as.integer(floor(values * scale / 86400 + 1e-8))
  abs_day <- as.double(origin_year) * annual_days + origin_doy + offset
  year <- as.integer(floor(abs_day / annual_days))
  doy <- as.integer(abs_day %% annual_days)
  cum_days <- c(0L, cumsum(mlen))
  month <- findInterval(doy, cum_days, rightmost.closed = FALSE)
  day <- doy - cum_days[month] + 1L
  data.frame(Date = sprintf("%04d-%02d-%02d", year, month, day),
             Year = year, Month = month, Day = day)
}

nc_att <- function(nc, var, att, fallback = NULL) {
  a <- ncdf4::ncatt_get(nc, var, att)
  if (isTRUE(a$hasatt)) a$value else fallback
}

nc_time_info <- function(nc, tdim = "time") {
  if (tdim %in% names(nc$var)) values <- ncdf4::ncvar_get(nc, tdim)
  else if (tdim %in% names(nc$dim)) values <- nc$dim[[tdim]]$vals
  else stop("NetCDF time dimension not found: ", tdim)
  units <- nc_att(nc, tdim, "units", NULL)
  if (is.null(units) && tdim %in% names(nc$dim)) units <- nc$dim[[tdim]]$units
  if (is.null(units)) stop("CF units attribute missing from ", tdim)
  calendar <- nc_att(nc, tdim, "calendar", "standard")
  cf_time(values, units, calendar)
}

nc_dim_names <- function(var) vapply(var$dim, function(x) x$name, character(1L))
match_dim <- function(x, candidates) {
  i <- which(tolower(x) %in% tolower(candidates))
  if (!length(i)) stop("Could not find NetCDF dimension ", paste(candidates, collapse = "/"),
                       " among: ", paste(x, collapse = ", "))
  i[1L]
}

# ---- Observed series and annual September extremes ----
read_daily_discharge <- function(path) {
  assert_file(path)
  # First try tidy daily CSVs, then a HYDAT/WSC wide table YEAR,DD,Jan,...,Sep,...
  raw <- tryCatch(utils::read.csv(path, check.names = FALSE), error = function(e) NULL)
  if (!is.null(raw)) {
    nms <- names(raw)
    dcol <- grep("date|time", nms, ignore.case = TRUE)[1L]
    qcol <- grep("flow|discharge|^q$", nms, ignore.case = TRUE)[1L]
    if (!is.na(dcol) && !is.na(qcol)) {
      date <- substr(as.character(raw[[dcol]]), 1L, 10L)
      valid <- grepl("^[0-9]{4}-[0-9]{2}-[0-9]{2}$", date)
      return(data.frame(Date = date[valid],
                        Flow = suppressWarnings(as.numeric(raw[[qcol]][valid])),
                        stringsAsFactors = FALSE))
    }
  }
  h <- readLines(path, n = 20L, warn = FALSE)
  header <- which(grepl("(^|,)YEAR(,|$)", toupper(gsub('"', '', h))) &
                  grepl("(^|,)DD(,|$)", toupper(gsub('"', '', h))))[1L]
  if (is.na(header)) stop("Could not identify date/flow columns or HYDAT YEAR/DD header: ", path)
  wide <- utils::read.csv(path, skip = header - 1L, check.names = FALSE)
  nms <- trimws(names(wide))
  names(wide) <- make.unique(nms)
  yr <- as.integer(wide[[which(toupper(nms) == "YEAR")[1L]]])
  dd <- as.integer(wide[[which(toupper(nms) == "DD")[1L]]])
  out <- vector("list", 12L)
  months <- c("Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec")
  for (m in seq_along(months)) {
    col <- which(tolower(nms) == tolower(months[m]))[1L]
    if (is.na(col)) next
    v <- suppressWarnings(as.numeric(wide[[col]]))
    good <- !is.na(yr) & !is.na(dd) & !is.na(v) & dd >= 1L & dd <= 31L
    out[[m]] <- data.frame(Date = sprintf("%04d-%02d-%02d", yr[good], m, dd[good]), Flow = v[good])
  }
  x <- do.call(rbind, Filter(Negate(is.null), out))
  if (!nrow(x)) stop("No WSC discharge values parsed from: ", path)
  x[order(x$Date), , drop = FALSE]
}

annual_extreme <- function(daily, month = 9L, n = 5L, mode = "min", min_days = 25L) {
  mon <- suppressWarnings(as.integer(substr(daily$Date, 6L, 7L)))
  yr <- suppressWarnings(as.integer(substr(daily$Date, 1L, 4L)))
  x <- daily[mon == month & is.finite(daily$Flow) & is.finite(yr), , drop = FALSE]
  if (!nrow(x)) return(setNames(numeric(), character()))
  yr <- as.integer(substr(x$Date, 1L, 4L))
  v <- lapply(split(seq_len(nrow(x)), yr), function(ii) {
    z <- x[ii, , drop = FALSE]
    z <- z[order(z$Date), , drop = FALSE]
    z <- z[!duplicated(z$Date), , drop = FALSE]
    if (nrow(z) < max(min_days, n)) return(NA_real_)
    # Require actual consecutive days within a rolling n-day sequence.
    days <- as.integer(substr(z$Date, 9L, 10L))
    starts <- if (n == 1L) seq_len(nrow(z)) else seq_len(nrow(z) - n + 1L)
    vals <- vapply(starts, function(i) {
      jj <- i:(i + n - 1L)
      if (n > 1L && any(diff(days[jj]) != 1L)) return(NA_real_)
      mean(z$Flow[jj])
    }, numeric(1L))
    if (!any(is.finite(vals))) return(NA_real_)
    if (mode == "min") min(vals, na.rm = TRUE) else max(vals, na.rm = TRUE)
  })
  v <- unlist(v)
  v[is.finite(v)]
}

load_observed_climate <- function(path, months) {
  assert_file(path)
  raw <- utils::read.csv(path, check.names = FALSE)
  nms <- names(raw)
  dcol <- grep("date|time", nms, ignore.case = TRUE)[1L]
  pcol <- grep("precip.*mm", nms, ignore.case = TRUE)[1L]
  tcol <- grep("mean.*temp", nms, ignore.case = TRUE)[1L]
  if (is.na(tcol)) tcol <- grep("temp", nms, ignore.case = TRUE)[1L]
  if (anyNA(c(dcol, pcol))) stop("Creston climate CSV missing Date/Time or precipitation (mm) column")
  day <- substr(as.character(raw[[dcol]]), 1L, 10L)
  year <- suppressWarnings(as.integer(substr(day, 1L, 4L)))
  month <- suppressWarnings(as.integer(substr(day, 6L, 7L)))
  good <- !is.na(year) & month %in% months
  p <- suppressWarnings(as.numeric(raw[[pcol]]))
  t <- if (is.na(tcol)) rep(NA_real_, length(day)) else suppressWarnings(as.numeric(raw[[tcol]]))
  idx <- split(which(good), year[good])
  pp <- vapply(idx, function(ii) sum(p[ii], na.rm = TRUE), numeric(1L))
  tt <- vapply(idx, function(ii) if (all(is.na(t[ii]))) NA_real_ else mean(t[ii], na.rm = TRUE), numeric(1L))
  list(P = pp, T = tt, daily = data.frame(Date = day, Year = year, Month = month, P = p, T = t))
}

MODEL_RUNS <- list(
  "ACCESS1-0"  = c(RCP45 = "r1i1p1", RCP85 = "r1i1p1"),
  "CanESM2"    = c(RCP45 = "r1i1p1", RCP85 = "r1i1p1"),
  "CCSM4"      = c(RCP45 = "r2i1p1", RCP85 = "r2i1p1"),
  "CNRM-CM5"   = c(RCP45 = "r1i1p1", RCP85 = "r1i1p1"),
  "HadGEM2-ES" = c(RCP45 = "r1i1p1", RCP85 = "r1i1p1"),
  "MPI-ESM-LR" = c(RCP45 = "r3i1p1", RCP85 = "r3i1p1")
)

find_vic_file <- function(folder, model, rcp, runid, variable) {
  if (!dir.exists(folder)) return(NA_character_)
  fs <- list.files(folder, full.names = TRUE)
  fs <- fs[grepl("\\.(nc|nc4)$", fs, ignore.case = TRUE)]
  fs <- fs[grepl(tolower(variable), tolower(basename(fs)), fixed = TRUE)]
  if (!length(fs)) return(NA_character_)
  preferred <- file.path(folder, paste0("allwsbc.", model, "_", tolower(rcp),
                                       "_", runid, ".1945to2099.", variable, ".nc"))
  if (file.exists(preferred)) return(preferred)
  match_model_rcp <- fs[grepl(tolower(model), tolower(basename(fs)), fixed = TRUE) &
                         grepl(tolower(rcp), tolower(basename(fs)), fixed = TRUE)]
  if (length(match_model_rcp)) fs <- match_model_rcp
  match_run <- fs[grepl(tolower(runid), tolower(basename(fs)), fixed = TRUE)]
  if (length(match_run)) fs <- match_run
  if (length(fs) > 1L) warn("Ambiguous ", variable, " NetCDF under ", folder,
                            "; using first sorted file: ", basename(sort(fs)[1L]))
  sort(fs)[1L]
}



vic_cube_meta <- function(nc, varname) {
  v <- nc$var[[varname]]
  if (is.null(v)) stop("Missing NetCDF variable: ", varname)
  dims <- nc_dim_names(v)
  if (length(dims) != 3L) stop("Expected a 3D VIC variable ", varname,
                              "; actual dims: ", paste(dims, collapse = ", "))
  ipos <- match_dim(dims, c("latitude", "lat", "y"))
  jpos <- match_dim(dims, c("longitude", "lon", "x"))
  tpos <- match_dim(dims, c("time"))
  lat <- v$dim[[ipos]]$vals
  lon <- v$dim[[jpos]]$vals
  if (length(lat) < 2L || length(lon) < 2L) stop("VIC grid needs >=2 lat/lon coordinates")
  if (!is.numeric(lat) || !is.numeric(lon)) stop("VIC grid coordinate arrays must be numeric")
  list(v = v, dims = dims, ipos = ipos, jpos = jpos, tpos = tpos,
       lat = lat, lon = lon, dates = nc_time_info(nc, dims[tpos]))
}

# Work only on a small geographic rectangle containing the watershed; compute
# exact fractional overlap for each candidate VIC grid cell in EPSG:6933.
build_vic_weights <- function(meta, watershed) {
  ws_ll <- sf::st_transform(watershed, 4326)
  ws <- sf::st_transform(ws_ll, 6933)
  box_ws <- sf::st_bbox(ws_ll)
  lat <- meta$lat
  lon_orig <- meta$lon
  lon <- ifelse(lon_orig > 180, lon_orig - 360, lon_orig)
  dlat <- abs(stats::median(diff(lat)))
  dlon <- abs(stats::median(diff(lon)))
  ii <- which(lat >= as.double(box_ws["ymin"]) - dlat * 1.5 &
              lat <= as.double(box_ws["ymax"]) + dlat * 1.5)
  jj <- which(lon >= as.double(box_ws["xmin"]) - dlon * 1.5 &
              lon <= as.double(box_ws["xmax"]) + dlon * 1.5)
  if (!length(ii) || !length(jj)) stop("Watershed does not overlap VIC grid coordinates")
  # Read rectangular hyperslabs only, not the full BC climate cube.
  ii <- seq(min(ii), max(ii))
  jj <- seq(min(jj), max(jj))
  x <- expand.grid(i = seq_along(ii), j = seq_along(jj))
  cells <- lapply(seq_len(nrow(x)), function(k) {
    cy <- lat[ii[x$i[k]]]
    cx <- lon[jj[x$j[k]]]
    xy <- matrix(c(cx - dlon / 2, cy - dlat / 2,
                   cx + dlon / 2, cy - dlat / 2,
                   cx + dlon / 2, cy + dlat / 2,
                   cx - dlon / 2, cy + dlat / 2,
                   cx - dlon / 2, cy - dlat / 2), byrow = TRUE, ncol = 2L)
    sf::st_polygon(list(xy))
  })
  cell_geom <- sf::st_transform(do.call(sf::st_sfc, c(cells, list(crs = 4326))), 6933)
  area_m2 <- as.numeric(sf::st_area(cell_geom))
  frac <- numeric(length(cells))
  hit <- lengths(sf::st_intersects(cell_geom, ws)) > 0L
  if (any(hit)) {
    # st_intersection is in equal-area projected units (not degrees).
    frac[hit] <- vapply(which(hit), function(k) {
      geom <- suppressWarnings(sf::st_intersection(cell_geom[k], ws))
      if (!length(geom) || all(sf::st_is_empty(geom))) return(0)
      pmin(1, pmax(0, sum(as.numeric(sf::st_area(geom))) / area_m2[k]))
    }, numeric(1L))
  }
  if (!any(frac > 0)) stop("Watershed polygon intersects no VIC cells")
  covered_area <- sum(frac * area_m2)
  watershed_area <- as.numeric(sf::st_area(ws))
  if (!is.finite(watershed_area) || watershed_area <= 0 ||
      abs(covered_area - watershed_area) / watershed_area > 0.005)
    stop("The VIC NetCDF grid does not fully cover the Whitebox watershed. ",
         "Whitebox area = ", round(watershed_area / 1e6, 2), " km2; ",
         "VIC-weighted area = ", round(covered_area / 1e6, 2),
         " km2. Check VIC grid extent and delineation before interpreting discharge.")
  list(ii = ii, jj = jj, lat = lat[ii], lon = lon[jj],
       area_m2 = matrix(area_m2, nrow = length(ii), ncol = length(jj)),
       frac = matrix(frac, nrow = length(ii), ncol = length(jj)),
       factor_m3s = frac * area_m2 / (1000 * 86400),
       cell_area_total = covered_area)
}

read_vic_slab <- function(nc, varname, meta, weights, start_t, n_t) {
  start <- rep(1L, 3L)
  count <- rep(1L, 3L)
  start[meta$ipos] <- weights$ii[1L]
  count[meta$ipos] <- length(weights$ii)
  start[meta$jpos] <- weights$jj[1L]
  count[meta$jpos] <- length(weights$jj)
  start[meta$tpos] <- start_t
  count[meta$tpos] <- n_t
  a <- ncdf4::ncvar_get(nc, varname, start = start, count = count,
                        collapse_degen = FALSE)
  aperm(a, c(meta$ipos, meta$jpos, meta$tpos))  # lat x lon x time
}

vic_aggregate_pair <- function(run_path, base_path, watershed, chunk_days = 90L) {
  nr <- ncdf4::nc_open(run_path)
  on.exit(ncdf4::nc_close(nr), add = TRUE)
  nb <- ncdf4::nc_open(base_path)
  on.exit(ncdf4::nc_close(nb), add = TRUE)
  mr <- vic_cube_meta(nr, "RUNOFF")
  mb <- vic_cube_meta(nb, "BASEFLOW")
  if (!isTRUE(all.equal(mr$lat, mb$lat)) || !isTRUE(all.equal(mr$lon, mb$lon)) ||
      !identical(mr$dates$Date, mb$dates$Date)) {
    stop("RUNOFF and BASEFLOW NetCDF files have incompatible grid or time coordinates")
  }
  mask <- build_vic_weights(mr, watershed)
  ntime <- nrow(mr$dates)
  flow <- numeric(ntime)
  runoff <- numeric(ntime)
  baseflow <- numeric(ntime)
  ncell <- length(mask$factor_m3s)
  counts <- numeric(ncell)
  sum_run <- numeric(ncell)
  sum_base <- numeric(ncell)
  active <- mask$factor_m3s > 0
  for (s in seq(1L, ntime, by = chunk_days)) {
    nt <- min(chunk_days, ntime - s + 1L)
    ra <- read_vic_slab(nr, "RUNOFF", mr, mask, s, nt)
    ba <- read_vic_slab(nb, "BASEFLOW", mb, mask, s, nt)
    # VIC variables are in mm/day.
    rmat <- matrix(ra, nrow = ncell, ncol = nt)
    bmat <- matrix(ba, nrow = ncell, ncol = nt)
    coverage <- colSums((is.finite(rmat) & is.finite(bmat)) * as.numeric(active))
    if (any(coverage != sum(active)))
      stop("Incomplete VIC RUNOFF/BASEFLOW over the Whitebox watershed in ",
           basename(run_path), " at ",
           paste(head(mr$dates$Date[s:(s + nt - 1L)][coverage != sum(active)], 5L),
                 collapse = ", "))
    rr <- rmat
    bb <- bmat
    rr[!is.finite(rr)] <- 0
    bb[!is.finite(bb)] <- 0
    w <- mask$factor_m3s
    runoff[s:(s + nt - 1L)] <- as.numeric(crossprod(w, rr))
    baseflow[s:(s + nt - 1L)] <- as.numeric(crossprod(w, bb))
    # Zero-out dates with no available active cells, rather than fabricating zeros.
    runoff[s:(s + nt - 1L)][coverage == 0] <- NA_real_
    baseflow[s:(s + nt - 1L)][coverage == 0] <- NA_real_
    counts <- counts + rowSums(is.finite(rmat))
    sum_run <- sum_run + rowSums(rr)
    sum_base <- sum_base + rowSums(bb)
  }
  flow <- runoff + baseflow
  out <- data.frame(Date = mr$dates$Date, `Total Flow` = flow,
                    RUNOFF = runoff, BASEFLOW = baseflow, check.names = FALSE)
  out <- out[!duplicated(out$Date) & out$Date >= "1946-01-01", , drop = FALSE]
  diag <- list(weights = mask, watershed = watershed,
               mean_runoff = matrix(sum_run / pmax(counts, 1), nrow = length(mask$ii)),
               mean_baseflow = matrix(sum_base / pmax(counts, 1), nrow = length(mask$ii)))
  list(flow = out, diagnostics = diag)
}

check_vic_components <- function(d, label) {
  if (!all(c("Date", "Flow", "RUNOFF", "BASEFLOW") %in% names(d)))
    stop("Missing VIC runoff/baseflow: ", label)
  if (anyDuplicated(d$Date)) stop("Duplicate VIC dates: ", label)
  summed <- d$RUNOFF + d$BASEFLOW
  if (!identical(is.finite(d$Flow), is.finite(summed)))
    stop(label, ": discharge/component missingness differs")
  good <- is.finite(d$Flow)
  if (!any(good) || any(abs(d$Flow[good] - summed[good]) >
                         1e-6 * pmax(1, abs(d$Flow[good]))))
    stop(label, ": total flow disagrees with RUNOFF + BASEFLOW")
  invisible(TRUE)
}

check_vic_sources <- function(cfg) {
  paths <- list()
  for (model in names(MODEL_RUNS)) for (rcp in names(MODEL_RUNS[[model]])) {
    label <- paste0(model, "_", rcp)
    folder <- file.path(cfg$vic_dir, model, rcp)
    runid <- MODEL_RUNS[[model]][[rcp]]
    r <- find_vic_file(folder, model, rcp, runid, "RUNOFF")
    b <- find_vic_file(folder, model, rcp, runid, "BASEFLOW")
    if (anyNA(c(r, b))) stop("Missing VIC RUNOFF or BASEFLOW NetCDF for ", label,
                             " in ", folder)
    paths[[label]] <- c(RUNOFF = r, BASEFLOW = b)
  }
  if (length(paths) != 12L) stop("Exactly 12 VIC model/RCP inputs are required")
  paths
}

compile_vic <- function(cfg, watershed, sources) {
  info("Recalculating all 12 VIC discharge series over the Whitebox delineated watershed")
  labels <- names(sources)
  out <- list(); maps <- list()
  for (label in labels) {
    paths <- sources[[label]]
    info("Processing VIC ", label, " from RUNOFF and BASEFLOW NetCDFs")
    z <- vic_aggregate_pair(paths[["RUNOFF"]], paths[["BASEFLOW"]],
                            watershed, cfg$vic_chunk)
    d <- data.frame(Date = z$flow$Date, Flow = z$flow[["Total Flow"]],
                    RUNOFF = z$flow$RUNOFF, BASEFLOW = z$flow$BASEFLOW)
    check_vic_components(d, label)
    out[[label]] <- d
    maps[[label]] <- z$diagnostics
    info("  Weighted VIC watershed area: ",
      round(z$diagnostics$weights$cell_area_total / 1e6, 2), " km2")
  }
  if (length(out) != 12L || length(maps) != 12L)
    stop("Not all 12 VIC discharge series could be reconstructed")
  list(data = out, maps = maps)
}

prepare_figure1_vic <- function(vic) {
  key <- if ("ACCESS1-0_RCP45" %in% names(vic$data))
    "ACCESS1-0_RCP45" else names(vic$data)[1L]
  d <- vic$data[[key]]
  check_vic_components(d, key)
  mask <- vic$maps[[key]]$weights
  if (is.null(mask)) stop("VIC mask was not calculated from the Whitebox watershed")
  vic$figure1_member <- key
  vic$figure1_daily <- d
  vic$figure1_mask <- mask
  vic
}

hydrograph_decimal_year <- function(dates) {
  y <- suppressWarnings(as.integer(substr(dates, 1, 4)))
  m <- suppressWarnings(as.integer(substr(dates, 6, 7)))
  d <- suppressWarnings(as.integer(substr(dates, 9, 10)))
  if (anyNA(c(y, m, d)) || any(m < 1L | m > 12L | d < 1L | d > 31L))
    stop("Invalid date in Figure 1 hydrograph")
  if (any(m == 2L & d == 30L)) {
    if (any(d > 30L)) stop("Mixed 360-day and Gregorian dates in Figure 1")
    x <- y + ((m - 1L) * 30L + d - 1L) / 360
  } else {
    # Actual Gregorian dates also correctly position noleap-calendar dates;
    # the absent leap day is simply not plotted.
    day <- as.Date(dates)
    if (anyNA(day)) stop("Invalid Gregorian/noleap date in Figure 1")
    jan1 <- as.Date(sprintf("%04d-01-01", y))
    next_jan1 <- as.Date(sprintf("%04d-01-01", y + 1L))
    x <- y + as.numeric(day - jan1) / as.numeric(next_jan1 - jan1)
  }
  if (any(!is.finite(x))) stop("Could not convert hydrograph dates")
  x
}


validate_gcm_precip_coverage <- function(time, values, calendar, cfg, file) {
  first_year <- 1950L
  last_year <- cfg$future_end
  if (!is.finite(last_year) || last_year < first_year || last_year != as.integer(last_year))
    stop("FUTURE_END must be an integer >= ", first_year)
  if (length(values) != nrow(time))
    stop("GCM time/precipitation length mismatch: ", basename(file))
  months <- sort(unique(as.integer(cfg$predictor_months)))
  if (!length(months) || anyNA(months) || any(months < 1L | months > 12L))
    stop("Invalid GCM predictor months")
  cal <- tolower(as.character(calendar)[1L])
  expected_days <- if (cal == "360_day") rep(30L, 12L) else
    c(31L, 28L, 31L, 30L, 31L, 30L, 31L, 31L, 30L, 31L, 30L, 31L)
  # August and September have the same number of days in leap/noleap years.
  idx <- which(time$Year >= first_year & time$Year <= last_year &
               time$Month %in% months)
  groups <- split(idx, paste(time$Year[idx], time$Month[idx], sep = "-"))
  for (yr in seq.int(first_year, last_year)) for (mo in months) {
    i <- groups[[paste(yr, mo, sep = "-")]]
    expected <- expected_days[mo]
    actual_days <- sort(as.integer(time$Day[i]))
    if (length(i) != expected ||
        !identical(actual_days, as.integer(seq_len(expected))) ||
        any(!is.finite(values[i]))) {
      missing_days <- setdiff(seq_len(expected), actual_days)
      bad_n <- sum(!is.finite(values[i]))
      stop("Incomplete GCM precipitation: ", basename(file), " / ", yr,
           "-", sprintf("%02d", mo), " (", length(i), "/", expected,
           " daily records; missing day(s): ",
           if (length(missing_days)) paste(missing_days, collapse = ",") else "none",
           "; nonfinite values: ", bad_n, ").")
    }
  }
  invisible(TRUE)
}

read_gcm_precip <- function(file, cfg) {
  nc <- ncdf4::nc_open(file)
  on.exit(ncdf4::nc_close(nc), add = TRUE)
  v <- nc$var[["pr"]]
  if (is.null(v)) stop("Missing 'pr' variable in ", file)
  dims <- nc_dim_names(v)
  ilat <- match_dim(dims, c("lat", "latitude"))
  ilon <- match_dim(dims, c("lon", "longitude"))
  it <- match_dim(dims, c("time"))
  if (length(dims) != 3L) stop("Expected 3D precipitation, found: ", paste(dims, collapse = ", "))
  lat <- v$dim[[ilat]]$vals
  lon <- v$dim[[ilon]]$vals
  a <- which.min(abs(lat - cfg$target_lat))
  b <- which.min(abs((lon %% 360) - (cfg$target_lon %% 360)))
  start <- rep(1L, 3L)
  count <- rep(1L, 3L)
  start[ilat] <- a
  start[ilon] <- b
  count[it] <- v$dim[[it]]$len
  vals <- as.numeric(ncdf4::ncvar_get(nc, "pr", start = start, count = count))
  time <- nc_time_info(nc, dims[it])
  units <- tolower(gsub("\\s+", "", nc_att(nc, "pr", "units", "")))
  if (grepl("kg.*m-?2.*s-?1", units)) vals <- vals * 86400  # mm/day
  calendar <- nc_att(nc, dims[it], "calendar", "standard")
  validate_gcm_precip_coverage(time, vals, calendar, cfg, file)
  keep <- time$Month %in% cfg$predictor_months &
    time$Year >= 1950L & time$Year <= cfg$future_end
  sm <- tapply(vals[keep], time$Year[keep], sum)
  if (is.null(sm)) stop("No annual GCM precipitation after coverage check: ", file)
  sm
}

read_gcm_collection <- function(cfg) {
  fs <- if (dir.exists(cfg$precip_dir))
    list.files(cfg$precip_dir, pattern = "^pr_day_.*_rcp.*\\.nc$", full.names = TRUE, ignore.case = TRUE) else character()
  if (!length(fs)) stop("No pr_day_*_rcp*.nc files in ", cfg$precip_dir)
  info("Reading ", length(fs), " GCM precipitation NetCDF files in ", cfg$precip_dir)
  out <- list()
  for (f in sort(fs)) {
    key <- sub("^pr_day_", "", sub("\\.nc$", "", basename(f), ignore.case = TRUE), ignore.case = TRUE)
    if (key %in% names(out)) stop("Duplicate GCM precipitation file label: ", key)
    out[[key]] <- read_gcm_precip(f, cfg)
    info("GCM precipitation: ", key, " (", length(out[[key]]),
         " complete years: 1950-", cfg$future_end, ")")
  }

  expected <- tolower(unlist(lapply(names(MODEL_RUNS), function(model)
    paste0(model, "_", names(MODEL_RUNS[[model]]))), use.names = FALSE))
  loaded <- tolower(sub("(_rcp(45|85)).*$", "\\1", names(out), ignore.case = TRUE))
  if (anyDuplicated(loaded) || !setequal(loaded, expected))
    stop("GCM member coverage mismatch. Missing: ",
         paste(setdiff(expected, loaded), collapse = ", "),
         "; unexpected/duplicate: ",
         paste(c(setdiff(loaded, expected), loaded[duplicated(loaded)]), collapse = ", "))
  info("GCM coverage PASS: all 12 model/RCP inputs have complete August-September ",
       "daily data in each year 1950-", cfg$future_end,
       "; years after ", cfg$future_end, " are excluded consistently.")
  out
}

# ---- lmomco sample L-moments, rolling-window tau calibration ----
safe_lmom <- function(x) {
  x <- as.numeric(x)
  x <- x[is.finite(x)]
  blank <- stats::setNames(rep(NA_real_, 7L),
                           c("L1", "L2", "L3", "L4", "tau2", "tau3", "tau4"))
  if (length(x) < 4L || diff(range(x)) <= 0) return(blank)
  mom <- suppressWarnings(tryCatch(lmomco::lmoms(x, nmom = 4L, no.stop = TRUE),
                                    error = function(e) NULL))
  if (is.null(mom) || length(mom$lambdas) < 4L) return(blank)
  ans <- c(mom$lambdas[1:4], mom$ratios[2:4])
  stats::setNames(as.numeric(ans), names(blank))
}

rolling_lmom <- function(s, window) {
  s <- s[order(as.integer(names(s)))]
  years <- as.integer(names(s))
  if (length(s) < window) return(data.frame())
  out <- lapply(seq.int(window, length(s)), function(i) {
    m <- safe_lmom(s[(i - window + 1L):i])
    data.frame(Year = years[i], as.list(m), check.names = FALSE)
  })
  do.call(rbind, out)
}

calibration_tau_table <- function(P, Q, window) {
  common <- intersect(names(P), names(Q))
  years <- sort(as.integer(common))
  if (length(years) < window) return(data.frame())
  pp <- as.numeric(P[as.character(years)])
  qq <- as.numeric(Q[as.character(years)])
  out <- lapply(seq.int(window, length(years)), function(i) {
    idx <- (i - window + 1L):i
    a <- safe_lmom(pp[idx])
    b <- safe_lmom(qq[idx])
    data.frame(Year = years[i], tau2_P = a["tau2"], tau3_P = a["tau3"],
               tau4_P = a["tau4"], tau2_Q = b["tau2"],
               tau3_Q = b["tau3"], tau4_Q = b["tau4"], row.names = NULL)
  })
  ans <- do.call(rbind, out)
  ans[stats::complete.cases(ans), , drop = FALSE]
}

rho_from_cal <- function(cal) {
  out <- vapply(2:4, function(k) {
    denom <- cal[[paste0("tau", k, "_P")]]
    numer <- cal[[paste0("tau", k, "_Q")]]
    ratio <- numer / ifelse(denom == 0, NA_real_, denom)
    ratio <- ratio[is.finite(ratio)]
    if (!length(ratio)) return(NA_real_)
    mean(ratio)
  }, numeric(1L))
  stats::setNames(out, c("2", "3", "4"))
}

predict_tau <- function(tab, rho) {
  for (k in 2:4) tab[[paste0("tau", k, "_pred")]] <-
    tab[[paste0("tau", k, "_P")]] * rho[as.character(k)]
  tab
}

optimize_tau <- function(P, Q, cfg) {
  grids <- list()
  best <- NULL
  for (w in cfg$window_grid) {
    tab <- calibration_tau_table(P, Q, w)
    if (nrow(tab) < 3L) next
    for (sp in cfg$split_grid) {
      k <- floor(nrow(tab) * sp)
      if (k < 1L || k >= nrow(tab)) next
      cal <- tab[seq_len(k), , drop = FALSE]
      tst <- tab[seq.int(k + 1L, nrow(tab)), , drop = FALSE]
      rho <- rho_from_cal(cal)
      if (!all(is.finite(rho))) next
      cal <- predict_tau(cal, rho)
      tst <- predict_tau(tst, rho)
      errs <- vapply(2:4, function(j) {
        obs <- tst[[paste0("tau", j, "_Q")]]
        pred <- tst[[paste0("tau", j, "_pred")]]
        e <- abs(obs - pred) / ifelse(obs == 0, NA_real_, abs(obs))
        e <- e[is.finite(e)]
        if (!length(e)) return(NA_real_)
        100 * mean(e)
      }, numeric(1L))
      if (!all(is.finite(errs))) next
      grids[[length(grids) + 1L]] <- data.frame(Window = w, Split = sp,
          Tau = 2:4, MAPE = errs, AvgMAPE = mean(errs))
      if (is.null(best) || mean(errs) < best$AvgMAPE) {
        best <- list(win = w, split = sp, rho = rho, AvgMAPE = mean(errs),
                     cal = cal, test = tst)
      }
    }
  }
  if (is.null(best)) stop("No rolling window/calibration fraction produced a finite test MAPE")
  list(best = best, grid = do.call(rbind, grids))
}

collect_vic_annual_lowflows <- function(vic, month = 9L, days = 5L,
                                       mode = "min") {
  if (!length(vic)) stop("No VIC daily discharge series for L1 scaling")
  out <- list()
  for (label in names(vic)) {
    # Match the flow definition used for the observed annual extremes.
    q <- annual_extreme(vic[[label]], month = month, n = days, mode = mode)
    if (!length(q)) {
      warn("No VIC annual extremes for ", label, "; member will be omitted")
      next
    }
    # Precipitation filenames append a run ID; model+RCP is the unique join key.
    key <- tolower(label)
    if (key %in% names(out)) stop("Duplicate VIC model/RCP identifier: ", key)
    out[[key]] <- q
  }
  if (!length(out)) stop("No usable VIC annual low-flow extrema")
  out
}

find_vic_annual_lowflow <- function(label, vic_lowflows) {
  # e.g. ACCESS1-0_rcp45_r1i1p1 -> access1-0_rcp45.
  key <- tolower(sub("(_rcp(45|85)).*$", "\\1", label, ignore.case = TRUE))
  if (!key %in% names(vic_lowflows)) {
    warn("No matching VIC model/RCP annual extremes for ", label,
         " (expected key ", key, ")")
    return(NULL)
  }
  vic_lowflows[[key]]
}

last_observed_window_years <- function(Q, window) {
  year <- suppressWarnings(as.integer(names(Q)))
  if (length(year) != length(Q) || anyNA(year) || any(!is.finite(Q)))
    stop("Observed annual flow series must have finite values and integer year names")
  if (anyDuplicated(year)) stop("Duplicate observed annual discharge years")
  if (length(Q) < window) stop("Only ", length(Q), " observed annual extrema; ",
                               window, " required for L1 reference window")
  tail(sort(year), window)
}

future_tau_from_gcm <- function(P, precip, window, rho, cfg) {
  obs_last <- max(as.integer(names(P)))
  out <- list()
  for (label in names(precip)) {
    g <- precip[[label]]
    g <- g[as.integer(names(g)) > obs_last]
    if (!length(g)) next
    merged <- c(P, g)
    merged <- merged[!duplicated(names(merged))]
    maxyr <- min(max(as.integer(names(merged))), cfg$future_end)
    rows <- list()
    for (y in seq.int(obs_last - window + 1L, maxyr)) {
      yr <- as.character(seq.int(y - window + 1L, y))
      p <- as.numeric(merged[yr])
      if (any(!is.finite(p))) next
      lm <- safe_lmom(p)
      if (!all(is.finite(lm[c("tau2", "tau3", "tau4")]))) next
      rows[[length(rows) + 1L]] <- data.frame(Year = y,
           tau2 = lm["tau2"] * rho["2"],
           tau3 = lm["tau3"] * rho["3"],
           tau4 = lm["tau4"] * rho["4"], row.names = NULL)
    }
    if (length(rows)) out[[label]] <- do.call(rbind, rows)
  }

  out
}

validate_projected_gcm_years <- function(projected, Q, cfg) {
  first <- max(as.integer(names(Q))) + 1L
  expected_years <- seq.int(first, cfg$future_end)
  expected_keys <- tolower(unlist(lapply(names(MODEL_RUNS), function(model)
    paste0(model, "_", names(MODEL_RUNS[[model]]))), use.names = FALSE))
  found_keys <- tolower(sub("(_rcp(45|85)).*$", "\\1", names(projected), ignore.case = TRUE))
  if (anyDuplicated(found_keys) || !setequal(found_keys, expected_keys))
    stop("GCM projected series missing/duplicated; expected all 12 model/RCP series")
  for (key in names(projected)) {
    tab <- projected[[key]]
    actual <- as.integer(tab$Year[tab$Year >= first & tab$Year <= cfg$future_end])
    missing <- setdiff(expected_years, actual)
    if (anyDuplicated(actual) || length(missing))
      stop("Incomplete projected L-moment ratio endpoints for ", key,
           "; missing year(s): ", paste(missing, collapse = ","))
  }
  info("Projected ratio coverage PASS: all 12 GCM series have annual endpoints ",
       first, "-", cfg$future_end, " (", length(expected_years), " years each)")
  invisible(TRUE)
}

future_L_from_tau <- function(future_tau, Q, window, vic_lowflows, cfg,
                              quiet = FALSE) {
  if (length(window) != 1L || !is.finite(window) || window < 4L ||
      window != as.integer(window))
    stop("L1 rolling-window length must be an integer >= 4")
  window <- as.integer(window)
  obs_lmom <- rolling_lmom(Q, window)
  if (!nrow(obs_lmom)) stop("Not enough observed discharge years for window ", window)
  obs_years <- last_observed_window_years(Q, window)
  y0 <- max(obs_years)
  L1_full_obs <- as.numeric(obs_lmom$L1[match(y0, obs_lmom$Year)])
  if (length(L1_full_obs) != 1L || !is.finite(L1_full_obs) || L1_full_obs <= 0)
    stop("Invalid observed final-window L1 in ", y0)
  if (!isTRUE(all.equal(L1_full_obs,
        mean(as.numeric(Q[as.character(obs_years)])), tolerance = 1e-8)))
    stop("Observed final-window L1 and observed series disagree")
  if (!quiet) info("Full-window L1 delta: ", window,
                   " years per future VIC window; ", window,
                   " observed records in L1 anchor = ", signif(L1_full_obs, 7),
                   " m3/s; historical reference length is independent")

  out <- list(); refs <- list()
  for (label in names(future_tau)) {
    tab <- future_tau[[label]]
    tab <- tab[tab$Year > y0 & tab$Year <= cfg$future_end, , drop = FALSE]
    if (!nrow(tab)) next
    model_q <- find_vic_annual_lowflow(label, vic_lowflows)
    if (is.null(model_q)) next
    model_years <- as.integer(names(model_q))
    if (anyNA(model_years) || anyDuplicated(model_years))
      stop("Invalid/duplicate VIC annual low-flow years for ", label)
    available <- model_years[is.finite(as.numeric(model_q))]
    past <- available[available <= y0]
    if (!length(past)) stop("No pre-transition VIC annual low flows for ", label)

    # Reference only: keep the available historical interval unchanged.
    # n_ref is used to describe this denominator, NEVER to size future windows.
    first <- max(min(obs_years), min(past), y0 - window + 1L)
    ref_years <- seq.int(first, y0)
    n_ref <- length(ref_years)
    if (n_ref < 4L) stop(label, ": only ", n_ref,
                         " consecutive historical VIC years available")
    if (n_ref < ceiling(0.8 * window))
      warn(label, ": historical VIC reference has ", n_ref,
           " years; future windows still have ", window, " years")
    ref_q <- as.numeric(model_q[as.character(ref_years)])
    if (any(!is.finite(ref_q)))
      stop(label, ": missing/nonfinite VIC annual low flow in required contiguous baseline: ",
           paste(ref_years[!is.finite(ref_q)], collapse = ", "))
    vic_reference <- mean(ref_q)
    if (!is.finite(vic_reference) || vic_reference <= 0)
      stop(label, ": invalid mean VIC reference low flow")

    matched_obs <- intersect(obs_years, ref_years)
    obs_matched_mean <- mean(as.numeric(Q[as.character(matched_obs)]))
    if (!is.finite(obs_matched_mean)) stop(label, ": invalid observed overlap mean")

    # A full numerator needs `window` actual consecutive calendar years.
    # For 1946-onward VIC data and w=50, the first complete endpoint is 1995.
    # Longer sensitivity windows start later; never silently shorten them.
    series_start <- min(model_years)
    first_full_year <- series_start + window - 1L
    early_years <- tab$Year[tab$Year < first_full_year]
    if (length(early_years) && !quiet)
      info("  ", label, ": omitting ", length(early_years),
           " early endpoint(s) without ", window, " VIC years; first full endpoint = ",
           first_full_year)
    tab <- tab[tab$Year >= first_full_year, , drop = FALSE]
    if (!nrow(tab)) {
      warn(label, ": no projected endpoints have a complete ", window, "-year VIC window")
      next
    }
    sample_vic <- function(year, allow_leading_unavailable = FALSE) {
      year <- as.integer(year)
      start_year <- year - window + 1L
      if (start_year < series_start) {
        if (allow_leading_unavailable) return(NA_real_)
        stop(label, ": ", year, " does not have a full ", window, "-year VIC window")
      }
      ys <- seq.int(start_year, year)
      q <- as.numeric(model_q[as.character(ys)])
      if (length(q) != window || any(!is.finite(q)))
        stop(label, ": missing/nonfinite VIC low-flow year(s) for ", year,
             " full ", window, "-year window: ",
             paste(ys[!is.finite(q)], collapse = ", "))
      mean(q)
    }

    tab$VIC_L1_rolling <- vapply(tab$Year, sample_vic, numeric(1L))

    tab$VIC_L1_previous <- vapply(tab$Year - 1L, sample_vic, numeric(1L),
                                allow_leading_unavailable = TRUE)
    tab$VIC_L1_reference <- vic_reference
    tab$Observed_L1_reference <- L1_full_obs
    tab$Observed_L1_matched <- obs_matched_mean
    tab$Reference_N_matched <- n_ref  
    tab$VIC_ReferenceYears <- n_ref
    tab$VIC_RollingWindowYears <- window
    tab$VIC_RollingWindowStart <- tab$Year - window + 1L
    tab$VIC_RollingWindowEnd <- tab$Year
    tab$ReferenceStart <- first
    tab$ReferenceEnd <- y0
    if (any(tab$VIC_RollingWindowEnd - tab$VIC_RollingWindowStart + 1L != window))
      stop(label, ": future VIC window length differs from selected window")
    tab$VIC_EnteringYear <- tab$Year
    tab$VIC_LeavingYear <- tab$Year - window
    tab$VIC_EnteringAnnualLowFlow <- as.numeric(model_q[as.character(tab$VIC_EnteringYear)])
    tab$VIC_LeavingAnnualLowFlow <- as.numeric(model_q[as.character(tab$VIC_LeavingYear)])
    prior_full <- is.finite(tab$VIC_L1_previous)
    if (any(!is.finite(tab$VIC_EnteringAnnualLowFlow)) ||
        any(!is.finite(tab$VIC_LeavingAnnualLowFlow[prior_full])))
      stop(label, ": incomplete entering/leaving annual low flows")
    tab$L1_delta_factor <- tab$VIC_L1_rolling / vic_reference
    tab$L1 <- L1_full_obs * tab$L1_delta_factor
    tab$L1_annual_change <- NA_real_
    tab$L1_annual_change[prior_full] <- L1_full_obs *
      (tab$VIC_EnteringAnnualLowFlow[prior_full] - tab$VIC_LeavingAnnualLowFlow[prior_full]) /
      (window * vic_reference)
    tab$L1_change_direct <- L1_full_obs *
      (tab$VIC_L1_rolling - tab$VIC_L1_previous) / vic_reference
    tab$L1_change_identity_checked <- prior_full
    if (any(abs(tab$L1_annual_change[prior_full] -
                tab$L1_change_direct[prior_full]) > 1e-8))
      stop(label, ": full-window moving-mean change identity failed")

    tab$L2 <- tab$tau2 * tab$L1
    tab$L3 <- tab$tau3 * tab$L2
    tab$L4 <- tab$tau4 * tab$L2
    good <- is.finite(tab$L1) & tab$L1 > 0 &
      is.finite(tab$L2) & tab$L2 > 0 &
      is.finite(tab$L3) & is.finite(tab$L4)
    if (any(!good)) stop(label, ": invalid projected L-moments at: ",
                         paste(tab$Year[!good], collapse = ", "))

    out[[label]] <- tab
    refs[[label]] <- data.frame(
      GCM = label, WindowYears = window,
      ObservedReferenceStart = min(obs_years), ObservedReferenceEnd = y0,
      ObservedReferenceYears = paste(obs_years, collapse = ","),
      N_ObservedWindowYears = length(obs_years),
      N_MatchedObservedYears = length(matched_obs),
      MatchedReferenceStart = min(matched_obs), MatchedReferenceEnd = max(matched_obs),
      MatchedReferenceYears = paste(matched_obs, collapse = ","),
      N_VICReferenceYears = n_ref,
      VICReferenceStart = first, VICReferenceEnd = y0,
      VICReferenceYears = paste(ref_years, collapse = ","),
      VICFutureWindowYears = window,
      FirstFullVICWindowEnd = first_full_year,
      OmittedEarlyProjectionYears = paste(early_years, collapse = ","),
      OmittedObservedYears = paste(setdiff(obs_years, matched_obs), collapse = ","),
      ObservedFullWindowL1 = L1_full_obs,
      ObservedMatchedWindowL1 = obs_matched_mean,
      ObservedL1 = L1_full_obs, VICReferenceL1 = vic_reference,
      N_ProjectedYears = nrow(tab), stringsAsFactors = FALSE)
    if (!quiet) info("  ", label, ": VIC reference ", first, "-", y0,
                     " (", n_ref, " years); FUTURE WINDOW = ", window,
                     " years; first/last projected endpoints = ",
                     min(tab$Year), "/", max(tab$Year))
  }
  if (!length(out)) stop("No future L-moments: no valid VIC baselines/full windows")
  list(future = out, observed = obs_lmom, anchor = L1_full_obs,
       transition_year = y0, reference_years = obs_years,
       reference = do.call(rbind, refs))
}

blend_L <- function(rolling) {
  out <- list()
  for (label in names(rolling$future)) {
    fut <- rolling$future[[label]]
    hist <- rolling$observed
    miss <- setdiff(names(hist), names(fut))
    # Harmonize columns; observed tau are derived directly from lmomco.
    future_full <- fut[, intersect(names(hist), names(fut)), drop = FALSE]
    for (col in miss) future_full[[col]] <- NA_real_
    future_full <- future_full[, names(hist), drop = FALSE]
    merged <- rbind(hist, future_full)
    merged <- merged[!duplicated(merged$Year), , drop = FALSE]
    out[[label]] <- merged[order(merged$Year), , drop = FALSE]
  }
  out
}


append_ensemble_diagnostics <- function(blends) {
  out <- blends
  cols <- c("L1", "L2", "L3", "L4", "tau2", "tau3", "tau4")
  for (rcp in c("45", "85")) {
    keys <- names(blends)[grepl(paste0("rcp", rcp), names(blends), ignore.case = TRUE) &
                           !startsWith(names(blends), "Ensemble")]
    if (!length(keys)) next
    all <- do.call(rbind, lapply(blends[keys], function(z) z[, c("Year", cols), drop = FALSE]))
    ave <- stats::aggregate(all[cols], by = list(Year = all$Year),
      FUN = function(v) if (any(is.finite(v))) mean(v[is.finite(v)]) else NA_real_)
    out[[paste0("Ensemble", rcp)]] <- ave[order(ave$Year), , drop = FALSE]
  }
  out
}


FIT_FUNCTIONS <- list(
  GEV = lmomco::pargev, GLO = lmomco::parglo, GNO = lmomco::pargno,
  PE3 = lmomco::parpe3, GPA = lmomco::pargpa
)

fit_family <- function(L, family) {
  if (!family %in% names(FIT_FUNCTIONS) ||
      !is.function(FIT_FUNCTIONS[[family]]))
    stop("Missing/invalid lmomco estimator for ", family, call. = FALSE)
  L <- as.numeric(L[c("L1", "L2", "L3")])
  if (length(L) != 3L || any(!is.finite(L)) || L[2L] <= 0 ||
      abs(L[3L] / L[2L]) >= 1) return(NULL)
  # vec2lmom expects (L1, L2, tau3): NOT (L1,L2,L3).
  # Using 3 entries deliberately: only 3 L-moments fit these 3-p families.
  obj <- tryCatch(lmomco::vec2lmom(c(L[1L], L[2L], L[3L] / L[2L]),
                                    checklmom = TRUE), error = function(e) NULL)
  if (is.null(obj)) return(NULL)
  p <- suppressWarnings(tryCatch(FIT_FUNCTIONS[[family]](obj), error = function(e) NULL))
  if (is.null(p) || is.null(p$para) || length(p$para) != 3L ||
      any(!is.finite(p$para)) || p$para[2L] <= 0) return(NULL)
  p
}

safe_quantiles <- function(para, probs = c(0.05, 0.5, 0.95)) {
  tryCatch({
    q <- as.numeric(lmomco::par2qua(probs, para))
    if (length(q) != length(probs) || any(!is.finite(q)) || is.unsorted(q))
      return(rep(NA_real_, length(probs)))
    q
  }, error = function(e) rep(NA_real_, length(probs)))
}

safe_cdf <- function(x, para) {
  val <- tryCatch(as.numeric(lmomco::par2cdf(x, para))[1L], error = function(e) NA_real_)
  if (is.finite(val)) return(pmin(1, pmax(0, val)))
  # lmomco versions can report NA just outside bounded support; inspect the
  # corresponding near-endpoint quantiles before assigning 0 or 1.
  extreme <- safe_quantiles(para, c(1e-10, 0.5, 1 - 1e-10))
  if (all(is.finite(extreme))) {
    if (x < extreme[1L]) return(0)
    if (x > extreme[3L]) return(1)
  }
  NA_real_
}

cdf_event <- function(cdf, flow_mode = "min") {
  if (flow_mode == "min") cdf else 1 - cdf
}

fit_all_series <- function(rolling, blends, cfg) {
  all_series <- c(list(OBS = rolling$observed), blends)
  records <- list()
  components <- list()
  rows <- list()
  for (label in names(all_series)) {
    tab <- all_series[[label]]
    for (i in seq_len(nrow(tab))) {
      lm <- tab[i, , drop = FALSE]
      y <- as.integer(lm$Year[1L])
      for (family in cfg$dists) {
        p <- fit_family(unlist(lm[1L, c("L1", "L2", "L3")]), family)
        if (is.null(p)) next
        qs <- safe_quantiles(p)
        event <- cdf_event(safe_cdf(cfg$threshold, p), cfg$flow_mode)
        if (any(!is.finite(c(qs, event)))) next
        ky <- paste(label, y, family, sep = "|")
        components[[ky]] <- list(label = label, Year = y, family = family,
                                 para = p, mean = as.numeric(lm$L1[1L]))
        rows[[length(rows) + 1L]] <- data.frame(Label = label, Year = y,
           Distribution = family, mean = as.numeric(lm$L1[1L]),
           p05 = qs[1L], median = qs[2L], p95 = qs[3L], exc_prob = event,
           Location = unname(p$para[1L]), Scale = unname(p$para[2L]),
           Shape = unname(p$para[3L]))
      }
    }
  }
  if (!length(rows)) {
    obs <- rolling$observed
    first <- if (!is.null(obs) && nrow(obs) &&
                 all(c("L1","L2","L3","Year") %in% names(obs))) {
      paste0("First observed L1/L2/L3: ",
        paste(signif(as.numeric(unlist(obs[1L, c("L1","L2","L3")], use.names=FALSE)),6), collapse=" / "),
        "; year: ", obs$Year[1L])
    } else "Observed L-moments unavailable"
    stop("No valid lmomco fits obtained AFTER estimator preflight. ", first,
      ". Check rolling_L_moments_observed.csv and model L2/tau3 validity.",
      call. = FALSE)
  }
  raw <- do.call(rbind, rows)
  rownames(raw) <- NULL
  for (label in unique(raw$Label)) {
    for (d in cfg$dists) {
      rec <- raw[raw$Label == label & raw$Distribution == d, , drop = FALSE]
      if (!nrow(rec)) next
      rec <- rec[order(rec$Year), , drop = FALSE]
      key <- paste(label, d, sep = "|")
      records[[key]] <- add_cumprob(rec, rolling$transition_year)
    }
  }
  list(components = components, records = records, params = raw)
}

component_for <- function(components, label, year, dist) {
  components[[paste(label, year, dist, sep = "|")]]
}

add_cumprob <- function(tab, y0 = NA_integer_) {
  if (!nrow(tab)) return(tab)
  tab <- tab[order(tab$Year), , drop = FALSE]
  tab$cum_exc <- 1 - cumprod(1 - tab$exc_prob)
  # Additional *future-only* cumulative exceedance probability, avoiding the
  # historical period setting the post-1995 CEP almost to one by default.
  tab$cum_exc_future <- NA_real_
  if (is.finite(y0)) {
    after <- which(tab$Year > y0)
    if (length(after)) tab$cum_exc_future[after] <-
      1 - cumprod(1 - tab$exc_prob[after])
  }
  tab
}

fit_representative_mean_lmoments <- function(blends, curves, cfg,
                                             transition_year) {
  all_lmom <- list()
  all_family_rows <- list()
  all_distances <- list()
  series <- list()
  winners <- list()
  required_cols <- c("L1", "L2", "L3", "L4")
  for (rcp in c("45", "85")) {
    label <- paste0("Ensemble", rcp)
    members <- names(blends)[
      grepl(paste0("rcp", rcp), names(blends), ignore.case = TRUE) &
      !startsWith(names(blends), "Ensemble")
    ]
    if (!length(members)) next
    years <- sort(unique(unlist(lapply(blends[members], function(d)
      as.integer(d$Year[d$Year > transition_year])), use.names = FALSE)))
    scenario_rows <- list()
    scenario_winners <- list()
    for (year in years) {
      member_L <- lapply(members, function(member) {
        d <- blends[[member]]
        idx <- match(year, d$Year)
        if (is.na(idx) || !all(required_cols %in% names(d))) return(NULL)
        z <- unlist(d[idx, required_cols, drop = FALSE], use.names = FALSE)
        if (length(z) != 4L || any(!is.finite(z)) || z[1L] <= 0 || z[2L] <= 0)
          return(NULL)
        as.numeric(z)
      })
      names(member_L) <- members
      member_L <- Filter(Negate(is.null), member_L)
      if (!length(member_L)) {
        warn(label, " has no usable member L-moments in ", year)
        next
      }
      avg <- colMeans(do.call(rbind, member_L))
      names(avg) <- required_cols
      tau2 <- unname(avg["L2"] / avg["L1"])
      tau3 <- unname(avg["L3"] / avg["L2"])
      tau4 <- unname(avg["L4"] / avg["L2"])
      n_member <- length(member_L)
      all_lmom[[length(all_lmom) + 1L]] <- data.frame(
        Label = label, Year = year,
        L1 = unname(avg["L1"]), L2 = unname(avg["L2"]),
        L3 = unname(avg["L3"]), L4 = unname(avg["L4"]),
        tau2 = tau2, tau3 = tau3, tau4 = tau4,
        N_members = n_member, N_expected = length(members),
        Members = paste(names(member_L), collapse = ";"),
        stringsAsFactors = FALSE)

      ds <- vapply(cfg$dists, function(f)
        curve_distance(tau3, tau4, curves$tau3, curves[[f]]), numeric(1L))
      parameters <- lapply(cfg$dists, function(f) fit_family(avg, f))
      names(parameters) <- cfg$dists
      names(ds) <- cfg$dists
      valid <- vapply(cfg$dists, function(f) {
        p <- parameters[[f]]
        if (is.null(p)) return(FALSE)
        q <- safe_quantiles(p)
        prob <- cdf_event(safe_cdf(cfg$threshold, p), cfg$flow_mode)
        all(is.finite(c(q, prob)))
      }, logical(1L))
      names(valid) <- cfg$dists
      for (f in cfg$dists) {
        finite_curve <- is.finite(curves$tau3) & is.finite(curves[[f]])
        range_ok <- any(finite_curve) &&
          tau3 >= min(curves$tau3[finite_curve]) &&
          tau3 <= max(curves$tau3[finite_curve])
        all_distances[[length(all_distances) + 1L]] <- data.frame(
          Label = label, Year = year, Distribution = f,
          tau3 = tau3, tau4 = tau4, Distance = unname(ds[f]),
          Fittable = unname(valid[f]),
          WithinTheoryTau3Range = range_ok,
          N_members = n_member, N_expected = length(members),
        Members = paste(names(member_L), collapse = ";"),
          stringsAsFactors = FALSE)
      }

      for (f in cfg$dists[valid]) {
        pf <- parameters[[f]]
        qf <- safe_quantiles(pf)
        all_family_rows[[length(all_family_rows)+1L]] <- data.frame(
          Label=label, Year=year, Distribution=f,
          mean=unname(avg["L1"]), p05=qf[1L], median=qf[2L], p95=qf[3L],
          exc_prob=cdf_event(safe_cdf(cfg$threshold,pf),cfg$flow_mode),
          Location=unname(pf$para[1L]),Scale=unname(pf$para[2L]),
          Shape=unname(pf$para[3L]),
          L1=unname(avg["L1"]),L2=unname(avg["L2"]),
          L3=unname(avg["L3"]),L4=unname(avg["L4"]),
          tau2=tau2,tau3=tau3,tau4=tau4,
          N_members=n_member,N_expected=length(members),
          Members=paste(names(member_L),collapse=";"),stringsAsFactors=FALSE)
      }
      ranked <- cfg$dists[order(ds, match(cfg$dists, cfg$dists), na.last = TRUE)]
      ranked <- ranked[is.finite(ds[ranked])]
      fittable <- ranked[valid[ranked]]
      if (!length(fittable)) {
        warn("No fittable mean-L-moment PD for ", label, ", ", year,
             "; representative quantiles/colour omitted (no substitution)")
        next
      }
      family <- fittable[1L]
      para <- parameters[[family]]
      q <- safe_quantiles(para)
      probability <- cdf_event(safe_cdf(cfg$threshold, para), cfg$flow_mode)
      runner_up <- if (length(fittable) > 1L) fittable[2L] else NA_character_
      runner_up_distance <- if (!is.na(runner_up)) unname(ds[runner_up]) else NA_real_
      nearest <- if (length(ranked)) ranked[1L] else NA_character_
      status <- if (identical(family, nearest)) "nearest-fittable" else "fallback-fittable"
      z <- data.frame(
        Year = year, Distribution = family,
        mean = unname(avg["L1"]), p05 = q[1L], median = q[2L],
        p95 = q[3L], exc_prob = probability,
        Location = unname(para$para[1L]),
        Scale = unname(para$para[2L]),
        Shape = unname(para$para[3L]),
        L1 = unname(avg["L1"]), L2 = unname(avg["L2"]),
        L3 = unname(avg["L3"]), L4 = unname(avg["L4"]),
        tau2 = tau2, tau3 = tau3, tau4 = tau4,
        N_members = n_member, N_expected = length(members),
        Members = paste(names(member_L), collapse = ";"),
        ClosestTheoretical = nearest,
        SelectedDistance = unname(ds[family]),
        RunnerUp = runner_up, RunnerUpDistance = runner_up_distance,
        DistanceMargin = runner_up_distance - unname(ds[family]),
        FamilyStatus = status, stringsAsFactors = FALSE)
      # Regression guard: plotted mean is the exact GCM arithmetic mean L1.
      if (!isTRUE(all.equal(z$mean, mean(vapply(member_L,
            function(v) v[1L], numeric(1L))), tolerance = 1e-10)) ||
          !all(is.finite(c(z$mean, z$p05, z$median, z$p95, z$exc_prob))) ||
          !(z$p05 <= z$median && z$median <= z$p95))
        stop("Representative mean-L-moment fit invariant failed for ", label,
             " in ", year)
      scenario_rows[[length(scenario_rows) + 1L]] <- z
      scenario_winners[[length(scenario_winners) + 1L]] <- data.frame(
        Year = year, Distribution = family, Distance = unname(ds[family]),
        stringsAsFactors = FALSE)
    }
    if (length(scenario_rows)) {
      series[[label]] <- do.call(rbind, scenario_rows)
      winners[[label]] <- do.call(rbind, scenario_winners)
      rownames(series[[label]]) <- NULL
      rownames(winners[[label]]) <- NULL
    } else {
      warn(label, ": no representative mean-L-moment distributions could be fitted")
    }
  }
  if (!length(series)) stop("No representative mean-L-moment PD fits for any RCP")
  moments <- do.call(rbind, all_lmom)
  distances <- do.call(rbind, all_distances)
  fits <- do.call(rbind, lapply(names(series), function(nm) {
    x <- series[[nm]]
    x$Label <- nm
    x
  }))
  rownames(moments) <- NULL
  rownames(distances) <- NULL
  rownames(fits) <- NULL
  candidates <- do.call(rbind, all_family_rows)
  rownames(candidates) <- NULL
  fixed_family <- split(candidates,
    paste(candidates$Label, candidates$Distribution, sep="|"))
  list(lmoments = moments, distances = distances,
       fits = fits, series = series, winners = winners,
       fixed_family = fixed_family, candidates = candidates)
}


selected_direct_fit_series <- function(winners, fitted, transition_year) {
  out <- list()
  for (label in names(winners)) {
    w <- winners[[label]]
    if (is.null(w) || !nrow(w)) next
    tab <- fitted$params[fitted$params$Label == label, , drop = FALSE]
    idx <- match(paste(w$Year, w$Distribution),
                 paste(tab$Year, tab$Distribution))
    if (anyNA(idx)) stop("Selected family has no fitted parameters: ", label)
    z <- tab[idx, , drop = FALSE]
    z$SelectedDistance <- w$Distance
    out[[label]] <- add_cumprob(z, transition_year)
  }
  out
}


scenario_cumprob <- function(tab, transition_year) {
  if (is.null(tab) || !nrow(tab)) return(tab)
  if (anyDuplicated(tab$Year)) stop("Duplicate year in a fitted scenario path")
  tab <- add_cumprob(tab, transition_year)
  gaps <- which(diff(tab$Year) != 1L) + 1L
  if (length(gaps)) {
    tab$cum_exc[seq.int(min(gaps), nrow(tab))] <- NA_real_
    warn("Gaps in fitted-PD path: full-period CEP is unknown after the first gap")
  }
  future <- which(tab$Year > transition_year)
  if (length(future)) {
    y <- tab$Year[future]
    bad <- which(c(y[1L] != transition_year + 1L, diff(y) != 1L))
    if (length(bad))
      tab$cum_exc_future[future[seq.int(min(bad), length(future))]] <- NA_real_
  }
  tab
}


complete_mean_lmoment_paths <- function(representative, individual_fits,
                                        individual_winners, rolling) {
  y0 <- rolling$transition_year
  selected <- selected_direct_fit_series(individual_winners, individual_fits, y0)
  obs <- selected$OBS
  if (is.null(obs) || !nrow(obs)) stop("No fitted observed reference trajectory")
  enrich_obs <- function(z) {
    j <- match(z$Year, rolling$observed$Year)
    if (anyNA(j)) stop("Observed fitted PD / L-moment year mismatch")
    for (v in c("L1","L2","L3","L4","tau2","tau3","tau4"))
      z[[v]] <- rolling$observed[[v]][j]
    z$N_members <- 1L
    z$N_expected <- 1L
    z$Members <- "OBS"
    z
  }
  obs <- enrich_obs(obs)
  obs$Method <- "Observed rolling L-moments: selected fitted family"
  paths <- list(OBS = scenario_cumprob(obs, y0))
  fixed_paths <- list()
  prepend <- function(hist, future, label, method) {
    hist <- hist[hist$Year <= y0, , drop = FALSE]
    future <- future[future$Year > y0, , drop = FALSE]
    z <- combine_named_tables(list(history = hist, future = future), "Period")
    z$Label <- label
    z$Method <- method
    scenario_cumprob(z, y0)
  }
  for (label in names(representative$series)) {
    paths[[label]] <- prepend(obs, representative$series[[label]], label,
      "Arithmetic mean GCM L1-L4 -> selected family -> parameters -> CDF/quantiles")
  }
  for (key in names(representative$fixed_family)) {
    z <- representative$fixed_family[[key]]
    label <- z$Label[1L]
    family <- z$Distribution[1L]
    hist <- individual_fits$records[[paste("OBS", family, sep = "|")]]
    if (is.null(hist)) stop("No observed fitted reference for family ", family)
    fixed_paths[[key]] <- prepend(enrich_obs(hist), z, label,
      "Arithmetic mean GCM L1-L4 -> specified family -> parameters -> CDF/quantiles")
  }
  representative$paths <- paths
  representative$fixed_paths <- fixed_paths
  representative$individual_selected <- selected
  representative$winners$OBS <- individual_winners$OBS
  representative
}

validate_mean_lmoment_paths <- function(representative, cfg) {
  rows <- list()
  paths <- c(representative$paths, representative$fixed_paths)
  for (key in names(paths)) {
    tab <- paths[[key]]
    for (i in seq_len(nrow(tab))) {
      z <- tab[i, , drop = FALSE]
      fam <- as.character(z$Distribution)
      L <- unlist(z[1L, c("L1", "L2", "L3")], use.names = TRUE)
      para <- fit_family(L, fam)
      if (is.null(para)) stop("Cannot reproduce fitted parameters: ", key, " / ", z$Year)
      q <- safe_quantiles(para)
      p <- cdf_event(safe_cdf(cfg$threshold, para), cfg$flow_mode)
      dq <- max(abs(q - as.numeric(unlist(z[1L, c("p05","median","p95")],
                                          use.names = FALSE))))
      dp <- abs(p - z$exc_prob)
      dm <- abs(z$mean - z$L1)
      dpar <- max(abs(as.numeric(para$para) -
        as.numeric(unlist(z[1L,c("Location","Scale","Shape")], use.names=FALSE))))
      if (any(!is.finite(c(dq, dp, dm, dpar))) ||
          dq > 1e-8 * max(1, abs(q)) || dp > 1e-10 || dm > 1e-10 ||
          dpar > 1e-8 * max(1, abs(para$para)))
        stop("Flow / risk / parameter identity failed for ", key, " in ", z$Year)
      rows[[length(rows)+1L]] <- data.frame(Series=key, Year=z$Year,
        Distribution=fam, MaxQuantileError=dq, CDFProbabilityError=dp,
        MeanL1Error=dm, MaxParameterError=dpar, Pass=TRUE,
        stringsAsFactors=FALSE)
    }
    check <- scenario_cumprob(tab, cfg$transition_year)
    for (v in c("cum_exc", "cum_exc_future")) {
      if (!identical(is.na(tab[[v]]), is.na(check[[v]])) ||
          any(abs(tab[[v]]-check[[v]]) > 1e-10, na.rm=TRUE))
        stop("Cumulative probability is not derived from scenario AEP: ", key)
    }
  }
  if (!length(rows)) stop("No scenario fits available to verify")
  do.call(rbind, rows)
}


representative_figure_blends <- function(blends, mean_lmoments, transition_year) {
  out <- append_ensemble_diagnostics(blends)
  cols <- c("L1", "L2", "L3", "L4", "tau2", "tau3", "tau4")
  for (rcp in c("45", "85")) {
    label <- paste0("Ensemble", rcp)
    tab <- out[[label]]
    if (is.null(tab)) next
    x <- mean_lmoments[mean_lmoments$Label == label, , drop = FALSE]
    future <- which(tab$Year > transition_year)
    idx <- match(tab$Year[future], x$Year)
    for (col in cols) tab[[col]][future] <- x[[col]][idx]
    out[[label]] <- tab
  }
  out
}


read_lmr_curves <- function(path, families) {
  assert_file(path)
  curves <- utils::read.csv(path, check.names = FALSE)
  nms <- names(curves)
  key <- which(tolower(nms) %in% c("tau3", "tau_3", "tau.3"))[1L]
  if (is.na(key)) key <- 1L
  names(curves)[key] <- "tau3"
  if (!all(families %in% names(curves))) {
    stop("lmom_ratio_constants.csv missing theoretical curves: ",
         paste(setdiff(families, names(curves)), collapse = ", "))
  }
  for (col in c("tau3", families)) curves[[col]] <- suppressWarnings(as.numeric(curves[[col]]))
  curves[order(curves$tau3), , drop = FALSE]
}

curve_distance <- function(t3, t4, xs, ys) {
  valid <- is.finite(xs) & is.finite(ys)
  xs <- xs[valid]
  ys <- ys[valid]
  if (length(xs) < 2L || !all(is.finite(c(t3, t4)))) return(NA_real_)
  dx <- diff(xs)
  dy <- diff(ys)
  seg2 <- dx * dx + dy * dy
  good <- seg2 > 0
  if (!any(good)) return(NA_real_)
  t <- ( (t3 - head(xs, -1L)) * dx + (t4 - head(ys, -1L)) * dy ) / seg2
  t <- pmin(1, pmax(0, t))
  d2 <- (t3 - head(xs, -1L) - t * dx)^2 +
        (t4 - head(ys, -1L) - t * dy)^2
  sqrt(min(d2[good], na.rm = TRUE))
}

distance_table <- function(rolling, blends, curves, cfg) {
  series <- c(list(OBS = rolling$observed), blends)
  rows <- list()
  for (label in names(series)) {
    df <- series[[label]]
    for (i in seq_len(nrow(df))) {
      t3 <- df$tau3[i]
      t4 <- df$tau4[i]
      if (!is.finite(t3) || !is.finite(t4)) next
      for (family in cfg$dists) {
        rows[[length(rows) + 1L]] <- data.frame(
          Label = label, Year = df$Year[i], Distribution = family,
          Distance = curve_distance(t3, t4, curves$tau3, curves[[family]]))
      }
    }
  }
  if (!length(rows)) stop("Could not calculate L-moment ratio distances")
  z <- do.call(rbind, rows)
  z <- z[is.finite(z$Distance) & z$Year <= cfg$future_end, , drop = FALSE]
  z[order(z$Label, z$Year, z$Distance), , drop = FALSE]
}

scenario_winners <- function(distances, cfg, components = NULL) {
  out <- list()
  for (label in unique(distances$Label)) {
    tab <- distances[distances$Label == label, , drop = FALSE]
    if (!is.null(components)) {
      valid <- vapply(seq_len(nrow(tab)), function(i)
        !is.null(component_for(components, label, tab$Year[i],
                               as.character(tab$Distribution[i]))), logical(1L))
      if (any(!valid)) {
        warn("Discarding ", sum(!valid), " unfittable candidate families for ", label)
      }
      tab <- tab[valid, , drop = FALSE]
    }
    if (!nrow(tab)) next
    tab <- tab[order(tab$Year, tab$Distance,
                     match(tab$Distribution, cfg$dists)), , drop = FALSE]
    out[[label]] <- tab[!duplicated(tab$Year),
                        c("Year", "Distribution", "Distance"), drop = FALSE]
  }
  out
}

family_selection_counts_ensemble <- function(winners, families) {
  groups <- c("OBS", "Ensemble45", "Ensemble85")
  counts <- sapply(groups, function(label) {
    tab <- winners[[label]]
    if (is.null(tab) || !nrow(tab)) return(rep(0L, length(families)))
    as.integer(table(factor(tab$Distribution, levels = families)))
  })
  rownames(counts) <- families
  counts
}

lowN_family_winners <- function(n, Qn, P, precip, best, vic_daily, curves, cfg) {
  tau <- calibration_tau_table(P, Qn, best$win)
  if (nrow(tau) < 2L) return(NULL)
  k <- floor(nrow(tau) * best$split)
  k <- max(1L, min(nrow(tau) - 1L, k))
  rho <- rho_from_cal(tau[seq_len(k),,drop=FALSE])
  if (any(!is.finite(rho))) return(NULL)
  ftau <- future_tau_from_gcm(P, precip, best$win, rho, cfg)
  # L1 only: use VIC low flows for this same 1-day or 7-day duration.
  vic_lowflows <- collect_vic_annual_lowflows(vic_daily, 9L, n, "min")
  rolling <- future_L_from_tau(ftau, Qn, best$win, vic_lowflows, cfg, quiet=TRUE)
  blends <- blend_L(rolling)
  components <- fit_all_series(rolling, blends, cfg)$components
  indiv <- scenario_winners(distance_table(rolling, blends, curves, cfg),
                            cfg, components)

  repfit <- fit_representative_mean_lmoments(blends, curves, cfg,
                                             rolling$transition_year)
  win <- repfit$winners
  if (!is.null(indiv$OBS)) win$OBS <- indiv$OBS
  win
}

DISTRIBUTION_COLORS <- c(GEV = "#1f77b4", GLO = "#ff7f0e",
                         GNO = "#2ca02c", PE3 = "#d62728", GPA = "#9467bd")
SCENARIO_COLORS <- c(`45` = "#6a36ad", `85` = "#d67216")

add_band <- function(df, color = "#888888", alpha = 0.14, lo = "p05", hi = "p95") {
  if (is.null(df) || nrow(df) < 2L) return(invisible(NULL))
  x <- as.numeric(df$Year)
  a <- as.numeric(df[[lo]])
  b <- as.numeric(df[[hi]])
  ok <- is.finite(x) & is.finite(a) & is.finite(b)
  if (sum(ok) >= 2L) {
    graphics::polygon(c(x[ok], rev(x[ok])), c(a[ok], rev(b[ok])),
                      col = grDevices::adjustcolor(color, alpha.f = alpha), border = NA)
  }
}

calculate_window_sensitivity <- function(Q, P, precip, vic_lowflows, best, cfg) {
  rows <- list()
  for (w in cfg$window_grid) {
    info("Window sensitivity: ", w, " years")
    tau <- future_tau_from_gcm(P, precip, w, best$rho, cfg)
    converted <- future_L_from_tau(tau, Q, w, vic_lowflows, cfg, quiet=TRUE)
    means <- append_ensemble_diagnostics(blend_L(converted))
    for (rcp in c("45","85")) {
      label <- paste0("Ensemble",rcp)
      tab <- means[[label]]
      if (is.null(tab)||!nrow(tab)) next
      for (family in cfg$dists) {
        for (i in seq_len(nrow(tab))) {
          p <- fit_family(unlist(tab[i,c("L1","L2","L3")]),family)
          if (is.null(p)) next
          rows[[length(rows)+1L]] <- data.frame(
            Window=w,Scenario=paste0("RCP",rcp),Distribution=family,
            Year=tab$Year[i],Location=unname(p$para[1L]),
            Scale=unname(p$para[2L]),Shape=unname(p$para[3L]),
            Method="Specified family fitted to scenario mean L1-L3",
            stringsAsFactors=FALSE)
        }
      }
    }
  }
  if (!length(rows)) return(data.frame())
  ans <- do.call(rbind,rows)
  rownames(ans) <- NULL
  ans[order(ans$Distribution,ans$Window,ans$Scenario,ans$Year),,drop=FALSE]
}

combine_named_tables <- function(x, label_col = "Series") {
  if (!length(x)) return(data.frame())
  d <- lapply(names(x), function(nm) {
    t <- x[[nm]]
    if (is.null(t) || !is.data.frame(t) || !nrow(t)) return(NULL)
    if (anyDuplicated(names(t)))
      stop("Duplicate column names in series: ", nm)
    t[[label_col]] <- nm
    t
  })
  d <- Filter(Negate(is.null), d)
  if (!length(d)) return(data.frame())
  all_columns <- unique(unlist(lapply(d, names), use.names = FALSE))
  d <- lapply(d, function(t) {
    missing_columns <- setdiff(all_columns, names(t))
    for (name in missing_columns) t[[name]] <- rep(NA, nrow(t))
    t[, all_columns, drop = FALSE]
  })
  out <- do.call(rbind, d)
  rownames(out) <- NULL
  out
}

write_generated_data <- function(tables, directory) {
  datasets <- names(tables)
  if (!is.list(tables) || !length(tables) || is.null(datasets) ||
      anyNA(datasets) || anyDuplicated(datasets) ||
      any(!grepl("^[A-Za-z0-9][A-Za-z0-9_-]*$", datasets)))
    stop("Generated datasets must have unique, valid names")
  dir.create(directory, recursive = TRUE, showWarnings = FALSE)
  if (!dir.exists(directory)) stop("Could not create ", directory)
  write_dataset <- function(value, dataset) {
    frames <- list()
    collect <- function(x, series = "") {
      if (is.null(x)) return(invisible(NULL))
      if (is.data.frame(x)) {
        if (!nrow(x)) return(invisible(NULL))
        if (anyNA(names(x)) || any(!nzchar(names(x))) || anyDuplicated(names(x)))
          stop("Invalid CSV column names in ", dataset, " / ", series)
        for (column in names(x)) {
          value <- x[[column]]
          if (is.atomic(value) && !is.null(dim(value)) && length(value) == nrow(x))
            x[[column]] <- as.vector(value)
        }
        invalid <- vapply(x, function(v) is.list(v) || !is.null(dim(v)), logical(1L))
        if (any(invalid))
          stop("Invalid CSV columns in ", dataset, " / ", series, ": ",
               paste(names(x)[invalid], collapse = ", "))
        if (!"Series" %in% names(x)) x$Series <- series
        frames[[length(frames) + 1L]] <<- x
      } else if (is.list(x)) {
        labels <- names(x)
        if (is.null(labels)) labels <- as.character(seq_along(x))
        missing <- is.na(labels) | !nzchar(labels)
        labels[missing] <- as.character(which(missing))
        for (i in seq_along(x)) {
          key <- paste(c(series[nzchar(series)], labels[i]), collapse = "|")
          collect(x[[i]], key)
        }
      } else stop("Expected a data frame for ", dataset, " / ", series)
      invisible(NULL)
    }
    collect(value)
    if (!length(frames)) return(NULL)
    columns <- unique(c("Series", unlist(lapply(frames, names), use.names = FALSE)))
    if (!any(vapply(frames, function(x)
        any(!is.na(x$Series) & nzchar(as.character(x$Series))), logical(1L))))
      columns <- setdiff(columns, "Series")
    path <- file.path(directory, paste0(dataset, ".csv"))
    tmp <- tempfile(".generated_data_", tmpdir = directory, fileext = ".csv")
    con <- file(tmp, open = "wt", encoding = "UTF-8")
    is_open <- TRUE
    on.exit({
      if (is_open) close(con)
      if (file.exists(tmp)) unlink(tmp)
    }, add = TRUE)
    for (i in seq_along(frames)) {
      x <- frames[[i]]
      for (column in setdiff(columns, names(x))) x[[column]] <- NA
      utils::write.table(x[, columns, drop = FALSE], file = con,
        sep = ",", row.names = FALSE, col.names = i == 1L,
        na = "", qmethod = "double")
    }
    close(con)
    is_open <- FALSE
    if (!file.copy(tmp, path, overwrite = TRUE)) stop("Could not save ", path)
    path
  }
  paths <- unlist(lapply(datasets, function(dataset)
    write_dataset(tables[[dataset]], dataset)), use.names = FALSE)
  if (!length(paths)) stop("No generated data to export")
  info("Wrote ", length(paths), " CSV files: ", directory)
  invisible(paths)
}

paper_member_colors <- function(label) {
  models <- c("ACCESS1-0", "CCSM4", "CNRM-CM5", "CanESM2", "HadGEM2-ES", "MPI-ESM-LR")
  i <- match(sub("_rcp.*$", "", label, ignore.case = TRUE), models)
  if (is.na(i)) i <- 1L
  is85 <- grepl("rcp85|RCP85", label, ignore.case = TRUE)
  c45 <- c("#7da5c4", "#d8a07b", "#8cb5a5", "#d39da9", "#b6a2c4", "#b3b58d")
  c85 <- c("#a6bacf", "#d7b2a5", "#9cb8a3", "#c0a8bf", "#aaaad1", "#b9b8a2")
  if (is85) c85[i] else c45[i]
}

paper_tag <- function(tag) {
  graphics::mtext(tag, side = 3, adj = 0, line = 0.22, cex = .9, font = 2)
}

paper_panel <- function(title, xlim, ylim, xlab = "Window-end year", ylab = "", tag = NULL,
                        cex_main = 0.8, xaxt = "s", yaxt = "s") {
  graphics::plot(NA_real_, xlim = xlim, ylim = ylim, xlab = xlab, ylab = ylab,
                 main = title, cex.main = cex_main, cex.lab = .90, cex.axis = .79,
                 xaxs = "i", yaxs = "i", xaxt = xaxt, yaxt = yaxt, bty = "o")
  graphics::grid(col = "#e9edf0", lty = 3, lwd = .65)
  if (!is.null(tag)) paper_tag(tag)
}

paper_valid_range <- function(x, fallback = c(0, 1), pad = .04) {
  x <- as.numeric(unlist(x, use.names = FALSE))
  x <- x[is.finite(x)]
  if (!length(x)) return(fallback)
  lo <- min(x); hi <- max(x)
  if (hi == lo) {lo <- lo - .05; hi <- hi + .05}
  c(lo, hi) + diff(c(lo, hi)) * c(-pad, pad)
}

paper_legend_page <- function(labels, cols, lty = 1, lwd = 2, cex = .63, pch = NA,
                              title = "Legend", fill = NULL) {
  graphics::plot.new()
  graphics::title(main = title, cex.main = .87)
  if (length(labels)) {
    args <- list(x = "topleft", legend = labels, col = cols, lty = lty,
                 lwd = lwd, pch = pch, cex = cex, bty = "n", x.intersp = .55,
                 y.intersp = 1.25)
    if (!is.null(fill)) { args$fill <- fill; args$lty <- NULL; args$lwd <- NULL }
    do.call(graphics::legend, args)
  }
}

paper_vertical_ramp <- function(values, colors, title = "Window-end year",
                                y_bottom = .09, y_top = .91,
                                cex_tick = .66, cex_title = .72) {
  vals <- as.numeric(values)
  vals <- vals[is.finite(vals)]
  vr <- if (length(vals)) range(vals) else c(0, 1)
  if (diff(vr) <= 0) vr <- vr + c(-0.5, 0.5)
  old <- graphics::par(c("mar", "pty", "xpd"))
  on.exit(graphics::par(old), add = TRUE)
  graphics::par(mar = c(0, 0, 0, 0), pty = "m", xpd = FALSE)
  graphics::plot.new()
  graphics::plot.window(xlim = c(0, 1), ylim = c(0, 1), xaxs = "i", yaxs = "i")
  n <- length(colors)
  if (n < 2L) stop("Colour ramp must have at least two colours")

  graphics::rasterImage(as.raster(matrix(rev(colors), ncol = 1L)),
                        .10, y_bottom, .36, y_top, interpolate = TRUE)
  graphics::rect(.10, y_bottom, .36, y_top, border = "#313741", lwd = .60)
  ticks <- pretty(vr, n = 5L)
  ticks <- ticks[ticks >= vr[1L] - 1e-9 & ticks <= vr[2L] + 1e-9]
  for (t in ticks) {
    y <- y_bottom + (t - vr[1L]) / diff(vr) * (y_top - y_bottom)
    graphics::segments(.37, y, .42, y, col = "#30363d", lwd = .60)
    label <- if (abs(t - round(t)) < 1e-7) sprintf("%d", as.integer(round(t))) else format(signif(t, 3), trim = TRUE)
    graphics::text(.45, y, label, adj = c(0, .5), cex = cex_tick)
  }
  graphics::text(.93, .50, title, srt = 90, cex = cex_title)
  invisible(NULL)
}


paper_margin_year_ramp <- function(years, colors = grDevices::hcl.colors(128L, "Viridis"),
                                   title = "Window-end year", cex = .56) {
  vv <- as.numeric(years); vv <- vv[is.finite(vv)]
  if (!length(vv)) return(invisible(NULL))
  yr <- range(vv)
  if (diff(yr) <= 0) yr <- yr + c(-.5, .5)
  usr <- graphics::par("usr")
  pin <- graphics::par("pin")
  unit_x <- diff(usr[1:2]) / pin[1L]  
  x1 <- usr[2L] + .075 * unit_x
  x2 <- usr[2L] + .215 * unit_x
  xl <- usr[2L] + .300 * unit_x
  xt <- usr[2L] + .680 * unit_x
  old_xpd <- graphics::par("xpd")
  graphics::par(xpd = NA)
  on.exit(graphics::par(xpd = old_xpd), add = TRUE)
  graphics::rasterImage(as.raster(matrix(rev(colors), ncol = 1L)),
                        x1, usr[3L], x2, usr[4L], interpolate = TRUE)
  graphics::rect(x1, usr[3L], x2, usr[4L], border = "#343b41", lwd = .55)
  marks <- pretty(yr, n = 5L)
  marks <- marks[marks >= yr[1L] - 1e-9 & marks <= yr[2L] + 1e-9]
  for (mark in marks) {
    yy <- usr[3L] + (mark - yr[1L]) / diff(yr) * diff(usr[3:4])
    graphics::segments(x2, yy, x2 + .035 * unit_x, yy, lwd = .50)
    label <- if (abs(mark - round(mark)) < 1e-7)
      sprintf("%d", as.integer(round(mark))) else format(signif(mark, 3), trim = TRUE)
    graphics::text(xl, yy, label, adj = c(0, .5), cex = cex)
  }
  graphics::text(xt, mean(usr[3:4]), title, srt = 90, cex = cex)
  invisible(NULL)
}

paper_year_color <- function(years, rng, pal) {
  if (diff(rng) < 1) return(rep(pal[1L], length(years)))
  id <- pmax(1L, pmin(length(pal), 1L + floor((as.numeric(years) - rng[1L]) /
                                                diff(rng) * (length(pal) - 1L))))
  pal[id]
}

# ---- Figure 1 terrain / imagery, independent of the VIC analysis boundary ----
# API references:
# https://whiteboxr.gishub.org/reference/wbt_watershed.html
# https://whiteboxr.gishub.org/reference/wbt_jenson_snap_pour_points.html
# https://copernicus-dem-30m.s3.amazonaws.com/readme.html
# https://developers.arcgis.com/rest/services-reference/enterprise/export-map/
# All downloaded and Whitebox intermediate data live in a disposable workdir.
figure1_download <- function(url, destination) {
  old <- options(timeout = max(300, getOption("timeout", 60)))
  on.exit(options(old), add = TRUE)
  status <- tryCatch(utils::download.file(url, destination, mode = "wb", quiet = TRUE,
                                          method = "libcurl"),
                     error = function(e) stop("Download failed: ", conditionMessage(e)))
  if (!identical(as.integer(status), 0L) || !file.exists(destination) ||
      !is.finite(file.info(destination)$size) || file.info(destination)$size <= 0)
    stop("Empty/failed download: ", url)
  destination
}

figure1_json <- function(url, work) {
  f <- tempfile("service_", tmpdir = work, fileext = ".json")
  on.exit(unlink(f), add = TRUE)
  figure1_download(url, f)
  x <- jsonlite::fromJSON(f, simplifyVector = FALSE)
  if (!is.null(x$error))
    stop(paste(c(x$error$message, unlist(x$error$details)), collapse = ": "))
  x
}

figure1_outlet <- function(cfg) {
  if (is.null(cfg$pour_point)) {
    p <- sf::st_sf(ID = 1L, geometry = sf::st_sfc(
      sf::st_point(c(cfg$outlet_lon, cfg$outlet_lat)), crs = 4326))
    info("Using outlet coordinates from the original script: ",
         signif(cfg$outlet_lon, 9), ", ", signif(cfg$outlet_lat, 9))
  } else {
    p <- sf::st_read(cfg$pour_point, quiet = TRUE)
    if (nrow(p) != 1L || !all(sf::st_geometry_type(p) == "POINT"))
      stop("--pour-point must contain exactly one POINT geometry, not a polygon")
    if (any(sf::st_is_empty(p))) stop("--pour-point contains an empty geometry")
    if (is.na(sf::st_crs(p))) stop("--pour-point needs a defined coordinate reference system")
    p <- sf::st_zm(p, drop = TRUE, what = "ZM")
    p <- sf::st_sf(ID = 1L, geometry = sf::st_geometry(p))
  }
  sf::st_transform(p, 3005)
}

figure1_dem_search_bounds <- function(cfg, outlet) {
  xy <- unname(as.numeric(sf::st_coordinates(sf::st_transform(outlet, 3005))[1L, 1:2]))
  if (length(xy) != 2L || any(!is.finite(xy)))
    stop("Could not project the outlet into BC Albers (EPSG:3005)")
  extra <- cfg$dem_buffer_km
  left <- (cfg$dem_west_km + extra) * 1000
  right <- (cfg$dem_east_km + extra) * 1000
  down <- (cfg$dem_south_km + extra) * 1000
  up <- (cfg$dem_north_km + extra) * 1000
  bounds <- c(xmin = xy[1L] - left, ymin = xy[2L] - down,
              xmax = xy[1L] + right, ymax = xy[2L] + up)
  if (any(!is.finite(bounds)) || bounds[["xmin"]] >= bounds[["xmax"]] ||
      bounds[["ymin"]] >= bounds[["ymax"]])
    stop("Invalid Whitebox DEM search bounds")
  sf::st_bbox(bounds, crs = sf::st_crs(3005))
}

figure1_dem <- function(cfg, outlet, work) {
  bounds <- figure1_dem_search_bounds(cfg, outlet)
  info("Whitebox DEM search: ", cfg$dem_west_km, " km W, ",
       cfg$dem_east_km, " km E, ", cfg$dem_north_km, " km N, ",
       cfg$dem_south_km, " km S of the outlet; ",
       cfg$dem_buffer_km, " km additional padding")
  extent <- terra::ext(as.numeric(bounds[c("xmin", "xmax", "ymin", "ymax")]))
  template <- terra::rast(extent, resolution = cfg$dem_resolution, crs = "EPSG:3005")
  if (terra::ncell(template) > 8e7)
    stop("DEM grid exceeds 80 million cells; reduce the extent or increase resolution")
  source_name <- "Local DEM (elevations in metres)"
  if (!is.null(cfg$dem)) {
    info("Figure 1: using local DEM ", cfg$dem)
    dem <- terra::rast(cfg$dem)
    if (terra::nlyr(dem) != 1L) stop("--dem must be one elevation band in metres")
    if (!nzchar(terra::crs(dem))) stop("Local DEM has no CRS")
    native_box <- sf::st_transform(sf::st_as_sfc(bounds), terra::crs(dem))
    dem <- terra::crop(dem, terra::ext(terra::vect(native_box)), snap = "out")
  } else {
    source_name <- "Copernicus GLO-30 DSM; EU/ESA, DLR and Airbus"
    roi <- sf::st_segmentize(sf::st_as_sfc(bounds), dfMaxLength = 1000)
    ll <- sf::st_bbox(sf::st_transform(roi, 4326))
    ll <- ll + c(-.005, -.005, .005, .005)
    xs <- seq.int(floor(ll["xmin"]), floor(ll["xmax"]))
    ys <- seq.int(floor(ll["ymin"]), floor(ll["ymax"]))
    if (length(xs) * length(ys) > 24L)
      stop("Automatic DEM request is too large; provide --dem with regional coverage")
    pieces <- list()
    ll_ext <- terra::ext(as.numeric(ll[c("xmin", "xmax", "ymin", "ymax")]))
    for (lat in ys) for (lon in xs) {
      tile <- sprintf("Copernicus_DSM_COG_10_%s%02d_00_%s%03d_00_DEM",
        if (lat >= 0) "N" else "S", abs(lat), if (lon >= 0) "E" else "W", abs(lon))
      url <- paste0("https://copernicus-dem-30m.s3.amazonaws.com/", tile, "/", tile, ".tif")
      part <- file.path(work, paste0("crop_", tile, ".tif"))
      info("Whitebox DEM tile: ", tile)
      piece <- tryCatch({
        r <- terra::rast(paste0("/vsicurl/", url))
        terra::crop(r, ll_ext, snap = "out", filename = part, overwrite = TRUE)
      }, error = function(e) NULL)
      if (is.null(piece)) {
        f <- file.path(work, paste0(tile, ".tif"))
        tryCatch(figure1_download(url, f), error = function(e)
          stop("Could not obtain DEM tile ", tile, ". Supply --dem PATH. ",
               conditionMessage(e)))
        piece <- terra::crop(terra::rast(f), ll_ext, snap = "out",
                             filename = part, overwrite = TRUE)
      }
      native_ext <- unname(as.vector(terra::ext(piece)))
      tile_bounds <- sf::st_bbox(c(
        xmin = native_ext[1L], ymin = native_ext[3L],
        xmax = native_ext[2L], ymax = native_ext[4L]), crs = sf::st_crs(4326))
      tile_border <- sf::st_segmentize(sf::st_as_sfc(tile_bounds), dfMaxLength = 1000)
      projected_bounds <- sf::st_bbox(sf::st_transform(tile_border, 3005))
      projected_extent_values <- as.numeric(projected_bounds[
        c("xmin", "xmax", "ymin", "ymax")])
      template_extent_values <- unname(as.vector(terra::ext(template)))
      if (projected_extent_values[2L] <= template_extent_values[1L] ||
          projected_extent_values[1L] >= template_extent_values[2L] ||
          projected_extent_values[4L] <= template_extent_values[3L] ||
          projected_extent_values[3L] >= template_extent_values[4L]) next
      projected_ext <- terra::ext(projected_extent_values)
      tile_template <- terra::crop(template, projected_ext, snap = "out")
      if (terra::ncell(tile_template) == 0L)
        stop("DEM tile does not intersect projected search grid: ", tile)
      aligned_file <- file.path(work, paste0("aligned_", tile, ".tif"))
      info("  Projecting tile onto the shared ", cfg$dem_resolution, " m BC Albers grid")
      aligned <- terra::project(piece, tile_template, method = "bilinear",
        filename = aligned_file, overwrite = TRUE, wopt = list(datatype = "FLT4S"))
      if (any(abs(terra::res(aligned) - terra::res(template)) > 1e-7))
        stop("Projected DEM tile has unexpected resolution: ", tile)
      pieces[[length(pieces) + 1L]] <- aligned
    }
    info("Mosaicking ", length(pieces), " aligned Copernicus tiles")
    dem <- if (length(pieces) == 1L) pieces[[1L]] else
      terra::mosaic(terra::sprc(pieces), fun = "mean",
        filename = file.path(work, "dem_mosaic_3005.tif"), overwrite = TRUE,
        wopt = list(datatype = "FLT4S"))
  }
  f <- file.path(work, "dem_3005.tif")
  if (is.null(cfg$dem)) {
    dem <- terra::resample(dem, template, method = "near", filename = f,
      overwrite = TRUE, wopt = list(datatype = "FLT4S"))
  } else {
    dem <- terra::project(dem, template, method = "bilinear", filename = f,
      overwrite = TRUE, wopt = list(datatype = "FLT4S"))
  }
  missing <- as.numeric(terra::global(is.na(dem), "sum", na.rm = TRUE)[1, 1])
  if (!is.finite(missing) || missing > 0)
    stop("DEM has NoData cells within the search extent. Supply a complete DEM ",
         "or adjust the DEM extent. Missing elevation cells are not interpolated.")
  list(raster = dem, file = f, credit = source_name)
}

figure1_wbt <- function(cfg) {
  ok <- tryCatch(if (nzchar(cfg$whitebox_exe))
    whitebox::wbt_init(exe_path = cfg$whitebox_exe) else whitebox::wbt_init(),
    error = function(e) FALSE)
  if (!isTRUE(ok)) stop("WhiteboxTools executable unavailable. Run once in R:\n",
    "  whitebox::install_whitebox()\n",
    "or supply --whitebox-exe /path/to/whitebox_tools")
  invisible(TRUE)
}

figure1_wbt_output <- function(expr, output) {

  force(expr)
  if (!file.exists(output) || !is.finite(file.info(output)$size) || file.info(output)$size <= 0)
    stop("WhiteboxTools did not produce ", basename(output), ". Review its console message above.")
  invisible(output)
}

figure1_delineate <- function(cfg, outlet, dem, work) {
  conditioned <- file.path(work, "dem_conditioned.tif")
  pointer <- file.path(work, "d8_pointer.tif")
  accum <- file.path(work, "flow_accumulation.tif")
  streams <- file.path(work, "streams.tif")
  point <- file.path(work, "outlet.shp")
  snapped <- file.path(work, "outlet_snapped.shp")
  basin <- file.path(work, "basin.tif")
  sf::st_write(outlet, point, quiet = TRUE, delete_dsn = TRUE)
  info("Figure 1: Whitebox conditioning, D8 routing, outlet snapping and delineation")
  figure1_wbt_output(whitebox::wbt_breach_depressions_least_cost(
    dem = dem$file, output = conditioned, dist = 50, fill = TRUE,
    wd = work, verbose_mode = TRUE), conditioned)
  figure1_wbt_output(whitebox::wbt_d8_pointer(
    dem = conditioned, output = pointer, esri_pntr = FALSE,
    wd = work, verbose_mode = TRUE), pointer)
  figure1_wbt_output(whitebox::wbt_d8_flow_accumulation(
    input = pointer, output = accum, out_type = "cells", pntr = TRUE,
    esri_pntr = FALSE, log = FALSE, clip = FALSE, wd = work, verbose_mode = TRUE), accum)
  threshold <- max(1L, ceiling(cfg$stream_area_km2 * 1e6 / prod(terra::res(dem$raster))))
  figure1_wbt_output(whitebox::wbt_extract_streams(
    flow_accum = accum, output = streams, threshold = threshold,
    zero_background = TRUE, wd = work, verbose_mode = TRUE), streams)
  figure1_wbt_output(whitebox::wbt_jenson_snap_pour_points(
    pour_pts = point, streams = streams, output = snapped, snap_dist = cfg$snap_distance,
    wd = work, verbose_mode = TRUE), snapped)
  snap <- sf::st_read(snapped, quiet = TRUE)
  if (is.na(sf::st_crs(snap))) sf::st_crs(snap) <- 3005
  snap <- sf::st_transform(snap, 3005)
  if (nrow(snap) != 1L) stop("Whitebox returned an unexpected number of outlets")
  displacement <- as.numeric(sf::st_distance(outlet, snap))[1L]
  if (!is.finite(displacement) || displacement > cfg$snap_distance + sqrt(2)*cfg$dem_resolution)
    stop("Snapped outlet exceeds the requested snap distance")
  channel <- terra::extract(terra::rast(streams), terra::vect(snap), ID = FALSE)[1, 1]
  if (!is.finite(channel) || channel <= 0)
    stop("Outlet did not reach an extracted stream. Check --pour-point / --snap-distance / --stream-area-km2.")
  figure1_wbt_output(whitebox::wbt_watershed(
    d8_pntr = pointer, pour_pts = snapped, output = basin, esri_pntr = FALSE,
    wd = work, verbose_mode = TRUE), basin)
  ws <- terra::rast(basin)
  ws <- terra::ifel(ws > 0, 1, NA)
  polygon <- sf::st_as_sf(terra::as.polygons(ws, aggregate = TRUE, na.rm = TRUE))
  if (!nrow(polygon)) stop("Whitebox delineated no watershed")
  polygon <- sf::st_union(sf::st_make_valid(sf::st_geometry(polygon)))
  bb <- sf::st_bbox(polygon); ex <- as.vector(terra::ext(dem$raster))
  clearance <- c(bb["xmin"] - ex[1L], ex[2L] - bb["xmax"],
                 bb["ymin"] - ex[3L], ex[4L] - bb["ymax"])
  if (any(clearance <= 2 * cfg$dem_resolution))
    stop("Delineated watershed reaches the DEM boundary. Increase --dem-buffer-km ",
      "and ensure the local DEM covers it; the clipped basin will not be presented as complete.")
  clipped <- file.path(work, "basin_streams.tif")
  terra::mask(terra::rast(streams), ws, filename = clipped, overwrite = TRUE)
  vectors <- file.path(work, "basin_streams.shp")
  figure1_wbt_output(whitebox::wbt_raster_streams_to_vector(
    streams = clipped, d8_pntr = pointer, output = vectors, esri_pntr = FALSE,
    wd = work, verbose_mode = TRUE), vectors)
  lines <- sf::st_read(vectors, quiet = TRUE)
  if (!nrow(lines)) stop("No extracted streams inside the delineated watershed")
  if (is.na(sf::st_crs(lines))) sf::st_crs(lines) <- 3005
  lines <- sf::st_transform(lines, 3005)
  lines <- suppressWarnings(sf::st_intersection(lines, polygon))
  lines <- lines[!sf::st_is_empty(lines) & sf::st_dimension(lines) == 1L, , drop = FALSE]
  if (!nrow(lines)) stop("No line segments remain after clipping streams to the basin")
  a_new <- as.numeric(sf::st_area(polygon)) / 1e6
  if (!is.finite(a_new) || a_new <= 0)
    stop("Whitebox watershed has invalid drainage area")
  info("Whitebox watershed area: ", round(a_new, 2),
       " km2; outlet snapped ", round(displacement, 1), " m")
  list(basin = polygon, streams = lines, outlet = outlet, snapped = snap,
       snap_m = displacement, area_km2 = a_new)
}

figure1_map_extent <- function(geometry) {
  b <- sf::st_bbox(geometry)
  dx <- b["xmax"] - b["xmin"]; dy <- b["ymax"] - b["ymin"]
  b <- b + c(-.09*dx, -.09*dy, .09*dx, .09*dy)
  as.numeric(b[c("xmin", "xmax", "ymin", "ymax")])
}

figure1_imagery <- function(cfg, extent, work) {
  if (identical(cfg$imagery_on, FALSE))
    stop("Figure 1a requires colour satellite/RGB imagery. Omit --no-imagery, ",
         "or supply a georeferenced RGB raster with --imagery. No DEM background is used.",
         call. = FALSE)
  if (length(extent) != 4L || any(!is.finite(extent)) ||
      extent[2L] <= extent[1L] || extent[4L] <= extent[3L])
    stop("Invalid extent for Figure 1a imagery")
  if (!is.null(cfg$imagery)) {
    r <- terra::rast(cfg$imagery)
    if (terra::nlyr(r) < 3L || !nzchar(terra::crs(r)))
      stop("--imagery must be a georeferenced RGB raster with at least three bands")
    # Size only the display image; do not change the hydrological DEM/grid.
    w <- extent[2] - extent[1]; h <- extent[4] - extent[3]
    nx <- max(100L, as.integer(round(1800 * w / max(w, h))))
    ny <- max(100L, as.integer(round(1800 * h / max(w, h))))
    template <- terra::rast(terra::ext(extent), ncols = nx, nrows = ny, crs = "EPSG:3005")
    r <- terra::project(r[[1:3]], template, method = "bilinear")
    v <- terra::values(r, mat = TRUE)
    if (any(v > 255, na.rm = TRUE) || any(v < 0, na.rm = TRUE))
      stop("--imagery requires display-ready RGB values in 0..255 (not raw reflectance bands)")
    good <- apply(v, 1L, function(z) all(is.finite(z)))
    if (!any(good)) stop("Local imagery does not cover the watershed map")
    cols <- rep("#FFFFFF", nrow(v))
    cols[good] <- grDevices::rgb(v[good,1], v[good,2], v[good,3], maxColorValue = 255)
    return(list(image = as.raster(matrix(cols, nrow = nrow(r), ncol = ncol(r), byrow = TRUE)),
      extent = as.vector(terra::ext(r)), credit = cfg$imagery_credit,
      source = cfg$imagery, kind = "rgb_imagery",
      title = "Satellite imagery and extracted streams"))
  }

  # https://developers.arcgis.com/rest/services-reference/enterprise/export-map/
  services <- c(
    "https://server.arcgisonline.com/ArcGIS/rest/services/World_Imagery/MapServer",
    "https://services.arcgisonline.com/ArcGIS/rest/services/World_Imagery/MapServer")
  errors <- character()
  w <- extent[2] - extent[1]; h <- extent[4] - extent[3]
  bbox <- paste(format(extent[c(1,3,2,4)], scientific = FALSE,
                       trim = TRUE, digits = 15, decimal.mark = "."), collapse = ",")
  attempt <- 0L

  for (pixels in c(1800L, 1200L)) for (service in services) {
    attempt <- attempt + 1L
    width <- max(100L, as.integer(round(pixels * w / max(w,h))))
    height <- max(100L, as.integer(round(pixels * h / max(w,h))))
    info("Figure 1a: loading colour imagery (attempt ", attempt, "/4)")
    image_file <- tempfile("world_imagery_", tmpdir = work, fileext = ".png")
    result <- tryCatch({
      query <- list(bbox = bbox, bboxSR = "3005", imageSR = "3005",
        size = paste(width, height, sep = ","), format = "png24",
        transparent = "false", f = "json")
      enc <- vapply(query, utils::URLencode, character(1L), reserved = TRUE)
      url <- paste0(service, "/export?", paste(names(query), enc, sep = "=", collapse = "&"))
      response <- figure1_json(url, work)
      if (is.null(response$href) || !nzchar(response$href) || is.null(response$extent))
        stop("Incomplete imagery export: missing image URL or georeferenced extent")
      e <- response$extent
      sr <- e$spatialReference
      epsg <- if (!is.null(sr$latestWkid)) sr$latestWkid else sr$wkid
      if (length(epsg) != 1L || is.na(epsg) || as.integer(epsg) != 3005L)
        stop("Imagery export did not return the requested BC Albers CRS")
      returned_extent <- as.numeric(c(e$xmin, e$xmax, e$ymin, e$ymax))
      if (length(returned_extent) != 4L || any(!is.finite(returned_extent)) ||
          returned_extent[2L] <= returned_extent[1L] || returned_extent[4L] <= returned_extent[3L])
        stop("Imagery export returned an invalid extent")
      href <- sub("^http://", "https://", response$href, ignore.case = TRUE)
      figure1_download(href, image_file)
      image <- png::readPNG(image_file)
      dims <- dim(image)
      if (length(dims) != 3L || dims[3L] < 3L || any(dims[1:2] < 2L) ||
          !all(is.finite(image)))
        stop("Imagery export is not a valid RGB image")
      list(image = image, extent = returned_extent, kind = "rgb_imagery",
           credit = "Esri World Imagery", source = service,
           title = "World Imagery and extracted streams")
    }, error = function(e) {
      errors <<- c(errors, paste0("Attempt ", attempt, ": ", conditionMessage(e)))
      info("  Imagery attempt failed: ", conditionMessage(e))
      NULL
    }, finally = {
      if (file.exists(image_file)) unlink(image_file)
    })
    if (!is.null(result)) return(result)
  }
  stop("Figure 1a colour imagery could not be loaded. No DEM/shaded-relief map was substituted.\n",
       "Retry with an internet connection, or provide --imagery /path/to/RGB_imagery.tif.\n",
       "The existing figures.pdf has not been replaced.\n",
       paste(errors, collapse = "\n"), call. = FALSE)
}

prepare_figure1_map <- function(cfg, work) {
  figure1_wbt(cfg)
  outlet <- figure1_outlet(cfg)
  dem <- figure1_dem(cfg, outlet, work)
  map <- figure1_delineate(cfg, outlet, dem, work)
  map$extent <- figure1_map_extent(map$basin)
  map$imagery <- figure1_imagery(cfg, map$extent, work)
  map$stream_area <- cfg$stream_area_km2
  map$resolution <- cfg$dem_resolution
  map
}

figure1_map_panel <- function(map, imagery = TRUE, tag = "a") {
  # Panel a is always the requested colour imagery; never a DEM/hillshade.
  if (!isTRUE(imagery) || is.null(map$imagery) ||
      !identical(map$imagery$kind, "rgb_imagery"))
    stop("Figure 1a requires colour imagery; a DEM background is not permitted.", call. = FALSE)
  background <- map$imagery
  title <- "Satellite imagery and extracted streams"
  graphics::par(mar = c(2.5, .5, 2.7, .5), pty = "m")
  graphics::plot.new()
  graphics::plot.window(map$extent[1:2], map$extent[3:4], asp = 1, xaxs = "i", yaxs = "i")
  e <- background$extent
  graphics::rasterImage(background$image, e[1], e[3], e[2], e[4], interpolate = TRUE)
  graphics::plot(sf::st_geometry(map$streams), add = TRUE,
    col = "#67c6ff", lwd = .52)
  graphics::plot(map$basin, add = TRUE, col = NA, border = "#ffffff", lwd = 2.5)
  graphics::plot(map$basin, add = TRUE, col = NA, border = "#e24d34", lwd = 1.35)
  xy <- sf::st_coordinates(map$outlet)[1, 1:2]
  graphics::points(xy[1], xy[2], pch = 21, bg = "white", col = "#111111", cex = .9, lwd = 1)
  graphics::title(main = title, cex.main = .86)
  paper_tag(tag)
  graphics::box(col = "#555555")
  u <- graphics::par("usr"); dx <- diff(u[1:2]); dy <- diff(u[3:4])
  options_km <- c(.1,.2,.5,1,2,5,10,20,50,100)
  eligible <- options_km[options_km*1000 < .23*dx]
  km <- if (length(eligible)) max(eligible) else .1
  sx <- u[1]+.05*dx; sy <- u[3]+.06*dy; length_m <- km*1000
  graphics::rect(sx-.012*dx, sy-.025*dy, sx+length_m+.025*dx, sy+.060*dy,
                 col = grDevices::adjustcolor("white", alpha.f = .85), border = NA)
  graphics::segments(sx, sy, sx+length_m, sy, lwd = 3)
  graphics::segments(c(sx,sx+length_m), sy-.008*dy, c(sx,sx+length_m), sy+.008*dy)
  graphics::text(sx+length_m/2, sy+.027*dy, paste(km,"km"), cex = .65)
  centre <- sf::st_sfc(sf::st_point(c(mean(u[1:2]), mean(u[3:4]))), crs=3005)
  lonlat <- sf::st_coordinates(sf::st_transform(centre,4326))[1,1:2]
  north <- sf::st_transform(sf::st_sfc(sf::st_point(lonlat+c(0,.01)),crs=4326),3005)
  v <- sf::st_coordinates(north)[1,1:2] - sf::st_coordinates(centre)[1,1:2]
  v <- v/sqrt(sum(v^2)) * .085*dy
  ax <- u[2]-.07*dx; ay <- u[4]-.14*dy
  graphics::arrows(ax,ay,ax+v[1],ay+v[2],length=.07,lwd=1.4,col="white")
  graphics::arrows(ax,ay,ax+v[1],ay+v[2],length=.07,lwd=.7,col="#111111")
  graphics::text(ax+v[1],ay+v[2]+.025*dy,"N",cex=.70,font=2,
                 col="#111111")
  graphics::legend("topleft",
    legend=c("Delineated watershed", "DEM-derived streams", "Pour point"),
    col=c("#e24d34", "#67c6ff", "#111111"),
    lty=c(1,1,NA), pch=c(NA,NA,21), pt.bg="white",
    lwd=1, cex=.59, bg=grDevices::adjustcolor("white",alpha.f=.88),
    box.lwd=.4, inset=.015, y.intersp=1.03, seg.len=1.3)

}

figure1_hydrograph_panel <- function(vic, tag = "c") {
  key <- vic$figure1_member
  daily <- vic$figure1_daily
  if (is.null(daily)) stop("Figure 1 component data were not prepared")
  check_vic_components(daily, key)
  daily <- daily[order(daily$Date), , drop = FALSE]
  xx <- hydrograph_decimal_year(daily$Date)
  if (any(diff(xx) <= 0)) stop("Figure 1 hydrograph dates are not strictly increasing")
  graphics::par(mar = c(4.4,4.1,3.1,1), pty = "m", mgp = c(2.2,.65,0))
  ylim <- paper_valid_range(c(daily$Flow, daily$RUNOFF, daily$BASEFLOW), pad = .04)
  ylim[1L] <- min(0, ylim[1L]); ylim[2L] <- ylim[2L] + .12 * diff(ylim)
  paper_panel(paste0(key, ": daily unrouted watershed discharge"), range(xx), ylim,
              xlab = "Year", ylab = expression(Flow~(m^3/s)), tag = tag, cex_main = .84)
  graphics::lines(xx, daily$Flow, col = grDevices::adjustcolor("#333333", alpha.f=.55), lwd=.6)
  graphics::lines(xx, daily$RUNOFF, col = grDevices::adjustcolor("#287ac0", alpha.f=.8), lwd=.55)
  graphics::lines(xx, daily$BASEFLOW, col = grDevices::adjustcolor("#26935b", alpha.f=.9), lwd=.6)
  graphics::legend("topleft", legend=c("Total discharge", "Runoff", "Baseflow"),
    col=c("#333333", "#287ac0", "#26935b"), lty=1, lwd=1.6, cex=.75,
    horiz=TRUE, bg="white", box.lwd=.4, inset=.012)
  graphics::box()
  invisible(NULL)
}


figure1_mask_plot_data <- function(mask) {
  lat <- as.numeric(mask$lat); lon <- as.numeric(mask$lon)
  frac <- mask$frac
  if (length(lat) < 2L || length(lon) < 2L ||
      any(!is.finite(c(lat, lon))) || anyDuplicated(lat) || anyDuplicated(lon) ||
      !is.matrix(frac) || !identical(dim(frac), c(length(lat), length(lon))))
    stop("Figure 1b: invalid VIC mask coordinates or latitude-by-longitude dimensions")
  if (any(!is.finite(frac)) || any(frac < 0 | frac > 1))
    stop("Figure 1b: VIC cell coverage fractions must be finite values between 0 and 1")
  iy <- order(lat); ix <- order(lon)
  lat <- lat[iy]; lon <- lon[ix]; frac <- frac[iy, ix, drop = FALSE]
  dx <- stats::median(diff(lon)); dy <- stats::median(diff(lat))
  if (any(abs(diff(lon) - dx) > max(1e-8, dx * 1e-5)) ||
      any(abs(diff(lat) - dy) > max(1e-8, dy * 1e-5)))
    stop("Figure 1b: VIC mask coordinates are not a regular grid")
  list(lat = lat, lon = lon, frac = frac, dx = dx, dy = dy,
       xlim = range(lon) + c(-dx/2, dx/2),
       ylim = range(lat) + c(-dy/2, dy/2))
}

figure1_grid_mask_panel <- function(mask, watershed, outlet = NULL, tag = "a") {
  z <- figure1_mask_plot_data(mask)
  graphics::par(mar = c(4.1, 3.8, 2.7, .6), pty = "m", mgp = c(2.2, .6, 0))
  graphics::plot(NA_real_, xlim = z$xlim, ylim = z$ylim,
    asp = 1 / cos(mean(z$ylim) * pi / 180),
    xaxs = "i", yaxs = "i", xlab = "Longitude", ylab = "Latitude",
    main = "VIC grid: watershed coverage fraction", cex.main = .86,
    cex.lab = .78, cex.axis = .70)
  for (j in seq_along(z$lat)) for (i in seq_along(z$lon)) {
    graphics::rect(z$lon[i] - z$dx/2, z$lat[j] - z$dy/2,
      z$lon[i] + z$dx/2, z$lat[j] + z$dy/2,
      col = grDevices::gray(1 - z$frac[j, i]), border = "#a0a0a0", lwd = .45)
  }
  original <- sf::st_transform(sf::st_geometry(watershed), 4326)
  graphics::plot(original, add = TRUE, col = NA, border = "white", lwd = 2.5)
  graphics::plot(original, add = TRUE, col = NA, border = "#e24d34", lwd = 1.35)
  if (!is.null(outlet)) {
    xy <- sf::st_coordinates(sf::st_transform(outlet, 4326))[1L, 1:2]
    graphics::points(xy[1L], xy[2L], pch = 21, bg = "white", col = "#111111",
                     cex = .85, lwd = 1)
  }
  graphics::legend("topleft", legend = c("0", "0.25", "0.50", "0.75", "1"),
    fill = grDevices::gray(1 - c(0, .25, .5, .75, 1)), border = "#777777",
    title = "Cell fraction", cex = .60, bg = "white", box.lwd = .4,
    inset = .015, y.intersp = 1.1)
  if (!is.null(outlet)) {
    graphics::legend("topright", legend = "Pour point", pch = 21, pt.bg = "white",
      col = "#111111", pt.cex = .9, cex = .60, bg = "white", box.lwd = .4,
      inset = .015)
  }
  graphics::mtext("Cell overlap with Whitebox watershed: white = 0; black = 1",
                  side = 1, line = 3.2, cex = .57)
  graphics::box(col = "#555555")
  paper_tag(tag)
  invisible(NULL)
}

paper_figure_01 <- function(cfg, watershed, vic, map) {
  op <- graphics::par(no.readonly = TRUE)
  graphics::layout(matrix(c(1,2,3,3),nrow=2L,byrow=TRUE),heights=c(1.25,.85))
  on.exit({graphics::layout(1);graphics::par(op)},add=TRUE)
  figure1_map_panel(map, imagery=TRUE, tag="a")
  figure1_grid_mask_panel(vic$figure1_mask, watershed, map$outlet, tag="b")
  figure1_hydrograph_panel(vic)
}

paper_figure_02 <- function(best) {
  op <- graphics::par(no.readonly = TRUE)
  # Central, compact row. Colour ramps live directly in each scatter margin.
  graphics::layout(matrix(c(0,0,0, 1,2,3, 0,0,0), nrow = 3L, byrow = TRUE),
                   widths = c(1.20, 1.20, .27), heights = c(.18, 1, .18))
  on.exit({graphics::layout(1); graphics::par(op)}, add = TRUE)
  dat <- rbind(best$cal, best$test)
  pal <- grDevices::hcl.colors(128L, "Viridis")
  yrs <- range(dat$Year, na.rm = TRUE)
  pc <- paper_year_color(dat$Year, yrs, pal)
  for (metric in c("tau2", "tau4")) {
    graphics::par(mar = c(3.7, 3.85, 2.15, 4.65),
                  mgp = c(2.1, .62, 0), tcl = -.24, pty = "s")
    vals <- c(dat[[paste0(metric, "_P")]], dat[[paste0(metric, "_Q")]])
    xx <- c(dat$tau3_P, dat$tau3_Q)
    paper_panel(if (metric == "tau2") "L-CV vs L-skewness (observed)" else
                  "L-kurtosis vs L-skewness (observed)",
      paper_valid_range(xx, pad = .10), paper_valid_range(vals, pad = .10),
      xlab = "L-skewness (tau3)",
      ylab = if (metric == "tau2") "L-CV (tau2)" else "L-kurtosis (tau4)",
      tag = if (metric == "tau2") "a" else "b", cex_main = .82)
    graphics::box()
    graphics::points(dat$tau3_Q, dat[[paste0(metric, "_Q")]], pch = 21,
                     bg = pc, col = "#283039", lwd = .35, cex = 1.03)
    graphics::points(dat$tau3_P, dat[[paste0(metric, "_P")]], pch = 22,
                     bg = pc, col = "#283039", lwd = .35, cex = .98)
    paper_margin_year_ramp(dat$Year, pal, cex = .53)
  }
  graphics::par(mar = c(.2,.1,.2,.1), pty = "m")
  graphics::plot.new()
  graphics::plot.window(xlim = c(0,1), ylim = c(0,1))
  graphics::points(c(.10,.10), c(.54,.44), pch = c(21,22),
                   bg = c("#6d6d6d","#6d6d6d"), col = "#333333", cex = 1.0)
  graphics::text(.24, c(.54,.44), c("Observed Q","Observed P"),
                 adj = c(0,.5), cex = .74)
}


paper_figure_03 <- function(grid, best) {

  op <- graphics::par(no.readonly = TRUE)
  graphics::layout(matrix(c(1,4, 2,4, 3,4, 5,5), nrow=4L, byrow=TRUE),
                   widths=c(1,.085), heights=c(1,1,1,.20))
  on.exit({graphics::layout(1); graphics::par(op)}, add=TRUE)
  pal <- grDevices::hcl.colors(128L, "Viridis")
  errors <- grid$MAPE[is.finite(grid$MAPE)]
  if (!length(errors)) stop("Figure 3: no finite MAPE results")
  cap <- as.numeric(stats::quantile(errors, .95, names=FALSE))
  if (!is.finite(cap) || cap <= 0) cap <- max(1, max(errors))
  xx <- sort(unique(grid$Split)); yy <- sort(unique(grid$Window))
  nx <- length(xx); ny <- length(yy)
  xb <- seq_len(nx+1L)-.5; yb <- seq_len(ny+1L)-.5
  for (metric in 2:4) {
    d <- grid[grid$Tau == metric, , drop=FALSE]
    if (!nrow(d)) stop("Figure 3: missing MAPE surface for tau", metric)
    if (anyDuplicated(paste(d$Split, d$Window)))
      stop("Figure 3: duplicate calibration/window combinations")
    z <- matrix(NA_real_, nrow=nx, ncol=ny)
    z[cbind(match(d$Split,xx), match(d$Window,yy))] <- d$MAPE
    graphics::par(mar=c(if(metric==4L) 3.2 else 1.1, 3.9, 2.05, .35),
                  mgp=c(2.15,.55,0), tcl=-.23, pty="m", cex=1)
    graphics::image(xb, yb, pmin(z,cap), col=pal, zlim=c(0,cap),
      xlim=range(xb), ylim=range(yb), asp=NA, useRaster=TRUE,
      axes=FALSE, xaxs="i", yaxs="i",
      xlab=if(metric==4L) "Calibration fraction" else "", ylab="Window size (years)",
      main=paste0("tau",metric," - test MAPE (%)"), cex.main=.9, cex.lab=.85)
    graphics::axis(1, at=seq_along(xx),
      labels=if(metric==4L) sprintf("%.2f",xx) else FALSE, cex.axis=.8)
    graphics::axis(2, at=seq_along(yy), labels=yy, las=1, cex.axis=.8)
    graphics::box(); paper_tag(letters[metric-1L])
    j <- which.min(d$MAPE)
    graphics::points(match(d$Split[j],xx), match(d$Window[j],yy),
                     pch=1, cex=1.35, lwd=1.35)
    bx <- match(best$split,xx); by <- match(best$win,yy)
    if (!anyNA(c(bx,by))) graphics::points(bx,by,pch=23,
      bg="#ffd166",col="#181818",cex=1.05,lwd=1)
  }
  graphics::par(cex=1)
  paper_vertical_ramp(c(0,cap),pal,title="MAPE (%)",y_bottom=.06,y_top=.94,
                       cex_tick=.72,cex_title=.75)
  graphics::par(mar=c(.03,.15,.02,.15),pty="m",cex=1)
  graphics::plot.new(); graphics::plot.window(c(0,1),c(0,1),xaxs="i",yaxs="i")
  graphics::text(.01,.55,sprintf("Overall optimum: w = %d; s = %.2f; MAPE = %.2f%%",
    best$win,best$split,best$AvgMAPE),adj=c(0,.5),cex=.8,font=2)
  graphics::points(.52,.55,pch=1,cex=1.15,lwd=1.2)
  graphics::text(.54,.55,"Ratio minimum",adj=c(0,.5),cex=.75)
  graphics::points(.69,.55,pch=23,bg="#ffd166",col="#181818",cex=1.05)
  graphics::text(.71,.55,"Overall optimum",adj=c(0,.5),cex=.75)
  graphics::text(.99,.55,sprintf("Colour cap: %.0f%%",cap),adj=c(1,.5),cex=.7)
  invisible(NULL)
}

paper_figure_04 <- function(best, rolling, blends, P) {
  op <- graphics::par(no.readonly = TRUE)
  graphics::layout(matrix(c(1,2,7,3,4,7,5,6,7), nrow = 3L, byrow = TRUE), widths = c(1, 1, .56))
  on.exit({graphics::layout(1); graphics::par(op)}, add = TRUE)
  obs_end <- rolling$transition_year
  model_start <- max(as.integer(names(P))) + 1L
  model_keys <- names(blends)[!startsWith(names(blends), "Ensemble")]
  bridge <- if (length(model_keys)) blends[[model_keys[1L]]] else NULL
  taucols <- c(`2` = "#3267b0", `3` = "#b04441", `4` = "#328d66")
  for (k in 2:4) {
    qname <- paste0("tau", k, "_Q"); pname <- paste0("tau", k, "_pred"); v <- paste0("tau", k)
    available <- c(best$cal[[qname]], best$cal[[pname]], best$test[[qname]], best$test[[pname]], unlist(lapply(blends, function(x) x[[v]])))
    ylim <- paper_valid_range(available, pad = .14)
    cc <- taucols[as.character(k)]
    graphics::par(mar = c(if (k == 4L) 4.05 else 2.05, 3.75, 2.0, .55),
                  mgp = c(2.08,.56,0), tcl = -.24, pty = "m")
    paper_panel(paste0("tau", k, " - Calibration"), range(best$cal$Year), ylim,
                xlab = if (k == 4L) "Window-end year" else "", ylab = paste0("tau", k),
                tag = letters[(k - 2L) * 2L + 1L], cex_main = .82)
    graphics::lines(best$cal$Year, best$cal[[qname]], col = "#242424", lwd = 1.7)
    graphics::lines(best$cal$Year, best$cal[[pname]], col = cc, lty = 2, lwd = 1.35)

    graphics::par(mar = c(if (k == 4L) 4.05 else 2.05, 3.75, 2.0, .55),
                  mgp = c(2.08,.56,0), tcl = -.24, pty = "m")
    xmax <- max(unlist(lapply(blends, function(z) z$Year)))
    paper_panel(paste0("tau", k, " - Test & Future"), c(min(best$test$Year), xmax), ylim,
                xlab = if (k == 4L) "Window-end year" else "", ylab = paste0("tau", k),
                tag = letters[(k - 2L) * 2L + 2L], cex_main = .82)
    graphics::lines(best$test$Year, best$test[[qname]], lwd = 1.5, col = "#303030")
    graphics::lines(best$test$Year, best$test[[pname]], lty = 2, lwd = 1.25, col = cc)
    if (!is.null(bridge)) {
      b <- bridge[bridge$Year > obs_end & bridge$Year < model_start, , drop = FALSE]
      if (nrow(b)) graphics::lines(b$Year, b[[v]], col = cc, lty = 3, lwd = 1.35)
    }
    for (lab in model_keys) {
      d <- blends[[lab]]; d <- d[d$Year >= model_start, , drop = FALSE]
      if (nrow(d)) graphics::lines(d$Year, d[[v]], col = grDevices::adjustcolor(paper_member_colors(lab), alpha.f = .60), lwd = .72)
    }
    for (rcp in c("45", "85")) {
      d <- blends[[paste0("Ensemble", rcp)]]
      if (!is.null(d)) {
        d <- d[d$Year >= model_start, , drop = FALSE]
        graphics::lines(d$Year, d[[v]], col = if (rcp == "45") "black" else "#777777", lwd = 2.05, lty = if (rcp == "45") 1 else 2)
      }
    }
    graphics::abline(v = c(obs_end, model_start), lty = 3, col = "#8a8a8a")
  }
  graphics::par(mar = c(1.4, .2, 1.6, .2))
  graphics::plot.new()
  legend_labels <- c("Obs Q", "Pred (Q<-P)", "Observed-P bridge", model_keys, "Ensemble45", "Ensemble85")
  legend_cols <- c("#303030", "#3267b0", "#3267b0", sapply(model_keys, paper_member_colors), "black", "#777777")
  legend_lty  <- c(1, 2, 3, rep(1, length(model_keys)), 1, 2)
  legend_lwd  <- c(1.6, 1.2, 1.2, rep(.9, length(model_keys)), 2.0, 2.0)
  graphics::legend("topleft", legend = legend_labels, col = legend_cols, lty = legend_lty,
                   lwd = legend_lwd, bty = "n", cex = .57, y.intersp = 1.0, x.intersp = .6)
}

paper_figure_05 <- function(rolling, blends, best) {
  op <- graphics::par(no.readonly = TRUE)
  graphics::layout(matrix(c(1,2,5,3,4,5), nrow = 2, byrow = TRUE), widths = c(1, 1, .56))
  on.exit({graphics::layout(1); graphics::par(op)}, add = TRUE)
  hist <- rolling$observed; obs_end <- rolling$transition_year
  pred <- rbind(best$cal, best$test)
  L1 <- hist$L1[match(pred$Year, hist$Year)]
  p2 <- pred$tau2_pred * L1; p3 <- pred$tau3_pred * p2; p4 <- pred$tau4_pred * p2
  members <- names(blends)[!startsWith(names(blends), "Ensemble")]
  for (k in 1:4) {
    graphics::par(mar = c(if (k > 2) 4.0 else 2.0, 3.7, 2.15, .55),
                  mgp = c(2.08,.56,0), tcl = -.24, pty = "m")
    v <- paste0("L", k)
    ylim <- paper_valid_range(c(hist[[v]], unlist(lapply(blends, function(z) z[[v]]))), pad = .08)
    xx <- c(hist$Year, unlist(lapply(blends, function(z) z$Year)))
    paper_panel(v, range(xx), ylim, xlab = if (k > 2) "Window-end year" else "", ylab = paste0(v, " (m3 s^-1)"),
                tag = letters[k], cex_main = .88)
    for (lab in members) {
      d <- blends[[lab]]; d <- d[d$Year > obs_end, , drop = FALSE]
      if (nrow(d)) graphics::lines(d$Year, d[[v]], col = grDevices::adjustcolor(paper_member_colors(lab), alpha.f = .56), lwd = .85)
    }
    if (k >= 2L) graphics::lines(pred$Year, switch(as.character(k), `2` = p2, `3` = p3, `4` = p4), col = "#8b8b8b", lty = 2, lwd = 1.3)
    graphics::lines(hist$Year, hist[[v]], col = "black", lwd = 2.2)
    for (rcp in c("45", "85")) {
      d <- blends[[paste0("Ensemble", rcp)]]
      if (!is.null(d)) {
        d <- d[d$Year > obs_end, , drop = FALSE]
        graphics::lines(d$Year, d[[v]], lwd = 2.1, lty = 2, col = if (rcp == "45") "#2ca25f" else "#d73f3f")
      }
    }
    graphics::abline(v = obs_end, lty = 3, col = "#888888")
  }
  graphics::par(mar = c(1.4, .2, 1.6, .2))
  graphics::plot.new()
  legend_labels <- c(members, "Ensemble45", "Ensemble85", "Obs rolling", "Pred (Q<-P)")
  legend_cols <- c(sapply(members, paper_member_colors), "#2ca25f", "#d73f3f", "black", "#8b8b8b")
  legend_lty  <- c(rep(1, length(members)), 2, 2, 1, 2)
  legend_lwd  <- c(rep(.95, length(members)), 2.0, 2.0, 2.0, 1.3)
  graphics::legend("topleft", legend = legend_labels, col = legend_cols, lty = legend_lty,
                   lwd = legend_lwd, bty = "n", cex = .56, y.intersp = .98, x.intersp = .6)
}


paper_figure_06 <- function(best, rolling, blends, curves,
                            representative_winners, representative_lmoments) {
  dat <- rbind(best$cal, best$test)
  op <- graphics::par(no.readonly = TRUE)
  graphics::layout(matrix(c(1, 2, 3, 4, 4, 5), nrow = 2L, byrow = TRUE),
                   widths = c(1.18, 1.18, .88), heights = c(1, .31))
  graphics::par(omi = c(.80, .10, .80, .10), cex = 1, ps = 12)
  on.exit({graphics::layout(1); graphics::par(op)}, add = TRUE)
  member_keys <- names(blends)[!startsWith(names(blends), "Ensemble")]
  yy <- as.numeric(c(dat$Year, representative_lmoments$Year,
    unlist(lapply(blends[member_keys], function(z) z$Year))))
  pal <- grDevices::hcl.colors(128L, "Viridis")
  years <- range(yy[is.finite(yy)])
  yc <- function(x) paper_year_color(x, years, pal)
  for (metric in c("tau2", "tau4")) {
    graphics::par(cex = 1, mai = c(.62, .65, .48, .83), pty = "m",
                  mgp = c(2.05, .58, 0), tcl = -.23, xpd = FALSE)
    xvals <- c(dat$tau3_Q, dat$tau3_pred,
      unlist(lapply(blends[member_keys], function(z) z$tau3)),
      representative_lmoments$tau3)
    yvals <- c(dat[[paste0(metric, "_Q")]], dat[[paste0(metric, "_pred")]],
      unlist(lapply(blends[member_keys], function(z) z[[metric]])),
      representative_lmoments[[metric]])
    paper_panel(if (metric == "tau2") "L-CV versus L-skewness" else
                  "L-kurtosis versus L-skewness",
      paper_valid_range(xvals, pad = .10), paper_valid_range(yvals, pad = .10),
      xlab = "L-skewness (tau3)",
      ylab = if (metric == "tau2") "L-CV (tau2)" else "L-kurtosis (tau4)",
      tag = if (metric == "tau2") "a" else "b", cex_main = .90)
    if (metric == "tau4") for (fam in names(DISTRIBUTION_COLORS)) {
      keep <- is.finite(curves$tau3) & is.finite(curves[[fam]])
      if (sum(keep) > 1L) graphics::lines(curves$tau3[keep], curves[[fam]][keep],
        col = grDevices::adjustcolor(DISTRIBUTION_COLORS[[fam]], alpha.f = .84),
        lwd = 1.1, lty = 3)
    }
    for (label in member_keys) {
      z <- blends[[label]]
      z <- z[z$Year > rolling$transition_year, , drop = FALSE]
      ok <- is.finite(z$tau3) & is.finite(z[[metric]])
      if (any(ok)) graphics::points(z$tau3[ok], z[[metric]][ok], pch = 16,
        cex = .47, col = grDevices::adjustcolor(yc(z$Year[ok]), alpha.f = .24))
    }
    for (variant in c("Q", "pred")) {
      x <- if (variant == "Q") dat$tau3_Q else dat$tau3_pred
      y <- dat[[paste0(metric, "_", variant)]]
      ok <- is.finite(x) & is.finite(y)
      if (any(ok)) graphics::points(x[ok], y[ok],
        pch = if (variant == "Q") 21 else 24, bg = yc(dat$Year[ok]),
        col = "#273039", cex = .88, lwd = .6)
    }
    for (rcp in c("45", "85")) {
      z <- representative_lmoments[
        representative_lmoments$Label == paste0("Ensemble", rcp), , drop = FALSE]
      ok <- is.finite(z$tau3) & is.finite(z[[metric]])
      if (any(ok)) graphics::points(z$tau3[ok], z[[metric]][ok],
        pch = if (rcp == "45") 21 else 22, bg = yc(z$Year[ok]),
        col = if (rcp == "45") "#151c28" else "#777777", cex = 1.08, lwd = 1.1)
    }
    paper_margin_year_ramp(years, pal, cex = .80)
  }
  graphics::par(cex = 1, mai = c(.62, .55, .48, .16), pty = "m",
                mgp = c(2.05, .58, 0), tcl = -.23, xpd = FALSE)
  fam <- names(DISTRIBUTION_COLORS)
  counts <- family_selection_counts_ensemble(representative_winners, fam)
  frequency <- sweep(counts, 2L, pmax(colSums(counts), 1L), "/") * 100
  bar_colours <- c("#3577b6", "#252525", "#9b9b9b")
  graphics::barplot(t(frequency)[, length(fam):1L, drop = FALSE],
    horiz = TRUE, beside = TRUE, names.arg = rev(fam), las = 1,
    col = bar_colours, border = NA,
    main = "Closest PD of\nensemble-mean L-moments", xlab = "Years selected (%)",
    xlim = c(0, 100), cex.main = .90, cex.names = .90, cex.axis = .85,
    cex.lab = .95)
  graphics::box(); paper_tag("c")
  graphics::par(cex = 1, mai = c(0, .25, 0, .12), pty = "m", xpd = FALSE)
  graphics::plot.new()
  graphics::plot.window(c(0, 1), c(0, 1), xaxs = "i", yaxs = "i")
  labels <- c("Observed flow", "Precipitation-scaled", "Individual GCMs",
              "Mean L-moments RCP 4.5", "Mean L-moments RCP 8.5")
  xx <- c(.035, .035, .035, .54, .54)
  yy <- c(.87, .64, .41, .87, .64)
  graphics::points(xx, yy, pch = c(21, 24, 16, 21, 22), cex = 1.35,
    col = c("#273039", "#273039", "#73a5a5", "#151c28", "#777777"),
    bg = c("#bbbbbb", "#bbbbbb", "#73a5a5", "#bbbbbb", "#bbbbbb"), lwd = 1.1)
  graphics::text(xx + .035, yy, labels, adj = c(0, .5), cex = 1.20)
  for (j in seq_along(fam)) {
    x <- .025 + (j - 1L) * .198
    graphics::segments(x, .15, x + .048, .15,
      col = DISTRIBUTION_COLORS[[fam[j]]], lty = 3, lwd = 1.8)
    graphics::text(x + .059, .15, fam[j], adj = c(0, .5), cex = 1.20)
  }
  graphics::par(cex = 1, mai = c(0, .40, 0, .08), pty = "m", xpd = FALSE)
  graphics::plot.new()
  graphics::plot.window(c(0, 1), c(0, 1), xaxs = "i", yaxs = "i")
  yy <- c(.87, .64, .41)
  graphics::rect(.025, yy - .045, .10, yy + .045,
    col = bar_colours, border = NA)
  graphics::text(.15, yy, c("Observed", "RCP 4.5", "RCP 8.5"),
    adj = c(0, .5), cex = 1.20)
  invisible(NULL)
}


figure7_pool_summary <- function(items, weights=NULL) {
  if (!length(items)) return(NULL)
  if (is.null(weights)) weights <- rep(1,length(items))
  if (length(weights)!=length(items) || any(!is.finite(weights)) || any(weights<0))
    stop("Figure 7: invalid CDF-mixture weights")
  keep <- !vapply(items,is.null,logical(1L)) & weights>0
  items <- items[keep]; weights <- weights[keep]
  if (!length(items)) return(NULL)
  weights <- as.numeric(weights/sum(weights))
  cdf <- function(x) {
    p <- vapply(items,function(z) safe_cdf(x,z$para),numeric(1L))
    if (any(!is.finite(p))) stop("Figure 7: nonfinite component CDF")
    sum(weights*p)
  }
  quantile <- function(p) {
    q <- vapply(items,function(z) safe_quantiles(z$para,p)[1L],numeric(1L))
    if (any(!is.finite(q))) stop("Figure 7: nonfinite component quantile")
    lo <- min(q); hi <- max(q)
    if (length(q)==1L || abs(hi-lo)<=1e-12*max(1,abs(lo),abs(hi))) return(lo)
    f <- function(x) cdf(x)-p
    flo <- f(lo); fhi <- f(hi)
    if (abs(flo)<1e-10) return(lo)
    if (abs(fhi)<1e-10) return(hi)
    if (flo>0 || fhi<0) stop("Figure 7: mixture quantile could not be bracketed")
    out <- stats::uniroot(f,c(lo,hi),tol=1e-9*max(1,hi-lo))$root
    if (abs(cdf(out)-p)>1e-6) stop("Figure 7: mixture CDF inversion check failed")
    out
  }
  qs <- vapply(c(.05,.5,.95),quantile,numeric(1L))
  means <- vapply(items,function(z) as.numeric(z$mean),numeric(1L))
  if (any(!is.finite(means)) || is.unsorted(qs)) stop("Figure 7: invalid pooled summary")
  data.frame(mean=sum(weights*means),p05=qs[1L],median=qs[2L],p95=qs[3L],
             N_components=length(items))
}

figure7_pooled_flows <- function(fits, blends, cfg, transition_year) {
  components <- fits$components
  component <- function(label,year,family)
    component_for(components,label,year,family)
  stack <- function(rows) {
    rows <- Filter(Negate(is.null),rows)
    if (!length(rows)) return(NULL)
    ans <- do.call(rbind,rows); rownames(ans) <- NULL; ans
  }
  fixed <- list(); all <- list()
  obs_years <- sort(unique(fits$params$Year[
    fits$params$Label=="OBS" & fits$params$Year<=transition_year]))
  all$OBS <- stack(lapply(obs_years,function(y) {
    items <- lapply(cfg$dists,function(f) component("OBS",y,f))
    z <- figure7_pool_summary(items)
    if (is.null(z)) return(NULL)
    data.frame(Year=y,z,N_members=1L)
  }))
  if (is.null(all$OBS)) stop("Figure 7: no observed all-family pool")
  for (rcp in c("45","85")) {
    label <- paste0("Ensemble",rcp)
    members <- names(blends)[grepl(paste0("rcp",rcp),names(blends),ignore.case=TRUE) &
                               !startsWith(names(blends),"Ensemble")]
    if (!length(members)) next
    years <- sort(unique(unlist(lapply(blends[members],function(z)
      z$Year[z$Year>transition_year]))))
    for (family in cfg$dists) {
      fixed[[paste(label,family,sep="|")]] <- stack(lapply(years,function(y) {
        items <- lapply(members,function(m) component(m,y,family))
        z <- figure7_pool_summary(items)
        if (is.null(z)) return(NULL)
        data.frame(Year=y,z,N_members=sum(!vapply(items,is.null,logical(1L))))
      }))
    }
    all[[label]] <- stack(lapply(years,function(y) {
      member_fits <- lapply(members,function(m)
        Filter(Negate(is.null),lapply(cfg$dists,function(f) component(m,y,f))))
      member_fits <- Filter(function(z) length(z)>0L,member_fits)
      if (!length(member_fits)) return(NULL)
      items <- do.call(c,member_fits)
      # A member with fewer valid families still receives 1/M of total weight.
      weights <- unlist(lapply(member_fits,function(z)
        rep(1/(length(member_fits)*length(z)),length(z))),use.names=FALSE)
      z <- figure7_pool_summary(items,weights)
      data.frame(Year=y,z,N_members=length(member_fits))
    }))
    if (is.null(all[[label]])) stop("Figure 7: no all-family pool for RCP ",rcp)
    fewer <- all[[label]]$N_members<length(members)
    if (any(fewer)) warn("Figure 7 RCP",rcp,": ",sum(fewer),
      " years use fewer than ",length(members)," valid members")
  }
  list(fixed=fixed,all=all)
}

paper_figure_07 <- function(fits, pools, transition_year, cfg) {
  op <- graphics::par(no.readonly=TRUE)

  graphics::layout(matrix(c(1,2,3,4,5,6,7,7),nrow=4L,byrow=TRUE),
                   heights=c(1,1,1,.40))
  on.exit({graphics::layout(1);graphics::par(op)},add=TRUE)
  keys <- names(fits$records)
  panels <- c(cfg$dists,"ALL_FAMILIES")
  models <- c("ACCESS1-0","CCSM4","CNRM-CM5","CanESM2","HadGEM2-ES","MPI-ESM-LR")
  for (i in seq_along(panels)) {
    family <- panels[i]; is_all <- identical(family,"ALL_FAMILIES")
    graphics::par(mar=c(if(i>=5L) 3.05 else 1.20,3.9,2.0,.65),
                  mgp=c(2.05,.55,0),tcl=-.23,pty="m",cex=1)
    obs <- if(is_all) pools$all$OBS else fits$records[[paste0("OBS|",family)]]
    d45 <- if(is_all) pools$all$Ensemble45 else pools$fixed[[paste0("Ensemble45|",family)]]
    d85 <- if(is_all) pools$all$Ensemble85 else pools$fixed[[paste0("Ensemble85|",family)]]
    member_keys <- if(is_all) character() else keys[
      endsWith(keys,paste0("|",family)) & grepl("_rcp(45|85)",keys,ignore.case=TRUE) &
      !grepl("Ensemble",keys)]
    member_frames <- lapply(member_keys,function(k) {
      z <- fits$records[[k]]; z[z$Year>transition_year,,drop=FALSE]
    })
    frames <- Filter(function(z) !is.null(z) && nrow(z)>0L,
                     c(list(obs,d45,d85),member_frames))
    if(!length(frames)) stop("Figure 7: no data for ",family)
    bounds <- unlist(lapply(frames,function(d) c(d$p05,d$p95)))
    ylim <- paper_valid_range(bounds,c(0,10),pad=.045)
    ylim[1L] <- max(0,ylim[1L])
    years <- unlist(lapply(frames,function(d) d$Year))
    xlim <- range(years)+c(-.5,.5)
    paper_panel(if(is_all) "All-family CDF pool" else family,xlim,ylim,
      xlab=if(i>=5L) "Window-end year" else "",ylab=expression(Flow~(m^3/s)),
      tag=letters[i],cex_main=.93,xaxt=if(i>=5L) "s" else "n")
    # Same neutral observed-period display in every panel; no closest-family colours.
    if(!is.null(obs) && nrow(obs)) {
      obs <- obs[obs$Year<=transition_year,,drop=FALSE]
      add_band(obs,"#737373",.22)
      graphics::lines(obs$Year,obs$mean,col="#292929",lwd=1.6)
      graphics::lines(obs$Year,obs$median,col="#292929",lwd=1.1,lty=2)
    }
    for(k in member_keys) {
      d <- fits$records[[k]]; d <- d[d$Year>transition_year,,drop=FALSE]
      if(nrow(d)<2L) next
      col <- paper_member_colors(sub("\\|.*$","",k))
      add_band(d,col,.10)
      graphics::lines(d$Year,d$mean,col=grDevices::adjustcolor(col,alpha.f=.60),lwd=.75)
    }
    for(rcp in c("45","85")) {
      d <- if(rcp=="45") d45 else d85
      if(is.null(d) || !nrow(d)) next
      d <- d[d$Year>transition_year,,drop=FALSE]
      col <- SCENARIO_COLORS[rcp]
      add_band(d,col,if(is_all) .18 else .15)
      graphics::lines(d$Year,d$mean,col=col,lwd=2.1)
      graphics::lines(d$Year,d$median,col=col,lwd=1.4,lty=2)
    }
    graphics::abline(v=transition_year+.5,col="#7b8289",lty=3,lwd=.8)
  }

  graphics::par(mar=c(0,.15,0,.15),pty="m",cex=1)
  graphics::plot.new(); graphics::plot.window(c(0,1),c(0,1),xaxs="i",yaxs="i")
  draw_key <- function(column,y,label,col,lty=1,lwd=1.4) {
    x <- (column-1)/6+.008
    graphics::segments(x,y,x+.022,y,col=col,lty=lty,lwd=lwd)
    graphics::text(x+.028,y,label,adj=c(0,.5),cex=.65)
  }
  for(j in seq_along(models)) {
    draw_key(j,.82,paste(models[j],"4.5"),paper_member_colors(paste0(models[j],"_rcp45")))
    draw_key(j,.50,paste(models[j],"8.5"),paper_member_colors(paste0(models[j],"_rcp85")))
  }
  labels <- c("Observed","Pooled RCP 4.5","Pooled RCP 8.5","Mean","Median","5-95% interval")
  cols <- c("#292929",SCENARIO_COLORS["45"],SCENARIO_COLORS["85"],"#222222","#222222","#999999")
  for(j in seq_along(labels)) draw_key(j,.17,labels[j],cols[j],
    lty=if(j==5L) 2 else 1,lwd=if(j==6L) 5 else 1.8)
  invisible(NULL)
}


paper_figure_08 <- function(tab, windows, cfg, transition_year) {
  op <- graphics::par(no.readonly = TRUE)
  layout_mat <- matrix(c(1,2,3,16, 4,5,6,16, 7,8,9,16, 10,11,12,16, 13,14,15,16),
                       nrow = 5, byrow = TRUE)
  graphics::layout(layout_mat, widths = c(1,1,1,.53))
  on.exit({graphics::layout(1); graphics::par(op)}, add = TRUE)
  windows <- sort(unique(windows))
  win_colors <- stats::setNames(grDevices::hcl.colors(length(windows), "Dark 3"), as.character(windows))
  all_years <- range(tab$Year, na.rm = TRUE)
  i <- 0L
  for (family in cfg$dists) for (parameter in c("Location", "Scale", "Shape")) {
    i <- i + 1L
    graphics::par(mar = c(if (i >= 13L) 3.15 else 1.9, 2.9, 1.85, .4),
                  mgp = c(1.65,.47,0), tcl = -.20)
    sub <- tab[tab$Distribution == family, , drop = FALSE]
    title <- if (i <= 3L) parameter else ""
    paper_panel(title, all_years, paper_valid_range(sub[[parameter]], pad = .08),
                xlab = if (i >= 13L) "Window-end year" else "",
                ylab = if ((i-1L) %% 3L == 0L) family else "",
                tag = letters[i], cex_main = .72)
    for (w in windows) for (rcp in c("45", "85")) {
      d <- sub[sub$Window == w & sub$Scenario == paste0("RCP", rcp), , drop = FALSE]
      if (nrow(d)) graphics::lines(d$Year, d[[parameter]],
              col = win_colors[as.character(w)], lty = if (rcp == "45") 1 else 2,
              lwd = .85)
    }
    graphics::abline(v = transition_year, col = "#999999", lty = 3)
  }
  graphics::par(mar = c(2, .2, 2, .2))
  paper_legend_page(c(paste("Win", windows), "RCP 4.5 (solid)", "RCP 8.5 (dashed)"),
                    c(unname(win_colors), "black", "black"),
                    lty = c(rep(1, length(windows)), 1, 2), lwd = 1.7,
                    cex = .8, title = "Window-size sensitivity")
}


paper_figure_09 <- function(low_winners) {
  op <- graphics::par(no.readonly = TRUE)
  graphics::layout(matrix(c(1, 3, 2, 3), nrow = 2L, byrow = TRUE), widths = c(1, .20))
  on.exit({graphics::layout(1); graphics::par(op)}, add = TRUE)
  fam <- names(DISTRIBUTION_COLORS)
  ii <- 0L
  for (n in c("1", "7")) {
    ii <- ii + 1L
    graphics::par(mar = c(4.1, 4.5, 2.35, 1.0), pty = "m")
    winners <- low_winners[[n]]
    mat <- family_selection_counts_ensemble(winners, fam)
    freq <- sweep(mat, 2L, pmax(colSums(mat), 1L), "/") * 100
    graphics::barplot(t(freq)[, nrow(freq):1L, drop = FALSE],
      horiz = TRUE, beside = TRUE, names.arg = rev(fam), las = 1,
      col = c("#2f73b4", "#242424", "#8f8f8f"), border = "#444444",
      main = paste("Closest to mean L-moments - September", n, "day low flow"),
      xlab = "Selection frequency (%)", xlim = c(0, 100),
      cex.main = .86, cex.names = .80)
    graphics::box(); paper_tag(if (n == "1") "a" else "b")
  }
  graphics::par(mar = c(1, .5, 1.5, .5))
  graphics::plot.new()
  graphics::legend("topleft", c("Obs Q", "Ensemble RCP 4.5", "Ensemble RCP 8.5"),
                   fill = c("#2f73b4", "#242424", "#8f8f8f"), cex = .82, bty = "n",
                   title = "Legend")
}


paper_family_ribbon <- function(d) {
  if (is.null(d) || !nrow(d)) return(invisible(NULL))
  d <- d[order(d$Year),,drop=FALSE]
  ok <- is.finite(d$Year) & is.finite(d$p05) & is.finite(d$p95) &
    is.finite(d$mean) & is.finite(d$median) &
    as.character(d$Distribution) %in% names(DISTRIBUTION_COLORS)
  d <- d[ok,,drop=FALSE]
  if (!nrow(d)) return(invisible(NULL))
  fam <- as.character(d$Distribution)
  n <- nrow(d)
  groups <- cumsum(c(TRUE, diff(d$Year)!=1L | fam[-1L]!=fam[-n]))
  for (ii in split(seq_len(n),groups)) {
    a <- ii[1L]; b <- tail(ii,1L)
    left <- a>1L && d$Year[a]-d$Year[a-1L]==1L
    right <- b<n && d$Year[b+1L]-d$Year[b]==1L
    xx <- c(d$Year[a]-.5,d$Year[ii],d$Year[b]+.5)
    bounds <- function(v) c(
      if(left) mean(d[[v]][c(a-1L,a)]) else d[[v]][a],
      d[[v]][ii],
      if(right) mean(d[[v]][c(b,b+1L)]) else d[[v]][b])
    low <- bounds("p05"); high <- bounds("p95")
    cc <- unname(DISTRIBUTION_COLORS[fam[a]])
    graphics::polygon(c(xx,rev(xx)),c(low,rev(high)),
      col=grDevices::adjustcolor(cc,alpha.f=.23),border=NA)
    graphics::lines(xx,bounds("mean"),col=cc,lwd=2.1,lty=1)
    graphics::lines(xx,bounds("median"),col=cc,lwd=1.45,lty=2)
  }
  invisible(NULL)
}

paper_verify_figure10_families <- function(d, winners, label) {
  if (is.null(d) || !nrow(d)) stop("Figure 10: no fitted PD rows for ", label)
  if (is.null(winners) || !nrow(winners))
    stop("Figure 10: no closest-family selections for ", label)
  if (anyDuplicated(d$Year) || anyDuplicated(winners$Year))
    stop("Figure 10: duplicate fitted years in ", label)
  j <- match(d$Year, winners$Year)
  if (anyNA(j) || any(as.character(d$Distribution) !=
                      as.character(winners$Distribution[j])))
    stop("Figure 10: fitted-PD family / colour mismatch for ", label)
  if (any(!as.character(d$Distribution) %in% names(DISTRIBUTION_COLORS)))
    stop("Figure 10: unmapped fitted-PD family for ", label)
  if (any(!is.finite(as.matrix(d[, c("mean", "median", "p05", "p95")]))))
    stop("Figure 10: nonfinite fitted-PD quantiles in ", label)
  if (any(d$p05 > d$median | d$median > d$p95))
    stop("Figure 10: unordered fitted-PD quantiles in ", label)
  invisible(TRUE)
}

paper_figure_10 <- function(representative, transition_year, representative_winners) {
  op <- graphics::par(no.readonly=TRUE)
  graphics::layout(matrix(c(1,3,2,3),nrow=2L,byrow=TRUE),widths=c(1,.25))
  on.exit({graphics::layout(1);graphics::par(op)},add=TRUE)
  obs <- representative$OBS
  if (is.null(obs) || !nrow(obs))
    stop("Figure 10 needs the observed selected-family PD trajectory")
  obs <- obs[obs$Year <= transition_year, , drop = FALSE]
  paper_verify_figure10_families(obs, representative_winners$OBS, "OBS")
  available <- Filter(Negate(is.null),
    list(obs,representative$Ensemble45,representative$Ensemble85))
  if (!length(available)) stop("Figure 10: no mean-L-moment fitted distributions")
  yrange <- range(unlist(lapply(available,function(z)z$Year)))+c(-.5,.5)
  ylim <- paper_valid_range(unlist(lapply(available,function(z)c(z$p05,z$p95))),pad=.06)
  for(i in 1:2) {
    rcp <- c("45","85")[i]
    graphics::par(mar=c(3.7,4.25,2.5,.8),mgp=c(2.1,.60,0),tcl=-.22,pty="m")
    paper_panel(paste0("RCP ",if(rcp=="45")"4.5" else "8.5",
      ": selected PD fitted to mean L-moments"),yrange,ylim,
      xlab="Window-end year",ylab="Flow (m3/s)",tag=letters[i],cex_main=.88)
    # The observed rolling L1-L4 are fitted independently by year, exactly as
    # for a future scenario. Plot their selected PD colours, NOT a grey band.
    paper_family_ribbon(obs)
    d <- representative[[paste0("Ensemble",rcp)]]
    if(!is.null(d)) {
      d <- d[d$Year>transition_year,,drop=FALSE]
      w <- representative_winners[[paste0("Ensemble", rcp)]]
      paper_verify_figure10_families(d, w, paste0("RCP", rcp))
      paper_family_ribbon(d)
    }
    graphics::abline(v=transition_year+.5,col="#818181",lty=3,lwd=.85)
  }
  graphics::par(mar=c(.2,.08,.2,.08),pty="m")
  graphics::plot.new();graphics::plot.window(c(0,1),c(0,1))
  graphics::text(.02,.96,"Fitted distribution",adj=c(0,1),cex=.83,font=2)
  graphics::legend(x=.02,y=.86,legend=names(DISTRIBUTION_COLORS),
    fill=unname(DISTRIBUTION_COLORS),border=NA,bty="n",cex=.80,y.intersp=1.15)
  graphics::legend(x=.02,y=.40,
    legend=c("Mean (solid)","Median (dashed)","5-95% fitted-PD interval",
             "Observed / future boundary"),
    col=c("#333333","#333333","#999999","#818181"),
    lty=c(1,2,1,3),lwd=c(2.1,1.45,6,1.0),bty="n",cex=.70,y.intersp=1.3)
}

paper_aep_layer <- function(df, col, lwd = 1.1, alpha = 1) {
  if (!is.null(df) && nrow(df)) graphics::lines(df$Year, df$exc_prob,
       col = grDevices::adjustcolor(col, alpha.f = alpha), lty = 1, lwd = lwd)
}

paper_cep_layer <- function(df, col, lwd = 1.1, alpha = 1) {
  if (!is.null(df) && nrow(df)) graphics::lines(df$Year, df$cum_exc,
       col = grDevices::adjustcolor(col, alpha.f = alpha), lty = 2, lwd = lwd)
}

figure11_pool_path <- function(probabilities, years, transition_year, members) {
  probabilities <- as.matrix(probabilities)
  years <- as.integer(years)
  if (!length(years) || nrow(probabilities) != length(years) ||
      ncol(probabilities) != length(members) || !length(members) ||
      anyNA(years) || anyDuplicated(years) || any(diff(years) != 1L) ||
      anyNA(members) || any(!nzchar(members)))
    stop("Figure 11: incompatible probability trajectories or calendar years")
  if (any(!is.na(probabilities) & !is.finite(probabilities)) ||
      any(probabilities < 0 | probabilities > 1, na.rm = TRUE))
    stop("Figure 11: annual probabilities must lie between zero and one")
  groups <- split(seq_len(ncol(probabilities)), factor(members, levels = unique(members)))
  mean_available <- function(x) {
    n <- rowSums(!is.na(x))
    ans <- rowSums(x, na.rm = TRUE) / pmax(n, 1L)
    ans[n == 0L] <- NA_real_
    ans
  }
  by_member <- do.call(cbind, lapply(groups, function(j)
    mean_available(probabilities[, j, drop = FALSE])))
  pooled_annual <- mean_available(by_member)
  cumulative <- matrix(NA_real_, nrow(probabilities), ncol(probabilities))
  future_cumulative <- cumulative
  future <- which(years > transition_year)
  for (j in seq_len(ncol(probabilities))) {
    cumulative[, j] <- -expm1(cumsum(log1p(-probabilities[, j])))
    if (length(future)) {
      if (years[future[1L]] != transition_year + 1L)
        stop("Figure 11: future cumulative probability must start immediately after the observed period")
      future_cumulative[future, j] <-
        -expm1(cumsum(log1p(-probabilities[future, j])))
    }
  }
  complete_mean <- function(x) {
    averaged <- do.call(cbind, lapply(groups, function(j)
      rowMeans(x[, j, drop = FALSE])))
    rowMeans(averaged)
  }
  result <- data.frame(Year = years, exc_prob = pooled_annual,
    cum_exc = complete_mean(cumulative),
    cum_exc_future = complete_mean(future_cumulative),
    N_members = rowSums(!is.na(by_member)),
    N_components = rowSums(!is.na(probabilities)))
  for (v in c("cum_exc", "cum_exc_future")) {
    p <- result[[v]]
    good <- is.finite(p)
    if (any(p[good] < -1e-12 | p[good] > 1 + 1e-12) ||
        any(diff(p[good]) < -1e-12))
      stop("Figure 11: cumulative probabilities are not bounded and nondecreasing")
  }
  result
}

figure11_pooled_risk <- function(fits, blends, cfg, transition_year, flow_pools) {
  obs_years <- sort(unique(as.integer(fits$params$Year[
    fits$params$Label == "OBS" & fits$params$Year <= transition_year])))
  if (!length(obs_years)) stop("Figure 11: no observed fitted distributions")
  first_year <- min(obs_years)
  if (!is.finite(cfg$future_end) || cfg$future_end <= transition_year)
    stop("Figure 11: invalid final projection year")
  years <- seq.int(first_year, as.integer(cfg$future_end))
  families <- cfg$dists
  if (!length(families) || anyDuplicated(families))
    stop("Figure 11: distribution families must be unique")
  fixed <- list(); all <- list(); member_records <- list()
  verify_pool <- function(risk, flow, label, future_only = TRUE) {
    if (is.null(flow) || !nrow(flow)) stop("Figure 11: missing Figure 7 pool for ", label)
    selected <- if (future_only) risk[risk$Year > transition_year, , drop = FALSE] else risk
    j <- match(flow$Year, selected$Year)
    if (anyNA(j) || any(selected$N_members[j] != flow$N_members) ||
        any(selected$N_components[j] != flow$N_components))
      stop("Figure 7/11 component-weight mismatch: ", label)
    omitted <- !selected$Year %in% flow$Year
    if (any(selected$N_components[omitted] > 0L))
      stop("Figure 7/11 year mismatch: ", label)
    invisible(TRUE)
  }
  for (rcp in c("45", "85")) {
    label <- paste0("Ensemble", rcp)
    members <- names(blends)[grepl(paste0("rcp", rcp), names(blends), ignore.case = TRUE) &
                              !startsWith(names(blends), "Ensemble")]
    if (length(members) != length(MODEL_RUNS))
      stop("Figure 11: all six GCM trajectories are required for RCP ", rcp)
    probabilities <- setNames(lapply(families, function(f)
      matrix(NA_real_, length(years), length(members),
             dimnames = list(as.character(years), members))), families)
    for (family in families) {
      p <- probabilities[[family]]
      for (m in seq_along(members)) for (i in seq_along(years)) {
        source <- if (years[i] <= transition_year) "OBS" else members[m]
        component <- component_for(fits$components, source, years[i], family)
        if (is.null(component)) next
        value <- cdf_event(safe_cdf(cfg$threshold, component$para), cfg$flow_mode)
        if (length(value) != 1L || !is.finite(value) || value < 0 || value > 1)
          stop("Figure 11: cannot evaluate fitted CDF for ", source, " / ", family, " / ", years[i])
        p[i, m] <- value
      }
      probabilities[[family]] <- p
      key <- paste(label, family, sep = "|")
      fixed[[key]] <- figure11_pool_path(p, years, transition_year, members)
      verify_pool(fixed[[key]], flow_pools$fixed[[key]], key)
      for (m in seq_along(members)) {
        member_key <- paste(members[m], family, sep = "|")
        member_records[[member_key]] <- figure11_pool_path(
          p[, m, drop = FALSE], years, transition_year, members[m])
      }
      if (anyNA(p)) {
        i <- which(rowSums(is.na(p)) > 0L)[1L]
        warn("Figure 11 ", key, ": incomplete fitted trajectory at ", years[i],
          "; annual pooling follows Figure 7. Cumulative risk is left undefined after a gap.")
      }
    }
    combined <- do.call(cbind, probabilities)
    component_members <- rep(members, times = length(families))
    all[[label]] <- figure11_pool_path(combined, years, transition_year, component_members)
    verify_pool(all[[label]], flow_pools$all[[label]], label)
    historical <- all[[label]][all[[label]]$Year <= transition_year, , drop = FALSE]
    historical$N_members <- as.integer(historical$N_members > 0L)
    historical$N_components <- historical$N_components / length(members)
    verify_pool(historical, flow_pools$all$OBS, paste(label, "observed"), future_only = FALSE)
  }
  info("Figure 11: pooled CDF probabilities; cumulative probabilities averaged after trajectory-wise accumulation")
  list(fixed = fixed, all = all, members = member_records)
}

paper_figure_11 <- function(pools, transition_year, cfg) {
  op <- graphics::par(no.readonly = TRUE)
  # Manuscript layout: right-hand AEP/CEP legend and 3 x 2 panels.
  graphics::layout(matrix(c(1,2,7,3,4,7,5,6,7), nrow = 3L, byrow = TRUE),
                   widths = c(1.02,1.02,.43), heights = c(1,1,1))
  on.exit({graphics::layout(1); graphics::par(op)}, add = TRUE)
  all_keys <- names(pools$members)
  panels <- c(cfg$dists, "ALL_FAMILIES")
  for (i in seq_along(panels)) {
    family <- panels[i]
    is_all <- identical(family,"ALL_FAMILIES")
    d45 <- if (is_all) pools$all[["Ensemble45"]] else
      pools$fixed[[paste0("Ensemble45|",family)]]
    d85 <- if (is_all) pools$all[["Ensemble85"]] else
      pools$fixed[[paste0("Ensemble85|",family)]]
    members <- if (is_all) character() else all_keys[
      endsWith(all_keys,paste0("|",family)) &
      grepl("_rcp(45|85)",all_keys,ignore.case=TRUE) &
      !grepl("Ensemble",all_keys)]
    frames <- Filter(Negate(is.null),c(list(d45,d85),pools$members[members]))
    graphics::par(mar=c(if (i >= 5L) 3.6 else 1.75, 3.65, 1.90, 3.15),
                  mgp=c(1.80,.52,0), tcl=-.24, pty="m")
    if (!length(frames)) {graphics::plot.new();next}
    yrange <- range(unlist(lapply(frames,function(d)d$Year)))
    probs <- unlist(lapply(frames,function(d)d$exc_prob))
    probs <- probs[is.finite(probs)]
    max_aep <- if (length(probs)) max(probs) else 1
    # AEP-specific axis makes the fitted scenario trajectory legible; CEP retains
    # a separate 0..1 axis, so its nearly-1 plateau never compresses the AEP.
    aep_top <- min(1, max(.15, ceiling(max_aep / .05) * .05))
    if (aep_top <= max_aep) aep_top <- min(1, aep_top + .05)
    paper_panel(if (is_all) "All-family CDF pool" else family,
       yrange,c(0,aep_top),
       xlab=if (i >= 5L) "Window-end year" else "",
       ylab="AEP",tag=letters[i],cex_main=.91,
       xaxt=if (i >= 5L) "s" else "n")
    for (key in members) {
      label <- sub("\\|.*$","",key)
      paper_aep_layer(pools$members[[key]], paper_member_colors(label),
                      lwd=.92,alpha=.77)
    }
    for (rcp in c("45","85")) {
      d <- if (rcp == "45") d45 else d85
      col <- if (is_all) SCENARIO_COLORS[rcp] else
        if (rcp == "45") "#20252d" else "#777f8a"
      paper_aep_layer(d,col,lwd=2.1)
    }
    graphics::abline(v=transition_year,col="#888888",lty=3,lwd=.85)

  
    graphics::par(new=TRUE)
    graphics::plot(NA_real_,xlim=yrange,ylim=c(0,1),axes=FALSE,ann=FALSE,
                   xaxs="i",yaxs="i",bty="n")
    for (key in members) {
      label <- sub("\\|.*$","",key)
      paper_cep_layer(pools$members[[key]],paper_member_colors(label),
                      lwd=.92,alpha=.77)
    }
    for (rcp in c("45","85")) {
      d <- if (rcp == "45") d45 else d85
      col <- if (is_all) SCENARIO_COLORS[rcp] else
        if (rcp == "45") "#20252d" else "#777f8a"
      paper_cep_layer(d,col,lwd=2.0)
    }
    graphics::axis(4,at=seq(0,1,by=.25),las=1,cex.axis=.80,
                   col.axis="#39414a",lwd=.7)
    graphics::mtext("CEP",side=4,line=1.9,cex=.77,col="#39414a")
    graphics::par(new=FALSE)
  }

  graphics::par(mar=c(.25,.08,.25,.08),pty="m")
  graphics::plot.new();graphics::plot.window(xlim=c(0,1),ylim=c(0,1))
  models <- c("ACCESS1-0","CCSM4","CNRM-CM5","CanESM2","HadGEM2-ES","MPI-ESM-LR")
  model_cols <- c(vapply(models,function(m)paper_member_colors(paste0(m,"_rcp45")),character(1L)),
                  vapply(models,function(m)paper_member_colors(paste0(m,"_rcp85")),character(1L)))
  labels <- c(paste0(models," 4.5"),paste0(models," 8.5"),
              "Family pool 4.5","Family pool 8.5","All-family pool 4.5","All-family pool 8.5",
              "AEP solid","CEP dashed")
  cols <- c(model_cols,"#20252d","#777f8a",SCENARIO_COLORS["45"],
            SCENARIO_COLORS["85"],"#222222","#222222")
  graphics::legend("topleft",legend=labels,col=cols,
      lty=c(rep(1,length(labels)-1L),2),
      lwd=c(rep(1.25,12),rep(2.1,4),2.1,2.1),
      ncol=1L,bty="n",cex=.61,seg.len=1.15,x.intersp=.52,y.intersp=.89)
}



figure1_self_test <- function() {
  work <- tempfile("goat_whitebox_selftest_")
  dir.create(work)
  on.exit(unlink(work, recursive = TRUE), add = TRUE)
  d <- data.frame(Date = c("2000-01-01", "2000-01-02", "2000-12-31"),
    Flow = c(.7, .7, 1), RUNOFF = c(.5,.4,.6), BASEFLOW = c(.2,.3,.4))
  check_vic_components(d, "synthetic")
  vic <- list(data = list(`ACCESS1-0_RCP45` = d),
              maps = list(`ACCESS1-0_RCP45` = list(weights = list(
                lat = c(49.1,49.2), lon = c(-116.5,-116.4),
                frac = matrix(.5, 2, 2)))))
  plot_data <- prepare_figure1_vic(vic)
  stopifnot(identical(plot_data$figure1_daily, d),
            identical(plot_data$figure1_mask,
                      vic$maps[["ACCESS1-0_RCP45"]]$weights))
  point <- sf::st_sf(geometry = sf::st_sfc(sf::st_point(c(-116.4556,49.08917)), crs=4326))
  cfg <- list(dem_west_km=55, dem_east_km=55, dem_north_km=90,
              dem_south_km=30, dem_buffer_km=8)
  bounds <- figure1_dem_search_bounds(cfg, sf::st_transform(point, 3005))
  centre <- sf::st_coordinates(sf::st_transform(point, 3005))[1L, 1:2]
  stopifnot(identical(names(bounds), c("xmin", "ymin", "xmax", "ymax")),
            all(is.finite(as.numeric(bounds))),
            abs(as.numeric(bounds["xmin"])-centre[1L]+63000)<1e-6,
            abs(as.numeric(bounds["xmax"])-centre[1L]-63000)<1e-6,
            abs(as.numeric(bounds["ymin"])-centre[2L]+38000)<1e-6,
            abs(as.numeric(bounds["ymax"])-centre[2L]-98000)<1e-6)
  dem_ext <- terra::ext(as.numeric(bounds[c("xmin", "xmax", "ymin", "ymax")]))
  stopifnot(all(is.finite(as.vector(dem_ext))),
            as.vector(dem_ext)[2L] > as.vector(dem_ext)[1L],
            as.vector(dem_ext)[4L] > as.vector(dem_ext)[3L])
  grid <- list(lat=c(-.5,.5), lon=c(-.5,.5))
  polygon <- sf::st_sfc(sf::st_polygon(list(matrix(c(-.5,-.5,
     0,-.5, 0,0, -.5,0, -.5,-.5), ncol=2L,byrow=TRUE))),crs=4326)
  weights <- build_vic_weights(grid, sf::st_transform(polygon, 3005))
  stopifnot(all(weights$frac>=0 & weights$frac<=1),
            abs(sum(weights$frac)-.25)<.01,
            abs(weights$cell_area_total / as.numeric(sf::st_area(sf::st_transform(polygon,6933))) - 1)<1e-6)
  d <- hydrograph_decimal_year(c("2000-01-01","2000-01-02","2000-12-31","2001-01-01"))
  stopifnot(all(diff(d)>0),abs(d[2]-2000-1/366)<1e-10,
            abs(d[3]-2000-365/366)<1e-10)
  d360 <- hydrograph_decimal_year(c("2000-02-29","2000-02-30","2000-03-01"))
  stopifnot(all(diff(d360)>0),max(abs(diff(d360)-1/360))<1e-10)
  obs_year <- setdiff(1941:1994,c(1948,1949,1950,1952))
  obs <- setNames(5+seq_along(obs_year)/100, as.character(obs_year))
  vic_year <- 1946:2099
  q <- setNames(.5+.002*(vic_year-1946)+.03*sin(vic_year/11),as.character(vic_year))
  tau <- list(ModelA_rcp45=data.frame(Year=c(1995L,2050L,2099L),
                                    tau2=.2,tau3=.15,tau4=.15))
  result <- future_L_from_tau(tau,obs,50L,list(modela_rcp45=q),
                             list(future_end=2099L),quiet=TRUE)
  ans <- result$future[[1L]]
  expected <- vapply(ans$Year,function(y)
    mean(obs)*mean(q[as.character((y-49L):y)])/mean(q[as.character(1946:1994)]),numeric(1L))
  stopifnot(all(ans$VIC_RollingWindowYears==50L),
            all(ans$VIC_ReferenceYears==49L),
            identical(as.integer(ans$VIC_RollingWindowStart),c(1946L,2001L,2050L)),
            max(abs(ans$L1-expected))<1e-10)

  mask <- list(lat = c(49.3,49.2,49.1), lon = c(-116.4,-116.5),
               frac = matrix(c(0,.2,.4,.6,.8,1), nrow=3L))
  sorted <- figure1_mask_plot_data(mask)
  stopifnot(identical(sorted$frac, mask$frac[3:1,2:1,drop=FALSE]),
            all(diff(sorted$lat)>0), all(diff(sorted$lon)>0))
  invalid <- mask; invalid$frac <- t(mask$frac)
  stopifnot(inherits(try(figure1_mask_plot_data(invalid),silent=TRUE),"try-error"))
  invalid <- mask; invalid$frac[1,1] <- 1.01
  stopifnot(inherits(try(figure1_mask_plot_data(invalid),silent=TRUE),"try-error"))
  no_imagery <- list(extent=c(0,1000,0,1000), imagery=NULL,
                     relief=list(image=matrix("grey",2,2), extent=c(0,1000,0,1000)))
  rejected <- try(figure1_map_panel(no_imagery, imagery=TRUE), silent=TRUE)
  stopifnot(inherits(rejected,"try-error"),
            grepl("requires colour imagery", as.character(rejected), fixed=TRUE))
  rejected <- try(figure1_imagery(list(imagery_on=FALSE), c(0,1,0,1), work), silent=TRUE)
  stopifnot(inherits(rejected,"try-error"))
  # Simulate all export requests failing. No network or project data needed.
  mock <- new.env(parent=environment(figure1_imagery))
  mock$figure1_json <- function(...) stop("synthetic imagery outage")
  mock$info <- function(...) invisible(NULL)
  image_test <- figure1_imagery; environment(image_test) <- mock
  rejected <- try(image_test(list(imagery_on=TRUE,imagery=NULL),
                             c(1000,2000,3000,4000),work), silent=TRUE)
  stopifnot(inherits(rejected,"try-error"),
            grepl("No DEM/shaded-relief map was substituted",as.character(rejected),fixed=TRUE))
  info("Self-test passed: Whitebox-only VIC weights, grid orientation, component sums, dates, imagery and 50/49-year windows")
  invisible(TRUE)
}


figure37_self_test <- function() {
  L <- safe_lmom(c(1.4,2.1,2.8,3.2,3.8,4.6,5.3,6.2,7.2,8.8,10.5,12.4))
  make <- function(scale,family="GEV") {
    scaled <- L; scaled[c("L1","L2","L3","L4")] <- scaled[c("L1","L2","L3","L4")]*scale
    p <- fit_family(scaled,family)
    if(is.null(p)) stop("Pooling self-test: synthetic fit failed")
    list(para=p,mean=unname(scaled["L1"]))
  }
  a <- make(1); b <- make(1.8,"GLO"); c <- make(.7,"GNO")
  single <- figure7_pool_summary(list(a))
  stopifnot(max(abs(as.numeric(unlist(single[1,c("p05","median","p95")],use.names=FALSE))-safe_quantiles(a$para)))<1e-8)
  mix <- figure7_pool_summary(list(a,b),c(.25,.75))
  quant <- as.numeric(unlist(mix[1,c("p05","median","p95")],use.names=FALSE))
  recovered <- vapply(quant,function(x) .25*safe_cdf(x,a$para)+.75*safe_cdf(x,b$para),numeric(1L))
  stopifnot(max(abs(recovered-c(.05,.5,.95)))<1e-6,
            abs(mix$mean-(.25*a$mean+.75*b$mean))<1e-10)
  # No input selection table is passed: all valid families must enter panel f.
  cfg <- list(dists=c("GEV","GLO"))
  components <- list("OBS|1994|GEV"=a,"OBS|1994|GLO"=b,
    "A_rcp45|2050|GEV"=a,"A_rcp45|2050|GLO"=b,"B_rcp45|2050|GEV"=c)
  fits <- list(components=components,params=data.frame(Label="OBS",Year=1994L))
  blends <- list(A_rcp45=data.frame(Year=2050L),B_rcp45=data.frame(Year=2050L))
  pooled <- figure7_pooled_flows(fits,blends,cfg,1994L)
  expected <- figure7_pool_summary(list(a,b,c),c(.25,.25,.5))
  actual <- pooled$all$Ensemble45
  stopifnot(actual$N_members==2L,actual$N_components==3L,
    max(abs(as.numeric(unlist(actual[1,c("mean","p05","median","p95")],use.names=FALSE))-
            as.numeric(unlist(expected[1,c("mean","p05","median","p95")],use.names=FALSE))))<1e-8,
    pooled$fixed[["Ensemble45|GEV"]]$N_members==2L,
    pooled$fixed[["Ensemble45|GLO"]]$N_members==1L,
    pooled$all$OBS$N_components==2L)
  # The complete surface uses cell edges .5..n+.5 rather than aspect-driven expansion.
  grid <- expand.grid(Split=seq(.1,.5,.1),Window=seq(15,55,5),Tau=2:4)
  grid$MAPE <- with(grid,10+(Window-50)^2/20+Split*4+Tau)
  best <- list(win=50L,split=.5,AvgMAPE=8.0536)
  p <- tempfile(fileext=".pdf")
  grDevices::pdf(p,width=12,height=8.5)
  tryCatch(paper_figure_03(grid,best),finally={grDevices::dev.off();unlink(p)})

  years <- seq.int(1950L, 2099L)
  t <- data.frame(
    Year = rep(years, each = 61L),
    Month = rep(c(rep(8L, 31L), rep(9L, 30L)), length(years)),
    Day = rep(c(seq_len(31L), seq_len(30L)), length(years)))
  cov_cfg <- list(future_end = 2099L, predictor_months = c(8L, 9L))
  validate_gcm_precip_coverage(t, rep(1, nrow(t)), "standard", cov_cfg, "synthetic.nc")
  missing_last_day <- t[-nrow(t), , drop=FALSE]
  stopifnot(inherits(try(validate_gcm_precip_coverage(missing_last_day,
    rep(1,nrow(missing_last_day)), "standard", cov_cfg, "synthetic.nc"), silent=TRUE), "try-error"))
  cov_2100 <- cov_cfg; cov_2100$future_end <- 2100L
  stopifnot(inherits(try(validate_gcm_precip_coverage(t, rep(1,nrow(t)),
    "standard", cov_2100, "synthetic.nc"), silent=TRUE), "try-error"))
  t360 <- data.frame(
    Year=rep(years, each=60L),
    Month=rep(c(rep(8L,30L),rep(9L,30L)), length(years)),
    Day=rep(rep(seq_len(30L),2L), length(years)))
  validate_gcm_precip_coverage(t360, rep(1,nrow(t360)), "360_day", cov_cfg, "synthetic360.nc")
  ids <- tolower(unlist(lapply(names(MODEL_RUNS), function(model)
    paste0(model, "_", names(MODEL_RUNS[[model]]))), use.names=FALSE))
  paths <- setNames(replicate(length(ids), data.frame(Year=1995:2099),
    simplify=FALSE), ids)
  q <- setNames(1, "1994")
  validate_projected_gcm_years(paths, q, cov_cfg)
  broken <- paths; broken[[1L]] <- broken[[1L]][broken[[1L]]$Year != 2099L, , drop=FALSE]
  stopifnot(inherits(try(validate_projected_gcm_years(broken, q, cov_cfg),
                           silent=TRUE), "try-error"))
  info("Self-test passed: GCM full-year/day checks, projected endpoint checks, ",
       "CDF pooling and compact MAPE rendering")
  invisible(TRUE)
}

figure11_self_test <- function() {
  years <- 2000:2002
  p <- matrix(rep(c(.1, .2, .6, .8), each = 3L), nrow = 3L)
  members <- c("A", "A", "B", "B")
  z <- figure11_pool_path(p, years, 2000L, members)
  independent_paths <- sapply(seq_len(ncol(p)), function(j)
    1 - cumprod(1 - p[, j]))
  stopifnot(max(abs(z$exc_prob - .425)) < 1e-12,
    max(abs(z$cum_exc - rowMeans(independent_paths))) < 1e-12,
    abs(z$cum_exc[3L] - (1 - prod(1 - z$exc_prob))) > 1e-3,
    is.na(z$cum_exc_future[1L]),
    abs(z$cum_exc_future[3L] - mean(1 - (1 - p[1L, ])^2)) < 1e-12)
  missing <- p; missing[2L, 1L] <- NA_real_
  z <- figure11_pool_path(missing, years, 2001L, members)
  stopifnot(abs(z$exc_prob[2L] - mean(c(.2, mean(c(.6, .8))))) < 1e-12,
    is.finite(z$cum_exc[1L]), all(is.na(z$cum_exc[2:3])),
    abs(z$cum_exc_future[3L] - .425) < 1e-12)
  edge <- figure11_pool_path(matrix(c(0, .5, 1), ncol = 1L),
    years, 2000L, "A")
  stopifnot(max(abs(edge$cum_exc - c(0, .5, 1))) < 1e-12,
    inherits(try(figure11_pool_path(p, c(2000L, 2002L, 2003L),
      2000L, members), silent = TRUE), "try-error"))
  tiny <- figure11_pool_path(matrix(1e-15, 3L, 1L), years, 2000L, "A")
  stopifnot(abs(tiny$cum_exc[3L] - 3e-15) < 1e-28)
  L <- safe_lmom(c(1.4, 2.1, 2.8, 3.2, 3.8, 4.6, 5.3, 6.2, 7.2, 8.8, 10.5, 12.4))
  table_for <- function(years, scales) {
    z <- data.frame(Year = years)
    for (name in names(L))
      z[[name]] <- as.numeric(L[name]) * if (name %in% c("L1", "L2", "L3", "L4")) scales else 1
    z
  }
  historical <- table_for(1999:2000, c(1, 1.02))
  cfg <- list(dists = names(DISTRIBUTION_COLORS), threshold = 2.7,
              flow_mode = "min", future_end = 2003L)
  rolling <- list(observed = historical, transition_year = 2000L)
  blends <- list()
  for (rcp in c("45", "85")) for (m in seq_along(MODEL_RUNS)) {
    label <- paste0(names(MODEL_RUNS)[m], "_rcp", rcp)
    scales <- c(1.04, .94, .84) * (.82 + .05 * m)
    if (rcp == "85") scales <- scales * .93
    blends[[label]] <- rbind(historical, table_for(2001:2003, scales))
  }
  fits <- fit_all_series(rolling, blends, cfg)
  flow_pools <- figure7_pooled_flows(fits, blends, cfg, 2000L)
  pools <- figure11_pooled_risk(fits, blends, cfg, 2000L, flow_pools)
  for (rcp in c("45", "85")) {
    label <- paste0("Ensemble", rcp)
    keys <- names(blends)[endsWith(names(blends), paste0("rcp", rcp))]
    group <- list()
    for (family in cfg$dists) {
      series <- lapply(keys, function(m) fits$records[[paste(m, family, sep = "|")]])
      probabilities <- do.call(cbind, lapply(series, function(z) z$exc_prob))
      cumprob <- do.call(cbind, lapply(series, function(z) 1 - cumprod(1 - z$exc_prob)))
      actual <- pools$fixed[[paste(label, family, sep = "|")]]
      stopifnot(all(actual$N_members == 6L), all(actual$N_components == 6L),
        max(abs(actual$exc_prob - rowMeans(probabilities))) < 1e-10,
        max(abs(actual$cum_exc - rowMeans(cumprob))) < 1e-10)
      group[[family]] <- probabilities
    }
    probabilities <- do.call(cbind, group)
    cumprob <- sapply(seq_len(ncol(probabilities)), function(j)
      1 - cumprod(1 - probabilities[, j]))
    actual <- pools$all[[label]]
    stopifnot(all(actual$N_members == 6L), all(actual$N_components == 30L),
      max(abs(actual$exc_prob - rowMeans(probabilities))) < 1e-10,
      max(abs(actual$cum_exc - rowMeans(cumprob))) < 1e-10)
  }
  p <- tempfile(fileext = ".pdf")
  grDevices::pdf(p, width = 12, height = 8.5)
  tryCatch(paper_figure_11(pools, 2000L, cfg),
    finally = {grDevices::dev.off(); unlink(p)})
  info("Self-test passed: Figure 7/11 pooling, trajectory-wise cumulative risk, missing years and Figure 11 rendering")
  invisible(TRUE)
}

main <- function() {
  cfg <- parse_inputs(commandArgs(trailingOnly = TRUE))
  if (cfg$self_test) {
    figure1_self_test()
    figure37_self_test()
    figure11_self_test()
    return(invisible(TRUE))
  }

  work <- tempfile("goatriver_figure1_")
  dir.create(work, recursive = TRUE)
  old_terra <- terra::terraOptions(print = FALSE)
  terra::terraOptions(tempdir = work)
  on.exit({
    terra::terraOptions(tempdir = old_terra$tempdir)
    unlink(work, recursive = TRUE)
  }, add = TRUE)
  figure1_wbt(cfg) 
  for (file in c(cfg$flow_path, cfg$climate_path, cfg$curves_path)) assert_file(file)
  sources <- check_vic_sources(cfg)
  dir.create(cfg$out_dir, showWarnings = FALSE, recursive = TRUE)

  measured <- read_daily_discharge(cfg$flow_path)
  climate <- load_observed_climate(cfg$climate_path, cfg$predictor_months)
  Q <- annual_extreme(measured, cfg$flow_month, cfg$flow_days, cfg$flow_mode)
  Qs <- list(`1` = annual_extreme(measured, 9, 1, "min"),
             `5` = Q, `7` = annual_extreme(measured, 9, 7, "min"))
  if (length(intersect(names(climate$P), names(Q))) < 16L)
    stop("Insufficient overlap between precipitation and observed discharge")

  opt <- optimize_tau(climate$P, Q, cfg)
  best <- opt$best
  info("Chosen window: ", best$win, " years; calibration split: ",
       best$split, "; MAPE: ", signif(best$AvgMAPE, 5), "%")
  map <- prepare_figure1_map(cfg, work)
  watershed <- map$basin
  vic <- compile_vic(cfg, watershed, sources)
  vic <- prepare_figure1_vic(vic)
  info("Whitebox watershed defines all VIC discharge estimates and the Figure 1 grid mask")
  vic_lowflows <- collect_vic_annual_lowflows(vic$data, 9L, 5L, "min")
  precipitation <- read_gcm_collection(cfg)

  predicted <- future_tau_from_gcm(climate$P, precipitation,
                                   best$win, best$rho, cfg)
  if (!length(predicted)) stop("No future GCM precipitation L-moment projections")
  validate_projected_gcm_years(predicted, Q, cfg)
  rolling <- future_L_from_tau(predicted, Q, best$win, vic_lowflows, cfg)
  blends <- blend_L(rolling)
  if (!length(blends)) stop("No projected discharge L-moments")


  fits <- fit_all_series(rolling, blends, cfg)
  curves <- read_lmr_curves(cfg$curves_path, cfg$dists)
  member_winners <- scenario_winners(distance_table(rolling, blends, curves, cfg),
                                      cfg, components = fits$components)
  repfit <- fit_representative_mean_lmoments(blends, curves, cfg,
                                             rolling$transition_year)
  repfit <- complete_mean_lmoment_paths(repfit, fits, member_winners, rolling)
  cfg$transition_year <- rolling$transition_year
  checked <- validate_mean_lmoment_paths(repfit, cfg)
  info("Validated ", nrow(checked), " scenario/observed fitted-PD years")

  info("Computing Figure 7 fixed-family and all-family CDF pools...")
  figure7_pools <- figure7_pooled_flows(fits, blends, cfg, rolling$transition_year)
  figure11_pools <- figure11_pooled_risk(
    fits, blends, cfg, rolling$transition_year, figure7_pools)


  low_winners <- list(`5` = repfit$winners)
  for (n in c(1L, 7L)) {
    low_winners[[as.character(n)]] <- lowN_family_winners(
      n, Qs[[as.character(n)]], climate$P, precipitation, best,
      vic$data, curves, cfg)
  }
  sensitivity <- calculate_window_sensitivity(
    Q, climate$P, precipitation, vic_lowflows, best, cfg)
  if (!nrow(sensitivity)) stop("Figure 8: no window-sensitivity data")
  display_blends <- representative_figure_blends(
    blends, repfit$lmoments, rolling$transition_year)

  annual_data <- function(x, column) {
    z <- data.frame(Year = as.integer(names(x)))
    z[[column]] <- as.numeric(x)
    z
  }
  observed_lowflows <- setNames(lapply(names(Qs), function(n) {
    z <- annual_data(Qs[[n]], "Flow")
    z$FlowDays <- rep(as.integer(n), nrow(z))
    z
  }), names(Qs))
  historical_predictions <- combine_named_tables(
    list(calibration = best$cal, test = best$test), "Period")
  historical_predictions$L1 <- rolling$observed$L1[
    match(historical_predictions$Year, rolling$observed$Year)]
  historical_predictions$L2 <- historical_predictions$tau2_pred * historical_predictions$L1
  historical_predictions$L3 <- historical_predictions$tau3_pred * historical_predictions$L2
  historical_predictions$L4 <- historical_predictions$tau4_pred * historical_predictions$L2
  family_frequency <- setNames(lapply(c("1", "5", "7"), function(n) {
    counts <- family_selection_counts_ensemble(low_winners[[n]], cfg$dists)
    frequency <- sweep(counts, 2L, pmax(colSums(counts), 1L), "/") * 100
    z <- expand.grid(Distribution = rownames(counts), Series = colnames(counts),
                     stringsAsFactors = FALSE)
    z$FlowDays <- as.integer(n)
    z$Count <- as.integer(counts)
    z$FrequencyPercent <- as.numeric(frequency)
    z
  }), c("1", "5", "7"))
  family_winners <- setNames(lapply(names(low_winners), function(n) {
    lapply(low_winners[[n]], function(z) {
      if (!is.null(z)) z$FlowDays <- rep(as.integer(n), nrow(z))
      z
    })
  }), names(low_winners))
  vic_grids <- lapply(vic$maps, function(x) {
    mask <- x$weights
    z <- expand.grid(Latitude = as.numeric(mask$lat),
                     Longitude = as.numeric(mask$lon),
                     KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
    z$CellArea_m2 <- as.numeric(mask$area_m2)
    z$WatershedFraction <- as.numeric(mask$frac)
    z$ConversionFactor_m3_s_per_mm_day <- as.numeric(mask$factor_m3s)
    z$MeanRunoff_mm_day <- as.numeric(x$mean_runoff)
    z$MeanBaseflow_mm_day <- as.numeric(x$mean_baseflow)
    z
  })
  map_geometry <- lapply(list(watershed = map$basin, streams = map$streams,
                              outlet = map$outlet, snapped_outlet = map$snapped),
    function(x) {
      geometry <- sf::st_geometry(x)
      data.frame(Feature = seq_along(geometry), CRS = sf::st_crs(geometry)$input,
                 Geometry_WKT = sf::st_as_text(geometry, digits = 16))
    })
  generated_tables <- list(
    analysis_settings = data.frame(WindowYears = best$win,
      CalibrationFraction = best$split, AvgMAPE = best$AvgMAPE,
      Rho2 = unname(best$rho["2"]), Rho3 = unname(best$rho["3"]),
      Rho4 = unname(best$rho["4"]), FlowMonth = cfg$flow_month,
      FlowDays = cfg$flow_days, FlowMode = cfg$flow_mode,
      Threshold_m3_s = cfg$threshold, FutureEnd = cfg$future_end,
      PredictorMonths = paste(cfg$predictor_months, collapse = ";"),
      TransitionYear = rolling$transition_year, ObservedL1_m3_s = rolling$anchor,
      FlowUnits = "m3/s", PrecipitationUnits = "mm", TemperatureUnits = "degrees C",
      WatershedArea_km2 = map$area_km2, OutletSnapDistance_m = map$snap_m,
      Figure1Member = vic$figure1_member),
    observed_daily_flow = list(OBS = measured),
    observed_daily_climate = list(OBS = climate$daily),
    observed_annual_lowflows = observed_lowflows,
    observed_annual_precipitation = list(OBS = annual_data(climate$P, "P")),
    observed_annual_temperature = list(OBS = annual_data(climate$T, "T")),
    vic_daily_flow = vic$data,
    vic_grid = vic_grids,
    map_geometry = map_geometry,
    vic_annual_lowflows = lapply(vic_lowflows, annual_data, column = "Flow"),
    gcm_annual_precipitation = lapply(precipitation, annual_data, column = "P"),
    calibration = list(calibration = best$cal, test = best$test),
    optimization_grid = opt$grid,
    projected_ratios = predicted,
    observed_rolling_lmoments = list(OBS = rolling$observed),
    projected_rolling_lmoments = rolling$future,
    historical_predicted_lmoments = historical_predictions,
    vic_reference = rolling$reference,
    plotted_lmoments = display_blends,
    individual_family_fits = fits$records,
    individual_family_winners = member_winners,
    ensemble_mean_lmoments = repfit$lmoments,
    ensemble_family_distances = repfit$distances,
    selected_family_paths = repfit$paths,
    fixed_family_mean_lmoment_paths = repfit$fixed_paths,
    figure7_fixed_family_cdf_pools = figure7_pools$fixed,
    figure7_all_family_cdf_pools = figure7_pools$all,
    window_sensitivity = sensitivity,
    lowflow_family_winners = family_winners,
    lowflow_family_frequency = family_frequency,
    figure11_fixed_family_risk = figure11_pools$fixed,
    figure11_all_family_risk = figure11_pools$all,
    figure11_member_risk = figure11_pools$members,
    theoretical_lmoment_curves = curves,
    fit_validation = checked)
  write_generated_data(generated_tables, cfg$data_dir)

  pages <- list(
    function() paper_figure_01(cfg, watershed, vic, map),
    function() paper_figure_02(best),
    function() paper_figure_03(opt$grid, best),
    function() paper_figure_04(best, rolling, display_blends, climate$P),
    function() paper_figure_05(rolling, display_blends, best),
    function() paper_figure_06(best, rolling, display_blends, curves,
                               repfit$winners, repfit$lmoments),
    function() paper_figure_07(fits, figure7_pools, rolling$transition_year, cfg),
    function() paper_figure_08(sensitivity, cfg$window_grid, cfg,
                               rolling$transition_year),
    function() paper_figure_09(low_winners),
    function() paper_figure_10(repfit$paths, rolling$transition_year,
                               repfit$winners),
    function() paper_figure_11(figure11_pools, rolling$transition_year, cfg))
  tmp <- tempfile(pattern = "goatriver_figures_", fileext = ".pdf")
  device_open <- FALSE
  on.exit({
    if (device_open) grDevices::dev.off()
    if (file.exists(tmp)) unlink(tmp)
  }, add = TRUE)
  grDevices::pdf(tmp, width = 12, height = 8.5,
                 onefile = TRUE, useDingbats = FALSE)
  device_open <- TRUE
  for (i in seq_along(pages)) {
    info("Rendering figure ", i, "/", length(pages))
    tryCatch(pages[[i]](), error = function(e)
      stop("Figure ", i, " failed: ", conditionMessage(e), call. = FALSE))
  }
  grDevices::dev.off()
  device_open <- FALSE
  if (!file.exists(tmp) || file.info(tmp)$size <= 0L ||
      !file.copy(tmp, cfg$report_file, overwrite = TRUE))
    stop("Could not save ", cfg$report_file)
  info("Wrote: ", cfg$report_file, " (11 manuscript figures)")
  invisible(cfg$report_file)
}

main()
