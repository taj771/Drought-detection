# BEA regional county tables, read from BEA's full-table zip downloads (no key)
#   CAINC45: farm income and expenses, 1969-2022 (BEA has stopped updating it,
#            and it is no longer offered through the API)
#   CAGDP2:  GDP by county and industry, current dollars, 2001+
#   CAGDP9:  real GDP by county and industry, chained 2017 dollars, 2001+

BEA_ZIP_URL <- "https://apps.bea.gov/regional/zip/%s.zip"

# Lines kept, with the description BEA must show for each (checked on read)
BEA_LINES <- list(
  CAINC45 = data.table::data.table(
    line_code = c(10L, 20L, 60L, 130L, 150L, 240L, 290L, 310L, 340L, 370L),
    measure   = c("cash_total", "cash_livestock", "cash_crops", "gov_payments",
                  "prod_expenses", "inventory_change", "realized_net_income",
                  "net_income", "proprietors_income", "farm_earnings"),
    pattern   = c("^Cash receipts from marketings", "^Cash receipts: Livestock",
                  "^Cash receipts: Crops", "^Government payments", "^Production expenses",
                  "^Value of inventory change$", "Realized net income",
                  "Net income including corporate farms", "Farm proprietors' income",
                  "Farm earnings")),
  GDP = data.table::data.table(
    line_code = c(1L, 2L, 3L, 12L, 83L, 91L, 92L),
    measure   = c("all", "private", "agriculture", "manufacturing", "government",
                  "goods_private", "services_private"),
    pattern   = c("^All industry total", "^Private industries", "^Agriculture, forestry",
                  "^Manufacturing$", "^Government and government enterprises",
                  "^Private goods-producing", "^Private services-providing"))
)

# Download (cached) and read the all-areas csv of one table, as character
bea_read_zip <- function(cfg, table) {
  z <- req_cached(sprintf(BEA_ZIP_URL, table), list(), data_path(cfg, "raw", "bea", paste0(table, ".zip")),
                  accept = "application/zip", binary = TRUE)
  inner <- grep("__ALL_AREAS_.*\\.csv$", unzip(z, list = TRUE)$Name, value = TRUE)
  stopifnot(length(inner) == 1)
  csv <- unzip(z, inner, exdir = data_path(cfg, "raw", "bea", table))
  # The file ends with footnote lines; fread stops there with a warning, which is expected
  dt <- suppressWarnings(data.table::fread(csv, colClasses = "character", encoding = "Latin-1"))
  dt[, GeoFIPS := gsub("[^0-9]", "", GeoFIPS)]
  dt[, source_vintage := format(unzip(z, list = TRUE)$Date[1], "%Y-%m-%d")]
  dt[, table := table]
  dt[]
}

# Keep county rows and chosen lines; long by year; parse values and status
#   status: ok, D (hidden to avoid disclosure), NA (not available),
#           L (below $50,000), other (any other code)
bea_clean <- function(dt, lines, geo = c("county", "us")) {
  geo <- match.arg(geo)
  dt <- if (geo == "county") dt[nchar(GeoFIPS) == 5 & !grepl("000$", GeoFIPS)] else dt[GeoFIPS == "00000"]
  dt[, line_code := as.integer(LineCode)]
  dt <- merge(dt, lines, by = "line_code")
  bad <- dt[, .(ok = all(grepl(pattern[1], trimws(Description)))), by = .(line_code, measure)][!(ok)]
  if (nrow(bad)) stop("BEA line descriptions changed for lines: ", paste(bad$line_code, collapse = ", "))

  ycols <- grep("^[0-9]{4}$", names(dt), value = TRUE)
  long <- data.table::melt(dt, id.vars = c("GeoFIPS", "GeoName", "table", "line_code", "measure",
                                           "Unit", "source_vintage"),
                           measure.vars = ycols, variable.name = "year", value.name = "raw_value")
  long[, year := as.integer(as.character(year))]
  v <- trimws(long$raw_value)
  long[, status := data.table::fcase(v == "(D)", "D", v == "(NA)", "NA", v == "(L)", "L",
                                     grepl("^\\(", v) | v == "", "other", default = "ok")]
  long[, value_kusd := data.table::fifelse(status == "ok",
                                           suppressWarnings(as.numeric(gsub(",", "", v))), NA_real_)]
  if (nrow(long[status == "ok" & is.na(value_kusd)])) stop("BEA values could not be parsed")
  long[, is_suppressed := status != "ok"]
  long[, asinh_value := asinh(value_kusd)]
  long[, log_value := NA_real_][value_kusd > 0, log_value := log(value_kusd)]
  data.table::setnames(long, c("GeoFIPS", "GeoName", "Unit"), c("unit_fips", "unit_name", "unit"))
  long[]
}

# Keep units in the crosswalk (48 states + DC). BEA codes outside it are reported:
# the new Connecticut regions (the crosswalk keeps the old counties) and
# 55901 Shawano + Menominee WI, a group BEA uses for early years only
bea_to_crosswalk <- function(long, cw) {
  st <- substr(long$unit_fips, 1, 2)
  conus <- long[!st %in% c("02", "15") & as.integer(st) < 60]
  out <- conus[unit_fips %in% cw$unit_fips]
  dropped <- conus[!unit_fips %in% cw$unit_fips & status == "ok",
                   .(years = paste(range(year), collapse = "-"), n = .N), by = .(unit_fips, unit_name)]
  list(data = out, dropped = unique(dropped))
}

# National check: county rows summed vs BEA's own US row, per line and year
bea_us_check <- function(raw, lines) {
  us <- bea_clean(data.table::copy(raw), lines, geo = "us")
  cty <- bea_clean(data.table::copy(raw), lines)
  cty <- cty[, .(county_sum = sum(value_kusd, na.rm = TRUE), hidden = sum(is_suppressed)),
             by = .(measure, year)]
  out <- merge(us[, .(measure, year, us_total = value_kusd)], cty, by = c("measure", "year"))
  out[, ratio := county_sum / us_total]
  out[]
}
