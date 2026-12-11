# Step 1c: county farm income and GDP by industry from BEA
#
# Outputs (one row per BEA unit x measure x year; units are counties, or the
# Virginia county + city groups, see geo_crosswalk.parquet):
#   derived/outcome_farm_income.parquet  CAINC45, 1969-2022, thousands of current dollars
#   derived/outcome_gdp.parquet          CAGDP2 (current dollars) and CAGDP9 (chained
#                                        2017 dollars), 2001 onward
# Reads BEA's full-table zip files (no key). Run 01a_crosswalk.R first.
# Hidden cells, (D) and others, stay missing with a status code; never zero.

source(here::here("Codes/us_mock/R/utils.R"))
source(here::here("Codes/us_mock/R/http.R"))
source(here::here("Codes/us_mock/R/bea_regional.R"))

cfg <- read_config()
cw  <- read_pq(cfg, "derived", "geo_crosswalk.parquet")
units <- unique(cw[, .(unit_fips, state_fips, in_panel)])

build_table <- function(tables, lines) {
  raw <- data.table::rbindlist(lapply(tables, bea_read_zip, cfg = cfg))
  checks <- data.table::rbindlist(lapply(tables, function(t)
    bea_us_check(raw[table == t], lines)[, table := t]))
  kept <- bea_to_crosswalk(bea_clean(raw, lines), cw)
  if (nrow(kept$dropped)) {
    log_msg("BEA units outside the crosswalk (left out):")
    print(kept$dropped)
  }
  out <- merge(kept$data, units, by = "unit_fips")
  out[, ct_flag := state_fips == "09"]
  stopifnot(!anyDuplicated(out[, .(unit_fips, table, measure, year)]),
            all(nchar(out$unit_fips) == 5))
  list(data = out, checks = checks)
}

# Farm income
farm <- build_table("CAINC45", BEA_LINES$CAINC45)
log_msg("farm income: county sum / US total (1.00 expected; hidden cells make it lower):")
print(data.table::dcast(farm$checks[year %in% c(1981, 2000, 2011, 2012, 2022)],
                        measure ~ year, value.var = "ratio"), digits = 3)
log_msg("US totals, billion dollars (2012 drought: crop receipts held up, see plan step 1 section 7):")
print(data.table::dcast(farm$checks[year %in% 2010:2014 & measure %in% c("cash_crops", "net_income", "gov_payments")],
                        measure ~ year, value.var = "us_total", fun.aggregate = function(x) x / 1e6), digits = 4)
log_msg("hidden cells by measure (share of unit-years, panel units):")
print(farm$data[(in_panel), .(hidden_pct = round(100 * mean(is_suppressed), 2),
                             negative = sum(value_kusd < 0, na.rm = TRUE)), by = measure])
write_pq(farm$data, cfg, "derived", "outcome_farm_income.parquet")

# GDP by industry
gdp <- build_table(c("CAGDP2", "CAGDP9"), BEA_LINES$GDP)
gdp$data[, role := data.table::fcase(measure == "agriculture", "treated",
                                     measure == "services_private", "falsification",
                                     measure == "all", "headline", default = "other")]
log_msg("GDP: county sum / US total, CAGDP2 (current dollars, 1.00 expected):")
print(data.table::dcast(gdp$checks[table == "CAGDP2" & year %in% c(2001, 2012, 2022, 2025)],
                        measure ~ year, value.var = "ratio"), digits = 3)
log_msg("US GDP 2022, trillion current dollars (about 25-26 expected): ",
        round(gdp$checks[table == "CAGDP2" & measure == "all" & year == 2022, us_total] / 1e9, 2))
log_msg("agriculture share of US GDP 2022: ",
        round(100 * gdp$checks[table == "CAGDP2" & measure == "agriculture" & year == 2022, us_total] /
                gdp$checks[table == "CAGDP2" & measure == "all" & year == 2022, us_total], 2), "%")
log_msg("hidden agriculture cells by year, CAGDP2 panel units (%):")
print(gdp$data[(in_panel) & table == "CAGDP2" & measure == "agriculture",
               .(hidden_pct = round(100 * mean(is_suppressed), 1)), by = year][, t(hidden_pct)])
write_pq(gdp$data, cfg, "derived", "outcome_gdp.parquet")
