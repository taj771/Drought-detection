# Degree days from daily max/min temperature, single-sine method
#
# Within a day, temperature follows a sine curve from tmin to tmax (Baskerville and
# Emin 1969; the Schlenker-Roberts convention). Degree days above b for that day are
# the time integral of max(T - b, 0) over the day, in degree-days:
#   tmax <= b       0
#   tmin >= b       tavg - b
#   otherwise       ((M - b) * (pi/2 - th) + W * cos(th)) / pi,
#                   M = (tmax + tmin)/2, W = (tmax - tmin)/2, th = asin((b - M) / W)
# Growing degree days 10-29 C = dd(10) - dd(29); extreme degree days = dd(29).

dd_above <- function(tmax, tmin, b) {
  M <- (tmax + tmin) / 2
  W <- (tmax - tmin) / 2
  out <- ifelse(tmax <= b, 0, M - b)
  mid <- tmax > b & tmin < b
  th <- asin(pmin(1, pmax(-1, (b - M[mid]) / W[mid])))
  out[mid] <- ((M[mid] - b) * (pi / 2 - th) + W[mid] * cos(th)) / pi
  out
}

degree_days <- function(tmax, tmin, lo = 10, hi = 29) {
  stopifnot(length(tmax) == length(tmin))
  list(gdd = dd_above(tmax, tmin, lo) - dd_above(tmax, tmin, hi), edd = dd_above(tmax, tmin, hi))
}
