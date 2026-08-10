#' Data loading: Beijing PM2.5 (Liang et al. 2015)
#'
#' Y = pm2.5 (concentration, response variable)
#' S = TEMP (temperature, confounder/contextual variable -- see the
#'     "A real-data illustration" section of the paper for the rationale)
#' X = DEWP, PRES, Iws, Is, Ir (dew point, pressure, cumulative wind
#'     speed, hours of snow, hours of rain)
#' environment = season (4 levels: DJF/MAM/JJA/SON) or month (12 levels)
#'
#' No subsampling anywhere: each season has ~10,400 observations, each
#' month ~3,500 -- enough to fit directly without trimming the data.

load_pm25 <- function(path = "data/pm25.csv") {
  d <- read.csv(path)
  d <- d[!is.na(d$pm2.5), ]

  season_of <- function(m) {
    c("12" = "DJF", "1" = "DJF", "2" = "DJF",
      "3" = "MAM", "4" = "MAM", "5" = "MAM",
      "6" = "JJA", "7" = "JJA", "8" = "JJA",
      "9" = "SON", "10" = "SON", "11" = "SON")[as.character(m)]
  }

  list(
    X      = as.matrix(d[, c("DEWP", "PRES", "Iws", "Is", "Ir")]),
    Y      = d$pm2.5,
    S      = d$TEMP,
    season = unname(season_of(d$month)),
    month  = sprintf("%02d", d$month)
  )
}
