#' @title US real GDP data 1947Q2 - 2026Q3
#'
#' @description Quarterly US real gross domestic product (FRED series GDPC1, billions of
#' chained 2017 dollars, seasonally adjusted annual rate) from 1947Q2 to 2026Q3, as retrieved
#' in December 2026. Earlier versions of the package held the series up to 2024Q2, as
#' retrieved in September 2024 and used in Rodriguez-Rondon & Dufour (2026a); the whole
#' series has been revised since.
#'
#' @format A data frame with 318 rows:
#' \describe{
#'   \item{Date}{First day of the quarter}
#'   \item{RGDP}{US real GDP}
#'   \item{RGDP_gr}{Quarterly growth of US real GDP in percent (100 times the log difference)}
#' }
#' @source \url{https://fred.stlouisfed.org/series/GDPC1}
#' @references U.S. Bureau of Economic Analysis, Real Gross Domestic Product [GDPC1], retrieved from FRED, Federal Reserve Bank of St. Louis; \emph{\url{https://fred.stlouisfed.org/series/GDPC1}}, December, 2026.
#' @references Rodriguez-Rondon, G., & Dufour, J.-M. 2026a. "Monte Carlo Likelihood-Ratio Tests for Markov Switching Models." \emph{Bank of Canada Staff Working Paper}, No. 2026-23. doi: 10.34989/swp-2026-23.
"USRGDP"
# ----------------------------------------------------------------------------- #
#' @title US real GNP data 1947Q2 - 2026Q3
#'
#' @description Quarterly US real gross national product (FRED series GNPC96, billions of
#' chained 2017 dollars, seasonally adjusted annual rate) from 1947Q2 to 2026Q3, as retrieved
#' in December 2026. It extends the real GNP series of \code{\link{hamilton84GNP}} and
#' \code{\link{chp10GNP}} with current data. Earlier versions of the package held nominal GNP
#' (FRED series GNP) up to 2024Q2 under this name; that series was used in Rodriguez-Rondon &
#' Dufour (2026a).
#'
#' @format A data frame with 318 rows:
#' \describe{
#'   \item{Date}{First day of the quarter}
#'   \item{GNP}{US real GNP}
#'   \item{GNP_gr}{Quarterly growth of US real GNP in percent (100 times the log difference)}
#' }
#' @source \url{https://fred.stlouisfed.org/series/GNPC96}
#' @references U.S. Bureau of Economic Analysis, Real Gross National Product [GNPC96], retrieved from FRED, Federal Reserve Bank of St. Louis; \emph{\url{https://fred.stlouisfed.org/series/GNPC96}}, December, 2026.
#' @references Rodriguez-Rondon, G., & Dufour, J.-M. 2026a. "Monte Carlo Likelihood-Ratio Tests for Markov Switching Models." \emph{Bank of Canada Staff Working Paper}, No. 2026-23. doi: 10.34989/swp-2026-23.
"USGNP"
# ----------------------------------------------------------------------------- #
#' @title Carrasco, Hu, & Ploberger 2010 GNP data
#'
#' @description This data is the extension of the GNP series used in CHP (2014), Econometrica. This series ranges from
#' 1951Q2 to 2010Q4.
#'
#' @format
#' \describe{
#'   \item{Date}{Vector of dates}
#'   \item{GNP}{US GNP series}
#'   \item{GNP_gr}{log difference of US GNP series}
#' }
#' @source \url{https://www.econometricsociety.org/content/supplement-optimal-test-markov-switching-parameters}
#' 
#' @references Carrasco, Marine, Liang Hu, and Werner Ploberger. 2014. “Optimal test for Markov switching parameters.” \emph{Econometrica} 82 (2): 765–784.
"chp10GNP"
# ----------------------------------------------------------------------------- #
#' @title Hamilton 1984 & Hansen 1992 GNP data
#'
#' @description This data set is used in Hansen (1992) to test the US GNP model proposed by
#' Hamilton (1989). This series ranges from 1951Q2 to 1984Q4.
#'
#' @format
#' \describe{
#'   \item{Date}{Vector of dates}
#'   \item{GNP}{US GNP series}
#'   \item{GNP_gr}{US GNP log difference}
#' }
#' @source \url{https://www.ssc.wisc.edu/~bhansen/progs/jae_92.html}
#' 
#' @references Hansen, Bruce E. 1992. “The likelihood ratio test under nonstandard conditions: testing the Markov switching model of GNP.” \emph{Journal of applied Econometrics} 7 (S1): S61–S82.
#' @references Hamilton, James D. 1989. “A new approach to the economic analysis of nonstationary time series and the business cycle.” \emph{Econometrica} 57 (2): 357–384.
"hamilton84GNP"
