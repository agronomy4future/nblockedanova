#' Sample Size Calculation for Blocked ANOVA Designs
#'
#' Computes power-based sample size requirements for blocked experimental
#' designs using one-way or multi-factor analysis of variance (ANOVA).
#' The function supports fixed block structures, unbalanced designs,
#' and estimation of required replication per experimental plot for
#' main effects or interactions.
#'
#' Effect size is calculated using a data-driven approach based on
#' variability among blocks relative to variability among the finest
#' experimental units (factor combinations within blocks), making the
#' function suitable for agricultural and biological field experiments.
#'
#' @param data A data frame containing the response variable, factor(s),
#'   and block variable.
#' @param response A numeric response variable (unquoted).
#' @param factors A character vector giving the names of fixed-effect
#'   factor columns (e.g. \code{c("Treatment")} or
#'   \code{c("Treatment", "Season")}).
#' @param block A blocking factor (unquoted).
#' @param effect A character string specifying the effect to be powered.
#'   Use a single factor name for main effects (e.g. \code{"Treatment"})
#'   or colon-separated names for interactions
#'   (e.g. \code{"Treatment:Season"}).
#' @param alpha Significance level for the ANOVA F-test (default = 0.05).
#' @param power Desired statistical power (default = 0.85).
#' @param digits Number of decimal places used when reporting effect size.
#' @param treatment_for_blocks Optional character string specifying which
#'   factor should be used to summarize blocks per treatment. If \code{NULL},
#'   the first element of \code{factors} is used by default.
#'
#' @return A list with the following components:
#' \describe{
#'   \item{powered_effect}{The effect for which power was calculated.}
#'   \item{effect_size_f}{Estimated Cohen's \emph{f} effect size.}
#'   \item{No_total_blocks}{Total number of blocks represented in the data.}
#'   \item{No_blocks_per_treatment}{Number of blocks per treatment level.}
#'   \item{total_experimental_units}{Minimum total number of experimental
#'     units required to achieve the specified power.}
#'   \item{samples_per_plot}{Required number of experimental units per
#'     plot (factor combination within block).}
#' }
#'
#' @details
#' The function assumes fixed blocks and fixed treatment effects.
#' Power calculations are based on \code{\link[WebPower]{wp.kanova}}.
#' When multiple factors are supplied, power is calculated for the
#' specified main effect or interaction while accounting for additional
#' design complexity.
#'
#' @examples
#' ## install the package
#' if(!require(remotes)) install.packages("remotes")
#' if (!requireNamespace("nblockedanova", quietly= TRUE)) {
#'  remotes::install_github("agronomy4future/nblockedanova", force= TRUE)
#' }
#' library(remotes)
#' library(nblockedanova)
#'
#' ## data example
#' df= tibble::tibble(
#'     block= rep(c("I", "II", "III", "IV", "I", "II", "III"), rep(9:8, c(6L, 1L))),
#'     fertilizer= rep(c("N0", "N1"), c(36L, 26L)),
#'     herbicide= c("h1", "h2", "h3", "h1", "h2", "h3", "h1", "h2", "h3", "h1", "h2",
#'             "h3", "h1", "h2", "h3", "h1", "h2", "h3", "h1", "h2", "h3", "h1",
#'             "h2", "h3", "h1", "h2", "h3", "h1", "h2", "h3", "h1", "h2", "h3",
#'             "h1", "h2", "h3", "h1", "h2", "h3", "h1", "h2", "h3", "h1", "h2",
#'             "h3", "h1", "h2", "h3", "h1", "h2", "h3", "h1", "h2", "h3", "h1",
#'             "h2", "h3", "h1", "h2", "h3", "h2", "h3"),
#'     yield= c(46.9, 90.8, 37.8, 69.8, 71.5, 16.8, 79, 78.2, 35.3, 17.9, 34.4, 53.8,
#'              41.2, 31.7, 48.8, 33, 46.8, 66.2, 29.5, 46.3, 27, 43.2, 28.5, 25.8, 25.3,
#'              39.7, 40.7, 8.6, 46.2, 28.1, 5.3, 34, 12.6, 14.7, 25.9, 18.7, 2.1, 7.2,
#'              3.3, 7, 12.5, 19.9, 10, 14.4, 15.4, 1.3, 15.2, 12.5, 6, 7.7, 9.8, 7.3,
#'              11.8, 6.2, 4.9, 1.9, 0.6, 2, 5.6, 1.9, 5, 1.2))
#'
#' ## run code
#' sample_size= nblockedanova(
#'               data= df,
#'               response= yield,
#'               factor= c("fertilizer"),
#'               block= block,
#'               effect= "fertilizer"
#'               )
#' print(sample_size)
#'
#' ## Two factors with interaction
#' sample_size= nblockedanova(
#'               data= df,
#'               response= yield,
#'               factor= c("fertilizer", "herbicide"),
#'               block= block,
#'               effect= "fertilizer:herbicide"
#'               )
#' print(sample_size)
#'
#' □ https://github.com/agronomy4future/nblockedanova
#'
#' - All Rights Reserved © J.K Kim (kimjk@agronomy4future.com)
#'
#' @export
nblockedanova= function(data, response, factor, block,
                        effect,
                        alpha= 0.05, power= 0.85,
                        digits= 4,
                        treatment_for_blocks= NULL) {

  ## ---- package check ----
  if(!require(pwr)) install.packages("pwr")
  library(pwr)
  if(!require(WebPower)) install.packages("WebPower")
  library(WebPower)

  ## ---- NSE handling ----
  response= deparse(substitute(response))
  block= deparse(substitute(block))

  if (!is.character(factor)) {
    stop("'factor' must be a character vector of column names,
         e.g. c('Treatment','Season')")
  }

  ## ---- auto-detect treatment_for_blocks ----
  if (is.null(treatment_for_blocks)) {
    treatment_for_blocks= factor[1]
  }

  if (!treatment_for_blocks %in% names(data)) {
    stop("Treatment factor used for block counting not found in data.")
  }

  ## ---- clean data ----
  data= data[complete.cases(data[, c(response, factor, block)]), ]

  ## ---- block information (design metadata) ----
  No_blocks_per_treatment= tapply(
    data[[block]],
    data[[treatment_for_blocks]],
    function(x) length(unique(x))
  )

  No_total_blocks= sum(No_blocks_per_treatment)

  ## ---- means and effect size (original logic preserved) ----
  u= mean(data[[response]])

  ## finest experimental units = factors × block
  cell_means= aggregate(
    data[[response]],
    by= data[, c(factor, block), drop = FALSE],
    FUN= mean
  )

  ng= nrow(cell_means)   # number of plots

  ## block means
  block_means= aggregate(
    data[[response]],
    by= list(Block= data[[block]]),
    FUN= mean
  )$x

  ## between-block SD
  ob= sqrt(mean((block_means - u)^2))

  ## within-cell SD (same definition as your original function)
  ow= sqrt(mean((cell_means$x - u)^2))

  ## effect size
  f= ob / ow

  ## ---- degrees of freedom for powered effect ----
  effect_vars= strsplit(effect, ":")[[1]]

  effect_df= prod(sapply(effect_vars, function(v)
    length(unique(data[[v]])) - 1
  ))

  ## ---- power calculation ----
  pwr_res= WebPower::wp.kanova(
    ndf= effect_df,
    f= f,
    ng= ng,
    alpha= alpha,
    power= power
  )

  total_units= ceiling(pwr_res$n)

  ## ---- OUTPUT (field-safe terminology) ----
  list(
    powered_effect= effect,
    effect_size_f= round(f, digits),
    No_total_blocks= No_total_blocks,
    No_blocks_per_treatment= No_blocks_per_treatment,
    total_experimental_units= total_units,
    samples_per_plot= ceiling(total_units / ng)
  )
}

# All Rights Reserved © J.K Kim (kimjk@agronomy4future.com). Last updated on 12/15/2025
