#' Calculate Range of Deltas Based
#'
#' @param num.obs a numeric value for number of observations
#' @param num.continuous the number of continuous variables
#' @param num.possible.cat a number representing the number of combinations possible
#'    from categorical variables or a vector of numbers representing the numbe rof levels for each categorical variable.
#' @param num.bin a numeric value or vector of numeric values for the number of bins
#'    for each continuous variable. If =NA use bin.param to determine the number of bins
#' @param bin.param a numeric value in (0,1) to determine number of bins for continuous
#'    variables to be used if num.bins==NA.
#' @return maximum and minimum delta for the given set up and the number possible combinations
#'
#'
#'
#'
#' @export
#'
delta_range<-function(num.obs,num.continuous,num.possible.cat=NA,
                      num.bin=NULL,bin.param=NA
){
  ### Check Inputs ###
  stopifnot(base::is.numeric(num.obs), length(num.obs) == 1, num.obs > 0)
  stopifnot(base::is.numeric(num.continuous), length(num.continuous) == 1,
            num.continuous >= 0)
  if(base::length(num.possible.cat)==1 && base::is.na(num.possible.cat)==TRUE){
    num.possible.cat=1
  }
  stopifnot(base::is.numeric(num.possible.cat))

  ### Multivariate Number of Bins Vector ###
  ## each entry is the number of bins for the corresponding continuous column
  if (num.continuous > 0) {

    # if there are continuous variables, either num.bin or bin.param must be numeric
    stopifnot(base::is.numeric(num.bin) | base::is.numeric(bin.param))

    if (base::is.numeric(num.bin)) {
      # num.bin must be a single value or a value for each column
      stopifnot(length(num.bin) == 1 | length(num.bin) == num.continuous)
      if (length(num.bin) == 1) {
        num.bin <- base::rep(num.bin, num.continuous)
      }
    } else {
      # if num.bin not supplied, bin.param must be a single value in (0, 1)
      stopifnot(length(bin.param) == 1, bin.param > 0, bin.param < 1)
      num.bin <- base::rep(base::ceiling(num.obs^bin.param), num.continuous)
    }

  } else {
    num.bin <- numeric(0)
  }

  ### Number of Categorical Combinations ###
  ## num.possible.cat is either a single total number of combinations
  ## or a vector of the number of levels for each categorical column
  if (length(num.possible.cat) == 1) {
    K.cat <- num.possible.cat
  } else {
    K.cat <- base::prod(num.possible.cat)   # prod(numeric(0)) = 1 if no categorical columns
  }

  ### Total Number of Combinations ###
  K <- base::prod(num.bin) * K.cat
  stopifnot(K > 0)

  ### Delta Range: 2/K < delta < 1/num.obs ###
  lower <- 2 / K
  upper <- 1 / num.obs

  if (lower >= upper) {
    stop("No valid delta: need K > 2 * num.obs (K = ", K,
         ", num.obs = ", num.obs, ")")
  }

  list(K = K, lower = lower, upper = upper)
}


#' Range of valid bin.param values for a given delta
#'
#' Finds the open interval of \code{bin.param} values for which a given
#' \code{delta} satisfies \code{2 / K < delta < 1 / num.obs}, where \code{K}
#' is the number of possible combinations of column values. The number of
#' bins per continuous column is \code{ceiling(num.obs^bin.param)}, so \code{K}
#' depends on \code{bin.param}.
#'
#' @param num.obs Positive integer. The number of observations.
#' @param num.continuous Non-negative integer. The number of continuous
#'   variables.
#' @param num.possible.cat Numeric. Either a single value giving the total
#'   number of possible combinations of categorical variables, or a vector
#'   giving the number of levels for each categorical column. Use \code{0}
#'   or \code{numeric(0)} if there are no categorical variables.
#' @param delta Positive numeric. The delta value to check.
#'
#' @details
#' \code{K} is computed as \code{prod(num.bin) * K.cat}, where
#' \code{num.bin = ceiling(num.obs^bin.param)} repeated for each continuous
#' column and \code{K.cat} is \code{num.possible.cat} if it is a single value,
#' or the product of its entries otherwise. A \code{delta} that is not less
#' than \code{1 / num.obs} has no valid \code{bin.param}, and an error is
#' raised.
#'
#' The returned interval is open: neither bound is a valid value. The upper
#' bound is always \code{1}, because \code{bin.param} must lie in \eqn{(0, 1)}.
#'
#' @return A list with two elements:
#' \describe{
#'   \item{\code{lower}}{Lower bound of the valid \code{bin.param} interval (excluded).}
#'   \item{\code{upper}}{Upper bound of the valid \code{bin.param} interval (excluded), always \code{1}.}
#' }
#'
#' @examples
#' bin_param_range(num.obs = 100, num.continuous = 2,
#'                 num.possible.cat = c(3, 4), delta = 0.005)
#'
#' # No continuous variables: any bin.param in (0, 1) is valid
#' bin_param_range(num.obs = 100, num.continuous = 0,
#'                 num.possible.cat = c(3, 4), delta = 0.005)
#'
#' @seealso \code{\link{delta_range}}
#' @export
bin_param_range <- function(num.obs, num.continuous, num.possible.cat, delta) {

  ### Check Inputs ###
  stopifnot(base::is.numeric(num.obs), length(num.obs) == 1, num.obs > 1)
  stopifnot(base::is.numeric(num.continuous), length(num.continuous) == 1,
            num.continuous >= 0)
  if(base::length(num.possible.cat)==1 && base::is.na(num.possible.cat)==TRUE){
    num.possible.cat=1
  }
  stopifnot(base::is.numeric(num.possible.cat))
  stopifnot(base::is.numeric(delta), length(delta) == 1, delta > 0)

  ### delta < 1/num.obs does not depend on bin.param ###
  if (delta >= 1 / num.obs) {
    stop("No valid bin.param: delta must be < 1/num.obs")
  }

  ### Categorical combinations ###
  if (length(num.possible.cat) == 1) {
    K.cat <- num.possible.cat
  } else {
    K.cat <- base::prod(num.possible.cat)
  }

  ### No continuous variables: K does not depend on bin.param ###
  if (num.continuous == 0) {
    if (2 / K.cat >= delta) {
      stop("No valid bin.param: need 2/K < delta (K = ", K.cat, ")")
    }
    return(list(lower = 0, upper = 1))
  }

  ### K(b) = ceiling(num.obs^b)^num.continuous * K.cat ###
  ## Need 2 / K(b) < delta, i.e. ceiling(num.obs^b)^num.continuous > t
  t <- (2 / (delta * K.cat))^(1 / num.continuous)
  k <- floor(t)

  ## ceiling(x) > t  <=>  x > floor(t), so need num.obs^b > k
  ## If k < 1, every bin.param in (0, 1) works
  lower <- if (k < 1) 0 else base::log(k) / base::log(num.obs)
  upper <- 1

  if (lower >= upper) {
    stop("No valid bin.param in (0, 1) for these inputs")
  }

  list(lower = lower, upper = upper)
}

