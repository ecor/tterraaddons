#' Soil depth from local curvature (convex)
#'
#' @description
#' Estimates equilibrium soil depth from local topographic curvature,
#' combining a curvature-driven diffusive soil-production balance with
#' an exponential soil production function.
#'
#' @details
#' The local soil production rate is assumed to balance the divergence
#' of the diffusive soil flux driven by curvature:
#' \deqn{P = -\frac{\rho_s}{\rho_r} \, K \, x}
#' where \code{x} is the local curvature (second derivative of
#' elevation), \code{K} is the diffusive soil-transport coefficient and
#' \code{rho_s}, \code{rho_r} are the soil and bedrock bulk densities.
#'
#' Assuming an exponential (Heimsath-type) soil production function
#' \deqn{P = P_0 \exp(-b \, h)}
#' the equilibrium soil depth \code{h} is obtained by inverting the
#' relationship:
#' \deqn{h = \frac{1}{b} \log\left(\frac{P_0}{P}\right)}
#'
#' A finite depth is only defined where \code{P > 0}; elsewhere the
#' result is \code{NA}. Where the inverted depth would be less than
#' \code{h_min}, it is clamped to \code{h_min}.
#'
#' Units are left to the caller, but \code{P0} and \code{K} must be
#' expressed consistently with \code{b} (e.g. \code{P0} in cm/yr,
#' \code{K} in cm^2/yr, \code{b} in cm^-1, giving \code{h} in cm). By
#' default \code{h_min} is expressed in the same units (cm) as the
#' worked examples below.
#'
#' @param x a \code{numeric} vector/array of curvature values, or a
#'   \code{SpatRaster} (see the \pkg{terra} package) of curvature
#'   values.
#' @param P0 numeric. Soil production rate at zero depth.
#' @param b numeric. Soil production decay coefficient (inverse of
#'   length).
#' @param K numeric. Diffusive soil-transport coefficient (length^2 /
#'   time).
#' @param rho_s numeric. Soil bulk density.
#' @param rho_r numeric. Bedrock (regolith parent material) bulk
#'   density.
#' @param h_min numeric. Minimum soil depth. Where the inverted depth
#'   would fall below this value, it is clamped to \code{h_min}.
#'   Default \code{5} (cm).
#' @param ... further arguments passed to methods (for the
#'   \code{SpatRaster} method, passed on to \code{\link[terra]{app}}).
#'
#' @return An object of the same kind as \code{x}: a \code{numeric}
#'   vector when \code{x} is \code{numeric}, or a \code{SpatRaster}
#'   when \code{x} is a \code{SpatRaster}. Contains the estimated soil
#'   depth, \code{NA} where the production rate is non-positive, and
#'   \code{h_min} where the raw estimate would be below \code{h_min}.
#'
#' @references
#' Heimsath, A.M., Dietrich, W.E., Nishiizumi, K., Finkel, R.C. (1997).
#' The soil production function and landscape equilibrium.
#' \emph{Nature}, 388, 358-361. \doi{10.1038/41056}
#'
#' @seealso \code{\link[terra]{app}},\code{\link{soil_depth_concave}}
#' @importFrom terra app
#' @examples
#'
#' P0    <- 77 * (1 / (1000 * 1000))  ## mm/kyr -> m/yr
#' K     <- 50 / (100 * 100)        ## -> cm^2/yr -> m^2/yr(check against source units)
#' rho_r <- 1
#' rho_s <- 0.5 * rho_r
#' b     <- 0.030                   ## cm^-1
#'
#' ## numeric method
#' x <- seq(-0.05, 0.05, length.out = 11)
#' soil_depth_convex(x, P0 = P0, b = b, K = K,
#'                    rho_s = rho_s, rho_r = rho_r, h_min = 5)
#'
#' ## SpatRaster method
#' library(terra)
#' ###ll <- rast(nrows = 10, ncols = 10, vals = runif(100, -0.05, 0.05))
#' elev <- rast(system.file("ex/elev_vinschgau.tif",package="terra"))
#' ll <- laplacian(elev)
#' depth_convex_map <- soil_depth_convex(ll, P0 = P0, b = b, K = K,
#'                                        rho_s = rho_s, rho_r = rho_r,
#'                                        h_min = 5)
#'
#' plet(depth_convex_map,tile="OpenTopoMap")
#' plet(depth_convex_map*(depth_convex_map<200),tile="OpenTopoMap")
#' 
#' 
#'
soil_depth_convex_f <- function(x, P0, b, K, rho_s, rho_r, h_min = 5, ...) {
  production <- -(rho_s / rho_r) * K * x
  h <- ifelse(production > 0, (1 / b) * log(P0 / production), NA_real_)
  h <- ifelse(!is.na(h) & h < h_min, h_min, h)
  h
}




#' @name soil_depth_convex
#' @rdname soil_depth_convex_f
#' @importFrom methods setGeneric setMethod standardGeneric signature
#' @export
setGeneric(
  "soil_depth_convex",
  function(x, P0, b, K, rho_s, rho_r, h_min = 5, ...) {
    standardGeneric("soil_depth_convex")
  }
)

#' @rdname soil_depth_convex_f
#' @aliases soil_depth_convex,numeric-method
setMethod(
  "soil_depth_convex",
  signature(x = "numeric"),function(x, P0, b, K, rho_s, rho_r, h_min = 5, ...) {
    
    soil_depth_convex_f(x, P0, b, K, rho_s, rho_r, h_min = h_min, ...)
  }
)

#' @rdname soil_depth_convex_f
#' @aliases soil_depth_convex,SpatRaster-method
#' @importClassesFrom terra SpatRaster
#' @importFrom terra app
setMethod(
  "soil_depth_convex",
  signature(x = "SpatRaster"),
  function(x, P0, b, K, rho_s, rho_r, h_min = 5, ...) {
    
    terra::app(
      x, fun = soil_depth_convex_f,
      P0 = P0, b = b, K = K, rho_s = rho_s, rho_r = rho_r, h_min = h_min, ...
    )
  }
)



#' @rdname soil_depth_convex_f
#' @aliases soil_depth_convex,matrix
#'

setMethod(
  "soil_depth_convex",
  signature(x = "matrix"),
  function(x, P0, b, K, rho_s, rho_r, h_min = 5, ...) {
    
    sapply(
      x, FUN = soil_depth_convex_f,
      P0 = P0, b = b, K = K, rho_s = rho_s, rho_r = rho_r, h_min = h_min, ...
    )
  }
)
