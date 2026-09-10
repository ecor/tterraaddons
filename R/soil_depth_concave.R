#' Soil depth from contributing area and curvature (concave)
#'
#' @description
#' Estimates soil depth in concave (convergent) terrain from upslope
#' contributing area and local topographic curvature, using a power-law
#' closure of the sediment mass-balance equation. Companion to
#' \code{soil_depth_convex} (the divergent-terrain function), which closes
#' the same mass-balance equation with linear diffusion instead.
#'
#' @details
#' Under a spatially uniform soil production rate, steady sediment flux
#' accumulates (to leading order) linearly with upslope contributing area
#' \code{a}. Closing the mass balance with a power-law transport relation,
#' rather than the linear diffusion used on divergent ground, and inverting
#' for soil depth gives:
#' \deqn{h = C \, a^m \, x^n}
#' where \code{x} is local curvature, restricted to \code{x > 0} (concave /
#' convergent ground; compare the sign convention of \code{x} used in
#' \code{soil_depth_convex}, where production requires \code{x < 0}).
#' \code{C}, \code{m}, \code{n} are site-specific coefficients with no
#' universal value -- they are not known a priori for any site, and must be
#' calibrated locally, e.g. by log-log regression of measured/mapped soil
#' depth against \code{log(a)} and \code{log(x)} on concave cells:
#' \code{lm(log(h) ~ log(a) + log(x))}.
#'
#' The closest published formalizations of this two-regime (diffusive
#' hillslope / power-law valley) approach are Pelletier and Rasmussen (2009)
#' and Liu et al. (2013); an independently documented \code{m = 1} baseline
#' case appears in the related shallow-landslide wetness index of
#' Montgomery and Dietrich (1994), where specific catchment area enters
#' linearly. \code{a} and \code{x} should be checked for collinearity
#' (e.g. \code{cor(log(a), log(x))}, or a variance inflation factor) before
#' trusting \code{m} and \code{n} individually: contributing area and
#' curvature both tend to increase together moving down a convergent flow
#' line, and the two exponents can be poorly separable from curvature-and-
#' area data alone. If collinearity is severe, fit a single combined index
#' (e.g. \code{a * x}) instead of separating \code{m} and \code{n}.
#'
#' A finite depth is only defined where \code{x > 0} and \code{a > 0};
#' elsewhere the result is \code{NA}. Where the computed depth would be
#' less than \code{h_min}, it is clamped to \code{h_min}, consistent with
#' \code{soil_depth_convex}.
#'
#' Units are left to the caller, but must be internally consistent. Because
#' the relationship is a pure power law, changing the unit of \code{a}
#' (e.g. m^2 vs cm^2) only rescales the fitted \code{C}, not \code{m} or
#' \code{n}; \code{x} should be expressed in the same length unit as
#' \code{h} (e.g. both in cm), matching the convention used in
#' \code{soil_depth_convex}.
#'
#' @param a a \code{numeric} vector/array, \code{matrix}, or
#'   \code{SpatRaster} of upslope contributing area values (e.g. from a
#'   flow-accumulation algorithm), matching the type/shape of \code{x}.
#' @param x a \code{numeric} vector/array, \code{matrix}, or
#'   \code{SpatRaster} of curvature values (see \code{soil_depth_convex}).
#' @param C numeric. Power-law scale coefficient.
#' @param m numeric. Contributing-area exponent.
#' @param n numeric. Curvature exponent.
#' @param h_min numeric. Minimum soil depth; values below this are clamped
#'   to \code{h_min}. Default \code{5} (cm), matching
#'   \code{soil_depth_convex}.
#' @param ... further arguments passed to methods (for the
#'   \code{SpatRaster} method, passed on to \code{\link[terra]{lapp}}).
#'
#' @return An object of the same kind as \code{a}/\code{x}: a \code{numeric}
#'   vector, \code{matrix}, or \code{SpatRaster} of estimated soil depth,
#'   \code{NA} where undefined (divergent/planar ground), and \code{h_min}
#'   where the raw estimate would be below \code{h_min}.
#'
#' @references
#' Dietrich, W.E., Wilson, C.J., Reneau, S.L. (1986). Hollows, colluvium,
#' and landslides in soil-mantled landscapes. In \emph{Hillslope Processes}
#' (Abrahams, A.D., ed.), Allen and Unwin, 361-388. Foundational conceptual
#' model of convergent, linear-in-contributing-area colluvial infilling
#' punctuated by episodic (landslide) evacuation -- the physical basis for
#' the \eqn{\bar q_s \approx p\,a} accumulation argument underlying
#' \code{soil_depth_concave}.
#'
#' Dietrich, W.E., Reiss, R., Hsu, M.-L., Montgomery, D.R. (1995). A
#' process-based model for colluvial soil depth and shallow landsliding
#' using digital elevation data. \emph{Hydrological Processes}, 9(3-4),
#' 383-400. \doi{10.1002/hyp.3360090311} First DEM-based operationalization
#' of the hollow-filling model, coupling convergent contributing-area-driven
#' infilling with an infinite-slope stability threshold.
#'
#' Pelletier, J.D., Rasmussen, C. (2009). Geomorphically based predictive
#' mapping of soil thickness in upland watersheds. \emph{Water Resources
#' Research}, 45, W09417. \doi{10.1029/2008WR007319} Closest published
#' two-regime model (diffusive on hillslopes, contributing-area-driven in
#' valleys) to the formulation used here; exact fitted exponents were not
#' independently verified for this function's documentation (paywalled) --
#' consult the paper directly for site-specific values before treating any
#' number from it as a default.
#'
#' Liu, B. et al. (2013). A simple geomorphic-based analytical model for
#' predicting the spatial distribution of soil thickness in headwater
#' hillslopes and catchments. \emph{Water Resources Research}, 49.
#' \doi{10.1002/2013WR013834} Same caveat on unverified exponents as above.
#'
#' Montgomery, D.R., Dietrich, W.E. (1994). A physically based model for
#' the topographic control on shallow landsliding. \emph{Water Resources
#' Research}, 30(4), 1153-1171. \doi{10.1029/93WR02979} Independently
#' verifiable \eqn{m=1} baseline: specific catchment area enters linearly
#' in the SHALSTAB/TOPMODEL-style wetness index for the same convergent
#' hollows.
#'
#' Patton, N.R., Lohse, K.A., Godsey, S.E., Crosby, B.T., Seyfried, M.S.
#' (2018). Predicting soil thickness on soil mantled hillslopes. \emph{Nature
#' Communications}, 9, 3329. \doi{10.1038/s41467-018-05743-y} Contrasting
#' empirical result: a \emph{linear} thickness-curvature relation (no area
#' term, no power law) outperformed power-law and logarithmic alternatives
#' at their study sites -- a reminder that Eq. \eqn{h=Ca^mx^n} is a
#' hypothesis to test locally, not a settled result.
#'
#' Note (standalone sourcing only, not relevant once this lives in a built
#' package with a proper NAMESPACE): the \code{SpatRaster,SpatRaster} method
#' below registers against the \code{terra} S4 class \code{SpatRaster}. If
#' this file is \code{source()}d directly rather than loaded as part of a
#' package, make sure \code{library(terra)} (or at least
#' \code{requireNamespace("terra")}) runs \emph{before} sourcing it, or
#' \code{setMethod()} will warn "no definition for class SpatRaster" (the
#' method still ends up dispatching correctly once \code{terra} is loaded,
#' but the warning is easy to mistake for a real error).
#'
#' @seealso \code{\link{soil_depth_convex}}, \code{\link[terra]{lapp}}
#' @importFrom terra lapp
#' @examples
#'
#' ## toy calibration constants -- theoretical baseline only, NOT literature
#' ## values (see Details); calibrate locally for a real site.
#' C <- 100; m <- 0.5; n <- 0.5
#'
#' ## numeric method
#' set.seed(109)
#' a <- 10^runif(11, 2, 5)
#' x <- 10^runif(11, -5, -3)
#' soil_depth_concave(a, x, C = C, m = m, n = n, h_min = 5)
#'
#' ## SpatRaster method (area_r would normally come from a flow-accumulation
#' ## algorithm on the same DEM used to derive the curvature raster)
#' 
#' library(terra)
#' elev   <- rast(system.file("ex/elev_vinschgau.tif", package = "terra"))
#' ll     <- laplacian(elev)
#' flowdir_r <- flowDir(elev)
#' area_r <- flowAccumulation(flowdir_r,weight=cellSize(elev))  
#' depth_concave_map <- soil_depth_concave(area_r, ll, C = C, m = m, n = n,
#'                                          h_min = 5)
#' plet(depth_concave_map, tile = "OpenTopoMap")
#' 
#' 
#' ## CONVEX AREAS
#' 
#' P0    <- 77 * (1 / (1000 * 1000))  ## mm/kyr -> m/yr
#' K     <- 50 / (100 * 100)        ## -> cm^2/yr -> m^2/yr(check against source units)
#' rho_r <- 1
#' rho_s <- 0.5 * rho_r
#' b     <- 0.030                   ## cm^-1
#'
#' depth_convex_map <- soil_depth_convex(ll, P0 = P0, b = b, K = K,
#'                                        rho_s = rho_s, rho_r = rho_r,
#'                                        h_min = 5)
#' 
#' depth_map <- mosaic(depth_concave_map,depth_convex_map)
#' plet(depth_map, tile = "OpenTopoMap")
#' 
#' 
soil_depth_concave_f <- function(a, x, C, m, n, h_min = 5, ...) {
  valid <- x > 0 & a > 0
  h <- ifelse(valid, C * a^m * x^n, NA_real_)
  h <- ifelse(!is.na(h) & h < h_min, h_min, h)
  h
}


#' @name soil_depth_concave
#' @rdname soil_depth_concave_f
#' @importFrom methods setGeneric setMethod standardGeneric signature
#' @export
setGeneric(
  "soil_depth_concave",
  function(a, x, C, m, n, h_min = 5, ...) {
    standardGeneric("soil_depth_concave")
  }
)

#' @rdname soil_depth_concave_f
#' @aliases soil_depth_concave,numeric,numeric-method
setMethod(
  "soil_depth_concave",
  signature(a = "numeric", x = "numeric"),
  function(a, x, C, m, n, h_min = 5, ...) {
    
    soil_depth_concave_f(a, x, C, m, n, h_min = h_min, ...)
  }
)

#' @rdname soil_depth_concave_f
#' @aliases soil_depth_concave,SpatRaster,SpatRaster-method
#' @importClassesFrom terra SpatRaster
#' @importFrom terra lapp
setMethod(
  "soil_depth_concave",
  signature(a = "SpatRaster", x = "SpatRaster"),
  function(a, x, C, m, n, h_min = 5, ...) {
    
    terra::lapp(
      c(a, x), fun = soil_depth_concave_f,
      C = C, m = m, n = n, h_min = h_min, ...
    )
  }
)

#' @rdname soil_depth_concave_f
#' @aliases soil_depth_concave,matrix,matrix-method
setMethod(
  "soil_depth_concave",
  signature(a = "matrix", x = "matrix"),
  function(a, x, C, m, n, h_min = 5, ...) {
    
    ## base arithmetic and ifelse() preserve the shape of matrix inputs
    ## directly, so no reshaping (e.g. sapply + matrix()) is needed here.
    soil_depth_concave_f(a, x, C, m, n, h_min = h_min, ...)
  }
)
