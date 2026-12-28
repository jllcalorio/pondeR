#' @title Analytic Hierarchy Process and Fuzzy AHP
#'
#' @description
#' Turns pairwise comparisons into priority weights with the analytic hierarchy
#' process (AHP; Saaty, 1980) or its fuzzy extensions, for one decision maker or
#' a group. It handles criteria, any number of subcriteria levels, and
#' alternatives, which can be compared in pairs or scored directly. Judgments
#' can be single numbers on Saaty's 1-9 scale or triangular fuzzy numbers.
#'
#' Group judgments are combined with the geometric mean, arithmetic mean, median,
#' or range, either before the weights are derived or after. Every comparison set
#' gets a consistency check, groups also get a consensus index, and
#' \code{sensitivity = TRUE} shows how far the weights and judgments can move
#' before the ranking changes. The sensitivity analysis works the same way for
#' ordinary and fuzzy AHP.
#'
#' @param x The comparisons of the criteria (or of any single set of items), as
#'   one of:
#'   \itemize{
#'     \item a square matrix or data frame, where row \emph{i}, column \emph{j}
#'       says how many times more important item \emph{i} is than item \emph{j}.
#'       Items are named by the row or column names, or by a first column of
#'       names. One triangle may be left \code{NA}; it is filled with the
#'       reciprocals.
#'     \item an \emph{n} x \emph{n} x 3 array of triangular fuzzy numbers
#'       (lower, middle, upper).
#'     \item a list of such matrices or arrays, one per respondent. The names of
#'       the list name the respondents.
#'     \item a survey data frame with one row per respondent and one column per
#'       comparison, named \code{"A vs B"}. The value \code{3} means A is 3 times
#'       as important as B; \code{1/3} or \code{-3} means B is 3 times as
#'       important as A. Other columns are ignored.
#'   }
#'   Cells may also be text, such as \code{"1/3"}, or \code{"2, 3, 4"} for a
#'   triangular fuzzy number.
#' @param subcriteria Optional named list with the comparisons of the
#'   subcriteria, each in any of the formats of \code{x}. Each name is the parent
#'   criterion. A subcriterion can itself be a parent, for deeper hierarchies.
#'   Every criterion needs its own name. Default: \code{NULL}.
#' @param alternatives Optional alternatives to rank. Either a named list with
#'   the comparisons of the alternatives under each lowest-level criterion (in
#'   any of the formats of \code{x}), or a table of scores with one row per
#'   alternative and one column per lowest-level criterion. Scores must be
#'   non-negative, with higher values better, so invert a cost first (for
#'   example \code{1 / price}). Other numeric columns are ignored. Default:
#'   \code{NULL} (weights only).
#' @param fuzzy Logical. If \code{TRUE}, single-number judgments are turned into
#'   triangular fuzzy numbers with \code{fuzzy_scale}. Fuzzy judgments or a
#'   fuzzy-only \code{method} switch it on. Default: \code{FALSE}.
#' @param method How weights are derived from a comparison matrix. Default
#'   (\code{NULL}): the most widely used method, \code{"eigen"} for AHP and
#'   \code{"extent"} for fuzzy AHP.
#'
#'   For AHP: \code{"eigen"}, the principal eigenvector (Saaty, 1980);
#'   \code{"geometric"}, the row geometric mean, also known as logarithmic least
#'   squares (Crawford and Williams, 1985); or \code{"arithmetic"}, the mean of
#'   the normalized columns.
#'
#'   For fuzzy AHP: \code{"extent"}, extent analysis (Chang, 1996);
#'   \code{"geometric"}, the fuzzy geometric mean (Buckley, 1985);
#'   \code{"lambda_max"}, the Lambda-Max method (Csutora and Buckley, 2001);
#'   \code{"llsm"}, fuzzy logarithmic least squares (van Laarhoven and Pedrycz,
#'   1983; Wang et al., 2006); \code{"fpp"}, fuzzy preference programming
#'   (Mikhailov, 2003); or \code{"lfpp"}, logarithmic fuzzy preference
#'   programming (Wang and Chin, 2011).
#' @param fuzzy_scale How a judgment becomes a triangular fuzzy number (lower,
#'   middle, upper): \code{"saaty"} (default) maps 1 to (1, 1, 1), 2 to 8 to
#'   (\emph{a} - 1, \emph{a}, \emph{a} + 1), and 9 to (9, 9, 9);
#'   \code{"linguistic"} is the half-unit scale often paired with extent analysis
#'   (Bozbura et al., 2007), which maps 1, 3, 5, 7 and 9 to (1, 1, 1),
#'   (1, 3/2, 2), (3/2, 2, 5/2), (2, 5/2, 3) and (5/2, 3, 7/2). To use the scale
#'   of your own questionnaire, supply a data frame with the columns
#'   \code{code}, \code{l}, \code{m} and \code{u}. Judgments between two codes
#'   are interpolated.
#' @param defuzzify How a fuzzy weight (\emph{l}, \emph{m}, \emph{u}) becomes a
#'   single number, for methods \code{"geometric"}, \code{"lambda_max"} and
#'   \code{"llsm"}: \code{"centroid"} (default), \eqn{(l + m + u)/3};
#'   \code{"graded_mean"}, \eqn{(l + 4m + u)/6}; or \code{"integral"}, the total
#'   integral value of a neutral decision maker, \eqn{(l + 2m + u)/4} (Liou and
#'   Wang, 1992). The other fuzzy methods give single numbers directly.
#' @param aggregate What is combined across respondents: \code{"judgments"}
#'   (default) combines the comparison matrices and then derives one set of
#'   weights, for a group acting as one; \code{"priorities"} derives each
#'   respondent's weights and combines those, for a group of separate
#'   individuals (Forman and Peniwati, 1998).
#' @param average How respondents are combined: \code{"geometric"} (default),
#'   \code{"arithmetic"}, \code{"median"}, or \code{"min_max"}. The last keeps the
#'   lowest lower limit, the geometric mean of the middles and the highest upper
#'   limit; it needs fuzzy judgments and \code{aggregate = "judgments"}.
#' @param expert_weights Optional numeric vector of respondent weights, such as
#'   years of experience, for the geometric or arithmetic mean. Name it by
#'   respondent, or give one value per respondent in the order of \code{x}. It is
#'   rescaled to sum to 1. Default: \code{NULL} (equal weights).
#' @param id Optional single string naming the column that identifies the
#'   respondents in survey data frames. Default: \code{NULL}, which names them
#'   R1, R2, and so on, in row order.
#' @param cr_max The largest acceptable consistency ratio. Default: \code{0.10}
#'   (Saaty, 1980).
#' @param exclude_inconsistent Logical. If \code{TRUE}, a respondent whose
#'   consistency ratio exceeds \code{cr_max} is left out of the group result for
#'   that comparison set. Default: \code{FALSE}.
#' @param synthesis How the alternatives' scores are put together:
#'   \code{"distributive"} (default) weights priorities that sum to 1 under each
#'   criterion; \code{"ideal"} divides them by the best alternative's priority
#'   first, so that adding or removing a weak alternative does not reverse ranks
#'   (Millet and Saaty, 2000); \code{"multiplicative"} takes the weighted
#'   geometric mean (Lootsma, 1993).
#' @param sensitivity Logical. If \code{TRUE}, runs the sensitivity analysis.
#'   Default: \code{FALSE}.
#' @param n_sim Number of simulated sets of judgments for the sensitivity
#'   analysis. Default: \code{1000}, which takes seconds for a few respondents
#'   and up to a minute or so for 30; lower it for a quick look.
#' @param noise Largest random change to a judgment in the simulation, in steps
#'   of the 1-9 scale. Default: \code{0.5}, the rounding error of a whole-number
#'   answer (Goepel, 2018).
#' @param seed A single integer passed to \code{\link[base]{set.seed}} for a
#'   reproducible simulation. Default \code{NULL} leaves the random number
#'   generator alone.
#'
#' @details
#' \strong{Judgments.} Saaty's scale runs from 1 (equal importance) through 3
#' (moderate), 5 (strong) and 7 (very strong) to 9 (extreme importance). A
#' matrix whose two halves disagree is used as typed, with a warning; this
#' happens when judgments were averaged arithmetically beforehand. Comparisons
#' left blank by a respondent are filled in with the ratio of the weights that
#' best fit the answers given (logarithmic least squares; Bozoki et al., 2010),
#' and the random index is lowered to match (Agoston and Csato, 2022). A
#' respondent whose answers do not link all the items is left out of that
#' comparison set.
#'
#' \strong{Choosing a method.} For AHP the methods agree closely when judgments
#' are consistent. With \code{method = "geometric"} and geometric averaging,
#' combining judgments or priorities gives the same weights. For fuzzy AHP,
#' extent analysis is the most common choice, but it can give a weight of exactly
#' 0 to a criterion that matters (Wang et al., 2008); \code{"geometric"} avoids
#' this. \code{"fpp"} and \code{"lfpp"} use the comparisons above the diagonal.
#' With \code{"fpp"} the weights can therefore depend on the order of the items,
#' which \code{"lfpp"} was proposed to correct. Both can have several equally good
#' solutions, in which case the middle one is used. The value of fuzzy AHP over
#' ordinary AHP is debated (Saaty and Tran, 2007; Zhu, 2014), so it is worth
#' reporting both.
#'
#' \strong{Groups.} The geometric mean keeps combined judgments reciprocal (Aczel
#' and Saaty, 1983), so it is the default. So does the median, taken on the log
#' scale, which is less affected by extreme answers. The arithmetic mean is taken
#' cell by cell over the whole matrix, as in Chang (1996), and gives a matrix
#' that is only roughly reciprocal. The consensus
#' index compares the weights of the respondents through Shannon entropy; it runs
#' from 0 (no consensus) to 1 (identical weights), and is read as very low (up to
#' 0.50), low (0.65), moderate (0.75), high (0.85) or very high (Goepel, 2018).
#'
#' \strong{Consistency.} With \eqn{\lambda_{max}} the largest eigenvalue of an
#' \emph{n} x \emph{n} matrix, the consistency index is \eqn{CI = (\lambda_{max}
#' - n)/(n - 1)} and the consistency ratio is \eqn{CR = CI/RI}, where RI is
#' Saaty's random index (for \eqn{n > 15}, the fit of Alonso and Lamata, 2006).
#' Two items are always consistent. The geometric consistency index (GCI) suits
#' \code{method = "geometric"}: 0.31 (\emph{n} = 3), 0.35 (\emph{n} = 4) and 0.37
#' (larger \emph{n}) correspond to \code{CR = 0.10} (Aguaron and Moreno-Jimenez,
#' 2003). For fuzzy judgments these use the middle values, and two more ratios
#' follow Gogus and Boucher (1998) for up to 10 items: one for the middle values
#' and one for the limits \eqn{\sqrt{l u}}, each with its own random index. Both
#' should be at most 0.10. The programming methods also report \eqn{\lambda}: 1
#' means the weights meet every fuzzy judgment fully, 0 or less that the
#' judgments conflict.
#'
#' \strong{Hierarchies.} A global weight is the local weight multiplied by the
#' global weight of the parent. Fuzzy weights are turned into single numbers
#' within each comparison set before they are multiplied.
#'
#' \strong{Sensitivity.} Two analyses are run. The first needs alternatives, and
#' moves the weight of one criterion from 0 to 1 while the others keep their
#' proportions. It reports the range of weights over which the best alternative
#' stays first, the smallest change that puts another first, and the smallest
#' change that swaps any two alternatives. As in Triantaphyllou and Sanchez
#' (1997), a change is a percentage of the criterion's weight before the weights
#' are rescaled to sum to 1, and the criterion that needs the smallest change is
#' the most critical one. The second analysis moves all judgments at random by up
#' to \code{noise} steps, \code{n_sim} times, and repeats the whole analysis each
#' time. It reports the spread of the weights and scores and how often each rank
#' stayed the same.
#'
#' @return A list of class \code{"run_ahp"}:
#' \describe{
#'   \item{\code{weights}}{One row per criterion: \code{Criterion}, \code{Weight}
#'     and \code{Rank}. With subcriteria: \code{Level}, \code{Parent},
#'     \code{Criterion}, \code{Local weight}, \code{Local rank},
#'     \code{Global weight} and \code{Global rank} (among the lowest-level
#'     criteria). Fuzzy methods with fuzzy weights add \code{Fuzzy lower},
#'     \code{Fuzzy middle} and \code{Fuzzy upper}, the local fuzzy weight (the
#'     synthetic extent for \code{method = "extent"}).}
#'   \item{\code{alternatives}}{\code{Alternative}, \code{Score} (sums to 1) and
#'     \code{Rank}. \code{NULL} without alternatives.}
#'   \item{\code{priorities}}{The alternatives' priorities under each lowest-level
#'     criterion, one column per criterion. \code{NULL} without alternatives.}
#'   \item{\code{consistency}}{One row per comparison set, and per respondent for
#'     group data: \code{Comparison}, \code{Respondent}, \code{Items},
#'     \code{Lambda max}, \code{CI}, \code{RI}, \code{CR}, \code{GCI},
#'     \code{Fuzzy CR (middle)} and \code{Fuzzy CR (limits)} (fuzzy judgments
#'     only), \code{Fit (lambda)} (programming methods only), \code{Used}
#'     (\code{exclude_inconsistent = TRUE} only), and \code{Interpretation},
#'     which names the judgment to reconsider when the CR is too high.}
#'   \item{\code{consensus}}{For group data, one row per comparison set:
#'     \code{Comparison}, \code{Respondents}, \code{Consensus} and
#'     \code{Interpretation}.}
#'   \item{\code{respondents}}{For group data, each respondent's local weights,
#'     one row per respondent and one column per criterion, ready for further
#'     analysis such as \code{\link{run_diff}}.}
#'   \item{\code{sensitivity}}{A list with \code{criteria}, the
#'     one-criterion-at-a-time analysis (alternatives only), and
#'     \code{simulation}, the simulation. \code{NULL} unless
#'     \code{sensitivity = TRUE}.}
#'   \item{\code{comparisons}}{For each comparison set, the combined
#'     \code{judgments} (\code{NULL} when priorities were combined), the
#'     \code{weights}, the \code{fuzzy} weights and the \code{individual} weights
#'     of the respondents who were used. \code{\link{plot_ahp}} draws from these.}
#'   \item{\code{parameters}}{The inputs and the derived settings.}
#' }
#'
#' @note
#' Data needed. Every method takes the same layouts.
#'
#' | **Input** | **Form needed** |
#' |---|---|
#' | `x`, one decision maker | Square matrix of comparisons; one half may be blank |
#' | `x`, several respondents | One row per respondent, one column per comparison (`"A vs B"`); or a list of matrices |
#' | `subcriteria` | A list with one set of comparisons (as `x`) per parent criterion |
#' | `alternatives`, compared | A list with one set of comparisons (as `x`) per lowest-level criterion |
#' | `alternatives`, scored | One row each, one column per lowest-level criterion; higher is better |
#' | Each judgment | 1 to 9; `1/3` or `-3` when the second item matters more; never 0 |
#' | Fuzzy judgments | As above with `fuzzy = TRUE`; or lower, middle, upper, such as `"2, 3, 4"` |
#'
#' A set of \emph{n} items takes n(n - 1)/2 comparisons: 3 for 3 items, 10 for 5
#' and 36 for 9. Single-number judgments may be left blank if the others still
#' link all the items; judgments typed as fuzzy numbers must be complete, and so
#' must scores, which cannot be negative.
#'
#' @references
#' Aczel J, Saaty TL (1983). Procedures for synthesizing ratio judgements.
#'   \emph{Journal of Mathematical Psychology}, 27(1), 93-102.
#'   \doi{10.1016/0022-2496(83)90028-7}
#'
#' Agoston KC, Csato L (2022). Inconsistency thresholds for incomplete pairwise
#'   comparison matrices. \emph{Omega}, 108, 102576.
#'   \doi{10.1016/j.omega.2021.102576}
#'
#' Aguaron J, Moreno-Jimenez JM (2003). The geometric consistency index:
#'   approximated thresholds. \emph{European Journal of Operational Research},
#'   147(1), 137-145. \doi{10.1016/S0377-2217(02)00255-2}
#'
#' Alonso JA, Lamata MT (2006). Consistency in the analytic hierarchy process: a
#'   new approach. \emph{International Journal of Uncertainty, Fuzziness and
#'   Knowledge-Based Systems}, 14(4), 445-459.
#'   \doi{10.1142/S0218488506004114}
#'
#' Bozbura FT, Beskese A, Kahraman C (2007). Prioritization of human capital
#'   measurement indicators using fuzzy AHP. \emph{Expert Systems with
#'   Applications}, 32(4), 1100-1112. \doi{10.1016/j.eswa.2006.02.006}
#'
#' Bozoki S, Fulop J, Ronyai L (2010). On optimal completion of incomplete
#'   pairwise comparison matrices. \emph{Mathematical and Computer Modelling},
#'   52(1-2), 318-333. \doi{10.1016/j.mcm.2010.02.047}
#'
#' Buckley JJ (1985). Fuzzy hierarchical analysis. \emph{Fuzzy Sets and
#'   Systems}, 17(3), 233-247. \doi{10.1016/0165-0114(85)90090-9}
#'
#' Chang DY (1996). Applications of the extent analysis method on fuzzy AHP.
#'   \emph{European Journal of Operational Research}, 95(3), 649-655.
#'   \doi{10.1016/0377-2217(95)00300-2}
#'
#' Crawford G, Williams C (1985). A note on the analysis of subjective judgment
#'   matrices. \emph{Journal of Mathematical Psychology}, 29(4), 387-405.
#'   \doi{10.1016/0022-2496(85)90002-1}
#'
#' Csutora R, Buckley JJ (2001). Fuzzy hierarchical analysis: the Lambda-Max
#'   method. \emph{Fuzzy Sets and Systems}, 120(2), 181-195.
#'   \doi{10.1016/S0165-0114(99)00155-4}
#'
#' Forman E, Peniwati K (1998). Aggregating individual judgments and priorities
#'   with the analytic hierarchy process. \emph{European Journal of Operational
#'   Research}, 108(1), 165-169. \doi{10.1016/S0377-2217(97)00244-0}
#'
#' Goepel KD (2018). Implementation of an online software tool for the analytic
#'   hierarchy process (AHP-OS). \emph{International Journal of the Analytic
#'   Hierarchy Process}, 10(3), 469-487. \doi{10.13033/ijahp.v10i3.590}
#'
#' Gogus O, Boucher TO (1998). Strong transitivity, rationality and weak
#'   monotonicity in fuzzy pairwise comparisons. \emph{Fuzzy Sets and Systems},
#'   94(1), 133-144. \doi{10.1016/S0165-0114(96)00184-4}
#'
#' Liou TS, Wang MJJ (1992). Ranking fuzzy numbers with integral value.
#'   \emph{Fuzzy Sets and Systems}, 50(3), 247-255.
#'   \doi{10.1016/0165-0114(92)90223-Q}
#'
#' Lootsma FA (1993). Scale sensitivity in the multiplicative AHP and SMART.
#'   \emph{Journal of Multi-Criteria Decision Analysis}, 2(2), 87-110.
#'   \doi{10.1002/mcda.4020020205}
#'
#' Mikhailov L (2003). Deriving priorities from fuzzy pairwise comparison
#'   judgements. \emph{Fuzzy Sets and Systems}, 134(3), 365-385.
#'   \doi{10.1016/S0165-0114(02)00383-4}
#'
#' Millet I, Saaty TL (2000). On the relativity of relative measures:
#'   accommodating both rank preservation and rank reversals in the AHP.
#'   \emph{European Journal of Operational Research}, 121(1), 205-212.
#'   \doi{10.1016/S0377-2217(99)00040-5}
#'
#' Saaty TL (1980). \emph{The Analytic Hierarchy Process: Planning, Priority
#'   Setting, Resource Allocation}. McGraw-Hill.
#'
#' Saaty TL, Tran LT (2007). On the invalidity of fuzzifying numerical judgments
#'   in the analytic hierarchy process. \emph{Mathematical and Computer
#'   Modelling}, 46(7-8), 962-975. \doi{10.1016/j.mcm.2007.03.022}
#'
#' Triantaphyllou E, Sanchez A (1997). A sensitivity analysis approach for some
#'   deterministic multi-criteria decision-making methods. \emph{Decision
#'   Sciences}, 28(1), 151-194. \doi{10.1111/j.1540-5915.1997.tb01306.x}
#'
#' van Laarhoven PJM, Pedrycz W (1983). A fuzzy extension of Saaty's priority
#'   theory. \emph{Fuzzy Sets and Systems}, 11(1-3), 229-241.
#'   \doi{10.1016/S0165-0114(83)80082-7}
#'
#' Wang YM, Chin KS (2011). Fuzzy analytic hierarchy process: a logarithmic fuzzy
#'   preference programming methodology. \emph{International Journal of
#'   Approximate Reasoning}, 52(4), 541-553. \doi{10.1016/j.ijar.2010.12.004}
#'
#' Wang YM, Elhag TMS, Hua Z (2006). A modified fuzzy logarithmic least squares
#'   method for fuzzy analytic hierarchy process. \emph{Fuzzy Sets and Systems},
#'   157(23), 3055-3071. \doi{10.1016/j.fss.2006.08.010}
#'
#' Wang YM, Luo Y, Hua Z (2008). On the extent analysis method for fuzzy AHP and
#'   its applications. \emph{European Journal of Operational Research}, 186(2),
#'   735-747. \doi{10.1016/j.ejor.2007.01.050}
#'
#' Zhu K (2014). Fuzzy analytic hierarchy process: fallacy of the popular
#'   methods. \emph{European Journal of Operational Research}, 236(1), 209-217.
#'   \doi{10.1016/j.ejor.2013.10.034}
#'
#' @seealso \code{\link{plot_ahp}}, \code{\link{run_diff}},
#'   \code{\link{run_contentvalidity}}
#'
#' @examples
#' # One decision maker: which criteria matter for choosing a dengue control
#' # strategy? Only the upper triangle is needed.
#' criteria <- matrix(NA, 3, 3, dimnames = rep(list(c("Impact", "Cost", "Acceptability")), 2))
#' criteria["Impact", "Cost"]          <- 3
#' criteria["Impact", "Acceptability"] <- 5
#' criteria["Cost", "Acceptability"]   <- 2
#' run_ahp(criteria)
#'
#' # The same judgments as fuzzy numbers, with Buckley's geometric mean
#' run_ahp(criteria, fuzzy = TRUE, method = "geometric")
#'
#' # A survey of five experts: one row each, one column per comparison.
#' # -3 means that the second item is 3 times as important as the first.
#' experts <- data.frame(
#'   expert = c("Ana", "Ben", "Carla", "Dan", "Eva"),
#'   `Impact vs Cost`          = c(3, 5, 2, -2, 4),
#'   `Impact vs Acceptability` = c(5, 7, 3, 2, 5),
#'   `Cost vs Acceptability`   = c(2, 2, 2, 3, 1),
#'   check.names = FALSE
#' )
#' group <- run_ahp(experts, id = "expert")
#' group
#' group$respondents
#'
#' # Rank three strategies: alternatives are compared under each criterion, and
#' # the sensitivity analysis shows how firm the ranking is
#' compare <- function(a, b, c) {
#'   m <- matrix(NA, 3, 3, dimnames = rep(list(c("Vaccine", "Larvicide", "Clean-up")), 2))
#'   m[upper.tri(m)] <- c(a, b, c)   # row 1 vs 2, row 1 vs 3, row 2 vs 3
#'   m
#' }
#' strategies <- list(
#'   Impact        = compare(4, 5, 2),
#'   Cost          = compare(1/5, 1/7, 1/2),
#'   Acceptability = compare(2, 1/2, 1/3)
#' )
#' res <- run_ahp(experts, alternatives = strategies, id = "expert",
#'                sensitivity = TRUE, n_sim = 200, seed = 1)
#' res
#' res$sensitivity$criteria
#'
#' # Fuzzy AHP with subcriteria, and alternatives scored instead of compared
#' scores <- data.frame(
#'   Strategy      = c("Vaccine", "Larvicide", "Clean-up"),
#'   Cases         = c(80, 45, 50),
#'   Deaths        = c(90, 40, 40),
#'   Cost          = c(20, 60, 85),
#'   Acceptability = c(55, 60, 90)
#' )
#' impact <- data.frame(expert = experts$expert, `Cases vs Deaths` = c(-3, -5, -2, 1, -3),
#'                      check.names = FALSE)
#' run_ahp(experts, id = "expert", fuzzy = TRUE, method = "geometric",
#'         subcriteria = list(Impact = impact), alternatives = scores)
#'
#' @author John Lennon L. Calorio
#'
#' @export
run_ahp <- function(x, subcriteria = NULL, alternatives = NULL, fuzzy = FALSE,
                    method = NULL, fuzzy_scale = "saaty",
                    defuzzify = c("centroid", "graded_mean", "integral"),
                    aggregate = c("judgments", "priorities"),
                    average = c("geometric", "arithmetic", "median", "min_max"),
                    expert_weights = NULL, id = NULL, cr_max = 0.10,
                    exclude_inconsistent = FALSE,
                    synthesis = c("distributive", "ideal", "multiplicative"),
                    sensitivity = FALSE, n_sim = 1000, noise = 0.5, seed = NULL) {

  # ---- input validation ------------------------------------------------------
  defuzzify <- match.arg(defuzzify)
  aggregate <- match.arg(aggregate)
  average   <- match.arg(average)
  synthesis <- match.arg(synthesis)
  crisp_methods <- c("eigen", "geometric", "arithmetic")
  fuzzy_methods <- c("extent", "geometric", "lambda_max", "llsm", "fpp", "lfpp")
  if (!is.null(method)) method <- match.arg(method, unique(c(crisp_methods, fuzzy_methods)))
  flags <- list(fuzzy = fuzzy, exclude_inconsistent = exclude_inconsistent, sensitivity = sensitivity)
  for (nm in names(flags)) if (!isTRUE(flags[[nm]]) && !isFALSE(flags[[nm]]))
    stop("'", nm, "' must be TRUE or FALSE.", call. = FALSE)
  numbers <- list(cr_max = cr_max, n_sim = n_sim, noise = noise)
  for (nm in names(numbers)) {
    v <- numbers[[nm]]
    if (!is.numeric(v) || length(v) != 1L || !is.finite(v) || v <= 0)
      stop("'", nm, "' must be a single positive number.", call. = FALSE)
  }
  if (n_sim < 2 || n_sim != round(n_sim))
    stop("'n_sim' must be a whole number of at least 2.", call. = FALSE)
  if (!is.null(seed) && (!is.numeric(seed) || length(seed) != 1L || is.na(seed)))
    stop("'seed' must be a single integer or NULL.", call. = FALSE)
  if (!is.null(id) && (!is.character(id) || length(id) != 1L || is.na(id)))
    stop("'id' must be a single column name.", call. = FALSE)
  scale_table <- .ahp_scale(fuzzy_scale)

  # ---- read the hierarchy: one comparison set per parent -----------------------
  root <- "Criteria"
  sets <- list(.ahp_read(x, "x", "C", id))
  names(sets) <- root
  items <- function(set) dimnames(set[[1L]])[[1L]]
  node <- data.frame(name = items(sets[[root]]), parent = root, level = 1L)
  if (!is.null(subcriteria)) {
    if (!is.list(subcriteria) || is.data.frame(subcriteria) || is.null(names(subcriteria)) ||
        anyDuplicated(names(subcriteria)))
      stop("'subcriteria' must be a named list: the comparisons of the subcriteria, named by ",
           "their parent criterion.", call. = FALSE)
    todo <- names(subcriteria)
    while (length(todo)) {
      now <- intersect(todo, node$name)
      if (!length(now))
        stop("'subcriteria' has names that are not criteria: ", paste(todo, collapse = ", "), ".",
             call. = FALSE)
      for (p in now) {
        sets[[p]] <- .ahp_read(subcriteria[[p]], paste0("subcriteria$", p), paste0(p, "."), id)
        node <- rbind(node, data.frame(name = items(sets[[p]]), parent = p,
                                       level = node$level[match(p, node$name)] + 1L))
      }
      todo <- setdiff(todo, now)
    }
  }
  twice <- unique(c(node$name, root)[duplicated(c(node$name, root))])
  if (length(twice))
    stop("Every criterion needs its own name. Used more than once: ", paste(twice, collapse = ", "),
         " (\"", root, "\" is reserved).", call. = FALSE)
  # subcriteria follow their parent
  walk <- function(p) unlist(lapply(node$name[node$parent == p], function(k) c(k, walk(k))))
  node <- node[match(walk(root), node$name), ]
  rownames(node) <- NULL
  leaves <- setdiff(node$name, node$parent)
  labels <- ifelse(names(sets) == root, root, paste("Subcriteria of", names(sets)))
  names(labels) <- names(sets)

  # ---- alternatives: scores, or one comparison set per lowest-level criterion --
  scores <- alts <- NULL
  if (is.data.frame(alternatives) || is.matrix(alternatives)) {
    scores <- .ahp_scores(alternatives, leaves, synthesis)
    alts <- rownames(scores)
  } else if (!is.null(alternatives)) {
    if (!is.list(alternatives) || !setequal(names(alternatives), leaves) || anyDuplicated(names(alternatives)))
      stop("'alternatives' must be a table of scores, or a list with one set of comparisons for ",
           "each lowest-level criterion, named: ", paste(leaves, collapse = ", "), ".", call. = FALSE)
    for (k in leaves) {
      sets[[k]] <- .ahp_read(alternatives[[k]], paste0("alternatives$", k), "A", id)
      if (is.null(alts)) alts <- items(sets[[k]])
      if (!setequal(items(sets[[k]]), alts))
        stop("Every criterion must compare the same alternatives (", paste(alts, collapse = ", "),
             "), but '", k, "' has: ", paste(items(sets[[k]]), collapse = ", "), ".", call. = FALSE)
    }
    labels[leaves] <- paste("Alternatives on", leaves)
  }

  # ---- settings that depend on the judgments ------------------------------------
  is_crisp <- function(a) all(a[, , 1L] == a[, , 3L], na.rm = TRUE)
  fuzzy <- fuzzy || (!is.null(method) && !method %in% crisp_methods) ||
    !all(vapply(unlist(sets, recursive = FALSE), is_crisp, logical(1)))
  if (is.null(method)) method <- if (fuzzy) "extent" else "eigen"
  if (fuzzy && !method %in% fuzzy_methods)
    stop("method = \"", method, "\" needs single-number judgments. For fuzzy AHP use one of: ",
         paste(fuzzy_methods, collapse = ", "), ".", call. = FALSE)
  if (average == "min_max" && (!fuzzy || aggregate != "judgments"))
    stop("average = \"min_max\" keeps the range of the judgments as a fuzzy number, so it needs ",
         "fuzzy = TRUE and aggregate = \"judgments\".", call. = FALSE)
  if (!is.null(expert_weights)) {
    if (!average %in% c("geometric", "arithmetic"))
      stop("'expert_weights' needs average = \"geometric\" or \"arithmetic\".", call. = FALSE)
    if (!is.numeric(expert_weights) || !all(is.finite(expert_weights)) || any(expert_weights <= 0))
      stop("'expert_weights' must be positive numbers.", call. = FALSE)
    if (is.null(names(expert_weights))) {
      if (length(expert_weights) != length(sets[[root]]))
        stop(sprintf("'expert_weights' must have one value per respondent in 'x' (%d), but has %d.",
                     length(sets[[root]]), length(expert_weights)), call. = FALSE)
      names(expert_weights) <- names(sets[[root]])
    }
    group <- sets[lengths(sets) > 1L]
    unknown <- setdiff(unlist(lapply(group, names)), names(expert_weights))
    if (length(unknown))
      stop("'expert_weights' has no weight for: ", paste(unknown, collapse = ", "), ".", call. = FALSE)
  }

  # ---- blanks and consistency of every respondent --------------------------------
  filled <- lapply(sets, lapply, .ahp_fill)
  for (s in names(sets)) {
    ok <- !vapply(filled[[s]], is.null, logical(1))
    if (!any(ok))
      stop("The comparisons in '", labels[[s]], "' do not link all the items, so no weights can be ",
           "derived.", call. = FALSE)
    if (!all(ok))
      warning(labels[[s]], ": left out ", paste(names(which(!ok)), collapse = ", "),
              ", whose answers do not link all the items.", call. = FALSE)
    filled[[s]] <- filled[[s]][ok]
  }
  gaps <- lapply(filled, vapply, `[[`, numeric(1), "gaps")
  sets <- lapply(filled, lapply, `[[`, "a")
  if (sum(unlist(gaps)))
    message(sprintf("%d blank comparison(s) filled in from the other answers.", sum(unlist(gaps))))
  fuzzify <- .ahp_fuzzifier(scale_table)
  prepare <- function(a) if (fuzzy && is_crisp(a)) fuzzify(a) else a
  ready  <- lapply(sets, lapply, prepare)
  checks <- Map(function(J, g) Map(.ahp_consistency, J, g), ready, gaps)
  used   <- lapply(checks, function(ch)
    !exclude_inconsistent | vapply(ch, `[[`, numeric(1), "CR") <= cr_max)
  for (s in names(sets)) if (!any(used[[s]]))
    stop("Every respondent exceeds cr_max = ", format(cr_max), " in '", labels[[s]],
         "', so none is left to analyse.", call. = FALSE)

  # ---- weights: each respondent and the group ------------------------------------
  derive  <- function(a) .ahp_derive(a, method, defuzzify)
  combine <- function(J) {
    ew <- if (is.null(expert_weights) || length(J) == 1L) rep(1, length(J)) else expert_weights[names(J)]
    .ahp_combine(J, ew / sum(ew), aggregate, average, derive)
  }
  single <- lapply(ready, lapply, derive)
  groups <- Map(function(J, u) combine(J[u]), ready, used)
  if (method == "extent") {
    zero <- unlist(lapply(groups, function(g) names(g$w)[g$w == 0]))
    if (length(zero))
      warning("Extent analysis gave a weight of exactly 0 to: ", paste(unique(zero), collapse = ", "),
              ". This is a known flaw of the method (Wang et al., 2008), not proof that they are ",
              "unimportant; method = \"geometric\" avoids it.", call. = FALSE)
  }

  # local weights -> global weights -> scores
  inner <- c(root, setdiff(node$parent, root))
  compose <- function(W) {
    local <- unlist(unname(W[inner]))[node$name]
    global <- local
    for (i in order(node$level)) if (node$level[i] > 1L)
      global[i] <- local[i] * global[[node$parent[i]]]
    out <- list(local = local, global = global)
    if (is.null(alts)) return(out)
    P <- scores %||% vapply(leaves, function(k) W[[k]][alts], numeric(length(alts)))
    c(out, list(P = P), .ahp_synthesis(P, global[leaves], synthesis))
  }
  res <- compose(lapply(groups, `[[`, "w"))

  # ---- tables --------------------------------------------------------------------
  rank_in <- function(v, by) stats::ave(-v, by, FUN = function(z) rank(z, ties.method = "min"))
  is_leaf <- node$name %in% leaves
  weights <- if (max(node$level) == 1L) {
    data.frame(Criterion = node$name, Weight = unname(res$local), Rank = rank_in(unname(res$local), node$parent))
  } else {
    d <- data.frame(Level = node$level, Parent = ifelse(node$parent == root, "", node$parent),
                    Criterion = node$name, `Local weight` = unname(res$local),
                    `Local rank` = rank_in(unname(res$local), node$parent),
                    `Global weight` = unname(res$global), `Global rank` = NA_real_, check.names = FALSE)
    d[["Global rank"]][is_leaf] <- rank_in(unname(res$global[is_leaf]), rep(1, sum(is_leaf)))
    d
  }
  fz <- do.call(rbind, lapply(groups[inner], `[[`, "fz"))
  if (fuzzy && !is.null(fz))
    weights[c("Fuzzy lower", "Fuzzy middle", "Fuzzy upper")] <- as.data.frame(fz[match(node$name, rownames(fz)), ])

  alt_table <- priorities <- NULL
  if (!is.null(alts)) {
    alt_table <- data.frame(Alternative = alts, Score = unname(res$score),
                            Rank = rank(-unname(res$score), ties.method = "min"))
    priorities <- data.frame(Alternative = alts, res$P, check.names = FALSE, row.names = NULL)
  }

  many <- lengths(sets) > 1L
  consistency <- do.call(rbind, lapply(names(sets), function(s) {
    one <- function(ch, who, lambda, use) data.frame(
      Comparison = labels[[s]], Respondent = who, Items = ch$n, `Lambda max` = ch$lambda_max,
      CI = ch$CI, RI = ch$RI, CR = ch$CR, GCI = ch$GCI, `Fuzzy CR (middle)` = ch$CR_m,
      `Fuzzy CR (limits)` = ch$CR_g, `Fit (lambda)` = lambda, Used = use,
      Interpretation = .ahp_verdict(ch, cr_max), check.names = FALSE)
    rows <- if (many[[s]]) Map(one, checks[[s]], names(sets[[s]]), lapply(single[[s]], `[[`, "lambda"),
                               ifelse(used[[s]], "Yes", "No"))
    pooled <- groups[[s]]$A
    if (!is.null(pooled))
      rows <- c(rows, list(one(.ahp_consistency(pooled, if (many[[s]]) 0 else gaps[[s]]), "Group",
                               groups[[s]]$lambda, "")))
    do.call(rbind, rows)
  }))
  rownames(consistency) <- NULL
  if (!any(many)) consistency$Respondent <- NULL
  if (!exclude_inconsistent) consistency$Used <- NULL
  if (!fuzzy) consistency[c("Fuzzy CR (middle)", "Fuzzy CR (limits)")] <- NULL
  if (!method %in% c("fpp", "lfpp")) consistency[["Fit (lambda)"]] <- NULL

  individual <- lapply(single, function(r) {
    W <- vapply(r, `[[`, numeric(length(r[[1L]]$w)), "w")
    rownames(W) <- names(r[[1L]]$w)
    W
  })
  consensus <- respondents <- NULL
  if (any(many)) {
    consensus <- do.call(rbind, lapply(names(sets)[many], function(s) {
      v <- .ahp_consensus(individual[[s]][, used[[s]], drop = FALSE])
      data.frame(Comparison = labels[[s]], Respondents = sum(used[[s]]), Consensus = v,
                 Interpretation = if (is.na(v)) "Needs at least 2 respondents" else
                   paste(c("Very low", "Low", "Moderate", "High", "Very high")[
                     findInterval(v, c(0.50, 0.65, 0.75, 0.85), left.open = TRUE) + 1L], "consensus"))
    }))
    crit <- intersect(names(sets)[many], inner)
    if (length(crit)) {
      who <- unique(unlist(lapply(sets[crit], names)))
      respondents <- data.frame(Respondent = who, check.names = FALSE)
      for (s in crit) respondents[rownames(individual[[s]])] <-
        as.data.frame(t(individual[[s]]))[match(who, colnames(individual[[s]])), ]
      respondents <- respondents[c("Respondent", intersect(node$name, names(respondents)))]
    }
  }

  # ---- sensitivity ----------------------------------------------------------------
  sens <- NULL
  if (sensitivity) {
    if (!is.null(seed)) set.seed(seed)
    sens <- list(
      criteria   = if (!is.null(alts)) .ahp_weight_change(node, root, res, leaves),
      simulation = .ahp_simulate(sets, used, n_sim, noise, res, leaves, function(S)
        compose(lapply(S, function(J) combine(lapply(J, prepare))$w)))
    )
  }

  structure(list(
    weights      = weights,
    alternatives = alt_table,
    priorities   = priorities,
    consistency  = consistency,
    consensus    = consensus,
    respondents  = respondents,
    sensitivity  = sens,
    comparisons  = Map(function(g, ind, u, multi) list(
      judgments = if (!is.null(g$A)) if (fuzzy) g$A else g$A[, , 2L],
      weights = g$w, fuzzy = if (fuzzy) g$fz, individual = if (multi) ind[, u, drop = FALSE]),
      groups, individual, used, many),
    parameters   = list(method = method, fuzzy = fuzzy, fuzzy_scale = if (fuzzy) scale_table,
                        defuzzify = defuzzify, aggregate = aggregate, average = average,
                        expert_weights = expert_weights, cr_max = cr_max,
                        exclude_inconsistent = exclude_inconsistent, synthesis = synthesis,
                        n_sim = n_sim, noise = noise, seed = seed, hierarchy = node,
                        labels = labels, scored = !is.null(scores))
  ), class = "run_ahp")
}


# ---- S3 methods ---------------------------------------------------------------

#' @export
print.run_ahp <- function(x, digits = 3L, ...) {
  pa <- x$parameters
  show <- function(d) {
    d[] <- lapply(d, function(v)
      ifelse(is.na(v), "", if (is.numeric(v)) format(round(v, digits)) else as.character(v)))
    print(d, row.names = FALSE)
  }
  method <- if (pa$fuzzy) c(
    extent = "extent analysis (Chang, 1996)", geometric = "fuzzy geometric mean (Buckley, 1985)",
    lambda_max = "Lambda-Max (Csutora & Buckley, 2001)",
    llsm = "fuzzy logarithmic least squares (Wang et al., 2006)",
    fpp = "fuzzy preference programming (Mikhailov, 2003)",
    lfpp = "logarithmic fuzzy preference programming (Wang & Chin, 2011)")[[pa$method]]
  else c(eigen = "principal eigenvector (Saaty, 1980)", geometric = "row geometric mean",
         arithmetic = "mean of normalized columns")[[pa$method]]
  cat(sprintf("=== run_ahp: %s ===\n",
              if (pa$fuzzy) "Fuzzy Analytic Hierarchy Process" else "Analytic Hierarchy Process"))
  cat(sprintf("  Method      : %s\n", method))
  if (!is.null(x$consensus)) {
    n <- range(x$consensus$Respondents)
    cat(sprintf("  Respondents : %s; %s combined by %s%s\n", paste(unique(n), collapse = " to "), pa$aggregate,
                c(geometric = "geometric mean", arithmetic = "arithmetic mean", median = "median",
                  min_max = "minimum, geometric mean and maximum")[[pa$average]],
                if (is.null(pa$expert_weights)) "" else ", weighted"))
  }
  h <- pa$hierarchy
  cat(sprintf("  Hierarchy   : %s%s\n",
              paste(vapply(split(h$name, h$level), length, integer(1)),
                    c("criteria", "subcriteria", rep("lower-level criteria", max(h$level)))[seq_len(max(h$level))],
                    collapse = ", "),
              if (is.null(x$alternatives)) "" else
                sprintf(", %d alternatives (%s, %s synthesis)", nrow(x$alternatives),
                        if (pa$scored) "scored" else "compared in pairs", pa$synthesis)))

  cat("\n-- Weights --\n")
  show(x$weights)
  if (!is.null(x$alternatives)) {
    cat("\n-- Alternatives --\n")
    show(x$alternatives[order(x$alternatives$Rank), ])
  }
  d <- x$consistency
  group <- if (is.null(d$Respondent)) d else d[d$Respondent == "Group", names(d) != "Respondent"]
  if (nrow(group)) {
    cat(sprintf("\n-- Consistency%s (acceptable up to CR = %s) --\n",
                if (is.null(d$Respondent)) "" else " of the group", format(pa$cr_max)))
    show(group[setdiff(names(group), c("Interpretation", "Used"))])
    bad <- group$CR > pa$cr_max
    if (any(bad)) cat("\n", paste0("  * ", group$Comparison[bad], ": ", group$Interpretation[bad], "\n"), sep = "")
  }
  if (!is.null(d$Respondent)) {
    each <- d[d$Respondent != "Group", ]
    high <- each[each$CR > pa$cr_max, ]
    cat(sprintf("\n  * %d of %d individual comparison sets exceed CR = %s%s\n", nrow(high), nrow(each),
                format(pa$cr_max), if (!nrow(high)) "" else if (pa$exclude_inconsistent) " and were left out"
                else "; see $consistency"))
  }
  if (!is.null(x$consensus)) {
    cat("\n-- Consensus between respondents (0 = none, 1 = full) --\n")
    show(x$consensus)
  }
  if (!is.null(x$sensitivity)) {
    s <- x$sensitivity$criteria
    if (!is.null(s)) {
      cat("\n-- Sensitivity: one criterion weight at a time --\n")
      show(s[c("Criterion", "Weight", "Stable from", "Stable to", "Change needed (%)")])
      cat("\n", paste0("  * ", s$Criterion, ": ", s$Interpretation, "\n"), sep = "")
      cat("  * Changes in % are taken before the weights are rescaled to sum to 1\n")
      critical <- function(column) c(s$Criterion[which.min(abs(s[[column]]))], "none")[1L]
      cat(sprintf("  * Most critical criterion: %s for the best alternative, %s for any two alternatives\n",
                  critical("Change needed (%)"), critical("Any rank change (%)")))
    }
    cat(sprintf("\n-- Sensitivity: %d simulations, judgments moved by up to %s steps --\n",
                pa$n_sim, format(pa$noise)))
    show(x$sensitivity$simulation[-c(1L, 4L)])
  }
  invisible(x)
}


# ---- internal helpers: reading the judgments ------------------------------------

# Judgments as rows of (lower, middle, upper), equal for single numbers. Text
# such as "1/3" or "(2, 3, 4)" is parsed, and -3 stands for 1/3.
.ahp_parse <- function(v, what) {
  if (is.factor(v)) v <- as.character(v)
  if (is.logical(v) && all(is.na(v))) v <- as.numeric(v)
  if (is.numeric(v)) {
    out <- cbind(v, v, v)
  } else if (is.character(v)) {
    number <- function(p) {
      q <- suppressWarnings(as.numeric(strsplit(p, "/", fixed = TRUE)[[1L]]))
      if (length(q) %in% 1:2 && !anyNA(q)) q[1L] / c(q, 1)[2L] else NaN
    }
    v <- gsub("[][(){}[:space:]]", "", v)
    out <- t(vapply(strsplit(v, "[,;]"), function(p) {
      if (!length(p) || is.na(p[1L]) || p[1L] == "NA") return(rep(NA_real_, 3L))
      p <- vapply(p, number, numeric(1))
      if (length(p) %in% c(1L, 3L)) rep_len(p, 3L) else rep(NaN, 3L)
    }, numeric(3)))
  } else out <- matrix(NaN, length(v), 3L)
  bad <- rowSums(is.nan(out) | is.infinite(out)) > 0
  if (any(bad))
    stop("'", what, "' has cells that are not judgments, such as: ", v[which(bad)[1L]], ".", call. = FALSE)
  neg <- !is.na(out) & out < 0
  out[neg] <- -1 / out[neg]
  unname(out)
}

# One comparison set as a list of n x n x 3 arrays, one per respondent.
.ahp_read <- function(x, what, prefix, id) {
  if (is.list(x) && !is.data.frame(x)) {
    if (!length(x)) stop("'", what, "' is an empty list.", call. = FALSE)
    if (is.null(names(x))) names(x) <- paste0("R", seq_along(x))
    J <- Map(function(m, who) .ahp_square(m, paste0(what, "$", who), prefix), x, names(x))
    items <- dimnames(J[[1L]])[[1L]]
    J <- lapply(J, function(a) {
      if (!setequal(dimnames(a)[[1L]], items))
        stop("All respondents in '", what, "' must compare the same items (",
             paste(items, collapse = ", "), ").", call. = FALSE)
      a[items, items, , drop = FALSE]
    })
  } else {
    pairs <- if (is.data.frame(x) || is.matrix(x))
      strsplit(as.character(colnames(x)), "(?i)[ ._]+vs[ ._]+", perl = TRUE)
    if (any(lengths(pairs) > 2L))
      stop("'", what, "' has a column that names more than two items: ",
           colnames(x)[lengths(pairs) > 2L][1L], ".", call. = FALSE)
    is_pair <- lengths(pairs) == 2L
    J <- if (any(is_pair)) .ahp_survey(as.data.frame(x), lapply(pairs[is_pair], trimws), is_pair, what, id)
         else list(Group = .ahp_square(x, what, prefix))
  }
  if (anyDuplicated(names(J)))
    stop("Respondents in '", what, "' must have different names.", call. = FALSE)

  off <- function(f) names(J)[vapply(J, function(a) any(f(a[, , 2L]), na.rm = TRUE), logical(1))]
  who <- function(v) if (length(J) == 1L) "" else paste0(" (", paste(head(v, 5L), collapse = ", "), ")")
  bad <- off(function(m) m > 9.5 | m < 1 / 9.5)      # 1/9 is often typed as 0.11
  if (length(bad))
    warning("'", what, "' has judgments outside Saaty's scale of 1/9 to 9", who(bad), ".", call. = FALSE)
  bad <- off(function(m) abs(m * t(m) - 1) > 0.1 + 1e-8)
  if (length(bad))
    warning("The two halves of '", what, "' are not reciprocal", who(bad), "; both are used as given.",
            call. = FALSE)
  J
}

# Survey columns "A vs B" to one array per respondent; a respondent who
# answered nothing is dropped.
.ahp_survey <- function(x, pairs, is_pair, what, id) {
  if (!is.null(id) && !id %in% names(x))
    stop("'id' column '", id, "' not found in '", what, "'.", call. = FALSE)
  who <- if (is.null(id)) paste0("R", seq_len(nrow(x))) else as.character(x[[id]])
  items <- unique(unlist(pairs))
  key <- vapply(pairs, function(p) paste(sort(p), collapse = " vs "), character(1))
  if (anyDuplicated(key))
    stop("'", what, "' has the same comparison twice: ", key[duplicated(key)][1L], ".", call. = FALSE)
  if (any(vapply(pairs, function(p) p[1L] == p[2L], logical(1))))
    stop("'", what, "' compares an item with itself.", call. = FALSE)
  cells <- lapply(x[is_pair], .ahp_parse, what = what)
  J <- lapply(seq_len(nrow(x)), function(r) {
    a <- array(NA_real_, c(length(items), length(items), 3L), list(items, items, NULL))
    for (p in seq_along(pairs)) a[pairs[[p]][1L], pairs[[p]][2L], ] <- cells[[p]][r, ]
    if (all(is.na(a))) NULL else .ahp_complete(a, sprintf("'%s' (respondent %s)", what, who[r]))
  })
  names(J) <- who
  J <- J[!vapply(J, is.null, logical(1))]
  if (!length(J)) stop("'", what, "' has no answers.", call. = FALSE)
  J
}

# A square matrix, data frame, or n x n x 3 array of judgments to an array.
.ahp_square <- function(x, what, prefix) {
  rn <- cn <- NULL
  if (is.data.frame(x)) {
    x <- as.data.frame(x)
    if (ncol(x) == nrow(x) + 1L && !is.numeric(x[[1L]])) {
      rn <- as.character(x[[1L]])
      x  <- x[-1L]
    } else if (.row_names_info(x) > 0L) rn <- rownames(x)
    cn <- names(x)
    d <- dim(x)
    cells <- do.call(rbind, lapply(x, .ahp_parse, what = what))
  } else if (is.array(x) && (length(dim(x)) == 2L || (length(dim(x)) == 3L && dim(x)[3L] == 3L))) {
    d  <- dim(x)
    rn <- dimnames(x)[[1L]]
    cn <- dimnames(x)[[2L]]
    cells <- if (length(d) == 3L && is.numeric(x)) x else .ahp_parse(c(x), what)
  } else {
    stop("'", what, "' must be a square matrix, an n x n x 3 array, a list of these, or a survey ",
         "data frame with columns named \"A vs B\".", call. = FALSE)
  }
  if (d[1L] != d[2L] || d[1L] < 2L)
    stop("'", what, "' must be square with at least 2 items, but is ", d[1L], " x ", d[2L],
         ". Survey columns must be named \"A vs B\".", call. = FALSE)
  cells <- array(cells, c(d[1L], d[1L], 3L))
  # read.csv() turns "Water quality" into "Water.quality" in the columns only
  if (!is.null(rn) && !is.null(cn)) {
    o <- match(make.names(rn), make.names(cn))
    if (anyNA(o)) stop("The rows and columns of '", what, "' must name the same items.", call. = FALSE)
    cells <- cells[, o, , drop = FALSE]
  }
  items <- rn %||% cn %||% paste0(prefix, seq_len(d[1L]))
  if (anyNA(items) || anyDuplicated(items))
    stop("The items of '", what, "' must have different names.", call. = FALSE)
  dimnames(cells) <- list(items, items, NULL)
  .ahp_complete(cells, paste0("'", what, "'"))
}

# Checks one array and fills a blank half with the reciprocals.
.ahp_complete <- function(a, label) {
  if (any(a <= 0, na.rm = TRUE))
    stop(label, " has judgments of 0. Judgments must be positive; leave a comparison that was not ",
         "made blank (NA).", call. = FALSE)
  if (any(a[, , 1L] > a[, , 2L] | a[, , 2L] > a[, , 3L], na.rm = TRUE))
    stop(label, " has fuzzy judgments that are not in the order lower, middle, upper.", call. = FALSE)
  flip <- aperm(1 / a, c(2L, 1L, 3L))[, , 3:1]
  a[is.na(a)] <- flip[is.na(a)]
  i <- cbind(rep(seq_len(nrow(a)), 3L), rep(seq_len(nrow(a)), 3L), rep(1:3, each = nrow(a)))
  a[i][is.na(a[i])] <- 1
  if (any(abs(a[i] - 1) > 1e-8))
    stop("The diagonal of ", label, " must be 1: an item is as important as itself.", call. = FALSE)
  a
}

# Scores as an alternatives x lowest-level criteria matrix of priorities.
.ahp_scores <- function(x, leaves, synthesis) {
  x <- as.data.frame(x)
  first <- !is.numeric(x[[1L]]) && !names(x)[1L] %in% leaves
  alts <- if (first) as.character(x[[1L]]) else if (.row_names_info(x) > 0L) rownames(x)
          else paste0("A", seq_len(nrow(x)))
  missing <- setdiff(leaves, names(x))
  if (length(missing))
    stop("'alternatives' has no score column for: ", paste(missing, collapse = ", "), ".", call. = FALSE)
  P <- as.matrix(x[leaves])
  if (!is.numeric(P) || !all(is.finite(P)) || any(P < 0) || any(colSums(P) == 0) ||
      (synthesis == "multiplicative" && any(P == 0)))
    stop("The scores in 'alternatives' must be numbers of 0 or more, without missing values, and not ",
         "all 0 for a criterion", if (synthesis == "multiplicative") " (above 0 for the multiplicative synthesis)",
         ".", call. = FALSE)
  if (nrow(P) < 2L || anyNA(alts) || anyDuplicated(alts))
    stop("'alternatives' needs at least 2 alternatives with different names.", call. = FALSE)
  rownames(P) <- alts
  sweep(P, 2L, colSums(P), "/")
}

# Fills blank comparisons with the ratios of the weights that best fit the
# others (Bozoki et al., 2010), and counts them. NULL when the answers do not
# link all items.
.ahp_fill <- function(a) {
  m <- log(a[, , 2L])
  blank <- is.na(m)
  gaps <- sum(blank) / 2
  if (gaps) {
    if (any(a[, , 1L] != a[, , 3L], na.rm = TRUE))
      stop("Blank comparisons can only be filled in for single-number judgments, not fuzzy ones.", call. = FALSE)
    L <- blank - diag(rowSums(blank), nrow(m))
    L <- diag(nrow(m), nrow(m)) - 1 + L
    if (qr(L)$rank < nrow(m) - 1L) return(NULL)
    m[blank] <- 0
    y <- drop(MASS::ginv(L) %*% rowSums(m - t(m)) / 2)
    a[array(blank, dim(a))] <- exp(outer(y, y, "-"))[blank]
  }
  list(a = a, gaps = gaps)
}


# ---- internal helpers: fuzzy numbers and groups -----------------------------------

# Table that turns judgments into triangular fuzzy numbers.
.ahp_scale <- function(s) {
  if (identical(s, "saaty"))
    return(data.frame(code = 1:9, l = c(1, 1:7, 9), m = 1:9, u = c(1, 3:9, 9)))
  if (identical(s, "linguistic"))
    return(data.frame(code = c(1, 3, 5, 7, 9), l = c(1, 1, 1.5, 2, 2.5), m = c(1, 1.5, 2, 2.5, 3),
                      u = c(1, 2, 2.5, 3, 3.5)))
  cols <- c("code", "l", "m", "u")
  if (!is.data.frame(s) || !all(cols %in% names(s)) || nrow(s) < 2L ||
      !all(vapply(s[cols], is.numeric, logical(1))) || anyNA(s[cols]) || anyDuplicated(s$code) ||
      any(s$code < 1 | s$l <= 0 | s$l > s$m | s$m > s$u))
    stop("'fuzzy_scale' must be \"saaty\", \"linguistic\", or a data frame with the columns 'code' ",
         "(1 or more), 'l', 'm' and 'u', where 0 < l <= m <= u.", call. = FALSE)
  as.data.frame(s)[cols]
}

# Function that turns an array of single numbers into triangular fuzzy numbers.
.ahp_fuzzifier <- function(table) {
  f <- lapply(table[c("l", "m", "u")], function(y) stats::approxfun(table$code, y, rule = 2))
  function(a) {
    m  <- c(a[, , 2L])
    up <- m >= 1
    z  <- vapply(f, function(g) g(ifelse(up, m, 1 / m)), numeric(length(m)))
    z[!up, ] <- 1 / z[!up, 3:1]
    z[c(diag(nrow(a)) == 1), ] <- 1
    a[] <- z
    a
  }
}

# Averages the columns (respondents) of M with weights w.
.ahp_average <- function(M, w, average) {
  switch(average,
    arithmetic = drop(M %*% w),
    median     = exp(apply(log(M), 1L, stats::median)),
    drop(exp(log(M) %*% w)))
}

# Weights of a group from its judgment arrays J: one combined matrix, or each
# respondent's weights combined.
.ahp_combine <- function(J, w, aggregate, average, derive) {
  A <- J[[1L]]
  if (length(J) > 1L && aggregate == "judgments") {
    M <- vapply(J, c, numeric(length(A)))
    A[] <- .ahp_average(M, w, average)
    if (average == "min_max") {
      k <- length(A) / 3
      A[seq_len(k)] <- apply(M[seq_len(k), ], 1L, min)
      A[2 * k + seq_len(k)] <- apply(M[2 * k + seq_len(k), ], 1L, max)
    }
  }
  if (length(J) == 1L || aggregate == "judgments") return(c(derive(A), list(A = A)))
  each <- lapply(J, derive)
  mean_of <- function(f) .ahp_average(vapply(each, f, numeric(nrow(A))), w, average)
  v  <- mean_of(function(r) r$w)
  fz <- NULL
  if (!is.null(each[[1L]]$fz)) {
    fz <- vapply(1:3, function(k) mean_of(function(r) r$fz[, k]), numeric(nrow(A)))
    fz <- fz / sum(fz[, 2L])
    rownames(fz) <- rownames(A)
  }
  list(w = stats::setNames(v / sum(v), rownames(A)), fz = fz, lambda = NA_real_)
}


# ---- internal helpers: weights from one matrix --------------------------------------

# Local weights from one n x n x 3 array: the weights `w` (sum 1), the fuzzy
# weights `fz` (n x 3) of the methods that have them, and the `lambda` of the
# programming methods.
.ahp_derive <- function(A, method, defuzzify) {
  l <- A[, , 1L]
  m <- A[, , 2L]
  u <- A[, , 3L]
  n <- nrow(m)
  share <- function(v) v / sum(v)
  gm    <- function(M) exp(rowMeans(log(M)))
  ev    <- function(M) share(abs(Re(eigen(M)$vectors[, 1L])))
  # (l, m, u) rows divided by their fuzzy sum
  fuzzy_share <- function(r) cbind(r[, 1L] / sum(r[, 3L]), share(r[, 2L]), r[, 3L] / sum(r[, 1L]))
  w <- fz <- NULL
  lambda <- NA_real_
  switch(method,
    eigen      = w <- ev(m),
    arithmetic = w <- rowMeans(sweep(m, 2L, colSums(m), "/")),
    geometric  = fz <- fuzzy_share(cbind(gm(l), gm(m), gm(u))),
    llsm       = fz <- .ahp_llsm(l, m, u),
    lambda_max = {
      wl <- ev(l)
      wm <- ev(m)
      wu <- ev(u)
      fz <- cbind(min(wm / wl) * wl, wm, max(wm / wu) * wu)
    },
    extent = {
      fz <- fuzzy_share(cbind(rowSums(l), rowSums(m), rowSums(u)))
      # degree of possibility that extent i is at least extent k
      possible <- outer(seq_len(n), seq_len(n), function(i, k)
        ifelse(fz[i, 2L] >= fz[k, 2L], 1,
               ifelse(fz[k, 1L] >= fz[i, 3L], 0,
                      (fz[k, 1L] - fz[i, 3L]) / ((fz[i, 2L] - fz[i, 3L]) - (fz[k, 2L] - fz[k, 1L])))))
      w <- share(apply(possible, 1L, min))
    },
    {
      fit <- if (method == "fpp") .ahp_fpp(l, m, u) else .ahp_lfpp(l, m, u)
      w <- share(exp(fit$x))
      lambda <- fit$lambda
    }
  )
  if (is.null(w))
    w <- share(drop(fz %*% switch(defuzzify, centroid = c(1, 1, 1), graded_mean = c(1, 4, 1),
                                  integral = c(1, 2, 1))))
  if (!is.null(fz)) rownames(fz) <- rownames(A)
  list(w = stats::setNames(w, rownames(A)), fz = fz, lambda = lambda)
}

# Fuzzy logarithmic least squares with the constraints of Wang et al. (2006),
# which keep the fuzzy weights ordered and normalized. The least squares solution
# is exact when it meets them; otherwise they are imposed.
.ahp_llsm <- function(l, m, u) {
  n <- nrow(m)
  # Each pair is judged in both halves. Their average has the same solution, and
  # makes the judgments reciprocal (arithmetic means are not): log(u) = -t(l)
  l <- (log(l) - t(log(u))) / 2
  m <- (log(m) - t(log(m))) / 2
  M <- exp(rowMeans(m))
  M <- M / sum(M)
  if (n == 2L) {
    lo <- exp(c(l[1L, 2L], l[2L, 1L]))
    hi <- 1 / rev(lo)
    return(cbind(lo / (1 + lo), M, hi / (1 + hi)))
  }
  I  <- diag(n)
  LU <- exp(drop(MASS::ginv(rbind(cbind((n - 1) * I, I - 1), cbind(I - 1, (n - 1) * I))) %*%
                   c(rowSums(l), -colSums(l))))
  LU <- 2 * LU / sum(LU)
  z  <- c(LU[seq_len(n)], M, LU[n + seq_len(n)])     # lower, middle, upper weights
  # G z >= h: 0 <= L <= M <= U, L_i + sum(U_j) >= 1 and U_i + sum(L_j) <= 1 (j != i)
  O <- 0 * I
  G <- rbind(cbind(I, O, O), cbind(-I, I, O), cbind(O, -I, I), cbind(I, O, 1 - I), cbind(I - 1, O, -I))
  h <- rep(c(0, 0, 0, 1, -1), each = n)
  if (all(G %*% z >= h - 1e-9)) return(matrix(z, n))

  # sum(M) = 1 and sum(L + U) = 2 fix the last M and the last U: z = e + E t
  free <- setdiff(seq_len(3L * n), c(2L, 3L) * n)
  E <- diag(3L * n)[, free]
  E[2L * n, free > n & free < 2L * n] <- -1
  E[3L * n, free <= n | free > 2L * n] <- -1
  e <- replace(numeric(3L * n), c(2L, 3L) * n, 1:2)
  gaps <- function(z) {
    y <- matrix(log(z), n)
    d <- outer(y[, 1L], y[, 3L], "-") - l
    diag(d) <- 0
    list(d = d, k = outer(y[, 2L], y[, 2L], "-") - m)
  }
  loss <- function(t) with(gaps(e + E %*% t), 2 * sum(d^2) + sum(k^2))
  slope <- function(t) {
    z <- drop(e + E %*% t)
    s <- gaps(z)
    drop(crossprod(E, c(4 * rowSums(s$d), 2 * (rowSums(s$k) - colSums(s$k)), -4 * colSums(s$d)) / z))
  }
  start <- c(M - min(M) / 2, M, M + min(M) / 2)[free]
  t <- stats::constrOptim(start, loss, slope, ui = G %*% E, ci = h - drop(G %*% e), method = "BFGS",
                          control = list(reltol = 1e-12, maxit = 500))$par
  matrix(e + E %*% t, n)
}

# Middle of the log weights that satisfy lo <= ln(w_i / w_j) <= hi for i < j, or
# NULL when none do. Taking the middle makes the answer unique.
.ahp_middle <- function(lo, hi) {
  up <- upper.tri(lo)
  lo[!up] <- hi[!up] <- 0
  D <- hi - t(lo)
  for (k in seq_len(nrow(D))) D <- pmin(D, outer(D[, k], D[k, ], "+"))
  if (min(diag(D)) < -1e-10) NULL else rowMeans(D - t(D)) / 2
}

# Fuzzy preference programming: the largest lambda for which
# l + lambda (m - l) <= w_i / w_j <= u - lambda (u - m) has a solution.
.ahp_fpp <- function(l, m, u) {
  solve_at <- function(lambda)
    .ahp_middle(log(pmax(l + lambda * (m - l), 1e-4)), log(u - lambda * (u - m)))
  hi <- 1
  x  <- solve_at(hi)
  if (!is.null(x)) return(list(x = x, lambda = hi))
  lo <- 0
  while (is.null(x <- solve_at(lo))) {
    hi <- lo
    lo <- 2 * lo - 1
    if (lo < -1e4)
      stop("Fuzzy preference programming has no solution: some judgments have no spread, such as ",
           "(9, 9, 9), and contradict each other. Use method = \"lfpp\".", call. = FALSE)
  }
  while (hi - lo > 1e-8) {
    mid <- (lo + hi) / 2
    y   <- solve_at(mid)
    if (is.null(y)) hi <- mid else {
      lo <- mid
      x  <- y
    }
  }
  list(x = x, lambda = lo)
}

# Logarithmic fuzzy preference programming: minimize (1 - lambda)^2 + 1000 times
# the squared amounts by which ln(w_i / w_j) falls outside its limits.
.ahp_lfpp <- function(l, m, u) {
  n  <- nrow(m)
  up <- upper.tri(m)
  l <- log(l)
  m <- log(m)
  u <- log(u)
  miss <- function(p) {
    d <- outer(p[seq_len(n)], p[seq_len(n)], "-")
    list(lo = pmax(0, l + p[n + 1L] * (m - l) - d) * up, hi = pmax(0, d - u + p[n + 1L] * (u - m)) * up)
  }
  loss <- function(p) with(miss(p), (1 - p[n + 1L])^2 + 1000 * sum(lo^2 + hi^2))
  slope <- function(p) {
    s <- miss(p)
    e <- s$hi - s$lo
    c(2000 * (rowSums(e) - colSums(e)),
      2000 * sum(s$lo * (m - l) + s$hi * (u - m)) - 2 * (1 - p[n + 1L]))
  }
  p <- stats::nlminb(c(rowMeans(m), 0.5), loss, slope, lower = rep(c(-Inf, 0), c(n, 1L)),
                     control = list(rel.tol = 1e-14, eval.max = 2000L, iter.max = 1000L))$par
  s <- miss(p)
  lambda <- p[n + 1L]
  # 1e-9: room for rounding, so that the solution itself always qualifies
  list(x = .ahp_middle(l + lambda * (m - l) - s$lo - 1e-9, u - lambda * (u - m) + s$hi + 1e-9),
       lambda = lambda)
}


# ---- internal helpers: consistency and consensus --------------------------------------

# Consistency of one array in which `gaps` comparisons were filled in.
.ahp_consistency <- function(A, gaps) {
  n <- nrow(A)
  m <- A[, , 2L]
  root  <- function(M) max(Re(eigen(M, only.values = TRUE)$values))
  index <- function(lambda) max(0, (lambda - n) / (n - 1))
  ratio <- function(ci, ri) if (ri < 1e-8) 0 else ci / ri
  # Random indices, lowered by the share of the comparisons beyond the n - 1
  # needed that were left blank (Agoston & Csato, 2022)
  spare  <- (n - 1) * (n - 2) / 2
  known  <- if (spare) 1 - gaps / spare else 0
  random <- c(0, 0, 0.58, 0.90, 1.12, 1.24, 1.32, 1.41, 1.45, 1.49, 1.51, 1.48, 1.56, 1.57, 1.59)
  RI <- known * if (n <= 15L) random[n] else (1.7699 * n - 4.3513) / (n - 1)   # Alonso & Lamata (2006)
  # Gogus & Boucher (1998): the middle values, and the limits
  fuzzy_ri <- known * rbind(c(0, 0, 0.4890, 0.7937, 1.0720, 1.1996, 1.2874, 1.3410, 1.3793, 1.4095),
                            c(0, 0, 0.1796, 0.2627, 0.3597, 0.3818, 0.4090, 0.4164, 0.4348, 0.4455))
  has_fuzzy <- n <= 10L && any(A[, , 1L] != A[, , 3L])
  lambda <- root(m)
  y <- rowMeans(log(m))
  e <- log(m) - outer(y, y, "-")
  # What the judgments through every third item suggest for a pair, within the
  # 1-9 scale; the pair furthest from it is the one to reconsider
  others <- pmin(pmax(exp(log(m) - e * n / max(1, n - 2)), 1 / 9), 9)
  worst  <- arrayInd(which.max(abs(log(m / others))), dim(m))
  if (m[worst] < 1) worst <- worst[, 2:1, drop = FALSE]
  list(n = n, lambda_max = lambda, CI = index(lambda), RI = RI, CR = ratio(index(lambda), RI),
       GCI  = if (known > 0) sum(e^2) / 2 / (spare * known) else 0,
       CR_m = if (has_fuzzy) ratio(index(lambda), fuzzy_ri[1L, n]) else NA_real_,
       CR_g = if (has_fuzzy) ratio(index(root(sqrt(A[, , 1L] * A[, , 3L]))), fuzzy_ri[2L, n]) else NA_real_,
       pair = rownames(A)[worst], judged = m[worst], implied = others[worst])
}

# One-line reading of a consistency check; names the judgment to reconsider.
.ahp_verdict <- function(ch, cr_max) {
  if (ch$CR <= cr_max)
    return(if (isTRUE(ch$CR_m > cr_max || ch$CR_g > cr_max)) "Acceptable by CR, but not by the fuzzy CRs"
           else "Acceptable")
  ratio <- function(v, digits) {
    r <- signif(max(v, 1 / v), digits)
    paste0(if (v < 1 && r > 1) "1/", format(r))
  }
  sprintf("Too inconsistent; reconsider %s vs %s (judged %s, the other judgments suggest about %s)",
          ch$pair[1L], ch$pair[2L], ratio(ch$judged, 2L), ratio(ch$implied, 1L))
}

# Consensus index of Goepel (2018) from an items x respondents weight matrix.
.ahp_consensus <- function(W) {
  if (ncol(W) < 2L) return(NA_real_)
  entropy <- function(p) -sum(p[p > 0] * log(p[p > 0]))
  n <- nrow(W)
  # smallest diversity on the 1-9 scale: one item rated 9 against all others
  limit <- exp(entropy(c(9, rep(1, n - 1)) / (n + 8))) / n
  similar <- exp(mean(apply(W, 2L, entropy)) - entropy(rowMeans(W)))
  min(1, max(0, (similar - limit) / (1 - limit)))
}


# ---- internal helpers: alternatives and sensitivity --------------------------------------

# Scores from the priorities P (alternatives x criteria) and criterion weights g.
.ahp_synthesis <- function(P, g, synthesis) {
  U <- switch(synthesis,
    distributive   = P,
    ideal          = sweep(P, 2L, apply(P, 2L, max), "/"),
    multiplicative = log(pmax(P, 1e-300)))   # a priority of 0 has no logarithm
  raw <- drop(U %*% g)
  score <- if (synthesis == "multiplicative") exp(raw) else raw
  list(U = U, raw = raw, score = score / sum(score))
}

# Scores as the weight of one criterion moves from 0 to 1 and the others keep
# their proportions: raw = w * own + (1 - w) * rest, for every criterion.
.ahp_paths <- function(node, root, res, leaves) {
  # share of each criterion's weight that goes to each lowest-level criterion
  part <- matrix(0, length(leaves), nrow(node), dimnames = list(leaves, node$name))
  for (j in leaves) {
    k <- j
    p <- 1
    while (k != root) {
      part[j, k] <- p
      p <- p * res$local[[k]]
      k <- node$parent[match(k, node$name)]
    }
  }
  own <- res$U %*% part
  w   <- res$global[node$name]
  list(w = w, own = own, rest = sweep(res$raw - sweep(own, 2L, w, "*"), 2L, 1 - w, "/"))
}

# One criterion weight at a time: when does the best alternative, or any rank, change?
.ahp_weight_change <- function(node, root, res, leaves) {
  path <- .ahp_paths(node, root, res, leaves)
  alts <- names(res$raw)
  best <- which.max(res$raw)
  pair <- utils::combn(length(alts), 2L)
  rows <- lapply(node$name, function(k) {
    w <- path$w[[k]]
    # weight at which alternatives a and b tie
    tie <- function(a, b) {
      r <- path$rest[a, k] - path$rest[b, k]
      at <- r / (r - (path$own[a, k] - path$own[b, k]))
      # a tie at a weight of exactly 0 or 1 is never followed by a swap
      ifelse(is.finite(at) & at > 1e-9 & at < 1 - 1e-9, at, NA_real_)
    }
    # the same weight before all weights are rescaled to sum to 1, on which
    # Triantaphyllou and Sanchez (1997) base the percentages
    raw <- function(at) at * (1 - w) / (1 - at)
    nearest <- function(at) which.min(abs(raw(at) - w))
    pct <- function(at) if (length(at) && w > 0) 100 * (raw(at) - w) / w else NA_real_
    first <- tie(rep(best, length(alts)), seq_along(alts))
    first[best] <- NA
    swap <- tie(pair[1L, ], pair[2L, ])
    i <- nearest(first)
    data.frame(
      Criterion = k, Weight = w,
      `Stable from` = max(0, first[first < w], na.rm = TRUE),
      `Stable to`   = min(1, first[first >= w], na.rm = TRUE),
      `Change needed (%)` = pct(first[i]), `New best` = if (length(i)) alts[i] else NA_character_,
      `Any rank change (%)` = pct(swap[nearest(swap)]),
      Interpretation = if (length(i))
        sprintf("%s takes over from %s if the weight %s from %.3f to %.3f", alts[i], alts[best],
                if (first[i] < w) "falls" else "rises", w, first[i])
      else if (w == 1) "Cannot be varied, since every other weight is 0"
      else sprintf("%s stays first whatever the weight", alts[best]),
      check.names = FALSE, row.names = NULL)
  })
  do.call(rbind, rows)
}

# Repeats the analysis `n_sim` times with every judgment moved at random.
.ahp_simulate <- function(sets, used, n_sim, noise, res, leaves, run) {
  # On this scale 9, 1 and 1/9 are 8, 0 and -8, so a step means the same in both
  # directions and reciprocals stay reciprocal
  steps <- Map(function(J, u) lapply(J[u], function(a) ifelse(a >= 1, a - 1, 1 - 1 / a)), sets, used)
  move <- function(s) {
    e <- matrix(0, nrow(s), nrow(s))
    up <- upper.tri(e)
    e[up] <- stats::runif(sum(up), -noise, noise)
    top <- max(8, abs(s))
    v <- pmin(pmax(s + c(e - t(e)), -top), top)
    s[] <- ifelse(v >= 0, 1 + v, 1 / (1 - v))
    s
  }
  pick <- function(r) c(r$global[leaves], r$score)
  now  <- pick(res)
  type <- rep(c("Criterion", "Alternative"), c(length(leaves), length(res$score)))
  sims <- vapply(seq_len(n_sim), function(i)
    tryCatch(pick(run(lapply(steps, lapply, move))), error = function(e) now * NA), now)
  bad <- colSums(is.na(sims)) > 0
  if (all(bad)) stop("The sensitivity simulation failed for every set of judgments.", call. = FALSE)
  if (any(bad))
    warning(sum(bad), " of ", n_sim, " simulations had no solution and were left out.", call. = FALSE)
  sims <- sims[, !bad, drop = FALSE]
  ranks <- function(v) stats::ave(-v, type, FUN = function(z) rank(z, ties.method = "min"))
  r0 <- ranks(now)
  r  <- apply(sims, 2L, ranks)
  q  <- apply(sims, 1L, stats::quantile, c(0.025, 0.975), names = FALSE)
  data.frame(Type = type, Item = names(now), Estimate = unname(now), SD = unname(apply(sims, 1L, stats::sd)),
             `95% lower` = q[1L, ], `95% upper` = q[2L, ], `Same rank (%)` = 100 * rowMeans(r == r0),
             `Ranked first (%)` = 100 * rowMeans(r == 1), check.names = FALSE, row.names = NULL)
}
