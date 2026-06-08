# drlateq: Doubly Robust Local Distributional and Quantile Treatment Effects

Estimates local distributional treatment effects (LDTE) and local
quantile treatment effects (LQTE) for the subpopulation of compliers,
using observational data with a binary endogenous treatment and a binary
instrument. Implements doubly robust estimators in the spirit of the
doubly robust local average treatment effect package 'drlate', extending
them from the mean to the full outcome distribution. Standard errors are
computed by stacking the moment conditions of every estimation stage
into a single M-estimation system and applying a smoothed estimating
equation so that the quantile moments are differentiable; a
cluster-aware bootstrap is provided as a bandwidth-free cross-check.

## See also

Useful links:

- <https://github.com/kvenkita/drlateq>

- <https://kvenkita.github.io/drlateq/>

- Report bugs at <https://github.com/kvenkita/drlateq/issues>

## Author

**Maintainer**: Kailas Venkitasubramanian <kailasv@gmail.com>
