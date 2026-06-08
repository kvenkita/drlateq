# drlateq: Doubly Robust Local Distributional and Quantile Treatment Effects

Estimates local distributional treatment effects (LDTE) and local
quantile treatment effects (LQTE) for the subpopulation of compliers,
using observational data with a binary endogenous treatment and a binary
instrument. Implements doubly robust estimators in the spirit of the
doubly robust local average treatment effect package 'drlate', extending
them from the mean to the full outcome distribution. The methods build
on the local average treatment effect framework of Imbens and Angrist
(1994) [doi:10.2307/2951620](https://doi.org/10.2307/2951620) , the
instrumental-variables quantile estimator of Abadie, Angrist and Imbens
(2002)
[doi:10.1111/1468-0262.00270](https://doi.org/10.1111/1468-0262.00270) ,
and the unconditional quantile treatment effects of Frolich and Melly
(2013)
[doi:10.1080/07350015.2013.803869](https://doi.org/10.1080/07350015.2013.803869)
. Standard errors are computed by stacking the moment conditions of
every estimation stage into a single M-estimation system and applying a
smoothed estimating equation so that the quantile moments are
differentiable; a cluster-aware bootstrap is provided as a
bandwidth-free cross-check.

## See also

Useful links:

- <https://github.com/kvenkita/drlateq>

- <https://kvenkita.github.io/drlateq/>

- Report bugs at <https://github.com/kvenkita/drlateq/issues>

## Author

**Maintainer**: Kailas Venkitasubramanian <kailasv@gmail.com>
