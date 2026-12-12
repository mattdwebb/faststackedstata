# Prepared repeated-cross-section stacked DiD

The repeated-cross-section shortcut stores weighted state-period QR factors and
raw cross-products, including within-cell covariate variation. Every assignment
rebuilds stack eligibility, corrective weights, regression transforms, and
cluster scores. Native CR1 still uses the original stacked observation count and
original inference clusters.

The shortcut checks rank and cancellation conditions and uses the transparent
observation-level calculation when those checks require it. Both coefficient-only
and native calculations follow the same stability rules. The panel path retains
its observation-level regressions. The suite can reuse the prepared objects
across scalar assignments and cluster deletions.

Validation compares the prepared and transparent calculations under the same
assignments and physical cluster deletions, including weighted/covariate cases,
support changes, and numerical edge cases. No assignment-dependent nuisance
model, control set, or aggregation denominator is assumed to remain fixed merely
because the underlying observations have not changed.

Timings depend on sample size, event windows, and the requested inference. These
shortcuts do not imply a speed gain for every supported specification.
