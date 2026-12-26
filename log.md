# Work and verification log

26 December 2026 UTC. We checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-005942/), the published-results index, same-problem issue searches and [Kuznetsov et al., arXiv:1504.04723v4](https://arxiv.org/abs/1504.04723v4), especially Sections II and V. We found no same-problem submissions in the searches. The preprint discusses stability below threshold and the equilibrium lower bound. Here we prove equality on explicit supercritical regions, including unequal damping. We do not assert a comprehensive priority search.

## Development

The positive rescaling makes the linear two-mode block symmetric and its nonlinear rotation skew. For equal damping we wrote the sum and difference of the squared amplitudes as past averages involving the third amplitude. Adding an exponential average to the angle gives a monotone quantity with a variance term. To avoid assuming any instantaneous sign of the third amplitude, we used the directions of departure from and approach to the origin to exclude a return orbit. Compactness and uniform neighborhoods of the sinks then extend this convergence to open sets.

For unequal damping we replaced the difference of squares by the full numerator of the angular velocity after removing the rotation. This introduces a covariance. Freezing the mean at the time of interest gives the norm estimate for the past convolution on the weighted space, and an absorbing bound for the last two modes gives constants independent of pump strength.

At threshold the only bounded complete orbit is the origin. A preliminary argument for nearby parameters used compactness and a graph over the slow coordinate. For an explicit range we bounded the maximum energy using a trajectory at its global maximum, and used the two exponential lag distributions to control the product term. Independent checks of this calculation found an omitted term $2L\langle qW\rangle_p$ in an early draft. We restored the term, increased the admissibility test's energy bound by including $L\rho$ in the estimate, and verified the revised condition in two independent readings. The exact algebra test rejects the old expression.

## Checks and scope

* We differentiated the rescaled energies and angle, evaluated the characteristic polynomial by determinant substitution and checked the covariance inequality after clearing denominators. We checked the boundary cases of equal damping and $b=1$, the angle at both eigenlines, the complete orbit argument in both time directions, the averaged lag density and the strict graph inequality. An incorrect cubic constant and deletion of the covariance term are detected by symbolic substitution.
* At 100 decimal digits, 33 triples including $r=1$, $\alpha=b$ and $\mu=b$ were tested in the original coordinates. Matrix exponentiation and singular values at three times per triple gave dimensions no smaller than the claimed value within tolerance. We independently checked the sink spectra and five examples of the threshold criterion. These are finite numerical comparisons only.
* The common-time upper bound uses exterior powers and a block inequality for the logarithms of singular products. We checked the short blocks at both ends and why invariant measures are supported on equilibria. This avoids interchanging the supremum over the attractor with a pointwise time limit.
* We inspected the printed denominator in the displayed estimate on page 10 of the cited preprint directly in the PDF. Its literal unrestricted reading at $\sigma=2,b=1,r=3$ conflicts with the equilibrium lower bound. Our observation concerns this reading alone.

The sufficient regions may be conservative. We make no claim that convergence is necessary for equality or that the formula holds in the remaining coexistence regimes.
