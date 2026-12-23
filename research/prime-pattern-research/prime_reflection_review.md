# Independent controls for the reflection bounds

## Protocol · 2026-12-19

Recompute numerical endpoints for the [paired shifts](prime_reflection_pair.md),
[whole transformed profiles](prime_joint_counts.md)
and [unscaled common-length vector](prime_reflection_grid.md).
Check each window count, the transition and cluster
constants, the conversion to prime probability and all
fixed cost terms entering the three estimates. The
full-vector bound has a missing weight hypothesis.
Test the local factorization separately from that
hypothesis.

* Enumerate all small profiles and their conditional
  exponential sums. Compare their mean absolute values
  to the product formulas at odd denominators including
  three. Check the loss when tripling frequencies,
  including the exact zero. Challenge incorrect treatment
  of a third as a nonzero frequency after tripling.
* On two small affine grids use a common length at four
  slots. Form the full even-subset weighted matrix
  directly and by multiplying the local two-bit layers
  on each frozen carry interval. Check all coefficients
  and operator bounds, including unused high bits in
  the endpoint signs. Compare the actual two-anchor count
  of low-weight words with the sum of squared frequencies
  of low weights. Check that a larger circle can break
  the local estimate.
* Verify the two-coordinate carry comparison used in
  the aggregate parity calculation. Count rank ties and
  changes when strict comparison is lost. These tests use
  arithmetic controls only. Reject any unexplained
  discrepancy, and retain the production weight
  distribution as an explicit open condition.

## Results

The [control program](prime_reflection_review.py) checks all
seven entries in the pair and triple table, all four
transformed profile bounds and both conditional
full-grid estimates. The last two assume the stated
small-weight bounds. The program checks the numerical
consequences of those assumptions. It uses rational
inequalities for the final costs and a combination of
rational arithmetic and ordinary floating-point checks
for the intermediate trigonometric and cluster estimates.

For four pairs the exhaustive profile histogram
matched the product expression in 120 cases at
denominators 3, 5, 9, 11, 15 and 31, to absolute
error below \(10^{-12}\). The two nonzero thirds
become zero under tripling. The [profile proof](prime_joint_counts.md)
now removes both from the initial common set, since
their denominators cannot contain a retained sieve
prime. It restores the full nonzero superset only
after tripling. This keeps the separated-prefix
estimate valid at the lowest bands.

For \(l=5,d=4\), \(W=3,15\) and offsets
\(3+Wj\) for \(j=0,1,7,18\), take every nonempty
even subset on each frozen carry interval. At
\(u=\sqrt2\exp(.373\,\mathrm i)\) the layer
product and the direct signed matrix agreed on
287 matrices after removing the two boundary
signs and the one low-side correction. The column
bits are eliminated in reverse order, requiring
an explicit final row permutation. The largest
singular value was at most \(1+10^{-12}\).
All 1,435 fixed-weight coefficient norms were
within \(10^{-12}\) of the required upper bounds
or smaller. A local mixed block at radius 1.5
has norm \(1.5/\sqrt2>1\).

At weight cutoff two, enumerating 2,097,152
ordered anchor pairs confirmed the common-count
identity. The test uses the \(2l\) queried bits
and drops the independent unused top bit at
position \(2l\). It checks the identity only.
A bound on the count at the physical cutoff for
16,777,216 slots remains open.

The two-coordinate carry comparison on two
five-bit summands and three pairs of positions
gave 3,072 correct products including 2,016
individual rank ties. Using a non-strict carry
comparison changed 880 products. This checks
the predicates underlying the [rectangle sweep](prime_reflection_grid.md).
The implementation cost of the sweep at scale
has yet to be measured.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_reflection_review.py
~~~

The initial control used .708 as an upper bound
for \(1/\sqrt2\), too coarse to certify .855 for
the single-transition slab. It stopped at this
inequality after .13 M4 CPU seconds, .14 wall
seconds and 36,798,464 bytes peak RSS. The tighter
rational .707107 sufficed. The successful replay
took .26 M4 CPU seconds, .29 wall seconds and
45,907,968 bytes peak RSS. No GPU, production
prime tests, training or new holdout were used.
