# Order-based sieve experiment, 2026-12-16

Freeze before counting admissible primes or labeling toy candidates.

For \(N=(2^s r)^{2^m}+1\), use the upper quarter of the integer range
\(0 \le r < 2^s\). The target has \((m,s)=(22,40)\). Test whether
screening only primes compatible with the forced multiplicative order,
through \(B=2^{38}\), could raise prime yield per remaining test at least
10-fold over the unscreened family. Reject the 10-fold claim if a union
bound proves more than a tenth of the pool survives. Also tabulate
\(B=2^{32},2^{35}\) as nested cost diagnostics. Relative to ordinary
trial division to the same depth, the predicted gain in yield is exactly
one. A single different survivor, or the elimination of a prime, falsifies
the sieve implementation.

Use a progression sieve for the target and cross-check its prime list with
deterministic Miller–Rabin. For a separate direct check use every candidate
with \(s=10\), \(m=2,3,4\) and all primes to 4096, comparing direct
division against the residue screen. Prove toy labels via Proth's theorem
and Euler's criterion. Leave \(m=5\) untouched. This is exhaustive testing
of fixed predicates with no learned ranking, random split or fitted
threshold. Report the cost of forming each sample, both screens, labels and
a second proof calculation. Target costs are conditional on an explicit
prime-density model and relative throughput.

## Analytic extension after the first result

The first finite-interval bound weakens as the divisor limit approaches
the interval length. Before evaluating the extension, switch to
\((m,s)=(11,81120)\), again the upper quarter of multipliers. Bound
the true surviving fraction at depths \(2^{40},2^{84},2^{1024}\) by
comparing 63-term inclusion–exclusion with the independent residue product.
Compute the product only to \(2^{23}\) and use Brun–Titchmarsh above it.
Test whether the extra screening from 40 to 84 bits can reach 10×,
or from 84 to 1,024 bits can reach 1,000×, granting it zero cost. Reject
only if the rigorous upper ceiling falls below the respective threshold.
No candidate labels are required for these two deterministic inequalities.
