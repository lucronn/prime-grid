# A paired test against direct coset traversal

## Protocol · December 20, 2026

Compare the [weighted interval check](prime_norm_window_wheel_emptybox.md)
to the [existing exact sphere traversal](prime_norm_window_blocks.py)
on the six-coordinate [shared-slope reader](prime_norm_window_wheel_slopebatch.md).
Use three methods with the same inputs and output contract.

1. Prepare the direct sphere basis once per batch, shift the
   coordinate box to its integer midpoint, and charge every
   coset walk. Retain the full energy interval, coordinate
   bounds and all three monomial checks. Count every node
   and any extraneous sphere leaves.
2. Apply the verified weighted rows for each target,
   recomputing the same reduction per panel as a control.
   Prepare a shared sphere basis lazily on the first pass.
3. Share both reductions, paying for every weighted check and
   any needed fallback. All arms must include coefficient
   preparation, right-hand sides, basis changes, empty cases
   and complete output recovery. Report ratios on identical
   batches. Treat the comparison with recomputing as a test
   of amortization. The direct shared sphere comparison is
   primary. Require lower pooled CPU on the ordinary batches
   and agreement even on the complete relaxed output sets.
   Price planted hits separately.

Use the previous scaled \(b=6,10,14,18\) grids, both supplied
vertical words, 471,080 ranks, 17 panels, Python Random(316).
Use \(M'=U^2\) as the panel digit step and sample distinct
digits below \(R^2\) with common slope and independent
intercepts and units on the miniature wheel at five.
For each batch create a companion with a true hit by
adjusting one digit, unit and intercept at panel eight,
rank 235,540. Start near .85 of the first spatial radius
and move inward or vary the other coordinate slightly to
obtain a distinct digit and unit. Confirm the hit by direct
signed norm evaluation. Compare with the finite signed-norm
oracle on the earlier radius-one boxes at \(U=16,32\),
\(z_0=3,7,11\), \(J=7,11\). Add an incorrect energy-clip
control and require counterexamples. Rotate method order on
each batch and run all scaled inputs again in reverse order.

Require exact equality of outputs and rank parities. Use a
single low-priority offline M4 thread, aim below two seconds
CPU with no GPU, cloud, full-width search or training. Keep
the 17-panel probability and full fallback prices in any
physical comparison. Derive a direct traversal node bound on
the actual distribution, or mark the sphere implementation
as a timing reference only.

## Result

Sharing the weighted check took **4.177 ms versus 20.557 ms**
for the shared direct sphere search on the eight ordinary
batches run in both orders, a **79.68% saving or 4.92×**.
On the companion batches the saving shrank to **8.29% or
1.09×**. Recomputing the weighted basis at every target
cost 2.22× the direct shared traversal on ordinary inputs.
The 662.65× comparison with a [generic visitor](prime_norm_window_wheel_emptybox.md)
does not describe the benefit against this implementation.

| Batches and order | Direct ms | Recompute ms | Share ms |
|---|---:|---:|---:|
| Ordinary forward | 10.692 | 22.751 | 2.009 |
| Ordinary reverse | 9.865 | 22.851 | 2.168 |
| Planted forward | 10.742 | 30.204 | 9.742 |
| Planted reverse | 10.679 | 30.814 | 9.903 |

The eight ordinary batches contained 136 empty queries.
The direct method visited 142 nodes each pass. The weighted
methods eliminated all 136. On the eight planted batches
the direct walk took 189 nodes. Both weighted methods
eliminated 128 queries and needed 56 nodes for the other
eight. All eight true hits including rank and monomials
were recovered. A single passing query in every batch
forces the second basis preparation in all eight batches.
On 12 dense radius-one controls all three methods matched
18 linear outputs and two true sites. Direct traversal
encountered 116 out-of-box leaves and 14 additional false
answers when omitting the energy bound.

The [replay](prime_norm_window_wheel_slopepilot.py) uses
the original scaled geometry on a wheel at five. It checks
each supplied panel's coefficients against direct center
construction outside the timing loop. All arms start with
the same supplied low word, digit, wheel offset, slope
and intercept inputs. Each computes the common coefficients,
applies every offset, tests all surviving monomials and
toggles the corresponding panel and rank in a set. The
timings include certificate checks and complete witness
collection. The set supplies sparse parity for these
controls. Bitset initialization and scanning belong to
the separate physical cost model. Each order uses the
same eight deterministic batches. No inference of a
population success rate follows from this design.

### A conservative direct traversal bound

Use the [earlier branching argument](prime_norm_window_blocks.md)
in six coordinates. Center each integer interval at the
floor of its midpoint and normalize by the ceiling of
half its span. The search radius is \(\sqrt6\). When
a projected interval branches at coordinate \(i\), the
squared orthogonal length there is at most 24. The
checked length ratios in the walker bound the squared
cost of nearest completions at all earlier coordinates
by \(24(2+4+8+16+32)/4=372\). Thus the completed point
has squared norm at most 378 and is in the box with
all six radii multiplied by 20. At a given depth with
multiple prefixes the completions are distinct. With
\(A_{20}\) counting the expanded congruence solutions,
even a traversal containing empty subtrees costs at most
\(7+6A_{20}\) nodes per call.

All physical spans are at least 166. For span \(d\) the
enlarged interval has at most \(20d+21\) integers. By
the [projected target law](prime_norm_window_wheel_emptybox.md)
each expanded integer tuple receives at most \(11/m\)
mass from the target. Multiplying the full span bound
by \((20+21/166)^6\) and summing over 17 panels gives
\[
 E\sum A_{20} <
 U (20+21/166)^6\,(.000017188316)\,
       8008360\cdot11\,2^{-38}/(1-2^{-40}) < .367U .
\]
No independence across words is required. The
\(2^{-22}\) overrun debit would permit a cap of
\(.367\cdot2^{22}U\) expanded points by Markov. Even
before multiplying by six, this is expensive. The bound
charges partial traversal, while the earlier 17.75
coefficient bounded whole existential searches of a
different price. Keep the [previous calendar](prime_norm_window_wheel_slopebatch.md)
and proof costs conditional on sufficient reader time.
The next test is to recover the original six coordinates
by exact inversion of the six reduced rows, accounting
for every possible translated right-hand side.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_wheel_slopepilot.py
~~~

The first launch stopped on the direct walker's indirect
NumPy dependency. With the cached dependency supplied,
the full run took .62 CPU and .72 wall seconds. Both
launches used .84 CPU and 1.05 wall seconds combined,
peak RSS 62,570,496 bytes on the M4. No GPU or cloud.
