# What can the overlaps predict before a fresh grid is drawn?

In our randomized 100-million-digit construction, choosing one eligible
prime pixel by its visible neighbors can improve the probability of a
prime by **less than \(2^{-7,406,659}\)** in absolute probability.
This holds for any ranking of the image made before drawing the random
multiplier and shift. It also bounds the improvement in the expected
fraction of primes in a list selected in advance.

The [viewer](<../../../../../../Explore Prime Grid.html>)
uses a different rule for the visible integers themselves. Among 16
six-line bands, shifts divisible by 30 in unfolded numbering included
16 of 16 winning placements. A shortlist of 640 placements based on
2,310 included 12 winners among 723,182 possible shifts. The replay
also reproduced **292 vs 293 primes** in 10,844 matched pairs of 365-bit
numbers. The argument below explains why this experiment has virtually
no scope for improving the average success rate. [Scans and controls](grid_scan_winners.md)

## A change of variables

In the [affine construction](grid_sphere_shortlift.md), fix any allowed
\(\beta\). Let \(M=Wq\), \(c=2^{R+11}3^{16}\) and let \(B\) be the
intercept with shift zero. At prime address \(Y<a\le U\) the integer is

\[
  N_a=B+c(Mh+av),\qquad
  H=\left\lfloor\frac{2^{R-11}}{2\cdot3^{16}M}\right\rfloor-2U-1 .
\]

Draw \(v\) uniformly from the units in \([0,M)\) and \(h\) independently
and uniformly from \(0,\ldots,H-1\). Each eligible address is a unit
modulo M since the primes in W are at most Y and \(q>U\).

To compare addresses, start with a common random unit u and a uniform
independent row j in the same ranges. For each a set

\[
  v_a=ua^{-1}\bmod M,\quad d_a=(av_a-u)/M,\quad
  h_a=(j-d_a)\bmod H.
\]

Multiplication by the inverse permutes the units. For each unit, shifting
j permutes the rows. Thus \((v_a,h_a)\) has exactly the required
distribution. Since \(0\le d_a<a\), whenever \(j\ge U-1\) **all**
the resulting integers equal \(B+c(Mj+u)\). For any two addresses
the probability of different primality indicators under this pairing
is at most \((U-1)/H\). This bounds the difference in their marginal
probabilities. Linearity of expectation gives the same bound for the
mean yield of any two lists fixed independently of v and h.

The argument pairs different random draws for each address. On a single
real grid all addresses share the same draw. Joint probabilities, the
chance of at least one hit in a list, rankings using observed divisibility
of the generated numbers, and fixed grids require separate analysis.
The formula applies only to this affine construction. Mersenne numbers
\(2^a-1\) use a different map from address to candidate.

## Checks

* At \(R=180,\ Y=31,\ U=536838145\), the exact height is
  \(902231141701087\). The bound is \(5.95012\cdot10^{-7}\) in probability,
  or under 0.000060 percentage points. The replay recovers the same
  ordered address digest using the installed viewer, then checks the
  integer identity, including the wrap term, at all 21,688 addresses.
* At \(R=166096403,\ Y=110000000,\ U=218000000\), direct integer arithmetic
  gives 158,689,679 bits for M and 7,406,688 bits for H. Since
  \(U<2^{28}\) and \(H\ge 2^{7406687}\), the stated bound follows.
* Exhaustive checks at \(M=985,\ H=30\) cover 23,520 draws per address
  for each of two values of \(\beta\). Addresses 7, 11 and 13 gave
  prime counts of 1,988 / 1,907 / 1,963 and 1,913 / 1,891 / 1,884.
  The largest difference in one-sided support size was 3,328, below
  the 10,192 allowed by the bound. Every draw occurred exactly once.
* An independent check used the direct map \(v'=av/b\bmod M\),
  \(h'=h+(av-bv')/M\bmod H\). For \(M=635,H=22,a=7,b=11\) it matched
  every draw and found 1,736 wraps in 11,088 draws per \(\beta\).

[Offline replay](grid_scan_coupling.py)

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_scan_coupling.py
~~~
