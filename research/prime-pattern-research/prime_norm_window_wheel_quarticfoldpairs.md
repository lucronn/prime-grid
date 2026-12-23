# Cancelling the actual shifted squares across all 633 rows

## Protocol · December 20, 2026

The [radial calculation](prime_norm_window_wheel_quarticradial.md)
priced complete translates. Try a direct cancellation at
the requested radii only. Put \(X=2^a,\ R=X^2,\ c=tX+v\)
and \(N_c=R^2+cR+1\), with
\(t=(-1)^a s\) and the usual 633 admitted \((v,s)\).
For a binary mask on any rows, form the XOR list of
\(N_c-x^2\) for positive odd \(x\), keeping entries
at least 16 divisible by 16. Pair this list with
positive squares \(y^2,\ 4\mid y\) for the requested
ordinary Gaussian parity. Check the alternative of
putting the shifts on the even coordinate first.
Focus on exact cancellation before emitting any list.

* The prime-researcher agent predicts 106,439 repeated
  odd-side entries at even heights and 106,418 at odd
  heights starting at 12, each of multiplicity two.
  Verify by a direct pair calculation in the parent
  process and a table of differences independently.
  Include all shifts, both numerical signs, compatible
  first coordinates, positivity edges and an ungated
  control. Check a proof for every submask, including
  whether the full panel maximizes fractional erasure.
  Check complete small lists directly on smaller bands.
* Test a stronger prediction. At the physical heights
  **no repeated entry is a positive square**. Try the
  [fixed-period square sieve](prime_norm_window_wheel_quarticdyad.md)
  on these entries. Group by multiplier difference,
  paired signs and midpoint. Use a common translation
  over all compatible first multipliers. Handle the
  prime three separately if a denominator vanishes.
  Check the modular shifts against direct Euler tests
  and require every physical lift to have an explicit
  nonsquare witness or be reported unresolved. Include
  a small-height true shared square and a surviving
  periodic cell as controls. This precedes any TF17
  or TF18 conditioning.
* For folding the even axis first, check all small
  multiplicities including triples. Bound the total
  bit erasure on the physical panel without generating
  large divisors or candidates. Give no credit for a
  faster calendar without pricing the surviving parity
  or acquisition. Compare the exact terminal pairs
  against the [joint small panels](prime_norm_window_wheel_quarticjointbox.md)
  at eight and nine.

Use one low-priority M4 CPU thread, tiny arithmetic, no
device or cloud. Do not expand physical targets. Use
the newly confirmed [single-comparison schedule](prime_norm_window_wheel_quarticsingle.md)
including screening, proof and independent verification.

### Remaining controls after the odd-side sieve

At each physical height all repeated odd-leg entries
failed the final square test. The independent agent
sieve used a different exponent ladder. For the even
axis compare exact histograms and the difference count
on the positive \(t=1,\ 1\le v\le63\) rows at \(a=6\)
to include higher multiplicities. For the odd leg use
the same miniature set and compare the exact XOR
support against the collision correction. Test all
endpoint pairs by direct inversion modulo \(R/16\)
at eight and nine and compare the shared ordinates
to direct midpoint pairs. Test the analytical bound
on the odd divisor function by outward arithmetic.
Keep cross-exponent comparisons for a separate test.

## Result on the whole physical strip

For each fixed \(a\) from 83,048,202 through 83,154,697,
**no two distinct signed target rows have the same
positive even coordinate in a Gaussian representation.**
This holds for every representation, without coprimality,
primality or a preliminary small-factor screen. Thus
sharing the odd-square list across any collection of
labels cancels some intermediate terms, but it cancels
zero terms actually used in a final square match. The
result is conditional on neither a prime rate nor an
independence model.

### Exact cancellation before the final lookup

For \(a\ge12\), order \(c_i<c_j\) and write
\(g=c_j-c_i\). A repeated value means
\[
        x_j^2-x_i^2=Rg,\qquad x_i,x_j>0\text{ odd}.
\]
Exactly one of \(x_j-x_i,x_j+x_i\) has valuation one
at two. The other is divisible by \(R/2\). It must
be the sum, since otherwise \(Rg>R^2/4\) while
\(g\le2X+478<R/4\). The coordinate bound \(x<R+X\)
therefore gives
\[
 x_i=kR/4-q,\qquad x_j=kR/4+q,\qquad
  k=1,2,3,4,\qquad q=g/k .
\]
Require integral \(q=\pm1\bmod8\) to give odd squares
one modulo 16. The common residual is
\[
 W=(1-k^2/16)R^2+R(c_i+c_j)/2+1-q^2.
\]
For \(k\le3\) it always exceeds 16 at these heights.
For \(k=4\) it is at least 16 precisely for positive
\(c_i+c_j\), since this sum is even and \(q^2<R/2\).
The counts depend only on the parity of \(a\).
The sign convention and \(2X\bmod 8k\) are fixed
there, and the last positivity test reduces to the
signs or the sum of the two multipliers.

A pair can meet for at most one \(k\). Only 1 and 3
could compete by two-adic order, and \(q,3q\) cannot
both equal \(\pm1\bmod8\). No bucket has three terms.
Indeed the four neighborhoods of \(kR/4\) of radius
\(2X+478\) are disjoint and each \(x_i\) has only
one possible partner in its neighborhood. Equal
coordinates at a common residual would force the
same row. The prime-researcher agent gave this
classification and the extremal graph argument.

The largest allowed \(x\) before the residue test is
\(\lfloor\sqrt{N_c-16}\rfloor=R+tX/2+\lfloor(v-1)/2\rfloor\).
For either parity of \(v\), squaring the two adjacent
bounds proves it directly for \(X\ge4096\). Thus each
row contributes \(R/4+tX/8+\lfloor(v+13)/16\rfloor+
\lfloor(v+1)/16\rfloor\) before combination.
The sum over the 633 rows is
\(633R/4+(-1)^a X/8-47\).

| Parity | \(k=1\) | 2 | 3 | 4 | Pairs | Deleted terms |
|---|---:|---:|---:|---:|---:|---:|
| Even | 50,086 | 25,047 | 25,043 | 6,263 | 106,439 | 212,878 |
| Odd | 50,086 | 25,047 | 25,043 | 6,242 | 106,418 | 212,836 |

The full collection maximizes the fraction erased.
Give each pair an edge. There are no edges within
one class of \(c\bmod8\), so a subset of size \(m\)
has at most \(7m^2/16\) edges by Cauchy. For \(m\le360\)
this is at most \(157.5m\), below the full edge count
per row, between 168 and 169. Otherwise deleting
\(j=633-m\) vertices loses at least
\(315j-\binom j2\ge179.5j\) edges by the measured
minimum degree on both parity graphs. Each row's
weight is within .1% of \(R/4\). Thus small subsets
remain worse after weighting, and for the larger
ones the removed edges per removed weight exceed
the full ratio. Without the modulo-16 gate there
are 100,170, 50,087, 50,085 and 12,523 or 12,482
pairs in the four columns, with minimum degree 631.

### Physical square exclusion

There are 11,334,209,536 paired residuals before
the final square test across these fixed heights.
For each parity group the rows by \(t_i,t_j\),
\(\delta=v_j-v_i\) and \(k\), leaving a bit set
of possible \(v_i\)'s. There are 963 nonempty groups
per parity. For a small odd prime \(p\) the test on
\(W/R\) is a translated square mask on \(v_i\),
since \(R\) itself is a unit square. Use
\[
 W/R=R+t_iX+v_i+(1-(kR/4-q)^2)/R .
\]
When \(k=p=3\), compute \(g\) modulo nine before
dividing by three. The period of \(2^a\bmod9\)
is six, dividing all the stages. Every mask admits
zero. The residual condition is necessary, so a
failed square test excludes the complete cell.

| Parity | Period 60 | 180 | 360 | 2,520 | Physical lifts | Last cleanup prime index |
|---|---:|---:|---:|---:|---:|---:|
| Even | 7,831 | 2,876 | 2,990 | 2,898 | 121,725 | 22 |
| Odd | 8,583 | 3,742 | 3,850 | 3,704 | 155,580 | 20 |

The stages respectively add 11, 8, 5 and 17 primes
below 65,536 whose orders divide the current period.
Each stage counts cells in its longer period.
For each of the 277,305 final actual lifts, use fresh
primes on the independently scaled integer
\[
 16k^2W=(16-k^2)k^2X^4+
  8k^2X^2((t_i+t_j)X+v_i+v_j)+16(k^2-g^2).
\]
All fail by the 22nd prime. The direct Euler checks
of the mask offsets included 30,176 entries. A separate
prime-researcher computation used the scaled expression
throughout, periods \(4,12,24,120,360,720\), and primes
through 1,600 followed by unused primes through 500.
Its 7,144 last cells lifted to 1,057,270 cases, also
all excluded.

The small control heights 12 through 16 have 2, 1, 1,
2 and 0 shared squares. At 12 the rows
\((t_i,v_i)=(-1,66),(t_j,v_j)=(1,62)\) share
\(y=32,704\), and \((1,127),(1,131)\) share
266,240. The independent ordinate walk at eight
and nine reproduced the earlier 677 and 657 terminal
pairs and 105 and 87 ordinary odd labels. It found
24 and 19 shared ordinates, all confirmed by midpoints.
This is a finite exclusion on the physical strip.

### Putting the shifts on the even leg

The other prime-researcher agent supplied the following
bound. Write \(y=4w\) and \(g=2^s m\) with \(m\) odd.
Two equal outputs \(N_i-y_i^2=N_j-y_j^2>0\)
give \(A=w_j-w_i,\ B=w_j+w_i\) with
\[
 A B=2^\nu m,\quad \nu=2a-4+s,\quad
 A,B\text{ even},\quad 0<A<B,\quad 4(A+B)^2<N_j .
\]
Conversely these conditions suffice. There are at most
\((\nu-1)\tau(m)/2\) pairs. In a bucket of multiplicity
\(l\) the erased count \(2\lfloor l/2\rfloor\) is at most
\(2\binom l2\). Equality can fail substantially. On
the small \(a=6\) positive-sign sample the even leg
gave multiplicity up to eight, 7,092 pairs and 9,384
erasures. The odd leg gave 470 pairs and 940 erasures.

For \(k=23\), expand \(\log(e+1)\) at each prime
multiplicity \(e\) in increments \(\log(1+1/l)\).
Subtract \(\log p/k\) per occurrence and sum positive
parts over all odd integers \(p\ge3\). For
\(Y=(1+1/l)^k\) the sum of \(\log_+(Y/p)\)
is below \(Y/2\), by integrating the count of odd
integers through \(t\) against \(dt/t\). No positive
terms remain beyond \(l=20\). Thus
\[
 \log_2\tau(m)
 \le \frac{\log_2 m}{23}+
  \frac{\sum_{l=1}^{20}(1+1/l)^{23}}{46\log2}
 <\frac{a+2}{23}+263479 .
\]
For any nonempty mask use at least \(R/5\) entries
per selected row, at most 632 partners and \(\nu<3a\).
The erased fraction at the first height is below
\(2^{-162222093}\) by outward rounding. This counts
collisions before the final odd-square test. It gives
no exact exclusion of shared first coordinates.

## Replay and price

The [replay](prime_norm_window_wheel_quarticfoldpairs.py)
uses ordinary integers and short modular tables. The
two timed invocations used 2.32 CPU and 2.53 wall
seconds on one M4 thread, peak 98,369,536 bytes.
Agent arithmetic was separate and unmetered.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u prime_norm_window_wheel_quarticfoldpairs.py
~~~

The positive simplification is that each supplied
even coordinate can belong to at most one accepted
row at a fixed height. Finding occupied coordinates
remains open. The literal shifted lists still have
order \(X^2\) per row. No GPU, cloud, physical target
verdict or priced gain. Use 259,378.68 projected
years at .500099617650 on the single-comparison
schedule, including the TF17 supply, concurrent M4,
proof and independent replay. Next test whether the
same uniqueness extends across all 106,496 heights.
