# A scalar address from one normalized count

## Protocol · December 20, 2026

The [simultaneous calculation](prime_norm_window_wheel_concurrent.md)
gave eleven 20-bit linear sums in the products of seven
different integer counts. Use its identical \(11\times2^{19}\)
law, \(2^{25}\) wheel, fixed passing class, 64-bit denominator,
all prior losses, setup, slots, reserve, proof and verification.
Credit only an isolated prime in the first prime-bearing panel.
Try replacing the seven factors by a univariate polynomial
of a **single** normalized count. Before the parent replay,
the prime-researcher agent found the eight-root and twelve-root
variants and checked their constants independently.

* For \(C=(1*\chi_{-8})(N)/2\), and separately \(\tau(N)/2\),
  test polynomials modulo \(2^{20}\) equal to one at 1.
  For degree six kill zero and every even power of two
  (meaning powers \(2^t\) with \(t\ge1\)). Charge repeats
  with positive count, using the short-interval estimate
  after division by a squared prime. Also try primitive
  norm counts and coprime factor pairs, charging the gcd
  or square removal. For degree eight include \(3\cdot2^t\),
  and for degree twelve kill every even integer. Prove
  sharp degree and ordinary multiplicative complexity
  in each domain, allowing additions and constant scales.
* Test the exact integer circuits, full even residue
  classes for the universal case, small signed primitive
  and imprimitive counts, split and inert repeats, cubes,
  multiple squares, high powers, normalization and false
  words from dropping roots. Check the old proof budget
  and all new losses. Compare shorter words spanning the
  same address and the price of linear aggregation.
* Test the tempting shortcut of applying the polynomial
  **after** summing over ranks. With opaque inputs in
  \(\{1\}\cup2\mathbb Z/2^{20}\), require exact summation
  for arbitrary patterns, then only detection and recovery
  at zero or one active position. Bound the number of
  nonadaptive linear measurements using the image group.
  Check all small matrices, allowing nonunit weights and
  arbitrary nonlinear postprocessing. Distinguish this
  stronger domain from the actual labels. Retire any
  proposed speedup if it loses the necessary acquisition
  cost. Symbolic production sizes, low-priority M4, no
  production draws, predictive holdouts, GPU or cloud.

### Repeat controls after the first run

The 20,000-label ceiling failed the required mix of
multiple-square and cube tests. Enlarge to 50,000 to
include \(17\cdot5^2\cdot7^2\) and a fifth power
times a prime. Require nonzero counters for every
specified branch. Separately force a mixed multiple
at count ten where the eight-root test fails.

### Isolating interference after the second run

The six-root signed-count bound is within .000104
of using the full polynomial. For the plain half-divisor
count test the same six roots. Bounding every repeated
factor anywhere by the elementary \(1/Y\) would cost
.25. Use the fact that the polynomial vanishes modulo
two on even inputs. Debit only same-panel pairs of
a prime and a possibly interfering square, excluding
the old odd-composite event. For small squares use
units modulo 210 and the slope multiplier in both
directions. For larger ones use the full tail union.
Compare with the stronger positive norm restriction
and retain the old ten-panel negative control.

## Result

One ordinary normalized norm count, or just the
half-divisor count, suffices in place of the joint
product on each rank. The universal version uses four
multiplications of variable values, the restricted
version three. On the same eleven panels as the
[seven-form scalar](prime_norm_window_wheel_concurrent.md)
the universal version gives a **.50947670** net lower
bound and the three-product version gives **.50947669**
after its extra loss. These require Dirichlet GRH and
timely exact answers. The arithmetic starts from a
supplied count for each individual rank. The physical
cost of providing those counts or their weighted sum
is unresolved.

### Counts and polynomials

At \(N\equiv17\bmod72\) all labels are nonsquare.
Set \(C=(1*\chi_{-8})(N)/2\) or \(C=\tau(N)/2\).
At a prime both give one. Let \(h\) count primes
of odd valuation. If the norm count is positive,
each of those primes splits. Each contributes an
even factor before division by two. Thus
\(2^{h-1}\mid C\) in either case. Odd composite
counts require \(N=p f^2,\ f>Y=2^{25}\), covered by
the [existing debit](prime_norm_window_wheel_conditional.md)
even for the divisor count. At a squarefree composite
either \(C=0\) or \(C=2^{h-1}\).

For each row below take \(P(x)=c\prod_{a\in A}(x-a)\)
over \(\mathbb Z/2^{20}\), normalizing \(P(1)=1\).
Use the scalar
\[
 W=\sum_{i=0}^{2^{19}-1}(2i+1)P(C_i)\bmod 2^{20}.
\]
Continue on even, decode \(\lfloor W/2\rfloor\)
on the first odd word, and permit one guarded proof.

| Degree | Roots \(A\) | \(c\) | Killed inputs besides zero | Products |
|---:|---|---:|---|---:|
| 6 | 0, 2, 4, 8, 16, 32 | 948819 | \(2^t,\ t\ge1\) | 3 |
| 8 | 0, 2, 4, 6, 8, 12, 16, 24 | 347357 | \(2^t,3\cdot2^t,\ t\ge1\) | 3 |
| 12 | 2, 4, …, 24 | 40009 | All even integers | 4 |

In the first row, for \(t\ge6\) the product has
valuation \(t+15\). In the second, any multiple of 16
gives at least \(4+16=20\) by summing the guaranteed
valuations at the eight roots. The other required
inputs are roots. In the last row put \(x=2v\).
The product before normalization equals
\(2^{12}12!\binom{v-1}{12}\), including \(v=0\).
Its valuation is at least 22.

The three-product degree-six circuit uses \(y=x^2\)
and evaluates a monic sextic with coefficients \(c_j\)
before normalization by
\[
 y\{y(y+c_5x)+c_4 y+c_3x\}+c_2y+c_1x+c_0 .
\]
For degree twelve first compute \((x-13)^2\) and
evaluate the monic sextic with roots \(1,9,25,49,81,121\)
there. For degree eight set
\[
 y=x^2,\quad Q=y(y-36x)+374y-1320x-304,\quad
 L=2y+11304x .
\]
The unnormalized value is
\[
 (Q+L)(Q-L)-92416-2572032x+128440384y .
\]
These identities count nonscalar products only.
Multiplication by constants and additions still cost time.

For sharpness take respectively the nodes in the first
two rows, and \(0,2,\ldots,22\) in the third. In ordinary
rational interpolation the maximum 2-order of any node
denominator is 15, 16, 19 respectively. A polynomial
with integer coefficients of degree below the number
of nodes, vanishing modulo \(2^{20}\) there, must have
even value at one. Indeed lift coefficients to integers,
interpolate, and each summand has positive 2-order.
This proves the degree lower bounds for the specified
domains, even with any unit value at one. An arithmetic
circuit starting with a variable and constants, using
additions, subtractions and \(m\) nonscalar products,
has degree at most \(2^m\). The product counts in the
table are therefore sharp. For a domain containing
every \(2^t,\ t\ge1\), even if zero is omitted it is
forced modulo \(2^{20}\). Adding an odd prime to the
modulus cannot help this universal polynomial task,
since some positive power of two is one at that prime.

### Repeated factors and primitive counts

The six-root polynomial misses \(3\cdot2^t\) for
\(t=1,2,3,4\), at valuations 7, 12, 16, 19. The
eight-root polynomial misses ten, realized for example
by \(11^4\cdot17\cdot193\equiv17\bmod72\), checked
by a separate signed count. Thus repeated primes matter.

* For a primitive count require coprime coordinates in
  \(a^2+2b^2=N\) and count \(a,b>0\). Each split
  prime's entire power goes to one of the two conjugate
  ideals, since both would imply a rational common
  divisor. An inert factor forces a common divisor or
  zero representations. Thus this is zero or
  \(2^{\omega(N)-1}\). Counting coprime positive
  factor pairs up to exchange always gives the latter.
  At nonzero counts the six-root polynomial leaves
  exactly the single-prime powers. Composite powers
  are already of the form \(pf^2\) as \(N\) is nonsquare.
  The gcd filters or square-divisor corrections are
  additional acquisition work.
* For degree eight write \(N=m^2 u\) with \(u\)
  squarefree. At \(m\le Y^2\), either \(m=1\) or \(m\)
  is a prime larger than \(Y\). One doubled prime
  introduces a factor of three in the divisor count,
  also in the positive norm count if split. An inert
  square has factor one there. One cubed prime supplies
  a factor of four if represented. Apart from the
  old \(pf^2\) cases, every resulting count belongs
  to the eight-root domain. For \(m>Y^2\), fix all
  short draws. Each \(m\) that can occur specifies one
  class for \(v\) modulo \(m^2\), as it is coprime
  to the fixed step. With \(T=2^{166096404}, V=2^{240}T\)
  and \(m<2T\), the full-slot debit is at most
  \(2^{23}(Y^{-2}+2T/V)<7.451\cdot10^{-9}\).
* For the six-root polynomial on the basic norm count,
  a nonzero interfering repeated label has \(p^2\mid N\)
  and \(N/p^2\) represented. For \(Y<p\le2^{60}\)
  the quotients form an interval of at least
  \(V/p^2-1\) lifts at the original step. Its reduced
  class still splits at \(-8\). Apply the
  [one-form contour](prime_norm_window_wheel_concurrent.md)
  with \(X'=X/p^2\). Its relative interval length is
  the same up to one lift, and \(V/p^2-1\)
  exceeds \(2^{127}\sqrt{X'}\). The vertical and
  smoothing estimates still apply. The upper rate
  is below .000414 even with the logarithm reduced
  by \(120\log2\). Sum \(p^{-2}+1/V\) over this
  range and count all larger squares directly. The
  total debit is at most
  \[
    2^{23}\{.000414(Y^{-1}+2^{-160})+2^{-60}+2T/V\}
        <.000103501 .
  \]
* For the plain half-divisor version with six roots,
  even inputs still give even words individually.
  Outside the old false-mark charge, any interfering
  repeat must share its panel with a prime to cost
  a credited success. The flag for a squared prime
  in \((Y,2^{60}]\) has upper rate
  \[
        b=\frac{48}{210(Y-210)}+2^{-66}
  \]
  on every required lift interval. Integrate \(t^{-2}\)
  over the preceding 210 integers for each of the 48
  unit classes, and allow one rounding loss per prime.
  Every slope comparison step has its prime factors
  in the wheel. By the same mixed-flag inequality,
  using both orientations and \(l=2^{19}\), subtract
  \[
   11l(l-1)(1+2^{-91})
       (p_+ b+\delta_1\sqrt{p_+ b})
        +2^{23}(2^{-60}+2T/V)<.002764054 .
  \]
  The floor is still .50671265. This argument uses
  a pair charge without independence of positions.

### Price and the limit of combining counts first

Use the [scalar continuation bound](prime_norm_window_wheel_concurrent.md)
with the prime flag on both sides, so
\(h=l(l-1)e_{pp}<.004940004\). A prime alone in
the first prime-bearing panel suffices off the charged
events. The backward geometric sum agrees with the
closed formula within \(10^{-48}\). At eleven panels
the baseline net is .50947670585 and at ten .47811075637.
The six-root signed version gives .50937320 after
its loss. The eight-root version gives .50947669839.

For \(j\) roots \(2,4,\ldots,2j\), the universal precision
is \(b=j+\nu_2(j!)\) bits, exact at zero. A panel can
return just the low \(b\) bits of the weighted sum.
On the first odd reply, ask on that same panel for
each higher chunk, replacing \(2i+1\) by the corresponding
chunk of that coefficient. Assemble the unique prime
address on a credited panel. All other panels need
only the first answer. At \(j=1,2,4,6,8,12\) this uses
at most 30, 17, 13, 12, 12, 11 scalar operations,
respectively, each requiring aggregation over an entire
panel. All these count attempts on the same fixed law.

For a universal alternative, can one first take a few
linear measurements of the **raw** counts and apply an
arbitrary decoder to get the weighted nonlinear sum?
Consider the stronger opaque input domain with each
coordinate either one or any even residue modulo
\(2^{20}\). Write \(n\) for the number of coordinates.
For fewer than \(n\) fixed linear measurements the
matrix has a kernel element \(v\) with an odd coordinate,
by Smith form over the residue ring. At even coordinates
realize a difference \(v_i\) by two even inputs.
At each odd coordinate use either \(1\) versus \(1-v_i\)
or \(1+v_i\) versus \(1\). The difference in desired
sums can change by twice an odd address weight when
switching one choice. Hence at least one pair with
identical measurements has different desired answers.
Exact sum recovery on this domain requires \(n\)
measurements, achievable by taking each raw input.

For only zero or one active position let \(H\) be
the group generated by the measurement columns.
The columns and zero must represent distinct cosets
in \(H/2H\). If two coincide there, their difference
is a linear combination of columns with even coefficients.
Realize these corrections by even noise at all other
sites and on the inactive side of either proposed site.
This gives indistinguishable inputs, including the
comparison to no active position. With \(s\) rows,
Smith form gives \(|H/2H|\le 2^s\), so \(s\ge20\)
for the full panel. The 20 binary digits of the
one-based rank, each measured modulo two, suffice.
These limits allow nonlinear decoding but require
fixed linear measurements and the larger opaque domain.
They leave open an algorithm exploiting actual
arithmetic relations or performing the nonlinearity
inside an aggregate.

### Replay and resources

The [replay](prime_norm_window_wheel_annihilator.py)
verified all 524,288 even residues for the degree-twelve
circuit, the other root sets and denominator orders,
1,390 primitive-count checks and 4,432 measurement
matrices. Among those matrices 708 recovered singleton
locations and 174 also recovered the whole sum.
The independent prime-researcher verified the three
polynomial constructions, 2,793 small normalized counts
and repeated-prime examples. Three local parent runs
used .95 M4 CPU and 1.02 total wall seconds, peak
23,314,432 bytes. Two independent checks cost .12 CPU
and .16 wall seconds, peak 18,841,600 bytes.

~~~sh
nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B prime_norm_window_wheel_annihilator.py
~~~

Use the same 5,767,168 slots, 20,794,572 seed bytes,
zero prior strikes beyond the wheel, over \(2^{166096620}\)
prime lifts per slot under GRH, and all original execution,
guard, false-mark, sampler and proof-digit charges. The
same 75 reserve days, 9,400 setup seconds, .0010003
seconds per original slot, one CPU second and 4,981,829.14
projected T4 seconds for proof and separate verification
leave 20,077,978.73 seconds for all input, acquisition,
misses, arithmetic, output and records. At eleven words
this is 1,825,270 seconds per panel, or about 3.48
seconds per rank for a literal pointwise method.
The direct norm list still has over \(2^{166096400}\)
potential coordinates. Compared with six nonscalar
products of seven already supplied counts, the restricted
and universal circuits use 50% and 33.33% fewer such
products. This prices just that operation. The
[direct projection](prime_norm_window_reciprocal.md)
remains about 138,222 years at .50.
