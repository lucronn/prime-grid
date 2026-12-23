# Short cycles in the quartic sieve

## Protocol · December 20, 2026

The [fixed-coset argument](prime_norm_window_wheel_quarticorbit.md)
leaves the true, unbounded orbit index open. Test
whether its shortest periods can change the local
survival model or materially reduce sieve work.
Use the same 41 multipliers, 82 parity rows and
wheel through 19. Keep the discovery schedule fixed.

* For each reachable root, find a short relation
  between the root and \(-2\). Prove a bound on the
  sum of the logarithms of the primes counted with
  root multiplicity. Derive a convergent second-moment
  bound without an index truncation, and check what
  remains uncontrolled in the first moment. Use the
  agent's fixed-gap resultant to test the scope of
  any dependence conclusion.
* Exhaust trial primes 5 through 257 by direct
  orbit enumeration. Compare signed relations,
  integer multiplication determinants and a
  separate characteristic-polynomial recurrence.
  Include repeated roots, multiple roots assigned
  to one relation, and a control dropping negative
  exponents. Require exact agreement of the valid
  tests. Check simultaneous hits for shifts 0
  through 4 on the same band.
* For every order through 2,048 and every multiplier,
  compare the norm of the root-power difference
  with the cyclotomic value at \(-2\). Charge any
  unresolved common divisor above 311,743 in full
  when bounding the contribution through TF56.
  Include a separate audit above \(2^{56}\).
  Bound the error in replacing the high-order
  local product by the exponential of its first
  moment. A useful physical bound should resolve
  the .01 scale in absolute survival fraction.
* Give the short-cycle optimization free recognition.
  Bound saved phase work on the actual 20 releases
  and compare with the 19.07 microsecond per-square
  calendar margin. Do not extrapolate a bound on
  reachable primes to all scanned primes. No
  ranking, new prime labels or target powers.
  Target four M4 CPU seconds for the replay on one
  low-priority thread. No GPU or cloud.

### Refinement after a loose bound

There were 245 common divisors above 311,743 and
none exceeding \(2^{56}\). Charging them all at the
unconditional worst wheel weight passed the .01 test
in only 61 of 82 rows, with a vacuous bound at
\(v=-31,d=25\). Strip previously sieved primes
from those 245 values by checking the necessary
congruence \(p=1\bmod d\). If every remaining
nonunit is prime, enumerate the exact short-cycle
rates twice, by wheel histograms and by full phases.
Report any unresolved cofactors. Compare keeping
all short factors exact with linearizing every term.
This is a post-hoc tightening on the same cases.

## Result

Only 22 primes above 311,743 have both a reachable
root for these 41 quartics and an order of \(-2\)
at most 2,048. The largest is 13,350,053. This
finite calculation and a uniform large-order bound
control the error in linearizing the local product.
The possible time saving from reusing short cycles
is tiny even if recognition costs nothing.

### Count every incidence, including at bad primes

Let \(d=\operatorname{ord}_p(-2)\),
\(R_{p,v}\) count the distinct roots of \(f_v\)
in \(\langle-2\rangle\), and \(\alpha\) be one
complex root. Use the [quartic field result](prime_norm_window_wheel_quarticprice.md).
The monic irreducible nonreciprocal quartic has
constant term one, so \(\alpha\) is a unit and
cannot be a root of unity. Fix a reachable root
\(y=(-2)^a\bmod p\). For \(t=\lfloor\sqrt d\rfloor\),
arrange \(0,a,\ldots,ta\bmod d\) around the circle.
A gap, possibly zero, is at most \(\lfloor d/(t+1)\rfloor
\le t\). Taking the index difference with positive
sign gives \(1\le j\le t,\ |u|\le t,\ ja=u\bmod d\).
Thus \(y\) kills the polynomial
\[
 F_{j,u}(Y)=(-2)^{\max(-u,0)}Y^j-(-2)^{\max(u,0)}.
\]
Its multiplication determinant \(N_{j,u}\) in
\(\mathbb Z[Y]/(f_v)\) is nonzero. An equality
\(\alpha^j=(-2)^u\) would first force \(u=0\)
by field norms, then make \(\alpha\) torsion.

Assign each distinct accessible root to one such
witness. If \(r\) roots at the same prime choose
the same witness, their evaluation functionals
are independent by Vandermonde and annihilate its
multiplication matrix modulo \(p\). Smith normal
form gives \(p^r\mid N_{j,u}\), including primes
where the quartic has repeated roots or its power
basis has nontrivial index. This avoids assuming
that a residue root lifts to the maximal order.

By Jensen's formula and the quadratic mean on
the unit circle, \(M(f_v)\le\sqrt{v^2+3}<64\)
for the Mahler measure. Multiplying the triangle
bound over the four conjugates gives
\(\log_2|N_{j,u}|\le4+6j+4|u|\). Consequently
\(\log_2p\le4+10\lfloor\sqrt d\rfloor\). Summing
over the rectangle \(1\le j\le T,\ |u|\le T\),
with \(T=\lfloor\sqrt D\rfloor\), gives
\[
 \sum_{p:\,d\le D}R_{p,v}\log_2 p
 \le S_T=T(10T^2+21T+7).
\]
In particular the count with \(p>X\) costs
\(O(D^{3/2}/\log X)\) incidences per quartic.
The proof and bound use only reachable roots.

### The untruncated second moment

For a nonempty wheel set \(C\bmod W\), put
\(c=W/|C|\). The exact single-prime fraction on
that wheel is at most \(cR_{p,v}/d\), by discarding
the wheel condition from the numerator. The
prime-researcher agent proposed charging each
incidence to the smallest box containing its
assigned witness. A witness on shell \(t\)
requires \(d\ge t^2\). Using \(R^2\le4R\),
\(S_t-S_{t-1}=30t^2+12t-4\) and integral tails,
for \(D\ge1\) we obtain
\[
 \sum_{p>X,\,d>D}q_p^2
 \le\frac{4c^2}{\log_2 X}
 \left(\frac{S_T}{D^2}+\frac{30}{T}+\frac6{T^2}\right).
\]
For large \(X\), take \(D=((\log_2X-4)/10)^2\).
Every reachable incidence at \(p>X\) then has
\(d>D\). This proves \(O_C(1/\log^2 X)\) for
the whole tail with the genuine changing index.
In particular the higher-order remainder in the
log product converges absolutely after any initial
zero survival factors are removed. At \(X=2^{56}\)
and \(D=2048\) the bound is still \(.06408c^2\),
too large for the required row precision.

For distinct labels at exponents \(a,a+h\) with
\(h\ge0\), a joint hit forces \(p\) to divide
\(\operatorname{Res}(f_v(Y),f_w((-2)^hY))\).
This is nonzero by the different root norms for
\(h>0\), and by irreducibility for \(h=0,\ v\ne w\).
Its absolute base-two log is bounded above by
\(16h+4\log_2 66+4\log_2M(f_v)<16h+49\) using
the coefficient sum of \(f_w\). On a common
fixed wheel the joint fraction is bounded by
either marginal and thus is \(O_C(1/\log^2 X)\)
for \(p>X\). Counting eligible primes by the
resultant and applying Cauchy to the marginals
gives the agent's uniform estimate
\[
 \sum_{p>X}|q_{12,p}-q_{1,p}q_{2,p}|
 \ll_C \frac1{\log^2 X}+\frac{h+1}{\log^3 X}.
\]
This tends to zero even for \(h=o(\log^3 X)\).
It describes two offsets under the same random
phase for each prime. It supplies neither a law
across primes nor independence of primality.

### Exact finite support and product error

For \(p>d\), divisibility by \(\Phi_d(-2)\)
is equivalent to exact order \(d\). At this order
the \(d\)-th roots of unity in the residue field
are exactly \(\langle-2\rangle\). A common root
exists precisely when \(p\) also divides
\(\operatorname{Norm}(\alpha^d-1)\). The
[replay](prime_norm_window_wheel_quarticshort.py)
uses a divisor recursion for the cyclotomic values
and three power sums for the norm. The identity
is \(2-A_d-B_d+P_d\) where \(A,B,P\) sum powers
of roots, inverse roots and pair products. The
six pair products have characteristic polynomial
\[
 Z^6-vZ^5-Z^4+(2v-1)Z^3-Z^2-vZ+1
\]
by elementary symmetric expansion. Separate
four-by-four determinants check 37 orders per
multiplier, including the largest.

Among 83,968 order and multiplier pairs, 245
common divisors exceeded 311,743 after stripping
primes dividing the order. Every remaining prime
factor is one modulo \(d\). Dividing out the
already screened possibilities leaves only 23
pairs with a larger prime, all certified by FLINT.
The initial apparent \(d=25\) exception disappears.
The first true one has \(d=556,\ v=-25,\ p=1408349\).
The prime 337,219 occurs twice, with \(v=5,23\).
Of 46 parity cases 28 have positive exposure and
the largest is \(1/143\). Histogram and full-period
counts agreed. Over primes 5 through 257 the direct
orbit check covered 2,173 prime and multiplier
pairs, 1,294 reachable roots, 24 repeated-root
hits, one shared witness and 5,941 simultaneous
hits. Dropping negative \(u\) lost 483 witnesses
in the specified tight rectangles.

The wheel density cost \(c\) ranges from 2 to 24.
For any finite subset of primes above 311,743
every \(q_p\le a=96/2049\), by the exact small
orders and \(4c/d\) for the rest. Put
\(s=\sum q_p,\ \delta=a/(2(1-a))\).
The power series for the log gives
\[
 e^{-(1+\delta)s}\le\prod_p(1-q_p)\le e^{-s}.
\]
Maximizing the difference of the outer terms at
\(s=\log(1+\delta)/\delta\) bounds the absolute
error by **.008933** for every row, including
the whole band to TF56. The worst error from
linearizing the short orders alone was .00002440.
This addresses only the approximation inside
the local product. The first moment \(s\) and
the difference between that product and joint
survival on the actual strip remain open.

### Calendar ceiling

Now count **all** primes with short order. For
\(p>2^k,\ k\ge2\), the number of primes of order
\(d\) is bounded by \(d/k\). Their product divides
\(|(-2)^d-1|\), and for odd \(d\) we may first
remove the factor 3. Grant a free scan for every
prime up to \(2^k\) using \(\pi(2^k)\le2^{k-1}\).
For a release of length \(L\), the agent's
ceiling on avoided exponent positions is
\[
 L2^{k-1}+\frac1k\sum_{d<L}(L-d)d
 =L2^{k-1}+\frac{L(L^2-1)}{6k}.
\]
The actual even cycle can be longer. Minimize
the bound over integer \(k=2,\ldots,39\) separately
on the [20 releases](prime_norm_window_wheel_quarticfifo.md).
At .8 ns per phase the first release saves at
most 34.30 seconds and all releases together at
most 151,628 seconds, or 1.755 days. That is
at most .00000505% of modeled CPU time. Even
if all savings reached the calendar, the credit
would be below .000193 microseconds per primary
square against a 19.07 microsecond price margin.
Retire short-cycle reuse as a material accelerator.

The 2,351,260-slot projection remains .500008607
at 137,362 years with the prior prefix, square
price, carry, execution, full 102 replay and
75-day reserve assumptions. No new prime labels
or proof. Test larger conditioning wheels next.

### Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B -u prime_norm_window_wheel_quarticshort.py
~~~

Three runs including the loose bound and final
shell check used 3.24 M4 CPU and 3.33 wall seconds,
peak RSS 108,838,912 bytes. Streaming one multiplier
at a time brought the final peak to 51,560,448
bytes. No cloud, GPU or target-sized powers.
