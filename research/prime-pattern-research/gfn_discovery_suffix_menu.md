# Polynomial zero checks throughout the plain suffix

## Protocol before pricing the two axes · December 21, 2026

The [corrected triples](gfn_discovery_triple_exit.md)
need an extra factor of the witness on an all-zero pair.
Can omitting it admit enough additional roots to make a
useful early exit? Include every sign and every pair of
later positions through a maximum gap g at each start.
Also test any fixed menu of the same total polynomial
degree in the suffix states. Require at least one unit
coefficient per polynomial and charge a zero Jacobi symbol
only when the residue is nonzero. Keep one uniform unit
of Jacobi −1 for the whole chain. Literal three and a
menu fitted to the sampled witness require separate tests.

For each prime \(q=1+2^{24}k\) remaining after the
screen, split k into a part supported on primes of the
base and a coprime part n. Predict at most degree divided
by n for each observation. Apply the same extra marginal
strike cap as in the [earlier suffix study](gfn_suffix_units.md#counting-the-possible-orders-of-the-literal-three).
Simple fractional moments for degree 12 per position
already suggest below 1% of the primary cost even at
worst odd support. A reviewer obtained a hit bound of
.000117 for this case with a coprimality improvement.
Use a fixed wheel on the first 12 primes, removing one
residue per prime, regardless of row. Compare the
unrestricted count and the wheel at the wider cut and
at \(K=2^{55}\).

* Use gaps 2, 4, 8, 12, 16 and 20. Give the entire
  \(10\cdot2^{23}\) positions at every row for free.
  For each level minimize proved bounds over
  \(\alpha=.55,.56,\ldots,.90\) with the same exact
  upper sum over all 2,400 by 2,400 axis positions
  as the previous study. Include every duplicate in
  that upper sum. Use 60,000 seconds overhead plus
  all s blocks of \(2^{23}\) plain steps at the slow
  tariff as recoverable work. Report the largest tested
  gap at which both modeled savings ceilings are below
  .01% of the full wider budgets. Use no such ceiling
  to lower the actual booked charge.
* Check each progression prime through 401 for
  \(A=4,8,16\), odd d in 1, 5, 7, 35 and 55, and
  \(H=d^{A/2}/\operatorname{rad}(d)\). Use all
  nonsquares and all units separately. Compare actual
  projected image counts to n at indices 0, 1, 3, 7,
  13. Exhaust all signed triples through gap four by
  literal powers on the image, and check the union
  bound. Include a case where the coprime part n is
  necessary. Check wheel restrictions against direct
  enumeration on shortened intervals and require an
  independent check of the degree and price bounds.
  No candidate labels, training, new physical tests or
  cloud jobs. Use one low-priority offline thread.

### Refinement after the first pricing pass

The wheel calculation put gaps two and four below .01%
on the wider cut. At eight it gave .03099837% nominal.
Use two extra restrictions specific to the signed triples.
Their roots come in pairs under negation. An odd image
admits at most one of each pair and an even image has
order at least \(2n\). Predict half the effective degree.
Keep charging hits even before the last required state is
available. Pay each remaining step using only the prefix
of potential hits up to that position, with the actual
suffix length \(sL\) in place of \(10L\). Test whether
gap eight is then below .01% on both budgets. Preserve
the unrestricted calculation for polynomials without
this symmetry.

Check every earlier image and every partial width from
two to four against the paired bound. Check the remaining
work sum by enumeration at all small positive lengths
through 64 and four overhead choices. Use the same grid
of exponents, wheel and cost assumptions and verify the
new separable axis bound for all 16 valuation pairs.

## Degree on a projected coset

Use the [same physical strip](gfn_shift_four.md#inventory-and-the-shared-calculation)
with \(B=16xy=2^sd,\ d\) odd, \(L=2^{23}\),
\(N=B^L+1,\ A=2L\). In the plain part of the power
write \(X_j=a^{H2^j}\), with H dividing \(d^L\).
Let S be the primes dividing B. For each prime divisor
\(q=1+Ak\), write \(k=rn\), putting every prime power
supported on S into r and the rest into n.

The [local witness calculation](gfn_discovery_triple_exit.md#counting-all-four-signs-together)
makes a uniform Jacobi −1 witness locally uniform on all
units or on a nonsquare coset. Its image after the power
is uniform on a coset of a group of order divisible by n.
Indeed n is odd and coprime to H and divides even
\((q-1)/2\). Thus a polynomial in \(X_j\) of degree b
with at least one unit coefficient has zero probability
at q at most \(b/n\). Laurent polynomials can first be
shifted by a monomial. This also allows coefficients
depending on B and on the chosen position. It requires a
fixed menu independent of a on the path with all misses.

At total degree C this gives probability at most
\(\min(1,C/n)\) by a union bound. Substituting k directly
can fail. At \(q=181,\ A=4,\ d=5,\ H=5,\ j=3\)
all units project to nine elements. One degree-15
polynomial has six roots there, giving \(6/9>15/45\).
An independent example at \(q=397,\ A=4,\ d=55,\ j=1\)
gives 264 hits among 396 units over the four signs with
middle and final gaps 2 and 4, exceeding \(60/99\).

For triples beginning at j with \(1\le i<h\le g\)
the test after removing the unit \(X_j\) is
\[
 1\pm X_j^{2^i-1}\pm X_j^{2^h-1}.
\]
Both exponents are odd. The union of the four root sets
is invariant under negation. An odd-order coset contains
at most one from each pair, while an even-order image
has size at least \(2n\). The degree charge at each
start can therefore be halved to \(D_g/2\), where
\[
 D_g=4\sum_{h=2}^g(h-1)(2^h-1)
 =4\left[2^{g+1}(g-2)+4-\frac{g(g-1)}2\right].
\]
This argument covers simultaneous testing of every
one of these triples and their four signs.

## Summing possible divisors

Use the [conditional strike hypothesis](gfn_suffix_units.md#counting-the-possible-orders-of-the-literal-three)
of at most \(1/k\) for each prime given the screen,
selection and the public choices of menu and base support.
This is an extra assumption on the ensemble of screened
rows. The support and root bounds above are deterministic.
Use \(K=13\cdot2^{56}-70383\) for the wider campaign,
or \(K=2^{55}\) in the sensitivity calculation. Drop
all correlations between positions from the calculation
by charging their union bound for each possible q.

For \(0<\alpha<1\) put
\[
 F_\alpha(B)=\prod_{p\mid B}(1-p^{\alpha-1})^{-1}.
\]
The unrestricted estimate follows from
\(\min(1,C/n)\le(C/n)^\alpha\). Summing
\(n^{-1-\alpha}\) over \(n\ge K/r\) costs at most
\((1+1/\alpha)(r/K)^\alpha\) by the first term and
integral bound. Sum over r with weight \(1/r\), giving
\((1+1/\alpha)(C/K)^\alpha F_\alpha(B)\).

For the stronger estimate let W be the product of the
first 12 primes, \(\delta=\varphi(W)/W,\ E=2^{12}\).
For a fixed r forbid one residue for each \(p\mid W\).
If \(p\in S\), n must avoid zero. Otherwise \(Ar\) is
invertible and n must avoid \(-1/(Ar)\), since q is
prime larger than p. By inclusion-exclusion and CRT
any interval of length u contains at most \(\delta u+E\)
permitted integers. Each of the E terms has count error
at most one.

Set \(y=\max(1,K/r)\). Integrate the interval bound over
the superlevel sets of the decreasing weight
\(w(t)=\min(1,C/t)/t\) on \(t\ge y\). This bounds the
weighted sum by
\[
 \delta f(C/y)+E/y,\qquad
 f(x)=\begin{cases}x&x\le1,\\1+\log x&x>1.\end{cases}
\]
Indeed \(f(C/y)\) is the integral of w and \(w(y)\le1/y\).
Maximizing \(f(x)/x^\alpha\) gives
\(c_\alpha=e^{\alpha-1}/\alpha\).
Use \(1/y\le(r/K)^\alpha\) and sum over r as before.
The cumulative hit probability is bounded by
\[
       \frac{F_\alpha(B)}{K^\alpha}
       \left(\delta c_\alpha C^\alpha+E\right).       \tag{1}
\]
The same a can be used in all observations. Independence
between q or between rows is unnecessary for this sum.

## Pricing remaining work

Let \(m=sL,\ t=.00651993273160819188\) seconds,
\(o=60000\) seconds. Charge every potential saving on
[the slower initial tariff](gfn_discovery_stop.md#primary-and-retry-prices-on-stopped-paths).
The first comparison uses \(C=10LD_g\), credits
\(o+tm\) on any hit and allows any prescribed polynomial
menu of that degree. Keep screening, transfers outside
the primary, retry provisioning, incident costs, proof,
independent replay and audit fully charged.

For the signed triples let \(\tau\) be the first
triggering start, or infinity on a miss. Even if the
last input to the comparison is available only later,
the saving is at most
\[
 o\,P(\tau<m)+t\sum_{i=1}^{m}P(\tau<i)
\]
in expectation. Substitute (1) with \(C=iD_g/2\)
and use \(\sum_{i=1}^m i^\alpha\le
m^\alpha(1+m/(1+\alpha))\). The resulting upper
price per row in seconds is
\[
 \frac{F_\alpha(B)}{K^\alpha}
 \left[\delta c_\alpha\left(\frac{mD_g}2\right)^\alpha
 \left(o+t+\frac{tm}{1+\alpha}\right)+E(o+tm)\right].
 \tag{2}
\]
The provisional comparison permits every job to reach
the suffix, with preparation and computing the additional
checks free. This overstates recoverable primary work.

Write \(v=v_2(x), w=v_2(y), s=4+v+w\).
Evaluate (2) first at s = 4. Charge one dyadic Euler
factor overall and the distinct odd factors on each
axis, counting any shared factor twice. To bound the
increase with s use the product of the two axis factors
\[
 V(v)=(1+v/4)^\alpha(1+\beta v),\qquad
 \beta=\frac{tL}{(1+\alpha)(o+t)+4tL}.
\]
This dominates the first term by expanding each product
of affine factors. The second needs only
\(1+tL(v+w)/(o+4tL)\), dominated by \(V(v)V(w)\)
as checked on all 16 pairs at each tested exponent.
The first, unrestricted comparison needs just
\(1+tL v/(o+4tL)\) on each axis.

Round the axis weights upward at \(10^{-9}\) and apply
the [sum of positive parts](gfn_suffix_units.md#summing-the-envelope)
over the complete two lists. Any subset of the quota
has weight at most the quota times a threshold plus
all positive excesses over the threshold. This counts
duplicates and failed rows in the excesses. It bounds
every actual retained subset, including one selected
using the entire sieve history. Only the choice of
threshold uses a subsample. Each tested exponent yields
a proved upper bound, so taking the minimum is valid.

## Results and controls

Numbers below round up to micro T4-years. The first
column of estimates uses no wheel and the second uses
(1), both for general prescribed polynomials. The paired
columns use (2). Each pair is nominal / .99 density.
The 79-bit comparison uses the same quotas for
sensitivity only.

| Gap | \(D_g\) | General, wider, nominal | Wheel, wider, nominal | Signed, wider | Signed, 79 bits |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 12 | 3.715102 | .247039 | .065868 / .066115 | .766051 / .769189 |
| 4 | 248 | 34.931909 | 2.286725 | .630403 / .632984 | 6.665732 / 6.696043 |
| 8 | 12192 | 542.568170 | 34.880812 | 10.362988 / 10.410391 | 93.884608 / 94.362372 |
| 12 | 327432 | 4685.216332 | 294.469945 | 95.744953 / 96.232184 | 724.651903 / 728.725670 |
| 16 | 7339568 | 29607.966400 | 1811.725706 | 663.339286 / 667.068372 | 4112.665262 / 4136.863119 |
| 20 | 150994200 | 156213.279895 | 9557.414616 | 3614.025773 / 3635.289764 | 21688.353674 / 21815.962327 |

Loose analytic entries can always be capped by the price
of the entire suffix. The wider signed exponents were
.77, .74, .70, .65, .59 and .55. **Gap eight** is the
largest tested gap below .01% in both wider schedules.
The expected ceiling is .00920953% / .00916069% of
the funded prices, or under 1.000092105× / 1.000091616×.
It leaves at most 209.34 / 208.19 T4 seconds per job for
every extra operation. Consecutive triples alone leave
1.34 / 1.33 seconds. At 79 bits gap four passes the
.01% gate. For general polynomial menus only gaps four
and two respectively are certified through those cuts.

The [driver](gfn_discovery_suffix_menu.py) checked 3,150
projected images, 75,600 individual polynomial counts
and 9,450 signed unions. 1,822 images had hits. It also
checked 720 wheel intervals and 1,024 stopped-work sums.
Independent literal powers covered 467,100 witnesses,
including 37,380 hits through gap four. All 1,790 odd
images missed their negatives and all remaining images
had at least \(2n\) elements. A separate divisor sieve,
decimal implementation and integer threshold sum matched
the two axis digests and both price tables. At gap eight
the wider weighted integer sums at .70 were
95018231511972851782593987 and 95452863690295231678013586.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_discovery_suffix_menu.py
~~~

Two low-priority M4 runs used 2.47 CPU / 2.61 summed
elapsed seconds, peak RSS 73,957,376 bytes. Independent
panel and axis checks used 1.35 CPU / 1.41 elapsed,
peak 45,170,688 bytes. No GPU, cloud, training, labels
or target-size powers. No physical saving was measured.
The [conditional schedules](gfn_discovery_survival.md#joint-support-and-revised-50-price)
retain their 112,524.691365 / 113,642.000729 T4-years
at 50% funded odds. Credit 0%, 1×. A test at fixed three
must address the actual order of three or supply a
verified arithmetic relation between base and witnesses.
