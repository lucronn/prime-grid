# Short-period strikes on an actual eight-exponent window

## Fixed test · December 21, 2026

Use the [finite target panel](gfn_discovery_finite.md#what-short-orders-can-remove-at-target-size)
with \(n_j=332192808+12j,\ 0\le j<8\),
\(t=6(2^{27}+i)+1,\ 0\le i<2^{27}\), and
\(N=2^{n_j}t^d+1\), separately for \(d=1,4\).
Let \(T=6(2^{28}-1)+1\), \(B=2^{79}\). Bound the
number of cells exposed to at least one prime \(q>B\)
of period \(e=\operatorname{ord}_q(4096)\le H\).
Use only exponent positions and the interval. The old
bound is 11,876 per position at \(H=512\).

Before the target counts, require fewer than 11,000
per exponent, less than .08% possible relative improvement
in survival on a balanced pool of eight times 3.6 million
positions at 512, and a first pooled threshold allowing
.5% above 1,250. Check the size formula by exact
multiplication or division. On two miniature panels
check every hit against direct positive powers, both
families, all order classes at two and a double hit
requiring opposite quartic orientations. Pilots for
these controls used tiny odd multipliers only. No
primality ranking or new labels. The original unused
confirmation panel stays reserved.

After the first computation, add joint tests on the
product and ratio for positions surviving the individual
checks. Retain both results and replay every prefix
of length two through eight in the small controls.

## Exact order capacity

Write \(r=\operatorname{ord}_q(2)\). Then
\(r=se,\ s\mid12,\ \gcd(se,12)=s\). Conversely these
are all possible r for each e. A prime of order r
divides \(\Phi_r(2)\) since it cannot divide any
\(2^a-1\) for a proper divisor a of r. Thus its class
has capacity
\[
 \left\lfloor\frac{\lfloor\log_2\Phi_r(2)\rfloor}{79}\right\rfloor.
\]
The exact inner integer is
\[
 \varphi(r)-{\bf1}_{\omega(r)\ {\rm even}},
\]
where \(\omega\) counts distinct prime divisors.

Indeed, the correction to \(2^{\varphi(r)}\) in the
cyclotomic product is
\(\prod_{a\mid r}(1-2^{-a})^{\mu(r/a)}\).
The first contributing a equals \(r/\operatorname{rad}(r)\).
Its sign in the product is positive for even \(\omega(r)\),
giving a correction below one, and negative for odd,
giving a correction above one. To see dominance, the
product of all factors with larger indices exceeds
\(1-\sum_{b>a}2^{-b}=1-2^{-a}\). Removing factors
or inverting selected ones preserves the corresponding
two-sided comparison. If the first index exceeds one,
the correction lies strictly between one half and two.
If it equals one and \(r>1\), the next index is the
smallest prime divisor and its sign reverses the first.
The same dominance for the tail again puts the total
strictly between one half and two. At r=1 the correction
is exactly one half.

## Removing impossible phases

Let \(R=r/\gcd(r,2)\), so \(2^R=\pm1\bmod q\).
If an integer \(1<y\le Y\) is odd and
\(y=\pm 2^a\bmod q\), reduce a into \([0,R)\).
Both \(Y+2^a\) and \(2^{R-a}Y+1\) must exceed B.
They bound nonzero multiples of q. For linear t
apply this test to t and its square with exponents
\(-n_j,-2n_j\).

For a fourth-power strike write \(k=n_j/4\) and
\(x=2^k t\bmod q\). Then \(x^4=-1\). There are two
pairs of opposite eighth roots, distinguished by
their squares.

* When \(4\mid r\), necessarily
  \(x^2=\pm2^{r/4}\). Test \(t^2\) at \(r/4-2k\).
  When \(8\mid r\) the two possible pairs of x are
  \(\pm2^{r/8}\) and \(\pm2^{3r/8}\).
  Test t in each pair separately after subtracting k.
* Otherwise R is odd. Put \(\epsilon=2^R\bmod q\in\{1,-1\}\)
  and \(c=2^{(R+1)/2}\). Since \(c^2=2\epsilon\bmod q\),
  \(x^4+1=(x^2+\epsilon)^2-c^2x^2\bmod q\).
  Thus \(2^{2k}t^2\pm2^{k+(R+1)/2}t+\epsilon=0\bmod q\).
  Subtract each of the three exponents in turn from all
  three and reduce modulo R, allowing arbitrary signs.
  For each rotation bound the sum of the absolute
  terms using T. The actual signed integer cannot vanish,
  since modulo t its constant term is a signed power of
  two. A bound at most B excludes this phase.

No branch requires knowing q. At a given position a
single q strikes at most one t, since \(2T^2<B\)
rules out both \(t^2-u^2=0\bmod q\) and
\(t^2+u^2=0\bmod q\) on distinct positive columns.

## Counting two hits together

For two linear hits at distance h one has
\(t_i=2^{12h}t_j\bmod q\). The signed difference
is nonzero by oddness and has absolute value below B
for \(1\le h\le4\). At most two phases can be hit
among eight. In one quartic pair the analogous relation
is \(t_i=\pm 2^{3h}t_j\bmod q\). Even h=7 is too
small. Within different pairs the squares are opposite,
forcing \(q\mid t_i^2+2^{6h}t_j^2\), impossible for
\(h\le2\). Thus again at most two phases can be hit.
Count one when only one phase remains possible or when
the permitted pairs cannot meet the required spacing.
The [checker](gfn_discovery_finite_phase.py) uses earliest
available positions for the separation bound, optimal
by replacing each choice with the earliest feasible one.

For the refinement put \(k_i=n_i/d\). In the linear
case both \(2^{k_i}t_i\) equal −1 modulo q. In the
quartic case hits in different pairs have product
\(\pm1\), since their squares are opposite primitive
fourth roots. In both cases the odd product \(t_i t_j\)
therefore passes the signed power test with
\(Y=T^2,\ a=-k_i-k_j\). The ratio \(t_j/t_i\)
is a signed power with exponent \(k_i-k_j\) in
the linear case. For quartics with \(4\mid r\) add
\(r/4\), accounting for the square root of −1.
If the least absolute residue m of this exponent
modulo R is nonzero, \(T(2^{|m|}+1)>B\) is necessary,
again by oddness. For m=0 allow equality of the two
columns. Charge a second hit only if some pair
passes all these tests.

## Results and cost

At \(H=512\) the exact size budget is **11,339**
primes. The two fixed-exponent rows in order of j are

| Degree | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 9014 | 9229 | 9182 | 9373 | 9381 | 9546 | 9508 | 9435 |
| 4 | 10592 | 10544 | 10467 | 10464 | 10472 | 10491 | 10407 | 10425 |

For P supplied positions and C possible removals, the
survival multiplier versus uniform choice is at most
\(P/(P-C)\). The first H allowing .5% in this bound
has \(201C\ge P\). The eight-phase rows assume
3.6 million already screened positions per phase.

| Degree | Scope | Cap at 512 | First H allowing .5% | Relative gain ceiling |
| ---: | --- | ---: | ---: | ---: |
| 1 | Worst single phase | 9546 | 679 | .265872% |
| 4 | Worst single phase | 10592 | 657 | .295091% |
| 1 | All eight, spacing | 19622 | 1297 | .068179% |
| 4 | All eight, spacing | 20970 | 1281 | .072866% |
| 1 | All eight, joint | **19253** | **1302** | **.066896%** |
| 4 | All eight, joint | **20419** | **1287** | **.070950%** |

All fixed gates passed. The limits concern only
avoiding this band of known-form divisibility events.
They allow arbitrary dependence among cells. At each
exponent the raw supply is \(2^{27}\). Survival to
79 bits and the common conditional prime probability
remain unverified for this panel.

For the [same optimistic price and uniform residual
hazard](gfn_discovery_finite.md#what-short-orders-can-remove-at-target-size)
the original projected 50% work is 1,636,466 trials plus
one replay, 111,628.34 T4-years. Even granting the joint
ceilings in full gives 1,635,372 / 1,635,306 independent
trials and 111,553.71 / 111,549.21 T4-years. This
sensitivity gives free setup, screening, ranking, failures,
storage, retries and audit. The [full campaign](gfn_skip_weave.md#campaign-sensitivity)
retains all charges including proof and verification,
112,524.879600 / 113,642.206628 T4-years. No actual
savings, 0% credit and 1×. A predictor would need to
reach much longer periods cheaply or find information
about prime yield after matched screening.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B gfn_discovery_finite_phase.py
~~~

Integer division of \(2^r-1\) by all earlier cyclotomic
values at proper divisors agreed on all 6,144 sizes.
A separate calculation enumerating r directly, translating
each term and enumerating unordered phase pairs reproduced
the order budget, all 16 individual caps and both joint
totals at 512. It used the same mathematical criteria.

Direct controls took odd t from 3 through T, every prime
between \(2^b\) and Q and all eight exponents. The tuples
\((b,T,n_0,\text{step},Q)\) were (7,7,4,4,4096) and
(11,31,260,12,32768). The two prime counts were 533
and 3,203. They gave 10 and 42 linear strikes, 13 and
34 quartic strikes. Every bound held on all prefixes
of lengths two through eight. Strikes covered all four
values of \(\gcd(r,8)\) for each d. At \(q=137\),
\(t_0=5,t_4=3\), the two scaled values 10 and 96
have opposite squares. Merging the two orientations
would incorrectly rule out the pair.

Final replay used .28 CPU and .30 wall seconds on a
single priority-19 Apple M4 thread. Including the control
pilots, first two runs and separate recount, total
1.68 CPU / 1.80 wall, peak 22,872,064 bytes. No target
primality tests, training, GPU or cloud work.
