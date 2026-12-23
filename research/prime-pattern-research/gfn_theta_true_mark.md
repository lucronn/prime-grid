# Incidences at the original mark and the actual square index

## Protocol before testing · December 21, 2026

At the [first odd boundary](gfn_theta_join.md#joining-at-one-prescribed-n-d-and-c)
take \(j\ge2\), \(A=2^{2j-2}\), \(Y=X/2^j\) even and
\(M=Y^2\). Use the original mark c = 1 at M, retaining
**all** signed k and positive odd x in
\(x^2+Ak^2+k=M\). The earlier [trace window](gfn_theta_power_sum.md#physical-scope-and-checks)
does not include this query. Try the symmetry exchanging
\(Y-x\) and \(Y+x\), both odd. Check a deterministic obstruction
to individual terms and a simultaneous bound on their support
as X varies at fixed dyadic valuation.

* Write \(m=|k|,\ \epsilon=\operatorname{sgn} k,\ P=Am+\epsilon\).
  Predict a bijection with positive odd pairs
  \(d<e,\ de=mP,\ d+e=2Y\). At \(a=\nu_2(Y)\), check
  \(d^2+mP\equiv 2^{a+1}\bmod 2^{a+2}\). For the same
  \(a,j,k,\gcd(d,m)\) predict the residual divisors of P
  belong to one class up to sign modulo \(2^{a+1}\).
  Check the full incidence set at \(j=2,\ldots,7\), all
  even \(2\le Y\le1024\), by direct signed k, independent
  products of divisor lists and the original positive
  odd-square convolution. Require a wrong parity omitting
  either sign, and retain genuine cancellations if any.
* Writing \(m=l v,\ d=l u,\ e=v w,\ uw=P\), for
  \(2j-2\ge a+1,\ a\ne2j-3,\ X<2^H\), predict both
  \(2^{a}<2^{H-3j+4}u^3\) and the analogous bound on w.
  Check the signed congruences on every eligible hit with
  H the actual bit length of X. Require a counterexample to
  the split claim with the valuation exception omitted at
  least for a unit factor. Independently construct that
  exceptional family at \(j=2,\ldots,14\), odd l through 31.
* For the support bound, represent each divisor by its
  prime-power exponents with logarithmic weights. Bound
  the total distance within a fixed signed residue class
  using threshold cuts of exponents. Check each pairwise
  lower bound and the total upper bound by integer products
  on all actual groups and on four highly composite odd
  controls, using \(a=1,\ldots,8\) and width windows of
  1, 2, 4, 8, 16 and 32 bits. Require a group of at least
  thirteen somewhere and a counterexample to dropping the
  residue restriction. Check the odd restricted divisor sum
  for powers of two through \(2^{12}\).
* For physical \(H=166596420,\ h=100663296\) bound the
  number of X of valuation h below \(2^H\) with a point
  in **any** bin from \(J_0\) through 55,532,139 for
  \(h/2\le J_0\le55532139\). Require an upper bound below
  \(2^{27}2^{H+1-2J_0}\), and in the bins starting at
  54,000,000 require both residual divisors above
  \(2^{14000000}\). Compare to the count of dyadic-shift
  centers in an entire band and separately to the actual
  screened shift-48 family. Reject any extrapolation to
  physical labels unless it covers that sparse support.
  This experiment uses no fitted predictor or new target
  labels. Limit local runs to small integer checks.

### Central gap extension before the second replay

The split and support checks passed. The exact identity
\(d^2+k=2Yd-Ak^2\) predicts a forbidden interval around
zero for all signed k and a larger interval for \(k=-q^2\).
Use \(L=\lfloor\log_2 X\rfloor,\ \delta=3j-2-L\),
\(r=2j-2,\ t=\min(a,r-1)\) whenever \(a\ne r-1\).
Predict \(\nu_2(d^2+k)=t+1\). For \(t\ge2\), exclude
\[
 m\le 2^b,\quad b=\min(t-2,\lfloor(t-2\delta)/4\rfloor)
\]
and in the negative square case
\[
 m\le 2^c,\quad c=\min(2t-4,\lfloor(t-1-\delta)/2\rfloor).
\]
Check the earlier census plus j from 8 through 10. Also
check \(X=(2^sD)^{2^n}\) with n = 1, 2, s from 1 through 5
and positive odd D through 15. Use every \(2\le j<\nu_2(X)\)
with \(\lfloor Y/2^{j-1}\rfloor\le4096\), scanning all odd k
in the exact real range. Require both signs on the full
panel and a positive term on the power panel, recording the
scope of any empty controls. Check the nonnegative b and c
thresholds on the constructed exceptions and count failures
after adding two bits to the tested bounds. For the actual
high bins require at least 11,032,783 bits and 22,315,572
bits respectively at every j in the specified high interval.

## Which terms survive at the actual index

Write \(h=\nu_2(X),\ a=h-j>0,\ r=2j-2\). The
[exact contraction](gfn_theta_join.md#joining-at-one-prescribed-n-d-and-c)
at the first odd boundary is the parity of
\[
       x^2+Ak^2+k=Y^2,\quad 0<x<Y,\quad x\ \text{odd}.
\]
Every contributing k is odd, including when negative. Completing
the square gives \((2^j x)^2+(1+2Ak)^2=X^2+1\). Conversely
the odd leg of such a representation has a unique sign one
modulo \(2A\), by its square modulo \(4A\). This counts the
required mark itself at M. The signed k need not be small.

Let \(k=\epsilon m,\ m>0,\ P=Am+\epsilon,\ C=mP\).
Set \(d=Y-x,\ e=Y+x\). Then
\[
     d e=C,\quad d<e,\quad d+e=2Y,\quad
     d^2+C=2Yd\equiv 2^{a+1}\pmod{2^{a+2}}.
\]
Conversely each positive divisor d below the square root of C
with that prescribed sum gives a term. Both factors are odd.
Since Y is even the difference divided by two is odd. Swapping
the factors reverses x and contributes no additional point.
The product \(C=Ak^2+k\) changes when k is negated. Neither
sign can simply be omitted.

### A forbidden central interval

We have the exact identity
\[
                  d^2+k=2Yd-Ak^2 .
\]
For \(a\ne r-1\), the summands have distinct valuations
\(a+1,r\), giving \(\nu_2(d^2+k)=t+1\) with
\(t=\min(a,r-1)\). Let \(X\ge 2^L\) and
\(\delta=3j-2-L\). Since \(e>Y\) and \(A\ge4\),
\[
                d<C/Y\le (5/4)2^\delta m^2.
\]
For \(t\ge2,\ m\le 2^b\) as defined above this implies
\[
       |d^2+k|\le d^2+m<(25/16+1/4)2^t<2^{t+1},
\]
a contradiction. If \(k=-q^2\), the odd numbers d and q
have \(d\equiv\pm q\bmod 2^t\) by their difference of
squares. Equality \(d=q\) is impossible by the exact valuation.
At \(m\le2^c\) the inequalities \(d<(5/8)2^t,\ q\le2^{t-2}\)
exclude every other lift. This proves both gap bounds.

The excluded valuation is necessary. For any positive odd l
choose \(Y=A l^3/2,\ x=Y-l,\ k=-l^2\). These give
\(d=l,\ a=r-1\) and \(d^2+k=0\). Here \(Y>l\) since
\(A\ge4\). Thus even high valuation of X alone cannot give
the same obstruction without the index condition.

### Every hit requires a split of a specific size

Since \(\gcd(m,P)=1\), taking \(l=\gcd(d,m)\) determines
the unique positive factorization
\[
           m=l v,\qquad P=u w,\qquad d=l u,\quad e=v w .
\]
Suppose \(X<2^H,\ r\ge a+1,\ a\ne r-1\). Multiplying
\(lu+vw=2Y\) by u gives
\[
 2Yu=l u^2+\epsilon v+A l v^2,\qquad
                2^{a+1}\mid l u^2+\epsilon v.
\]
The last expression cannot vanish. Otherwise \(\epsilon=-1\),
\(v=lu^2\), and coprimality forces \(u=1,\ v=l\), the
previous exceptional valuation. Also \(2Yu>(A/2)l v^2\).
Hence with \(B=2^{H-3j+4}\) we get \(l v^2<B u\),
\(v<B u\), and
\[
             2^{a+1}\le |l u^2+\epsilon v|<2 B u^3 .
\]
Exchanging the two factors gives the same bound for w, since
this step uses only their sum. In particular \(P\) must have
a divisor on each side of a split with
\[
             \min(u,w)>2^{(h+2j-H-4)/3}.
\]

For the [shift-48 population](gfn_clipped.md#supply-and-independent-checks)
use \(L=166096403,\ H=166596420,\ h=100663296\).
The exponent \(r\) exceeds \(a+1\) throughout the panel.
As j increases, the central gaps decrease and the split
threshold increases. Thus the endpoints certify every
intermediate bin.

| j | Forbidden b, all signs | Forbidden c, negative squares | Floor of split exponent |
| ---: | ---: | ---: | ---: |
| 54,000,000 | 13,714,026 | 25,379,850 | 14,022,290 |
| 55,532,139 | 11,032,783 | 22,315,572 | 15,043,716 |

These are necessary conditions on every signed term even
when the final parity is zero. A prime P cannot contribute
in this panel. The statement concerns \(P=A|k|+\epsilon\),
an auxiliary integer distinct from the search candidate.

## Counting the possible centers for one signed k

Fix \(j,h,k,l\) and let X vary. The congruence on
\(d^2+C\) gives equal squares of any two d modulo
\(2^{a+2}\). Factoring the difference, one of their sum
and difference has valuation one, so the other is divisible
by \(2^{a+1}\). Dividing by the fixed odd l shows that
the residual divisors u of P agree up to sign modulo
\(2^{a+1}\). A given u fixes \(d,e\), hence X.

Take n such divisors within a ratio strictly below \(2^s\).
For a pair u and v of distinct values write \(g=\gcd(u,v)\).
After dividing by g their signed sum or difference is a
nonzero multiple of \(2^{a+1}\), so \(\max(u,v)/g>2^a\).
Consequently their logarithmic distance satisfies
\[
       D(u,v)=\log_2(uv/g^2)>2a-s.
\]
This distance sums the absolute prime-exponent differences
weighted by \(\log_2 p\). For each prime factor p of P and
each positive threshold up to its exponent, split the n
divisors according to whether their exponent of p reaches
the threshold. At most \(\lfloor n^2/4\rfloor\) unordered
pairs cross that split. Summing all thresholds gives
\[
 \binom n2(2a-s)<\sum_{u<v}D(u,v)
                 \le\lfloor n^2/4\rfloor \log_2 P
                  \quad(n\ge2).
\]
The argument does not require knowing the prime factors
for the count.

## Simultaneous support at high levels

For \(h/2\le j\le55532139\) put
\(K=2^{H+1-2j}\). The signed leg has
\(|1+2Ak|\le X<2^H\), so \(m\le K\) and \(P<2^H\).
Set \(s=2^{19}\). The minimum a is 45,131,157.
Any thirteen divisors in one such width window would imply
\[
 78\cdot89738026<42\cdot166596420 ,
\]
which is false. Thus the cap per window is twelve. There are
at most 318 windows on \([1,2^H)\).

Most m need only one window. Every d lies in
\((C/(2\cdot2^{H-j}),\sqrt C)\), with ratio of endpoints
at most \(4K/m\) since \(\sqrt C>m\sqrt A/2\). For
\(m\ge4K/2^s\), this suffices. The residual u has the same
ratio because l is fixed. Each m allows at most \(\tau(m)\)
choices of l. As \(x^2\equiv1\bmod8\), the signed k must
equal minus one modulo eight, so m belongs to the classes
one and seven, with just one sign at each m.

Write \(K=2^\lambda\). To bound the restricted divisor sum,
count ordered odd pairs \(l v\le K,\ lv\equiv\pm1\bmod8\).
Given l, at most \(K/(4l)+2\) values of v occur. The odd
harmonic sum is at most \(1+(\log K)/2\) by integration.
The resulting bound is
\[
 \sum_{\substack{m\le K\\m\equiv\pm1\bmod8}}\tau(m)
     \le K(5/4+\log K/8)\le K(100+7\lambda)/80.
\]
For the very small m charge all 318 windows again and
use the unrestricted sum up to \(4K/2^s\). This adds
at most \(12\cdot318\cdot4K(1+\log K)/2^s<K\).
Here \(\lambda\le65933125\). The bound at one bin is
therefore \(K[12(100+7\lambda)/80+1]\).
The K values decrease by four per bin. For every
\(h/2\le J_0\le55532139\) the number of distinct positive
X below \(2^H\) of valuation h with **any** term in
\(J_0\le j\le55532139\) is strictly below
\[
                       2^{27}2^{H+1-2J_0}.
\]
Repeated centers and parity cancellations can only reduce
support. This covers even ordinary representation counts
as well as the [ambiguous odd-count case](gfn_theta_family.md#one-congruence-shared-by-an-entire-strip),
where the earlier cubic bound can be stronger.

For comparison, the ambient band
\(2^{H-2}\le X<2^{H-1},\ \nu_2(X)=h\)
has \(2^{H-h-3}\) members. Under uniform sampling from
this band the upper fraction is \(2^{h+31-2J_0}\).
At 50,331,683 it is \(2^{-39}\), and at 54,000,000 it is
\(2^{-7336673}\). In contrast the physical centers obey
\(X=2^h D^{2^{21}}\) for specially selected 32-bit D.
Even at \(J_0=55532139\) the support upper bound exceeds
\(2^{55000000}\), amply large enough to include **all**
6,151,504 measured survivors. The ambient fraction gives
no bound for their probability of a hit without a new
transfer hypothesis.

## Exact checks and cost

The [replay](gfn_theta_true_mark.py) matched all three
methods on 4,608 inputs. The 1,158 terms left 552 nonzero
parities, with complete cancellation on 224 nonempty rows.
Omitting positive or negative k changed 365 or 429 answers.
There were 806 exact valuation checks, 206 nontrivial general
gap tests, 76 negative-square gap tests and 908 split checks.
Adding two bits to the gaps failed one and two times respectively.
The power transfer covered 371 queries, with 22 positive and
27 negative signed terms. All 29 applicable general and four
negative-square gap checks passed there. At the 208 constructed
exceptions the split threshold failed 113 times and the two
gap thresholds failed 112 and 155 times.

The distance argument passed on 266 true pairs and 79,441
control pairs over 8,230 groups of odd divisors, including
a 96-member group outside the physical width hypotheses.
Dropping the signed residue constraint violated the distance
bound on 49,788 comparisons. The twelve restricted divisor
sums and the endpoint inequalities passed.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_true_mark.py
~~~

Both checks together used .48 CPU / .49 elapsed seconds
on one low-priority Apple M4 thread, peak RSS 18,087,936
bytes. No GPU, cloud, new physical labels or training.
Separate proof review checked the two signed gap estimates,
the exceptional valuation, the exchange of d and e in the
split bound, and the cut count. In particular the two sides
of the impossible thirteen-member inequality are 6,999,566,028
and 6,997,049,640. This comparison uses only the ambient
height and valuation, so it cannot transfer the stated small
fractions to the sparse support of physical centers.
At the largest bin the [eligible signed scan](gfn_theta_diagonal.md#how-many-k-share-a-line)
still contains at least \(2^{55032124}\) positions before
the new cuts. Even allowing the larger forbidden radius for
every sign removes at most \(2^{22315574}\) positions there.
Certifying a suitable split of P separately at every remaining
position would still require visiting them. Credit zero
time saving and leave the [annual price](gfn_theta_occupancy.md#thresholds-including-independent-replay)
at 6.295926 seconds per candidate in the .99 slower case,
including setup beyond the reserve, selection and audit.
The next decisive test is to restrict incidences using the
odd part \(D^{2^{21}}\) itself and account for the number
of actual signed positions a shared restriction can skip.
