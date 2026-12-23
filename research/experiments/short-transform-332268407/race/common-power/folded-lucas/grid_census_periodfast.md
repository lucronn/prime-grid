# Can a short doubling orbit replace a full Mersenne power?

At the shortest [archived folded orbit](grid_census_orbit.md#tests-on-actual-inputs),
165 steps return to the starting index up to sign. A Gaussian period
sums 330 powers of two. Its first arithmetic square provably differs
from the result of doubling the indices. Moving to the binary field
where that substitution is valid makes the proposed Fermat check
pass on every input.

Even granting an exact test for the cost of one benchmark step per
folded position, one T4-year covers at most **27,759 candidates**
with **at most 1.229% modeled discovery odds** under the existing
census assumptions. The calculation below uses the distribution of
orbit lengths, independently of how the short test works.

[Offline checks](grid_census_periodfast.py) · [Census](grid_census.md)

## Three different operations on the period

Take a prime exponent \(p\ge5,\ M=2^p-1,\ d=\operatorname{ord}_p(2)\).
Let H be the d nonzero powers of 2 modulo p, represented in
\(1,\ldots,p-1\). Write \(F(X)=\sum_{u\in H}X^u,\ A=F(2)\).
At a prime M a necessary test is \(A^M=A\bmod M\).

1. Substitution gives \(F(2^2)=F(2)\bmod M\) because doubling permutes
   H. It gives \(F(2^M)=F(2)\bmod M\) because \(M=1\bmod p\).
   Both hold for every input.
2. Arithmetic squaring gives
   \(A^2-A=2\sum_{u<v\in H}2^{u+v}\bmod M\).
   When \(\binom d2<p\) this is nonzero. Merge repeated binary
   positions by carrying modulo p. Each carry shortens the list by
   one, preserving a nonempty sum. Distinct remaining positions occupy
   fewer than all p bits, so the sum lies strictly between 0 and M.
   At the archived exponent 415,365,721 the replay checks \(d=330\),
   \(2^{165}=-1\bmod p\) and just 54,285 summands.
3. In \(\mathbf F_{2^d}\) the substitution really does square F at
   a primitive p-th root. But \(d\mid p-1\), so
   \(2^d-1\mid 2(2^{p-1}-1)=M-1\). Every element of the field satisfies
   \(x^M=x\), even at a composite M. This also covers arbitrary
   polynomial combinations of the roots in the same field.

| p | d | A | Arithmetic \(A^2\) | After d squarings | \(A^M\) |
|---:|---:|---:|---:|---:|---:|
| 7 | 3 | 22 | 103 | 52 | 22 |
| 23 | 11 | 340,830 | 8,047,771 | 818,660 | 2,381,993 |
| 31 | 5 | 65,814 | 36,515,302 | 884,787,786 | 65,814 |

All arithmetic entries are reduced modulo M. Requiring a reset after
d squarings would reject the primes at 7 and 31. For a small independent
check of the opposite error, take p = 43. The prime 431 divides M,
and \(A=294\bmod431\) while \(M=87\bmod430\). Direct powering gives
\(294^{87}=114\bmod431\), while substitution returns 294.

The same limitation extends to a lifted prediction. In the unramified
2-adic extension with residue field \(\mathbf F_{2^d}\), write a unit
as \(x=\omega v\), where \(\omega^{2^d-1}=1\) lifts its residue and
\(v=1\bmod2\). Repeated squaring gives \(v^{2^p}=1\bmod2^{p+1}\).
Since \(\omega^{M-1}=1\), every such unit satisfies
\(x^M=\omega^2/x\bmod2^r\) for \(r\le p+1\). The replay checks this
at full stated precision in the unramified quadratic extension,
which is a subfield of the degree-d extension for even d. For odd d
the same identity in degree two follows because \(2\mid p-1\).

## Supply of short orbits

For each archive label i use its folded period \(s_i\), half-size
\(h_i=(p_i-1)/2\) and cycle count \(c_i=h_i/s_i\). The
[full period replay](grid_census_orbit.py) gives 1,288,688 labels
with one cycle and \(m=1,041,118\) with at least two. The latter
have \(C=30,467,321-1,288,688=29,178,633\) cycles in total.
Every \(h_i\ge L=166,096,403\).

Charge \(s_i^\alpha\) equivalent T4 steps on label i, with
\(\alpha>0\). Lower bound each cost by \(L^\alpha/c_i^\alpha\).
For the least possible lower bound at k labels select the largest
cycle counts first. When \(k\le m\) these sum to at most
\(C-2(m-k)\). When \(k>m\) they include all m larger counts and
\(k-m\) singletons. Convexity of \(x^{-\alpha}\) gives
\[
 \sum_{\rm selected}s_i^\alpha\ \ge L^\alpha
 \begin{cases}
 k(k/(C-2(m-k)))^\alpha,&1\le k\le m,\\
 k-m+m(m/C)^\alpha,&k>m .
 \end{cases}
\]
This also applies to a cost based on the unfolded d since \(d\ge s_i\).

The [checked timing](../../broad-screen/cuda/summary.json) allows
4,713,956,027 whole steps in 365 days. At \(\alpha=1\), the first
bound allows at most 27,759 tests. For \(k\ge14\) the mean of the
largest k hazards \(-\log(1-u_i)\) is at most the mean of the
largest 14. Their [combined odds](grid_census.md#one-year-of-direct-tests)
round up to \(P=0.00062334\%\). Therefore the independent discovery
probability is at most \(1-(1-P)^{27759/14}=1.22835\%\) to five
decimal places.

At the census minimum of 2,032,615 tests for 50% odds, the second
bound gives at least 36,244 T4-years for \(\alpha=1\) and at least
3.248 years even for \(\alpha=1/2\). These are conditional costs
with independent census odds, one charged step at the measured rate,
and free preparation and proof. An algorithm sharing work between
exponents or changing their conditional prime probabilities needs
a different estimate.

## Offline replay

The lightweight replay uses the published aggregate counts and
checks the archived shortest example against its source page. Run
from this directory with Python 3.

~~~sh
rtk proxy nice -n 19 python3 -B grid_census_periodfast.py
~~~
