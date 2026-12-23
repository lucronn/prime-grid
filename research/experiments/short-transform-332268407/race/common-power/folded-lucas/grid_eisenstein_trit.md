# A single ternary digit detects any number of hits

For the [75-million grid](grid_eisenstein_wheel.md), base-three
digit **104,795,191** of a reduced denominator is 2 if the chosen
subset contains a prime and 0 otherwise. Digits start at zero.
The check covers any number of hits. All **12,288** reduced subsets
matched independent primality decisions. At full size we know the
digit index and the bounds on its value. Obtaining the digit after
cancellation is the unsolved part.

[Replay](grid_eisenstein_trit.py) · [Small modular probes](grid_eisenstein_probe.md) · [Recovering seven positions](grid_eisenstein_digits.md)

## What the denominator measures

Let \(n=21235644,\ U=3^m,\ m=70490349,\ K=A^2F,\ Z=UK\)
and let J be the product of the 3,259 split primes at most 65,536.
On any subset of the coordinates define
\[
 N_i=1+Z(Z+1)a_i^2/d_i,\quad L=\prod_i N_i,\quad
 E=A^2 Z(Z+1)/3,\quad r=2^E\bmod L .
\]
Every \(d_i\mid J\mid K\). Use the integer \(v=(L-1)/U\) and set
\[
 B_*=1+U^2\big(r(r+1)v^2\bmod L\big),\qquad
 D=\operatorname{denominator}(L/B_*)\quad\text{in lowest terms}.
\]
The bound \(1\le B_*\le LU^2\) includes the empty subset.
As \(U^2 v^2=(L-1)^2\), \(B_*\equiv r^2+r+1\bmod L\).
The [common-power proof](grid_eisenstein_monomial.md#why-one-power-works)
gives \(D=B_*/G\) with G the product of the prime labels. Define
\[
 h=J\sum_{\text{hits }i} a_i^2/d_i,\qquad S=(K/J)h .
\]
Both are nonnegative integers and vanish exactly when there are
no hits. Modulo \(U^2\), every hit contributes \(1+UKa_i^2/d_i\).
Hence
\[
 G\equiv1+US,\qquad D\equiv1-US\pmod{U^2}.
\]

Let t be the smallest integer with \(3^t>4nK\). The replay gives
\(t=34304842<m\). Since \(0\le S<4nK\), the upper block of m
ternary digits in \(D\bmod U^2\) is 0 if S vanishes and \(U-S\)
otherwise. In the latter case
\(3^m-3^t<U-S<3^m\), so every digit from t through \(m-1\) in
this block is 2. Reading digit \(m+t\) suffices. If this query
were cheap, a positive answer followed by at most 25 queries on
successively smaller halves could locate one prime.

A second window of only **29,596 ternary digits** starting at m
recovers h exactly. Put \(p=29596\), so \(3^p>4nJ\). Then
\[
 h=-\frac{D-1}U\,(K/J)^{-1}\bmod 3^p.
\]
The inverse exists because K is coprime to 3. Recovery gives a
positive weighted sum. Distinct hit sets can require additional
information to identify their members.

## An exact full-grid comparison

The analogous sum over all coordinates is computable directly.
For each split prime \(r=x_r^2+3y_r^2\), put
\(t_r=2(x_r^2-3y_r^2)/r\). The four coordinates of r and s satisfy
\[
 \sum_{d_i=rs} a_i^2/d_i=8-t_rt_s
\]
by expanding the [two conjugate rotations](grid_eisenstein_resultant.md#pair-products).
A balanced tree combines the rational sums of traces and pair
products, using the product of the input primes as common denominator.
The cross term for any two branches is the product of their trace
sums. This computes
\(h_{\rm all}=J(8\binom{3259}2-\sum_{r<s}t_rt_s)\)
in about 0.004 CPU seconds after setup.

J has 46,882 bits. The sum \(h_{\rm all}\) has 46,907 bits and
\(\gcd(h_{\rm all},J)=193\). Its unsigned big-endian SHA-256 is
15c8925d18cb7a119395c12c7fb21ff1e42ca8c5ee576026e4f4c3935e631a0c.
An independent enumeration reproduced the digest by visiting all
21,235,644 coordinates. For each r and s it split
\(C=\sum_{d_i=rs}a_i^2\) as \(C=u s+v r\) using
\(u=C s^{-1}\bmod r\), then accumulated \(uJ/r+vJ/s\).
The known sum gives an upper bound on h.

## Checks and obstruction

For \(B=19,\ A=6183948445675,\ U=3^{144}\), use the twelve
coordinates of 7, 13 and 19 with \(K=A^2 f\) for \(f=1,19,311\).
FLINT checked the labels. Across all subsets there were 7,168
zero-hit, 4,096 one-hit and 1,024 two-hit cases. The digit and
the exact sum agreed in every case.

Replacing E by \(3E\) leaves the raw pair \((L,B_*)\bmod U^2\)
unchanged. A divisor contributing to the gcd would then require
\(3^{m+1}\mid q-1\), impossible by the wheel's discriminant proof
and \(v_3(N_i-1)=m\). The replay checked zero for every such
alternate case. Thus the reduced digit can change even though both
raw projections agree. The full-size checks used supplied values
of h, including the positive upper bound and the empty case.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_eisenstein_trit.py
~~~
