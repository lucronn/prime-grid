# Direct circle totals from rational Fourier samples

A signed radial filter on the shared periods can give the exact integer
count on **at most one address**. A wider family of rational filters,
even chosen separately at each address, has more than \(2^{166096375}\)
squared error mass away from the circle. This excludes accurate
nonnegative filtering and low-variance random phase averaging in that
family. Signed cancellations at a fixed phase on unaligned periods
and methods designed only for a parity remain open.

[Replay](grid_inspector_cube_trace.py) · [Circle sweep](grid_inspector_cube_circle.md) ·
[27-bit family](grid_inspector_union.md)

## Complete periods

Let \(n_0=16B^2,\ n=n_0 V_A^2,\ Y=4n,\ N=1+Y^2\). In the normalized
box write \(x=1+8u,\ y=4v\), so
\[
 -n/2\le u<n/2,\qquad 1\le v\le n,\qquad
 D=(x^2+y^2-N)/16=u+4u^2+v^2-n^2 .
\]
Let \(c_d\) count pairs with \(D=d\). The required integer is
\(c_0=\tau(N)/2\). A Fourier sample sums \(e^{2\pi i\alpha D}\)
over this box. Any fixed linear combination at rational frequencies
with denominators dividing \(n_0\) sums one periodic function K of D,
including arbitrary complex weights.

Every residue pair modulo \(n_0\) occurs exactly \(V_A^4\) times and
\(n^2=0\bmod n_0\). Thus the answer is \(V_A^4\) times the answer on
the empty mask. If the answers at distinct A and C are both exact,
choose \(i\in A\setminus C\) after swapping as needed. Cross multiplication
forces \(r_i^4\mid c_0(A)\). This is impossible since each prime dividing
the divisor count divides some exponent plus one, at most 332,436,920,
whereas the distinct primes \(r_i\) exceed \(2^{2220}\).
The argument also excludes simultaneous absolute error at most
\(2^{-244101}\) on two addresses, since \(V_A^4<2^{244100}\) and
the nonzero integer cross difference has magnitude at least one.

## Periods with no common short multiple

Allow \(K(D)=\sum_{q\in S}K_q(D\bmod q)\), normalized by \(K(0)=1\).
A cover is a finite list of positive integers L such that for every
\(q,r\in S\), including equal periods, some L is a multiple of both.
Suppose \(\sum L\le 2^{166096406}\). This includes each example below.

* A single period \(P^2\) or any of its divisors together.
* All denominators up to \(2^{41524101}\).
* Any \(2^{96}\) denominators up to \(2^{83048107}\).

For the latter two, take all pairwise products as the cover. Different
addresses can use different filters. Then
\[
                  \sum_{d\ne0} c_d |K(d)|^2>2^{166096375}.
\]
It suffices to count the smaller box \(-n/2\le u<0,\ 1\le v\le n/2\).
This excludes both coordinate lines through the known point \((1,Y)\).

First take u and v independently uniform modulo the least common
multiple of the cover. Put \(P_m=\Pr(m\mid D)\). Chinese remaindering
makes this multiplicative. At powers of two, \(P_{2^j}=2^{-j}\)
since \(u+4u^2\) permutes the residues. At odd p the change to x,y is
invertible. For \(p\nmid N\) there are \(p-\chi_{-4}(p)\) solutions of
\(x^2+y^2=N\bmod p\), by the split product or the quadratic field norm.
At \(p\mid N\) the prime splits and there are \(2(p-1)\) nonzero
solutions. Every nonsingular pair has p lifts per step. Hence
\[
 P_{p^j}\ge(1-1/p)/p^j,\qquad
 P_m^{-1}\le m\prod_{p\mid m}\frac p{p-1}\le m(1+\log_2 m).
\]
For the last bound the ith distinct prime is at least \(i+1\).

Define \(W_1=1\) and extend the following functions multiplicatively
over relatively prime indices.
\[
 W_{p^j}=\frac{[p^j\mid D]}{P_{p^j}}-
             \frac{[p^{j-1}\mid D]}{P_{p^{j-1}}}.
\]
Each increment has conditional mean zero given \(D\bmod p^{j-1}\).
Together the \(W_d\) are orthogonal by independence at distinct primes.
Sum them over all d dividing at least one q in S to obtain W.
Conditioned on \(D\bmod q\), only \(d\mid q\) survive, and their sum
telescopes to \([q\mid D]/P_q\). Thus \(\mathbb E(KW)=K(0)=1\).
For each L summing the squared norms over its divisors gives
\(1/P_L\), again by telescoping. Consequently
\[
 \mathbb E W^2\le\sum_L 1/P_L\le 2^{166096434},\qquad
 \mathbb E|K|^2\ge 2^{-166096434}.
\]

Now let \(a=n/2,\ T=\sum_L(L-1)\). Independently on each axis of the
smaller box, start at its lower endpoint and add independent discrete
uniform variables on \(0,\ldots,L-1\) for every L, plus one on
\(0,\ldots,a-T-1\). These coordinates fit, are uniform modulo each L
and give each pair probability at most \(1/(a-T)^2\).
Every cross term in \(|K|^2\) has period dividing some L, so its
expectation is unchanged. The archived factors give
\(a>(3/4)2^{166096407}\), hence \(a-T>2^{166096405}\).
The unweighted sum of squares on the smaller box therefore exceeds
\(2^{166096376}\).

The true count is below \(2^{66487384}\). All prime factors satisfy
\(p=1\bmod8\) and \(17\nmid N\), so \(p\ge41\) and
\(e+1\le 2^e<p^{e/5}\) for positive exponents. Subtracting even the
entire true count proves the claimed bound.

## Error interpretation and checks

For \(K(d)\ge0\), the excess in the proposed count exceeds
\(2^{83048187}\), since its square dominates the squared mass.
For arbitrary K and an independent uniform phase t in \([0,1)\),
\(\sum_d c_d K(d)e^{2\pi i td}\) is unbiased for the true count.
Its complex mean squared error is
\(\sum_{d\ne0}c_d^2 |K(d)|^2\), at least the same squared mass.
Averaging independent rotations divides this error by the sample count.
This variance argument gives no tail probability bound.

On the eight reduced masks from \(B=1\) and variables 3, 5, 7, direct
square roots gave counts 2, 1, 2, 1, 2, 4, 2, 2 in increasing product
order. A signed filter had score \(-48V_A^4\) in all eight histograms.
The ratios of the exact counts to \(V_A^4\) were all distinct.
Four smaller-box replays checked every residue indicator against W
and exact weighted and unweighted bounds for **44 filters**, including
the minimizer \(W/\mathbb E W^2\) in each residue experiment.

| B | Periods | Cover | \(\mathbb E W^2\) | \(a-T\) | Exact points in smaller box |
|---:|---|---|---:|---:|---:|
| 3 | 4, 6, 9 | 12, 18, 36 | 11 | 9 | 0 |
| 4 | 5, 17 | 85 | 1849/132 | 44 | 0 |
| 5 | 5, 6, 7 | 30, 35, 42 | 119/8 | 96 | 0 |
| 9 | 4, 9, 11 | 36, 44, 99 | 113/6 | 472 | 1 |

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_inspector_cube_trace.py
~~~
