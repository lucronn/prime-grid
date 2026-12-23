# Selecting divisors by the spacing they impose

A sparse divisibility screen proved **13,856 more composites**
among the [6,830,674 open positions](grid_parallel_sqprune.md).
This leaves **6,816,818 unresolved** through this screen.
The 4,266 selected trial primes gave 13,870 incidences in the frozen
mask. The 50 with the highest estimated hit counts gave 1,517 of them.
The screen used a specific quadratic form between 70 and 300 million.

The [replay](grid_parallel_sqselect.py) also proves a stronger
multiplicity test. At binary levels 6 through 59 a marked composite
has multiplicity **at least 169**. This improves the separation between
primes and composites in the determinant test. Computing the determinant
or its trace at full size remains open.

## Which divisors to try

Write \(H=83,048,203,\ \beta=(\log_2 3-1)/2,\ k=\lfloor\beta r\rfloor\)
and \(v=H-r-2k\). Over a trial prime p, write
\[
 N_r=1+36(2^v3^r)^4,\qquad
 a=81/16,\quad b=1/256,\quad t=-(36\cdot2^{4H})^{-1}.
\]
A hit is exactly \(a^rb^k=t\). Its solution set in the entire integer
plane is empty or a translate of a lattice of index
\(D=\operatorname{lcm}(\operatorname{ord}_p a,\operatorname{ord}_p b)\).
The generic upper bound on D is \((p-1)/4\). Smaller compatible indices
allow more repeated hits for the same p.

1. Generate \(p=x^2+3888y^2=x^2+243(4y)^2\) with positive x and y,
   \(70,000,000<p\le300,000,000\), and \(p=1\bmod32\).
   Enumerate the allowed x progressions modulo 32 for each y. Exclude
   \(3\mid x\) and the already tested classes \(p=1\bmod1024\)
   or \(p=1\bmod729\). FLINT certified 40,601 distinct primes.
   The form targets simultaneous cubes. Exact modular powers verified
   \(2^{(p-1)/3}=3^{(p-1)/3}=1\bmod p\) at every generated prime.
2. Keep the 26,718 primes with \(32\mid\operatorname{ord}_p5\).
   Test whether \(a,b,t\) all have order dividing \(L=(p-1)/48\).
   Compute D by dividing out factors of L whenever both a and b still
   have order dividing the result. Require \(t^D=1\). The multiplicative
   group is cyclic, so this last test is exactly compatibility.
   There are 4,765 such primes. One, 168,381,121, has \(D=16,316\)
   and is covered by the [prior short-period screen](grid_parallel_sqlines.md).
3. Form one histogram of \((r,k)\bmod360\) on the frozen survivors.
   For each remaining p put \(w=\gcd(D,360)\) and fold the histogram
   modulo w. The projection
   \[
   (a^{D/w})^r(b^{D/w})^k=t^{D/w}
   \]
   allows exactly w of the \(w^2\) residue pairs, since the image
   has order w. For 498 primes those pairs contain no survivors.
   Reject them without scanning any full line.
4. Use the [line solver](grid_parallel_sqlines.cpp) on the remaining
   4,266 primes. It found 114,166 original incidences. Of the 13,870
   hits on open positions, 6,830 also satisfy
   \(64\mid\operatorname{ord}_p5\), covering 6,827 distinct positions.
   Independent direct substitution verified every recorded incidence.

The most productive prime was **154,858,369**, with
\(D=57,611=(p-1)/2,688\). A separate reconstruction on the original
16,288 strips found 910 positions starting at 3,860.
The consecutive gaps were 10,949 (566 times), 126,299 (81 times)
and their sum 137,248 (262 times). Exactly 121 hits were open.

## Estimating the number of repeated hits

Let U count the frozen survivors in the allowed histogram pairs.
Under a uniform model for the remaining lifts the estimate is
\(Uw/D\). For each prime \(q\mid D,\ q\nmid360\), the projected
condition modulo q on the pair \((2v+1,2r+1)\) is a homogeneous
linear equation of rank one. Indeed \(4^{2v+1}9^{2r+1}=-1\bmod p\),
and the projection of minus one on the odd q-part is trivial.
The linear coordinate change has determinant of magnitude eight,
a unit at q. The [primitive screen](grid_parallel_sqprimitive.md)
excludes the simultaneous zero pair. Under independent uniform
primitive residues, the probability becomes
\((q-1)/(q^2-1)=1/(q+1)\) in place of \(1/q\).
Use the resulting score
\[
      \frac{Uw}{D}\prod_{\substack{q\mid D\\q\nmid360\\q\ {\rm prime}}}
                \frac{q}{q+1}.
\]
The predictions below reuse the same interval that motivated this
selection. The divisibility checks alone determine which labels to
eliminate.

| Highest scores taken | Predicted incidences | Measured incidences |
|---:|---:|---:|
| 50 | 1,561.40 | 1,517 |
| 500 | 5,350.17 | 5,210 |
| 2,000 | 10,562.39 | 10,356 |
| 4,266 | 14,084.93 | 13,870 |

Over the full selection, using only the unconditioned rate
\(4/(p-1)\) predicts 742.16. Using \(1/D\) predicts 14,834.64
and the histogram before the primitive adjustment predicts 14,834.95.
These are different models on the same selected primes. They give
no estimate for the cost of a complete primality proof.

## A multiplicity gap

Take any balanced label \(N=1+2^a3^b=1+(6U^2)^2\) with \(a\ge s\),
\(5\le s\le59\). Use the [64-bit field](grid_parallel_sqprune.md)
and a primitive root of order \(2^s\). Denote its multiplicity in
the characteristic polynomial of multiplication by five on all
N residues by m. At a prime \(m=1\) by the fixed primitive root.
At a composite,
\[
    \boxed{\quad m=0\quad\text{or}\quad m\ge\min(169,1+3\cdot2^s).\quad}
\]

Every prime divisor is one modulo twelve by the explicit twelfth root.
A perfect square is impossible between the indicated square and its
successor. If \(N=X^\ell\) for odd prime \(\ell\), then
\(1+X+\cdots+X^{\ell-1}\) is odd, greater than three and divides
\(N-1\). It would have to be a power of three. Since \(X=1\bmod3\)
this forces \(\ell=3\), when \(1+X+X^2=3\bmod9\), impossible.
Thus a composite has at least two distinct prime divisors.

If \(m>0\), some \(p\mid N\) satisfies
\(2^s\mid\operatorname{ord}_p5\). Lifting to odd prime powers
preserves that valuation. Write \(N=p^e\prod_i q_i^{e_i}\).
For every divisor \(d\mid\prod_i q_i^{e_i}\), all cycles of additive
order pd contribute at least one per cycle to m, including in
inseparable cases. Their count is
\(\varphi(pd)/\operatorname{ord}_{pd}5\).
The denominator divides the LCM of \(p-1\) and the totients of the
exact prime powers of d. Appending a prime power \(q_i^j\) to the
LCM multiplies the ratio of the product to the LCM by at least
\(\gcd(p-1,q_i-1)\). Summing gives
\[
 m\ge\prod_i(1+e_i\gcd(p-1,q_i-1)).
\]
Two or more other primes give at least \(13^2=169\).
With just one other prime q, \(q^f=N/p^e=1\bmod2^s\).
As \(q=1\bmod4\), lifting the exponent gives
\(v_2(q-1)+v_2(f)\ge s\). Both prime predecessors are divisible
by three, so \(f\gcd(p-1,q-1)\ge3\cdot2^s\).

On reduced grids of odd heights 7 through 35 the multiplicity
inequality held in all cases.

| Level | Eligible labels | Prime marks | Composite marks |
|---:|---:|---:|---:|
| 5 | 191 | 12 | 47 |
| 6 | 191 | 12 | 33 |
| 10 | 186 | 12 | 9 |
| 59 | 74 | 4 | 0 |

## Reuse

The [records](grid_parallel_sqselect.u32le) store r and one verified
divisor per new position, sorted by r, as unsigned little-endian
32-bit pairs. A separate reader checked all 3,661 stored primes by
trial division, recomputed v with 70-digit decimal arithmetic, verified
every factor and reconstructed the packed mask directly from the
earlier records. The file SHA-256 is
~~~text
082bb06531761ba1bbb0bdccc238510e1825a4e6963fb7bfa4cc5175ac69288a
~~~
The packed survivor mask, low bit first, has SHA-256
~~~text
28f3cc7bfdfbec6c434a15a56138793aba98cabc5837263b8170bd28716d165c
~~~
Read the mask as one byte per r at index r minus one.
~~~python
from grid_parallel_sqselect import survivor_flags
flags = survivor_flags()
~~~
One replay used 1.75 Python CPU seconds and 0.13 native scan CPU
seconds, excluding compilation from both. The full elapsed time
including compilation was 3.03 seconds.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_sqselect.py
~~~
