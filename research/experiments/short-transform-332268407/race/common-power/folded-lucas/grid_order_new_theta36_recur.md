# Can a short recurrence supply the weighted coefficient?

The [two-line circle search](grid_order_new_theta36_circle.md) allows
1.4% mean error per weighted field element. A predictor that partitions
one start into at most \(2^{220000000}\) arithmetic progressions and
reports one value per progression has **more than 39.978% error**.
This includes a binary linear recurrence of order 219,999,973 in place
of \(E^{13}\), retaining the exact geometric weights.

I also tried the identity \(E(t)^{13}=E(t^{16})/E(t)^3\), keeping
the numerator exact. On 1,936 reduced lines, truncating the denominator
at seven different cutoffs gave at best 244 correct words. Always
answering zero gave 504. At prize size even the cutoff \(2^{25}\)
falls under the same error bound. [Replay](grid_order_new_theta36_recur.py)

## Why periodic words miss prime locations

Use the original sampler with \(N=332192810,\ X=2^N,\ W=9699690\),
\(S=4Wq,\ r=1+2Wq,\ K=\lceil X/S\rceil,\ L=22500000\).
For one line choose independent uniform integers \(K\le A<2K\) and
\(2K\le B<3K\). At position i the label is \(r+S(A+iB)\).
Its bit is the [raw prime mark](grid_order_new_theta36_line.md#which-coefficient-to-read).
The weighted word uses \(u^i\) for each bit, where u is the specified
norm-one element of order \(2^{26}+1\). Multiplication by a fixed
nonzero field scalar converts the coefficient into this word.

Fix q, B, the other start and independent random coins. Allow the
partition and outputs to depend on all these data. Each piece is a
finite arithmetic progression of starts. The probability of landing
on a piece shorter than \(2^{1243800}\) is at most \(2^{-120}\)
because \(K>2^{221243920}\). For a longer piece the step h satisfies
\(h\le 2K/2^{1243800}\), using the span of the piece. In particular
a chosen position gives a progression of labels of step \(T=Sh<X\).
A nonreduced class contains no primes. For a reduced class,
[Brun–Titchmarsh](https://doi.org/10.1112/S0025579300004708)
bounds the prime fraction by
\[
 \frac{2(T/\varphi(T))}{1243800\log2}.
\]
The [primorial estimate](grid_reciprocal_flat.md#bounding-the-benefit-of-small-prime-screening)
through \(2^{28}\), times \(\exp(N/(28\cdot2^{28}))\) for the at
most \(N/28\) larger prime factors, gives \(T/\varphi(T)<36.133\).
Including the short pieces gives a prime proposal probability below
\(0.00008383\).

Alternatively fix both starts and partition the uniform stride B into
the same number of progressions. At \(i>0\) the step becomes \(Sih<X\)
by the same span estimate and \(i<2^{25}\). At index zero the label is
fixed. The unconditional cost of that possibility is at most the
single-position prime upper bound \(a_+\) per line, even if chosen
only for a prime label.

For prime count J use
\([1\le J\le2]\ge J-J(J-1)/2\). By the
[circle moments](grid_order_new_theta36_circle.md#the-moment-bound-with-a-common-stride)
the probability of one or two primes and no composite mark on a
line is at least \(m_- - U/2 -Lf'>0.39986514\).
A correct word then decodes to at least one prime. Subtract the
proposal ceiling, the index-zero cost if varying B and the global
allowances. The resulting word error exceeds **0.39978**. For a
joint answer given by the partition of B, use the corresponding
two-line clean probability \(0.52810336\) and charge both index-zero
possibilities. Its error exceeds **0.52801**.

## Which rational approximations does this cover?

Replace \(P=E^{13}\) by \(R/Q\) over a field of size \(2^s\), with
\(Q(0)=1\), degree b and at most H nonzero terms of R through the
largest requested degree. Fix this approximation before varying A,
or before varying B in the alternative argument. Keep the full
geometric factor. Since the first index is below the geometric step,
the predicted word still uses exactly L coefficients of the replacement,
at indices \(k+i d\) with \(k=(r+SA-13)/24,\ d=SB/24\).

For positive b the coefficients of \(1/Q\) at nonnegative indices
have period at most \(2^{sb}\). The recurrence from the constant
term uses b field elements, and its transition is invertible by the
nonzero leading coefficient of Q. Each numerator monomial therefore
starts a periodic sequence at its own degree. As the free variable
advances, each sampled index is affine, crossing each such boundary
at most once. Allow two boundaries per term to include the isolated
impulse for \(Q=1\). Across both lines at most \(4LH+1\) intervals
suffice. On each interval the common period divides the period of
the original sequence, so
\[
                    (4LH+1)\,2^{sb}\le2^{220000000}
\]
suffices for the error bound. An actual shorter period may replace
the state count. Arbitrary decoding of the period residues and
intervals is allowed. The bound requires the stated progression
partition and leaves open computations using extra address data.

As \(4L+1<2^{27}\), one numerator monomial allows b up to
219,999,973 over the binary field or 4,230,768 over the 52-bit field.
Sparse corrections can be included in H. A pure short-power fold
using only the residue of each requested index modulo a common period
also gives progression classes directly.

For the exact Euler numerator \(E(t^{16})\), the pentagonal theorem
gives fewer than \(2^{166096422}\) terms through degree \(2^{N+27}\).
This leaves 53,903,551 bits for the logarithm of the period. Take
\(Q=\prod_{j\le Y}(1+t^j)^3,\ Y=2^{25}\). For
\(M=\operatorname{lcm}(1,\ldots,Y)\), each factor before cubing
divides \(1+t^M\). Consequently Q divides
\((1+t^M)^{2^{27}}=1+t^{M2^{27}}\). The period divides \(M2^{27}\).
The sum of prime bit lengths through Y is 49,323,717, and extra
powers cost at most \(25\lfloor\sqrt Y\rfloor\) bits. Hence the
logarithm of the period is at most 49,468,544, despite the denominator
degree of 1,688,849,910,595,584.

With just a monomial numerator the same period argument extends to
\(Y=152000000\). Use
\(\log M\le Y(1+0.05/\log^2 Y)+\sqrt Y\log Y\)
from the [theta bound](grid_reciprocal_flat.md#smallest-sufficient-primorial)
and \(3Y<2^{29}\).

## Reduced check

At \(W=6,\ X=2^{17},\ q=127,\ K=44\) I tested all 44 starts and 44
strides, with four labels per line. The first four field powers are
distinct polynomial basis bits. Dense binary products and independent
prime-times-square enumeration supplied the reference. On 962 lines
there were one or two primes and zero composite marks. For cutoffs
where the predicted period fit in the 65,536-coefficient control, the
replay also computed a full cycle from \((1+t^{\rm period})/Q\) and
compared every coefficient with polynomial inversion.

| Cutoff | Correct whole words | Correct on 962 clean lines |
|---:|---:|---:|
| 1 | 215 | 74 |
| 2 | 244 | 98 |
| 4 | 148 | 52 |
| 8 | 76 | 40 |
| 16 | 139 | 61 |
| 32 | 91 | 44 |
| 64 | 99 | 40 |

For an independent control I selected the most frequent true word in
each residue class after fixing the other variable. With period 16
the optimal table matched 861 lines when restricted in A and 1,027
when restricted in B. The full-size bounds use the analytical
estimates above.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_order_new_theta36_recur.py
~~~
