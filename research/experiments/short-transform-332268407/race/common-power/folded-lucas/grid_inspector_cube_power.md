# Shared powers as sparse polynomials in the subset address

At the 29th exponent bit, **every nonconstant coefficient is needed**
in three multilinear representations of the [quartic grid](grid_inspector_union.md).
The explicit coefficients would occupy over 1.737 decimal PB.
Changing the variable to the single product \(t_A\) compresses this
same step to **two digits**. Eleven more exponent bits already require
at least 2,688 positions for a dense polynomial even on any six
million labels. Those positions cost over 111.61 GB at fixed width.

A sparse implementation in the product variable computed all 120
smaller powers correctly. Every intermediate digit position was
occupied. The measured 64-label implementation took 240 ms against
2.72 ms for separate powers. [Replay](grid_inspector_cube_power.py)

## Actual prefixes

Use the grid's B and \(r_i\), with
\[
 C=(8B)^4,\qquad t_i=r_i^4,\qquad t_A=\prod_{i\in A}t_i,\qquad
 N_A=1+C t_A .
\]
Take the shared sign exponent \(E=C t_{\rm all}/2\), seed 3,
and left-to-right binary powering. The [interval checks](grid_inspector_cube_power.py)
use the exact 27 variable factors and write each archived prime as
\(2^s(1-2^{-s})\). They give \(332192819<\log_2 C<332192821\),
\(t_{\rm all}<2^{244100}\), \(t_i>2^{8800}\) and these checkpoints.

| Prefix bits | Exponent e so far | \(\log_2(3^e/C)\), rounded down |
|---:|---:|---:|
| 29 | 275,082,657 | 103,802,875 |
| 40 | 563,369,283,268 | 892,586,995,217 |

## The product variable

For a shared integer \(z=\sum_{i=0}^d c_i C^i\) with
\(0\le c_i<C\), use
\[
                t_A^d z\equiv\sum_{i=0}^d c_i(-1)^i t_A^{d-i}
                           \pmod{N_A}.
\]
This follows from \(Ct_A=-1\bmod N_A\). Every \(t_A\) is a unit
modulo its label. At 29 bits the current power is strictly between
C and \(C^2\), giving the two-digit representation.

The small implementation keeps only nonzero digits in a dictionary.
Each squaring convolves their indices with diagonal terms counted once
and other pairs twice. Multiply by three for a one bit, then carry in
base C. The scratch array for this is dense. On reaching the digit
length of the batch least common multiple H, the replay folds the
result by Horner evaluation modulo H and re-expands in base C.
This fallback uses a dense H-sized register. Final evaluation at
\(-1/t_A\) recovers the individual residues.

For \(B=2^{31}-1\) use successive prefixes of 5, 7, 11, 13, 17, 19
as variable factors. The shared timing includes building H and reading
all labels. Separate timing uses Python's built-in modular power.
The table gives medians of three trials in one low-priority thread.

| Labels | Nonzero digits across steps | Available slots | Peak nonzero | Shared ms | Separate ms |
|---:|---:|---:|---:|---:|---:|
| 8 | 1,460 | 1,460 | 9 | 2.97 | 0.225 |
| 16 | 3,339 | 3,339 | 19 | 11.91 | 0.511 |
| 32 | 7,635 | 7,635 | 40 | 54.24 | 1.259 |
| 64 | 17,158 | 17,158 | 83 | 240.11 | 2.716 |

## A stronger bound for the modulus of a selected batch

Let H be the least common multiple of any six million distinct
labels. Some set of \(m=214286\) of them has the same number of
selected indices, by partitioning into the 28 possible weights.
For two distinct addresses A and B in this set, their common
divisor divides \(t_{A\setminus B}-t_{B\setminus A}\), by
cancelling the common unit factors. Both products have exactly
\(j=|A\setminus B|\) factors. Every \(t_i<2^{9154}\) is one
modulo \(2^{2222}\). The nonzero difference loses at least 2,222
bits to a power of two, and the labels are odd. Hence
\[
              \log_2\gcd(N_A,N_B)<9154j-2222 .
\]

Over ordered pairs, the sum of j is at most \(27m^2/4\), since
index i occurs in the difference on \(a_i(m-a_i)\) pairs when
\(a_i\) masks contain it. Take \(b=332192819,\ T=332436920\).
For every prime power occurring in at least one selected label,
count its multiplicity across labels with weight the log of its
prime. The weighted sum of multiplicities is at least mb, the
sum of weights at most \(\log_2 H\), and the weighted sum of
squared multiplicities equals the ordered sum of log gcds.
Cauchy–Schwarz gives
\[
 \log_2 H\ \ge\
 \frac{m b^2}{T+2222+m(9154\cdot27/4-2222)}
 >1,805,531,579,151 .
\]
This raises the storage lower bound to **225.69 GB** for one
explicit dense residue over that batch. The argument applies to
any choice of six million labels, including the [screened set](grid_inspector_prune.md).

### A degree test allowing arbitrary coefficients below C

At the 40-bit checkpoint put \(z=3^{563369283268}\).
Suppose \(P(X)=\sum_{j=0}^d p_j X^j\) has integer coefficients
of magnitude below C and represents \(t_A^s z\bmod N_A\) at every
selected address for some \(0\le s\le d\). Multiplying by
\((-C)^d\) gives
\[
 R=\sum_j p_j(-C)^{d-j}\equiv(-C)^{d-s}z\bmod H .
\]
If \(d\le2686\), then \(|R|<C^{2687}<z\).
Yet \(2C^{2687}z<H\) by the bound above. The congruence must be
an equality of integers, impossible. Hence \(d\ge2687\).
For equality the same magnitude test requires \(s=d\), and the
leading radix digit has \(\log_2(z/C^{2687})>317080697\).

The 111.61 GB estimate charges one full-width slot per degree
including zero. The degree proof permits missing terms. Occupancy
of every slot was a measurement on the four reduced grids.

## Why bitwise multilinear representations become dense

At the earlier prefix let \(z=3^{275082657}\) and \(L=z/C\).
Write x for the mask bits. Consider any one of the following
integer expansions with one term for each subset S, where each
coefficient has magnitude below \(2^{400000000}\).

* Ordinary monomials \(\prod_{i\in S}x_i\), allowing any fixed
  subset of the input bits to be complemented first.
* Product monomials \(\prod_{i\in S} t_i^{x_i}\).
* Walsh characters \((-1)^{\sum_{i\in S}x_i}\).

Require the value \(f(A)\) of the expansion to equal z modulo
\(N_A\) on the entire cube. The integer lift at each address may
be chosen freely subject to this and the coefficient limit.
Writing \(f(A)=z-k_A(1+C t_A)\) gives
\[
 \left|k_A-\frac L{t_A}\right|
 \le\frac{|f(A)|+L}{C}.
\]
Indeed \(|f(A)|<2^{400000000+27+244100}\). Thus the error in
any weighted sum below is less than \(2^{69000000}\), since
the total absolute weight is at most \(2^{27+244100}\).

For each nonempty S extract its coefficient with a weighted sum
over the cube. Multiply the one-coordinate weight pairs listed
below, each ordered by bit zero then one. The weights sum to zero,
so the extracted value is congruent modulo C to the negative
weighted sum of the \(k_A\).

* For ordinary monomials take \((-1,1)\) inside S and \((1,0)\)
  outside, reversing a pair for a complemented bit. This reads
  the coefficient exactly. On \(1/t_A\) the absolute response is
  \(\prod_{i\in S}(1-1/t_i)\) divided by the product of the
  complemented outside factors. It exceeds \(1/(2t_{\rm all})\).
* For product monomials take \((-1,1)\) inside and \((t_i,-1)\)
  outside. This reads the coefficient times
  \(J=\prod_i(t_i-1)<2^{244100}\).
  The absolute response on \(1/t_A\) is
  \(\prod_{i\in S}(1-1/t_i)\prod_{i\notin S}(t_i-1/t_i)>1/2\).
* For Walsh coefficients take \((1,-1)\) inside and \((1,1)\)
  outside. This reads \(2^{27}\) times the coefficient. The
  response on \(1/t_A\) is \(\prod_i(1\pm1/t_i)>1/2\).

In all cases the weighted sum of the \(k_A\) has magnitude below
\(C/2\). Applying the error bound to the responses times L and
dividing by the respective extraction multipliers shows **each
nonconstant coefficient has magnitude above \(2^{103558770}\)**.
This proves the stated storage requirement for explicit coefficients.
It allows compact formulas for groups of coefficients.

For ordinary unflipped bits, the replay additionally checks that
no \(r_j\) divides \(r_i^4-1\) for distinct i,j. Thus each response
has reduced denominator exactly \(t_S\). Absolute responses for
different S are separated by at least \(1/t_{\rm all}\), since
all denominators divide that number. This separation times L
exceeds twice the error bound, forcing distinct coefficient
residues modulo C as well.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_inspector_cube_power.py
~~~
