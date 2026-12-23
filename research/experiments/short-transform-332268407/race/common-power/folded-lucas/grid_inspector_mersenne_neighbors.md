# A degree-22 randomized screen on neighboring addresses

For the 2,032,620 selected Mersenne candidates, one field sum per
candidate suffices. With the recorded trial depths, a prime always
returns zero. For any fixed composite the chance of returning zero
is at most **\(22/2^{50}\)** with independent uniform field weights.
The probability of even one such false pass in the full schedule
is below **\(4\cdot10^{-8}\)** by a union bound. A second construction
uses **1,804 random bits** shared by the entire schedule.

This removes both the exponential table of [prefix weights](grid_inspector_mersenne_dyadic.md)
and the need to list [binary moments](grid_inspector_mersenne_moments.md).
Degree 22 describes the polynomial in the random weights. Its address
rule includes an increment with carries. The direct evaluation visits
\(2^{p-1}-1\) squares. A [later cumulative calculation](grid_inspector_mersenne_neighbortriple.md)
computes the same value in \(O(M^{5/9}\operatorname{poly}(p))\) bit
operations, still beyond the budget. [Replay](grid_inspector_mersenne_neighbors.py)

## Why only small subsets of coordinates suffice

Use \(M=2^p-1,\ h=\lceil p/4\rceil,\ K=2^h,\ m=h-3,\ L=2^m\)
for prime \(p\ge13\). Let R be the binary [subset row](grid_inspector_mersenne_subset.md)
folded first modulo M and then to K bins. For \(1\le j<L\) put
\[
 A_j=[Y^{8j-1}]R(1+Y)+[Y]R(1+Y).
\]
The sign and lift changes of a formal column add \(Y/(1+Y)\)
or \(Y^{K-1}\), respectively. Neither affects these bits. The prime
row at this precision is \(X^{K-1}\), so all its bits \(A_j\) vanish.

For the proof only, XOR the actual row with the prime prediction.
Represent each signed column by \(S_{1+8t}\) with \(0\le t<L\),
and let \(c_t\) be its multiplicity modulo two in this difference.
The vector c has even weight. At a composite, the
[quarter-length classification](../../cofactor/reuse/transfer/quarter.md#divisor-classification)
gives \(c_0=1\) because the prime prediction supplies the only
column in its class. Each term in the original row corresponds to
one prime power in the subgroup formula. With depth at least 76,
\[
       0<\operatorname{wt}(c)\le 1+\lfloor p/76\rfloor
       \le 6,578,949 < 2^{23}.
\]
This includes multiplicities. The upper endpoint is 500,000,117.
The computation of the screen uses no column labels.

Set \(C(T)=\sum_t c_t T^t\), and let \(j_0\) be the first nonzero
coefficient index of \(C(1+T)\). It is positive by even weight.
The coefficient \(b_j\) at j is the XOR of \(c_t\) over supermasks
of j. Subset inversion gives
\[
       \sum_t c_t S_{1+8t}=\sum_j b_j B_j,\qquad
       B_j=\bigoplus_{t\subseteq j} S_{1+8t}.
\]
By the [triangular expansion](grid_inspector_mersenne_moments.md#a-triangular-expansion),
the first nonzero term is at order \(8j_0-1\), and the coefficient
at order one is zero. In particular **\(A_{j_0}=1\)**.

The [repeated-root weight bound](principal_mersenne_run_units.md#sparsity-and-what-a-sampled-threshold-can-detect)
gives \(2^{\operatorname{wt}(j_0)}\le\operatorname{wt}(c)\).
For completeness, split \(C=C_0+T^{L/2} C_1\). If the halves differ,
\(C_0+C_1\) has the same order at one and no greater weight.
If they agree, the order gains \(L/2\) and the weight doubles.
Induction proves the bound. Hence \(\operatorname{wt}(j_0)\le22\).

## One field sum

For independent uniform \(z_i\) in the field of \(2^{50}\) elements
define
\[
 F(z)=\sum_{\substack{1\le j<L\\\operatorname{wt}(j)\le22}}
               A_j\prod_{i:\,j_i=1} z_i .
\]
Reject on a nonzero answer. On a composite the preceding argument
guarantees a nonzero polynomial. The Schwartz–Zippel bound gives
the stated false-pass probability. A single vector of 125,000,027
elements, 781,250,169 bytes packed, works for the fixed whole schedule
by using its appropriate prefixes. A union bound needs no independence
across candidates.

At \(p=334424399\), F has about \(1.732\cdot10^{153}\) possible
monomials. To avoid listing them, define \(E(u)\) to be the sum
of elementary symmetric functions of degrees 1 through 22 on the
variables indexed by the set bits of u. Use the coefficients through
degree 22 in \(\prod_{i:u_i=1}(1+z_i T)\), updating in descending
degree, with 23 field registers including the constant.

For a canonical address r set \(u=\lfloor r/8\rfloor\bmod L\).
Its contribution when \(R_r=1\) is
\[
 W(r)=[r=7\bmod8]\{E(u)+E((u+1)\bmod L)\}
                         + [r\text{ odd}]E(L-1).
\]
Indeed Pascal's identity modulo two gives
\[
 \binom{r}{8j-1}=\binom{r}{8j}+\binom{r+1}{8j}\pmod2.
\]
Lucas' theorem turns the two terms into submask checks. They agree
unless the increment changes the upper bits. The last term in W
accounts for moment one. For \(j=2^{m-1}\) the original monomial
index \(8j-1\) has popcount \(h-1\). The increment implements this
high address degree even with a single random variable.

By the signed square formula sum W over \(r=x^2\bmod M\) and its
negative modulo M for \(1\le x\le(M-1)/2\). The constant at zero
has zero weight. Skip zero pairs and read only the odd member of
each nonzero pair. Apply the common correction \(E(L-1)\) once
according to the parity of the number of nonzero pairs. Reduce the
square modulo M before extracting the low bits. Using the increment
of the canonical address is essential, including when \(r=M-1\).

## A smaller random input

Let \(r_0=125000077\), a checked prime greater than every m here.
Index the variables by \(i=1,\ldots,m\) in this paragraph. Choose
22 independent uniform \(t_k\) in the field with \(2^{82}\) elements.
Use
\[
                 z_i=\prod_{k=1}^{22}t_k^{\,i^k\bmod r_0}.
\]
Different subsets of at most 22 indices give distinct monomials
in the t variables. Equality of integer exponent vectors would imply
equal power sums through order 22 modulo \(r_0\). Pad each subset
with zeros to size 22. Newton's identities in the prime field then
give equal monic polynomials with those roots, since 1 through 22
are invertible. All original indices are nonzero and below the prime,
so the two subsets must agree.

Thus the substitution preserves every nonzero F above. Its total
degree is bounded by \(22^2(r_0-1)=60500036784\). The false-pass
bound is now \(60500036784/2^{82}<1.252\cdot10^{-14}\).
This trades field size and power calculations for a smaller random
input. The 22 elements are reusable across all candidates and need
1,804 uniform random bits. The seeded replay tests the algebra.
The probability guarantees assume uniform random draws.

## Sharpness in the formal sparse family

Take \(1\le D\le m,\ T=2^{m-D},\ j=L-T\), a mask of D leading ones.
The support of every submask of j includes zero and has weight \(2^D\).
The corresponding \(B_j\) has \(A_j=1\) with every other \(A_i=0\).
In the triangular proof every nonempty submask \(r_b\) is at least T.
For \(n\ge2\) the degree is at least
\[
                8j+8T(n-\operatorname{wt}(n))-n .
\]
At \(n=2,3\) this is at least \(K-3\). For \(n\ge4\) it exceeds
\(K-1\). Hence the only contribution at a tested order through
\(K-9\) comes from \(n=1\). With \(D=22\), a truncation to degree
21 therefore misses an allowed formal support entirely. These
abstract supports need not occur for actual Mersenne inputs.

## Cost and checks

The [one-year selection](grid_inspector_mersenne_budget.md) has
modeled probability 0.500000124861 before accounting for false
passes. Charge every composite false pass as a schedule failure,
and reserve the two Lucas–Lehmer runs for the first true hit.
Subtracting the union bounds for 2,032,620 candidates gives
**0.50000008514** for independent weights or **0.50000009943**
for the smaller random input, rounded down. Both forecasts assume
complete evaluations in 13.28 seconds each, with setup and other
overhead inside the stated slack.

The replay checked all 16,384 even supports containing class zero
among 16 classes. The weight bound was exact 250 times. All 27
leading-block examples isolated the predicted single monomial.
The compressed substitution matched 1,024 direct products with
indices up to 125,000,027. At each odd exponent from 9 through 19,
two resolutions agreed between the streamed sum and explicit moments,
and with both FLINT and Lucas–Lehmer. The smaller controls use
\(1+\lfloor p/2\rfloor\) as a conservative support cap and the
general dyadic depth for composite p and p = 11.

At p = 19 direct streaming with \(h=5\) took 355 ms, against
1.26 microseconds in a separate [Lucas replay](grid_inspector_mersenne_rowmoment.py).
The deeper control with \(h=13\) took 2.45 seconds. The entire
replay used 4.71 CPU seconds on one low-priority thread. The direct loop at the
inspector exponent has \(2^{334424398}-1\) iterations.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_inspector_mersenne_neighbors.py
~~~
