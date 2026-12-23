# Counting packed primes with a quadratic coefficient

For any selection of [packed candidates](grid_axis_packed.md), the
negative quadratic coefficient of a normalized determinant product
is the exact prime count over a 24-bit field. The coefficient still
needs an efficient evaluator. The direct orbit walk took **49.35 times
as long** as individual Euler tests on 43 small labels. Jumping to a
shared exponent saves **14 of 340,589,466 squarings** by removing a
repeated factor in the original exponent. [Replay](grid_axis_mark.py)

## One entry reads the prime bit

Write \(Q=2^k,\ h=(Ft_j)^2,\ n=1+Qh,\ a=3^{Q/2}\bmod n\).
Here h is odd, \(n=5\bmod12\), and the
[proper-divisor check](grid_axis_packed.md#a-shared-check-that-excludes-proper-divisors-of-one-residue)
rules out any proper divisor greater than one congruent to one modulo Q.

* At a prime n, three is a quadratic nonresidue, so \(a^h=-1\bmod n\).
  Thus a has order \(2d\) for odd \(d\mid h\) and \(a^d=-1\bmod n\).
* At a composite n, each prime divisor p has \(v_2(p-1)<k\).
  The order of three modulo any \(p^e\mid n\) divides \(p^{e-1}(p-1)\).
  Raising three to \(Q/2\) removes every factor of two from its order.
  By the Chinese remainder theorem a has odd order d modulo n.

Let \(T e_x=e_{ax\bmod n}\) on the nonzero residues and \(A=I+T^2\).
In both cases \(T^2\) has odd order d. Over any field of odd
characteristic,
\[
                  2 A^{-1}=\sum_{i=0}^{d-1}(-1)^iT^{2i}.
\]
Multiplication by \(I+T^2\) verifies the identity. Put
\(c=2e_{-1}^{\mathsf T} A^{-1}e_a\). The entry asks when
\(a^{2i+1}=-1\bmod n\). At a composite it never happens. At a prime
it happens exactly once in the sum, at \(i=(d-1)/2\). Hence
\[
 c=\begin{cases}(-1)^{(d-1)/2}&n\text{ prime},\\
                 0&n\text{ composite}.\end{cases}
\]
A sequential walk can stop at the first visit to either sign. The
first visit is at position \((d+1)/2\), counting a as position one.

## Eliminating the signs across a selection

Take a disjoint block for each selected label, so the construction
also permits shared divisors. Use the field of order \(2^{24}-3\),
verified prime in the replay. Let A now denote the block diagonal
matrix of the \(A_j\). For integer weights \(w_j\) put
\[
 B=\bigoplus_j 2w_j e_{a_j}e_{-1}^{\mathsf T},
 \qquad D(z)=\frac{\det(A+zB)}{\det A}.
\]
The rank-one determinant identity on each block gives
\[
 D(z)=\prod_j(1+c_j w_j z),\qquad
 D(z)D(-z)=\prod_{n_j\ {\rm prime}}(1-w_j^2 z^2).
\]
Consequently, for \(D(z)=1+b_1z+b_2z^2+\cdots\),
\[
        -[z^2]D(z)D(-z)=b_1^2-2b_2=\sum_{n_j\ {\rm prime}}w_j^2.
\]
All weights one give the exact count since \(2^{23}<2^{24}-3\).
Weights j and \(j+1\) additionally recover the sum of squares and
the sum of prime indices in the field by subtraction and division
by two. For two hits with index sum s and sum of squares t, their
indices are the two roots of \(X^2-sX+(s^2-t)/2\). The indices are
distinct residues, so this locates both. For larger counts, repeated
subset counts suffice to isolate one candidate for the
[individual proof](grid_axis_packed.md#common-power-and-readout).

## Cost of the first visit

Even one block has more than \(2^{332192810}\) basis elements.
A walk stores just a few residues, but the d governing its length
can be large. For a fixed **prime** n, replace three by a uniformly
sampled quadratic nonresidue b. In the cyclic group of order Qh,
\(b^{Q/2}=-u\) with u uniform on the subgroup of odd order h.
Indeed, writing b as an odd power of a generator, reducing that
exponent modulo h gives each residue equally often, and \(Q/2\)
is invertible modulo h.

The ith probe with zero-based i succeeds when \(u^{2i+1}=1\).
There are \(\gcd(2i+1,h)\le 2i+1\) such elements. A union bound for
the first L probes gives
\[
 \Pr(\text{first visit by } L)\le
       \frac{1}{h}\sum_{i=0}^{L-1}(2i+1)=\frac{L^2}{h}.
\]
The packed endpoints give \(h\ge2^{332192810-114371854}
=2^{217820956}\). Even \(10^{18}\) probes per second for 365 days
gives \(L<2^{85}\), hence probability **below \(2^{-217820786}\)**.
This bound concerns the random choice of base at a fixed prime.
The fixed base three is checked separately below.

## A shorter shared jump

For any common multiple E of all the \((n_j-1)/2\) with odd quotients,
a prime label divides \(3^E+1\). Conversely, a prime dividing both
\(3^E+1\) and a label must be one modulo Q by the order of three,
so the proper-divisor check forces equality with that label. This
preserves the [exact prime-product gcd](grid_axis_packed.md#common-power-and-readout).

Write B for the off multiplier in the packed construction and \(A_i\)
for its on multipliers. For each prime separately, maximizing its
valuation in \(t_j\) amounts to choosing the larger valuation at
every bit. Therefore the smallest common multiple on the entire grid is
\[
 E_*=\frac Q2\left(F\prod_{i=0}^{22}\operatorname{lcm}(B,A_i)\right)^2
     =\operatorname{lcm}_j\frac{n_j-1}{2}.
\]
Every quotient is odd. Of the 23 values \(\gcd(B,A_i)\), only \(i=2\)
gives a value greater than one, namely 127. The earlier exponent
\((Q/2)(F t_0t_{2^{23}-1})^2\) thus equals \(127^2 E_*\).
The two endpoint multipliers themselves have gcd 127, so their LCM
already equals the LCM over the whole grid. Both endpoints remain
after the [514 exclusions](grid_axis_window.md#new-screening-records).
The minimum under this common-multiple requirement is the same
on the survivors. The measured exponent width falls from 340,589,467
to 340,589,453 bits. The savings concern binary squarings. A shortcut
exploiting specific orders of three could change the requirement.

## Checks

* On 43 labels through 80,000 passing the reduced proper-divisor
  check, the inverse entries gave 1 negative, 28 zeros and 14
  positives. Their squares matched all 15 FLINT primes and all 28
  composites. The maximum was 2,113 visits. Across 40 repetitions,
  the Python walk averaged 0.56995 ms per batch and the individual
  Euler tests 0.01155 ms.
* For labels \(17,65,257,401\), a literal 736-dimensional matrix
  gave negative quadratic coefficients 3, 26 and 45 with weights
  all one, \((1,2,3,4)\) and \((2,3,4,5)\). Interpolation from
  five evaluations checked the complete determinant product against
  FLINT decisions. On all 4,096 subsets of six primes and six
  composites, updating just the two low coefficients gave the exact count.
* On 60 reduced grids with shared multiplier factors, direct LCMs
  agreed with \(E_*\). Both exponents returned the same products of
  the 45 prime occurrences among 960 labels.

For the fixed base three, the [elliptic controls](grid_axis_elliptic.md)
and a new exponent range give the following first-visit lengths.
Each row uses 16 choices per s with \(k=2s\). At each verified prime,
the replay starts with \(d=h\) and removes known prime factors p
while \(a^{d/p}=-1\). Checking every remaining p certifies minimality
because the desired d divides h and all quotients are odd.

| s | Labels | Primes | Visit count bits, min / median / max | \(d=h\) | Max bits lost from h to d | Negative entries |
|---|---:|---:|---:|---:|---:|---:|
| 80–128 | 784 | 27 | 265 / 285 / 301 | 14 | 17 | 3 |
| 129–256 | 2,048 | 38 | 268 / 289 / 299 | 17 | 16 | 3 |

The complete replay used 9.30 CPU seconds after imports on one
low-priority thread. The prize-size count remains unknown.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_axis_mark.py
~~~
