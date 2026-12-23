# Exact carries for the shifted Proth square

The [carry routine](grid_affine_word_carry.hpp) replaces the signed wide
division in the [radix-64 square](grid_affine_word_radix64.md) with a
shared reciprocal and four simultaneous carry chains. It returns the
same lifted count and digits, including the sign of an exact half tie.
The inverse transform, parity and destination arrays must be disjoint.
The square's existing input limits apply.

## Exact one-step reduction

Let \(P=2^{64}-2^{32}+1\). The parity bit chooses a coefficient in
\((-P,P)\). Multiply it by 1 or 3 and add the incoming carry to get v.
At radix \(B=b2^\delta\), \(\delta\in\{0,1\}\), the original quotient is
\[
 q=\lfloor z/B\rfloor,\qquad z=v+B/2-[v>0].
\]
This rounds ties toward zero. From an incoming carry of magnitude below
\(2^{63}\) we have \(|v|<7\cdot 2^{63}\), so
\(|q|\le |v|/8+1/2<2^{63}\). The initial carry is zero. The edge
correction passes also satisfy the bound.

Set \(M=8\cdot 2^\delta\) and
\[
 C=\lfloor(2^{67}-1)/b\rfloor,\qquad
 x=\lfloor(v+B/2+M/2)/M\rfloor,\qquad q_0=\lfloor xC/2^{64}\rfloor .
\]
C fits an unsigned word even at b = 8. Compute it once by taking the
quotient and remainder of \(2^{64}-1\) by b, then appending three one
bits to the remainder. The bound on v and \(B<2^{21}\) imply
\(|x|<2^{63}\). Subtracting C from the unsigned high product when x is
negative gives the signed quotient estimate.

The exact real quotient \(z/B\) differs from \(xC/2^{64}\) by less
than one. Replacing \(2^{67}/b\) by C contributes at most
\(|x|/2^{64}<1/2\). Rounding \(v+B/2\) to M contributes at most
\(4/b\le1/2\). For \(v>0\), the extra \(1/B\) from the tie convention
increases the signed estimate error, but the reciprocal error is then
nonpositive. The upper bound in that case is \(4/b+1/B\le5/8\) and
the lower bound stays strictly above \(-1\).

Consequently \(q_0\) differs from q by at most one. If
\(y=z-Bq_0\), add \([y\ge B]-[y<0]\) to \(q_0\). The residual
\(v-Bq_0\) fits a signed 32-bit digit since its magnitude is at most
\(3B/2\). The low product word suffices even for a wide v.

## Reconciling four strips

Split a length-n vector into four consecutive strips of equal length.
Corresponding indices share their radix because \(4\mid s\) and
the shift schedule depends on \(-is\bmod n\). Start the strips with
zero carry and interleave their operations. The first strip has the
correct initial carry.

For each subsequent strip, advance the guessed and true carries from
zero and the corrected previous strip's outgoing carry, respectively.
Write the corrected digits until the two carries agree. Every remaining
digit and the stored outgoing carry are then exact by determinism. If
they never agree, use the fully recomputed outgoing carry. The final
negacyclic wrap follows the original stopping rule. The repair may visit
every digit in the last three strips. The replay exercises this case
with a signed unit carry propagating through an uninterrupted run of
half ties.

## Independent controls and timing

The [replay](grid_affine_word_carry.cpp) compares with signed 128-bit
division at every even base from 8 through 1,048,568. It checked
12,582,744 individual near-zero, large, positive and negative tie cases,
1,241,856 digits across complete chains, and 12 persistent-tie arrays.
The same controls passed Clang's undefined-behavior sanitizer.

These medians use nine single-core runs of 262,144 digits at base
913,408, with alternating execution order and synthetic signed
coefficients below \(2^{50}\) in magnitude. They measure the carry
stage only.

| Shift | Multiplier | Original ns/digit | New ns/digit | Ratio |
|---:|---:|---:|---:|---:|
| 32 | 1 | 10.441 | 1.945 | 5.37× |
| 32 | 3 | 10.715 | 1.949 | 5.50× |
| 131,072 | 1 | 10.529 | 1.953 | 5.39× |
| 131,072 | 3 | 10.464 | 1.945 | 5.38× |

~~~sh
rtk proxy nice -n 19 clang++ -O3 -std=c++17 -Wall -Wextra -Werror -Wno-unused-function grid_affine_word_carry.cpp -o /tmp/grid_affine_word_carry
rtk proxy nice -n 19 /tmp/grid_affine_word_carry
~~~
