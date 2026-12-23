# Splitting the orientations and lifting the common point

The extra sieve through **33,947,648** certified **5,672 distinct
composites** among the [8,388,608 Gaussian labels](grid_gaussian_shared.md).
It left **8,382,936** unresolved. Splitting the 23 orientation bits
into groups of 12 and 11 allowed a short lookup at each trial prime.
The same calculation produced a divisor that rules out keeping small
Gaussian fractions through even 48 steps of the common recurrence.
[Replay](grid_gaussian_approx.py)

## Small-divisor search

Use \(K=15\cdot2^{71}\), signs \(\epsilon_j\) given by the bits of t,
and \(i^2=-1\). Write
\[
 \alpha_t=a_t+b_t i=(30+i)\prod_{j=0}^{22}(1+i\epsilon_jK2^j),
 \quad C=|\alpha_t|^2,\quad \pi_t=1+L\alpha_t,\quad
 N_t=|\pi_t|^2 ,
\]
where \(W=\prod_{5<p\le2^{25}}p,\ L=2^{117691511}W\).
For each of the 22,698 primes q between \(2^{25}\) and
\(2^{25}+3\cdot2^{17}\), the replay reduces W using grouped products.

For \(q=3\bmod4\), divisibility would require \(1+La_t=Lb_t=0\bmod q\)
and hence \(L^2 C=1\bmod q\). None passed. At the 11,372 other primes
the replay checks \(q\nmid C\) and takes a square root of minus one.
Let U be the low 12 factors of the signed product and V the upper 11.
For that square root the condition is
\[
 U=-\frac{\bar V}{L(30+i)C_H},\qquad
 C_H=\prod_{j=12}^{22}(1+K^2 4^j).
\]
Here the bar negates i before evaluation. Reversing the 11 high
bits supplies \(\bar V\). To check the other square root, use the
same two tables with \(30-i\) and complement all 23 output bits.
Thus one sort of 4,096 low values and two sets of 2,048 targets
checks all orientations. At repeated keys the join takes the full
Cartesian product. Every hit is checked by direct substitution in
both the Gaussian and rational norms.

There were **5,677 hits at 4,473 trial primes**. The SHA-256 over
lexicographically sorted triples (q, root of minus one, t), each
component an unsigned 32-bit little-endian integer, was

~~~text
f877c8466e886c86f5f8d9e5533f7980bc914974a41ff4551e8fb2a7d1602130
~~~

An independent enumeration used the real and imaginary coordinates
and matched \(a_t=-(1+L^2 C)/(2L)\) at all 8,388,608 positions.

| Trial prime | All matching positions |
|---:|---|
| 33,554,509 | 4,864,090 and 4,896,061 and 7,577,252 |
| 33,554,593 | 2,951,799 |

The extension took 2.722 CPU seconds after preparing W. The two direct
enumerations took 0.04063 CPU seconds together. Per split prime the
lookup averaged about **85 times faster** than those two controls,
including the inert-prime checks in the lookup time. The reduction in
remaining primality tests is only 0.0676%.

## Can low-height fractions represent the common sequence?

Start on \(E:y^2=x^3-225x\) with \(P=(60,450)\), put
\(x=x([WC]P)/15\), and use the projective recurrence
\[
 R_0=(x^2-1:x^2+1),\qquad
 R_{j+1}=f(R_j),\qquad f(X:Z)=(Z^2:2X^2-Z^2).
\]
The [common point test](grid_gaussian_shared.md#computing-the-common-integer)
specifies projective arithmetic also when x is infinite.

Suppose a Gaussian rational fraction \(A_j:B_j\) represents the state
at all labels, by projective equality modulo each \(\pi_t\). Coordinates
must generate the unit ideal in the residue ring. Reduce the pair to
coprime Gaussian integers and put
\[
 h_j=\log_2\max(|A_j|,|B_j|).
\]
The second row also permits choosing the conjugate fraction separately
at each label and each step.

| Choices | Consecutive states | At least one \(h_j\) exceeds |
|---|---:|---:|
| One fraction | 48 | 433,322,124,537,985 |
| Fraction or conjugate | 47 | 216,661,062,268,992 |

### A nonconstant orbit on the actual grid

The prime \(q=33554593\) above divides \(\pi_{2951799}\) at
\(i=19115650\bmod q\). Direct affine addition verifies that
\([33565428]P=O\) there. Reducing WC modulo this period gives
\(x=22063707\), followed by the ratios
\[
 26321918,\quad27500515,\quad27500514,\quad6054078,\quad
 27500514,\quad6054078,\ldots .
\]
Let S consist of \(a+bi\bmod q\) for \(a^2+b^2\le32^2\). At each
of the four displayed ratios y the replay checks \(S\cap yS=\{0\}\).
Since S is closed under changing the sign of i in this enumeration,
even a conjugated representation requires \(h_j>5\) at every state.

### Forcing an exact transition

The [overlap bound](grid_gaussian_shared.md#how-much-modulus-sharing-is-possible)
gives \(\log_2\operatorname{lcm}_t N_t>D=2599932747227915\).
If two consecutive heights are at most H, form
\[
 \Delta=A_{j+1}(2A_j^2-B_j^2)-B_{j+1}B_j^2.
\]
Its norm is at most \(2^{6H+4}\). It vanishes modulo each
\(\pi_t\), so its norm is divisible by all \(N_t\). For \(6H+4<D\)
it must vanish as a Gaussian integer. With independent choices of
conjugation, use also the determinant with the second state conjugated.
Up to conjugating a determinant these two cover all four choices,
so the product of their norms is divisible by the lcm. For
\(12H+8<D\), at least one determinant is zero.

Either conclusion forces \(h_{j+1}\ge2h_j-1\). Indeed the unreduced
output coordinates have maximum magnitude at least
\(\max(|A_j|^2,|B_j|^2)\) by the triangle inequality. Their Gaussian
gcd divides 2 because the input pair is coprime. Conjugation preserves
height. After n exact transitions the height exceeds \(1+4\cdot2^n\).
Taking n equal to 47 or 46 contradicts the corresponding proposed
height cap throughout that block.

## Consequences for sparse expressions

Even if the fractional representation is given only as polynomial
expressions in the individual \(\alpha_t,\bar\alpha_t\), there is a
single specialization at every label:
\[
            \alpha_t=-1/L,\qquad \bar\alpha_t=-LC\pmod{\pi_t}.
\]
For Gaussian integer coefficients and exponents bounded respectively
by \(d_+,d_-\), clear denominators with \(L^{d_+}\). When each
coefficient sum in absolute value is at most \(2^h\), this gives
height at most
\[
 h+(d_++d_-)\log_2 L+d_-\log_2 C
 < h+166098388(d_++d_-)
\]
for positive total width. For \(h\le332192815\), at least one
state in the first row of the table therefore needs width
**2,608,826** or more. With independent conjugation of the specialized
fractions the bound is **1,304,412**. This addresses small-height
models of consecutive states. A formula that computes only the final
gcd, uses different functions of the individual signs, or represents
large heights implicitly could avoid the restriction.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_gaussian_approx.py
~~~
