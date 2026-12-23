# An address from two weighted Euler factors

## Protocol · 2026-12-19

Keep the ten disjoint arms and the ordinary first-odd
stop of the [shared progression](prime_norm_half_lottery.md).
Replace the adaptive descent by one field coefficient
at the winning endpoint. Keep the denominator binary.
Predict that two independent unary weights, using only
their exponents modulo \(P^2\) for \(P=2^{23}-1\),
give an injective slot tag on every singleton. Require
the same net floors at ten and seventeen origin bits,
even crediting zero recovery on every odd count above
one. Count repeated terms, slope entropy, weight
preparation, decoding, proof and independent replay.

* Take slope multiplier \(\Delta\equiv1\bmod P\).
  Verify the support of the second progression step,
  the finite slope error, the origin margin and the
  order of the polynomial variable in degree 23.
  Test both ends of each arm with reduced arithmetic
  at the physical field size. Check omission of the
  chosen origin from the phase and a slope sharing a
  factor with the field order. Verify the singleton
  slack for every possible count by a polynomial
  inequality, and exhaust masks of widths four, two
  and one to check first-odd stopping.
* In degree three exhaust the carry identity at
  every residue modulo \(7^2\) on both sides.
  For \(N_j=127+672(a+j\Delta)\) use slopes
  \(1,8,15\), all \(0\le a<3\Delta\), three arms
  of widths four, two and one, stride eight in
  parent slots and two disjoint origins per arm.
  Compare all weighted prefixes against independent
  positive norm counts. Check proposals and composite
  marks against FLINT. Require counterexamples to
  dropping the carry and to treating every odd count
  as a singleton. Reject the identity on any mismatch.
  These finite controls check arithmetic, with the
  large-label probabilities supplied by the theorem.

## A second coefficient at the first odd root

The ten ordinary roots and **one 23-bit field coefficient**
at the first odd root suffice for the same conditional net
floors as the parity descent, above **.50365900** at ten
bits per origin and **.51135841** at seventeen bits.
Every read uses the same binary geometric denominator.
Two fixed functions of unary exponents modulo
\((2^{23}-1)^2\) supply the field weights. This removes
the adaptive descendants. The weighted read itself
still needs an affordable evaluator.

### Slope alignment and supply

Take the [disjoint design](prime_norm_half_lottery.md)
with \(H=332192840=2k,\ X=2^H,\ K=2^{k+400}\),
\(R=2^t,\ M=16R,\ W=M2^{22}\), \(t=10,17\).
Use the same \(A=A_0+ma\), uniform \(0\le a<K\),
and \(m=2^{d+1}W_0\), where \(W_0\) is the odd
primorial through \(2^{25}\). Keep residue two at
five, three at seven and one at all other odd wheel
primes. Use the following change only to the slope.
\[
\begin{aligned}
 P&=2^{23}-1=47\cdot178481,\qquad
 T=\frac{255X}{256Wm},\\
 \Delta_0&=1+P\left\lfloor\frac{T-1}{P}\right\rfloor,\qquad
 J'=\frac{K}{2^{23}W},\\
 \Delta&=\Delta_0+P b,\quad 0\le b<J',\qquad
 s=m\Delta,\qquad S=Ms .
\end{aligned}
\]
The slope word is independent uniform. Both prime
factors of \(P\) occur exactly once in \(W_0/3\).
Thus for \(h=s/24\) and \(g=S/24\)
\[
 h=2^{d-2}(W_0/3)\Delta,\quad P\mid h,\quad
 \gcd(g/P,P)=1.
\]
The change fixes a single residue of the multiplier.
Taking an unrestricted multiplier divisible by 47
would make slot zero and slot 178481 indistinguishable
by this code. Merely throwing away those draws would
also require a new probability calculation.

The new slope origin is below the old real target by
less than \(mP\) in label units. We have
\(WPJ'<K,\ mK/X<2^{-56}\) and
\(WmP/X<2^{-400}\). Every parent label is still
in \((X/2^{27},511X/512)\). Also
\(S>(255/256)X/2^{22}-MmP\) and \(A<X/2^{26}\).
Since the largest chosen residue is below \(10R\),
every \(A+r_i s\) is positive and below \(S\).

For two parent indices \(j<j'\), freeze
\(a+j\Delta\). The possible slope words form
an interval, and fewer than \(2K\) first indices
occur. The second step \(mP(j'-j)\) has exactly
the prime support of \(m(j'-j)\). Its size is
below \(2^{k-390}\), so the endpoints and the
two-endpoint count error \(2^{k+29}\) of the
[GRH argument](prime_norm_prefix.md) still apply.
The second additive error is at most
\(2^{k+30}/J'\le 2^{-304}\). Together with the
fixed-slope single error this fits the original
relative slack \(2^{-180}\). In one column the
gap is \(M\) times a positive integer below
\(2^{22}\). In the whole parent the gap is below
\(2^{43}\), adding at most one prime above the
wheel. This proves the original moment bounds,
with pairs averaged over the new slope law. The
unchanged fixed-slope count supplies more than
\(2^{k+377}\) eligible prime anchors per position
after the distance guard, assuming Dirichlet GRH
and zero prior exclusions.

### A unary carry rule

In \(\mathbb F_{2^{23}}\) let \(\beta\) be the
variable modulo \(T^{23}+T^5+1\). The
[field implementation](theta_decode.py) checks
irreducibility and the two proper-order tests
for a generator. Define
\[
 \xi=\beta^{(g/P)^{-1}\bmod P},\qquad
 c=(A-7)/24\bmod P=6291455.
\]
The residue is fixed since \(A=1\bmod P\),
so \(4c=-1\bmod P\). The generator adjustment
also stays fixed for a chosen \(t\) because
\(\Delta=1\bmod P\). Write
\[
 e_i=\frac{A+r_i s-7}{24},\qquad
 b_i=2^{23-i},\qquad I_i=e_i+(b_i-1)g .
\]
All exponents \(e_i+jg\) have residue \(c\).
The origin phase below uses the **whole** \(e_i\),
including \(r_i h\).

Use the two unary factors of
\(E(q)^7=E(q^4)E(q)^3\) in characteristic two.
Euler and Jacobi give exponents
\(a_u=2u(3u-1)\) for \(u\in\mathbb Z\) and
\(b_v=v(v+1)/2\) for \(v\ge0\), respectively.
Weight the factors separately as
\[
 F(q)=\sum_u \xi^{\lfloor(a_u+P-1-c)/P\rfloor}q^{a_u},
 \qquad
 G(q)=\sum_v \xi^{\lfloor b_v/P\rfloor}q^{b_v}.
\]
For any \(a+b=c\bmod P\), the carry from adding
the reduced residues of \(a,b\) occurs precisely
when \(a\bmod P>c\). Hence
\[
 \left\lfloor\frac{a+P-1-c}{P}\right\rfloor+
 \left\lfloor\frac bP\right\rfloor
 =\left\lfloor\frac{a+b}{P}\right\rfloor .
\]
Every representation of a given contributing
degree therefore has the very same weight. Its
ordinary parity survives, including cancellation
between different signed parameters.

Let \(f(N)\) denote the ordinary positive norm
parity. Since \(0\le e_i<g\), the requested field
coefficient is exactly
\[
 [q^{I_i}]\frac{F(q)G(q)}{1+q^g}
  =\xi^{\lfloor e_i/P\rfloor}
    \sum_{j=0}^{b_i-1} f(A+r_i s+jS)\,\beta^j .
\]
The same formula works for any shorter prefix
with its own endpoint. At a singleton the code
is unique since \(b_i\le2^{22}<P\). Scan the
codes starting at \(\xi^{\lfloor e_i/P\rfloor}\)
and multiplying by \(\beta\) at each step. This is
a binary shift and a conditional reduction by the
field polynomial. Reject a missing code. A matching
code proposes exactly one integer for deterministic
proof and independent replay.

Only the residues of the unary exponents modulo
\(P^2\) matter for the weights, and even
\(P^2+P<2^{46}\). Compute them directly by modular
arithmetic, using a widened intermediate for a
product or consecutive quadratic differences.
Division by two in the triangular exponent uses
the inverse of two modulo \(P^2\). Twenty-three
successive binary powers of \(\xi\) suffice for
on-demand evaluation. There is no \(P^2\)-entry
phase table and no need to build a reverse-address
table. Computing the large wheel residue for
\(g/P\bmod P\), the actual origin phase and all
weight operations remains chargeable.

The [previous geometric tags](prime_norm_half_tags.md)
put the phase on the slot series. In fact the same
field response follows by expanding
\(\xi^{\lfloor e_i/P\rfloor}\beta^{b_i-1}
 E(q)^7/(1+\beta^{-1}q^g)\) at \(I_i\).
The new factorization puts it entirely on the
two unary inputs and preserves the original
binary denominator. The [earlier winding construction](prime_moment_row.md)
uses a cyclic binary quotient and several field
moments. Here the small modulus controls weights
only. The degree match is still an ordinary
integer equality. The [short-modulus control](prime_cache_edges.md)
illustrates the false matches that can enter if
one replaces this equality by a coordinate hash.

### Why the first odd stop still works

Read the ordinary root parities in order, stop
on the first odd one and query the field only
there. Consider true prime flags first. Let
\(p_i\) be the conditional probability of odd
count at arm \(i\) given the entire progression,
and \(d_i\) the conditional probability of an
odd count of at least three. At every integer
count \(z\ge0\),
\[
 [z\text{ odd}]\ge
 z(2-z)+4[z\text{ odd and }z\ge3].
\]
There is equality at \(0,1,2,3\), and the
quadratic decreases thereafter. Thus
\(E p_i\ge a_i+4E d_i\) in the notation of the
[grouped error bound](prime_norm_half_lottery.md).
The proof of its equation (4) uses \(a_i\) only
for this linear lower term. All other bounds
continue to use \(p_i\le T_i\), the conditional
mean count in the available columns.

Consequently the probability of reaching any
odd root gains \(4\sum_i\alpha_i E d_i\) over
that lower bound, where
\(\alpha_i=\prod_{j>i}(1-b_j U/L)\),
\(U=.2811038975,\ L=2^{21}\).
The probability of stopping on an odd count
above one is at most \(\sum_i E d_i\). The
smallest \(\alpha_i\) exceeds .53558879.
This covers all such failures even if every one
returns a spurious or missing code. Deduct once
the ordinary composite allowance on all 8,380,416
positions, .002002 execution loss and \(2^{-60}\)
proof-distance loss. The two stated floors follow.
No success credit uses a toy count distribution.

### Cost and controls

The fully packed input uses 41,524,211 bytes
at ten origin bits and 41,524,218 at seventeen.
On a success path at arm \(i\) the two types of
coefficients visit \(\sum_{j\le i} b_j+b_i=2^{23}\)
slot terms. All-even failure takes ten binary
reads. A stop at arm ten takes ten binary reads
and a 23-bit field result, up to **33 reply bits**.
The scan uses at most \(2^{22}\) shifts.

Allow 16–80 seconds for input, 10,800 for setup
and bookkeeping, 75 reserve days and the
[primary and signed replay](prime_cube_compact.md)
each at 546,863,877 squares and 761,534,917 linear
steps priced at .0066899224 and zero to .001 T4
seconds, respectively. At .001 seconds per
visited term the remaining annual allowance is
**16,196,707–17,719,841 seconds**. Charging the
weighted terms at 23 times that rate gives at
most 100,663,296 scalar term charges and leaves
**16,104,433–17,627,566 seconds**. These allowances
must cover all remaining generation, norm
acquisition, field arithmetic, decoding, traffic
and retries. The second rate is a sensitivity
calculation. No production reader has been timed.

Run [the replay](prime_norm_half_lottery_tag.py)
with the [single-thread command](prime_norm_half_mix.md)
using this script name. The physical-field panel
used scaled arithmetic inputs and checked 320
products, including both ends of every arm and
origin range. Omitting the chosen offset changed
76 endpoint tags. Both bad slopes aliased the
predicted pair. The toy checks covered 2,401
carry cases and 1,008 prefixes. Dropping the
carry changed 376 prefixes. On 576 paths all
365 first-odd singletons decoded, 112 odd
nonsingletons failed and 99 paths ended all
even. FLINT verified 323 proposals and rejected
42. The independent 128 arbitrary-mask stops
included 32 unrecovered odd cases. One timed
run used .23 M4 CPU seconds, .28 wall seconds
and 34,062,336 bytes peak RSS. No production
label, GPU or cloud run.
