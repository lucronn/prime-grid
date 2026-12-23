# How small can a reusable quantum Lucas register be?

Suppose we encode a residue \(x\) before learning which operation
to apply to it. The decoder gets one copy of the message, chooses
one allowed transformation of \(x\) and answers one yes/no Lucas
question. Require error at most \(1/3\) on **every** input and
transformation. Count all input-dependent information, including
classical bits. Assume no prior shared entanglement and no further
access to \(x\). We allow arbitrary computation at both ends.

| Prime input if present | Dense binary width | Arbitrary additive shift | Power-of-two multiplier |
| --- | ---: | ---: | ---: |
| [Riesel block](proof.md) | 332,192,839 | ≥332,192,833 | ≥12,295,012 |
| \(2^{337223773}-1\) | 337,223,773 | ≥337,223,767 | ≥12,481,216 |

Entries in the last two columns are separate lower bounds in qubits.
The multipliers implement cyclic bit rotations for the Mersenne
modulus and modular doublings in the Riesel case. Either bound is
conditional on the input modulus being prime. A register designed to
work on every candidate must also work on a winning input.

This leaves open a calculation specialized to the known seed 4,
encoding only the index of a candidate, or a different primality
algorithm. The worst-case accuracy requirement matters. For a
uniform random seed, a constant negative answer is already correct
about three quarters of the time.

## A two-character description of the output

Fix a prime \(p\equiv7\bmod8\). Write \(C_j(x)=z^j+z^{-j}\)
for \(z+z^{-1}=x\), and let \(\chi\) be the quadratic character
of \(\mathbf F_p\), zero at zero. Define
\[
 f(x)=[C_{(p+1)/4}(x)=0].
\]
Then
\[
 f(x)=1\quad\Longleftrightarrow\quad
 \chi(x-2)=1,\qquad\chi(x+2)=-1.
\]

Indeed the zero condition is \(z^{(p+1)/2}=-1\), so its order
contains the entire 2-part of \(p+1\). Split roots have orders
dividing \(p-1\), which has 2-part only 2. The repeated roots at
\(x=\pm2\) fail too. In the nonsplit case \(z^p=z^{-1}\), and
\((z+1)^2/z=x+2\) gives
\[
 \chi(x+2)=(z+1)^{p-1}z^{-(p-1)/2}=z^{-(p+1)/2}.
\]
The discriminant \((x-2)(x+2)\) is nonsquare precisely when the
two nonzero signs disagree. This proves the characterization.
The cyclic norm-one group has \(p+1\) elements, half of them with
the required power. Pairing each with its inverse gives
\((p+1)/4\) accepted traces.

Primality is essential. For \(2047=23\cdot89\), the analogous
Jacobi signs at 4 have the expected values, yet the actual
\(C_{512}(4)\) is **1736** modulo 2047. The sign formula cannot
supply the decision on unknown candidates by itself.

## Allowing a later addition

Let \(s\) qubits encode \(x\) as a density matrix \(\rho_x\)
of dimension \(d=2^s\). For each choice of \(y\) let \(M_y\)
be the output observable with eigenvalues in \([-1,1]\), positive
for a yes answer to \(f(x+y)\). Set
\[
 W_{yx}=\chi(x+y-2)-\chi(x+y+2).
\]
Its nonzero entries have the sign of \(2f(x+y)-1\), including at
the repeated roots. Each row has absolute sum \(p+1\). Indeed the
positive entries contribute \(2(p+1)/4\), and the row sum is zero.

The matrix \(A_{yx}=\chi(x+y)\) satisfies \(AA^*=pI-J\), where
\(J\) is all ones. For distinct rows, the quotient of their two
linear forms runs once over the field except 1 when the denominator
is nonzero. This gives inner product \(-1\). Since \(W\) is a
difference of two row permutations of \(A\), its operator norm is
at most \(2\sqrt p\). Cauchy–Schwarz on matrix entries now gives
\[
 \frac{p(p+1)}3
 \le \sum_{y,x}W_{yx}\operatorname{Tr}(M_y\rho_x)
 \le 2\sqrt p\sqrt{\sum_y\operatorname{Tr}M_y^2}
              \sqrt{\sum_x\operatorname{Tr}\rho_x^2}
 \le 2p\sqrt{pd}.
\]
Thus \(d\ge(p+1)^2/(36p)\). With \(2^h\le p<2^{h+1}\) this
forces \(s>h-\log_2 36\).

## Allowing only later multiplication by a power of two

Let \(L\) be even and \(2^{L-1}<p-1\). Ask for any one bit
\(f(2^j x)\), \(0\le j<L\). The \(2L\) linear forms
\(2^jx\pm2\) have distinct roots, since no positive power
\(2^i\) with \(i<L\) equals \(1\) or \(-1\) modulo \(p\).
Take \(x\) uniform outside the roots. For each nonempty subset of
the \(2L\) signs, the product is the character of a squarefree
polynomial with at most \(2L\) roots. The Weil bound for multiplicative
character sums, followed by deleting at most \(2L\) terms, bounds
its absolute mean by
\[
 \delta=\frac{(2L-1)\sqrt p+2L}{p-2L}\le\frac{8L}{\sqrt p}
 \qquad(4L\le p).
\]
For a squarefree product \(P\) of \(d\) linear factors the complete
sum is the number of affine points of \(y^2=P(x)\) minus \(p\).
The smooth projective model has genus \(\lfloor(d-1)/2\rfloor\)
and one point at infinity for odd \(d\), zero or two rational
points there for even \(d\). The Hasse–Weil bound therefore gives
an absolute sum at most \((d-1)\sqrt p\) in either case.

Let \(P\) be the probability distribution of the \(M=4^L\)
sign words. The nonconstant Walsh coefficients are these means.
Parseval gives \(\sum_v(P(v)-1/M)^2\le\delta^2\), hence at most
\(16^L\delta^2\) words are missing. Every missing binary output
word of weight \(L/2\) requires \(3^{L/2}\) missing sign words.
Indeed only one sign pair gives a one while three give zero.
Since \(\binom L{L/2}\ge2^L/(L+1)\), at least half the balanced
output words occur whenever
\[
 128(L+1)L^2(8/\sqrt3)^L<2^h.
\]
For both sizes the [calculation](fingerprint.py) uses the largest
even \(L\) below \((h-96)/(3-\frac12\log_2 3)\). This is
150,482,410 for the Riesel block and 152,761,408 for the Mersenne
candidate. The omitted prefactor fits below \(2^{96}\).

Choose a uniform random word \(Y\) among the attained balanced
outputs and one representative seed for each word. Its encoded
message \(Q\) obeys
\[
 s\ge I(Y;Q)
   \ge H(Y)-\sum_j H(Y_j\mid Q)
   \ge L(1-h_2(1/3))-1-\log_2(L+1).
\]
The first inequality is the Holevo bound. Strong subadditivity
gives the second even though the output bits are correlated.
Measuring to recover bit \(j\) and applying binary Fano gives
\(H(Y_j\mid Q)\le h_2(1/3)\), with \(h_2\) the binary entropy.
Each inequality uses only one requested readout per copy.
[Quantum random access codes](https://arxiv.org/abs/quant-ph/9904093)

## Checks

Enumerating squares and separately computing Lucas polynomials agreed
on **95,010 traces across 46 primes**. For 22 sets of multipliers
the code checked the Walsh spectrum, the deleted-root count, Parseval
and the balanced-word bound directly. For \(p=65519\) and \(L=6\)
all 4,096 sign words and all 20 balanced outputs occurred. Arb intervals
give the integer resource bounds. [Recorded results](fingerprint.json)

    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B fingerprint.py
