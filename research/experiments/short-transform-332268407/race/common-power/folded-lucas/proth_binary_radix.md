# One arithmetic base for 11,665,336 candidate primes

All these candidates share a 166,096,440-bit radix and a 332,192,877-bit
exponent. Each exceeds 100 million decimal digits and passes trial
division through ten million. A single Gaussian modular power returned
all six quotient digits in a scaled check, isolating the one prime.
The [size bound](#size-of-a-shared-state) rules out the dense versions
of this approach for a one-year search.

[Enumeration](proth_binary_radix.cpp) · [Independent counter](proth_binary_radix_check.cpp)
· [Replay and shared arithmetic](proth_binary_radix.py)

## Construction

Keep the [original CRT representative](proth_binary_phase.md).
Set \(N=10^7,\ m=125000000,\ k=41096440\). Let \(L_N\) be the lcm
of odd positive integers through \(N\). Choose the least odd \(x\ge 2^k\)
for which \(32045L_N^2\) divides \(W=1+2^{m-2}x\). Define
\[
 M=2W-1,\qquad E=W(W-1)=(M^2-1)/4,\qquad F=2^E+1 .
\]
Take positive odd \(s<S=200000000\) with \(A=1+4s^2\mid L_N\).
Use the subset where every prime dividing \(s\) is at most \(N\).
Then
\[
 n_s=1+\frac{4E}{A}=\frac{M^2+4s^2}{A}.
\]
This gives distinct integers since \(A\) increases strictly. Each \(W/A\)
is divisible by \(L_N\), making each \(n_s\) one modulo all primes
through \(N\). Also \(M\) is coprime to \(s\) because every prime
dividing \(s\) divides \(W\). Thus \(M\) is a unit modulo \(n_s\).

The spacing between odd solutions for \(x\) is below \(2^{40000016}\).
In particular \(2^k\le x<2^k(1+2^{-1000000})\). This gives the
stated bit lengths and \(2^{332192878}<M^2<2^{332192880}\).
Using \(A<2^{58}\) gives
\[
              2^{332192820}<n_s<2^{332192882}.
\]
The decimal lengths are between 100,000,004 and 100,000,022 inclusive.

The [binary phase proof](proth_binary_phase.md) uses \(u=R=1\)
here. Its quartic argument applies because \(A\equiv5\bmod8\),
\(s\) and \(W/A\) are odd, and \(n_s=(2W/A-1)^2+16(sW/A)^2\).
The order argument needs \(2x<2^{m-1}\), \(x^2+A<2^{m-1}\) and
\(\gcd(A,2x)=1\), all of which hold. Hence \(n_s\mid F\) at a prime
and \(\gcd(n_s,F)=1\) at a composite. The individual proof remains
\(2^{(n_s-1)/4}\equiv-1\bmod n_s\). The common exponent drops
1,633,006 bits compared with the earlier \(R^2\) construction.

## Two exact sieves

Write \(s=2j+1\). For a prime \(p\equiv1\bmod4\), find \(r^2=-1\bmod p\),
lift to each \(p^e\le N\), and multiply the accumulator at
\(4j+2\equiv\pm r\bmod p^e\) by \(p\). This constructs exactly
\(\gcd(A,L_N)\), since inert primes cannot divide \(A\). For \(s\)
use multiples of every odd prime power through \(S\) with prime at most
\(N\), obtaining its full \(N\)-smooth part. Two equality tests suffice.
The second implementation divides at roots modulo \(p\), stopping at
the allowed multiplicity. It tests \(s\) independently by removing
primes through \(\sqrt S\) and checking the residual.

| Selection | Count | Sum of \(s\) | Six-millionth \(s\) | Last \(s\) |
|---|---:|---:|---:|---:|
| \(A\mid L_N\) | 14,133,865 | 1,239,330,960,667,161 | 66,743,267 | 199,999,973 |
| Also \(s\) smooth | 11,665,336 | 976,461,670,186,450 | 79,305,961 | 199,999,973 |

The multiplication run used 1.33 CPU seconds and the independent
division run about 0.9. The digest of the smooth list as little-endian
four-byte words is

    8ee064a593836bbee0c68e9a172eb03ea85f32e317327bb66c0440b6171c7b42

For primes \(p>N\), both \(A\) and \(s\) are units. Hence only split
primes can divide \(n_s\), with two forbidden residues
\(M\equiv\pm2is\bmod p\) where \(i^2=-1\). Distinct labels have
coinciding pairs only if \(p\mid s-t\) or \(p\mid s+t\), each possible
for at most one such prime since \(2S<N^2\). This preserves the
[shared-residue model](proth_binary_density.md). Under its assumed
rate \(1.20\cdot10^{-7}\), six million labels give a conditional lower
bound 0.51324739 for at least one prime. Charging the
[64-bit screen](proth_binary_aligned.md) error 0.00042183216 leaves
over 51.28% for at least one prime and no false passes. The density
at this fixed \(x\) is unverified.

## Sharing the whole power

For each label define \(d=2s,\ v=(M+1)/A\) and the Gaussian integer
\[
       \pi_s=(M+di)/(1-di)=(v-1)+dvi,\qquad |\pi_s|^2=n_s.
\]
The ring map \(\phi_s\) sending \(i\) to \(d/M\bmod n_s\) is valid
because \(d^2\equiv-M^2\bmod n_s\). It kills \(\pi_s\), since
\(1-di\) has invertible norm \(A\) and \(M+di\) maps to zero.
Compute \(a+bi=2^E\bmod\prod_s\pi_s\) by Gaussian squaring and
rounding both quotient coordinates to the nearest integers. Then
\(r_s=[a+bd/M]_{n_s}\) gives every canonical remainder. For
\(q\nmid n_s\), the [quotient digit](proth_binary_aligned.md) is
\[
 \lfloor2^E/n_s\rfloor\bmod q=[(2^E-r_s)n_s^{-1}]_q.
\]
Thus a single chain suffices mathematically. With \(N=61,\ m=400,\ k=187\),
the six labels \(1,3,9,15,25,121\) used one 6,980-bit modulus norm
and a 1,171-bit exponent. All six digits matched independent powering
modulo \(qn_s\). Only \(s=15\) passed, also verified by FLINT.

## Size of a shared state

Take any six million smooth labels and write \(L=\operatorname{lcm}_s n_s\).
If \(p\) divides two labels then \(p>N\) and \(p\mid(s-t)(s+t)\).
It cannot divide both factors, and \(p^2>2S\), so at most one label
can be divisible by \(p^2\). Sign the \(r_p\) labels divisible by \(p\)
so their signed \(s\)'s are congruent modulo \(p\). They are odd,
spaced at least \(2p\) in \([-S+1,S-1]\). Consequently
\(r_p-1\le\lfloor(S-1)/p\rfloor\le19\) when \(r_p\ge1\).
Using the [elementary lcm bound](proth_binary_phase.md) for the
product of primes up to each threshold gives
\[
 \log_2\frac{\prod n_s}{L}
 \le 2\sum_{j=1}^{19}\lfloor(S-1)/j\rfloor=1419095838 .
\]
Thus \(\log_2 L>1993155500904162\), over 249.14 TB in dense form.

Consider a chain with a shared rational Gaussian state \(a_j/b_j\)
at each squaring, reduced to coprime Gaussian integers. Its image
under every \(\phi_s\) must be the required residue, with unit
denominators. Cancellation preserves units. This includes representing
the state at each label by one rational function \(P_j(2s)/Q_j(2s)\):
specialize at \(iM\) before cancellation. Define
\[
 h_j=\log_2\max(|a_j|^2,|b_j|^2),\qquad H=\log_2 L-2.
\]
Since \(E=2^{m-2}xW\), the last \(m-2\) updates are pure squarings.
Use the \(m-3\) states with at least two of those squarings left.
If any label is prime then \(h_j\ge1\) throughout. A smaller height
would be zero with Gaussian units in numerator and denominator
(the residues are nonzero units), whose fourth power is one. This
contradicts the required final minus one.

For adjacent states the determinant
\(D=a_j^2 b_{j+1}-a_{j+1} b_j^2\) maps to zero for every label.
If \(D=0\), coprimality gives \(h_{j+1}=2h_j\). Otherwise \(L\)
divides \(D\bar D\) and the triangle inequality gives
\[
                     2h_j+h_{j+1}\ge H .
\]
Every 51 consecutive states have maximum height at least \(H/3\)
and sum at least \(H-2\). With exact doubling throughout the maximum
is at least \(2^{50}\) and the sum at least \(2^{51}-1\), sufficient
since \(\log_2 L<6000000\cdot332192882<2^{51}\).

For the sum when an inexact edge occurs, any prefix of \(k\) states
ending at height \(h\ge B\), \(0\le B\le H/2\), has sum at least
\((2-2^{1-k})B\). Induct from \(k=1\). If \(h\ge2B\) the last
state suffices. Otherwise the preceding height is at least
\((2B-h)/2\) in either type of edge, so apply induction at that
threshold and add \(h\). Now let the last inexact edge lead to
height \(h\) after \(k\) earlier states in the 51-state window.
If \(h>H\) the sum already suffices. Otherwise the previous height
is at least \((H-h)/2\). The total is at least
\[
 (1-2^{-k})(H-h)+(2^{51-k}-1)h
 \ge H-2+(2^{51}-H+1)2^{-k},
\]
using \(h\ge1\). This proves the claim.

## Consequences for compression

* A dense pair of Gaussian integers needs at least \(h_j\) bits
  when both coordinates of each are stored to a common width, up
  to a constant rounding allowance. Even allocating independent
  coordinate widths requires at least \(h_j/2-1\) bits.
* With real integer coefficients of magnitude below \(2^{166096441}\)
  and degree \(d\) for both polynomials, specialization at \(iM\)
  gives \(h_j<332192882(d+1)\) by a geometric sum. Thus at least one
  degree reaches 1,999,999 in each window, and the degree sum is at
  least 5,999,944. Writing even one dense polynomial per state with
  that fixed coefficient width costs at least half the summed heights.
* With real coefficients of magnitude below \(2^{64}\), one has
  \(h_j<128+332192880d\). If \(h_j\le332192748\), the coefficients
  of \(b_jP_j-a_jQ_j\) have magnitude below \(2^{65+h_j/2}\le
  2^{166096439}<M\). This polynomial vanishes at \(iM\). Reduction
  modulo \(iM\) followed by division by the variable repeatedly
  forces every coefficient to vanish. Thus the ratio is a ratio
  of two real integer coefficients and \(h_j<128\).
  An exact 22-state run starting in this small range would encounter
  a doubled height between 128 and 256, impossible. Starting above
  the gap yields a last height over \(2^{21}\cdot332192748>H/3\).
  An inexact edge also forces maximum at least \(H/3\). Thus even
  with 64-bit coefficients some degree reaches **1,999,999 every
  22 states**. This bounds degree, not the number of nonzero terms.

With \(\lfloor(m-3)/51\rfloor=2450980\) disjoint windows, the
fixed-width polynomial case alone needs over **9.67 years** at
\(10^{12}\) bytes/s if every state is written once. The corresponding
equal-coordinate Gaussian cost exceeds 19.35 years. At 320 GB/s the
two figures exceed 30.23 and 60.46 years. These estimates cover
dense per-step materialization on a successful batch. Sparse or
implicit states, skipped steps and computing only an aggregate
without simultaneous residues require different analysis.

The replay checks the inequalities on 385 Gaussian windows and 810
integer or rational windows. Independent evaluation would still
require 1,993,157,256,000,000 updates for six million labels, around
63.16 million full-scale updates per second for a year before proof
and verification. No end-to-end time saving has been demonstrated.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_binary_radix.py
~~~
