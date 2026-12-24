# Dense check for the cubic transform

## Protocol · December 23, 2026

Use geometric inputs on the natural indices of the complete
\(2^{21}\)-term negacyclic ring. Derive the ratio from a public
seed, avoiding both signs of unity at the full ring exponent.
Randomize each nonzero residue between its two signed representatives.
Only the five T planes use the incoming multiplier and cofactor.

Count all three possible total degrees for each output bin.
Require the image in every field to lie in the signed interval
from −q to q and to match the scaled cube after applying the
linear polynomial on S, including the negative seam. Test the
count formula independently by enumerating small rings. Exercise
the complete index loop on independently constructed T, rotation
and prefix outputs, and require a seam mutation and an out-of-range
representative to fail. One low-priority CPU thread, synthetic
arithmetic only. The integrated transform is checked separately.

## Formula and interface

The [host oracle](gfn_discovery_trit_dense.h) writes every natural
index with a signed representative of \(\lambda^i\) on S and
\(\lambda^i/(a_{\rm previous}T_j)\) on T. It uses the seed to
select \(2\le\lambda\le q-2\), skipping \(\lambda^n=\pm1\).
Every bank prime has an odd divisor of \(q-1\) greater than one,
so the skipped powers cannot occupy the whole field.
Use the same seed for fill and verification.

Let \(H(k)=(k+1)(k+2)/2\) count unrestricted ordered triples
with nonnegative entries summing to k. Removing triples with an
entry at least n and restoring the double intersections gives

\[
 d_0=H(i),\quad d_1=H(i+n)-3H(i),\quad
 d_2=H(i+2n)-3H(i+n)+3H(i).
\]

These count exponents \(i,i+n,i+2n\) in the ordinary cube.
The top count vanishes at the last two positions. With
\(t=\lambda^n\), reduction by \(X^n+1\) gives
\(c_i=\lambda^i f(i)\) for \(f(i)=d_0-td_1+t^2d_2\).
Evaluate f at 0, 1 and 2 once. Its second forward difference
is constant, so two modular additions update f and its first
difference. One further modular product updates the running
power. No loop over indices needs exponentiation.

For all n signed output words verify \(|x_i|\le q\) along with
the corresponding congruence below.

* Kind 0 uses \(S T_j x_i=2^{32}c_i\bmod q\).
* Kinds 1 and 2 use \((S/q)(B x_i-x_{i-1})=c_i\bmod q\),
  with \(x_{-1}=-x_{n-1}\). Kind 1 has \(B=0\bmod q\).

Each precomputed field factor is below q. Even for a damaged
signed word the absolute residual is at most
\(2\cdot2^{31}q+q^2<2^{63}\) at the largest field. A failure
prints the field, index and residual and stops the replay with
the checks active even in release builds.

## Standalone checks

The temporary C++17 replay compared all 4,512 coefficients
from literal triple enumeration in the field of order 97,
for every nonzero ratio at lengths 3, 4, 5, 8, 11 and 16.
At full length the independent calculation used
\(d_2=(n-1-i)(n-2-i)/2\) by reflecting each index,
then \(d_1=n^2-d_0-d_2\) by counting all pairs of free indices.
It generated T outputs by division, rotated S by a signed
shift and solved the prefix S recurrence backwards from
\[
 x_{n-1}=\frac{\sum_i c_i B^i}{(S/q)(B^n+1)} .
\]

The three fields were 270,532,609, 1,085,276,161 and
1,103,626,241 respectively, using seeds 0, 0xb19374ad and
0xd57623fb. The trial used previous multiplier 9, cofactor
487,327, T-side S residue 27,641 and B residue 71 on the
prefix field. All 18,874,368 positions passed input and
output checks. Changing the final prefix output by one
failed at index zero. Adding q to a positive T output at
index 17 failed its signed range with zero modular residual.
These synthetic checks validate the oracle independently of
the transform implementation.

Clang C++17 with O3 and trapping undefined-behavior checks
used 0.83 CPU / 1.13 wall seconds including compilation on one
low-priority host thread. Peak RSS was 104,333,312 bytes.
