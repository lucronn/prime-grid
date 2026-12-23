# Three binary chunks and an exact shift identity

Setting \(x=1\) in the [binary construction](proth_binary_phase.md)
gives **8,131,598 distinct labels** with a sparse multiple of each
candidate. This permits an exact two-term recurrence for the reciprocal.
Direct evaluation still requires over 332 million binary squaring steps
per label. [Replay](proth_binary_sparse.py)

## Choosing the slopes

Take \(r=83108025\), \(m=2r+2=166216052\), \(W=1+2^{m-2}\) and
\(T=2^{m-1}\). Exactly 82 primes \(p\le50000\) satisfy \(p\equiv1\bmod4\)
and \(2^{2r}\equiv-1\bmod p\), checked by modular powering.
Use the squarefree products \(A\) of these primes for which \(A<2^{42}\)
and \(A\equiv5\bmod8\).

Each such product has \(2^{\omega(A)-1}\) representations
\(A=u^2+4s^2\) with positive odd coprime \(u,s\), where \(\omega\)
counts the selected primes. Indeed, each prime gives a choice of two
conjugates in the Gaussian integers. Fixing the odd coordinate to be
real and allowing only positive coordinates identifies conjugate pairs.
Squarefreeness ensures coprimality, and reduction modulo eight forces
\(s\) odd. Summing these counts gives the stated label total.

Use \(R=\operatorname{lcm}\{u:1\le u<2^{21},\ u\text{ odd}\}\),
\(E=2^{m-2}R^2W\), and \(n=1+2^m u^2W/A\). Then
\[
 An=u^2T^2+2u^2T+A=u^2(T+1)^2+4s^2.
\]
Thus \(n>2^{332432060}\) and the reduced slopes give distinct \(n\).
Since \(A+u^2<T\), the [order proof](proth_binary_phase.md)
applies verbatim. For primes \(n\mid 2^E+1\), while composites
are coprime to \(2^E+1\). Small prime screening would be a separate
step here. The actual prime count is unknown.

## The shift

Write \((u+2is)^j=P_j+2isQ_j\). Then \(Q_0=0,\ Q_1=1\) and
\(Q_{j+2}=2uQ_{j+1}-AQ_j\). Expanding the partial fractions of
\(A/((uT+u)^2+4s^2)\) gives the convergent series
\[
 \frac1n=A\sum_{j\ge1}\frac{(-1)^{j+1} Q_j}{(uT)^{j+1}},
 \qquad \sqrt A<uT.
\]
For an exact modular jump write \(E=(m-1)d+b,\ 0\le b<m-1\).
Since \((-u(T+1))^2\equiv-4s^2\bmod n\), substitution for the
formal element \(2is\) gives
\[
 2^E\equiv 2^b(-u)^{-d}\bigl(P_d-u(T+1)Q_d\bigr)\pmod n.
\]
Only \(u\) needs to be a unit, which follows from \(n\equiv1\bmod u\).
For the binary block combine this residue with \(2^E\bmod q\) by CRT
when \(q\nmid n\).

The replay tested all primitive positive odd \(u<256,\ s<128\)
with \(A\mid W\) for \(r=45,63,75,105,135,165,225\), allowing
nonsquarefree \(A\) too. Each group used the lcm of its listed \(u\).
The identity agreed with ordinary powering in all **604** tests.
FLINT verified five primes and the gcd test rejected all 599 composites.

At prize size \(d\ge2^{332432072}\), since \(E>2^{2m-4}\) and
\(m-1<2^{28}\). Dividing the exponent by \(m-1\) saves at most
28 bits in its length. The transfer adds arithmetic on pairs and an
inverse power. The sparse multiple alone supplies no demonstrated
speedup in exact block extraction.
