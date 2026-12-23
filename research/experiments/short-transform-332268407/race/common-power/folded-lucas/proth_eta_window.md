# A degree bound for the finite parity tables

Consider any nonzero binary linear combination of the 256 stored
[histogram bits](proth_eta_histogram.md). Its exact coefficient formula
below has a finite input window. Matching that window by a rational
function in the [binary theta parameter](proth_eta_field.md) requires
degree **greater than \(2^{332192832}\)**. Even after performing the
first **100,000,000** even sections, matching the shorter window in
the same way still requires degree **greater than \(2^{132192834}\)**.

These bounds concern matching all coefficients through the one
requested, in a specified coordinate. They leave open evaluating the
final bit alone, using other representations, or handling high-degree
expressions implicitly. [Small checks](proth_eta_window.py)

## One finite window for any combination of bins

Let \(m=332192807,\ W=2^m,\ T=2^{26},\ h_t=2+3t,\ n_t=1+Wh_t\).
Work in characteristic two with \(k=\overline{\mathbf F}_2\). Set
\[
 w=\sum_{\substack{x>0\\3\nmid x}}z^{x^2},\qquad
 D=w+w^4,\qquad F=Dw^4,\qquad
 \Delta=\sum_{x>0,\ x\ {\rm odd}}z^{x^2}=D(1+w)^8.
\]
The [theta identities](proth_eta_field.md) give the last equality.
In \(F\) the first coordinate is odd and the second even, both prime
to 3. At \(n=5\bmod12\), the [two-square count](proth_eta.md)
gives \([z^n]F=\tau(n)/2\bmod2\). Indeed \(n\) is nonsquare, and
if a prime 3 modulo 4 occurs to odd exponent then at least two do,
making both parities zero. Otherwise the two-square theorem counts
half the product of exponent-plus-one over primes 1 modulo 4, and
the omitted factors are odd.

Write \(\lambda(t)\) for the XOR of the chosen residue masks and
let \(h_*\) be the largest \(h_t\) in its support on \(0\le t<T\).
Then the desired bit is
\[
 [z^N]G,\qquad
 N=Wh_*,\quad K(z)=\sum_{t=0}^{T-1}\lambda(t)z^{W(h_*-h_t)},
 \qquad G=\frac{F}{z}K(z),                                      \tag{1}
\]
where zero-weight terms are omitted. Thus \(K(0)=1\) and its
exponents are multiples of \(W\).

Every nontrivial mask combination is nonzero somewhere among the
last 257 labels. For each odd period \(q\), the residue masks expand
in the \(q\) distinct modes \(t\mapsto\alpha^t,\ \alpha^q=1\).
The periods are pairwise coprime, so only the constant mode is shared.
Any combination of the \(q-1\) stored masks for one period vanishes
on the omitted residue, hence can be constant only if zero.
The modes for all periods together number \(1+\sum(q-1)=257\).
Their evaluations on any 257 consecutive labels form an invertible
Vandermonde matrix up to column scalings. Consequently
\[
       h_*\ge2+3(T-257)=201325823>2^{27}+1 .
\]

## What the odd Hecke operators recover

Use the mod-two odd-index coefficient action
\[
 [z^v]T_n F=\sum_{d\mid\gcd(n,v)}[z^{nv/d^2}]F .
\]
For \(n=n_t\) this gives the exact identity
\[
 T_n F=\big(\tau(n)/2\bmod2\big)D,\qquad
 \sum_{t<T}\lambda(t)T_{n_t}F=([z^N]G)D.                         \tag{2}
\]
For \(v=1\bmod12\), each \(nv/d^2\) is 5 modulo 12. Use
\(\sum_{d\mid\gcd(n,v)}\tau(nv/d^2)=\tau(n)\tau(v)\), verified
prime by prime by summing \(a+b-2j+1\) for \(0\le j\le\min(a,b)\).
Then \(\tau(v)\) is odd exactly on squares. In the other residue
classes the support conditions make both sides zero. The constant
term also vanishes. Thus the full Hecke output consists of copies of
the unknown parity on odd squares prime to 3 and zero elsewhere.

## Before the even sections

For \(R=P/Q\in k(w)\) in lowest terms let
\(d=\max(\deg P,\deg Q)\). Suppose \(R(w(z))=G(z)\bmod z^{N+1}\).
We prove
\[
                         N\le4d+64 .                             \tag{3}
\]
Write \(E=\prod_{n\ge1}(1+z^n)\) and \(v=E^3/(1+w)\).
Jacobi's identity and Frobenius give \(zE^{24}=\Delta\).
Thus \(G=w^4 v^8 K\). For the logarithmic derivative \(L=zv'/v\)
one has
\[
 L=\sum_{j\ge0}\Delta^{2^j}+\frac D{1+w},\qquad L^2+L=D^3 .       \tag{4}
\]
Indeed \(zw'=D\). The product derivative of \(E\) counts the odd
divisors of the exponent modulo two, detecting a square odd part.
For the second identity telescope the Frobenius sum and use
\(D/(1+w)=w+w^2+w^3\).

Assume \(N>4d+64\). Since \(w=z+\cdots\) and \(G\) has order four,
write \(R=w^4 A/B\) in lowest terms with \(A(0)B(0)\ne0\),
\(\deg A\le d-4,\ \deg B\le d\). Then
\[
              A/B=v^8K\bmod z^{N-3}.
\]
The series on the right is an eighth power even after the invertible
change of coordinate from \(z\) to \(w\). Therefore \(A\) and \(B\)
are themselves eighth powers. To see this, differentiate in \(w\).
The numerator \(A'B+AB'\) vanishes to order at least \(N-4\),
larger than its degree. By coprimality \(A\mid A'\) and \(B\mid B'\),
forcing both derivatives to vanish. Take square roots and repeat
twice. At step \(j=0,1,2\) the precision is at least
\(\lceil(N-3)/2^j\rceil\) and the two degrees are at most \(d/2^j\),
so the same strict inequality holds each time.

Write \(A=A_0^8,\ B=B_0^8,\ C=A_0B_0\). Then
\(A_0/B_0=vK^{1/8}\bmod z^{N/8}\).
The logarithmic derivative kills \(K^{1/8}\) because all its
exponents are even. Consequently \(L_0=D C'/C\), with derivative
in \(w\), agrees with \(L\) to order at least \(N/8\).
By (4),
\[
 L_0^2+L_0+D^3
   = \frac{D}{C^2}\big(D(C')^2+CC'+D^2 C^2\big).
\]
The polynomial in parentheses has degree exactly \(2\deg C+8\)
since only its last term reaches that degree. Thus
\[
 N/8\le 1+2\deg C+8\le 9+2(2d-4)/8=d/2+8,
\]
contradicting the assumption and proving (3). For the first two
even sections the same argument after squaring back gives
\(N\le4\cdot2^i d+64\) since \(G\) has support on multiples of four.

## After many even sections

Use \(U(\sum a_n z^n)=\sum a_{2n}^{1/2} z^n\), the ordinary even
section on binary series. Put \(G_i=U^iG\) and let \(H_j\) collect
the terms of \(F\) with exponent \(1\bmod 2^j\), keeping their
original exponents. Then
\[
 G_i^{2^i}=H_i K/z,\qquad 0\le i\le m .
\]
For \(3\le i<m\), if \(R\in k(w)\) of degree \(d\) matches \(G_i\)
through degree \(N/2^i\), then
\[
             N<2^{2i-1}(d+1)+2^{3i-1}.                          \tag{5}
\]

We use the [cyclic theta tower](proth_eta_field.md) through level
\(i\), a Galois extension of \(k(w)\) of degree \(2^{i-2}\).
It contains both \(H_i,H_{i+1}\). In the section argument there,
the modulus exponent can have either parity. Multiplying both theta
indices by 5 sends a section on a square residue to the section on
25 times that residue. The residues run through all classes 1 modulo
8 and their sum is \(D w^{16}\ne0\), so \(H_i\ne0\). The order-two
automorphism fixes \(H_i\) and sends \(H_{i+1}\) to \(H_{i+1}+H_i\),
since \(25^{2^{i-3}}=1+2^i\bmod 2^{i+1}\).

For the pole bounds, normalize the order at each place above infinity
so \(w\) has pole order one. The series \(Y_j\) of the tower and
their conjugates, also for the \(z^9\) tower, are integral over \(k[w]\)
and have pole order at most \(4^j\). Indeed \(Y_2\) is a polynomial
of degree at most 12 in either case. The tower equation
\[
 Y_j^2+Y_{j-1}Y_j
   =\Delta^{2^{2j-3}}(Y_{j-1}+Y_{j-2})^2
\]
is monic and, if the pole exceeds the preceding one, bounds it by
\(12\cdot2^{2j-4}+4^{j-1}=4^j\). The same holds with
\(\Delta(z^9)\) in place of \(\Delta\).

It follows that \(H_j\) for \(j\ge3\) has pole order at most
\(2\cdot4^{j-1}\). Each residue part of \(D\) modulo \(2^j\) is
a sum of level-\((j-1)\) theta series, with bound \(4^{j-1}\).
For \(w^4=\sum_{e\ge1}D^{4^e}\) only \(e\ge2\) contribute to
\(H_j\), since the odd square is 1 modulo 8. Terms with \(2e\ge j\)
sum to \(w^{4^{\lceil j/2\rceil}}\), of degree at most \(4^{j-1}\).
For \(2e<j\) each residue part has bound
\(4^e\max(12,4^{j-2e-1})\le4^{j-1}\). Multiplying the two
coordinates gives the claimed bound and preserves integrality.

Write \(R=P/Q\) with \(Q(0)\ne0\). There is a polynomial \(B\)
of degree at most \(d+1\) such that
\[
 UR=B/Q,\qquad B^2=PQ+D(PQ)' .
\]
Indeed \((UR)^2=R+z\,dR/dz\). The displayed numerator has derivative
zero in \(w\) because \(D'=1\), and degree at most \(2d+3\).
The agreement of \(R,UR\) with two consecutive sections implies
that
\[
 Z=B^{2^{i+1}}H_i+(PQ)^{2^i}H_{i+1}
\]
vanishes to order greater than \(N\). Multiplying the two lifted
approximations by \(H_i,H_{i+1}\) respectively cancels the common
factor \(K/z\). If \(P\ne0\), the order-two automorphism adds
\((PQ)^{2^i}H_i\ne0\) to \(Z\), so \(Z\ne0\).
If \(P=0\), take \(Z=H_i\) instead, which then has order greater
than \(N\) by the assumed agreement.

The norm of \(Z\) is a nonzero polynomial in \(w\). All conjugates
are integral at \(z=0\), so the norm has order greater than \(N\)
there. Its degree is at most
\[
 2^{i-2}\big(2^{i+1}(d+1)+2\cdot4^i\big),
\]
proving (5). Applying (3) and (5) with \(h_*\ge201325823\) gives
the two degree bounds at the start.

## Replay

Run `python3 -B proth_eta_window.py` with standard Python. It verifies rank
256 on the final 257 actual labels, (4) through degree 4096, and
2,560 coefficients of (2). The 38 small aggregate comparisons use
direct divisor counts and rational approximation after changing to
the \(w\) coordinate. Berlekamp–Massey on coefficients 1 through
\(N\) gives the least rational degree, since a denominator of degree
at most \(d\) must annihilate coefficients \(d+1,\ldots,N\).
For the first case of each size, direct elimination independently
excludes degree \(d-1\). These cases give \((N,d)=(1504,748)\)
and \((2176,1152)\), and also check the intermediate section formulas.
