# Cubic cofactor and additive grid comparisons

Let
\[
 f(T)=25T^4+25T^3+15T^2+5T+1,\qquad
 R(T)=1+3T+5T^2+5T^3,\qquad N=f(T)=1+5TR(T).
\]
The cubic itself gives a known residue for every label. Fixed additive
formulas can only obtain a bounded-order identity on infinitely many
labels by reducing to a tenth root of unity. The four cubic maps sending
a root of \(f\) to a root of \(f\) give **zero extra exclusions** on
the [level-five grid](grid_aurif_tower.md) after its existing algebraic
screen. An exhaustive check of a specified finite set of additive
witnesses also found zero exact-order matches on 27 small prime labels.

## Fixed powers after addition

For a primitive fifth root \(\zeta\), put
\(s=1+2(\zeta+\zeta^{-1})\) and \(\tau=-\zeta^{-1}/s\).
Then \(s^2=5,\ f(\tau)=0,\ \zeta=(5\tau^2)^2\). Thus \(f\) is
irreducible and \(\mathbb Q(\tau)=\mathbb Q(\zeta)\).
Modulo \(N\), let \(\zeta=(5T^2)^2\) and use the same formula for \(s\).
The identities at \(\tau\) give
\[
 R(T)=-1/(5T)=\zeta/s\pmod N,\qquad
 5R(T)^2=(5T^2)^{-1}\pmod N.
\]
For \(N>1\), \(T\) and 5 are invertible. In particular \(R(T)\) is
already among the [units handled by the multiplicative bound](grid_aurif_units.md).

Take a fixed rational function \(A=P/Q\) in lowest terms, including expressions formed
by adding, subtracting or dividing neighboring cubic values. Clear
rational coefficients. If \(A(T)^d=1\bmod N\) for a fixed positive
integer \(d\) on infinitely many integral inputs with \(Q(T)\) invertible,
then
\[
 N\mid\operatorname{Res}_x(f(x),P(x)^d-Q(x)^d).
\]
This follows from the integer Bézout identity for the resultant.
Unbounded \(N\) force that constant to vanish. Hence \(A(\tau)\) is
a root of unity in \(\mathbb Q(\zeta)\), whose only roots of unity are
\(\pm\zeta^j\). Reducing this identity gives \(A(T)=\pm\zeta^j\bmod N\)
whenever defined. The same conclusion holds if the orders are bounded,
by passing to a fixed order on an infinite subsequence.

More generally, if a fixed power agrees with a fixed function taking
a value at \(\tau\) supported only over 2 and 5, the same resultant
argument forces \(A(\tau)\) to have that support, by taking valuations.
This covers fixed-power reductions to the previous unit calculation.
A power growing with \(T\) needs a separate argument.

For the six nearest integer shifts, the exact resultants are small.

| \(d\) | \(\operatorname{Res}(f,R(-x+d))/5^4\) | \(\operatorname{Res}(f,R(x+d))/5^4\) |
|---|---|---|
| \(-1\) | 41 | 24,121 |
| \(0\) | 641 | 1 |
| \(1\) | 7,700,351 | \(31\cdot4861\) |

Every prime dividing a level-five label is 1 modulo 6,250. None of the
prime factors in this table meets that condition. Therefore each of
these six gcd comparisons is identically 1 on that entire grid.

## The four cubic maps

If \(U\in\mathbb Q[x]\) has degree at most 3 and \(f(x)\mid f(U(x))\),
then \(U(\tau)\) is one of the four conjugates of \(\tau\).
Writing \(\tau_j=-(j/5)\zeta^{-j}/s\), with the Legendre symbol
\((j/5)\), reduction in the basis \(1,\tau,\tau^2,\tau^3\) gives
exactly these maps.

| \(j\) | \(U_j(x)\) | Consequence for \(T=U_j(t)\) at integer \(t\) |
|---|---|---|
| 1 | \(x\) | The same label |
| 2 | \(x(10x^2+5x+2)\) | Only smooth nonzero image is \(-64\) |
| 3 | \(-5x^3\) | Already removed by the degree-three algebraic exclusion |
| 4 | \(-R(x)\) | Odd or 2 modulo 4, including the cubic exceptions in the [order proof](grid_aurif_order.md) |

Here smooth means \(T=\pm2^a5^b,\ a,b\ge0\). In row 2 the factor
\(B=10t^2+5t+2>2\) for nonzero \(t\) is 2 modulo 5, so it must be a
power of 2. For odd \(t\) it is odd. For \(4\mid t\) it is 2 modulo 4.
Thus \(t=\pm2\cdot5^b\). Writing \(B=2^k\) gives
\[
 2^{k-1}=20\cdot5^{2b}\pm5^{b+1}+1\equiv1\bmod5^{b+1}.
\]
The order of 2 modulo \(5^{b+1}\) is \(4\cdot5^b\). For \(b\ge1\),
\(2^{4\cdot5^b}>26\cdot25^b\), by induction from \(b=1\).
This exceeds the displayed value. Of \(t=\pm2\), only \(t=-2\)
works, giving \(f(-2)=251\mid f(-64)\).

## Extension to fixed rational maps of any degree

Suppose a nonconstant \(U\in\mathbb Q(x)\) sends a root of \(f\) to
a root of \(f\), and infinitely many rational \(t\) have smooth integral
\(U(t)\). Then
\[
 U(x)=(d/5)\,5^{(d-1)/2}x^d,\qquad
 d\in\mathbb Z,\quad\gcd(d,10)=1 .
\]
The degrees \(1,-1\) give the identity and \(1/(5x)\), a reciprocal
with \(f(1/(5x))=f(x)/(25x^4)\). For \(|d|>1\), if
\(U(t)=\pm2^a5^b\), valuations give \(|d|\mid a\) and \(|d|\mid2b+1\).
These are exactly inputs handled by the
[existing monomial screen](grid_aurif_quintic.md#rejecting-reducible-parameters-before-exponentiation).
The result allows finitely many exceptional hits for any other fixed map.

**Step 1.** Over a splitting field write \(U\) as a constant times
a product of distinct homogeneous linear forms with nonzero signed
exponents, including any zero or pole at infinity. Enlarge a finite
set of places \(S\) to include 2, 5, the infinite places, and all
places where coefficients, the constant or pairwise determinants
fail to be integral units, ignoring zero coefficients. At coprime
integer coordinates for \(t\), at most one form can vanish modulo
any prime outside \(S\). Since \(U(t)\) is a unit there, none can
vanish. All the linear form values are therefore \(S\)-units.

Three distinct forms have a linear relation with all coefficients
nonzero. After including the coefficients in \(S\) and dividing by
one term this gives an \(S\)-unit equation \(u+v=1\). The classical
S-unit equation theorem gives finitely many solutions. A ratio of
two distinct forms determines \(t\), contradicting infinitude. Hence
there are just two forms, a single zero and a single pole. Each is
rational by Galois invariance. Write \(U=A L^n\), with \(A\in\mathbb Q^*\),
\(L\) a rational Möbius map and \(n>0\).

**Step 2.** Let \(y=L(\tau)\) and \(Ay^n=\tau_j\).
The totally positive \(y\bar y\) in \(\mathbb Q(s)\) has \(n\)-th
power \(1/(5A^2)\). Both real embeddings give the same positive
root, so \(y\bar y\in\mathbb Q\). Its valuation equation at 5 makes
\(n\) odd. Also \((y/\bar y)^n=\zeta^{-2j}\), which forces
\(5\nmid n\) and \(y/\bar y=\zeta^{-2k}\) with \(kn\equiv j\bmod5\).
Thus \(y/\tau_k\) is real and its \(n\)-th power is rational by the
explicit formula for \(\tau_k\). Since \(n\) is odd, the two real
embeddings agree and \(y/\tau_k\in\mathbb Q\).

**Step 3.** A rational Möbius map taking \(\tau\) to \(\tau_k\)
can realize only \(k=1,4\). For \(k=3\), multiply
\(-5\tau^3\) by a proposed denominator \(c\tau+d\). The result is
\[
 5(c-d)\tau^3+3c\tau^2+c\tau+c/5 .
\]
A linear numerator requires \(c=d=0\), impossible. A map for \(k=2\)
would have an inverse realizing \(k=3\), since rational maps commute
with the Galois action. The other two maps are \(x\) and \(1/(5x)\),
unique since \(\tau\) has degree four. Absorbing the rational constant
\(y/\tau_k\) now gives a scalar times \(x^{\pm n}\). Substitution
at \(\tau\) fixes that scalar as in the formula.

## Witness experiment

The [single-threaded checks](grid_aurif_cubic.py) use Python 3.12 and
python-flint 0.9.0. For both signs of \(T=\pm2^a5^b\), with
\(2\le a\le28,\ 1\le b\le12,\ |T|\ge256\), FLINT found 27 prime
labels. At each, test all residues
\[
 \pm\big(R(\pm cT+d)+e\big),\qquad
 d\in\{-1,0,1\},\quad e\in\{0,\pm1,\pm T,\pm R(T),\pm R(-T),\pm5T^2\}.
\]
The scales \(c\) include \(1,2,5,1/2,1/5\) and the level-five
horizontal and vertical ratios \(2^{625}, (5/4)^{625}, (5/8)^{625}\)
and their reciprocals. These ratios were applied at small prime
labels. Each prime had 1,444 distinct nonzero residues. None of
the 38,988 tested residues had exact order \(5|T|\). The control
\(3^{(N-1)/(5|T|)}\) had that order at all 27 primes.

None of the candidates had tenth power 1 at the controls either.
Since every denominator uses only 2 and 5, a universal tenth-root
identity would specialize at these primes. This rules out bounded
order on infinitely many labels for each of these fixed expressions.
The variable-order witness search remains a finite experiment.
