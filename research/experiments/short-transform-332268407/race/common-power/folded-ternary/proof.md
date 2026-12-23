# Isolating the Mersenne endpoint on a ternary sphere

Let \(p=2h+3,\ h\ge1,\ H=2^{p-1}\). For positive odd \(Z<H\),
\[
 H^2-Z^2=(H-Z)(H+Z).
\]
The two factors are coprime, so **the only possible prime occurs at
\(Z=H-1\)** and equals \(M_p=2^p-1\). This changes the isolation problem
in the [earlier family](../palindrome/proof.md). A primitive count on
the whole sphere now decides one specified Mersenne number. Reversing
the paths gives a second version involving adjacent coordinates.

A finite linear map computes certain projections of the unrestricted
count at full height. Two implementations have evaluated seven such
projections at **268,435,456 classes each**. They lose the information
that would isolate the endpoint. Below we give a prime with an even
target class and a 161,614,190-digit composite with an odd target class.

## The primitive parity

Consider the positive solutions
\[
 X^2+3Y^2+Z^2=H^2,\qquad X\ \text{even},\quad Y,Z\ \text{odd},\quad 3\mid Z.
\]
The parity of their count subject to \(\gcd(X,Y)=1\) is exactly
\([M_p\ {\rm prime}]\). To see this, \(n=H^2-Z^2\equiv7\bmod24\).
In the Eisenstein integers every prime of \(n\) must split to admit
a primitive representation. An inert prime dividing the norm would
divide both coordinates. For split primes the entire power must be
assigned to one of the two conjugate ideals. For each ideal the six
generators include precisely two congruent to 1 modulo 2, the ones
in \(\mathbb Z[\sqrt{-3}]\) for odd norm. Neither coordinate vanishes.
The four signs give \(2^{\omega(n)-1}\) positive primitive solutions,
where \(\omega\) counts distinct prime divisors. Reduction modulo eight
forces the stated parities. An odd count requires a prime power, hence
\(H-Z=1\) by coprimality. The number \(M_p\) cannot be an even power
modulo eight. For an odd power \(q^e,\ e>1\), the quotient
\((q^e+1)/(q+1)\) would be an odd divisor greater than one of \(2^p\).

## A path with two choices per step

Start at \(v_0=(0,1,1)^t\) and apply the maps
\[
 A_s(x,y,z)=(2z,x+s y,x-3s y),\qquad s\in\{1,-1\}.
\]
They multiply \(x^2+3y^2+z^2\) by four. At step one both choices give
the same absolute triple \((2,1,3)\), the unique possibility at norm
16 with the required parities. To reverse a later step, use the
coordinates \(X,Y,Z\). Pick relative signs with \(Y=Z\bmod4\).
The preceding absolute triple is
\[
 (|3Y+Z|/4,\quad |Y-Z|/4,\quad X/2).
\]
Here \(X=2\bmod4\), so the third coordinate is odd. The earlier norm is
divisible by eight, forcing the first coordinate even and the second
odd by reduction modulo eight. This inverse and the two distinct
children of every positive triple give a bijection up to signs.
Modulo three the first and third coordinates undergo
\((x,z)\mapsto(-z,x)\), so \(3\mid Z\) at odd length \(p-2\).
Negating all the signs sends the vector at length \(j\) to
\((-1)^j\operatorname{diag}(-1,1,1)v_j\). The global sign pairs are
exactly the two words per absolute triple.

Write \(Q=\operatorname{diag}(1,3,1)\) and
\[
 R=\begin{pmatrix}2&0&0\\0&-3&3\\0&3&1\end{pmatrix}.
\]
Then \(A_s^t Q A_s=4Q,\ RA_s=A_s^t R,\ Rv_0=4e_3,\ Re_3=Qv_0\).
For any product \(A\), its reverse is \(A^*=R^{-1}A^tR\).
Consequently reversal preserves the signed last coordinate. It also
preserves the gcd of the first two. Indeed modulo any odd divisor \(d\)
of that gcd, \(Av_0\equiv Z e_3\) with \(Z\) a unit. The norm identity
gives \(A^t e_3\equiv 4^j Qv_0/Z\), hence \(A^*v_0\) is also a multiple
of \(e_3\). Reversing twice proves equality, including multiplicities.

After identifying globally negated words, all nonfixed reversal pairs
cancel. Length \(2h+1\) is odd, so an anti-palindrome is impossible.
Each remaining pair has one palindrome with central sign \(+1\).
For its unrestricted first half let \(v=Av_0=(x,y,z)^t\). From
\(R A_+ v=4(z,-3y,x)^t\), the output \(A^*A_+v=(X,Y,Z)^t\) satisfies
\[
 Z=2xz-3y^2,\quad H+Z=(x+z)^2,\quad H-Z=(x-z)^2+6y^2.
\]
In addition
\[
 \boxed{\gcd(X,Y)=|x+z|\gcd(x-z,y).}
\]
For each odd modulus, proportionality of \(A^*A_+v\) to \(e_3\)
is equivalent, by the invertible maps above, to proportionality
of \((z,-y,x)\) to \(v\). The latter has a unit coordinate locally
at every odd prime by its norm. The cross product has coordinates,
up to signs, \(y(x+z), (x-z)(x+z), y(x+z)\). All gcds are odd.
This gives the boxed equality prime power by prime power.

Thus the exact test needs **\(|x+z|=1\)** together with
\(\gcd(x-z,y)=1\). At that endpoint \(|x|\) and \(|z|\) are adjacent.

## What a projection measures

Put \(t=|x+z|\), \(w=|x-z|\). The half-words at a fixed \(t\)
are in bijection with positive solutions
\[
 w^2+6y^2=2^p-t^2.
\]
Indeed \(t,w\) are odd and \(y\) must be odd by reduction modulo eight.
Choose the signs of \(t,w\) so their half-sum is even and half-difference
odd. This recovers one absolute triple. The two sign-related words for
that triple exchange \(t,w\). Equality \(t=w\) would require \(x=0\)
or \(z=0\), impossible at positive height. A multiple of three for \(t\)
is impossible by reduction modulo three.

For odd \(3\nmid t\), put \(N=2^p-t^2>0\), so \(N=7\bmod24\).
The positive count has parity \(\tau(N)/2\bmod2\), with \(\tau\) the
divisor function. The ring of discriminant \(-24\) has two ideal
classes, by the two reduced forms \(a^2+6b^2\) and \(2a^2+3b^2\).
Every ideal of norm \(N\) is principal because the latter form never
takes the value 1 modulo three. The only units are the two signs.
Without inert prime factors of odd multiplicity the positive count
is half the product of \(e+1\) over split primes of exponent \(e\).
The omitted inert factors contribute odd numbers to \(\tau\). If an
inert exponent is odd, the quadratic symbol \((-24/N)=1\) forces at
least two such primes, giving even \(\tau(N)/2\) and no representations.
Hence an odd count selects a prime times a square with just one exponent
equal to 1 modulo four. Imposing primitivity as above is exact.

## Computing many projected parities at once

For \(D\) a power of two, classify \(t\) by \(t\equiv\pm5^i\bmod4D\)
with \(0\le i<D\). These are all odd classes up to sign since
\(v_2(5^{2^k}-1)=k+2\). In \(\mathbb F_2[[u]]\) use the multiplicative
character \(\chi(t)=(1+u)^i\) modulo \(u^D\), compatible as \(D\) grows.
At a fixed height set
\[
 \Gamma_h(u)=\sum_{\text{half-words}}\chi(x+z).
\]
Substitute \(u=1+T\) into the polynomial truncated below degree \(D\).
The coefficient of \(T^i\) is the parity in class \(i\).

Take ratios \(a=x/y,\ b=z/y\) over the 2-adics after the first step.
Always \(a=2\bmod4,\ b=1\bmod4\). Put \(F(a,b)=\chi(a+b)\).
The two descendants and the normalized operator are
\[
 L_s(a,b)=\left(\frac{2s b}{1+s a},1-\frac4{1+s a}\right),\qquad
 P f=u^{-1}\sum_{s=\pm1}\chi(1+s a) f(L_s(a,b)).
\]
The denominator is a unit and \(y'=s y(1+s a)\). The first step gives
states \(S_\pm=(\pm2,-3)\). Thus
\[
 \boxed{\quad u^{-h}\Gamma_h=
 \big((P^{h-1}F)(S_+)+(P^{h-1}F)(S_-)\big)/u.\quad}
\]
All the divisions by \(u\) are exact. For the details let \(v\) denote
order in \(u\), and \(\delta_r\) any difference at inputs agreeing
modulo \(2^r\), \(r\ge2\). On every iterate
\[
 v(\delta_r f)\ge 2^{r-2}.
\]
This holds for \(F\) by the character formula. The two child values
agree modulo \(u\), proving integrality. Each branch takes input
agreement at \(r\) to agreement at \(r+1\). The changes in the two
weights have order at least \(2^{r-2}\) and their coefficients at
that order agree. Indeed their ratios are \(1+s\,\delta a/(1+s a)\),
identical modulo \(2^{r+1}\) for the two signs. The leading changes
cancel when multiplied by the child values. Thus the numerator
difference has order at least
\(\min(2^{r-2}+1,2^{r-1})\), proving the invariant.

To compute \(B=D-h>0\) bits of the normalized answer, retain the states
modulo \(2^R\) for any \(R\ge3\) satisfying
\[
 2^{R-2}-R+1\ge B .
\]
Replace child states by the canonical representatives. The resulting
one-step error after division by \(u\) has order at least \(2^{R-2}-1\).
On the finite state set ignore errors \(E\) with
\(v(E)\ge B,\ v(\delta_r E)\ge B+r-1\) for \(2\le r<R\).
The replacement error above satisfies both inequalities. This error
space is stable under \(P\). The children of any state agree modulo
four, so summing their weighted errors gains one order before division.
For two nearby states the child differences have order at least
\(B+r\) or the rounded children coincide. The weight changes together
have order at least \(B+2^{r-2}+1\ge B+r\) by the same leading
cancellation. The final division in the box therefore retains \(B\) bits.

[The program](project.py) stores one constant and one difference per
new state, divided by \(u^{r-1}\) when its closest previous state agrees
through modulus \(2^r\). Each coordinate retains \(B\) bits. This encoding
preserves all the difference requirements because the representatives
in each residue class are connected by tree edges inside that class.
The first linear dependence of the resulting binary vectors gives an
annihilating polynomial. Reduce the required power of the shift modulo
that polynomial. At \(B=1,R=4\) the six-state computation gives the
relation \(X^3+X\) and output 1 at heights 1, 2 and 3. This finite check
proves **exact order \(h\)** for every \(h\ge1\). In particular \(D\le h\)
gives only even totals.

For \(D>h\), write \(s\) for the smallest power of two at least \(B\).
After the substitution, \((1+T)^{D-s}=\sum_{j<D/s} T^{js}\).
The \(D\) class bits therefore repeat a table of length \(s\) obtained
from the normalized answer by multiplication by \(u^{s-B}\) and
substitution of \(1+T\) for \(u\).

## Full-size controls and the outstanding cost

For \(D=2^{28}\) the following are exact parity projections, with bit
zero of the table corresponding to \(t\equiv\pm1\bmod 2^{30}\).

| \(p\) | \(B\) | States | Recurrence degree | Period | Odd classes | Bit zero |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 536870913 | 1 | 6 | 3 | 1 | 268435456 | 1 |
| 536870909 | 3 | 10 | 3 | 4 | 134217728 | 0 |
| 536870879 | 18 | 38 | 14 | 32 | 117440512 | 0 |
| 536870869 | 23 | 38 | 17 | 32 | 134217728 | 0 |
| 536870849 | 33 | 78 | 25 | 64 | 134217728 | 0 |
| 536870839 | 38 | 78 | 28 | 64 | 150994944 | 1 |
| 536870717 | 99 | 142 | 75 | 128 | 125829120 | 1 |

The first exponent is composite. The remaining six are prime by trial
division. At \(p=536870717\), the 161,614,190-digit \(M_p\) has the
verified proper prime factor **4,294,965,737** despite the odd class.
At \(p=13\) and 29 with \(D-h=3\) the same four-bit pattern 0xc
repeats. The target class is even in both, although \(M_{13}\) is
prime and \(233\mid M_{29}\). These controls preclude using the target
class bit as a primality decision.

Taking \(D=2^h\) isolates \(t=1\) in class zero because
\(t<2^{h+3/2}<4D-1\). The sufficient precision rule then asks for
\(R=h+3\). At this precision every one of the \(2^h\) half-words has
a distinct ratio state. In fact opposing first signs differ by valuation
two in \(a\) and agree in \(b\). Any opposing next signs also give
different \(a\bmod8\) and equal \(b\bmod8\). If two states differ at
valuation \(j\) in \(a\) and agree through \(2^{j+1}\) in \(b\), applying
the same branch gives valuation exactly \(j+1\) in \(a\) by subtracting
the two fractions, and at least \(j+2\) in \(b\). Read from the last
different sign to prove the claim. At \(p=337223773\) that is
\(2^{168611885}\) states. This bounds the explicit construction at its
sufficient precision. A shortcut computing just class zero, using
fewer bits through additional cancellation, or enforcing the gcd
directly could bypass it.

[The independent checker](check.py) uses an additional state bit,
explicit discrete logarithm tables, ordinary iteration and repeated
states in the precision quotient. It reproduces all seven normalized
outputs without the binary recurrence. A separate enumeration checks
87,380 full words modulo global negation, 510 fixed representatives
and 131,070 half-words. Factorizations check 123,574 individual counts.
[Tables](project.json) · [Checks](check.json)

Run from the parent directory.

    rtk proxy nice -n 19 python3 -B folded-ternary/project.py
    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B folded-ternary/check.py
