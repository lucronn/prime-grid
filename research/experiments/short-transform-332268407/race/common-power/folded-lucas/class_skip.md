# Skipping compositions in the quadratic order of discriminant −n

For the [Riesel block](proof.md), a reduced form for the first
**332,192,806 powers** of the ideal above 2 takes two shifts and
at most one swap. A longer jump replaces many powers of this ideal
by powers of ideals over the small multiplier \(k\). The same formulas
work for primes and composites. They prove that the first
**1,779,871,780,522,088 positive powers** all avoid the principal
class, so checking for a return in that range cannot screen the block.

A related calculation tests proposed square roots of classes using
only the short residual exponents. Whenever the bound applies, the
only possible target norms up to rational squares are 1 and \(k\).
Their modular roots are already available. A separate bound below
addresses direct formulas for roots of small constants.

## One swap for a reduced form

Write
\[
 n=k2^m-1,\quad D=m-2,\quad H=k2^D,\quad
 \theta=\frac{1+\sqrt{-n}}{2},\qquad
 \mathcal O=\mathbb Z[\theta].
\]
Then \(\theta^2-\theta+H=0\), and the order has discriminant
\(1-4H=-n\). Work in its group of invertible ideal classes. Every
prime \(p\mid H\) splits with simple roots 0 and 1, and is coprime
to the discriminant. Choose \(I_p=(p,\theta)\) and put \(I=I_2\),
\(J=(k,\theta)\). For \(a\mid H\) the ideal \((a,\theta)\) has
quotient \(\mathbb Z/a\) and uses just the chosen side at each
prime. In particular
\[
             (\theta)=I^D J,\qquad
             J=\prod_{p\mid k} I_p^{v_p(k)}.
\]
These statements only use ideal factorization away from the conductor,
so they include nonmaximal orders.

For \(0\le h\le D\), \(I^h=(2^h,\theta)\). Its quadratic form,
obtained by dividing the norm on that basis by the ideal norm, is
\[
                [\,2^h,\ 1,\ k2^{D-h}\,].
\]
If the first coefficient exceeds the last, interchange them and
negate the middle coefficient. The resulting positive definite form
satisfies \(|b|\le a\le c\) and the usual boundary sign convention.
The formula saves class compositions. A standard addition chain would
already use only \(O(\log h)\) compositions to reach a specified power.

## Mixed powers and a test for principal ideals

For each prime dividing \(H\), and optionally additional split primes
coprime to the discriminant, fix one prime ideal above it. Index the
exponent vectors by these rational primes. Write \(A(v)\) for their
product in the class group and \(w\) for the vector with
\(w_2=D,\ w_p=v_p(k)\) at odd primes. The displayed relation gives
\(A(w)=1\). For any integer \(j\) put
\[
           r=v-jw,\qquad a=\prod_p p^{|r_p|}.
\]
Use the conjugate ideal for each negative power. This represents
the inverse class because the product of the two conjugates is
\((p)\). The resulting integral ideal has norm \(a\) and uses at
most one side of each split prime.

**If \(a<H\), then \(A(v)=1\) exactly when \(r=0\).**
Indeed every nonrational element of the order has norm at least \(H\).
For integer \(x,y\) and \(y\ne0\),
\[
 N(x+y\theta)=(x+y/2)^2+ny^2/4\ge H
\]
by integrality and \(n=4H-1\). A generator of smaller norm would
be a rational integer, whose ideal uses equal exponents on both
sides. This forces every residual exponent to vanish. Applying
the same test to \(2r\) shows that \(a^2<H\) also rules out a
nonidentity class equal to its inverse.

To construct the form, lift the selected simple root of
\(X^2-X+H\) to \(p^{|r_p|}\) by Newton iteration. Replace a lifted
root \(t_p\) by \(1-t_p\) on negative powers. Combine the residues
by CRT to obtain \(t\bmod a\). The ideal is \((a,\theta-t)\).
Center \(b=1-2t\bmod 2a\) in \((-a,a]\). Its form is
\[
                 [\,a,\ b,\ (b^2+n)/(4a)\,].
\]
For \(a^2<H\) it is already reduced, since the last coefficient
is at least \(H/a>a\). Larger representatives may require ordinary
reduction.

For \(I^h\) choose \(j\) nearest to \(h/D\) and put \(s=h-jD\).
This gives the jump
\[
         [I]^h=[I]^s[J]^{-j},\qquad a=2^{|s|}k^{|j|}.
\]
At the target \(k<2^{31}\) and
\(J_0=\lfloor D/62\rfloor=5357948\).
For \(1\le h\le DJ_0\) the residual vector is nonzero since \(k>1\),
and \(a\le2^{D/2+31J_0}\le2^D<H\). This proves the order bound.
Doubling \(h\) also excludes a nontrivial class equal to its inverse
through \(889935890261044\).

## Halving a class

Suppose \(A(u)^2=A(v)\). Apply the mixed test with residual
\(r=2u-v-jw\). Whenever \(a<H\) we must have
\[
                  2u-v=jw,\qquad v\equiv jw\pmod2.
\]
Thus the target norm, considered up to multiplication by rational
squares, is 1 or \(k\), because \(D\) is even. For \(A(v)=[J]\)
using its defining exponent vector, \(j\) must be odd as \(k\)
is nonsquare. The only possible class of the half in this range is
\([I]^{-D/2}\), a known half from the ideal of \(\theta\).
The corresponding root of \(k\) is \(2^{-m/2}\bmod n\).
Relations outside the norm bound may give other halves.

There is also no common divisor of all coefficients of \(w\).
Here \(D=2\cdot11\cdot15099673\) and \(k\equiv5\bmod6\)
excludes squares. The entire multiplier interval lies strictly
between \(6^{11}\) and \(7^{11}\), and higher powers with exponent
15099673 exceed the interval.

## Direct formulas for modular roots

For a [sieve survivor](sieve.json) take \(d\ge2\) dividing \(m\)
and \(R=2^{m/d}\). Suppose an integer \(C\) has a root represented
by \(P(R)/Q(R)\bmod n\), with \(Q(R)\) invertible, \(P,Q\) integer
polynomials of degree below \(d\), and coefficients bounded in
absolute value by \(B\). Assume
\[
               (k+1)d(1+|C|)B^2<R-1.                 \tag{1}
\]
Then the only possible residues are rational roots \(a\) for
\(C=a^2\), or \(a\,2^{-m/2}\) for \(C=ka^2\) and even \(d\),
allowing both signs of rational \(a\). In particular (1) rules
out a new formula of this kind for \(\sqrt2\), even though every
prime in the block is \(7\bmod8\). For \(d=2,\ |C|\le2^{31}\),
(1) holds through \(B=2^{83048168}\).

To prove this, write \(P^2-CQ^2=\sum_i u_i X^i\) with missing
terms zero. Evaluate the polynomial
\[
                 \sum_{i<d}(ku_i+u_{i+d})X^i
\]
at \(R\). It vanishes modulo \(n\) since \(kR^d\equiv1\).
By (1) every coefficient has absolute value below \(R-1\),
so its value has magnitude below \(R^d\le n\) and is zero.
Successive reduction modulo \(R\) forces all coefficients zero.

Put \(\beta=k^{1/d}>0\). Its degree is \(d\). Indeed
\(m=2^3\cdot3^2\cdot19\cdot37\cdot6563\). The sieve removed
every cube multiplier, and the only nineteenth power in the
interval is \(3^{19}\), excluded modulo six. Squares are already
excluded, and \(2^{37}\) exceeds the block. If the degree were
\(s<d\), the absolute norm of \(\beta\) would be \(k^{s/d}\)
because each conjugate has magnitude \(\beta\). Its integrality
would force every prime exponent of \(k\) to be divisible by
\(d/\gcd(s,d)>1\). Thus \(k=u^\ell\) for some prime
\(\ell\mid d\), contrary to these checks.

The vanishing coefficients give
\(P(\beta^{-1})^2=CQ(\beta^{-1})^2\), and the denominator is nonzero
by degree. The quotient lies in the real field \(\mathbb Q(\beta)\).
Write it as \(\sum_{i<d} a_i\beta^i\) with rational \(a_i\).
Every conjugate is real since its square is \(C\ge0\). These
conjugates are the discrete Fourier transform of \(a_i\beta^i\).
Reality makes this vector symmetric under \(i\mapsto-i\bmod d\).
For \(0<i<d\) and \(2i\ne d\), equality of the paired entries
forces both zero, since \(\beta^{|d-2i|}\) is irrational. Only a
constant and, for even \(d\), a multiple of \(\sqrt k\) remain.
Their product must vanish for the square to be rational.

Finally, the denominator of \(a\) divides \(k\) since \(a^2\)
or \(ka^2\) is integral. Clear these denominators and powers
of \(\beta\) in the quotient identity, then reduce by the monic
polynomial \(X^d-k\). Its zero remainder lets us substitute
\(R^{-1}\bmod n\) for \(\beta\). This proves the residue statement
also on composite inputs.

## Exact controls

The [replay](class_skip.py) compared 244 one-swap formulas and 1,692
longer jumps with repeated multiplication by the ideal over 2.
The eight inputs included two primes and the nonfundamental
discriminant \(-18175=-5^2\cdot727\). Hensel lifting and CRT
were checked against [ordinary composition](../full-order/ideals.py)
on 2,002 mixed products with one extra split prime per input.
All 4,004 class-halving checks matched, including 16 equalities.
Among 22,530 admissible polynomial ratios at degrees 2, 3 and 4,
all 770 small roots had the predicted values. These controls took
0.067 seconds on a low-priority CPU thread. [Recorded results](class_skip.json)

    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B class_skip.py
