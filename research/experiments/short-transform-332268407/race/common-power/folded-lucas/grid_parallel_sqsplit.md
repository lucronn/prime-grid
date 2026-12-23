# Six simultaneous splitting conditions at prize size

An explicit degree-64 polynomial gives **4,294,967,264 distinct
candidates**, each over 111 million digits. Every prime divisor
exceeds four million and belongs to just **one of 64** equally sized
sets of reduced residue classes. At an eligible prime outside the
scale, 64 parameter residues give a multiple of that prime. The
resulting local multiplier in the Bateman–Horn model is only
**1.0022438 to 1.0022502** relative to ordinary numbers of the same
size after the same small-prime screen.

A separate finite theorem covers sampling an integer together with
simultaneous square roots. For six roots the chance of a prime is
at most \(2.372\cdot10^{-7}\) per uniform tuple. It even covers
prescribed first and last million bits. Four roots allow a million
decimal digits at each end. The theorem uses exact character sums
and a sieve inequality. The polynomial's own prime rate remains a
prediction. [Offline replay](grid_parallel_sqsplit.py)

## An algebraic family

Put \(B=4000000\), \(P=\prod_{q\le B}q\) over primes, and take
\[
 d=(-1,6,5,7,11,13),\qquad
 F(X)=\prod_{\epsilon_i=\pm1}
       \left(X+\sum_{i=1}^6\epsilon_i\sqrt{d_i}\right).
\]
The six squareclasses are independent by their prime factors and sign.
The field has degree 64. Independent automorphisms change the signs
and give 64 distinct conjugates because the radical monomials are
linearly independent. Consequently F is irreducible and integral.

The 10,208-bit absolute discriminant of F, stripped of prime factors
through B, is \(5011561^4\,111229561^2\). The replay builds F by
replacing a polynomial G with
\(G(X+\sqrt d)G(X-\sqrt d)\), computes the resultant with its
derivative, and checks this remainder by repeated gcds. Both extra
primes satisfy all six splitting conditions. Set
\[
 M=P\cdot5011561\cdot111229561,\qquad
 N(t)=M^{64} F(t+1/M),\qquad 32\le t<2^{32}.
\]
All values are integral and congruent to one modulo M. The sum
of the five real radicals is below 15. Pairing conjugates at i
gives strictly increasing positive quadratic factors, each between
\((16M)^2\) and \((2^{33}M)^2\). M has 5,766,968 bits. The digit
counts are between 111,106,001 and 111,106,579 by interval logarithms.

At a prime q outside M the reduced roots are all distinct. Frobenius
on each radical changes its sign exactly when the radicand is a
nonsquare modulo q. Thus there are precisely 64 roots in the base
field when all six symbols are positive, zero otherwise. The
translation by \(1/M\) preserves the count. This proves the divisor
restriction without any additional test on the generated values.
Direct enumeration of all residues at 146 small primes of good
reduction gave three sets of 64 roots and 143 empty sets for F.
The huge coefficients need only their factored description for these
calculations. No full primality decision on N was made.

## Finite comparison for generating the roots

Keep the first two radicands \(-1,6\). Add either \(5,7\) or
\(5,7,11,13\), optionally doubling each added radicand independently.
Call the number of radicands k, put \(D=2^k\), and use
\(L=24\prod_{\ell}\ell\) over the added odd primes. Choose one
radicand list per progression. For an integer \(n=5\bmod24\)
coprime to L, the symbols at \(-1,6\) are positive and \((2/n)=-1\).
Doubling an added radicand can therefore enforce a positive symbol.
This choice uses only \(n\bmod L\).

Use an interval \((X,X+Y]\), \(X\ge10^{100000000}\), with
\(\beta=Y/X\le1\). Fix a progression \(n=r\bmod m\) such that
\(L\mid m,\ \gcd(r,m)=1\), all primes in m are at most B, and all
chosen symbols at r are positive. For the indicated b require
\(m\le2^b,\ \beta\ge2^{-b}\). Compare two laws.

* Draw a uniform integer in the interval and progression free of
  prime factors through B. Let its prime probability be \(p_0\).
* Draw a uniform tuple of such an integer and one modular square
  root of each radicand. Let its prime probability be p.

| k | D | L | b | Bounds on p | Absolute cap on p | Independent draws needed for 50%, at least |
|---:|---:|---:|---:|---|---:|---:|
| 4 | 16 | 840 | 3,322,000 | \(1.000411 p_0\le p\le1.000668 p_0\) | \(2.402\cdot10^{-7}\) | 2,885,709 |
| 6 | 64 | 120,120 | 1,000,100 | \(1.001109 p_0\le p\le1.002286 p_0\) | \(2.372\cdot10^{-7}\) | 2,922,206 |

For a fixed million-digit decimal prefix take its full interval,
and for the suffix take \(m=\operatorname{lcm}(10^{1000000},840)\)
and a compatible residue. For a binary prefix and suffix use the same
description with \(2^{1000000}\) and 120,120. Open versus closed prefix
endpoints makes no difference since the endpoints are divisible by
the base. The bounds also hold for disjoint unions of such cells
with the same k and a separate compatible choice of radicands in
each. Every prime contributes exactly D tuples. The prime and tuple
counts add across cells.

This strengthens the [fixed-field asymptotic comparison](grid_norm_sampling.md)
in these cases to explicit intervals, large moduli and an absolute
prime-probability bound. The sampling measure matters. An integer
with j distinct prime divisors that all split gets \(D^j\) tuples
by simple lifting and CRT. A generator giving each distinct
qualifying integer equal probability would have different weights.

### The Euler factors

Let \(a(n)\) count the tuples over n, zero when a prime through B
divides n. Write \(\Gamma\) for the D product characters generated
by the k quadratic symbols. On units modulo L this is a group of
D distinct characters. Among residue classes coprime to L precisely
\(1/D\) have all signs positive. This also follows from the exact
equal-frequency check below. Write
\[
 R=\prod_{q\le B}(1-1/q),\qquad
 A_q(s)=\begin{cases}
    1+Dq^{-s}/(1-q^{-s}) & q>B\text{ split},\\
    1 & \text{otherwise}.
 \end{cases}
\]
The untwisted Dirichlet series \(\sum a(n)n^{-s}\) factors as
\(\prod_{\chi\in\Gamma} L(s,\chi)\) times a correcting product.
At \(q\le B\) remove all local factors. At \(q>B\), writing
\(z=q^{-s}\), the corrections are
\[
 H_q=\begin{cases}
 (1+(D-1)z)(1-z)^{D-1} & \text{split},\\
 (1-z^2)^{D/2} & \text{otherwise}.
 \end{cases}
\]
The second line uses the equal numbers of positive and negative
characters at a nonsplit prime. The product converges absolutely for
\(\Re s>1/2\). Its residue after restoring the L-functions, at
\(s=1\), is
\[
 C=C_0\prod_{q>B}H_q(1),\quad
 C_0=\frac{\varphi(L)}L
 \prod_{\chi\ne1,\ \chi\in\Gamma} L(1,\chi)
 \prod_{q\le B}\prod_{\chi\in\Gamma}(1-\chi(q)/q).
\]
For a nonprincipal character the sum of a period is zero, so
\(L(1,\chi)=-L^{-1}\sum_{j=1}^L\chi(j)\psi(j/L)\) by the digamma
series. The replay groups terms by their signs at \(-1,2,3\) and
the added odd primes. Each of the \(2D\) sign patterns occurs equally
often on the units. A Walsh transform gives every required character
sum. With bit one encoding a negative sign, for a choice of doubled
primes write v for the pattern with negative signs at 2, 3 and those
added primes. The split patterns are zero and v. The character masks
orthogonal to v give precisely \(\Gamma\).

For one residue class modulo L,
\(\sum_{q>B}1/(q(q-1))\le B^{-2}+1/(LB)\) by comparison with the
integer progression and the integral of \(1/(x(x-1))\).
Put \(h=\varphi(L)(B^{-2}+1/(LB))\). At a split prime
\(0\le-\log H_q(1)\le D^2/(2q(q-1))\) by
\(\log(1+x)\ge x-x^2/2\) and the geometric bound for
\(-\log(1-x)-x\). Elsewhere the numerator bound is \(D/2\).
Thus
\[
                         C_0e^{-Dh}\le C\le C_0 .
\]
The replay evaluated all 20 choices with 128-bit intervals and
verified \(C>0.0368\). It found \(R=0.0369329093348052\ldots\).

### Keeping a finite error bound

For a character \(\lambda\bmod m\) twist by \(\lambda(n)\).
If \(\lambda\) is induced by a character in \(\Gamma\), the original
series is unchanged on its support. Otherwise all D characters
\(\lambda\chi\) are nonprincipal modulo m. The same correction
uses \(z=\lambda(q)q^{-s}\). The only poles across the twists in
\(\Re s>1/2\) come from the D identical untwisted copies. They
each have residue C.

On \(\Re s=3/4\) every nonprincipal L-function is bounded by
\(8m^{1/4}|s|\) by cutting at its period and bounding partial sums
in the tail by m. For the untwisted copy use modulus L. The principal
factor is \(\zeta(s)\prod_{q\mid L}(1-q^{-s})\), bounded by
\(2^9m^{1/4}|s|\) from the integral of the fractional part and at
most six omitted primes. The full correcting product has modulus
at most
\[
       \exp(4D B^{1/4}+D^2/\sqrt B)<2^{17000}.
\]
Indeed use \(\sum_{n\le B} n^{-3/4}\le4B^{1/4}\). Above B use
\(\log|1+z|\le\Re z+|z|^2/2\) on the linear factors of the split
correction, whose linear terms cancel. The nonsplit correction also
obeys the resulting \(D^2/(2q^{3/2})\) bound.

To bound the sharp interval on both sides let
\(\epsilon=\beta 2^{-24},\ l=D+1,\ \eta=\epsilon/l\).
Take U to be the sum of l independent uniform variables on
\([0,\eta]\). Use the weight \(\Pr(a<t e^{-U}\le b')\) at
\(t=n/X\). The inner interval \((a,b']\) is
\((1,(1+\beta)e^{-\epsilon}]\) for a lower bound and
\((e^{-\epsilon},1+\beta]\) for an upper bound. The weights
sandwich the interval indicator. Their Mellin transforms are
\[
       W(s)=\frac{(b')^s-a^s}{s}
               \left(\frac{e^{\eta s}-1}{\eta s}\right)^l .
\]
Both \(W(1)\) differ from \(\beta\) by at most \(2^{-22}\beta\).
On the same vertical line
\(|W(s)|\le3(2^{32}/\beta)^l|s|^{-l-1}\).

Mellin inversion and a shift from 2 to \(3/4\) now give an error at
most \(2^{20000}X^{3/4}m^{D/4}\beta^{-D-1}\) per twist. The integrand
decays at least quadratically in height throughout the shift by the
same partial-sum bounds. Averaging with character orthogonality
retains this error. Each pole contributes with positive sign since
r is split. Relative to \(Y/\varphi(m)\) the error is at most
\[
          2^{20000}X^{-1/4}m^{D/4+1}\beta^{-D-2}<2^{-18000}.
\]
Both choices of b satisfy the last inequality. Consequently the
tuple count is within relative \(2^{-21}\) of \(DCY/\varphi(m)\).

For ordinary screened labels the count is
\(RY/\varphi(m)\) with additive error at most the primorial through
B, by a full CRT period on the progression. Its bit length is below
six million. Since every prime gives D tuples, the multiplier
on \(p_0\) lies between \((1\pm2^{-20})R/C\). This gives the two
relative bounds in the table even when a cell contains no prime.
[Brun–Titchmarsh](https://doi.org/10.1112/S0025579300004708)
bounds the number of primes by \(2Y/(\varphi(m)\log(Y/m))\).
Dividing D times this bound by the lower tuple count gives the
absolute caps and the independent-draw counts.

### Applying the local factors to the explicit polynomial

For the degree-64 norm use the undoubled radicands. If \(\nu(q)\)
counts roots of N modulo q, the Bateman–Horn multiplier relative to
ordinary screening through B is
\[
 \prod_{q>B}\frac{1-\nu(q)/q}{1-1/q}
 = \frac{R}{C}\prod_{q>B} A_q(1)(1-\nu(q)/q).
\]
This identity also follows by taking the Euler products from
\(s>1\) to one. The residual product is absolutely convergent.
At an ordinary split q its factor is \(1-D(D-1)/(q(q-1))\).
The two extra primes in M each contribute \(1+D/(q-1)\).
Every other factor is one. Removing the two extra factors, the
product lies between \(1-(D-1)h\) and 1 by the split residue count.
Substituting the certified C interval gives
\(1.0022438\) to \(1.0022502\). Using the resulting factor as a
prime probability multiplier for this polynomial is heuristic,
especially in a limited parameter range.

## Small controls

On \(2^{28}\le n<2^{28}+2^{22}\) take \(n=5\bmod24\) coprime to
all primes through 13. There were 100,563 labels including 27,008
primes. Select the doubled radicands by the symbols of n. The
replay independently factored these small labels to count the
support and simultaneous roots modulo global sign changes.

| Roots | Distinct supported labels | Prime share of labels | Root tuples modulo signs | Prime share of tuples |
|---:|---:|---:|---:|---:|
| 4 | 28,921 | 93.39% | 62,896 | 42.94% |
| 6 | 27,374 | 98.66% | 54,464 | 49.59% |

For an actual polynomial comparison take \(32\le t<4128\).
Use the first two or four radicands and scales 30,030 or
15,613,828,230 respectively, each covering its discriminant.
For each generated label choose an independent pseudorandom control
of the same bit length congruent to one modulo its scale.
After the four-million screen the two-root family had 391 primes
among 980 survivors and the controls had 297 among 770. The four-root
family had 107 probable primes among 1,562 and its controls 41 among
805. These small samples use different sizes and scales from the
degree-64 construction.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_sqsplit.py
~~~
