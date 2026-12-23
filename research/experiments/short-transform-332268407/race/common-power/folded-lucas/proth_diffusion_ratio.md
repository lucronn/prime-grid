# The first normalized ratio has degree 16 and sparse support

Write \(w(n)\) for binary popcount. For the ratio
\(R=C_0^3(S\mathcal A)/C_0^3\mathcal A\) below,
\[
 \boxed{[t^n]R=0\ \text{if }w(n+2)>6,\qquad
        [t^n]R=1\ \text{if }w(n+2)=6.}
\]
All other cases can be read by a 145-state binary automaton
with linear dimension 15. Given the set positions of \(n+2\),
a query needs at most six positions and skips long binary runs.
The three individual coefficients \([t^{u2^D}]R\) for
\(u=5,21,29\) vanish at every \(D\ge5\).
The unnormalized product still includes its denominator.
[Replay and coefficient functions](proth_diffusion_ratio.py)

## One Laurent formula

Use the [inverse theta product](proth_diffusion_ghost.md)
\(\mathcal A(x)=\prod_{d\ {\rm odd}}\phi_d(x)\),
\(S(x)=x^2+x^8+x^{32}+\cdots\) and
\(C_0\sum a_i x^i=\sum a_{2i}x^i\). Set
\[
 \psi(x)=\phi_1(x)=\mathcal E(x)^{-L(1)},\quad
 f(t)=\sum_{j\ge0}\psi_{8j}t^j,\quad
 g(t)=\sum_{j\ge0}\psi_{8j+6}t^j,\quad
 S_0(t)=\sum_{i\ge0} t^{4^i}.
\]
All factors beyond \(\phi_1\) have exponents divisible by eight.
They cancel from the ratio. Since \(S(x)=x^2+S_0(x^8)\),
\[
            R(t)=S_0(t)+t g(t)/f(t).
\]
This is the same first factor as in the
[upper-edge calculation](proth_diffusion_tag_edge.md).

Let \(E_j(t)=\sum_{w(n)=j}t^n\) and define
\[
       A=E_1,\qquad B=E_2,\qquad C=A^2 B+A E_3+E_4 .
\]
The formula used for the whole series is
\[
 \boxed{\begin{aligned}
 J&=t+t^2+t^3+A+t^2B+AB+(1+t+B)C,\\
 R&=S_0+t^{-2}J .
 \end{aligned}}                                                    \tag{1}
\]
In particular \(J f=t^3g\). A finite certificate for this identity
is given below.

Every term of \(t^2R\) is supported on integers of weight at
most six by subadditivity of popcount. At weight six only \(BC\)
can contribute. In its expansion \(A^2B^2\) has weight at most
three. At weight six there can be no carries in either \(AB E_3\)
or \(B E_4\). The former has \(6!/(1!2!3!)=60\) assignments of
the set bits, and the latter has \(\binom62=15\). This gives
the two support tests.

## Certifying (1) by a short product

Use the first three 2-typical Witt coordinates of
\(\mathbf W=\sum_{i\ge0}[t^{2^i}]\), with \(F\) the coordinatewise
square. The elementary symmetric polynomials of the summands
\(t^{2^i}\) are the \(E_j\). The first three Witt coordinates
of their Teichmüller sum are \(A,B,C\). Indeed, for elementary
symmetric functions \(e_i\) the lifted ghost equations give
\(e_1,-e_2,-e_1^2e_2+e_1e_3-e_4\), then reduce modulo two.
From \(\mathbf W=F\mathbf W+[t]\) one gets
\[
 A^2=A+t,\qquad B^2=B+tA^2,\qquad
 C^2=C+t A^2(A^2+B^2),\qquad S_0^2=S_0+A.                     \tag{2}
\]
For the third equation the third coordinate of
\((a,b,c)+[t]\) is \(c+a^3t+at^3+abt\) in characteristic two.
Use \(a=A^2,b=B^2\) and \(A^4+t^2=A^2\).

Over \(K=\overline{\mathbf F}_2(t)\) let
\(L=K(A,B,C)\). The [single-factor Witt argument](proth_diffusion_template.md)
gives a cyclic degree-eight field and puts the eight normalized
residue series
\[
      N_i=\frac{\sum_{j\equiv i\bmod8}\psi_j t^j}{\psi(t)}
\]
in \(L\). Its proof works for any odd exponent of \(\mathcal E\).
Translations by Witt constants act on the residues by all shifts.

### Bounds on poles

We record explicit bounds to determine how many initial
coefficients prove the identity. Use pole orders at a place
above infinity normalized so \(t\) has pole order one. For
a Witt vector write \(H\) for the maximum of zero and the pole
order of coordinate \(i\) divided by \(2^i\), over all indices.
The Witt addition and negation polynomials are homogeneous for
these weights, so addition is bounded by the larger \(H\).
Multiplication by a 2-adic integer obeys the same bound by
repeated addition at each finite length. Frobenius doubles \(H\).
Thus \(F\mathbf W=\mathbf W-[t]\) gives
\(2H(\mathbf W)\le\max(H(\mathbf W),1)\), or \(H(\mathbf W)\le1/2\).
At finite places the very same argument gives zero.

Use the lifted expansion
\(\psi((1+z)t)/\psi(t)=\prod_{n\ge1}\mathcal E(c_n z^n)\)
from equations (4) and (5) of the
[Witt calculation](proth_diffusion_template.md), now with
\(\mathbf W\) in place of \(\mathbf S\). For \(n=2^v d<8\),
\(d\) odd, the logarithmic coefficient divided by \(d\) is an
integral linear combination of \(F^j\mathbf W\) with
\(j\le v+\operatorname{bitlength}(n-1)\) at length \(v+1\).
The respective bounds for \(n=1,\ldots,7\) are
\(0,2,2,4,3,4,3\), giving \(H\le2n\) throughout.
The same coefficient is
\[
               \sum_{i=0}^{v} 2^i c_{2^i d}^{\,2^{v-i}} .
\]
Here one may use the Teichmüller lifts of the binary \(c\)'s,
since \(v-i\) squarings give the needed precision. The term
\(2^i[z]\) has coordinate \(i\) equal to \(z^{2^i}\) and
all other coordinates zero. Induction in \(n\) bounds the
pole order of each binary \(c_n\) by \(2n\). The earlier terms
have \(H\le2^{v-i}\cdot2(2^i d)=2n\), and the last one has
\(H\) equal to the positive part of the pole order of \(c_n\).
The same calculations keep every coefficient regular at finite
places.

The coefficient of \(z^j\) in the resulting product has pole
order at most \(2j\). Changing basis to \((1+z)^i\bmod z^8\)
therefore bounds every \(N_i\) by 14. Equation (1) gives
a bound of three on the pole order of \(J\) by the weights
of \(A,B,C\).

### From a finite comparison to the identity

Consider \(V=J^8N_0+t^{18}N_6\) in \(L\). It is integral at
finite places and each conjugate has pole order at most
\(24+14=38\) at infinity. Its norm is a polynomial of degree
at most \(8\cdot38=304\). At the formal branch above zero,
\[
              \psi(t)V=(J f+t^3 g)^8.
\]
The replay checks \(J f=t^3g\bmod t^{1024}\) by direct binary
Artin–Hasse multiplication. Already 39 terms suffice, since
\(8\cdot39>304\). Every other conjugate is regular at zero,
so the norm vanishes identically. Thus \(V=0\), proving (1).

## Exact degree and minimal polynomial

The field \(K(S_0)\) has degree four and Galois group the
additive group of \(\mathbf F_4\), by the separable polynomial
map \(t=S_0^4+S_0\). Its intersection with \(L\) is \(K(A)\).
It contains that quadratic field, and a common quotient of
the cyclic group of order eight and the elementary abelian
group of order four has order at most two.
Thus \([L(S_0):K]=16\).

An involution on this compositum fixes \(A,B\), and acts
by adding a bit to each of \(C,S_0\). Indeed the only
involution of the cyclic degree-eight group translates the
last Witt coordinate, and the translations on \(S_0\) fixing
\(A\) are by zero or one. Changing \(C\) adds
\(t^{-2}(1+t+B)\) to \(R\), with a pole at zero.
Changing only \(S_0\) adds one. No nonidentity involution
fixes \(R\). Every nontrivial subgroup of a 2-group contains
an involution, proving degree **16**.

For a nonnegative integer \(a\), write
\(p_a(t)=\sum_{i:\ {\rm bit}_i(a)=1}t^i\). The monic minimal
polynomial of \(R\) is
\[
              t^{-10}\sum_{j=0}^{16}p_{a_j}(t)Y^j,
\]
with coefficients listed in ascending \(Y\)-degree,
\[
 (a_0,\ldots,a_{16})=
 (2096,202,155,325,1765,334,634,0,197,11,831,0,820,0,0,0,1024).
\]
The replay substitutes (1) by Horner's rule and reduces via
(2) to zero exactly in the Laurent polynomial ring. The
degree proof gives minimality.

## Reading an individual coefficient

To take a binary section \(C_r\), replace \(A,B,C,S_0\) by
\[
 A^2+t,\qquad B^2+t A^2,\qquad
 C^2+t(A^4+A^2 B^2),\qquad S_0^2+A^2+t
\]
respectively. Then \(C_r(t^j f^2)\) is zero for \(j\ne r\bmod2\)
and \(t^{(j-r)/2}f\) otherwise. Reduce again by (2). Starting
at (1), closure gives exactly 145 states. Reading binary digits
from low to high and then the constant term gives the desired
bit. The replay computes the span over \(\mathbf F_2\) of the
output vectors under both transitions. Its dimension is 15
and its vectors distinguish all 145 reachable states.

With \(\Pi=AC+AB+tB+tAB\), the zero-digit orbit satisfies
\[
         C_0^6R=C_0^8R=S_0+A+\Pi,\qquad C_0^7R=S_0+\Pi.
\]
The replay verifies these symbolic equalities and checks
multipliers \(5,21,29\) at depths 5, 6 and 7. Hence their
coefficients vanish from depth 5 onward.

The replay function `sparse_bit` takes the increasing set positions
of \(n+2\). When there are fewer than six, subtraction of two
only clears the lowest set bit above position zero and fills
the intervening positions with ones. Each constant-digit run
can be skipped by cycling a single transition on the finite
state set. This also handles exponents written with enormous
gaps between set positions.

## Counting the remaining support

Write \(W_u(D)=\#\{0\le n<u2^D:[t^n]R=1\}\).
For \(D\ge9\), put \(b=D-9\). The count is exactly
\[
       4 W_u(D)=\sum_{j=0}^6 a_j\binom bj+\epsilon(-1)^b .
\]

| \(u\) | \(a_0\) | \(a_1\) | \(a_2\) | \(a_3\) | \(a_4\) | \(a_5\) | \(a_6\) | \(\epsilon\) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 1085 | 998 | 756 | 436 | 168 | 36 | 4 | −1 |
| 5 | 4843 | 3718 | 2236 | 972 | 280 | 48 | 4 | 1 |
| 21 | 15299 | 9586 | 4616 | 1616 | 384 | 56 | 4 | 1 |
| 29 | 18507 | 10922 | 4988 | 1676 | 388 | 56 | 4 | 1 |

For each automaton state count the ones among its first \(u\)
coefficients. Each doubling replaces that vector by the sum
of its two pullbacks along the binary transitions, now over
the integers. By Cayley–Hamilton the sequence satisfies a
monic recurrence of order at most 145. The proposed formula
has annihilator \((X-1)^7(X+1)\) of order eight. Their
difference is killed by the product, so the 153 consecutive
matches for each label in the replay prove the formula.

At \(D=332192801\), the count below \(29\cdot2^D\) is
**1866417605974559941490324902249388165108777485993**.
The support is polynomial in \(D\), yet this count still
precludes literal enumeration for the convolution with the
unnormalized denominator.

The direct quotient and the two coefficient readers agree
through degree 1021. One low-priority thread used 0.0336 CPU
seconds in the script, 0.36 seconds elapsed and 35,733,504
bytes peak resident memory.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_ratio.py
~~~
