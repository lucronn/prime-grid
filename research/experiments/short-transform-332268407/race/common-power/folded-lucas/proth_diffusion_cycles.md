# A continued-fraction calculation for the signed sum

At the first [eligible position](proth_diffusion_walk.md), \(t=9\),
the 100,000,001-digit candidate is \(1+29\cdot2^{332192807}\).
Its prime bit is the parity of marked entries on **two cycles**.
Setting up both entries took 2.07 CPU seconds at the actual exponent.
Each cycle contains more than \(2^{166096376}\) positions. The
[reflection calculation](proth_diffusion_half.md) halves the number
of ordinary continued-fraction updates. The candidate's primality
remains open. [Replay](proth_diffusion_cycles.py)

## Turning a character sum into a gap of one

Take \(r=(m-3)/2\), \(J=2^r,\ d=4+6t,\ L=dJ^2\) and
\(n=4L+1=1+(2+3t)2^m\). Assume \(r\ge1,\ 2+3t<2^m\)
and nonsquare \(d\). These conditions hold throughout the eligible
list, whose square exceptions were set aside earlier.

The [signed sum](proth_diffusion_signed.md) divided by two modulo
two is the parity of primitive positive representations
\(n=X^2+Y^2\) with \(X\) odd. Indeed a prime \(3\bmod4\) dividing
\(n\) excludes a primitive representation. Otherwise Gaussian
factorization assigns each entire prime power to one of its two
conjugate factors, with assignments paired by conjugation. Units and
signs are fixed by the positive and odd coordinate conventions. This
gives \(2^{\omega(n)-1}\) choices, the same as the half count of
roots of \(-1\). The [absence of proper prime powers](proth_eta_shift_extract.md)
makes this parity an exact primality test.

Set \(a=(X-1)/2,\ b=Y/2,\ c=a+1\). Now \(a>0\), since \(X=1\)
would make \(d\) a square. The equation becomes \(ac+b^2=L\).
Use the symmetric matrix
\[
     F=\begin{pmatrix}a&-b\\-b&-c\end{pmatrix},\qquad
     \alpha=(b+\sqrt L)/a .
\]
A reduced state has \(0<b<\sqrt L\) and
\(\sqrt L-b<a<\sqrt L+b\). This holds for every required pair
because \(\sqrt L>a\) and \(a+1<\sqrt L+b\).
Primitivity of the form, \(\gcd(a,2b,c)=1\), follows from \(c=a+1\).
For the reverse map also check \(\gcd(2a+1,b)=1\), the independent
primitivity condition for the point.

The continued-fraction step uses \(k=\lfloor\alpha\rfloor\),
\(b'=ka-b,\ a'=(L-b'^2)/a,\ c'=a\). It takes the negative of
the form after basis change by \(\left(\begin{smallmatrix}k&1\\1&0\end{smallmatrix}\right)\).
Thus **two** steps preserve the proper equivalence class. Each class
is one two-step cycle, by the reduction theorem for indefinite binary
quadratic forms. Equivalently, the purely periodic quotients of
properly equivalent forms have tails related by an even shift. The
translation and negative reciprocal generators of the modular group
preserve tail parity. Inversion alone reverses it.

## Lifting all the classes together

The [positive-definite construction](proth_eta_lattice.md) had
\(J\) separate slopes per base class. Here the Pell automorphisms
identify many of them. Start with any primitive determinant \(-dJ^2\)
form. Put an odd diagonal entry first, shear the second vector to make
\(J\mid b\), then divide it by \(J\). This gives an integral
primitive form \(G\) of determinant \(-d\), since \(J^2\mid c\).
Normalize its entries to \(a\) odd, \(b,c\) even. Each primitive
restriction of index \(J\) contains a vector with odd first coordinate.
It contains \(J\mathbb Z^2\), so the possible sublattices have bases
\((1,u),(0,J)\) with \(u\bmod J\). All are primitive by the odd
leading coefficient and invertibility at odd primes.

Every proper equivalence of restrictions extends to a proper
equivalence of their ambient forms. In fact put
\(K=\left(\begin{smallmatrix}0&-1\\1&0\end{smallmatrix}\right)G\).
For a sublattice \(\Lambda\) as above,
\(\Lambda+K\Lambda=\mathbb Z^2\). Its index divides both \(J\)
and the odd determinant of the columns \(v,Kv\) for \(v=(1,u)\).
The rational change of basis intertwines the two operators \(K\),
so it identifies the ambient lattices.

The proper automorphisms are \(xI+yK\), \(x^2-dy^2=1\). Indeed
they commute with \(K\), whose minimal polynomial is \(X^2-d\).
Integrality of the off-diagonals and of the difference of diagonal
entries forces \(y\) integral by \(\gcd(a,2b,c)=1\), then \(x\)
is integral. Up to sign these are powers of the least positive Pell
unit \(\epsilon=x+y\sqrt d>1\). Its action shifts a slope by
\[
       u'-u=\frac{y(a-2bu-cu^2)}{x+yb+ycu}\pmod J .
\]
The multiplier of \(y\) is odd. In \(\epsilon^j=x_j+y_j\sqrt d\),
\(\nu_2(y_j)=\nu_2(y)+\nu_2(j)\) for \(j>0\), by the binomial
expansion at odd powers and \(y_{2j}=2x_jy_j\) with \(x_j\) odd.
Thus each base class gives exactly \(g=\gcd(J,y)\) lifted classes,
represented by \(0\le u<g\). The program generates these directly.

Every odd value represented in a lifted class has the same residue
modulo eight. For an odd lead \(a\), complete the square using
\(aF(X,Y)=(aX-bY)^2-LY^2\) and \(8\mid L\). A marked form has
even \(b\), so its odd diagonal is 3 modulo four by
\(a(a+1)\equiv0\bmod4\). One continued-fraction step negates odd
values modulo four. Therefore exactly half the classes can be skipped.

## Two explicit starting states

For \(d=58\) the base has 12 reduced states in two cycles of sizes
7 and 5. The Pell unit is \(19603+2574\sqrt{58}\), giving two
lifted classes per base class. The four odd residues are all realized
at \(J\ge4\) by leading coefficients \(1,3,29,7\), with respective
middles \(0,2J,0,3J\) translated by multiples of their leads.
These define primitive forms since the only potentially common odd
factor, 29, divides \(L\) just once. The two viable residues are
3 and 7. At \(r=166096402\) the exact integer square root
\(B=\lfloor\sqrt L\rfloor\) gave \(B\bmod116=39\). The reduced
starting states and first digits are

| Lead | Middle | Digit bits | Low 64 bits of digit in hex |
| ---: | --- | ---: | --- |
| 3 | \(B-1\) | 166,096,405 | 21a6ec4cb1c65e79 |
| 7 | \(B-6\) | 166,096,404 | a0b540b3279e287c |

The replay checked \(L=B^2+\delta\) modulo two small primes and
\(0<\delta\le2B\) for the integer square-root remainder. Neither
starting entry is marked. At \(J=32\), the first cycle contains
both \((487,20)\) and \((295,388)\) and the second contains neither.
The two marks cancel, so a flag for the mere existence of a mark
would misclassify the composite \(237569\).

## Skipping a range of states at once

The full-size \(\delta\) has 166,096,405 bits. A mark needs
\(a(a+1)\ge\delta\) because \(b\le B\). This excludes over
\(2^{83048188}\) distinct states on **each** viable cycle even
without traversing them.

To count a certified subset take \(K=2^{41524098}\) and
\((A,C)=(3,2)\) or \((7,3)\), \(E=(58-C^2)/A\).
Choose odd \(K<u<2K\), even \(0<v\le K/16\), \(\gcd(Au,v)=1\).
Set \(a=Au^2-2Cuv-Ev^2\) and choose the largest \(b\le B\)
congruent to \(J(Au-Cv)/v\bmod a\). The identity
\((Au-Cv)^2-58v^2=Aa\) gives the norm congruence.
We have \(a=A\bmod8\), \(2K^2<a<28K^2\) and
\(a(a+1)<\delta\). These states are reduced and primitive.
Equal states would give \(a\mid A(uv'-u'v)\), forcing the
determinant to vanish by size and the vectors to agree by primitivity.

Of \(K^2/64\) choices at most a third have \(A\mid v\).
The other exclusions cost at most
\(\sum_{j\ge3,\ j\ {\rm odd}}^{K/16}(K/(2j)+1)K/(32j)\).
Here the sum of inverse squares is at most \(1/9+1/6\) by integral
comparison, and the harmonic sum is below \(1+\log K\). More than
\(K^2/256\) survive. Separate small checks used \(J=2^{46}\)
and \(K=32,64,128\). This count concerns intermediate states.
It supplies no extra exclusion of a candidate.

## Cost of traversal and shared digit storage

In a two-step cycle of length \(s\), the product of its \(2s\)
complete quotients is a norm-one unit of the order with radicand
\(L\). Its \(\sqrt d\) coefficient is divisible by \(J\), so this
product is at least \(\epsilon^{J/g}\). Each quotient is below
\(2\sqrt L\). For 58 this gives \(s>2^{166096376}\), as derived
in the [half-period calculation](proth_diffusion_half.md). Across
the whole family \(d<2^{29}\) and \(\epsilon>2\), so the sum of
viable cycle lengths per candidate is greater than
\[
           \frac{g}{2}\frac{J}{2g(r+17)}
           =\frac{J}{4(r+17)}>2^{166096372}.
\]

Sharing digit strings across candidates still requires many distinct
blocks. Put \(U=2^{r+15}\). For two distinct primitive reduced states
let \(\alpha,\beta\) be their complete quotients. They differ since
the primitive minimal polynomial fixes the state and \(L\).
For the second polynomial \(P\), the product
\(a^2 P(\alpha)P(\bar\alpha)\) is a nonzero integral resultant,
where \(a\) is the first lead. All polynomial coefficients have
absolute value below \(2U\) and \(-1<\bar\alpha<0\).
Hence \(|P(\alpha)|>1/(24U^3)\). For
\(|\alpha-\beta|\le1\), expansion at \(\beta\) gives
\(|P(\alpha)|<4U|\alpha-\beta|\). Thus all separations exceed
\(1/(96U^4)\). A common prefix of \(w\) digits implies distance
at most \(1/F_w^2\le2^{2-w}\) by the convergent denominator bound.
Consequently \(w=4(r+15)+10=664385678\) digits suffice for
uniqueness across all the candidate cycles.

For a single \(L\), directly rationalizing the difference gives
separation \(>1/(32L^2)\) since the conjugate numerator has
magnitude below \(8L\) and the two leads multiply to less than \(4L\).
This gives the shorter window \(4r+20\) for \(d=58\).

Over the 4,798,646 eligible candidates there are more than
\(2^{166096394}\) distinct windows at the two-step starts.
A binary concatenation of existing strings introduces at most \(w-1\)
new length-\(w\) substrings across its join. Starting from single
digits requires over \(2^{166096364}\) concatenations to display all
these windows. Even if only one full period per cycle is output,
30 further doublings per output suffice to include every cyclic
window. Each period has at least two digits and distinct periods need
distinct outputs. The original grammar therefore still requires
over \(2^{166096359}\) concatenations. These bounds cover storing
full periods. Direct calculation of the parity has a separate cost.

## Checks

All 101 scaled inputs at \(m=5,7,9,11\) matched independent enumeration
of reduced states, direct circle points and FLINT primality. There
were 414 viable classes, 5,388 viable states and 87 primitive pairs.
On 31 inputs at \(m=11\), all 6,052 length-42 windows were distinct.
For \(d=58,\ J=8192\), the single-modulus test distinguished 36,554
windows. The timing groups below each have 13 nonsquare-\(d\)
positions among \(0\le t<16\). They also match base-3 Proth proofs.

| \(m\) | Viable classes | States visited | Two-step cycles, CPU ms | Direct circles, CPU ms |
| ---: | ---: | ---: | ---: | ---: |
| 13 | 46 | 1,664 | 0.621 | 0.123 |
| 17 | 46 | 6,606 | 1.993 | 0.446 |
| 21 | 46 | 26,474 | 8.340 | 1.555 |
| 25 | 46 | 105,608 | 38.834 | 10.813 |

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_cycles.py
~~~

One low-priority Apple M4 thread used 3.57 seconds of user CPU,
3.69 seconds elapsed and 391,331,840 bytes maximum resident size
including rebuilding the selection mask. The [transfer experiment](proth_diffusion_transfer.md)
tests computing the parity without generating a period.
