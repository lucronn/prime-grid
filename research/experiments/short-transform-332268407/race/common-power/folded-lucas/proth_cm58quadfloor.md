# Quadratic floor reciprocity and the missing Gauss frequencies

For \(n=1+58S^2,\ S=2^u s,\ u\ge1\), take \(s>0\) odd and prime
to three. With \(a=1\) or \(-58\), an exact bit on the
[prize pool](proth_diffusion_fareypool.md) is
\[
 \boxed{\ \sum_{x=1}^{(n-1)/2}
 \left(\left\lfloor\frac{x^2-a}{n}\right\rfloor
      -\left\lfloor\frac{x^2-a-1}{n}\right\rfloor\right)\pmod2\ } .
\]
It uses integer floors on a full half interval without an input
factorization, gcd test or [modular inverse](proth_cm58salie.md).
The sum before reduction equals \(2^{\omega(n)-1}\). Each term
selects \(x^2=a\bmod n\), the two targets have the same number
of roots by \((58S)^2=-58\bmod n\), and opposite roots pair.
At the prize exponent proper prime powers are excluded.

Two possible shortcuts stall. Floor multiplication transports the
point being tested by an invertible map. Evaluating only the
primitive Gauss frequencies gives exactly the same contribution
for every squarefree input. A concrete ambiguity below persists
even with all primitive values, every squared Gauss value and
the unshifted floors to 128 bits. [Integer replay](proth_cm58quadfloor.py)

## Floor multiplication

Put \(R(y)=\#\{x\bmod n:x^2=y\bmod n\}\) and
\[
 F_A(c)=\sum_{x=0}^{n-1}\left\lfloor\frac{A x^2-c}{n}\right\rfloor,
 \qquad C=(n-1)(2n-1)/6 .
\]
For a unit \(A\bmod n\), the adjacent difference is
\(F_A(c)-F_A(c+1)=R(A^{-1}c)\). The bit above uses half the
difference at \(A=1,\ c=a\), so it needs the full sums modulo four.
For any positive integer \(m\) the multiplication formula is
\[
 F_{mA}(c)=\sum_{j=0}^{m-1}F_A\left(\left\lceil\frac{c-jn}{m}
                                                   \right\rceil\right).
\]
Apply \(\lfloor mz\rfloor=\sum_{j=0}^{m-1}\lfloor z+j/m\rfloor\)
to each summand, then round the numerator before dividing by \(n\).
If \(m\) is a unit modulo \(n\), subtract the same expression at
\(c+1\). All but the unique term with \(m\mid c-jn\) cancel.
Its new threshold is \(m^{-1}c\bmod n\).
Negative multipliers are covered by
\(F_{-A}(c)=-n-F_A(1-c)\).

If \(B/A\) is a square unit, multiplication by its square root
permutes the residues, giving \(F_B(c)-F_A(c)=(B-A)C\).
In particular \(F_{-58}(c)-F_1(c)=-59C\).
Combining this with multiplication leaves an adjacent difference
at a square-unit multiple of the old threshold. Iteration preserves
the same root count. A linear term in the quadratic can also be
removed by completing the square, since \(2A\) is a unit.

## All exact-order contributions

Let \(e_n(t)=\exp(2\pi i t/n)\) and \(G(k)=\sum_x e_n(kx^2)\).
For any \(a\) coprime to \(n\), the contribution to \(R(a)\)
from additive frequencies of exact order \(d\mid n\) is
\[
 \frac1n\sum_{n/\gcd(k,n)=d} G(k)e_n(-ka)
                         =\mu^2(d)(a/d).                       \tag{1}
\]
Indeed the left side equals \(d^{-1}\sum_{x\bmod d}c_d(x^2-a)\)
with \(c_d\) the Ramanujan sum. Expand it as
\(c_d(t)=\sum_{r\mid(d,t)}r\mu(d/r)\). This gives
\(\sum_{r\mid d}\mu(d/r)R_r(a)\), using the root count modulo
\(r\). For each odd prime \(p\), this count at every positive
power is \(1+(a/p)\) by simple lifting. The first differences
are \((a/p)\) at the prime and zero at higher powers, proving (1).

For either target \(a=1,-58\), every squarefree order contributes
one. At a squarefree composite the two endpoint orders \(1,n\)
therefore give precisely the prime prediction two. The other
\(2^{\omega(n)}-2\) orders supply the entire correction modulo four.
A queried frequency of intermediate order would itself expose a
proper divisor by a gcd. The identity leaves open methods for
summing the frequencies together.

## An ambiguity for dyadic lifts

Suppose \(n=pq,\ p<q\) distinct primes, \(b\ge2\), with
\[
          p,q\equiv1\bmod2^b,\qquad p\equiv q\bmod2^{b+1}.
\]
Write \(\chi_p(y)=(y/p)\). The actual distribution is
\(R=(1+\chi_p)(1+\chi_q)\). Compare the auxiliary array
\[
 \widetilde R(y)=1+\chi_p(y)\chi_q(y)+[q\mid y]-[p\mid y].
\]
This array is one at zero and takes only zero and two elsewhere.
On units it is two exactly at Jacobi sign \(+1\). It is invariant
under negation and all square-unit multipliers. In particular
\(\widetilde R(1)=\widetilde R(-58)=2\), while both actual counts
are four. Its total mass is \(n+p-q\), congruent to \(n\)
modulo \(2^{b+1}\).

The difference \(\widetilde R-R\) is a sum of a period-\(p\)
function and a period-\(q\) function. Hence the Fourier transform
\(\widetilde G\) agrees **exactly** with \(G\) at every primitive
frequency. This includes the corresponding completed quadratic
Gauss sums with arbitrary linear terms at unit leading coefficient.
At order \(p\) the new value is \(-q\) and at order \(q\) it is
\(p\), by summing the indicator terms. The true squares at these
orders are \(q^2p\) and \(p^2q\) by the prime Gauss formula.
Consequently at every frequency
\[
 \widetilde G(k)^2\equiv G(k)^2=n\gcd(k,n)\pmod{2^b}.
\]
Both transforms are real, so this also preserves their squared
magnitudes to that precision.

Use least residues \([\,\cdot\,]_n\). The completed floor formula
and its auxiliary version are
\[
 F^{(V)}_A(c)=AC-c-\frac1n\sum_{y\bmod n}V(y)[Ay-c]_n,\qquad
 V=R,\widetilde R ,
\]
where \(1/n\) exists modulo \(2^b\). The true value is \(F_A(c)\).
For either array of mass \(M\), symmetry gives
\(F^{(V)}_A(0)=AC-(M-1)/2\). These unshifted values agree
modulo \(2^b\) for every unit \(A\). Adjacent differences give
\(V(A^{-1}c)\) at the same precision because \(M\equiv n\).
All the square-unit, sign and multiplication identities hold for
the auxiliary version too. For multiplication put
\(c_j=\lceil(c-jn)/m\rceil\) and use the pointwise identity
\[
        \sum_j [u-c_j]_n=[mu-c]_n+c-\sum_j c_j .
\]
The constant correction in the floor formula cancels modulo
\(2^b\) by \(M/n\equiv1\). Thus those identities and observations
admit both bits at this same input. An exact total mass or
additional information at nonunit arguments can distinguish the
arrays. The obstruction is specific to the stated observations.

## Controls

Sixteen labels with \(S\le48\) gave 355,424 half-interval terms
per version. Both sums matched the factor counts and the ten
primes. Integer Ramanujan sums on odd \(d\le511\), with admissible
targets among \(1,2,3,-58\), verified 930 instances of (1),
including 154 vanishing contributions.

At \(S=28,\ n=45473=37\cdot1229\), all 45,473 entries were
checked. The residues of \(F_1(0),F_1(1),F_1(2)\) modulo four
were \((0,3,3)\) for the actual array and \((0,3,1)\) for the
auxiliary one. The replay verified 104 floor multiplication
comparisons, the sign and square-unit identities, and selected
cyclic convolution entries for the Gauss squares.

Two larger examples use \(p=1+k2^b,\ q=n/p\). FLINT certified
both primes in each row and exact division checked the product.

| \(b\) | \(u\) | \(s\) | \(k\) | Bits of \(p,q\) |
|---:|---:|---:|---:|---:|
| 27 | 122 | 81950203 | 129 | 35, 269 |
| 128 | 160 | 2808044939098893856111048255050193451830699 | 21 | 133, 476 |

The first row has the target multiplier index \(i=13657855\)
at a reduced exponent. The second uses an enlarged multiplier.
Both obey the Proth size inequality. The replay took 0.141
internal CPU seconds, 0.22 elapsed seconds and 36,405,248 peak
resident bytes on one thread. GPU use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_cm58quadfloor.py
~~~
