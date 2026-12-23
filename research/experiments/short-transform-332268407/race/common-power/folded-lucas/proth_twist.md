# Testing a Jacobi sign hidden by repeated squaring

Two predictor calls and a fair choice between the multipliers **1 and 3**
give an unconditional correlation test for the [Proth block](paired_band.md).
At depth seven, a composite needs a prime factor \(q\equiv1\bmod256\),
\(q\equiv2\bmod3\) to have any positive correlation. A 128-bit prime
multiplier gives a stronger restriction under GRH. At depth 83,078,095
the small pair excludes every composite in expectation without GRH.
That depth alone takes 83,078,095 squarings per label. A useful cheap
predictor and a way to handle the shallow exceptions remain open.
[Scorer and adversarial replay](proth_twist.py)

## Inputs and score

The 7,826,559 surviving Proth candidates have
\[
 n=1+k2^m,\quad k=5^{24}(1+6j)<2^{86},\qquad
 m=332192752,\qquad 0\le j<2^{27}.
\]
They are \(5\bmod12\), hence nonsquares with Jacobi character
\(\chi(3)=-1\). For \(1\le h<m\), set \(B=2^{h+1}\).
Ask a fixed sign predictor \(F\) for \(\chi(t)\) given only \(n,h\)
and \(z=t^{2^h}\bmod n\). On a prime the exact answer is
\(z^{(n-1)/B}\bmod n\), by Euler's criterion. At \(h=1\) this is
quartic residuosity. On the Riesel block even the two opposite roots
have opposite Jacobi signs.

Sample independent uniform units \(t,w\) and an independent twist \(s\).
Write \(H(t)=F(t^{2^h})\), suppressing the public parameters. Score
\[
 S=H(t)H(stw^2)\chi(s).
\]
Use isolated predictor calls with fresh coins or a fixed public table.
The twists and sampling variables stay hidden from the predictor. For
a randomized predictor take \(F\) to mean its conditional expectation.
The scorer can reject a candidate on finding a nonunit with proper gcd.
For a prime twist coprime to \(n\), reciprocity gives
\(\chi(s)=(n/s)\), using only \(n\bmod s\). This saves a large Jacobi
calculation. The trial still needs two chains of \(h\) squarings.

## Exactly which signs survive

Use normalized Fourier coefficients on the unit group.
For every character \(\psi\), averaging \(\psi(w^2)\) leaves one if
\(\psi^2=1\), zero otherwise. Orthogonality in \(t\) gives
\[
 \mathbb E S=\sum_{\psi^2=1}|\widehat H(\psi)|^2
            \mathbb E_s(\psi\chi)(s).
\]
The total squared mass is at most one. Each quadratic character is a
product of local Legendre symbols at distinct primes \(q\mid n\).
On a component \(q^e\), the unit group is cyclic of size
\(q^{e-1}(q-1)\). The kernel of raising to \(2^h\) consists entirely
of squares precisely when \(B\mid q-1\). Otherwise multiplying \(t\)
on that component by a nonsquare in the kernel preserves its label
and flips the local sign. Thus only characters supported entirely
on primes \(q\equiv1\bmod B\) can occur. Conversely, each such
character is a function of the observed label and can be realized
by a table. This also describes worst-case adversaries with factors
available to them.

**Fair twist \(s\in\{1,3\}\).** Its weight is
\((1-\psi(3))/2\). On primes the sole surviving term is the Jacobi
coefficient, giving \(\mathbb E S=(2p-1)^2\) at predictor accuracy
\(p\). On composites, positive mean score requires a supported local
character with \((3/q)=-1\), equivalently \(q\equiv2\bmod3\) since
\(q\equiv1\bmod4\). If present, that single character achieves score
one. Otherwise every table has mean score zero.

**Uniform 128-bit prime twist, conditioned on being a unit.** Assume
GRH for the Riemann zeta function and primitive quadratic characters
of conductors dividing \(n\). The [explicit twist bound](twist_bias.md#explicit-prime-count)
applies since \(n<2^{332192839}\). The score differs from
\(|\widehat H(\chi)|^2\) by less than \(2^{-30}\). In particular,
if any odd-multiplicity prime divisor fails \(q\equiv1\bmod B\),
the absolute mean is below \(2^{-30}\). If all pass, the Jacobi
character itself is attainable and scores one. At 65% prime accuracy,
the modeled chance of a positive score is within \(2^{-31}\) of
54.5%. This compares with at most \(1/2+2^{-31}\) on the covered
composites. Repeated trials would be needed for statistical selection.

## Large-depth guarantee including repeated factors

Writing \(n=sr^2\) with \(s\) squarefree in this paragraph, \(s>1\)
since \(n\equiv2\bmod3\). Evasion in either version requires some
prime \(q\mid n\) with \(q\equiv1\bmod B\). In the GRH version it
must hold at least at every \(q\mid s\). Even when \(r>1\) it suffices
to take just one such \(q\). If \(n\) is composite, both \(q\) and
\(n/q\) are greater than one and congruent to one modulo \(B\).
Write \(n=(1+aB)(1+bB)\) with \(a,b\ge1\). When \(2(h+1)\le m\),
\(B^2\mid n-1\), so \(a+b\ge B\) and \(ab\ge a+b-1\ge B-1\).
Consequently \(n\ge B^3+1\). The bound is attained by \(65\) at
\(B=4\). For this block \(h=110730945\) already makes \(B^3>n\).

The [odd-multiplier divisor exclusion](suffix.md#divisor-exclusion)
strengthens this to \(h=83078095\). With the notation of that proof
take its \(s=83078096,\ L=695,\ 4s-m=119632\). The replay checks its
two sufficient bit inequalities at 86 bits. A proper divisor congruent
to one modulo \(2^s\) would force \(k2^m\) to be a cube, impossible
since \(k\) is odd and \(m\equiv1\bmod3\). The original Proth test
with base 3 remains an exact proof after any statistical screening.

## The obstacle to Gaussian reciprocity at depth one

For a prime \(p=a^2+b^2\), a Gaussian prime \(\pi=a+bi\) gives the
quartic character \(\phi_\pi\) with \(\phi_\pi(t^2)=\chi(t)\).
A primitive representation of a composite \(n=a^2+b^2\) forces
every \(q\mid n\) to be \(1\bmod4\) through \((a/b)^2=-1\bmod q\).
The same quartic symbol with denominator \(a+bi\) gives \(\chi(t)\)
on squares by local multiplication, including multiplicities. All
these composites admit the same perfect Jacobi sign predictor.

The ordinary Gaussian symbol with **rational** denominator \(p\)
uses both orientations. In the embedding \(i\mapsto i_p\bmod\pi\),
its value for \(A(z)+iC(z)\) is
\[
 \phi_\pi\left(\frac{A(z)+i_p C(z)}{A(z)-i_p C(z)}\right).
\]
This follows by conjugating the symbol at the second Gaussian prime.
The ratio has valuation zero at \(z=0\) whenever the first nonzero
Gaussian coefficient has nonzero norm modulo \(p\). An exceptional
coefficient of norm zero immediately supplies a square root of \(-1\)
by dividing its coordinates.

For example, allow a depth-\(u\) decision tree of these Gaussian
queries and ordinary rational Legendre queries. Each rational numerator
and denominator has degree at most \(D\) in \(z=t^2\) on its fixed
branch. Assume the stated coefficient condition for Gaussian factors,
and give the tree only the symbol responses and input-independent advice.
Its absolute correlation with \(\chi(t)\) for uniform units is at most
\[
 4^u(24uD+8)\sqrt p/(p-1).
\]
Indeed, exclude zeros and poles along each path, at most \(8uD\)
unit inputs per path. Each regular leaf indicator expands in powers
of order-four symbols with coefficient absolute sum at most one.
Every resulting product multiplied by \(\phi_\pi(t^2)\) has valuation
two modulo four at \(t=0\). The ordinary Legendre probes add multiples
of four there, and the Gaussian ratios add zero. Replacing denominators
by their cubes inside the character leaves a polynomial with at most
\(8uD+1\) distinct roots. The multiplicative Weil bound applies since
it cannot be a fourth power. Even charging both the omitted inputs
and all first-exception branches gives the displayed bound after
summing over at most \(4^u\) regular paths.

## Replay

The [Python replay](proth_twist.py) checks 4,401 predictor tables,
including all 4,096 sign tables for \(65\) at depth one. It compares
13,203 direct and spectral scores using the tiny pair, an exactly
balanced set of sign representatives, and small prime twists. It also
checks 155 small divisor cases. At \(65\) both exact adversarial maxima
drop from one to zero at depth two. At \(245=5\cdot7^2\), the factor
7 has even multiplicity and both maxima at depth one are one. At
\(665=5\cdot7\cdot19\), using only the sign modulo 5 attains one on
the tiny pair, while the balanced maximum is zero.

    rtk proxy nice -n 19 python3 -B proth_twist.py
