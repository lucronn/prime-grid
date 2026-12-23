# Complete Fourier shells at a fixed start

## Protocol · 2026-12-18

Test the last [phase proposal](quadratic_spectrum.md) on
the [original one-layer family](quadratic_single.md). Use
the exact radial windows at one fixed signed slope. Give
each method the complete accepted input and the existing
wheel. The output is the parity of the positive
representation count. Count work shared across the full
13,332,059 slots. Retain the same proof, replay and
233.276-day selection allowance. No additional prime
labels, target-size arithmetic or full wheel construction.

1. Include every orientation and divide by 16 only on the
   isolated target shell. Try to express the dyadic Fourier
   coefficient using only the two quadratic values of its
   frequency numerator. Check small denominators, even
   numerators, odd unit twists, and all signs. Test the
   prime-researcher proposal to use a scalar square root
   in the local real subfield and two binary Gauss sums
   in place of a four-coordinate lift. Compare with
   independent finite residue sums, including exact
   signed comparisons when the reduced answer is zero.
2. Treat the odd determinant indicator and the alternative
   sum over projective right kernels separately. Compare
   local character sums with explicit masks on small
   primes and composite moduli. Search for two equal
   shells giving different individual coefficients.
   Sum with exact multiplicities from relative ideals
   and compare against every integral shell through
   squared length 128, including missing shells, common
   divisors, the zero determinant and powers of two.
3. Count distinct nonzero central shell coefficients.
   Test whether the aggregate central weight can nevertheless
   be dropped. Bound the absolute contribution of **one
   entire shell** uniformly over all frequencies using both
   Bessel factors and explicit divisor bounds. Price the
   precision and number of distinct shells needed to
   round a representation count, allowing arbitrary
   selection and sharing across slopes. Test broad and
   narrow windows and distinguish exact truncation from
   other uses of the phases. Reject direct enumeration
   if the number of required shells alone is prohibitive.
4. Compare a complete finite Fourier inversion on tiny
   one-layer inputs against direct positive representation
   counts. Charge setup, all query work and label recovery.
   Use low-priority single-threaded checks. A reduction
   confined to one frequency or to one local mask earns
   no end-to-end discovery credit.

### Closed phase and truncation controls

Use the index-64 neighborhood \(\exp(8i\mathbb Z_2[\sqrt2])\)
so that the sine series used below is strictly inside its
convergence radius. Test reduced dyadic conductors from
1 through 512 by a finite fallback, then 1,024 through
8,192 by the scalar formula. Compare exact signed
histograms against all compatible residue lifts at
\(h=64,128\) on fixed small vectors and planted support
examples. Test the even nonunit branch at conductor
1,024 on the full norm circle and include odd CRT twists.
Require the formula to handle all larger conductors by
proof. Test a separate bound by the product of the two
Bessel envelopes and a divisor sum over odd common factors.
Use one upper bound covering every nonzero shell, even if
the largest are selected by an oracle. For the finite
inversion control use exact modular masks, a finite physical
box and both possible parity outputs. Compare the spectrum
with the complete real-space count on every nonempty and
empty example in the chosen small range.

### Extension after the exact finite inversion

Group all directions with a common absolute norm, including
infinitely many real unit multiples, and take absolute
values. Try to prove a uniform \(2^{-83045000}\) cap per
nonzero integer norm at the full period. Reindex each
term after removing the forced powers of two and the odd
common divisor used in the local sum. Test whether *all*
resulting norms through \(2^{109350000}\) together have
weight below \(2^{-3500}\). Count the relevant fourfold
divisors by summation and verify the assignment to unit
orbits on small vectors. Allow both odd masks and any
choice of the retained norms. Keep separate the work of
a symbolic summation across different norms.

### Refinement using the missing odd restrictions

After the first reduced-norm sum passed, reimpose the
determinant condition separately at each real unit power.
Count the balanced generators modulo the odd divisor on
each dyadic size range, using only a box for small ranges.
Test the proposed rise to \(2^{110730000}\) with a target
absolute contribution below \(2^{-500}\) after pooling.
Check the determinant density and the need to transform
it again at each power on the same small moduli.

## Fixed-start identity

Use \(X=2^{166096422}, h=2^{55365475}, T=\sqrt X/h=2^{27682736}\)
and \(P_0=h^2/2\). The odd modulus \(J\) can be \(Lm\)
at a particular slope of magnitude \(m\), the common
wheel \(L\), or 1. Write \(z=Zs\) for the prescribed
signed ordinate. At an accepted input
\(A\equiv-1\bmod h^2,\ hJ\mid z,\ (A,z)=1\).
In \(\mathcal O=\mathbb Z[\zeta_8]\) the relative norm of
the vector \(x=(a,b,c,d)\) in the power basis is
\[
 x\bar x=Q(x)+rD(x),\qquad r=\sqrt2,\quad
 Q=a^2+b^2+c^2+d^2,\quad D=a(b-d)+c(b+d).
\]
Write \(\mathcal N(x)=Q(x)^2-2D(x)^2\) for the absolute
norm. The [orientation calculation](quadratic_single.md)
identifies the number of positive \(x_1^2+8x_2^2=A^2-2z^2\)
representations with one sixteenth of the unrestricted
count \(Q=A,D=z\).

Choose a smooth polar weight \(F(x)=f((Q-A)/h^2,(D-z)/(hJ))\)
with \(0\le f\le1,\ f(0,0)=1\), compactly supported in
\((-1,1)^2\). Take the periodic masks
\[
 B(x)=[Q(x)\equiv-1\bmod h^2,\ D(x)\equiv0\bmod h],
 \qquad E(x)=[D(x)\equiv0\bmod J].
\]
An alternative to \(E\) counts the projective right
kernels of the [two-row matrix](quadratic_reverse.md)
modulo \(J\). At the isolated target \(Q=A\) is a unit
at each odd divisor of \(J\), giving exactly one kernel.
The two masks therefore give identical extracted counts.
The periods are \(P_0,J\), respectively. For each mask
use normalized Fourier coefficients on its period. With
\(e(t)=\exp(2\pi i t)\) and negative signs in the transforms,
Poisson summation gives the unrestricted count as
\[
 \sum_{w\in\mathbb Z^4}
 \widehat F(w/(P_0J))\,
 \widehat B(J^{-1}w)\,\widehat E(P_0^{-1}w).
\]
Here the inverses are in the opposite periods. The masks
are even, and the compact smooth weight gives absolute
convergence. Thus signs of both mask transforms can be
reversed. All later bounds on absolute contributions are
**before** dividing by 16.

The real transform is common on a shell
\(U=Q(w), V=D(w)\). The two orthogonal planes have radii
\(\sqrt{(Q\pm rD)/2}\). Angular integration gives the
product of two \(J_0\) factors, each at \(2\pi\) times
the product of the corresponding real and frequency
radii. The volume element after angular integration is
\(\pi^2\,dQ\,dD/\sqrt2\). At the center, the
[endpoint intervals](quadratic_single.md) give
\[
 A-\sqrt2|z|\ge X(3/(8R)-2R\sqrt2/2^{55})>2^{-26}X,
 \qquad R=13332059 .
\]
The window costs less than \(h^2+\sqrt2 hJ<2^{-28}X\),
so throughout it both radii exceed \(2^{-14}\sqrt X\). In particular
\(\widehat F(0)<28h^3J\).

## A local formula using only the shell

At two the extension is totally ramified. With
\(\pi_2=1-\zeta_8\) the \(\pi_2\)-valuation of a nonzero
\(w\) is
\[
 v_2(\mathcal N(w))=\min(2v_2(U),1+2v_2(V)).
\]
The two exponents have opposite parity, so equality of
the two quadratic values fixes this valuation exactly.
For any \(w'\) on the shell, \(w'/w\) is a local unit of
relative norm one. Multiplication by it preserves \(Q,D\),
the dyadic mask and the dot product by polarization.
This proves equality of the **complex coefficient**
on the full shell, including nonprimitive numerators.

The mask has density \(2/h^3\). The \(h^2\) unrestricted
seeds follow by including all 16 orientations in the
[seed count](quadratic_reverse.md). Each gives one linear
constraint on the lift modulo \(h/2\). Divide out the
density and consider the resulting conditional mean.
Remove \(2^t\) from all coordinates with
\(t=\min(v_2(\mathcal N(w))\mathbin{\mathrm{div}}4,\log_2P_0)\),
and put \(P=P_0/2^t\). At \(P=1\) the mean is one. For the
rest of this section use \(w,U,V\) for the reduced vector
and its quadratic values, absorbing the odd unit twist
into \(w\). The [scalar evaluator](quadratic_shell_phase.py)
uses at most two one-dimensional Gauss sums for \(P\ge256\).
In all cases the mean has modulus at most \(128/P\).

### Reduction to local circles

In \(\mathcal R=\mathbb Z_2[r]\) use the valuation
\(\nu(r)=1\). Conditional on \(B\), write
\(x\bar x=-1+h^2s+rh t'\) with \(s,t'\) uniform and
independent in \(\mathbb Z_2\). To see this, lift the
digits of \(Q,D\) starting with each seed. The two rows
for the next digits of \(Q/2,D\) are \(x,\nabla D(x)\)
modulo two, independent since the first has three odd
entries and the second two. At every higher step each
pair of digits has four preimages. The law at a given
relative norm is invariant under all norm-one units.
These act transitively by division of two units.

A change of \(h^2s\) can be undone by a real square root
congruent to one modulo \(h^2/2\), so it does not affect
the character. Pass from the circle of norm \(-1\)
to the one of norm \(-1+rh t'\) by multiplication by
\(L(t')=\sqrt{1-rh t'}\). At \(P\ge256\) we have
\(h\ge32\), and \(L\) is itself a square in \(\mathcal R\)
by the convergent binomial series. The character at
\(y=w\bar x\) uses the rational coefficient of its real
part divided by \(P\). The following calculation first
uses norm \(-1\), then restores \(L\).

### The 64 neighborhoods and their cancellation

The norm-one subgroup congruent to one modulo eight is
\(\exp(8i\mathcal R)\). Indeed the convergent logarithm
and exponential identify the anti-invariant part of
\(8\mathcal O_2\) with this group. Its index is 64,
by counting \(Q=1\bmod16,\ D=0\bmod8\) on the \(8^4\)
residues and lifting by the two independent rows.
Equivalently, multiply the 64 classes at norm \(-1\)
by the inverse of any exact local point on that circle.
Integrate over each coset with uniform parameter in
\(\mathcal R\).

Put \(P=2^p,\ p\ge8\), \(u=r\operatorname{Re}y,\ v=r\operatorname{Im}y\).
Both lie in \(\mathcal R\). For primitive \(w\) the valuation
of \(u^2+v^2=-2(U+rV)\) is at most five, so at least one
of \(u,v\) has valuation at most two. A coset contains a
real point precisely when \(u\ne0\) and \(v/u\in8\mathcal R\),
by the tangent and arctangent series there. In every other
coset \(l=\nu(v)<6+\nu(u)\), hence \(l\le7\). The leading
residue of \(v\) is constant on that coset. Translate the
angle by \(\tau=r^{2p-1-l}\in8\mathcal R\). The change
of \(u\) is
\(-v\tau\equiv r^{2p-1}\bmod r^{2p}\).
For the quadratic error one needs
\(\nu(u)+2\nu(\tau)-2\ge2p\). At the closest case
\(p=8,l=7\) we have \(\nu(u)\ge2\), and all higher
terms vanish to the required order. Since the coefficient
of \(r\) in \(u\) is the character numerator, this shift
reverses its sign and the whole coset cancels.

The only survivors therefore contain the two roots
\(C=\pm(C_0+rC_1)\) of \(C^2=-(U+rV)\). Both really
belong to the orbit if a root exists, since \(C/y\)
is then an integral norm-one unit by the valuation test.
The root test starts with \(\nu(U+rV)=0\) or 2, rejecting
odd valuation. Remove \(r^2\) if needed. A unit
\(v_0+rv_1\) is a square precisely when
\(v_1=2d,\ v_0\equiv1+2d^2\bmod8\).
For a square \((a+rb)^2\), \(a\) is odd and \(ab=d\),
which gives necessity. Conversely the odd root of
\(s^2-v_0s+2d^2=0\) lifts uniquely and is \(1\bmod8\).
Set \(a=\sqrt s,\ b=d/a\). The solver lifts \(a=1+4j\)
through the nonsingular equation \(j+2j^2=(s-1)/8\).

### Two scalar Gaussian factors

Around a real root use
\(\cos(8z)=1-32(\sin(4z)/4)^2\).
The map \(z\mapsto\sin(4z)/4\) is the identity plus a
strictly contracting integral power series on \(\mathcal R\).
It permutes every residue grid, so preserves Haar measure.
The binary quadratic in the remaining character is
\[
 C_0 a^2+4C_1 ab+2C_0 b^2.
\]
Write \(m_0=p-5,\ \Delta=C_0^2-2C_1^2\), and
\(g_j(z)=2^{-j}\sum_{a\bmod 2^j} e(za^2/2^j)\) for odd
\(z\). For even \(j\ge2\) it equals
\(2^{-j/2}(1+i^z)\). For odd \(j\ge3\) it equals
\(2^{(1-j)/2}e(z/8)\). These follow from the sums at
two and three bits and cancellation of the odd indices
by translation by \(2^{j-2}\) for \(j\ge4\).
Completing the binary square gives
\[
 G(C)=
 \begin{cases}
 g_{m_0}(-C_0)g_{m_0-1}(-\Delta/C_0),& C_0\text{ odd},\\
 g_{m_0-1}(-b)g_{m_0-1}(-(2b^2-C_1^2)/b),
      & C_0=2b,\ b\text{ odd},\\
 2^{-(m_0-2)},&4\mid C_0.
 \end{cases}
\]
In the last two lines \(C_1\) is odd. In the last line
the remaining form is \((b/2)x^2+C_1xy+b y^2\) at level
\(m_0-2\). Translation of the high bits forces even
coordinates, giving a factor \(1/4\) per two levels.
The one-bit mean is \(1/2\).

Restoring \(L\) leaves \(G\) unchanged by a square change
of variables. The rational component becomes
\[
 (CL)_0=C_0-h C_1t'-(h^2/4) C_0t'^2\bmod P.
\]
Higher terms vanish by \(P\le h^2/2\). Since \(t'^2-t'\)
is even, the average over \(t'\) is zero unless
\(P\mid h(C_1+(h/4)C_0)\). When this condition holds the
normalized answer is \(2\operatorname{Re}(e(C_0/P)G(C))/64\).
Thus the absolute mean is at most \(4/P\) at \(P\ge256\).
For \(P\le128\) the trivial bound one suffices for \(128/P\).

The small fallback constructs any local representative.
For each factor \(1-\zeta_8\) to remove from the vector,
divide its relative norm by \(2-r\), taking
\((U,V)\mapsto(U+V,U/2+V)\). Lift the remaining unit
norm by the two independent rows, then restore the
removed factors. A lift continued to infinite precision
would give the prescribed exact local norm. Only the
bits through \(P\) enter the character. For each of at
most \(128^2\) base residues the final constrained lift
is a linear character sum. This also works at conductors
below eight using the eight-grid. All divisions and
root-of-unity reductions in the coefficient comparisons
use integers.

## Odd transforms and exact multiplicity

Let \(c_q\) be the Ramanujan sum. The normalized transform
of the determinant indicator is
\[
 \widehat E(w)=\frac1J
 \sum_{\substack{b\mid J\\ b\mid w}}
 \frac{c_{J/b}(D(w/b))}{(J/b)^2}.
\]
To derive it expand \([D=0]\) in additive characters,
grouped by reduced denominator \(q=J/b\).
The change to \((a,c)\) and \((b_0-d_0,b_0+d_0)\)
is invertible at odd moduli and \(D\) is a dot product.
Summing the first pair forces the second pair, giving
\(q^{-2}\) and a phase with numerator
\(-j^{-1}D(w/b)/2\) at each unit \(j\bmod q\).
The half and the CRT unit square do not change the
Ramanujan sum. The lift from \(q\) requires \(b\mid w\).

For the kernel version write \(c=\gcd(J,w)\).
At \(p^a\parallel J\), put \(l=v_p(c)\). The number
of directions in whose annihilator \(w\) lies equals
\[
 \begin{cases}
 p^a+p^{a-1},&l=a,\\
 p^l [p^{a+l}\mid D(w)],&l<a .
 \end{cases}
\]
Indeed, after removing \(p^l\), one primitive row
fixes the line modulo \(p^{a-l}\) and the determinant
decides if the other row lies on it. Every compatible
line has \(p^l\) lifts. The coefficient is the product
of these numbers divided by \(J^2\), since each kernel
imposes two independent linear congruences. In particular
\(q=J/c\) must divide \(D(w/c)\). This argument also
handles zero rows. For \(J=3\), the vectors \((3,0,0,0)\)
and \((1,2,0,2)\) both give \((U,V)=(9,0)\).
The determinant and kernel transforms in units of
\(1/81\) are respectively \((33,36)\) and \((6,9)\).
Using \(U,V\) alone on individual odd frequencies fails.

### Counting by common divisor

Put \(W=U^2-2V^2>0,\ c_p=v_p(\gcd(U,V)),\ n_p=v_p(W)\).
The number of unrestricted integer vectors in the shell is
\[
 R(U,V)=8
 \prod_{p\equiv1(8)}(c_p+1)(n_p-c_p+1)
 \prod_{p\equiv3,5(8)}(c_p+1)
 \prod_{p\equiv7(8)}[c_p,\ n_p-c_p\ \text{both even}].
\]
For a real prime ideal the relative extension obtained by
adjoining \(i\) splits at odd norm \(1\bmod4\), and is inert
at norm \(3\bmod4\). In the first case its exponent can
be distributed in either direction, giving exponent plus
one choices. In the second the exponent must be even.
For \(p=1,7\bmod8\) the two exponents in the real field
are \(c_p,n_p-c_p\). For \(p=3,5\bmod8\) the single
exponent is \(c_p\). The unique ramified ideal at two
admits just one allocation. All of the resulting ideals
are principal by the [Minkowski argument](quadratic_collision.md).
A generator's relative norm differs from \(U+rV\) by
a totally positive unit, a power of \((1+r)^2\), so a
real unit adjusts it. There are eight norm-one units
by \(Q=1\).

The number divisible by \(b\) in every coordinate is
\(R(U/b^2,V/b^2)\) if both divisions are integral, and
zero otherwise. Subtract larger contents in decreasing
divisor order to get the exact cells for \(\gcd(J,w)\).
This makes both odd transforms summable on the entire
shell. The multiplicity formula requires the prime
exponents. In the small checks these are obtained by
trial division of the small norms. A cheap way to obtain
them at arbitrary sizes is still required.

## A count of nonzero modes and the mass they carry

Use \(M=h/4=2T^2,\ w=t(1,3,-2,-1)\) for odd \(t\le TJ/64\)
coprime to \(J\), at frequency \(w/(hMJ)\). The values
\((15t^2,0)\) are all distinct. The dyadic square root
of \(-15t^2\) is odd, the other coordinate is zero and
the phase gate holds. The two conjugate contributions
cannot cancel. Each is a nonzero element of
\(\mathbb Q(\zeta_8)\) times a \(P\)-th root with odd
exponent, \(P=hM\), and the ratio of the two root factors
has order \(P/2>8\). All vectors on this shell are
primitive at primes of \(J\), since their \(Q\) has
valuation at most one there. Both odd coefficients
are positive. The real transform has positive real part
since \(\|\xi\|_2\sqrt X\le\sqrt{15}/128\) and
\(\|x\|_2\le2\sqrt X\) on the window. This gives
\(T\varphi(J)/128\) distinct nonzero shells,
\(2^{27682729}\) at \(J=1\) and more than \(2^{51822798}\)
at \(J=Lm\), using the [split wheel bounds](quadratic_spectrum.md).

Yet even all nonzero modes with
\(\|\xi\|_\infty\le 1/\sqrt X\) have negligible absolute
weight. Write them with denominator \(hMJ\), \(M\mid h/2\)
minimal. The [dual compatibility calculation](quadratic_reverse.md)
requires \(M\mid D(w)\) and gives normalized dyadic
weight at most \(64/M^2\). Equivalently sum the affine
lifts first. Orthogonality forces \(w=fr\bmod M\) with
odd \(f\) at \(M>1\), and \(f^2=-Q(w)\bmod2M\) leaves
at most four roots. This argument uses all orientations.

In an odd term put \(q=J/b,\ v=w/b,\ K=Mq/T\).
The determinant transform is bounded by
\((Jq^2)^{-1}\sum_{e\mid q,\,e\mid D(v)} e\)
via the Ramanujan sum formula. The kernel transform is
bounded by 16 times the same charge using \(b=c,e=q\),
since \(\prod_{p\mid J}(1+1/p)<16\). Now \(Me\mid D(v)\).
Skip \(K<1\). The [fixed determinant count](quadratic_reverse.md)
bounds the number of \(v\ne0\) by
\(65K^2(1+\log K)(1+8K^2/(Me))\).
Apart from the common density \(2/(h^3J)\), the charge
per \(M,q,e\) is at most
\[
 4160(1+\log K)
 \left(\frac{e}{T^2}+\frac{8Mq^2}{T^4}\right)
\]
with the additional factor 16 for the kernel mask.
Sum using \(\sum_{q\mid J}q^i\tau(q)\le16J^i\tau(J)\)
for \(i=1,2\), and \(\tau(J)\le2^{1031752}\) from
the 1,031,727 squarefree factors of \(L\) and \(m<2^{25}\).
The volume, logs, number of dyadic denominators and
constants cost at most 85 bits. With
\(\log_2 J<24228025\) the absolute central total is below
\(2^{-5877583}\). Counting the modes alone would greatly
overstate their importance to exact parity.

## A uniform bound even when the largest shells are known

Use the raw period \(P_0J\). Write \(w=2^t b v\), where
\(t\) is the capped content at two defined above and
\(b\mid J\) is the odd term divisor. Use \(P=P_0/2^t\),
\(n=\mathcal N(v)>0\). Both odd masks can be bounded by
summing \(16b/J^2\) over \(b\mid\gcd(J,w)\).
The real frequency is \(b v/(PJ)\).
For \(x>0\), \(|J_0(x)|\le\min(1,4/\sqrt x)\).
For instance split the integral over \([0,\pi]\)
at distance \(1/\sqrt x\) from each endpoint for \(x\ge1\)
and integrate by parts on the middle two half-intervals.
At the two embeddings the product of the absolute
magnitudes of \(v\) is \(\sqrt n\). Thus the product of
Bessel factors is bounded by
\[
 \frac{2^{18}PJ}{b\sqrt X\,n^{1/4}}.
\]
The estimate applies at every point in the window, even
if one argument is small.

For one fixed raw shell let \(W=\mathcal N(w)\),
\(C=\prod_{p\mid J}p^{\min(v_p(J),\lfloor v_p(W)/4\rfloor)}\).
Every relevant \(b\mid C\). Put \(d=C/b\) and
\(n_0=W/(2^t C)^4\), so \(n=n_0d^4\). The representation
formula bounds the number at this reduced shell by
\(8\tau(n)^2\). Uniformly,
\(8\tau(n_0)^2\le 2^{280} n_0^{1/4}\), since for
\(p\ge256\), \((e+1)^2\le4^e\le p^{e/4}\), and
each of the 54 smaller primes costs less than five
extra bits by the finite maximum. Moreover
\[
 \sum_{d\mid C}\frac{\tau(d^4)^2}{d}
 \le\prod_{p\mid J}(1-1/p)^{-25}<2^{100}.
\]
Here \((4j+1)^2\le{j+24\choose24}\) follows by comparing
successive ratios. Combining this with the volume, density,
\(128/P\) and both frequency estimates gives, per entire
nonzero shell, the absolute bound
\[
 2^{5+1+7+18+4+380}/\sqrt X=2^{-83047796}.
\]
There is no further dyadic denominator count because the
raw shell fixes the capped valuation at two.

### Even one absolute norm may contain infinitely many shells

Group all \(w\) of one positive \(W\). After reduction to
\(n\) there are at most \(\tau_4(n)\) principal ideals
by the degree-four local Euler factors. Their generators
are related by the eight roots of unity and powers of
\(\epsilon=1+\sqrt2\). This follows by taking relative
norms of units as in the multiplicity proof. For one
representative the embedding magnitudes are
\(n^{1/4}\epsilon^{\pm(j+\theta)}\) on its orbit, where
\(-1/2\le\theta<1/2,\ j\in\mathbb Z\).
Set \(A_0=b\sqrt X\,n^{1/4}/(PJ)\).
The two Bessel bounds are each at most one and respectively
\(2^9(A_0\epsilon^{\pm(j+\theta)})^{-1/2}\).
On \(|j+\theta|\le\log_\epsilon\max(1,A_0)\) the product
costs \(2^{18}/A_0\), for at most
\(1+2\log_2^+A_0\) terms. Each outer tail decays
geometrically from at most \(2^9/A_0\). Thus the sum
over the whole orbit costs at most
\(2^{24}(2^{28}+\log_2 n)/A_0\). Even in this grouping
no sign cancellation is required.

Including the eight roots of unity and local factors,
the charge for this \(n,b,t\) is at most
\[
 \frac{2^{44}(2^{28}+\log_2 n)\tau_4(n)}{\sqrt X\,n^{1/4}} .
\]
For \(n=n_0d^4\), the log factor is below
\(2^{30}n_0^{1/20}\) since \(d\le J\).
Also \(\tau_4(n_0)\le2^{2064}n_0^{1/5}\), by
\({e+3\choose3}\le4^e\) at primes at least 1,024 and
\((1-2^{-1/5})^{-4}<2^{12}\) at the 172 smaller primes.
Finally
\[
 \sum_{d\mid C}\tau_4(d^4)/d
 \le\prod_{p\mid J}(1-1/p)^{-35}<2^{140}.
\]
Every monomial of degree \(4j\) in four variables is
a product of \(j\) of the 35 degree-four monomials.
This proves the coefficient inequality. The **entire
absolute norm** therefore contributes less than
\(2^{44+2064+30+140}/\sqrt X=2^{-83045933}\).

## Cost of retaining every shorter norm

First sum the last orbit estimate over all reduced
\(n\le Y=2^{109350000}\), all \(b\mid J\) and all \(t\).
For ordered factors bound the sum over the last by
\(\sum_{k\le x}k^{-1/4}\le(4/3)x^{3/4}\). This gives
\[
 \sum_{n\le Y}\frac{\tau_4(n)}{n^{1/4}}
 \le(4/3)Y^{3/4}(1+\log Y)^3.
\]
With fewer than \(2^{27}\) dyadic choices and at most
\(2^{1031752}\) divisors, the absolute contribution is
below \(2^{-3777}\) per slope.

One can remove the divisor-count loss from large ranges.
Take \(Y=2^{110730000}\), bin
\(R\le n^{1/4}<2R\) dyadically and choose the balanced
representative \(v_0\) of each unit orbit. Its coordinates
have absolute value below \(4R\). At step \(j\) impose
the odd restriction on \(\epsilon^j v_0\). When \(R\ge J\)
the number of possibilities satisfying
\(e\mid D(\epsilon^j v_0)\), for \(e\mid J\), is at most
\(2^{17}R^4/e\). Indeed multiplication by the unit is a
bijection modulo \(e\). In the dot product coordinates
the density is \(E[\gcd(x_1,x_2,e)]/e\le16/e\) by summing
over divisors and using \(\sum_{d\mid e}1/d\le16\).
Each residue has at most \((9R/e)^4\) lifts in the box.

Relative to the earlier \(b/J^2\) weight the determinant
mask may be charged by \(\sum_{e\mid q,\ e\mid D}e/q\),
where \(q=J/b\). Its combined residue cost is at most
\(\sum_{q\mid J}\tau(q)/q\le\prod_{p\mid J}(1-1/p)^{-2}<256\).
For the kernel version take the actual greatest common
divisor \(b\) and \(e=q\), incurring at most
\(16\sum_{q\mid J}1/q<256\). The powers removed at two
are units in either odd test. Applying the congruence
only once before balancing would be invalid.

The sum over \(j\) of the supremum of the Bessel product
on each bin is below \(2^{47}PJ/(b\sqrt X R)\).
Use the same split with \(A_0\) replaced by
\(b\sqrt X R/(PJ)\), widening the central interval by
one on each side to cover every \(\theta\). It has fewer
than \(2^{28}\) terms, with the same geometric tails.
This permits the residue count at **each** \(j\) before
summing the envelope. For \(R<J\) drop the residue test,
charge \((9R)^4\) vectors and use the old divisor bound.
The two parts are bounded respectively by
\[
 2^{150}Y^{3/4}/\sqrt X\le 2^{-561},\qquad
 2^{150+1031752}J^3/\sqrt X<2^{-9332234}.
\]
The 150 bits cover the volume, density, dyadic decay, odd
weights, box counts, orbit envelope, dyadic contents and
sum of the geometric \(R^3\) bins. Even summing over the
whole block costs less than \(2^{-536}\). This rules out
obtaining the integer correction from all such shorter
terms by ordinary truncation.

## What this rules out for exact parity

The constant Fourier mode is simple. For the determinant
mask it contributes to the representation count
\[
 \frac{\pi^2}{8\sqrt2}\left(\int f\right)
 \sum_{q\mid J}\frac{\varphi(q)}{q^2}.
\]
For the kernel mask replace the sum by
\(\prod_{p\mid J}(1+1/p)\). Both factors are below 16.
For a window of total width \(1/16\) on each axis the
constant term is below \(1/16\). A prime gives one
representation. Even with an oracle for which terms
to retain and exact real integrals, a sum of at most
\(2^{83045933}\) different nonzero absolute norms adds
less than \(1/16\) after the division by 16. Rounding
gives zero at that prime.

For broader translated windows use common \(J=L\) or
\(J=1\) across all slots so their constant terms agree.
Two different true parities imply a gap of at least one
in the integer counts. Two approximations certified to
absolute error below \(1/4\) must therefore differ by
more than \(1/2\). Even choosing different subsets for
each slot, at most the same number of retained norms
per slot gives a difference below \(1/8\). Pooling
coefficients of total absolute weight at most the block
size can cost at most 24 bits of the bound. With probability
at least \(1-0.000215\) under the accepted-start law, a
block containing any prime also has an even slot, in
the unconditional sense
\[
 \Pr(\text{some prime and no even slot})
 \le 1/5000+1.00004(1+2^{-80})/68759.31<0.000215 .
\]
Either a composite gave a false parity hit or every
slot was prime. Use the [whole-block false-hit bound](quadratic_single.md)
and the [one-slot sieve](quadratic_spectrum.md) at zero
hidden bits. This estimate does not divide by the event
of a prime existing.

For a sum of \(K\) approximate terms a sufficient
roundoff budget is \(1/(8K)\) per term after normalization,
with a separate \(1/8\) truncation allowance. The explicit
term count already fails even when all arithmetic and
optimal term selection are free except for one visit per
retained norm. At \(10^{12}\) visits per second the
selection budget permits fewer than \(2^{65}\) visits.
The result concerns sums with their actual Fourier
weights. An exact identity that sums many different norms
at once, computes the parity in another ring, or exploits
signs without approximating the counts needs its own test.

## Replays

Run [quadratic_shell_phase.py](quadratic_shell_phase.py)
and [quadratic_shells.py](quadratic_shells.py) separately
as FILE on one low-priority M4 thread.

~~~sh
/usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B FILE
~~~

* The first version used a fallback through conductor 512.
  After checking the limiting nonreal translation at
  \(p=8\), the final version uses the closed expression
  from conductor 256. It matched 1,900 exact signed
  comparisons, including 408 primitive closed evaluations
  with 72 nonzero results. The separate \(P=h=1024\)
  control used all 1,048,576 residues on the norm circle
  and nine directions including the ramified branch.
  Four sums were nonzero. A prime-researcher replay
  matched 1,392 further signed vectors and 54 literal
  full-set controls, using a separate local calculation.
  Testing at lower conductors exposed a convergence issue
  in an earlier four-step sine chart. The eight-step
  chart above avoids that boundary.
* At odd moduli \(1,3,5,7,9,15\) all 120,588 transform
  coefficients for both masks agreed with direct FFTs.
  The ideal formula and exact-content sums matched 80,856
  vectors, 3,945 occupied shells, 7,731 missing shells
  and 70,056 grouped comparisons. Individual weights varied
  inside 260 groups. Among the first 2,048 absolute norms,
  255 occurred with 8,808 balanced generators. Unit powers
  preserved the determinant-zero density across 241,176
  checks and changed membership in 32,768.
* The full finite inversion reconstructed the dyadic mask
  at \(h=8\) from 1,048,576 frequencies, summed the affine
  lifts and combined it with both odd inverses by CRT.
  On \(A=63,127,191\), use the full box through
  \(Q<A+32\), retain \(|Q-A|<32,\ |D-z|<4J\) and take
  every positive multiple of \(8J\) in the real range
  with \((A,z)=1\). The 1,228,227 box points gave 51
  labels, 17 empty, 34 nonempty, 27 odd and 24 even.
  All counts agreed with direct square pairs. Odd setup
  including checks used 0.027216 CPU seconds, dyadic
  setup 0.046353 and physical boxes and label recovery
  0.009217. This finite transform checks the arithmetic
  masks and target isolation. The continuous Bessel
  estimates use the analytic bounds above.

The phase run used 0.67 CPU seconds, 0.69 wall seconds
and 63,029,248 bytes peak. The shell run used 0.56 CPU
seconds, 0.57 wall seconds and 126,713,856 bytes peak.
Pilots and independent checks were extra. The two
prime-researcher reviews covered the local phase, ideal
allocations, central obstruction, absolute envelope and
short-norm sum. No GPU, Colab, new predictive holdout or
prize-scale arithmetic. The [original direct and proof
costs](quadratic_single.md) still apply.

