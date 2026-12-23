# Occupied positions in the actual 55M box

## Protocol · 2026-12-19

For the [integer Eisenstein coefficient](quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein.md)
at any fixed selected [lag-24 position](quadratic_line_radius_strip_singular_grid_cmspinoddeisread.md),
try to bound the probability of a positive coefficient
unconditionally. The first moment alone allows extremely
large multiplicities on a tiny exceptional set. Weight
each draw by its number of representations, and target
an upper bound of 62 bits on the weighted average binary
logarithm of that multiplicity. Then use Jensen to return
to the ordinary draw. This concerns support before parity.

Test extending the mean argument by a single extra modulus
up to \(2^{10000000}\). Check the cost in the cube width,
local norm densities at split and inert places, and a
truncated estimate of the logarithm of the divisor count.
Test odd-prime laws on complete small residue sets, including
different behavior when the norm coordinate is frozen.
Verify the finite logarithmic inequalities with conservative
bounds and the weighted inequality on small integer centers.
Reject a proposed upper bound on any counterexample. Use
tiny single-thread runs. No fitting or production sieve.

## Support on the original draws

At **each** selected lag-24 slot, before a distance check or a
strike, the positive integer coefficient \(T\) obeys
\[
                 \Pr(T>0)>1.06\cdot2^{-54}.
\]
This is a lower bound on the fraction of pairs of draws
\((u,v)\) with at least one representation. Even multiplicities
can disappear on reduction modulo two. There is no lower
bound here on the number of primes.

Use \(M=54999925,\ U=108648096,\ K=166490646,\ H=2K+3\),
\(D=2^{55745323},\ B=2^{20}\) and the odd primorial \(C\)
through \(B\). Use the [signed endpoints and draws](quadratic_line_radius_strip_singular_grid_cmspinoddeisread.md)
including \(2^{H-27}<N=2y^2-x^2<2^H\).
Let \(\mathbb E_T f=\mathbb E(Tf)/\mathbb ET\), with values
on \(T=0\) irrelevant. This is the uniform law on oriented
representations over all the draws. By the
[mean formula (3)](quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein.md)
and Jensen,
\[
 \Pr(T>0)=\mathbb ET\,\mathbb E_T(1/T)
       \ge\mathbb ET\,2^{-\mathbb E_T\log_2 T},\qquad
                 \mathbb ET>1.06 .
\]

### One more local condition under this law

Write \(F=\mathbb Q(\sqrt2),\ E=F(\sqrt{-3})\) and
\(I=(x+y\sqrt2)\). In the notation of the mean proof, take
\(a,c=1\bmod4,\ b,d\) even, and set
\[
 U_0=a+b+b\sqrt2,\quad V_0=c-d+c\sqrt2,\quad
 \gamma=(U_0+V_0\sqrt{-3})/\sqrt2 .
\]
The relative norm is \((1+\sqrt2)(x+y\sqrt2)\).
The map from the four coordinates to \(\gamma\) is invertible
modulo every odd prime power. We need the probability under
the representation law of divisibility of \(\gamma\) by
one specified prime ideal power over \(p\ge7\).

Set \(X=2^{10000000}\). For **any** condition modulo
\(p^j\le X\), replace the odd modulus \(3C\) of the cube
tiling by \({\rm lcm}(3C,p^j)\), keeping the same physical
progression widths. The side grows by a factor at most \(X\).
The remaining binary margin in the boundary estimate is at least
\[
       U-8-2-15000000-K/2-10000000=402763.
\]
Both real radii stay positive. The binary low match is
independent of the odd residue by CRT. After dividing by
the new odd unit the high congruence has the same slope
\(g+(D/2)\mathbf 1\) modulo \(D\). Its constant can change,
and the short-frequency estimate in the mean proof is
uniform in that constant and in each odd class after summing
the matched low tuples. Thus the relative errors for inner
and touching cubes and for binary matches are all below
\(2^{-1900}\) at the precision needed here. Taking a ratio
with the original mean gives an upper bound of **1.001**
times the corresponding complete local probability. Empty
classes stay empty. This multiplicative bound sums over
prime powers without paying a separate additive discrepancy
for each one.

Above \(B\) the four odd coordinates at this prime are free.
Through \(B\) the only old condition at \(p\ge7\) is a
fixed \(Q=2y\ne0\bmod p\), with \(p^3-p\) solutions. At
a completely split prime the two components of the relative
norm are products \(z_1z_2,z_3z_4\). Their linear combination
for \(Q\) has both coefficients nonzero, since recovering
\(y\) takes a difference of the two embeddings after division
by \(1+\sqrt2\), a unit. Imposing \(z_1=0\bmod p\) leaves
\(p(p-1)\) solutions. Higher lifts are free, so the local
probability of divisibility by a specified prime ideal to
power \(j\) is \(p^{1-j}/(p+1)\le p^{-j}\) in the frozen
case and \(p^{-j}\) in the free case.

If \(p\) is inert in \(F\), there are two places of \(E\)
of norm \(p^2\). Divisibility forces the entire relative
norm to vanish modulo \(p\), impossible at frozen primes.
Above \(B\) the local probability per place is \(p^{-2j}\).
At places inert in the relative extension the local divisor
sum is one on the support, so these places need no charge.
There are no factors over two, three or five because \(x\)
is odd and \(y\) is a unit at the two odd inert primes.

### Truncating the logarithm

For \(\mathfrak p\) of \(F\) let \(e_{\mathfrak p}\) be its
exponent in \(I\). On the support the [ideal identity](quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein.md)
gives
\[
 \log_2 T=-1+\sum_{\mathfrak p\ {\rm split\ in}\ E}
                            \log_2(e_{\mathfrak p}+1).
\]
For \(m=\lfloor\log_p X\rfloor\) and \(e\ge0\),
\[
           \log_2(e+1)\le\min(e,m)+e\log_X p .
\]
For \(e\le m\) use \(e+1\le2^e\). Otherwise put
\(t=e/(m+1)\ge1\) and use
\(e+1\le(m+1)(1+t)\le2^{m+t}\) and \(t\le e\log_X p\).
The second terms across the entire ideal cost at most
\(H/10000000=33.2981295\) by the norm bound.

At a relative split place the exponent is the sum of the
two valuations of \(\gamma\) above it. The sum of their
separate truncations majorizes its truncation. Summing
the local divisibility probabilities through \(m\), before
the factor 1.001, charges at most \(4/p\) in first terms
for \(p=1,7\bmod24\), the completely split primes. All
higher terms there and all norm-\(p^2\) contributions at
other primes cost at most \(4/(p(p-1))\) per prime in
total, hence at most \(4/6\) by summing over integers.

Put \(\sigma=1+.1/\ln X\) and let \(L_D=L(\sigma,\chi_D)\)
for the quadratic character of discriminant \(D\).
At unramified primes the coefficient
\(1+\chi_8(p)+\chi_{-3}(p)+\chi_{-24}(p)\) is four at
complete splitting and zero otherwise. The higher Euler
log coefficients are nonnegative, including at the two
ramified primes. Hence
\[
 \sum_{\substack{p\le X\\p=1,7\bmod24}}\frac4p
   \le e^{.1}\ln\big(\zeta(\sigma)L_8 L_{-3} L_{-24}\big).
\]
Here \(\zeta(\sigma)\le1+10\ln X<70000000\).
The partial sums of each of \(\chi_8,\chi_{-3}\) are at
most one, giving \(L_8,L_{-3}\le1\) by summation by parts.
For \(\chi_{-24}\) pair each negative block with the
following positive block. The initial positive terms cost
at most \(1+1/5+1/7+1/11<1.5\). Thus the logarithm is
below 18.5 and \(e^{.1}<10/9\). Combining,
\[
 \mathbb E_T\log_2 T
 \le -1+33.2981295+1.001(18.5\cdot10/9+4/6)
 <53.542<54 .
\]
This improves the preliminary 59-bit charge. A separate
paper audit checked the omitted relative-inert places and
the strengthened bound.

## Replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeismass.py
~~~

The [script](quadratic_line_radius_strip_singular_grid_cmspinoddeismass.py)
checks the local law by enumerating all four coordinates at
5, 7, 11 and 17 and both relative coordinates modulo the
squares of 7 and 17. It checks the logarithmic inequality
at 8,192 pairs of truncations and exponents and additional
prime-specific endpoints. At even centers through 64 there
were 275 occupied positions among 343 selected, versus
250.0004 from the actual weighted logarithm. On 66 through
256 the counts were 3,380 of 4,888 versus 2,965.9377.
These are checks on the inequality, with their own means.
The full run and refined scalar check used **.17 M4 CPU
seconds**, .19 summed wall, peak RSS 20,480,000 bytes.
