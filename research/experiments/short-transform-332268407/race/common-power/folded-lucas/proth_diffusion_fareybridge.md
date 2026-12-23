# Crossing to a second square root over the interval

For the [quadratic pool](proth_diffusion_fareypool.md) put
\[
 T=2^{26},\quad 0\le i<T,\quad s_i=3073+6i,\quad
 U=166\,096\,403,\quad M=2U+1,\quad S_i=2^U s_i,\qquad
 n_i=1+58S_i^2=1+29s_i^2 2^M.
\]
The known square root of \(-58\) makes either extra radical
\(\sqrt{29}\) or \(\sqrt{-2}\) equivalent to the other. Counting
the roots modulo four gives an exact prime indicator. Multiplying
translated interval elements and taking Newton steps preserves
a small set of possible prime factors of the root residual. Even
if one could screen for every smaller prime divisor that splits
in the extra radical, the [local comparison](proth_diffusion_fareybudget.md)
below caps success at **1.24313%** in twelve attempts. This
probability is conditional on a model. The algebraic restrictions
are exact. [Replay](proth_diffusion_fareybridge.py)

## Root counts

In \(K=\mathbf Q(w)\), \(w^2=-58\), put \(\pi_i=1+S_i w\).
Reduction modulo \(\pi_i\) identifies \(\mathbf Z[w]/(\pi_i)\)
with \(\mathbf Z/n_i\) via \(w\mapsto58S_i\). Indeed this
surjection has source and target of order \(n_i\) by the norm.
Thus \(t^2=29\) gives \((w/t)^2=-2\), and conversely. For
\(c=29,-2\) put \(R_i(c)=\#\{x\bmod n_i:x^2=c\}\). Then
\[
             [n_i\text{ prime}]=R_i(c)/2\bmod2.
\]
At a prime label both extra radicals exist since \(n_i\equiv1\bmod8\)
and \(n_i\equiv1\bmod29\). At each prime divisor \(p\mid n_i\)
the two Legendre signs agree. If any is negative there are zero
roots. Otherwise each of the two roots at each \(p\) lifts uniquely
at every power, giving \(2^{\omega(n_i)}\) roots in total. A
[proper prime power is impossible](proth_diffusion_fareyfirst.md).
Consequently a single root can occur on composites as well.

## What multiplicative mixing can expose

Represent a probe by \(a+bt\) with \(t^2=c\). Define its residual
\(D=a^2-cb^2\), the quadratic norm. A unit \(b\) gives the candidate
root \(a/b\). Modulo any prime dividing \(n_i\) a vanishing residual
with \((a,b)\ne(0,0)\) forces \(c\) to be a square. For the seed
\(\pi_j\pm t\) or \(\bar\pi_j\pm t\), let
\(\Delta=s_i-s_j\) or \(s_i+s_j\), respectively. Then
\[
  s_i^2D\equiv h=\Delta^2-cs_i^2\pmod{n_i},\qquad
  \gcd(n_i,h)=\gcd(n_i,c+29\Delta^2 2^M).
\]
Here \(0<|h|\le29(402\,656\,251)^2<2^{63}\). The first equality
uses \(S_i w\equiv-1\), the second multiplication by the unit
\(29\,2^M\). In the \(c=29\) case this last gcd is also the gcd
with \(1+\Delta^2 2^M\). Conversely every \(p<T\) dividing
\(n_i\) with \(p\equiv1,3\bmod8\) appears in the difference
branch, since \(j=i-s_i\sqrt c/6\bmod p\) has both solutions
in the full interval.

Multiplication of probes multiplies residuals. Conjugation
preserves them. Squaring sends the coordinates to
\((a^2+cb^2,2ab)\), exactly the homogeneous Newton step for a
root, and squares the residual. Any length of these operations
and unit inversions on the displayed seeds can only use the prime
support already present in their residuals. This holds even if a
later pair of coordinates becomes imprimitive. For a prime label
all these residuals stay nonzero, so these operations cannot
produce its root. At a composite the residual gcd is fully
determined by the valuations at primes below \(2^{63}\).

There is also a natural quadratic character on the algebra when
the two signs of \(t\) are treated together. At a split prime,
multiply the two Legendre signs of \(a\pm b\sqrt c\). At an
inert prime take the sign in \(\mathbf F_{p^2}\), using zero at
zero. Both equal \((D/p)\), by field norm in the inert case.
Multiplying over \(p^e\parallel n_i\) with multiplicity gives
\((D/n_i)\). On each displayed seed this is \((h/n_i)\), known
from the odd part of \(h\) by reciprocity and \(n_i\equiv1\bmod8\).
The same local data therefore supply all such signs of the products.
These bounds concern the residuals and combined signs. Separate
coordinate gcds, adding different products, extracting one sign
at a split prime and other functions of a large element call for
their own analysis.

## One integer shared by arbitrary rational root formulas

Let \(P,Q\in\mathbf Z[w][Z]\) have degree at most \(d\), each
with sum of complex absolute coefficient values at most \(H\).
Set \(A=w^d P(-1/w),\ B=w^d Q(-1/w)\). Then at every label,
\[
 w^{2d}\big(P(S_i)^2-cQ(S_i)^2\big)
 \equiv A^2-cB^2\pmod{\pi_i}.
\]
Consequently, the gcd of the evaluated left side with \(n_i\)
divides the single shared integer
\[
 C=N_{K/\mathbf Q}(A^2-cB^2)
 \le 900\cdot58^{2d}H^4.
\]
Indeed the norm multiplies by the conjugate, and
\(|A|,|B|\le58^{d/2}H\). Neither radical lies in \(K\), so
\(C=0\) forces \(A=B=0\) and no denominator is invertible.
Otherwise every label where \(P/Q\) actually gives a root
with unit denominator divides this same positive \(C\).
For \(H\le2^{128}\) even one such hit needs
**degree at least 28,353,824**, since \(n_i>2^{M+28}\).

For an argument \(s_i\) instead, replace \(w\) in the
homogenization by \(2^Uw\). The upper bound gains a factor
\(2^{4Ud}\). For a subset of \(k\) successes among the
[13,894,426 survivors](proth_diffusion_fareydouble.md), the
log base two of the lcm of the \(n_i\) exceeds
\(k(M+28)-2\,751\,463\,424\). To see this, the
[shared-factor formula](proth_diffusion_fareysharing.md)
puts repeated primes in \(2^{24}<p<2^{29}\) and gives valuation
one in every pairwise gcd. There are at most \(2\lceil T/p\rceil\)
affected labels. Thus the loss from product to lcm is less than
\[
 \sum_{b=25}^{29}
 (2\lceil T/2^{b-1}\rceil-1)2^{b+1}
 =2\,751\,463\,424
\]
by \(\sum_{p\le2^b}\log_2 p<2^{b+1}\) from the dyadic
binomial estimate. For example, to have a nonzero residual
norm divisible by all surviving moduli, the degree in \(s_i\)
would need to be at least 6,947,210 at the same height.
At degree zero, \(\log_2 H>1\,153\,906\,503\,043\,569\)
would be required. This is a degree and height restriction.
Repeated squaring can make both grow quickly, and a selective
formula might aim at very few labels.

## Giving away all split small factors

Use the [local model](proth_diffusion_fareybudget.md) with
\(N=13\,894\,426\), marginal cap \(v=2.2/N\), and twelve
terminal attempts after setup and one independent replay in a
365-day T4 budget. Assume that after the joint observations at a
set of new local primes, each label's posterior prime chance is
at most \(v\) times the product of \((p-1)/(p-3)\) over observed
primes with \((-58/p)=1\). This holds in the shared uniform-unit
comparison when prime outcomes require survival and the acceptance
coins are independent of the masks. The assumed marginal cap is
an input. A union bound along the all-failure path then applies
even to adaptive terminal choices. At the displayed small seeds,
granting all local data through \(2^{64}\) gives success probability
at most \(12v(14.394)<0.002735\%\), using the larger product
starting at \(2^{17}\) from that analysis.

For arbitrary probes primitive at the prime in question, a factor
of their norm must satisfy
\[
 \chi_1(p)=(-2/p)=1,\qquad \chi_2(p)=(p/29)=1.
\]
Grant incidences of **every** such prime up to
\(Y=2^{166\,096\,435}>\max_i\sqrt{n_i}\). This covers every
smaller prime divisor of this kind, including for seeds too
large for the preceding short-residual proof. It need not
cover a larger cofactor, a test for a full root, or any other
information from those seeds. For a conservative upper bound
start the product at \(B_0=2^{17}\). Take \(\chi_1\) modulo
8, \(\chi_2\) modulo 29 and the principal Euler factor from
the Riemann zeta function. Write
\[
 E(x)=\prod_{p\le x}\prod_{\chi=1,\chi_1,\chi_2,\chi_1\chi_2}
               (1-\chi(p)/p)^{-1}.
\]
At the specified primes the local factor is \((1-1/p)^{-4}\).
At all others it is at least one, including the primes 2 and
29. Since \((p-1)^3/(p^2(p-3))\le1+4/p^2\) for \(p>B_0\),
\[
 R_{\rm split}=\prod_{\substack{B_0<p\le Y\\
                   \chi_1(p)=\chi_2(p)=1}}\frac{p-1}{p-3}
 \le e^{4/B_0}\sqrt{E(Y)/E(B_0)}.
\]

The logarithmic Euler coefficients at \(p^k\), after taking a
logarithmic derivative with negative sign, are
\((1+\chi_1(p)^k)(1+\chi_2(p)^k)\log p\), between zero and four
times the von Mangoldt weight. With \(y=\log Y\) the
[factorial and prime-power tail bound](proth_diffusion_fareybudget.md)
gives \(\sum_{p\le Y,k\ge1}4\log p/p^k\le4y+14\).
In detail, the part up to \(p^k\le Y\) is bounded by
\(4\log(Y!)/Y+4\psi(Y)/Y\le4y+12\), and the remaining
part by \(16y/(\sqrt Y-1)<2\). Moving each Euler factor to
\(1+\delta\), \(\delta=1/(4y+14)\), costs at most one in the
log by \(1-e^{-x}\le x\). Extending the product and using
the integral bound on zeta gives
\[
 E(Y)\le e(1+1/\delta)
         \prod_{\chi=\chi_1,\chi_2,\chi_1\chi_2} L(1+\delta,\chi).
\]
Each character has zero sum in a period of 232 and maximum absolute
partial sum \(h=2,3,8\), respectively. For \(J=16\cdot232\),
partial summation beyond \(J\) and the same exponential inequality
give
\[
 L(1+\delta,\chi)\le\sum_{j\le J}\chi(j)/j+
        h/J+\delta\log J(1+\log J).
\]
The replay bounds these by 1.110991, 0.612575 and 0.414129. With
the unrounded balls and \(E(B_0)>5.8858031\) it gives
\(R_{\rm split}<7742.521\), hence \(12v R_{\rm split}<1.47112\%\).
This last bound applies to split-factor data alone. Changing
radicals can enlarge the admissible prime set.

## Crediting the known sieve

Restricting the prospective observations to \(p>2^{24}\) reduces
both products. For each interval \([2^b,2^{b+1})\) with
\(17\le b<24\), count the primes in the relevant classes modulo
232 in sixteen equal-width bins. A bin ending at \(z\) with \(k\)
primes contributes at least \(2k/z\) to the log of the product
already covered, since \(-\log(1-2/(p-1))\ge2/p\).
The seven counts with \((-58/p)=1\) reproduce the
[earlier enumeration](proth_diffusion_fareymix.md). The counts
where both extra radicals split are 2,698, 5,075, 9,701, 18,292,
35,029, 67,057 and 128,517.

Exponentiating the bin sums gives lower bounds of 1.4008726 and
1.1833955 respectively on the two known products. Removing those
factors from the upper estimates gives

| Information provided free above \(2^{24}\) | Marginal gain cap | Twelve-try cap |
|---|---:|---:|
| All local data through \(2^{64}\) | 10.276 | 0.001953% |
| Extra-radical split incidences through \(Y\) | 6,542.632 | 1.24313% |

The same division of the full-range product upper bound in the
[shared-unit comparison](proth_diffusion_fareybudget.md) gives
survival probability above \(1.02358\cdot10^{-7}\cdot1.4008726
>1.43390\cdot10^{-7}\) for each survivor. Thus the acceptance
coins can realize a common prior of \(1.78825/N\) at this snapshot.

## Checks

Of 208 reduced Proth labels, 47 were prime and 51 composites
admitted roots. The parity agreed with FLINT primality and a
base-three Proth test on all 208. Screening every split prime
through the square root missed 59 of the 161 composites. The
replay directly checks small root sets and primitive
\(x^2+2y^2=n\) points, 3,328 products and Newton doublings
including 1,594 negative characters, and 2,016 rational-map
residuals with 10 nonunit denominators and six nontrivial gcds.

For 29 [known target factor pairs](proth_diffusion_fareysectionpair.py)
exactly 12 primes split in both radicals. Using those factors
to construct the indices gave 48 gcd hits across the two
radicands and both signs. These are rechecks of known factors.
For example \(i=56\,315,\ j=1\,912\,402,\ c=29\) gives
\(|h|=120\,650\,705\,002\,783\) with gcd \(2\,105\,483\).

The final low-priority single-thread M4 replay used 0.1101 internal
CPU seconds, 0.31 elapsed, 0.25 user, 0.03 system and 61,652,992
peak resident bytes. Preliminary checks were additional. GPU and
Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_fareybridge.py
~~~
