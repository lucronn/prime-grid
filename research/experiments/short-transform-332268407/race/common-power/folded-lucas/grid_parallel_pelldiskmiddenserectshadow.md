# How often can an earlier band eliminate an entire trial prime?

The [24 projection rules](grid_parallel_pelldiskmiddenserectwheel.md#recognizing-a-band-that-has-already-been-cleared)
skip **3.6531%** of eligible trial primes in the limit and restrict
another **1.1612%** to one branch. In a fresh interval the corresponding
numbers were **3.5736%** and **1.1936%**. Even allowing arbitrarily
many earlier primes in a fixed finite list, rules of this form skip
**less than 8.07%** asymptotically. This bounds the number of skipped
prime tables. Tables can have different costs and yields.

[One-thread replay](grid_parallel_pelldiskmiddenserectshadow.py) ·
[Full screen and timing](grid_parallel_pelldiskmiddenserectwheel.md)

## Which rules are included

For a prime p above three write \(d_p,e_p\) for the orders of
\(4,-3\), and \(m_p=\operatorname{lcm}(d_p,e_p)\). Eligibility means

* \(p=1\bmod3\) and the two orders have equal two-parts.
* Their three-parts differ, or both are one.

These are the catalog conditions before checking a finite grid or a
previous partial screen. We are looking for coprime odd x and y with
\(4^x(-3)^y=1\bmod p\). Exactly one of x and y is divisible by three.
Call these branches X and Y, respectively. A larger three-part of
\(d_p\) forces X, a larger three-part of \(e_p\) forces Y, and trivial
three-parts admit either branch.

The old prime q must be eligible and have
\[
 m_q=hw,\qquad h\mid6,\quad (w,6)=1,\quad w>1 .
\]
The rule blocks the branches admitted at q when
\[
 w\mid m_p,\qquad (4^u(-3)^v)^{m_p/w}=1\bmod p,
\]
where \((u,v)\) generates the kernel of the corresponding projection
at q modulo w. A trial prime is skipped if all its branches are
blocked. Higher powers of two or three in the old order, further
interactions between bands, and tests using the finite size of the
grid are outside this class.

## Density of a projected direction

For a fixed primitive direction modulo w the matching density is
\[
 D(w)=\frac{1}{w^2}\prod_{\ell\mid w,\ \ell\ {\rm prime}}
                   (1-\ell^{-3})^{-1}.
\]
It is the same conditional on any one of the three eligible branch
types. Here and below density refers to the limiting fraction among
primes in the specified set.

For \(\ell^k\parallel w\) and \(t=v_\ell(p-1)\ge k\) the two
power-residue coordinates are uniform modulo \(\ell^t\).
In a cyclic group of that order a pair generates a subgroup of order
at least \(\ell^k\) with probability \(1-\ell^{-2(t-k+1)}\).
After dividing out their common \(\ell\)-power, the projected pair is
primitive modulo \(\ell^k\). The number of possible kernel directions
is \(\ell^{k-1}(\ell+1)\), all equally frequent. This follows by
dividing the number of primitive pairs by the number of units.
The density of \(v_\ell(p-1)=t\) is \(\ell^{-t}\) for positive t.
Summing gives
\[
 \sum_{t\ge k}\frac{\ell^{-t}(1-\ell^{-2(t-k+1)})}
                       {\ell^{k-1}(\ell+1)}
   =\frac{\ell^{-2k}}{1-\ell^{-3}}.
\]

For clarity, uniformity here follows from Kummer theory and the
Chebotarev density theorem. First fix the finite cyclotomic residues
specifying the valuations at the primes involved. Over the resulting
cyclotomic field, adjoining \(\ell^t\)-th roots of 4 and \(-3\)
gives degree \(\ell^{2t}\) for each odd \(\ell\) involved, including
three when computing branch frequencies. Indeed a nontrivial relation
modulo \(\ell\)-th powers would put a real \(\ell\)-th root of
\(4^i(-3)^j\) in an abelian field with at least one of i and j nonzero
modulo \(\ell\). One of the valuations at two and three is then prime
to \(\ell\). The degree is \(\ell\) by ramification, and the real
field cannot contain the other nonreal roots. This contradicts normality
of subfields of abelian extensions. Independence at the first level
implies full rank at all levels by successively dividing any relation
by \(\ell\), using the available roots of unity.

The radical extensions over this base have coprime degrees for distinct
primes, including the binary extension. Frobenius lifts above the
chosen cyclotomic action are therefore uniform in each pair of odd
coordinates independently. Conjugation multiplies both coordinates
by a common unit, preserving the order and direction conditions.
The binary conditions use only a Galois extension of two-power degree
ramified at two and three, including the cube roots of unity. Its
intersection with the cyclotomic fields of higher three-power conductor
is contained in the quadratic field of cube roots of unity. Fields of
conductor coprime to six are disjoint from it by ramification. Thus
conditioning on the binary tests and \(p=1\bmod3\) preserves the
valuation frequencies used here. One may first truncate all valuations
at finite levels. The discarded densities tend to zero by the
cyclotomic progression counts.

## Combining the projections

Given \(p=1\bmod3\), the frequency of \(v_3(p-1)=t\ge1\) is
\(2\cdot3^{-t}\). At this t, trivial three-parts on both coordinates
have probability \(3^{-2t}\). Each specified strict inequality has
probability \((1-3^{-2t})/4\), by summing the two independent order
distributions. Averaging gives \(1/13,3/13,3/13\). Conditional on
eligibility the probabilities of X only, Y only and both branches
are therefore \(3/7,3/7,1/7\).

Two prescribed directions at widths \(w_1,w_2\) agree on the overlap
exactly when their determinant vanishes modulo \(\gcd(w_1,w_2)\).
At a prime power this is proportionality by a unit, since each pair is
primitive. For a collection of pairwise compatible directions take the
largest prime-power condition at each prime. Their intersection has
density \(D(\operatorname{lcm}(w_1,\ldots,w_j))\). Incompatible
conditions have empty intersection.

Inclusion-exclusion within groups of overlapping widths, followed by
independence across coprime groups, gives these densities for the
24 earlier rules.

| Event | Density |
|---|---:|
| Would block X | 0.018329083 |
| Would block Y | 0.066345734 |
| Would block at least one branch | 0.082980055 |
| Would block both | 0.001694761 |

Denote the first three densities by x, y and u. Weighting the three
eligible situations gives \((4x+4y-u)/7=0.036531316\) for a full
skip and \((2u-x-y)/7=0.011612185\) for a partial skip.

The fresh interval was \(2^{26}<p\le2^{26}+2^{22}\). An independent
segmented sieve and [order calculation](grid_parallel_pelldiskmiddenserectforecast.py)
gave 42,310 eligible primes. The powers blocked all available branches
at 1,512 primes and one of two available branches at 505. This sample
tested the predictions without extending the candidate screen.

## A ceiling over all finite lists in this class

Set \(L=8192\). For every w coprime to six up to L form
\[
 G_w=\gcd(2^{12w}-1,3^{6w}-1),\qquad
 F_w=G_w\bigg/\prod_{\substack{d\mid w\\d<w}} F_d.
\]
Indeed each prime-power layer in \(G_w\) occurs exactly on multiples
of the joint order of \(4^6,(-3)^6\) at that layer. Hence \(F_w\)
is integral. Every eligible q of width w contributes at least q to
\(F_w\), and \(q\ge6w+1\) since \(q=1\bmod3\) and \(w\mid q-1\).

The replay exhausted the kernels through width 127 by dividing
these small products by the earlier catalog primes. It recovered
exactly the 24 rules. \(F_1=91\) accounts for the original branch
conditions at seven and thirteen. At larger widths through L, use
\(\lfloor\log_{6w+1} F_w\rfloor\) to bound the number of new q.
Since \(D(w)\le C/w^2\), with
\(C=\zeta(3)(1-2^{-3})(1-3^{-3})\), the total extra density in
this range is at most 0.003063746 by the union bound.

For \(L<w\le T\), put \(r=\lfloor\sqrt T\rfloor\). The
\((r+1)^2\) products of \(4^6\) and \((-3)^6\) with exponents from
zero to r lie in a subgroup of order w. A collision yields a nonzero
pair \((a,b)\) with both absolute values at most r and
\(2^{12a}3^{6b}=1\bmod q\). Divide both entries by two repeatedly
while both are even, since w is odd.

Up to overall sign, q divides at least one of the nonzero integers
\[
 2^{12a_+}3^{6b_+}-2^{12a_-}3^{6b_-},
 \qquad a_\pm=\max(\pm a,0),\quad b_\pm=\max(\pm b,0).
\]
Assign the upper log-size \(12|a|+10|b|\) in bits, subtracting
\(10\min(|a|,|b|)\) for opposite signs. The resulting quantity still
bounds the log-size because for opposite signs the difference is
smaller than the larger term. Before deleting even pairs the sum
is
\[
 E(r)=11r(r+1)(2r+1)-10\sum_{j=1}^r j^2
     =\tfrac{28}{3}r(r+1)(2r+1).
\]
Deletion leaves \(E(r)-2E(\lfloor r/2\rfloor)\le14r(r+1)^2\).
Each q exceeds \(6L+1\), so the count \(N(T)\) of possible q of
width in \((L,T]\) satisfies
\[
 N(T)\le K T^{3/2},\qquad
 K=\frac{14(1+L^{-1/2})^2}{\log_2(6L+1)} .
\]
Consequently their total density contribution in any fixed finite
list is bounded by
\[
 C\int_L^\infty 2N(T)T^{-3}\,dT
 \le 4CK/\sqrt L <0.041102966 .
\]
Combining the three ranges gives an upper bound of 0.080698027.
The limit takes the trial range to infinity for a fixed list. A
list that grows with the trial range would require a uniform estimate.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddenserectshadow.py
~~~
