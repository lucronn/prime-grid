# What a scalar orbit sign can read

Take any subset of the [packed grid](grid_axis_packed.md). On each label
\(n=1+2^k(Ft)^2=1+Y^2\), let T multiply the nonzero residues by three
and let J multiply them by Y. The parity of the number of T-cycles on
the J-orbits whose length is divisible by \(2^{k-2}\) gives the prime
bit. Summing over the subset gives its prime parity. A single long
cycle can occur at a composite.

The ordinary sign of T and its sign on the J-orbits are **both always
negative**. Even quotienting by an arbitrary group of scalar multipliers
gives a sign determined by Jacobi symbols. The [replay](grid_axis_cycles.py)
checked 228,990 signs. Computing the long-cycle parity economically
remains open.

## Scalar quotients

Let \(X=\prod_i\mathbb Z/n_i\mathbb Z\) for odd \(n_i>1\), allowing
shared factors. Coordinatewise units act on X. For a unit b define
\(\chi(b)=\prod_i(b_i/n_i)\), using Jacobi symbols. If H is generated
by any list of units \(a_1,\ldots,a_s\), then
\[
 \operatorname{sgn}(b\text{ acting on }X/H)=
 \begin{cases}
 \chi(b)&\chi(a_j)=1\text{ for every }j,\\
 +1&\text{otherwise}.
 \end{cases}
\]
The same formula holds after removing the all-zero tuple, a fixed
point. For a disjoint union multiply the signs of the parts.

Group points by their additive orders \(d_i\mid n_i\) in each coordinate.
This stratum is a copy of the multiplicative group
\(G=\prod_i(\mathbb Z/d_i\mathbb Z)^\times\), using the trivial group
for \(d_i=1\). The action on its H-orbits is translation by b on the
abelian quotient \(G/\operatorname{im}H\). Translation in a finite
abelian group A is odd exactly when its cycles have even length and
odd multiplicity. Equivalently \(A/2A\) has dimension one over
\(\mathbb F_2\) and b maps to its nonzero element. Indeed the order of b
must contain the full, nontrivial two-part of \(|A|\), so the Sylow
two-subgroup must be cyclic with b projecting to a generator.

For every pair \((i,p)\) with \(p\mid d_i\), form a binary row of
the Legendre symbols of \(a_1,\ldots,a_s,b\) in coordinate i modulo p.
Encode \(-1\) by one. These rows describe the images of the generators
and b in \(G/2G\), since the units of each odd prime power are cyclic.
The odd-sign condition says the rows are independent and span the
last coordinate vector e. In fact adjoining the b column must raise
the generator rank from one below the number of rows to full rank.
For fixed support, the choices of positive exponents in the divisors
\(d_i\) have multiplicity \(\prod_{(i,p)}v_p(n_i)\). In parity this
leaves only rows for which \(v_p(n_i)\) is odd.

For any list V of binary vectors, the parity of its independent
subsets, including the empty set, equals \([\sum V=0]\). Induct on
list size, ignoring zero vectors. For a nonzero v removed from V,
write S for the sum of the remaining vectors. Subsets omitting v
give \([S=0]\). Subsets including v give the parity for the remaining
list projected modulo v, namely \([S=0]+[S=v]\). This proves the
claim. An independent subset stays independent after projection
modulo e exactly when its span misses e. Subtracting the count in
that projection gives \([\sum V=e]\) for independent subsets
spanning e. Here the sum of the retained rows is exactly the vector
of global Jacobi bits. This proves the sign formula.

### Induced signs and the role of the domain

On a single label, if \(H=\langle a\rangle\) acts freely on nonzero
residues with order m, the permutations commuting with H permute its
\((n-1)/m\) orbits and rotate each orbit by an offset modulo m.
Any sign character of this group depends only on the sign on the
orbit set and, for even m, the parity of the total rotation. Indeed
all individual rotations are conjugate, and permutations of the orbits
have only the trivial and ordinary sign characters. For even m the
total rotation parity gives the ordinary sign on nonzero residues,
since swapping two m-blocks is even. Both signs on a scalar b are
therefore determined above. Any free scalar subgroup on the nonzero
residues is cyclic, since it injects into the units modulo each prime
dividing n. A nonidentity h violating freeness has
\(1<\gcd(h-1,n)<n\).

This covers signs from actions on tuples or subsets that are equivariant
under the full commuting group. For a permutation P on D objects,
\(\det(\bigwedge^a P)=\operatorname{sgn}(P)^{\binom{D-1}{a-1}}\)
for \(1\le a\le D\) by multiplying its eigenvalues. The dimension D
must also be known to use this formula. On the packed grid m is four
for J, and \(\chi(J)=1\) since J consists of \((n-1)/4\) four-cycles.
Also \((3/n)=-1\) as \(n=17\bmod24\).

Restricting to **units only** changes the answer. Then the translation
argument applies just at \(d=n\), giving the prime bit as a negative
sign. Multiple distinct primes force even cycle multiplicity, and an
odd prime power \(p^a=n\) with \(a>1\) would imply \(2^k\mid p-1\),
contradicting the packed exclusion. An even power is impossible
modulo three. The [unit parity method](proth_unit.md) gives the
corresponding coprimality sum.

## Long cycles after folding

For a single packed label, take a free cyclic H of order \(2^r\)
with \(1\le r<k\), and any unit b. For \(L>r\), the parity of the
number of b-cycles of length divisible by \(2^L\) on H-orbits is
\[
 \sum_{\substack{p\mid n\\v_2(p-1)\ge L+r}}
               v_p(n)\,[(b/p)=-1]\pmod 2 .
\]
Each p has \(s_p=v_2(p-1)\ge r\) by freeness. Call p tied when
\(s_p=r\). The sum of the multiplicities of tied primes is even by
multiplying the prime powers modulo \(2^{r+1}\) and using
\(n=1\bmod 2^{r+1}\).

Again use strata \(d\mid n\). Only cyclic nontrivial two-parts with
b projecting to a generator can contribute odd multiplicity.
The generator of H gives a one in the local square-class bit
exactly at tied primes. Three or more distinct primes leave at least
two independent bits in the quotient. At a prime power, the quotient
two-part has order \(2^{s_p-r}\), giving precisely the displayed
condition. For two primes, two untied primes leave rank two. Two tied
primes leave order \(2^r\), below the threshold. With one tied p and
one untied q, the quotient has cyclic two-part of order \(2^{s_q}\)
and b generates it exactly when \((b/q)=-1\). The sum over all
choices of the tied factor has even multiplicity for every such q.
This gives the formula.

At \(L=k-r>r\) and \(b=3\) the [proper-divisor exclusion](grid_axis_packed.md#a-shared-check-that-excludes-proper-divisors-of-one-residue)
leaves only a prime label, contributing one. Before folding, a prime
has an odd number of cycles of length divisible by \(2^k\) and a
composite has none, as in the [earlier cycle argument](proth_divisor_cycles.md).
Folding by J reduces the threshold by four. Literal traversal of
a successful cycle still takes at least \(2^{114371852}\) steps.

## A limit for short exterior traces

Consider an abstract model with \(N=n-1=2^k h\), h odd and \(k\ge4\).
In one permutation T take a single N-cycle. In the other take cycles
of lengths \(N/2,N/4,N/4\). On each cycle J is the forward quarter
turn. Both J-actions are free of order four. Both T-signs are negative
on the full and folded sets. Only the first T has a cycle of length
divisible by \(2^k\). These model permutations satisfy the two-part
split and commuting quarter-turn symmetries. They are not claimed to
be arithmetic multiplication maps on a common n.

For every integer b, the exterior traces
\[
 \operatorname{tr}\left(\bigwedge^a(T^t J^b)\right)
 \quad\text{agree whenever}\quad a\ge1,\quad |t|a<N/16 .
\]
When \(t=0\) the J cycle types agree. Otherwise on any cycle of
length d, a return in \(i\le a\) steps would imply \(d\mid4ti\),
impossible since \(0<4|t|i<N/4\le d\). Thus the determinants
\(\det(I+zT^t J^b)\) both equal 1 through degree a, by the product
over cycles. At the first excluded point \(t=N/16,\ b=-1,\ a=1\)
the traces are zero and \(N/2\). This bound concerns readers limited
to these traces and signs. It leaves open large powers expressed by
short formulas and methods exploiting the actual integer labels.

## Replay

Every pair of scalar generators, including repeats, and every b gave
the predicted sign on each odd modulus from 3 through 45. This gave
166,926 checks. Another 62,064 used products of rings with moduli
\((3,3),(3,5),(5,5),(3,9),(3,3,5),(9,15)\).

The reduced labels \(1+2^k c^2\le40001\) used even \(4\le k\le16\),
positive c coprime to six and the proper-divisor exclusion. There
were 31 labels and 10 primes. The ordinary and J-folded signs were
always negative. All unit-only signs and all original long-cycle
parities matched trial primality. The folded parity matched for
\(k>4\). At \(40001=13\cdot17\cdot181\), the folded cycle lengths
were 720 and 45 with 13 copies each, plus 48, 4 and 3. Fourteen
were divisible by 16. At \(k=4\) eight folded parities failed,
including 785 with folded lengths 156, 39 and 1.

The abstract checks compared 5,672 positive-degree traces and
separated the two models at all four boundary probes. The run
used 0.43 CPU seconds on one low-priority thread.

~~~sh
rtk proxy nice -n 19 python3 -B -u grid_axis_cycles.py
~~~
