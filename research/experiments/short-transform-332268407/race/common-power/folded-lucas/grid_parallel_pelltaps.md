# Six shorter base-three tests for the denominator grid

Six points on one squaring chain cover every positive odd exponent multiplier
below \(D\) with at most two signed binary digits. The chain takes **194,355,175
squarings**. The six tests can certify a prime, but missing all six leaves the
candidate open. In two reduced grids the shorter tests missed **all eight
primes** among 339 labels. The complete test found all eight. The full-size
calculation here checks bounds only. [Replay](grid_parallel_pelltaps.py) · [Grid and full test](grid_parallel_pellfirst.md)

## Which exponents can work?

Use \(b=206756550,\ s=125436326,\ D=2^b+1,\ K=D/a,\ N_a=1+2^s K\).
The grid takes \(1<a<2^{64}\) with \(a\mid D,\ a=2\bmod3\).
Its denominator primes are at most \(2^{21}\). A tap at u asks whether
\[
                   3^{2^{s-1}u}=-1\bmod N_a .
\]
For odd u, a hit forces every prime divisor to be one modulo \(2^s\),
which proves primality by the [split exclusion](grid_parallel_pellfirst.md#why-one-test-gives-every-prime).
At a prime, three is a nonsquare since \(N_a=5\bmod12\).
Its order is \(2^s d\) for some odd \(d\mid K\). A tap works exactly when
\(d\mid u\). The full test uses \(u=D\).

A positive odd u with at most two nonzero signed digits is 1 or \(2^i\pm1\).
For \(1\le i<b\), its gcd with D is 1 or \(2^g+1\), where
\(g=\gcd(b,i)\) and the second case requires \(b/g\) odd. Indeed, modulo
the gcd, \(2^g\) is a sign by Bézout, and raising to \(b/g\) gives minus
one. In the nontrivial case \(2^g+1\) divides both numbers by the forced
parities. At \(i=b\) only the minus sign is shorter and its gcd is one.

Choose any prime p dividing the odd integer \(b/g>1\).
Then \(2^g+1\mid U_p\), where the complete list is
\[
 U_p=2^{b/p}+1,\qquad p\in\{3,5,7,11,13,17\}.
\]
Thus any hit with at most two signed terms implies a hit on this list, even when
\(d=1\). Save \(x=3^{2^{s-1}}\) and compare \(x^{2^{b/p}}x\) to minus
one as the chain reaches each point. The longest depth is \(s-1+b/3\).

For a tap that must work for **every nonsquare** at a prime, a primitive
root forces \(K\mid u\). If \(0<u<D\), write \(au=rD,\ 0<r<a\).
A block of 64 zero digits starting at position i below bit b would give
\(aP-r=0\bmod 2^{i+64}\) for the signed prefix \(|P|<2^i\).
Yet \(0<|aP-r|<2^{i+64}\). Thus any such shorter expansion has at least
\(\lfloor b/64\rfloor=3,230,571\) nonzero terms.

## What congruence classes reveal for fixed base three

Fix a denominator. Consider primes \(n\equiv N_a\bmod M\) for any fixed
multiple M of \(12\cdot2^{s+1}K\) coprime to \(N_a\). Write
\(n=1+2^s kK\) and scale each tap to \(3^{2^{s-1}kU_p}\).
The original grid member has \(k=1\). With
\(q_p=K/\gcd(K,U_p)\), a scaled tap works exactly when three is a
\(q_p\)-th power modulo n. In a cyclic group with generator z write
\(3=z^j\). The exponent j is odd, so \(jU_p=K\bmod 2K\) is equivalent
to \(q_p\mid j\).

Put \(E=\mathbb Q(\zeta_M),\ \alpha=3^{1/K},\ H=E(\alpha)\).
The group over E acts by \(\alpha\mapsto\zeta_K^j\alpha\) and has
order K. Otherwise its order t is a proper divisor of K and
\(\alpha^t\in E\), placing \(3^{1/\ell}\) in E for an odd prime
\(\ell\mid K/t\). Its field is real and nonnormal by Eisenstein and
the nonreal conjugates, impossible inside an abelian extension.

The specified Frobenius on E fixes \(\zeta_K\). Its K lifts translate
the K roots by all \(j\bmod K\). A lift fixes a root of
\(X^{q_p}-3\) exactly when \(q_p\mid j\). These tests are invariant
under conjugation. Chebotarev therefore gives relative density \(1/q_p\)
in this progression and at most
\(6\cdot2^{64}(2^{b/3}+1)/D<2^{-137837632}\)
for any hit. Both decisions occur in every such progression.
This density concerns varying k. The individual \(k=1\) decisions
remain unknown. [Chebotarev density theorem](https://math.mit.edu/classes/18.785/2021fa/LectureNotes28.pdf)

## A limit on auxiliary polynomial tests

The union of successful translations has least period
\[
 J=\operatorname{lcm}_p q_p
   =K/\gcd(K,2^{810}+1)>2^{206755675}.
\]
Indeed its six subgroups are incomparable. For distinct p and r,
\(\gcd(K,U_p)\ge U_p/a>\gcd(U_p,U_r)=2^{b/(pr)}+1\).
Adding the stabilizer of the union to any subgroup gives a cyclic
subgroup inside the union. Its generator belongs to one of the six,
so incomparability forces the stabilizer into each one. Their intersection
preserves the union. The common gcd of the \(U_p\) uses
\(b/(3\cdot5\cdot7\cdot11\cdot13\cdot17)=810\).

Suppose a fixed list of integer polynomials decides any-tap success from
their splitting patterns on those primes, allowing finitely many exceptions.
Let L be their joint splitting field. Every automorphism of \(HL\) fixing
\(EL\) must translate the roots by a multiple of J. Otherwise composing
some lift with that automorphism changes the decision while preserving
its restrictions to E and L. Chebotarev realizes both conjugacy classes
infinitely often with the same congruences and splitting patterns.
Thus \(E(3^{1/J})\subseteq EL\), so the group of \(EL/E\) has a cyclic
quotient of order J.

To bound J from below, take \(C=\Phi_{2b}(2)\mid D\). Each prime \(q\mid C\) has
\(\operatorname{ord}_q(2)=2b\). If q divides \(2b\), reducing the
cyclotomic polynomial modulo q would require order
\(2b/q^{v_q(2b)}>q-1\) for every possible odd q. Here
\(\Phi_{mq^e}=\Phi_m^{\varphi(q^e)}\bmod q\) for \(q\nmid m\).
Thus \(q\ge2b+1\), too large to divide a. Its order also excludes every
\(U_p\), so \(C\mid q_p\) for every p and hence \(C\mid J\).

A lift of a generator of the quotient acts on the polynomial roots by a
permutation of order divisible by C. Each prime power exactly dividing C
must divide some cycle length. Assigning each to such a cycle gives a
total degree at least
\[
 \sum_{q^e\parallel C}q^e\ \ge\
 \frac{2b+1}{\log_2(2b+1)}\log_2 C > 1.0784\cdot10^{15},
\]
since \(x/\log_2 x\) increases here and
\(\log_2 C>\varphi(2b)-3=74649597\) by the
[cyclotomic product bound](grid_parallel_pellfirst.md#screen-and-independent-checks).
This restriction applies to fixed polynomial splitting patterns across
the progression. A calculation using the exact denominator at \(k=1\)
could exploit additional structure.

## Replay

On the [two smaller grids](grid_parallel_pellfirst.md#smaller-experiments)
a signed-power sweep and direct modular powers at the selected taps agreed
for all 125 and 214 labels. FLINT confirmed seven primes and one prime
respectively. For a positive control take \(b=10,s=6,a=41\).
The primes 1,601 and 78,401 are congruent modulo 38,400. At \(k=1,49\)
the residues of \(3^{160k}\) were 648 and 78,400. Only the second passed.
A separate two-subgroup example had 265 successful translations out of
2,665 and least period 533.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with numpy==2.5.5 --with python-flint==0.9.0 --python 3.12 python -B -u grid_parallel_pelltaps.py
~~~
