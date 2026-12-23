# A primality certificate for a Mersenne cofactor via two elliptic traces

Write \(2^p-1=fC\) with known \(f\), \(C>1\), \(\gcd(f,C)=1\) and \(p\) an odd prime. A certificate of the form below proves \(C\) prime. **The small replay recovers all four valid cyclic maps out of 170 normalized returns at \(p=11\).** The [input screen](cm_coverage.md) finds suitable norm witnesses for all 16 pending Lucas–Lehmer cases. Their primality is open. Constructing a certificate at that size and verifying it at affordable cost both remain open.

## Sufficient data

Let \(A\) be a finite étale algebra faithfully flat over \(\mathbb Z/C\), for example \((\mathbb Z/C)[i]\) with \(i^2=-1\). Take an elliptic curve over \(A\) with endomorphisms \(\iota,F\). Require \(\iota^2=[-d]\) for a positive integer \(d\), with \(2d\) invertible. Check the following conditions.

1. The degree of \(F\) is \(D=2^p\) on each fiber. A chain of \(p\) degree-two isogenies followed by an isomorphism suffices.
2. On invariant differentials \(F\) acts by **1 over the full ring** \(A\). Multiply the scaling factors of the maps.
3. For every geometric fiber over a prime dividing \(C\), verify the integer traces
   \[
       \operatorname{tr}(F\iota)=0,\qquad
       \operatorname{tr}(F(1+\iota))=2 .
   \]
   The methods below give sufficient checks without a factorization. Products denote composition. One may instead verify \((F-1)\iota=-\iota(F-1)\) as a geometric identity.

### Why these checks prove primality

Fix any \(r\mid C\) prime and a geometric fiber above it. Put \(g=F-1\). Additivity gives \(\operatorname{tr}F=2\), hence \(g\) has trace zero and norm \(D-1=fC\). Here norm means degree and trace means the scalar sum of a map and its dual. The two trace-zero elements \(g,\iota\) have duals \(-g,-\iota\). Thus \(g\iota+\iota g=\operatorname{tr}(g\iota)=0\). Conversely anticommutation implies trace zero for \(g\) by conjugation and hence both trace conditions.

These elements give a unital homomorphism from the rational quaternion algebra
\[
                          (-d,-fC)_{\mathbb Q}
               \longrightarrow \operatorname{End}^{0}(E_{\overline{\mathbb F}_r}).
\]
The source is simple, so the homomorphism is injective. By the ordinary and supersingular classification of elliptic endomorphism algebras, the target must be the quaternion algebra ramified exactly at \(r\) and infinity. Both have dimension four and are isomorphic. Since the source depends only on the input integers, two distinct prime divisors of \(C\) would give incompatible ramification sets. Thus \(C\) is a prime power. This step uses the classical Deuring classification.

For an alternative local explanation, suppose the curve descends to \(\mathbb F_r\) and \(\iota\) is conjugated to \(-\iota\) by its Frobenius \(\pi_r\). Every prime divisor of \(C\) is inert in \(K=\mathbb Q(\sqrt{-d})\), since it is unramified and \(K\) embeds in the local division algebra. The element \(g\pi_r^{-1}\) centralizes \(\iota\), hence lies in \(K\), with norm \(fC/r\). At each inert prime the valuation of a field norm is even. Consequently \(v_q(C)\equiv [q=r]\pmod 2\) for every \(q\mid C\) prime. Changing \(r\) gives a contradiction if two distinct primes divide \(C\).

### Excluding powers

Write \(r^a\parallel C\), suppose \(a\ge2\), and work in one unramified component above \(\mathbb Z/r^a\). At the identity take formal series \(h(X)=[r]\bigl(X\bigr)\) and \(g(X)=\sum_{j\ge1}b_jX^j\). Supersingularity gives order \(r^2\) for \(\bar h\) modulo \(r\). On that fiber \(g\circ g=[-fC]\) by the characteristic equation, so \(\bar g\) has order \(N=r^a\). The factor prime to \(r\) has unit derivative. In particular \(b_N\) is a unit.

The differential of \(g\) vanishes modulo \(r^a\). Pulling back an invariant differential \(u(X)dX\) gives \(u(g)g'=0\), hence \(j b_j=0\) there. In the ring truncated modulo \((r^2,X^{N+1})\) it follows that
\[
                   g(X)=b_N X^N+r Q(X^{N/r}),\qquad Q(0)=0.
\]
Indeed \(v_r(j)<a-1\) implies \(b_j=0\bmod r^2\), and all \(j<N\) have \(b_j=0\bmod r\). Now \(g(h(X))=0\) in this truncation. The coefficient of \(X^N\) in \(h^N\) is \(r^N\), and \(\bar h^{N/r}\) starts at degree \(rN>N\). On the other hand the ordinary product \(g(X)^2\) vanishes there, so \(h(g(X))=r b_N X^N\ne0\). This contradicts commutation with \([r]\) and proves \(a=1\).

## Why a prime can have such a certificate

Suppose \(C\) is prime, inert in the chosen field \(K\), and \(f=N_K(\alpha)\) for an integral \(\alpha\). Take a supersingular reduction of a curve with the full CM action over \(\mathbb F_{C^2}\), with an \(\mathbb F_C\) model on which Frobenius acts on the CM field by conjugation. For the odd-class-number choices in the [coverage calculation](cm_coverage.md), the CM class action has a Frobenius-fixed \(j\)-invariant. One can use the corresponding descent with conjugation on the CM action. At exceptional \(j\) one must check this action for the chosen model. In the Gaussian example it follows immediately from \(i^C=-i\).

With \(\iota=\sqrt{-d}\), set \(F=1+\alpha\pi_C\). The term \(\alpha\pi_C\) anticommutes with \(\iota\), has zero differential and degree \(fC\). Thus \(F\) is separable of degree \(1+fC=2^p\). Since \(\pi_C^2=[-C]\), all subgroups of the geometric kernel of \(F\) are stable over \(\mathbb F_{C^2}\). Successive order-two quotients therefore give a chain over that field. The argument permits backtracking if the kernel is noncyclic. It is an existence argument. Writing \(\pi_C\) as coordinate powering assumes a prime field and supplies no such verified chain for an unknown \(C\).

## Deterministic verification and scaling

The two traces avoid a repeated eigenvalue in the desired reduction. For \(G=F\iota\) and \(H=F(1+\iota)\) the degrees are \(dD\) and \((1+d)D\). Assuming \(C\) coprime to \(1+d\), both are units. The target discriminants modulo every \(r\mid C\) are both \(-4d\), a unit. In contrast \(F\) itself has target discriminant \(4-4D\equiv0\bmod C\).

For each map separately, a witness can give a lifted endomorphism of a lifted curve over an étale lift modulo \(C^k\), reducing to the specified map. Verify the chain, closure and reduction. The two lifted curves may differ. If the lifted map of degree \(m\) scales differentials by \(w\), check
\[
                    w+m/w=T \pmod {C^k},
             \qquad T=0\ \text{or}\ 2.
\]
In each component the sum with the dual is multiplication by its geometric trace, by rigidity of homomorphisms over a nilpotent thickening. Taking differentials gives agreement with \(T\) modulo \(r^{ak}\). The bound \(|\operatorname{tr}|\le2\sqrt m\) proves equality if \(r^{ak}>4\sqrt m\). The computation follows the lifting technique of Panny, Robert and Sferlazza, applied here to two auxiliary maps. [Hensel-lifting black-box algorithms and fast trace computation for elliptic-curve endomorphisms, §5](https://www.math.u-bordeaux.fr/~damienrobert/pro/publications/articles/lifting_traces.pdf)

The precision guarantee must hold for **each possible prime divisor**. A trace computed modulo \(C\) could represent different integers on different components. For the first unresolved exponent \(p=332196427,\ d=1\), the bound \(r\ge2p+1>2^{29}\) follows from the order of 2. Taking \(58k>p+5\) gives \(k=5{,}727{,}525\). One full residue modulo \(C^k\) then needs about **238 TB** in binary, before the quadratic extension. This is a sufficient worst-case precision for this method. Simply listing one unrestricted quadratic coordinate per chain step would take about **27.6 PB** before lifting. A compressed construction would have to address verification as well.

An alternative geometric test takes prime-to-\(C\) torsion of order \(L\) with \(L>2\sqrt d(\sqrt D+1)\). Check that \(g\iota+\iota g\) kills all of \(E[L]\), for example via the separate full torsion groups of pairwise coprime factors of \(L\). The degree norm and triangle inequality bound its degree by \(4d(\sqrt D+1)^2<L^2\), forcing zero. This permits exact symbolic arithmetic, with complete treatment of all components and all points. A test using only distinct primes below \(2^{32}\) needs more than five million such primes even in the smallest pending case.

## Reproducible example

Here \(2^{11}-1=89\cdot23\), \(E:y^2=x^3+x\), \(\iota(x,y)=(-x,iy)\), and \(\alpha=5+8i\). Over the quadratic field with \(i^2=-1\), the normalized degree-two step with root \(e\) on the model \(y^2=x^3+Ax+B\) takes \(t=3e^2+A\) and
\[
 x'=x+t/(x-e),\quad y'=y(1-t/(x-e)^2),\quad
 A'=A-5t,\quad B'=B-7et .
\]
The next roots are \(-2e\) and \(e\pm2\sqrt t\). Omitting the dual root \(-2e\) enumerates cyclic paths.

* [Chain replay](cm_chain.py) enumerates \(3\cdot2^{10}=3072\) paths, of which 170 return to the same model with differential 1. Four pass the identity at all 576 points. In this example, if the difference map is nonzero, its differential vanishes and its inseparable degree is at least 23. Killing 576 points would require degree at least \(23\cdot576>4(\sqrt{2048}+1)^2\). Thus this test suffices here.
* The script also checks the generic rational functions of two chains directly. For \(g(x,y)=(X(x),yY(x))\), the identity is equivalent to oddness of both \(X,Y\). The chain agreeing with \(1+(5+8i)\pi_{23}\) passes. The chain agreeing with \(-45+\pi_{23}\) has degree \(45^2+23=2048\) and differential \(-45\equiv1\), yet only 16 points pass and the symbolic identity fails. For either claimed match, equality on all 576 points plus equal differential forces equality by the same degree argument with bound \(4D\).
* [Trace replay](cm_lift.py) lifts both auxiliary maps modulo \(23^2\) for every return. It varies \(B\) by \(23b\), lifts simple roots by Newton's formula, restores \(A\) by a final scaling and solves the linearized closing condition for \(B\). The first map uses scaling \(i\) before the chain. For the second, the quotient by \((0,0)\) followed by scaling \(1+i\) represents \(1+\iota\). The script incorporates both scalings into the final isomorphism by rescaling the kernel roots. It verifies closure before extracting either trace.
* An independent count uses \(2F=a+bi+(c+di)\pi_{23}\). Integrality requires \(a\equiv d,\ b\equiv c\bmod2\) since Frobenius and \(i\) have the same nontrivial action on \(E[2]\). These elements give an index-four enlargement of \(\mathbb Z[i,\pi_{23}]\) with reduced discriminant 23, hence the full maximal order. Enumerate \(a^2+b^2+23(c^2+d^2)=8192,\ a\equiv2,\ b\equiv0\bmod23\) and exclude elements divisible by 2 in this order. The resulting histogram of \((-b,a-b)\) agrees in all **30 trace pairs** with the two lifts. Twenty paths have trace 2 for \(F\). Only four have both required traces.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B cm_chain.py
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B cm_lift.py
~~~

This certificate addresses proof **after** isolating a candidate. The [archive discovery model](proof.md) still needs much larger factors than can currently be recovered. The demonstrated controls contribute no measured reduction to discovery time.
