# Rational base components in early generalized Fermat sign tests

## Protocol · December 21, 2026

At a prime \(N=B^L+1\), \(J=2L=2^j\), \(B=2^s d\),
\(d\) odd and \(3\nmid B\), the [base-axis identity](gfn_rational_axis.md)
forces each prime r dividing B to be a J-th power.
Consider \(y=3^{(N-1)/(J2^k)}\) at an early checkpoint.
Try signs of \(1\pm ry,\ r\pm y\), using the actual
components of B. The previous [three-term argument](gfn_orbit_norm.md)
used dyadic rotations alone. A reproducible necessary
condition halfway through the plain square tail could
save millions of squarings before expensive proof work.

### Exact prime controls

An independent pilot on 128 proved \(B^8+1\) primes
with \(B=40u\) gave full affine rank on 32 signs.
The following two independent controls were then run,
with known results before the parent replication.
Use \(B=2^s r u,\ u=1\bmod 6,\ r\nmid u\). Set
\(k=\lfloor(sL-j)/2\rfloor\). For \((j,s,r)=(4,4,5)\)
and \((5,4,5)\) take the first 384 proved primes with
u at least 100,003 and 1,000,003 respectively. On these
the independent trial found all four-bit words on every
choice of four signs. Use the same 28 ordered coordinates
throughout, namely \(1-B^i y\) for \(0\le i<8\), and
\(1-vy,1+vy,v-y,v+y\) for \(v=2,r,2^s,u,ru\).
Compute nonzero Jacobi signs as bits. Record zeros and
exclude any such row only for the binary-rank check.

* Reconstruct both panels with FLINT proofs. Compare the
  orientation and the J-th power statements with direct
  modular arithmetic. Use different symbol and coverage
  implementations. Check all affine relations and the
  number of prime examples in every four-bit cell.
  Validate the endpoint inversion as a negative control.
* Before new labels, fix two additional panels of 640
  proved primes each, \((4,4,7)\) starting at u=300,001
  and \((5,5,11)\) starting at u=1,500,001. Require all
  407 linear, constant and distinct pair columns together
  to have full rank. Also require every word on every
  choice of five signs, with any missing cells retained.
  This falsifies candidate-independent exact Boolean rules
  of the stated sizes on the scaled progression. It makes
  no statistical prediction about the target primes.
* Use a separate natural control of the first 1,024
  survivors of primes through 4,095 per new panel with
  u at least 600,001 and 1,800,001 respectively. Classify
  every input. Compare the Euler endpoint to the earlier
  rank filters, including controls where a factor of the
  candidate divides an expression. The full proof stays
  mandatory for survivors. No tuning or training.

### Universal square classes and both physical grids

Enlarge the formal expressions at order \(2^{\ell+1}\)
to \(1-r y^a\) for all odd a modulo that order. Include
the values from **two consecutive checkpoints** simultaneously.
The full Galois 2-group suggests a reduction to independence
modulo squares of the odd parts
\(C_{r,\ell}=(r^{2^\ell}+1)/2^{[r\ {\rm odd}]}\).
Prove the reduction, account for all inverse and sign
aliases, and explain which actual prime data are beyond it.

The physical [shift-one grid](gfn_disjoint_grid.md) uses
prime components up to 1,489, the [shift-four grid](gfn_shift_four.md)
up to 2,017. Test all 305 primes through 2,017 except three
at once. For auxiliary primes \(p=1+h2^t\), \(h\mid2^{36}-1\),
\(1\le t\le23\), the exploratory census found 2,098
positions. Use the first 768 in increasing order. Evaluate
\(C_{r,\ell}\bmod p\) from \(\ell=23\) through 58, then
wrap by period 36. Require all 36 consecutive pairs to have
rank 610 and every auxiliary sign to be nonzero. Compare a
separate implementation. Also test the deliberately false
control of treating depths 36 apart as independent **on
this same witness list**. Distinguish lack of rank from
a true algebraic relation.

Use single-threaded, low-priority local arithmetic. Retain
the matched proof, replay, screen and incident costs at the
current 50% quotas. Grant zero speed credit without
a genuine rejection or certified ranking advantage.

### Follow-up on an absent word

The registered 640-prime panel at \((4,4,7)\) failed
the coverage gate by one cell. Independent reconstruction
identified positions \(10,16,18,19,21\) starting from zero
and signs \(+,-,+,-,-\). The other fresh panel passed.
The independent natural control found the missing cell
on a prime with \(u=620833\). Keep the original failed
gate. Test this prime by a direct predecessor proof with
base three for every component, independent signs and
coverage of the combined 641-prime set. Count natural
composites that the initially missing word would have
rejected. For a faster replay use the known predecessor
support at every positive and compare the selected u
digests to the original FLINT proof run.

### Stronger interpretation to check

If the rational rank succeeds, extend the conclusion
from square classes to all possible sign patterns on
comparison primes. Impose the congruence of N modulo
\(B^L\operatorname{rad}(B)\), J-th power conditions on
all prime divisors of B and the actual base-three root
selection. State precisely where replacing N with
comparison primes loses the defining integer equality.
Use the registered panels to challenge that limitation.

### Finite test of the rational power condition

Take \(B=2,L=8,J=16,m=B^L=256,N=257,M=64\).
At N, \(3^{48}=2\). Compare to the first 768 primes
\(p=257\bmod1536\) with \(z_2=z_3^{48}\), where
\(z_q=q^{(p-1)/256}\). Use at most \(2^{21}\) progression
positions. Check the nonresidue, the J-th power condition
and the base orientation. Count equality \(z_2=2\).
With \(y=z_3^4\) require all 64 words from the six signs
of \(1-2y^a\) for \(a=1,-1,3,2,-2,6\), respectively.
Report every zero, including the case \(p=N\). Test by
direct modular powers and an independent implementation.
This checks the relaxed prime model at small orders
outside the physical rank trial.

## Prime progression results

The [progression replay](gfn_base_twists.py) uses the first
proved primes in each frozen progression. The first run
proved the positives with FLINT. A separate reconstruction
with order witnesses for every prime dividing B produced
the same sorted u digests. In detail, a unit a with
\(a^{N-1}=1\bmod N\) and
\(\gcd(a^{(N-1)/q}-1,N)=1\) forces the full q-part of
\(N-1\) into the order modulo every prime divisor of N.
Use a possibly different a for each q. Since
\(N-1=B^L\), these witnesses force every prime divisor to
be at least N. The replay uses FLINT's primality routine
again for the explicit counterexample. For reproduction
the optional flag below selects the original FLINT route.

| j, s, r | k | Prime rows | Max u | Affine rank | Degree ≤2 rank | Bits queried | Cell counts |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 4, 4, 5 | 14 | 384 | 190,363 | 29 | 384 | 4 | 5–47 |
| 5, 4, 5 | 29 | 384 | 1,115,989 | 29 | 384 | 4 | 5–53 |
| 4, 4, 7 | 14 | 640 | 447,175 | 29 | 407 | 5 | **0–45** |
| 5, 5, 11 | 37 | 640 | 1,676,485 | 29 | 407 | 5 | 3–47 |

All 2,048 rows had nonzero signs. Every orientation and
all three J-th power checks passed. The inverse orientation
failed on every prime. The four-bit coverage checks
examined \(16\binom{28}{4}=327600\) cells per panel.
Five bits gave \(32\binom{28}{5}=3144960\) cells each.
A binary polynomial of degree at most two has 407
coefficients including the constant, after \(x_i^2=x_i\).
The two fresh panels each rule out every nonzero such
equation that would have to hold at all their primes.

### One failed coverage gate and an exact counterexample

Exactly one cell was missing in the first fresh panel.
In the natural control the same word occurs on **28
composites and a proved prime**. The prime is
\[
 u=620833=601\cdot1033,\quad B=69533296,\quad N=B^8+1 .
\]
For \(y=3^{(N-1)/2^{18}}\bmod N\), the five Jacobi
symbols in the order
\[
       2-y,\quad 1-16y,\quad 16-y,\quad 16+y,\quad 1+uy
\]
are \(+,-,+,-,-\). The single witness three satisfies
the predecessor conditions for each of \(2,7,601,1033\).
An independent computation found the same example. The
combined 641 rows cover every cell, with frequency
one through 45. The original 640-row gate stays failed.

Every decision tree querying at most five of these 28
binary signs, with later queries allowed to depend on the
answers, has a prime on every consistent path in each
fresh progression after including the counterexample.
Indeed any path fixing fewer coordinates extends to five,
and each assignment has been observed. Thus a lossless rule
on those bits must accept every nonzero sign vector. This
also applies to arbitrary functions of any fixed five-bit
subset. It allows different trees in the two progressions.
Rules using u itself or further information on the input
are outside that statement.

| Natural panel | Tested | Proven primes | Composite zeros with a proper gcd | Euler passes | Exact endpoint passes |
| --- | ---: | ---: | ---: | ---: | ---: |
| 4, 4, 7 | 1,024 | 116 | 4 | 116 | 116 |
| 5, 5, 11 | 1,024 | 51 | 14 | 51 | 51 |

Every positive passed the proof. A zero with a proper
common divisor is evidence of compositeness independent
of the binary pattern. The 18 such events among 1,881
small composites were measured after a 4,095 sieve. The
physical test uses a 79-bit screen. These counts supply
no calibrated rate for that population. There is no
trained-prior or hit-rate inference from the selected
positive controls.

## All rational prime components at two successive depths

For every \(\ell\ge23\) set \(M=2^{\ell+2}\) and use
a primitive M-th root Z. In one family take every
\[
  1-r Z^a,\qquad
  1-r Z^{2a},
\]
respectively for odd a modulo M and modulo \(M/2\),
and every prime \(r\le2017,\ r\ne3\), including two.
**Every nonempty subset has product with an odd valuation
away from all primes at most 2,017.** In fact the prime
where this occurs can be taken to be one modulo \(M/2\).
It remains so after extending to the dyadic tower.
This allows a common product rather than separate calls.
The reciprocal expressions \(r-Z^a\) and \(1-Z^a/r\)
reduce to \(1-rZ^{-a}\) up to monomials and scalars.
A plus sign is a half-period shift of the exponent.
Use one representative of each after these identities.
The restriction to the listed primes is essential to this
certificate. For example including both r and its square
across adjacent depths would introduce ordinary doubling
relations.

**Galois reduction.** The map to parities of prime ideal
valuations outside the small primes is equivariant under
the full Galois group of \(\mathbb Q(Z)\), a 2-group.
Any nonzero kernel has an odd number of nonzero vectors.
At least one is fixed, since nontrivial orbit sizes are
even. Fixed vectors select complete orbits, one per
r and depth. Evaluating the corresponding cyclotomic
polynomial gives the orbit product \(1+r^{2^v}\) for
\(v=\ell,\ell+1\). Every odd prime q dividing it has
\(\operatorname{ord}_q(r)=2^{v+1}\), hence
\(q=1\bmod M/2\) and \(q>2017\). Odd primes are unramified
in this field. For odd r the power of two in the product
is exactly two, since the product is two modulo eight.
Even outside valuations would therefore force a nonempty
product of rational integers
\[
      C_{r,v}=(1+r^{2^v})/2^{[r\text{ odd}]}
\]
to be a square. It suffices to certify their rational
square classes at much smaller auxiliary primes.

### A finite proof for every pair

The [norm replay](gfn_twist_norm.py) enumerated 512
divisors h of \(2^{36}-1\). The 11,776 positions
\(p=1+h2^t,\ 1\le t\le23\), yielded 2,098 primes by
FLINT. Use the first 768, ending at 13,212,109. At each
one and for \(v\ge23\), \(r^{2^v}\) has odd order or
is zero. It never equals minus one. As h divides
\(2^{36}-1\), another 36 squarings return exactly to
the same value. The Legendre bit of each integer C
therefore repeats, also when p divides r.

Across \(v=23,\ldots,58\), all 8,432,640 symbols were
nonzero and 4,126,068 were negative. On every one of
the 36 adjacent pairs, including the wrap to 23, the
610 binary columns had rank 610. The first prefix
attaining this was between 620 and 626 primes. An
independent implementation used trial division on the
retained primes, Euler powers, and elimination in 32-bit
words. Every total and rank matched. With a gap of 36
the ranks were exactly 305 because this same witness
panel repeats. A deficient modular rank in that case
makes no claim about rational dependence.

## Consequence for comparison primes with the same power data

This step distinguishes a generic sign obstruction from
a condition using the exact integer equality. Let
\(m=B^L=N-1\), with B from either physical grid. Assume
\(M\mid m\). Both grids have all prime components at
most 2,017 and avoid three. Fix a finite set P of primes
containing these small primes, and an auxiliary modulus W
divisible by \(m\prod_{q\in P}q\), coprime to N. Require
every prime in W to be less than \(M/2+1\) or otherwise
outside the odd supports above. This includes the complete
79-bit sieve modulus on a survivor when \(\ell\ge78\).
It also includes the entire small-prime table without
that extra depth. Enormous finite moduli here are for
an existence statement only.

Write \(F=\mathbb Q(\mu_m)\), \(A=\mathbb Q(\mu_W)\) and
\(E=F(q^{1/m}:q\in P)\). Prescribe \(z_q\in\mu_m\) with
\[
 z_q^{m/2}=(q\mid N),\qquad z_3^{m/M}=Z.
\]
The compatibility at three holds since \(N=5\bmod12\).
The following simultaneous conditions then permit
**every pattern of the two-depth signs** on infinitely
many comparison primes p, in a common reduction of the
roots of unity:
\[
     p=N\bmod W,\qquad q^{(p-1)/m}=z_q\bmod p
     \quad(q\in P).
\]
In particular \(3^{(p-1)/M}\) is the selected root Z and
its square is the adjacent checkpoint. Specifying the
\(z_q\) fixes all lower rational powers whose denominators
divide m. One can impose \(z_q^{m/J}=1\) at each
\(q\mid B\), matching the base-axis condition. The
physical grids have \(J^2\mid m\), so even choices
\(z_q\in\mu_J\) have this property. Since the odd
exponent vectors of the retained B are primitive,
Bézout permits their product with the multiplicities
of B to be any requested element of \(\mu_J\), including
the orientation imposed by three.

**Proof.** Use the automorphism \(\sigma_N\) of A acting by
exponent N. It fixes F. On each \(\sqrt q\) its sign is
\((q\mid N)\) by the quadratic conductor formula, since
\(N=1\bmod 8\). The field F contains \(\mu_m\), so E/F
is abelian. The intersection \(E\cap A\) is precisely
\(F(\sqrt q:q\in P)\). Indeed monomials in the chosen
positive m-th roots span E over F, and are eigenvectors
of its relative Galois group. Each nonempty character
space has dimension one since the ratio of two such
vectors is fixed. A stable subfield decomposes into such
spaces by the character projections over F. If a monomial
belongs to the intersection, it is real in an abelian
extension of the rationals. Complex conjugation commutes
with every automorphism, so all its conjugates are real.
Its m-th power is rational, forcing its square to be
rational. It lies in the indicated square-root field.
The converse follows from the quadratic conductors in W.

The assignments \(q^{1/m}\mapsto z_q q^{1/m}\) respect
the Kummer relations over F. If a product of rational
primes to exponents \(b_q\) is an m-th power in F, the
corresponding positive root is in F since F contains
\(\mu_m\). Its square is rational by the same argument,
so \(m\mid 2 b_q\) for each q. The assigned multiplier
on that root is the action of \(\sigma_N\) on the product
of \(\sqrt q\) to exponents \(2b_q/m\), which is one.
By Kummer theory the assignments give an automorphism
of E over F, agreeing with \(\sigma_N\) on their exact
intersection.

All the fields in EA are unramified at the odd witnesses
of the preceding rank proof, since only primes dividing W
can ramify. Hence the sign classes stay independent over
EA. Adjoin their square roots and prescribe either action
on each, with the already prescribed action on EA.
The resulting extension over F is abelian. Chebotarev
supplies prime ideals of F with that Frobenius, including
infinitely many degree-one ideals because higher residue
degrees have density zero. Reduction gives the asserted
primes and signs. This argument uses independently
reviewed character and ramification calculations.

There is no height guarantee. Even the congruence
\(p=N\bmod m\) can make the represented comparison
primes extremely sparse. At the actual candidate
\(p=N\) every \(z_q\) must reduce to the **literal
integer q**. At a comparison prime that value is instead
\(q^{(p-1)/m}\). In particular, actually requiring
\(B^L=-1\bmod p\) would restrict p to divisors of the
single integer N. The theorem rules out implications
from the relaxed data and supplies no random model or
primality verdict for N.

### Direct example of the difference

The [small-prime comparison](gfn_twist_norm.py) used
\(B=2,m=256,M=64\). It inspected 653,803 positions,
of which 99,766 were prime. The first 768 matches of
the prescribed \(z_2=z_3^{48}\) ended at 1,004,240,129.
All 64 six-bit words occurred between five and 21 times,
with no zero. Every prime passed the 16th power and
orientation checks. Only \(p=257\) gave \(z_2=2\).
An independent progression sieve and Euler signs
reproduced the counts.

## Decision and reproduction

The natural samples furnished a counterexample to the
only initially missing five-bit word. The two-depth
theorem leaves no sign-based rejection guaranteed just
by the specified rational power data and congruences.
Credit zero saved tests and 1.0000× speedup. Retain
the [complete budgets](gfn_order_remainders.md), including
114,396.698 T4-years for modeled 50% odds at recent nominal
peak prices. The next question is whether enforcing
the literal identities \(z_q=q\) can yield a compressed
comparison before forming the long endpoint. An identity
that just recovers the endpoint needs a separate cost
bound before further testing.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_base_twists.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_twist_norm.py
~~~

Append `--flint` to the first command to repeat the
original proven-prime selection. On a low-priority M4
thread the pilot field census used .12 CPU seconds.
The initial FLINT trial used 15.89 CPU / 16.00 wall
seconds and stopped at the failed five-bit gate. The
predecessor replay including the counterexample used
3.28 CPU / 3.33 wall seconds. The two norm runs used
1.74 and 2.07 CPU seconds, including the finite example
on the second run. Peak RSS 75,186,176 bytes. Independent
prime trials took .2131, .62 and 2.47 CPU seconds, the
independent norm calculation about .92 and the finite
control .17. No GPU, cloud or target-sized powering.
