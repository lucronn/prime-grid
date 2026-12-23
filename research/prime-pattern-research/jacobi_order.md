# How far does the Jacobi series have to be expanded?

## Protocol · 2026-12-17

Use the [binary class test](dyadic_mass.md) on the
[inert TF28 set](inert_cube.md), \(h=5179132\),
\(N_k=k2^n-1\), \(n=332192807\), \(k=3,6\bmod9\),
\(k\le B=2^{28}\). Keep the same 20-moment and
timing assumptions. Price generation, sieving,
selection, false passes, deterministic Lucas proof
and independent U replay. Stay on one low-priority
local core with no giant candidate or accelerator.

1. At \(u=Z+Z^{-1}\) compare the lowest degree of
   \(\sum_{d\mid M}(Z^d+Z^{-d})\) over the binary
   field with the previous signed-class order \(L\).
   Test the proposed exact orders \(1+2L\) in \(u\)
   and \(2+4L\) in \(Z+1\). Use all odd \(M<4096\),
   including powers. Check the sparse degrees
   \(2^j-1\) by direct divisor classes and test their
   information content on inputs congruent to minus
   one. Compare low coefficients from the Jacobi
   quotient, a divisor-sum recurrence and a proposed
   duplication in the odd-square series \(\Delta\).
   Check odd degrees through 31 and indices through
   2047. Verify restricted formulas through degree
   nine at indices seven modulo eight.
2. Challenge the cheapest truncated test at **actual
   target indices**. Before seeing results, use primes
   \(B<p<2^{34}\), \(p=\pm1\bmod2^{14}\).
   Sieve both progressions, find \(k=2^{-n}\bmod p\)
   in range, and use the existing TF28 sieve once to
   check membership. Verify \(p\) by independent
   trial division and the exact first power by
   forward exponentiation modulo \(p^2\). Store a
   reproducible factor list with all screened hits.
   Count distinct forced false passes by truncation
   order. Compare an equal number of nearby ordinary
   odd trial moduli with the same small-prime filter
   and input mask. Retain every verified factor as
   shared information thereafter. Require a reduction
   beyond cheap conventional sieving before attributing
   any search improvement to the Jacobi test.
3. Compare uniform, TF997, several low terms and an
   exact class test on the eight deduplicated TF64
   controls. Measure setup, missed primes, false
   positives, proof and replay. Bound the storage
   of full truncation and the access cost of direct
   Lambert summation. No ranked holdouts are used.
4. Attempt one ordinary odd-character coefficient
   over the quadratic extension of a previously
   proven Mersenne field. Prove the root order,
   consider both signs and repeated prime powers,
   and check the scalar on all odd \(M<2048\)
   over small fields. Use all 256 TF64 subsets
   with a compatible small conductor. Reject a
   method that assumes a free coefficient extractor
   or a free long discrete logarithm.

### Implementation choices before measuring

The trial-budget control uses the first 2,064,384
odd numbers above \(B\), matching the two sparse
progressions before compositeness filtering. Sieve
both arms by all odd primes through \(2^{17}\),
taking care at open endpoints. Pre-filter proposed
multipliers using primes through 257 in both arms
before the single TF28 membership pass. Check the
existing population and sum. Count overlaps in both
arms and deduplicate by multiplier for the update.
A target multiplier has only one representative
because \(p>B\). Use low terms through degrees
1, 3, 5, 9 and 13 on the eight small controls.

### Exploratory extension after the first small checks

An agent observed a degree-13 identity through 32768.
Test it by an exact finite closure of formal binary
sections, independent of its observed coefficients.
Check the projection of degree 19 by the duplication
recurrence and the equality of the corresponding
paired divisor kernels modulo 64. The symbolic
calculation must close with zero constant term at
every state. Also test all indices minus one modulo
64 up to 4095. No target ranking uses this grid.

### Post-sieve sensitivity protocol

After counting the exclusions, compare three conditional
models. Keep the previous per-position rate, preserve
the previous whole-pool count model, or price the actual
union of tested primes by the usual local survival product
\(\prod_p(1-1/p)\). Compute the last product before
comparing its predicted count with the observed count.
Deduplicate the moduli themselves and recheck the sum
of the reciprocal primes by bounding the second-order
logarithmic remainder. Report all three medians. This is
a model sensitivity check on the same sieve, with no
new test of enrichment or independent sample of primes.

## What the order measures

Work over \(\mathbb F_2\). Put \(u=Z+Z^{-1}=(Z+1)^2/Z\)
and \(C_d(u)=Z^d+Z^{-d}\). For odd \(M\), the previous
[Jacobi logarithmic derivative](dyadic_mass.md) gives
\[
 P_M(u)=[q^M]\frac{Z\partial_Z J}{J}
       =\sum_{d\mid M} C_d(u).
\]
Here use the full Laurent polynomial before imposing a
relation on \(Z\). Odd \(d\) give only odd powers of \(u\)
by the recurrence \(C_{d+1}=uC_d+C_{d-1}\).
For each odd prime \(p\), set
\(a_p=\max(v_2(p-1),v_2(p+1))\). Then
\[
 C_p+u=Z^{-p}(Z^{p-1}+1)(Z^{p+1}+1)
\]
has order \(2+2^{a_p}\) at \(Z=1\). Consequently
\(C_p=u+u^{1+2^{a_p-1}}+\cdots\).
Let \(T_p f=f(C_p)\). On an odd-power series with
leading term \(u^b\), \(1+T_p\) raises the order by
exactly \(2^{a_p-1}\). The first binomial term survives
since \(b\) is odd, and higher terms of the input
start strictly later after this operation.

The substitution operators commute and \(T_p C_d=C_{pd}\).
The polynomial \(1+T+\cdots+T^e\) has multiplicity
\(2^{v_2(e+1)}-1\) at one. Its residual factor evaluates
to one there and preserves the leading coefficient.
Applying these local operators to \(u\) proves
\[
 L(M)=\sum_{p^e\parallel M}
       (2^{v_2(e+1)}-1)2^{a_p-2},\qquad
 \operatorname{ord}_u P_M=1+2L(M),\qquad
 \operatorname{ord}_{Z+1}P_M=2+4L(M).
\]
This also covers the empty product. For \(N_k=7\bmod8\),
\(L(N_k)\) is even since its parity counts odd exponents
at \(p=\pm3\bmod8\) and the Jacobi symbol
\((2/N_k)=1\). It is positive since \(N_k\) is nonsquare.
The candidates are pairwise coprime, so the full original
block vanishes through degree \(8h+1\) in \(Z+1\)
regardless of its prime count.

For the product \(M\) over any subset, the [proper-divisor
bound](conic_divisor.md) at \(S=83065262\) and the
[total order bound](dyadic_mass.md) give a contribution
below \(2^{83065284}\) from all composite positions together.
A prime contributes \(2^{n+v_2(k)-2}\). Hence
\[
 \left\lfloor L(M)/2^{n-2}\right\rfloor
 =\sum_{k\ \mathrm{selected},\ N_k\ \mathrm{prime}} 2^{v_2(k)}.
\]
Its nonzero status answers the subset question, provided the
order can be obtained. The coefficient vector up to the
composite bound alone would need exponentially many bits.

### Why a sparse set of degrees fails

For odd \(r\) put \(A_r=[u^r]Z(\partial_Z J)/J\). Each
factor of \(J\) gives a geometric expansion, so
\[
 A_r(q)=\sum_{m\ge1}\left(\frac{q^m}{1+q^{2m}}\right)^r .
\]
The contribution of odd \(d\mid M\) to \([q^M]A_r\)
is zero for \(d<r\). Otherwise it is
\(\binom{(d-r)/2+r-1}{r-1}\bmod2\), equal to one
when \((d-r)/2\) and \(r-1\) have no common set bit.
For \(r=2^j-1,\ j\ge2\), this selects precisely
\(d=2^j\pm1\bmod 2^{j+1}\). These two classes are
self-inverse and exchanged by negation. If \(M\) is
nonsquare and congruent to either sign of one modulo
\(2^{j+1}\), the involution \(d\mapsto M/d\) cancels them.

On a single target, this covers \(j<n+v_2(k)\).
For \(j\ge S\), all proper nontrivial divisors are
excluded by the continuant result, and only \(N_k\)
itself can contribute, exactly at \(j=n+v_2(k)\).
Thus **every one of these sparse bits is determined by
the multiplier** for both primes and composites.
Without the divisor bound the boundary bit can vanish,
as at \(27,119,495,2015\) for \(j=2,3,4,5\).
[Exact checks](jacobi_order.py) matched 2,048 order pairs
and 22,528 sparse bits, including 1,023 forced zeros.

## Actual target composites and the conventional control

The [two-band sieve](jacobi_band.py) enumerated each
progression by crossing out multiples of odd primes
through \(2^{17}\). Each remaining \(p>B\) can hit at most
one \(k\), obtained from \(2^{-n}\bmod p\).
The [TF28 census](dyadic_sieve.c) reproduced the old
population and multiplier sum. The factor audit checks
primality of each stored \(p\) by trial division, then
\(N_k=0\bmod p\) and \(N_k\ne0\bmod p^2\) by forward
powering. The two arms have equal initial slots and
different distributions of \(p\) and CPU costs.

| Arm | Slots | Primes | In-range proposals | Distinct after TF257 | Distinct TF28 hits |
| --- | ---: | ---: | ---: | ---: | ---: |
| Both signs modulo \(2^{14}\) | 2,064,384 | 182,605 | 2,872 | 870 | 249 |
| Nearby odd integers | 2,064,384 | 212,441 | 46,973 | 13,983 | 4,200 |

Two multipliers occur in both arms. The [saved witnesses](jacobi_factors.txt)
have 4,451 distinct pairs on **4,447 distinct candidates**,
of which four have two factors each. Their unique multipliers
sum to 592,933,711,050. Use **5,174,685 unresolved positions**
with sum 694,437,611,830,389 for subsequent comparisons on
this mask. Share all exclusions with every method. The
87,321-byte file has SHA-256
`effa91102bae04ceacf67e0cf1b2b65bdd3c535e6217a364c64995b0508c8ee8`.

Before those factors were revealed, the sparse arm
certified the following minimum numbers of false passes
for any test that accepts a zero prefix through degree
\(2^{t-1}\) in \(u\). Each factor has exponent one.

| \(t\) | 14 | 15 | 16 | 17 | 18 | 19 | 20 | 21 | 22–25 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| \(a_p\ge t\) | 249 | 129 | 67 | 35 | 23 | 10 | 3 | 2 | 1 |

For example \(k=102986409\) has
\(p=1107296257=33\cdot2^{25}+1\). Its Jacobi
coefficients vanish through \(u^{2^{24}}\), or degree
\(2^{25}+1\) in \(Z+1\). These are guaranteed examples,
with no estimate of the full false-pass rate. All
credited eliminations came from conventional division.
The nearby band found about 17 times as many distinct
composites for the same starting slot count.

## Reductions to odd squares

Write \(x=\Delta(q)=\sum_{d>0,\ d\ {\rm odd}}q^{d^2}\),
the mod-two discriminant series. Temporarily distinguish
\(A_r(q)\) from its expansion \(\mathcal A_r(x)\).
The prime-researcher derivation uses
\(h(t)=t/(1+t)\), \(g(t)=t/(1+t)^2=g(1/t)\) and
\[
 X(Z)=\sum_{j\in\mathbb Z}g(Zq^j)
     =1/u+\sum_{r\ {\rm odd}}u^r A_r(q).
\]
Pair the positive and negative indices and expand \(g\)
as the sum of odd powers. Squaring \(X(Z)\) selects the
even indices in \(X(Z^2)\). Thus
\(X(Z)^2(X(Z^2)+X(Z)^2)\) sums pairs whose indices
differ by a positive odd \(d\). At fixed \(d\),
use \(b=q^d,\ t=Z^2q^j\) and
\[
 g(t)g(bt)=g(b)(h(t)^2+h(bt)^2).
\]
Summing over lower indices \(j\) telescopes to \(d g(b)\)
since the limiting values of \(h\) are one at the
negative end and zero at the positive end. Summing
over odd \(d\) gives \(x\) by divisor pairing.

Set \(w=u^2\),
\(F(w,x)=1+\sum_{j\ge0}\mathcal A_{2j+1}(x)w^{j+1}\)
and \(G=1/F=\sum_{h\ge0}B_h(x)w^h\). Since \(uX=F\),
the identity above gives
\[
 F(w,x)=F(w,x^2)+wxG(w,x^2),\qquad
 G(w,x)=\frac{G(w,x^2)}{1+wxG(w,x^2)^2}.
\]
In particular,
\[
 \mathcal A_{2h+1}+\mathcal A_{2h+1}^2=xB_h^2,\qquad
 B_0=1,\qquad B_h=\sum_{j<h}\mathcal A_{2j+1}B_{h-1-j}
 \quad(h>0).
\]
The first equation has a unique solution with zero
constant term by summing iterated squares. This constructs
the claimed expansions inductively. Direct Jacobi division,
Lambert summation and duplication agreed on **32,768**
coefficient comparisons through odd degree 31 and
\(q\)-index 2047.

### Restriction to indices ending in ones

Each \(x^m\) has support only at indices \(m\bmod8\).
Write \(A_r|_7=x^7 f_r(y)\) for the terms at indices
seven modulo eight, \(y=x^8\). In the odd part of
\(\mathcal A_{2h+1}\), expand \(x[w^h]G(w,x^2)\)
twice by the preceding formula for \(G\). The result is
\[
 f_{2h+1}(y)=
 \sum_{i,j} y^{(1+2i+4j-7)/8}
 [w^{h-i-j}]G(w,y)^{2i+2j+1},
\]
where \(i,j\ge0\), \(i+j\le h\), \(1+2i+4j=7\bmod8\)
and \(\binom{2i+j}{j}\) is odd. Put
\(a=\mathcal A_1(y)\), \(b=\mathcal A_3(y)\), so
\(y=a+a^2,\ b+b^2=ya^2\). Then
\[
 f_1=f_3=0,\quad f_5=1,\quad f_7=1+a,\quad
 f_9=y+b,\quad f_{11}=ab .
\]
The \(A_5\) kernel selects \(5,7,9,11\bmod16\).
Pairing \(d\) with \(N/d\) reduces its parity to
the count of divisors \(3\bmod8\) for \(N=15\bmod16\)
or \(1\bmod8\) for \(N=7\bmod16\).

Now \(f_9+f_{11}=y+y^2+(1+a)(b+y)^2\).
The final term times \(x^7\) vanishes on indices
\(-1\bmod16\) by the \(A_7\) pairing and the support
of the square. On \(-1\bmod32\), the sum of the
kernels for \(A_5,A_{11}\) is invariant under
\(d\mapsto-d^{-1}\bmod32\). Nonsquareness makes
the paired sum zero. Therefore, on these indices,
\[
 [q^N] A_9=[q^N]\bigl(\Delta^7+\Delta^{15}+\Delta^{23}\bigr).
\]

### A finite identity certificate for degree 13

Let \(U(q)=(\sum_{j\ge0}q^{j(j+1)/2})^7\).
Then \(x^7=q^7 U(q^8)\), so stripping the last
three ones of the index in \(x^7v(x^8)\) leaves
\(U(q)v(\Delta(q))\). For series in \(y\) let
\(C_i\) extract coefficients \(2j+i\) to index \(j\)
and let \(\Lambda_i\) do this in \(q\). Define
\(H(v)=C_0v+(1+a)C_1v\). We have
\[
 \Lambda_1(Uv(\Delta))=\Lambda_1(U)H(v)(\Delta).
\]
Indeed \(v=(C_0v)^2+y(C_1v)^2\) and
\(y=(1+a)+(1+a)^2\), with
\(\Lambda_1(U(1+a)(\Delta))=0\) from \(A_7\).
Also \(H(1+ab)=1+b\). The pairing for \(A_{11}+A_5\)
therefore implies
\(\Lambda_1(\Lambda_1(U)(1+b)(\Delta))=0\).
If \(C_1((1+b)H(v))=0\), the series \(H(v)/(1+b)\)
is a square since \(1+b\) is a unit. This proves
vanishing of \(x^7v(x^8)\) at all indices \(-1\bmod32\).

For \(v=f_{19}+1+y+y^3+y^8\), the
[formal certificate](jacobi_sections.py) proves this
last section zero. It uses
\((C_0,C_1)\mathcal A_{2j+1}=(\mathcal A_{2j+1},B_j)\),
the product rule and \(C_i(g^2 f)=g C_i(f)\).
Starting with 35 terms, the two sections close on
102 formal states of at most 39 terms each. Every
constant coefficient is zero. Every coefficient of
the original state is a reachable constant coefficient
by reading binary digits from the low end. This
certifies an identity for all indices.

Finally the sum of the kernels for degrees 5, 13
and 19 is invariant under \(d\mapsto-d^{-1}\bmod64\).
All 32 odd residue checks passed. Hence, on
\(N=-1\bmod64\),
\[
 \boxed{[q^N] A_{13}=[q^N]\bigl(\Delta^{15}+\Delta^{31}+\Delta^{71}\bigr).}
\]
All 64 such indices through 4095 agreed on a direct
check. The initial observation through 32768 was
exploratory. The proof uses formal closure instead of
extrapolating the finite data.

### Why a polynomial exists for each fixed odd degree

A second argument from the prime-researcher agent
uses classical modular forms. It gives existence with
a potentially very large degree. Take \(2^t>2r\),
\(t\ge3,\ s=t+2\), and an even character \(\psi\)
modulo \(2^s\) sending five to a primitive root
\(\zeta\) of order \(2^{s-2}\). The weight-two
Eisenstein series for \(\bar\psi,\psi\) has trivial
nebentypus and level \(2^{2s}\), with positive-index
coefficients
\[
 \sum_{d\mid N}d\,\psi(d)\bar\psi(N/d).
\]
At \(N=-1\bmod2^{s-1}\), \(\psi(N)=\pm1\).
Thus modulo two in \(\mathbb Z[\zeta]\) these coefficients
are \(\sum_{d\mid N}\zeta^{2\lambda(d)}\), where
\(d=\pm5^{\lambda(d)}\bmod2^s\).
In the power basis the even slots distinguish
\(\lambda(d)\bmod2^{s-4}\), exactly \(d\bmod2^t\)
up to sign. Reducing a power by the degree of the
cyclotomic polynomial just changes its sign. The
coefficient \([u^r]C_d\) depends only on this class
since \(Z^{2^t}+1=(Z+1)^{2^t}\) and \(2r<2^t\).

Apply the integral coordinate functional sending
each even basis power \(\zeta^{2j}\) to the bit
\([u^r]C_{5^j}\) and odd slots to zero. Over the
rationals this functional is a field trace after
multiplication by a fixed element of the dual basis.
It therefore gives a modular form of the same level
by combining Galois conjugates, with integral expansion
at infinity and the required coefficient parity.

To lower level \(2^v\) by two, multiply the form by
a sufficiently large power of
\(g=E_4(2^{v-1}\tau)-16E_4(2^v\tau)\equiv1\bmod2\)
and take the unnormalized trace to level \(2^{v-1}\).
For \(v\ge2\), the extra coset with lower row
\((2^{v-1},1)\) and upper row \((1,0)\) gives
\(g|_4\gamma=E_4(z)-E_4((z+1)/2)\),
\(z=2^{v-1}\tau\), divisible by 16 in the cusp
expansion. At \(v=1\) the two extra terms use
\(E_4(\tau)-E_4((\tau+j)/2)\), \(j=0,1\).
Bounded denominators at the finitely many cusps
of congruence forms ensure all extra terms vanish
modulo two for a sufficiently high power. The
trace has the same reduction at infinity. Iterating
reaches level one. Its triangular integral basis
\(\Delta^j E_4^a E_6^b\) reduces to powers of
\(\Delta\). This proves the existence statement
on the specified progression for any fixed \(r\).
The proof gives no small target degree or fast
coefficient extraction algorithm.

## One coordinate over a known finite field

Set \(m=136279841,\ Q=2^m-1\), using the
[verified GIMPS prime](https://www.mersenne.org/primes/?press=M136279841)
as the field characteristic. Over \(\mathbb F_{Q^2}\)
take \(i^2=-1\) and \(z=3+2i\). The norm 13 is a
nonsquare modulo \(Q\) by \(Q=5\bmod13\) and quadratic
reciprocity. Then \(w=z/\bar z=z^{1-Q}\) satisfies
\(w^{(Q+1)/2}=-1\) by the norm criterion, giving
exact order \(2^m\). Define the odd character
\(\chi(-1)=-1,\ \chi(5)=w\) modulo \(2^{m+2}\).

For a product \(M\) over a subset \(I\) of the mask let
\[
 D(M)=\sum_{d\mid M}\chi(d)
     =\prod_{p^e\parallel M}\sum_{j=0}^e\chi(p)^j .
\]
This is the reduction of a positive-index weight-one
Eisenstein coefficient by sending its character root
to \(w\). A prime position has exponent one by
coprimality and gives \(\chi(N_k)=-1\), killing the
product. Every prime in a composite position has
\(a_p<S\), so its signed power of five has order
\(2^{m+2-a_p}\) by lifting powers of five. The sign
does not affect an order divisible by four. The
exponent of two in this order is at least 53,214,582.
By TF28 and coprimality, \(e+1<2^{24}\) even for
the product. Thus no other local sum vanishes.

Conjugation gives \(D^Q=\chi(M)^{-1}D=(-1)^{|I|}D\)
by reindexing \(d\mapsto M/d\). The value is real for
even subsets and purely imaginary for odd ones.
Consequently \(\operatorname{Re} D-\operatorname{Im} D\)
is a single base-field coordinate whose vanishing
is equivalent to a prime being present. It takes
17,034,981 bytes. A literal index \(M\) still takes
about 215 TB. Direct character evaluation involves
a base-five logarithm modulo \(2^{136279843}\) and
large field powers. Enumerating all divisors or
generating a series through the requested index
also exceeds the budget.

[Small field checks](jacobi_character.py) at
\(Q=7,31,127\) matched direct and factored sums
on 3,072 inputs with 188 zeros, including 168
one-coordinate checks on the specified sign classes.
A separate agent checked 126 guarded instances and
28 pairs. At \(Q=31\) all 256 TF64 subsets agreed,
with four containing no prime. Bisection found the
first prime in four calls and 1,046 divisor visits.
The other five primes went untested by design.
The first run took 1.244 ms through proof and replay,
and the later sensitivity run took 0.438 ms.

## How the sieve changes the time estimate

Let \(h=5179132,\ s=5174685\) and
\(p_0=1.7810724\cdot28/(n+28)\). For any fixed true
count \(X\) of primes, a uniform sample of \(b\)
remaining positions has exact chance
\(1-\binom{s-X}{b}/\binom sb\). The exclusions preserve
the true count. Its conditional distribution after
seeing the sieve is unknown. The following assumptions
give distinct estimates. The independent median uses
\(\lceil\log(1/2)/\log(1-p)\rceil\). Each time includes
one independent replay in addition to all Lucas tests.

| Conditional assumption | Independent trials at 50% | 20-moment crossing | T4-years at independent median |
| --- | ---: | ---: | ---: |
| Same rate \(p_0\) on the survivors | 4,617,173 | 4,617,173 | 325,150.04 |
| Preserve old total count model | 4,613,208 | 4,613,209 | 324,870.82 |
| Local survival product for both bands | 4,613,331 | 4,613,332 | 324,879.48 |

The first line is also what independently conditioning
iid prime labels on the known composite labels gives.
In the second line the independent approximation uses
\(p=p_0h/s\). For its separate [20-moment model](theta_block.md),
assume the original bounds on \(\mathbb E\binom Xj\)
continue to hold after observing the sieve. Weight each
by \(\binom bj/\binom sj\), exactly the probability that
a given \(j\)-subset is sampled. The original full-pool
lower estimate 54.04514% then holds by construction.
The separate sparse and ordinary arms under this model
cost 325,134.40 and 324,886.38 T4-years respectively.
Both together save 279.22 T4-years, about 0.086%.
The independent median is sensitive to a common rate
error. Equal mixtures at relative offsets of \(\pm25\%\),
\(\pm50\%\) and \(\pm100\%\) give 49.25%, 46.97% and
37.50% at that same trial count.

For the third line take
\(E=\prod_{\ell\ {\rm tested}}(1-1/\ell)^{-1}\)
over 395,003 distinct new primes, counting 43 common
moduli once. With independent uniform forbidden classes
at unsieved primes, conditioning on the full sieve
results removes the local factor \(1-j/\ell\) in
each joint survival probability. The \(j\) multipliers
are distinct modulo every \(\ell>B\). Thus the new
base rate is \(p_0 E\) and the old correlation product
runs over the remaining unsieved primes. Retain its
old conservative bounds and use the same upper base
rate with denominator \(n\) for negative terms in
the 20-term Bonferroni sum. This is a heuristic on
the actual progression. In both models the paired
odd and even terms of the forward difference give
an increasing lower estimate through the entire pool.
The magnitude ratio of the following even difference
to the odd one is below 0.79 already using the maximum
sample size, the upper rate and the largest moment
loss through 20.

Summing negative logarithms gives
\(E=1.000832677595619\). An independent rational bound
rounds each reciprocal down and up in units of
\(10^{-21}\) and bounds the remainder after \(1/\ell\)
by \(1/(2B\ell)\). A cubic exponential lower bound
and a geometric bound on the tail enclose the factor
in an interval of width \(1.58\cdot10^{-12}\) or less.
Both endpoints give the same integer median. This model
predicts 4,308.96 removals versus 4,447 observed and a
full-pool lower estimate of 54.04419%. These are three
conditional scenarios. They provide no confidence
interval for the prime density or hardware speed.

The [historical T4 timing](LEDGER.md) extrapolates
6.6899224 ms per product from short Mersenne runs to
332,192,983 products for each [Lucas V test](dyadic.py)
or independent [U replay](dyadic_check.py). This gives
25.72158887 days per path. At twice or three times
the per-product cost, the preserved-count estimate
becomes 649,742 or 974,612 T4-years. These figures
exclude extra downtime and operational overhead.

For a hypothetical exact selector retain 76 days of
reserve and 1 ms per remaining position, then charge
the final proof and replay. At the three product prices
the entire selection budget is 3.96958, 3.11065 or
2.25172 seconds per position. Root evaluation and
bisection take at most 24 queries, allowing 9.90612,
7.76266 or 5.61919 days per equal-cost query, including
index preparation and recovery. None of the tested
coefficient evaluators meets that constraint.

## Reproduction and resource use

The first two commands rebuild the full census. The
third rechecks the saved witnesses without the census.

~~~sh
clang -O3 -std=c11 -Wall -Wextra -Werror -DSIEVE_BITS=28 dyadic_sieve.c -o /tmp/prime-jacobi-mask-332192807
nice -n 15 python3 -B jacobi_band.py --sieve /tmp/prime-jacobi-mask-332192807
nice -n 15 python3 -B jacobi_band.py
nice -n 15 python3 -B jacobi_order.py
nice -n 15 python3 -B jacobi_sections.py
nice -n 15 python3 -B jacobi_character.py
~~~

On the eight reused TF64 controls, uniform, TF997,
prefixes through 1, 3, 5, 9 and 13, and full signed
classes retained 8, 6, 8, 8, 7, 6, 6 and 6 positions.
All six primes survived every screen. Times in that
order were 0.242, 0.356, 0.263, 0.260, 0.258, 0.258,
0.261 and 0.248 ms including generation, screening,
proof and replay. Degree nine removed the same two
composites as TF997 by explicitly computing divisors.
The direct scan costs order \(\sqrt N\) and a full
series prefix has length \(N\). The tiny timings and
reused labels cannot establish a predictive gain.
There was no training, new holdout or stochastic ranking.

Apple M4, Python 3.14.6 and NumPy on one low-priority
core. The successful census took 11.78 s wall and
10.64 s CPU, with 1.10 and 0.53 CPU seconds for
sparse and ordinary proposals. An initial parser
failure after the sieve cost 11.65 s wall and 10.28 s
CPU. The first three mathematical runs together took
2.05 s wall and 1.62 s CPU. The added Euler sensitivity
run took 0.57 s wall and 0.51 s CPU. A 60-digit
decimal audit of both main medians and forward
modular checks of every stored pair took 0.11 s
wall and 0.09 s CPU. These runs including the retry
total 26.16 s wall and 23.14 s CPU, peak RSS
52,068,352 bytes, plus compilation, development and
agent checks. No GPU, Colab or full-size powering.

**Next test.** Try reducing the odd character to a
machine-word field and bound the false zeros caused
by low-order factors of either sign. Charge recovery
from a false branch and the cost of extracting the
coefficient. A small output alone earns no reduction
in the time estimate.



