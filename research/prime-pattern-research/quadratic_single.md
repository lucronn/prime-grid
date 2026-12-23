# Direct dyadic sections and a one-layer square target

## Protocol · 2026-12-18

Start from the [fully screened quadratic block](quadratic_heath.md).
Use the same \(R=13332059,\ B=2^{25}\) and the previous
small CRT blocks. Keep all prediction holdouts closed.

1. For \(j=0,1,2\) and \(g=3+2j\), test the rational
   norm-one chart, including its inverse, signs, lifts
   and exact quotient. Compare with a direct binary
   section at every sampled candidate. Test an affine
   split of the graph near two thirds of the outer bit
   length. Recover **all** points, including the exact
   square slope and the signed residue buckets. Use
   Euclidean floor sums and charge prefix construction,
   empty rows, point recovery and final filtering. Try
   to beat the previous literal scan. Reject target
   feasibility if the prefix count alone exceeds the
   one-year budget. As a control check the lower bound
   on distinguishable rows at the first quotient bit.
2. Test the prime-researcher proposal to force **every**
   representation into \(j=0\). Use \(N=A^2-2(Zs)^2\)
   with \(A=7\bmod8\), \(16\mid N-1\) and \((A,Zs)=1\).
   Check all positive such examples with \(A<512\),
   including imprimitive representations, false hits
   and alternate residues of \(A\) as negative controls.
   Verify both primality and group parity in small full
   blocks. Check the witness at base two, including the
   possibility of two large factors when only a third
   of the bits in the exponent are forced.
3. Use \(n=166096422,\ X=2^n,\ m=2n/3+2,\ F=2^m\),
   \(A=Fa-1,\ Z=2^{m/2}L b\), where \(L\) is the odd
   split primorial for two through \(B\). Choose the
   integers \(a,b\) independently and uniformly in
   narrow intervals giving
   \(3X/4\le A<3X/4+X/2^{30}\) and
   \(Z_0\le Z< Z_0+X/2^{55}\), where
   \(Z_0=3X/(8\sqrt2 R)\). Reject starts with any
   wheel prime dividing \(A\) or with \((A,b)>1\).
   Verify endpoint support, supply, proof, pair coprimality
   and the whole-block false-hit probability. Split
   \(N=w^2r\) at \(w=2^{100}\) and \(X^{4/5}\).
   Try joint Bonferroni through order 128 at \(2^{200000}\),
   a two-dimensional lattice count in the middle, and
   norm ideals at the top. Require loss below 0.0008
   to reuse both schedules. Check the split product
   size and the two-variable singular factors independently
   of an equal-rate model.
4. Compare direct proof and replay at the historical T4
   step rate with one-year limits for the two parity
   schedules. Include sampling, wheel, discarded starts,
   coefficient extraction and recovery. Use tiny arithmetic
   and a single small-prime census. No full-size wheel
   reconstruction or large primality test. Any direct
   search estimate is conditional on candidate density
   and hardware. A smaller number of layers alone earns
   no end-to-end selection credit.

## The lowest three sections of the previous block

In this section use \(D=2^n\) and the previous \(T=1+Dk_0\)
and \(C=2^{n-52}\). Set \(g=3+2j,\ c=2^{g-2},\
U=2^{n-g}\). At a positive solution of
\(x^2+2^g v^2=T-DCs^2\), \(v\) odd, choose the unique
sign of \(x\) for which \(x=1+2^{g-1}h\).
The equation is
\[
 f(h,v)=h+ch^2+v^2=UK,\qquad K=k_0-Cs^2 .
\]

### Rational chart and high quotient

Modulo \(U\), put \(d=1+ct^2\). The map from odd \(t\) to
\[
 h=-t^2/d,\qquad v=t/d
\]
covers the graph exactly. Its inverse is \(t=v/(1+ch)\).
All denominators are odd. Substitution in both directions
proves the claim, using \(v^2=-h(1+ch)\).
For integer lifts put \(w=(dh+t^2)/U,\ u=(dv-t)/U\).
Then
\[
 d^2 K=(1-ct^2)w+2tu+U(cw^2+u^2).
\]
Already \(K\bmod C\) needs the carries in the two linear
terms. The low rational parametrization alone supplies no
quotient comparison.

### A first-bit obstruction on actual geometric lifts

Take \(n-g=2r+1,\ P=2^r,\ U=2P^2\). For odd \(v\) let
\(H(v)\) be the solution of \(f(H,v)=0\bmod 2U\).
The derivative in \(h\) is odd and the first bit is unique.
Choose \(h\) centered modulo \(U\), in \([-U/2,U/2)\).
Then \(K=f(h,v)/U\) is odd iff
\(H(v)\in[U/2,3U/2)\) modulo \(2U\). Write
\(v=a+2Pb\) with \(a\) odd in \([0,2P)\).
The exact translation is
\[
 H(v)=H(a)+4P\sigma(a)b\bmod 2U,\qquad
 \sigma(a)=-a/(1+2cH(a))\bmod P .
\]
The difference formula in the [layer proof](quadratic_heath.md)
makes \(\sigma\) a permutation on odd residues.
The parity as a function of \(b\) is the high bit of
\(\sigma b+c_\sigma\bmod P\) for some offset. Any half-period
determines it since shifting \(b\) by \(P/2\) complements
the bit. In particular keep \(P/8\le b<5P/8\).
This ensures \(U/8\le v<5U/8,\ |x|\le D/4+1\), so that
\[
 D/2^{g+6}-1\le K\le D(1/16+25/(64\cdot2^g))+1.
\]
For \(g=3,5,7\) this lies between the two extreme candidate
multipliers for every allowed start at target size. These
are points in the geometric window before imposing the
discrete slope test.

Each full row has its largest nonconstant Fourier magnitudes
at \(\pm\sigma\), by the geometric sum on a half-interval.
There are at least \(P/4\) distinguishable half-rows.
There is also a binary rank obstruction independent of
all offsets. Set \(w=\lfloor r/2\rfloor,\ S=2^w,\
T_1=P/S,\ J=S/2\). Take one row for each slope
\(1+T_1 j\) with \(0\le j<J\) and restrict columns to
\(b=b_0+T_1 b_1\), \(0\le b_0<T_1\).
Since \(P\mid T_1^2\), the rows become the high bit of
\[
 b_1+d_j\bmod S,\qquad
 d_j=j b_0+\lfloor(c_j+b_0)/T_1\rfloor .
\]
For uniform \(b_0\) two different shifts coincide modulo \(J\)
with probability at most \(3\gcd(j-k,J)/J\). The difference
of the two extra carries has at most three values, and
\(J\mid T_1\). Summing via
\(\sum_{u=1}^{J-1}\gcd(u,J)=J(w-1)/2\), some \(b_0\)
gives at least \(J/(1+3(w-1)/2)\) distinct shifts modulo
\(J\) by Cauchy–Schwarz. On \(S/8\le b_1<5S/8\) their
adjacent differences have disjoint singleton supports,
except possibly one boundary shift. Thus even over the
binary field the rank exceeds \(2^{41524075}\) for all
three layers. This bounds linear representations of the
intermediate carry table. Parity contracted across rows
or computed directly at the requested slopes could cost less.

### Affine splitting with recovery

Take \(\ell=n/3\), \(P_0=2^{n-g+\ell}\),
\(Q=2^{\lceil(n-g+\ell)/2\rceil}\).
Each wanted point satisfies
\(f(h,v)=U(k_0-C)\bmod P_0\), since \(2^\ell\mid8C\).
For small blocks use \(\ell=\min(\lfloor n/3\rfloor,v_2(8C))\).
Write \(v=a+Qb\), for odd \(0<a<Q\). Compute the unique
solution \(h_0\) at \(a\) by Newton lifting. Across this row
\[
 h=h_0-2aQb/(1+2ch_0)\bmod P_0 .
\]
Both quadratic remainders vanish since \(P_0\mid Q^2\).
Two Euclidean floor sums count the lifts of this line in
the signed \(h\) interval and any prefix of the \(b\) range.
Bisect nonempty intervals and recover every point. Finally
test that \((T-x^2-2^g v^2)/(DC)\) is a positive odd
integer square. One sweep can recover every signed group
by indexing its root. The code reuses the [Pell floor sum](pell.py).

For the actual parameters the rectangle lengths satisfy
\(H<2U,\ V<2^{g/2}U\). The power-of-two complete-sum
bound in [the earlier calculation](quadratic_heath.md)
with no odd wheel gives at most
\[
 HV/P_0+O(\sqrt{P_0}\log^2 P_0)
\]
listed points, since the sum of \(d^{-1/2}\) over
divisors of a power of two is below four. Thus the cost
including recovery is \(O^*(2^{2n/3-g/2})\), suppressing
polynomial factors, with polynomial working space if
points are streamed. This improves the literal \(2^n\)
exponent. The \(j=0\) sweep still constructs exactly
\(2^{110730946}\) prefixes, including empty ones.
Even a single operation per prefix is unaffordable.

[Replay](quadratic_section.py) covered 6,141 chart points,
24,564 integer lifts and 1,512 parity rows. The 99 layer
comparisons on 33 previous toy blocks at \(n=10\) through
20 checked 29,848 prefixes, 328,476 floor sums, 31,851
points, 116 outputs and 1,386 group comparisons. At 16
bits the three layers used 0.0406 CPU seconds against
0.0267 for the direct all-layer scan. At 20 bits the
corresponding times were 0.1883 and 0.2527 seconds.
These controls measure coordinate extraction, with no
fresh predictive labels.

## Forcing the lowest layer by changing the family

Now use the protocol's \(X,F,A,Z\). Let \(P\) be the odd
primorial through \(B\), with \(L\) its subproduct at primes
\(p=1,7\bmod8\). Set
\[
 N_s=A^2-2(Zs)^2,\qquad s=1,3,\ldots,2R-1.
\]
Here \(A=7\bmod8,\ (A,Zs)=1\) at every accepted start.
The two endpoint inequalities in the [finite check](quadratic_single_bounds.py)
use \(\sqrt2 Z/X\in[3/(8R),3/(8R)+3/2^{56})\).
They give \(X^2/2^{27}<N_s<X^2\), enough digits, and
negative norms at all larger odd slopes. Also
\(N_s=1\bmod 2F\).

For each odd prime \(q\mid N_s\), both coordinates are
units at \(q\), so \(2\) is a square modulo \(q\).
Any such prime at most \(B\) divides \(Z\), which is
impossible. A prime common to two distinct slopes would
divide one of \((s\pm s')/2\), nonzero of absolute value
below \(B\). The entire block is pre-sieved and pairwise
coprime. Across different starts no independence is assumed.

### Why every positive representation has odd second coordinate

Write \(z=Zs,\ N=N_s\). Reciprocity gives
\[
 (z/N)=1,\qquad (A/N)=(N/A)=(-2/A)=-1 .
\]
Indeed \(N=A^2\bmod z\) and \((2/N)=1\). In particular
\(N\) is nonsquare and \(u=A/z\bmod N\) is a square root
of two with Jacobi symbol minus one.

Suppose \(x^2+8y^2=N\). Set \(d=(x,y)\),
\(x'=x/d,\ y'=y/d,\ N'=N/d^2\). Every prime dividing
\(d\) is \(1\) or \(7\bmod8\), hence \(d^2=1\bmod16\)
and \(N'=1\bmod16\). Each prime dividing \(N'\) splits
for both \(2\) and \(-2\) because \(x'/(2y')\) is a
square root of \(-2\). It is therefore \(1\bmod8\).
At these primes the ratio of the two roots squares to
\(-1\) and is itself a square. Consequently
\[
 -1=(u/N')=(x'/(2y')\,|\,N')=(2/x').
\]
The last equality follows by reciprocity, using
\(N'=x'^2\bmod y'\) and \(N'=8y'^2\bmod x'\).
Now \(x'^2=9\bmod16\) forces \(y'\) odd, hence \(y\)
odd. This includes the imprimitive cases.

By the [half-divisor identity](quadratic_heath.md) the
answer for a signed class \(i=a_0\bmod b_0,\ s=|1+4i|\)
is exactly
\[
 [q^{A^2}]\ \Delta(q)^9
 \sum_{t\in\mathbb Z} q^{2Z^2(1+4a_0+4b_0t)^2}\pmod2.
\]
There is no layer truncation loss. For a composite,
an odd answer at a single slot still requires
\(N=w^2r\) with \(w>1\) and \(r\) prime.
For example \(31^2-2\cdot8^2=833=7^2\cdot17\) has
the sole pair \((21,7)\) before the large wheel.

### A deterministic base-two proof with a discriminant check

A prime necessarily satisfies
\(2^{(N-1)/4}=-1\bmod N\) by Euler's criterion at \(u\).
Given this congruence, every prime divisor \(p\) has
\(F\mid p-1\) by the order of two. Since \(N<X^2=F^3/64\),
a composite can only be \((1+Fi)(1+Fj)\) with \(i,j>0\),
including the possibility of equality. Then \(ij<F/64\)
and \(i+j\le ij+1<F\).
Divide \((N-1)/F\) by \(F\). The quotient and remainder
must be \(ij\) and \(i+j\), respectively. Check the
discriminant, positive integral roots and reconstructed
product. A passing congruence with no such pair proves
primality. This path uses a short base independently of
the full multiplier size. A replay must also verify the
input and the size and congruence conditions.

The [small checks](quadratic_single.py) covered 2,389
target coordinate pairs with \(A<512\), 1,766 positive
representations, 111 imprimitive ones and 98 false
parity hits before screening. At alternative residues
of \(A\), 3,384 representations had even second coordinate.
In 356 small screened blocks all 851 decisions agreed
with FLINT, with 226 primes and 1,656 group comparisons
on the smaller blocks. All 87,354 discriminant decisions
agreed with enumeration, including 1,286 possible products.
An independent prime-researcher loop over \(m=4,6,8\),
\(1\le a\le\min(5,2^{m/2})\) and \(Z=2^{m/2}t\) for
\(1\le t\le130\), retaining coprime positive inputs
\(1<N<F^3\), checked 228 decisions against trial division
and found 86 primes. Its 180 representations all had odd
second coordinate.

## A finite false-hit allowance for the whole block

Use the random rectangle in the protocol. All bounds in
this section are over its accepted starts. A single
composite parity hit anywhere counts as a failure,
even if the particular schedule would have succeeded.

### Supply and conditioning

A segmented sieve found 1,031,727 split primes among
2,063,688 odd primes through \(B\), the latter count
checked by the independent quotient sieve. Charging
full bit lengths gives \(\log_2 L<24659582\), with a
numerical estimate of 24,199,213.12. Use the conservative
limit 25,000,000. The counts \(U,V\) of allowed integers
\(a,b\) before rejection satisfy
\[
 U>2^{55365441},\qquad V>2^{85730891},\qquad UV>X^{0.849}.
\]
Let \(\rho_0=\prod_{3\le p\le B}(1-1/p)>1/16\),
by the explicit [Rosser–Schoenfeld estimate](https://projecteuclid.org/journals/illinois-journal-of-mathematics/volume-6/issue-1/Approximate-formulas-for-some-functions-of-prime-numbers/10.1215/ijm/1255631807.full).
The number of complete \(P\)-periods in \(a\) gives
acceptance for the first gcd of at least
\(\rho_0(1-2^{-100})\), since \(\log_2 P<49323715\).
For each passing \(A\), at most \(n/25\) distinct prime
divisors can exclude any \(b\), each removing a fraction
at most \(1/B+1/V\). The loss is below 0.199.
Joint acceptance therefore exceeds
\(0.8\rho_0(1-2^{-100})>1/21\). There are over
\(2^{141096327}\) accepted parameter pairs. The distinct
candidate supply used for discovery is just the \(R\)
members of one such block.

Use at most 2,048 independent attempts for the pair.
Exhaustion costs less than \(2^{-136}\). Uniform
integer sampling by rejection from the next power of
two with 256 attempts per draw adds at most \(2^{-244}\)
for the two coordinates together. The [previous schedule](quadratic_heath.md)
has its own draw allowance, with combined exhaustion
still below \(2^{-100}\). Expected pair proposals are
below 21, each using fewer than \(2( n-m+n-m/2 )\)
random bits in expectation, two integer products or
shifts and at most two gcds, after wheel construction.
The endpoint for \(b\) can be rounded exactly by
integer square roots and comparisons of squares.

### Small square part, \(1<w\le 2^{100}\)

For an accepted false hit \(N_s=w^2r\), \(r\) prime,
all prime divisors of \(w\) exceed \(B\) and split for
two. At each such prime power the unit ratio of \(A\)
to \(Zs\) is one of two roots of two modulo the squared
power. The density of these congruences in the two
parameters modulo \(w^2\) is at most \(2^{\omega(w)}/w^2\).
Use a sieve for the remaining prime \(r>Y=2^{200000}\).
Require the first gcd at every odd prime through \(B\)
and exclude \(q\mid N_s\) for each split prime
\(B<q\le Y,\ q\nmid w\). For the latter primes the
two excluded lines meet at the origin, so their
combined excluded fraction is \(2/q-1/q^2\).

The survival product beyond the wheel has an elementary
upper bound. Write \(\chi=(2/\,\cdot\,)\) modulo eight,
zero at even inputs. Every partial sum of
\(\sum_{d\le t}\chi(d)/d\) for \(t\ge1\) is at least
\(7/15\). Each complete block of four odd denominators
has positive sum by convexity. The first block reaches
its minimum at five and ends at \(64/105\). Each later
partial block loses at most \(1/13\) from the preceding
sum. Thus
\[
 \sum_{k\le Y}(1*\chi)(k)/k\ge (7/15)\log Y .
\]
All coefficients are nonnegative. Bounding the sum by
the Euler product through \(Y\) costs a factor two at
two and at most \(\pi^2/8<5/4\) at all inert primes.
Consequently
\[
 \prod_{\substack{q\le Y\\\chi(q)=1}}(1-1/q)^{-2}
 \ \ge\ (7/15)\log Y\,/(5/2).
\]
Through \(B\) the same product is bounded above by
\((16\prod_{q\le4096,\chi(q)=-1}(1-1/q))^2
<17.95434\). Division gives a survival bound
0.000693828 before omitting primes of \(w\). Omitting
them costs a factor at most \((B/(B-1))^8\).

Use the Bonferroni upper sum through order 128. The
sum of all individual exclusion fractions, including
the first gcd, is at most twice the logarithm of the
inverse Mertens product through \(Y\), below 26.
The independent upper sum exceeds the product by at
most \(26^{129}/129!<2^{-100}\). Each actual CRT
intersection has modulus at most \(2^{200}Y^{128}\).
For any union of its classes the absolute box error is
at most \(3\cdot2^{200}Y^{128}/U\) times its complete
residue density, by counting each axis separately.
Across at most \(129Y^{128}\) terms this is below
\(2^{-1000000}\) times \(2^{\omega(w)}/w^2\).
This is an analytic bound, with no enumeration of the
large sieve.

For the sum over \(w\), bound
\(\sum_{p>B,\chi(p)=1}2/(p^2-1)\) by summing over the
two integer progressions modulo eight. A first endpoint
and an integral per progression give
\(z=4/(B^2-1)+1/(2(B-1))\) as an upper bound. The
nontrivial Euler product mass is at most
\(e^z-1\le z/(1-z)<0.502/B\).
Divide by joint acceptance, cancelling \(\rho_0\) from
the main product and allowing its inverse on the error.
Multiplying by \(R\) gives **less than 0.000172298**.

### Middle square part, \(2^{100}<w\le X^{4/5}\)

Each possible square-root ratio gives a translate of a
lattice of determinant \(w^2\) in \(a,b\) since \(F\)
is a unit modulo \(w^2\). Scale the coordinates by
\(1/U,1/V\), respectively. For a shortest nonzero
difference in the sup norm, of length \(\delta\),
\[
 w^2\mid F(\Delta a)^2-2L^2s^2(\Delta b)^2\ne0 .
\]
The expression cannot vanish since \(F\) is a square
and two is nonsquare. Its magnitude is at most
\(X^{4/3}\delta^2\) by the widths, giving
\(\delta\ge w/X^{2/3}\). If \(\delta>1\) the box
contains at most one point. Otherwise the determinant
bounds the number of parallel lines by
\(1+2\delta UV/w^2\), and each line has at most
\(1+1/\delta\) points. The total per root is at most
\(1+X^{2/3}/w+4UV/w^2\).

There are at most \(2^{\omega(w)}\le w^{0.04}\) roots.
The first two terms after summing and dividing by \(UV\)
are at most
\((X^{0.832}+26X^{2/3+0.032})/(UV)\).
The last term contributes at most \(5\cdot2^{-96}\)
by integration. After the \(21R\) conditioning and union
charge this is below \(1.77\cdot10^{-20}\).

### Large square part, \(w>X^{4/5}\)

There are fewer than \(X^{2/5}\) possibilities for
\(r\). Each fixes \(w^2\bmod F\), hence gives at most
\(4(X/F+1)\) possible \(w<X\). For each resulting norm,
primitivity of \(A+Zs\sqrt2\) forbids allocating both
conjugate primes over any rational prime. Thus at most
\(2^{\omega(w)+1}\le2X^{1/25}\) ideals are possible.
Positive generators of a fixed ideal with the same
positive norm differ by powers of \(3+2\sqrt2\).
The interval \([\sqrt{N_s},2X]\) permits at most 32
of them. Each generator fixes both parameters for
the specified slope. After division by \(UV\) and
multiplication by \(21R\), the loss is below \(2^{-150}\).
The exponent margin before constants exceeds twelve
million bits.

Use a combined false-hit allowance of **\(1/5000\)**.
The original odd-integer tail bound gave about 0.000345
for the small part. Restricting to the two possible
residue classes gave the sharper result above. The
whole-block bound allows adaptive queries and requires
no assumptions on prime locations.

## Price and remaining coefficient problem

For \(q>B\) consider uniform parameter pairs modulo
\(q\) conditioned to be different from the zero pair.
There are \(q+1\) projective directions. An inert prime
excludes none and a split prime excludes two per slope,
all distinct across the block. Relative to the random
integer rate the single-slot correction is
\(q/(q+\chi(q))\). The two-slot correction relative to
the square of the single-slot rate is one at inert
primes and \(1-4/(q-1)^2\) at split primes. For one slot
the tail is
\[
 \frac{\pi^2}{8L(1,\chi)}
 \prod_{3\le q\le B}(1+\chi(q)/q)
 \simeq 1.000013398,\qquad
 L(1,\chi)=\log(1+\sqrt2)/\sqrt2 .
\]
Here the product runs over odd primes. The full odd
product follows from \((1+\chi(q)/q)^{-1}
=(1-\chi(q)/q)/(1-1/q^2)\). The expression for \(L\)
also follows by integrating \((1-t^2)/(1+t^4)\)
from zero to one.

With inverse wheel density 30.8640344054 the equal
independent model using \(2\log X\) for the log norm
has rate \(1.34042580\cdot10^{-7}\), mean 1.7870636
and **5,171,097 tests** for 50%. This is an estimate.
The projective directions motivate a location model
but do not establish prime density or independence in
these finite boxes.

Apply the [two schedules](quadratic_heath.md) with the
new loss. Under mean 1.5–2.2 and second factorial moment
at most 1.1 times the squared mean, the global schedule
has probability at least **0.500961** in 129 calls.
Under additional exchangeability, the 7,721,482-slot
schedule gives at least **0.500667** in 32 calls.
Both require affordable exact coefficient extraction
and a successful proof and replay.

Charge \(2n-2\) squares and up to \(2n-m-1\) modular
doublings per proof path, from binary powering and
the trailing zeros of the exponent. Use the historical
T4 square time of 6.6899224 ms. The three rows price a
doubling folded into the preceding square, a separate
1 ms charge and a full step. None has been benchmarked
on the new moduli. Use 365 days, two proof paths and
the same 75-day plus 1 ms per slot reserve for both
wheel products, sampling, rejected starts, input
generation, discriminant tests, I/O, retries and other
overhead. Direct search charges the successful test
inside the median count and one extra replay.

| Extra per doubling | Proof days | Direct T4-years | Days for selection | Days/call, 129 | Days/call, 32 |
|---:|---:|---:|---:|---:|---:|
| 0 | 25.722 | 364,408 | 238.403 | 1.848 | 7.450 |
| 1 ms | 28.285 | 400,722 | 233.276 | 1.808 | 7.290 |
| 6.6899224 ms | 42.869 | 607,346 | 204.107 | 1.582 | 6.378 |

Even the zero-extra-cost scenario allows only 1.545
seconds per full slot or 2.668 seconds per sampled slot
across the entire selection. The previous shared affine
split needs \(2^{g+\mathrm{bits}}\mid 16Z^2\). Here
only \(2^{m+4}\) is guaranteed. Applying an affine split
to each individual norm remains exponential and loses
the common sweep. No selection speedup is credited.

### First symmetry check

In the Euclidean sphere coordinates
\((x,2y+Zs,2y-Zs)\) the squared length is \(A^2\).
Every orthogonal matrix over the dyadic rationals is a
signed permutation. After clearing a power of two each
column has squared length \(4^k\). Reduction modulo four
forces all entries even whenever \(k>0\), so descend.
The odd axis is fixed and swapping \(2y\) and \(Zs\)
is impossible by their valuations. Only signs survive.
Even an odd denominator prime \(q=3\bmod4\) with
\(q\nmid A\) is impossible for a rational rotation
carrying a given integral point to another integral
point. Clear the minimal local denominator. A nonzero
row modulo \(q\) would be isotropic and orthogonal to
the input. The perpendicular plane has square determinant
since the point has nonzero square norm, and is anisotropic
when minus one is nonsquare. This leaves rotations at
other odd primes and nonlinear regroupings open.

## Reproduction

Use the [one-core command](quadratic_prefix.md) separately
on each file. The primary low-priority M4 replays were

| File | Wall seconds | CPU seconds | Peak RSS bytes |
|---|---:|---:|---:|
| quadratic_section.py | 0.88 | 0.85 | 32,423,936 |
| quadratic_single.py | 0.24 | 0.23 | 32,538,624 |
| quadratic_single_bounds.py | 0.29 | 0.27 | 50,364,416 |

Pilots, setup and independent review were additional.
No large target was tested. No GPU, Colab, or prediction
holdout was used.

## Additional protocol · reducing the coordinate height

Try factoring \(y+i Zs/2\) in the Gaussian integers at
the two prescribed norms \((A+x)/2,(A-x)/4\), after
choosing the signs. Require a bijection even when these
norms share a factor and when \(x,y\) are imprimitive.
Remove sign inequalities by fixed residues and replace
the group condition by a single bilinear congruence.
Test both directions for all coprime positive inputs
with \(A=7\bmod8,\ A<512,\ z=0\bmod8,\ 0<2z^2<A^2\).
On small blocks through \(A<2048\) with
\(Z=8,16,24,32,40,48\) test all residues at widths
\(1,2,3,5,8\). Include every allowed odd slope even
when it shares a factor with \(A\) in the negative
control. For positive group tests require all slopes
coprime to \(A\). Count shared-norm and imprimitive
cases. Check the alternative real quadratic identity
and charge both unfiltered norm generation and recovery.

### Four-square control before measurement

Independently enumerate the unrestricted four-square
points at \(A=7\bmod8,\ 7\le A<512\). Check the
prime-researcher order-16 symmetry on every point,
Jacobi's total count, and the exact conversion to the
oriented coordinates when \(8\mid z\), including
noncoprime cases. Require equality by signed value,
and account for the extra four bits required to recover
the original parity.

## The Gaussian bijection

For a selected signed slope \(s=1+4i\) set \(z=Zs,\ W=z/2\).
Choose \(x=3\bmod8,\ y=1\bmod4\) by signs in a positive
solution of \(x^2+8y^2=A^2-2z^2\). This is possible
since \(y\) is odd and \(x^2=9\bmod16\).
Set
\[
 a=(A+x)/2,\qquad c=(A-x)/4 .
\]
They are odd positive integers, \(a+2c=A\),
\(ac=y^2+W^2=1\bmod8\), hence \(a=c=5\bmod8\).
They need not be coprime.

Factor \(\Gamma=y+i_{\rm G} W\) in the Gaussian integers,
where \(i_{\rm G}^2=-1\). There is exactly one allocation
of its prime factors between factors of norms \(a,c\),
up to units. A rational prime appearing in only one norm
must go there in its entirety. A prime dividing both norms
divides \(A\), so cannot divide \(W\). Thus it does not
divide \(\Gamma\) as a rational integer. It must split,
and only one Gaussian prime above it can occur. Its
allocation is forced by the specified exponents.
This also handles common factors of \(x,y\).

Fix the first factor's odd real part to be \(1\bmod4\)
by the unique unit choice. The odd real part of \(\Gamma\)
and its even imaginary part force the second factor to
have odd real part, also \(1\bmod4\) by the real product.
The norm residues force the imaginary parts to be twice
odd integers. Thus write the product uniquely as
\((u+2i_{\rm G}V)(w+2i_{\rm G}T)\) with \(u,w=1\bmod4\)
and \(V,T\) odd. The entire group is counted by
\[
 \begin{split}
 u^2+4V^2+2w^2+8T^2&=A,\\
 uT+Vw&=(1+4a_0)Z/4\bmod b_0Z .
 \end{split}
\]
Conversely the norm equation gives \(x=a-2c,\ y=uw-4VT\)
and \(z=4(uT+Vw)\). The congruence gives precisely
\(s=1+4i,\ i=a_0\bmod b_0\), with the bound on the
slope automatic from \(A^2=x^2+8y^2+2z^2\).
Taking absolute values gives the inverse on positive
solutions. The two equations also give
\[
 (u+2\sqrt2 T)^2+2(w+\sqrt2 V)^2=A+\sqrt2 Zs .
\]
All four coordinates have magnitude below \(2^{83048211}\).
This halves their bit length relative to the original
norm coordinates. The number of coordinates doubles.

### Removing all orientation constraints

Use \((a,b,c,d)=(u,w+2T,2V,w-2T)\) in this paragraph.
Then
\[
 a^2+b^2+c^2+d^2=A,\qquad
 L_0=a(b-d)+c(b+d)=z.
\]
The unrestricted count for
\(L_0=(1+4a_0)Z\bmod 4b_0 Z\), divided by 16,
gives the same oriented count. Its residue modulo 32
therefore recovers the requested parity. These two
integers are also the rational and irrational coordinates
of the relative norm of
\(a+b\zeta_8+c\zeta_8^2+d\zeta_8^3\) under complex conjugation.

To see the multiplicity, the rotation
\((a,b,c,d)\mapsto(-d,a,b,c)\) and reflection
\((a,b,c,d)\mapsto(a,-d,-c,-b)\) preserve both quantities.
There are three odd coordinates and one twice odd by
reduction modulo eight. Rotate the latter to \(c\), fixing
the overall sign by \(a=1\bmod4\). Since \(8\mid L_0\),
one has \(b=d\bmod4\) and then \(b-d=4\bmod8\).
The reflection selects exactly one sign of
\(w=(b+d)/2\) giving \(w=1\bmod4\).
Thus the eight rotations and their reflections give
16 distinct points with one normalized representative.
For the full pre-filter table Jacobi's formula gives
\(8\sigma(A)>6X\) points. Even listing the orbits
before imposing the bilinear congruence is exponential.

### Replay and rejection controls

[The two enumerators](quadratic_gaussian.py) checked
1,193 coprime inputs with both signs through \(A<512\).
Through \(A<2048\) the oriented test generated 40,500
norm points. The 13,908 coprime points at positive \(z\)
included 1,122 with shared norms and 801 imprimitive
pairs. On 554 coprime blocks, all 10,526 group counts
matched exactly. On 955 noncoprime blocks, 5,719 of
18,145 group parities disagreed. For example \(A=95,\
z=40\) has the single positive pair \((75,5)\) but
the Gaussian construction gives it twice. This is why
the gcd conditions enter the sampler.

The independent four-square enumeration checked 163,392
points in 10,212 complete orbits, including 2,548 with
\(8\mid L_0\). It agreed with Jacobi's count and the
oriented lists at every such signed value. Use the same
one-core Python command. The first Gaussian run used
1.03 CPU seconds, the combined replay used 1.14 wall
and 1.11 CPU seconds with peak 33,308,672 bytes.
No shortcut for the bilinear residue extraction is
assumed in the discovery prices.

### Rank of the bilinear filter alone

A prime-researcher construction rules out a small
separated linear expansion of the whole-block filter
on the full height box, even restricted to total norm
below \(A\). It does not apply after imposing equality.

Let \(H=2^{m/2-2}\), \(E=Z/(4H)\),
\(l_1=3\cdot2^{n/2-m/2-4}+1\) and \(l_2=l_1+\delta\),
where \(1\le\delta\le4\) and \(\delta=E\bmod4\).
The two integers are coprime since \(l_1\) is odd and
\(1\bmod3\). Both \(Hl_i\) lie strictly between
\(\sqrt X/32\) and \(\sqrt X/16\).
Solve \(l_2u_0-l_1w_0=E\) with \(u_0,w_0=1\bmod4\).
Indeed solve \(-l_1w_0=E-l_2\bmod 4l_2\) for the
unique \(1\le w_0\le4l_2\). Then \(w_0=1\bmod4\)
and the required \(u_0\) is positive.

For \(0\le j,k<2^{m/2-30}\) use rows and columns
\[
 u_j=u_0+4l_1j,\quad V_j=u_j-Hl_1,\qquad
 w_k=w_0+4l_2k,\quad T_k=Hl_2-w_k .
\]
All coordinates have the required residues.
Here \(X/2^{26}<Z<X/2^{25}\), so
\(u_0\le8Z/\sqrt X+4l_1\). The increments in \(u,w\)
are below \(\sqrt X/2^{30}\). Consequently every
coordinate has magnitude below \(\sqrt X/16\)
and the total norm is less than \(A\).
But
\[
 u_jT_k+V_jw_k=Z/4+4Hl_1l_2(j-k)
\]
with absolute deviation below \(X/2^{34}<Z\).
Thus the whole-block residue indicator on these rows
and columns is the identity of order \(2^{55365445}\).
Its rank holds over every field. Joint extraction at
total norm exactly \(A\) is the relevant remaining test.
