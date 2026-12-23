# Sixteen rotations of an actual generalized Fermat checkpoint

## Protocol · December 21, 2026

The [consecutive triple study](gfn_quartic_triples.md) left
a specific possibility for an early prime decision. At the
first active step, all 16 rotations of a triple could
participate together. Check their product as a cubic at
the fourth following state, then test whether the integer
base B and the equality \(N=1+B^L\) force any new law.
Keep exact zeros, character products, and distribution
of sign patterns as separate questions.

* Reproduce a pilot on all odd d from 5 through 199
  coprime to three at \(B=16d,\ E=8,\ H=d^E/\mathrm{rad}(d)\).
  The first four appended bits end at half the bit length
  of H, rounded down. Normalize the first linear phase to
  one and take all sixteen cubic phases. Check the folded
  cubic against direct products, including on composites,
  and the oriented fourth-power codes against the pilot.
  Six primes happened to have a common high bit at phase
  zero and a common sign at phase nine. Require either
  coincidence to hold on new proved inputs before using it.
* On new d starting at 60,100,001 for E=8 and 61,100,001
  for E=16 take odd d prime to three that are not perfect
  powers. Prove primes by predecessor witnesses. Require the
  base-three sign and all odd checks with \(W=\mathrm{rad}(d)\).
  For each of the 64 six-bit words take its first occurrence
  per prime after t bits of H, with
  \(\lceil\mathrm{bits}(H)/4\rceil\le t\le
    \lfloor\mathrm{bits}(H)/2\rfloor-6\).
  Use all \(A^2/16\) initial orbit products for \(A=2E\)
  and all \(2A\) raw trinomials with first phase plus or
  minus one at start four. Order the orbit representatives
  by linear phase \(B^a,\ 0\le a<A/16\), then
  \(\tau/\sigma^3=B^j\) with j from zero to A−1. Use
  the same shape order at the later start, positive first.
  Add a constant, entering exponent parity and d modulo
  three as a bit. Test full binary rank on regular prime
  rows separately for each word, stopping each panel on
  saturation or after scanning 300,000 consecutive integers.
  Compare an independent direct 16-fold evaluation and
  Euler signs on the first 12 rows of word 010101 at E=16.
  Require the compressed and uncompressed products to
  coincide on reduced composites too. These are finite
  falsification tests of exact products, with no fitting.
* Independent pilots found a 66-term fourth-gap resultant.
  Of 64 six-bit words, 59 have a unique lowest power of
  three with unit coefficient. Four more admit a short
  direct bound on the physical strip. For the remaining
  011111 word test an integer carry obstruction uniformly
  over all phases and the entire base interval. Verify
  against a second implementation or different inequality.
  Test the predicted extension from 16 to 32 rotations.
* Try the same sparse argument for gaps 5 through 12 using
  the possible valuations of roots at three. The exploratory
  formal expansions through gap eight gave four or five
  exceptions per gap. Check the pattern by a separate
  calculation. Require the maximum coefficient sum to
  fit the unused base positions, including the wrap sign,
  and test adverse short gaps and false 3-adic claims.
  Record exactly what survives, before doing more empirical
  work. No GPU or large primality runs.

### Follow-up after the pilot calculations

The pilot identified two homogeneous words at gap five
and the exceptions 0000001 and 0111111. For the first
three, test a uniform nearest-multiple argument on
two forced phase positions. Verify every remaining
alignment by exact integer intervals. For 0111111 a
different proposed test uses a square modulo nine.
Check that expansion by a symbolic resultant and
exhausting the small cubic ring modulo nine. Try
to extend it through gap ten. Test the effect of
omitting its order-three correction. Require exact
agreement with the small integer pilots, the two
independent gap-four checks and the homogeneous
gap-five alignment count. Use no fresh prime labels.

The direct cubic recurrence also permits a check at gap
eleven for the word starting in zero and continuing in
ones. Use a separate bound on the number of occupied
carry positions. Apply the resulting conditions to every
eligible start of the first 3,197 bits of the existing
shift-four GPU trial. Recover the bits twice and report
the range of guaranteed orbit sizes on this fixed prefix.
No extrapolation to the full exponent.

## Literal products and sign tests

Write \(X=z_i\), with \(z_{i+1}=3^r z_i^2\) and s the
next bit. Divide the triple sum by its unit first state.
Its polynomial and a rotation of its phases are
\[
 f(X)=1+3^r\sigma X+3^{2r+s}\tau X^3,\qquad
 (\sigma,\tau)\longmapsto(\sigma\eta,\tau\eta^3).
\]
To multiply over all \(\eta\in\mu_{16}\), absorb \(\sigma\)
into X. Start with coefficients
\((a,b,c)=(3^r,0,3^{2r+s}\tau/\sigma^3)\).
Multiplying \(1+aX+bX^2+cX^3\) by its reflection at
\(-X\) and using \(X^2\) as variable gives the update
\[
 (a,b,c)\longmapsto (2b-a^2,\ b^2-2ac,\ -c^2).
\]
Each update halves the number of rotations. After four,
evaluate the new cubic at \(\sigma^{16}3^{-h}z_{i+4}\)
where h is the integer formed by the first four bits.
The identity uses only multiplication, the rotation
relations and the invertibility of three. It also works
on the composite pilot inputs.

All 1,056 folded products agreed with direct multiplication.
There were 96 products on six proved primes and 960 on
composites, with 342 nonunits overall. An extra inverse
factor of three in the argument broke all 1,056 comparisons.
Both apparent laws from the six primes failed on fresh
proved primes at E=8. Phase index 9 gave quartic code 3
at d=60,100,373, contradicting low bit zero. Index 0 gave
code 1 at d=60,100,541, contradicting high bit one.

| E | Last d | Proved primes | Missed side check | Rows | Rows per word | Rank for each of 64 words |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 8 | 60,126,085 | 212 | 20 | 3,361 | 51–58 | 51/51 |
| 16 | 61,138,597 | 275 | 25 | 8,511 | 131–139 | 131/131 |

There were zero rows with a vanishing observation. At
each word the sign bits, constant and two metadata bits
span the whole binary column space. Every nonzero linear
combination of these columns therefore fails to vanish
on at least one proved prime. This falsifies all universal
affine sign rules using these features in each reduced
panel. Primes recur across words, and sampling stopped
on rank. These counts give no estimate of enrichment.
Independent direct products and Euler powers matched
all 1,536 signs on the first 12 E=16 rows at 010101.

[Literal checker](gfn_triple_orbits.py) SHA-256 digests
in pilot, E=8, E=16 and independent subset order

~~~text
29be4ea1f48fc1ee66a9a4a46b4c0b51cac237a2767e361ac8589ed220eca404
d17c388c00b082a9962fa6b59e73de7640e50a207322b639f5d75a3ed0a7eaef
130e561034f25b5832a50b60e3197dcaa6ac896c1a98fcce8a8de3da16c53cff
b3e515e35415b0142f546559ff918ca3fef455b7ea4746d35ca55eabd56683f6
~~~

## Separation on the physical interval

Use \(L=2^{23}, A=2L, N=B^L+1\) on the
[shift-four grid](gfn_shift_four.md), with
\(833544593152\le B\le905348067328,\ 3\nmid B\).
The formal phases are in \(\mu_A\). Each maps to a
power of B modulo N. Write d for the gap in steps,
\(t=2^d\), h for the first d bits of the word and
\(r',s'\) for the next two. Define
\[
 \delta=\tau/\sigma^3,\qquad U=\sigma'/\sigma^t,\qquad
 V=\tau'/\sigma^{3t}.
\]
After absorbing the first linear phase, eliminate X
between
\[
 1+3^rX+3^{2r+s}\delta X^3,\qquad
 1+3^{h+r'}UX^t+3^{3h+2r'+s'}VX^{3t}.
\]
Remove common powers of three from the resultant. They
are units modulo N. The [trace and irreducibility argument](gfn_quartic_triples.md#exact-exclusions-for-consecutive-triples)
makes the result nonzero in characteristic zero at every
choice of phases and already handles gaps through three.

We will exclude divisibility by N at **every gap through
five** and at most words through gap twelve. This rules
out simultaneous exact zeros modulo N on a trajectory
even for composite N. At prime N it also rules out a
common root over the algebraic closure.

### Sparse bound through gap twelve

For the roots \(\alpha_i\) of the first cubic put
\(S_j=\sum_i\alpha_i^j,\ Z=\prod_i\alpha_i\).
Expand the product of the second polynomial over the
three roots. Besides three singleton rows, the rows
indexed by powers of U and V have the following factors
up to common monomials and scalar coefficients.

| Powers | Factor | Width bound in the exponent of \(\delta\) |
| --- | --- | ---: |
| 1,0 | \(S_t\) | \(t/6\) |
| 0,1 | \(S_{3t}\) | \(t/2\) |
| 2,0 | \(Z^tS_{-t}\) | \(t/3\) |
| 0,2 | \(Z^{3t}S_{-3t}\) | \(t\) |
| 1,1 | \(S_tS_{3t}-S_{4t}\) | \(2t/3\) |
| 2,1 | \(Z^tS_{2t}\) | \(t/3\) |
| 1,2 | \(Z^{3t}S_{-2t}\) | \(2t/3\) |

Indeed for positive j the cubic recurrence for \(S_j\)
uses \(\delta^{-k}\) with \(j/3\le k\le j/2\), and its
reciprocal gives \(0\le k\le j/3\) for \(\delta^k\)
in \(S_{-j}\). Thus there are at most
\(m=\lfloor11t/3\rfloor+10\) terms. The
[scaled Hadamard estimate](gfn_quartic_triples.md#longer-gaps-at-rotation-order-8192)
bounds the normalized resultant by \(2^{15+155t/32}\)
pointwise on the unit torus. Parseval and Cauchy–Schwarz
give the same bound times \(\sqrt m<2^7\) for the sum
of absolute coefficients.

Substitute powers of Y for the phases and fold in
\(\mathbb Z[Y]/(Y^L+1)\). With
\(g=\lceil(24+155t/32)/39\rceil\), the
[sparse checker](gfn_triple_sparse.py) verifies \(mg<L\)
at all gaps 4–12. A cyclic shift with the wrap sign puts
at least g vacant slots at the high end. The shifted
polynomial at B has absolute value below N since
\(B>2^{39}\). Divisibility would force exact integer zero.

For first bits 00, 01, 10, 11 the Newton polygons give
the following sets of negatives of root valuations at three
\[
 \{0\},\qquad \{0,1/2\},\qquad \{2/3\},\qquad \{1\}.
\]
A common valuation requires \(t\lambda-h=\lambda'\).
If these slopes miss, the valuation of each root
difference is the smaller valuation. The resultant
valuation is therefore constant for **all** unit lifts of
\(\delta,U,V\) over the algebraic closure of the residue
field. After removing three-adic content the reduction
must be one unit monomial. Otherwise the nonzero initial
polynomial would take both zero and nonzero values on
the algebraic torus, giving two different valuations.
Here one can specialize to a generic one-dimensional
subtorus to separate exponents and use algebraic closure.
A single unit monomial survives signed folding, shifting
and evaluation at B modulo three. This contradicts zero.

The exceptions as integers in \(d+2\) bits are
\[
 0,\quad 1,\quad 2t-1,\quad 4t-1,\qquad
 (8t-2)/3\ \text{for even d only}.
\]
The slope enumeration gives this list through gap 12.
Direct expansion of every word through gap seven yielded
the same list of failures of the lone-unit test. The size
condition matters. With \(B=8,L=16\), the polynomial
\(Y+N-B\) has a single unit coefficient modulo three and
evaluates to N.

### A carry condition for the exceptional words

Let R be the normalized folded polynomial, optionally
multiplied by a phase. Evaluation at B modulo N gives
the quotient by \(B-Y\). If N divides the evaluation,
then \(R=(B-Y)C\) for an integral folded C, so
\[
 (B-1)\|C\|_1\le\|R\|_1,\qquad
 \sum_j\operatorname{dist}(R_j,B\mathbb Z)\le\|C\|_1.
\]
The first inequality uses the signed permutation by Y.
The second follows coefficient by coefficient from
\(R_j=BC_j-(YC)_j\). Use the unfolded absolute sum
as an upper bound for \(\|R\|_1\) throughout.

**Gap four.** The 66-term expression at words 0, 1, 42
and 63 has absolute sums 94,884,472, 843,690,680,
674,607,596,504 and 94,884,472 respectively. Each is
below the minimum B, forcing \(C=0\), which contradicts
characteristic-zero nonvanishing. Word 011111 has sum
12,739,719,908,856 and carry bound 15.

* At order of \(\delta\) at least 64 the 17 entries of
  row (0,2) occupy distinct slots. The sum of their
  minimum distances to multiples of B over the interval
  is 1,421,953,109,450. For every other entry minimize
  over the multiplier the maximum distance to that
  multiple at the two endpoints. The sum of these upper
  bounds is 1,402,670,622,462. Multipliers 0–16 suffice
  on absolute coefficients. Subadditivity of distance
  leaves a difference greater than 15 even after collisions.
* Otherwise set \(H=\langle\delta,-1\rangle\). The
  \(V^3\) entry is \(3^{24}\). All terms with V degree
  below two together weigh less than \(3^{24}-15\), and
  including this entry still weigh less than \(B/2\).
  Thus a V-degree-two row must meet its coset, forcing
  \(V\in H\) or \(V/U\in H\). If U has order at least
  four modulo H, the first case isolates the \(U^3\)
  coefficient 6,561. In the second case cosets separate
  total degrees. The degree-one row has mass at least
  \(3,519,547-506\) and below \(B/2\). Both violate
  the carry bound. Hence all phases lie in \(\mu_{64}\).
  The nonzero norm then has at most 32 factors, each
  bounded by the absolute sum, giving magnitude below N.

Two independent interval calculations also excluded the
hard word.

**Gap five.** The normalized expressions at 0000000 and
1111111 coincide. For these and 0000001 divide by \(V^2\).
Write the four main rows as
\(P(\delta),\,A_1(\delta)/V,\,C_1(\delta)U/V,\,D_1(\delta)U\).
Treat all remaining terms as noise.

| Word | Absolute sum | Carry cap | Noise | Forced indices in \(A_1,C_1\) at full order |
| --- | ---: | ---: | ---: | ---: |
| Constant | 8,644,232,468,138,124 | 10,370 | 65,661,724 | 57, 45 |
| 0000001 | 77,791,059,049,765,300 | 93,325 | 196,558,570 | 60, 42 |

For each dyadic order of \(\delta\) from 1 through 128,
fold each row by that order with sign. Find one cell of
\(A_1\) that must coincide with a P cell. In its absence,
even adding zero or any one signed entry from each of
\(C_1,D_1\) cannot bring it within noise plus the carry
cap of a multiple of any B in the interval. Apply the
same test to \(C_1\) against \(A_1,D_1\). Row widths
below 64 make the order-128 test sufficient for all
larger orders.

These two coincidences put U and V in
\(\langle\delta,-1\rangle\). Below full order only even
powers of Y occur. The absolute sum is below \(B^2\),
so the evaluation has magnitude below N. After removing
the lowest power of B its first nonzero coefficient
prevents zero modulo \(B^2\). At full order let the
forced indices be l and r. Write
\(V^{-1}=s\delta^{x-l},\,U/V=w\delta^{y-r}\), for
\(0\le x,y\le32\) in the P row and \(s,w=\pm1\).
The resulting exponent of a term \((k,i,j)\) is
\(k+i(y-r-x+l)+(2-j)(x-l)\). The total exponent width
is less than L. Thus different exponents occupy different
slots up to sign for any primitive \(\delta\). All 4,356
alignments per expression have at least one coefficient
that fails the exact interval test for the carry cap.
Independent checks using other forced positions agreed.
The remaining word 0111111 is covered below.

### Zero followed by ones through gap eleven

Take word \(2t-1\) and use the reciprocal cubic
\(q^3+q^2+3\delta=0\). Start the elementary symmetric
functions at \((-1,0,-3\delta)\). Each squaring replaces
\((s,p,z)\) by \((s^2-2p,p^2-2sz,z^2)\). After d updates
form the product over the three reciprocal roots of
\[
 q^{3t}+3^{t/2}Uq^{2t}+3^{3t/2}V.
\]
This is the resultant since t is even. Divide by
\(3^{3t} V^2\) to get R. The ten rows computed by
this recurrence agree with direct formal determinants
for every gap 4–8. At each gap 4–11 the exact coefficient
check in the [sparse calculation](gfn_triple_sparse.py)
gives, with \(P=\delta^t U/V,\ Q=\delta^{3t/2}/V\),
\[
 R\equiv(1+P+Q)^2+
 3\delta P\big[P+(d\bmod2)(1+P+Q)\big]\pmod9.
\]
At all phases one the answer is three modulo nine.
Dropping the second term gives a false zero.

Suppose \(R=(B-Y)C\) as before. Use the actual count m
of nonzero terms \(c_j\) before folding. The number of
occupied slots of C is at most
\[
 M=\sum_j\left\lfloor
       \log_2((m+1)|c_j|)/39\right\rfloor .
\]
Indeed the inverse of \(B-Y\) expands in successive powers
of Y with coefficients \(B^{-1},B^{-2},\ldots\).
For each raw term mark the first as many slots as its
summand in M. At every other slot that term contributes
less than \(1/((m+1)(1-B^{-L}))\), including all wraps.
Off the union of marks the total absolute value is below
one and the carry is integral. In gap order 4–11 the bounds
are 16, 116, 539, 2,294, 9,482, 38,535, 155,170 and
622,836. Each satisfies \(12M<L\).

**Choosing representatives.** For \(\nu=1,3\) work in
\(K_\nu=\mathbb Z[1/B][Z]/(Z^\nu-B)\). Choose an integer
cut \(1-L\le c\le0\) and define a linear lift by
\[
 \Phi_\nu(Y^\ell)=(-1)^k Z^r,\qquad
 \nu\ell=kL+r,\quad c\le r<c+L.
\]
The oddness of \(\nu\) respects the wrap sign. On a
given carry slot the lift commutes with multiplication
by Y as multiplication by B except at most \(\nu\)
cuts where the exponent crosses the end. Avoiding all
such cuts makes the lift of \((B-Y)C\) zero.

First lift \((1+P+Q)R\) with \(\nu=1\). Its carry
\((1+P+Q)C\) has at most \(3M\) occupied slots, leaving
at least \(L-3M\) good cuts. Reduce the product modulo
three before lifting. At each such cut
\[
 1+\Phi_1(P^3)+\Phi_1(Q^3)=0\pmod3.
\]
Both units must be +1 modulo three. The two possible
representatives of either monomial differ by a sign
and a factor \(B^{\pm L}\equiv1\pmod3\). Thus all good
cuts select the same signed exponents a and b for the
two cubes. Put \(w=\max(0,a,b)-\min(0,a,b)\). Exactly
\(L-w\) cuts contain these exponents and zero, so
\(w\le3M\).

Now lift R with \(\nu=3\). The signed exponents a,b
give representatives \(p,q\) for P,Q under this lift.
Lose at most \(3M\) cuts for carries and \(2w\) cuts
to keep the entire doubled exponent interval in the
window, preserving the square. For \(\delta P\) choose
its representative \(\epsilon\) at the current cut.
Its position relative to the left edge visits each
slot once as c varies. Losing w more cuts keeps its
shifts by a and b in the same window. A valid cut
exists since \(3M+3w\le12M<L\).

**Contradiction.** Put \(S=1+p+q\). The exact zero of
the lift and the congruence imply in \(K_3\)
\[
 S^2=3\left[-\epsilon\{p+(d\bmod2)S\}+3T\right]
 \qquad\text{for some }T\in K_3.
\]
Modulo three S is nilpotent and p and \(\epsilon\) are
units. The bracket is therefore a unit modulo three.
Take determinants of multiplication on the **unreduced**
free rank-three ring over \(\mathbb Z[1/B]\). The right
side has determinant of three-adic valuation exactly
three. The left has square determinant. This contradiction
excludes the word for gaps 4–11. A separate enumeration
of all 4,374 squares in the six rings modulo nine found
486 squares zero modulo three and none equal to three
times a unit. Gap 12 for this word stays open.

## Consequences for rotated products

Use the [variable-entry comparison](gfn_quartic_triples.md#joint-support-at-a-fixed-prime-with-variable-entry)
with its good-position condition, character orders,
one million steps and four million character bits.
For a proposed multiplicative dependence write all
exponents modulo a common order and merge duplicates.
At its earliest active start choose a root x of a
selected cubic and compare with \(\omega x\), where
\(\omega\) has order \(2^{D+1}\) and all gaps 1 through D
at this start have been separated. The two points lift
without ramification. At the earliest start each point
belongs to one rotated cubic. The next D starts have no
zeros at either point and all later states agree. For
the product to be a power of the common order, the
multiplicities at the two points must agree modulo that
order. Repeating the rotation forces a complete orbit
with equal multiplicities.

Hence **64 rotations are necessary** at every earliest
active start in this model, and **8,192** wherever all
gaps through 12 are covered. The count refers to the
number of terms in a dependence. Folding a product can
be much cheaper than evaluating each term separately.

The [archived trial](gfn_grid_trial.md) gave identical
3,197 leading bits from two implementations,
[one used on the T4](gfn_grid_t4.py) and the
[timing generator](gfn_grid_timing.py). After at least
one entering bit, 3,183 positions leave at least 14 bits.
At **3,143** positions the bound is 8,192, and at **40**
it is 64. These are lower bounds on that particular
prefix. The actual search uses a fixed entry from powers
of three. A necessary relation peculiar to that entry
is still possible.

## Reproduction and cost

Run each script separately on one low-priority thread.
The unfiltered timing output preserves the digests,
assertion results and peak resident memory.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_triple_orbits.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_triple_sparse.py
~~~

On the local M4 the literal runs together used 6.87 CPU
seconds and 7.02 elapsed, peak RSS 67,796,992 bytes.
The independent pilot and sign subset used .39 and .21
CPU seconds. The final sparse check used 1.90 CPU and
1.92 elapsed seconds at 244,563,968 bytes. Four versions
of that check including the final one used approximately
9.16 CPU and 9.59 elapsed seconds, peak 249,970,688 bytes.
These figures exclude exploratory microchecks and separate
proof audits. No GPU or cloud job was needed.

Retire the two pilot rules. The [cost projection](gfn_sign_pairs.md#repricing-after-the-44-bit-census)
still gives 111,472.349 T4-years at roughly 50% odds
under the nominal assumptions. The next test is whether
a compressed larger orbit at a fixed entry yields any
condition specific to primes beyond the polynomial
identity that already holds for composites.
