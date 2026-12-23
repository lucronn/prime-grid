# Binary coefficients of the triangular projection

## Protocol · 2026-12-18

On the [six-wise scans](quadratic_line_bch.md), test if
the requested parity can be recovered early as the full
multilinear coefficient in the free address bits. Work
over the binary Boolean ring. Keep all carries in
\(t=t_0+18i,\ d=Zt,\ N=A^2-2d^2\), and the exact
[triangular projection](quadratic_line_cartier.md)
\[
 J_i=(N_i-209)/72=T_a+36b^2-20b,\qquad
 T_a=a(a+1)/2,\quad a\ge0,\ b\in\mathbb Z .
\]
The hypothesis to test is that cancellation of an even
number of addresses in a low residue class permits
discarding that class before probing the coordinates.

1. Prove a common range of *zero* projected parities
   from the degree of the field map. Test for subsequent
   reappearance at higher precision. Bound the size
   of the exact list of nonzero low-coordinate sections
   when the slope residues separate. Require an actual
   saving on a full query before crediting a speedup.
2. Use all six previous positive miniature lines and
   their 48 wrapped queries. With seed 20261218 use
   four independent degree-five polynomials over the
   eight-bit field on each line. Use each dyadic prefix
   through the line period, Gray order on the low
   three address bits. Form the field map from values
   of weight at most two, then compute bit by bit in
   multilinear coefficients. Compare with direct odd
   positive representation counts, including repeated
   addresses. Test removing the carries in the linear
   and square steps separately. Charge all surviving
   signed-coordinate probes. Check all odd first terms
   below 18 and low precisions through eight bits in
   the slope map, and all triangular permutations to
   that precision.
3. For a separate cost test, consider an explicit
   multilinear polynomial in the **random seed** after
   all address cancellations. Restrict the first output
   word to \(a+v(v+\delta)\) and use only constants in
   the higher words. Predict that this leaves one,
   four and 64 slopes for the scan lengths 1,873,837,
   1,873,836 and 1,951,424 respectively. Include batch
   boundaries. Use a two-polynomial Selberg bound and
   [orientation minors](quadratic_line_start_sections.md)
   to test whether the resulting seed polynomial needs
   more than \(2^{9900}\) monomials, conditional on
   global prime density at least \(2^{-24}\).
   Check all nonempty prefixes of a miniature eight-bit
   field, and the final two low batches of the actual
   first scans by cancellation. Include the incorrect
   offset without Gray encoding. Check local four-root
   counts and their exceptions, coprime factor pairs
   and crossed orientations on tiny inputs.

Use one low-priority CPU thread. No large integers at
target size, target scans, GPU, Colab, training or
new prime prediction labels. Keep the cost of seed
preparation, construction of labels, proof and replay
in the same six-block budget.

### Refinement after the first replay

Compare the signed-coordinate probe count with one
literal probe calculation per address and with plain
duplicate cancellation. Count the Boolean products.
Test actual seed restriction on the earlier
256-label line with \(Z=56\), a four-bit field and
Gray order in the low two bits. For every nonempty
proper prefix and low constant compare the free
four high bits before and after restriction, the
two-by-two-bit cut rank, and the number of multilinear
terms. Include the previously checked ideal allocations.

## What cancels before probing the coordinates

Write \(R=2^{83388608},\ u=58048208,\ Z=2^uL\)
on the [original positive line](quadratic_line_cubes.md).
Let \(v\) range over an affine cube of \(m\) free
address bits in a single scan. Fix every seed word.
The index bits \(i(v)\) have degree at most two,
including after a binary Gray change of coordinates.
For a Boolean function on the cube, the coefficient of
\(v_1\cdots v_m\) in the squarefree polynomial equals
the XOR of its values. Every proper monomial has
even support. This gives the requested parity without
any division.

The exact shift has the form
\[
 J_i=J_0-2Z^2 U(i),\qquad U(i)=i(t_0+9i)/2 .
\]
Let \(c=2u+1\). All shifts have the same first \(c\)
low bits. Each residue of \(U(i)\bmod2^j\) has exactly
two preimages modulo \(2^{j+1}\). Indeed both parities
solve \(i(t_0+9i)=2r\bmod2\) and each lifts uniquely,
since \(t_0+18i\) is odd. Here \(j+1\le\log_2R\).
The indicator of a preimage pair on \(j+1\) bits has
zero coefficient in degree \(j+1\), hence degree at
most \(j\). After the field substitution each prescribed
class of \(J_i\bmod2^{c+j}\) has degree at most \(2j\).
Thus **all projected parities vanish for \(2j<m\)**.
This includes nine additional bits at \(m=20\).

The zero is a parity of a union of finer classes. Its
indicator polynomial can have lower-degree terms. When
the next bit is \(b(v)\) and the parent is \(P(v)\),
the children are \(Pb\) and \(P+Pb\). Both can have a
full monomial even when the parent has none. Discarding
the parent is justified when the whole polynomial is
zero. Directly at the first common bit, every nontrivial
cube has even support. Stopping there lost nine odd
answers on the field controls and eight on wrapped
controls.

### When the residues separate

Take \(r=2k-8=166096408,\ j=r-c=49999991\).
Each shift is uniform on its allowed residues modulo
\(2^r\). Any two distinct addresses have independent
indices within the polynomial draw and between fresh
draws. Thus, over all preplanned positions up to
\(W=2^{23}\), the chance of even one equal pair of
residues is bounded by
\[
       \binom W2\,2^{-j}<2^{-49999946}.
\]
The bound applies simultaneously to the subqueries
of an adaptive search. All nonzero fibers at this
precision are single addresses on the complementary
event. The marks at full precision must still be
acquired.

There is a more direct size bound for a method retaining
all nonzero low-coordinate cells. Fix \(b\bmod2^r\)
and \(a\bmod2^{r+1}\). Then \(T_a+36b^2-20b\bmod2^r\)
is determined. Already the canonical \(0\le a<2^r\)
give every triangular residue exactly once. Equality
for distinct \(a,a'\) would require \(2^{r+1}\) to
divide \((a-a')(a+a'+1)\). One factor is odd and
neither can be a multiple of \(2^{r+1}\). For each
of \(2^r\) choices \(0\le b<2^r\) and each separated
shift there is therefore a different low-coordinate
cell whose matching indicator has full coefficient
one. Even the minimum-size representatives are in
range, since
\[
 T_a+36b^2-20b<40\cdot2^{2r}<
                 (2^{4k+1}-209)/72<J_i .
\]
These are live congruence cells. Their higher lifts
can still fail the exact equation. A list writing
only one bit per live cell already needs more than
\(2^{166096341}\) years per slot at 320 decimal GB/s.
This prices the explicit list. A formula combining
many cells at once could avoid writing them.

### Scalar extraction used in the replay

The [replay](quadratic_line_pullback.py) stores one
coefficient bit per squarefree monomial. Subset summing
converts coefficients to values and back. Pointwise
AND between two such transforms implements the product
in the Boolean ring. At each integer bit the adder uses
\[
       s=x+y+e,\qquad e'=xy+(x+y)e
\]
with binary operations. Shifted partial products,
including both cross terms in a square, give integer
multiplication. Compute \(A^2-209-2d^2\) modulo
\(2^w\) with \(w\) one above the bit length of \(A^2\).
The result is nonnegative and in range. Drop its
three low zeros and multiply by \(9^{-1}\bmod2^w\)
to recover the exact quotient. Distinct full \(J_i\)
are in bijection with distinct indices by monotonicity.
Refine the indicator tree to the full word, taking
only terminal fibers with full coefficient one.

For each such \(J\), loop over
\(|b|\le1+\lfloor\sqrt{J/36}\rfloor\).
At \(D=J-36b^2+20b\ge0\) there is one nonnegative
\(a\) exactly when \(8D+1\) is square. This counts
both signs of \(b\) as required by the signed
parameterization of positive \(y\). It does not
enumerate \(a\). Even this version uses more than
\(2^{2k-5}\) signed-coordinate probes per surviving
target index, since \(J>2^{4k-6}\). The only reduction
before those probes was ordinary duplicate parity.

## Cost of expanding in the random seed

Consider the exact joint bit as a multilinear function
of the six field coefficients in each output word,
including the retained bits of the last partial word.
Any restriction fixing some seed bits to constants
can only decrease the number of monomials. The next
bound uses one such restriction. It concerns an explicit
expansion valid for all seeds.

### Reducing the prefix to at most 64 offsets

Let \(G(e)\) preserve the high fourteen bits of a
22-bit rank and apply reflected Gray coding only
to its low byte. This is an invertible binary linear
map. For a prefix length \(n<2^{22}\) set
\[
 s=2^{v_2(n)},\qquad \delta=G(s),\qquad
 i(v)=2^{22}u'+\big(a\mathbin{\mathrm{xor}}v(v+\delta)\big).
\]
The low-word multiplication and addition are in
\(\mathbb F_{2^{22}}\). The higher words use constant
coefficients only, concatenated into \(u'\). Two
addresses have the same low image precisely when
equal or differing by \(\delta\), since the kernel of
the binary linear map \(v(v+\delta)\) is \(\{0,\delta\}\).
In rank order this flips the bit of value \(s\).
The first \(n-s\) entries consist of whole paired
blocks of length \(2s\). The final \(s\) have distinct
images and their partners lie outside the prefix.

At \(n=1873837,1873836,1951424\), the respective
\((s,\delta)\) are \((1,1),(4,6),(64,96)\).
This includes the first two blocks of both the
threshold and six-million schedules. For fixed \(a\)
call the surviving low words \(c_1,\ldots,c_s\).
Each is uniform over the low word when averaging over
\(a\). No independence between these words is needed.

### Simultaneous primes on a fixed pair of low words

For distinct offsets \(c_1,c_2\), write
\(i=2^{22}u'+c_1,\ h=c_2-c_1,\ H=R/2^{22}\).
The fraction of \(0\le u'<H\) at which both
\(N_i,N_{i+h}\) are prime is **less than
\(1.1\cdot10^{-10}\)**. Here is a finite upper sieve.

Omit from the split primes \(q>B=2^{25}\) all divisors of
\[
             E=A h\big(2A^2-(18Zh)^2\big).
\]
This is nonzero, since two is nonsquare over the
rationals, and \(|E|<2^{581677860}\) even using
\(|h|<R\) and \(18ZR<K^2/2\). At the remaining
primes each argument has two simple roots in \(u'\).
The step \(18Z2^{22}\) is a unit. A common root
would require \(2(t_0+18i)=-18h\bmod q\), making
the last factor of \(E\) zero. The union thus has
four roots. Both prime arguments exceed the sieve
cutoff \(z=2^{36000000}\).

For active primes put \(g_1(q)=2/(q-2)\) and
\(g_2(q)=4/(q-4)\). Extend multiplicatively on
squarefree products and let \(G_j(Y)\) sum these
weights through \(Y\). The
[character-sum normalization](quadratic_line_triple_sum.md)
gives \(I(\sqrt z)>3887000\) by replacing
\(\log z-20\log2\) by \((18000000-20)\log2\).
Its removed-factor bound \(9.636613\) covers the
wheel and inert factors. Removing both split factors
at every additional exception costs at most
\[
 \exp\left(2\sum_{q\mid E,\ q>B}1/(q-1)\right)
 \le\exp\left(\frac{2\cdot581677860}{25(B-1)}\right)
 <\exp(1.388).
\]
This also allows charging a factor twice at \(A\).
The combined product is below 40. Collapsing each
positive prime power to exponent one as in the
single-polynomial sieve gives \(G_1(\sqrt z)>97000\).

Now \(g_2(q)\ge2g_1(q)\). A squarefree product
has \(2^{\omega(d)}\) ordered coprime decompositions.
Consequently
\[
 G_2(z)\ \ge\
 \sum_{\substack{d,e\le\sqrt z\\ \gcd(d,e)=1}}
      g_1(d)g_1(e)
 \ \ge\ (1-5/B)G_1(\sqrt z)^2 .
\]
For the last inequality the mass of multiples of
one \(q\) is at most \(g_1(q)G_1(\sqrt z)\), and
\(\sum g_1(q)^2\le4/(B-2)<5/B\) by an integral.
Apply the [Selberg quadratic form](quadratic_line_cells.md)
to the four roots. The prime-pair fraction is at most
\[
      \frac{1}{G_2(z)}+
      \frac{z^2(1+\log z)^6}{H}<1.1\cdot10^{-10}.
\]
The error uses \(4^{\omega(d)}\le\tau_4(d)\) for
the root count, and fixing three factors gives
\(\sum_{d\le z}\tau_4(d)\le z(1+\log z)^3\).
The second term is below \(2^{-256}\).

### Keeping many ones after the address sum

Suppose the global prime fraction is at least
\(2^{-24}\), as required for half odds with at most
\(2^{23}\) preplanned uniform slots. For the prime
count \(C\) at the \(s\) offsets, use
\(1_{C\ {\rm odd}}\ge C-C(C-1)\). Average over
uniform \(a,u'\). Each address is uniform on the
full line. The prime-pair estimate is uniform for
each fixed pair of distinct low words, and the
[false-mark debit](quadratic_line_differences.md)
applies to the individual uniform marginals.
Some fixed \(a\) therefore gives density of ones
in the joint positive bit over \(u'\) at least
\[
 s\left(2^{-24}-(s-1)1.1\cdot10^{-10}
                  -.000387/W\right)>2^{-25}
 \quad (s=1,4,64).
\]

Write \(u'=r_0+B_0c_0,\ B_0=2^{41694293}\).
Take \(m=\lfloor(41694293-1)/(60s)\rfloor\)
groups of \(s\) distinct primes \(q=7\bmod8\) in
\((2^{26},2^{30}]\) avoiding \(A\), all disjoint.
The [count of 12,610,153](quadratic_line_start_sections.md)
leaves enough even after at most
\(\lfloor166096417/26\rfloor\) exclusions. In each
group choose a separate \(q_j\) for every offset.
For that offset force \(v_{q_j}(N_{2^{22}u'+c_j})=1\)
on a residue class of \(u'\bmod q_j^2\), using
one of the two simple roots and avoiding its unique
lift. Since minus two is a nonsquare there, no
positive representation can occur. CRT gives one
residue \(b_l\bmod M_l=\prod_j q_j^2\) killing
all offsets in group \(l\). Their overall modulus
\(P=\prod_l M_l<2^{60sm}<B_0\).

At each one record the unordered pairs
\(\{r_0,b_l-B_0c_0\}\bmod M_l\). They are unequal
in every coordinate. There are fewer than
\(P^2/2^m\) records. An orientation pins both axes
modulo \(P\), hence has fewer than \(4H/P^2\)
representatives. Some record contains more than
\(2^{m-27}\) orientations among the ones. Reversing
any pair kills both crossed entries, yielding an
identity minor. Each monomial in the low and high
constant bits has matrix rank at most one, so the
minor also bounds the number of terms from below.

| First scan length | Surviving offsets | Binary rank and monomial count exceed |
| ---: | ---: | ---: |
| 1,873,837 | 1 | \(2^{694877}\) |
| 1,873,836 | 4 | \(2^{173699}\) |
| 1,951,424 | 64 | \(2^{10830}\) |

The smallest bound would take over \(2^{10763}\)
years even at one bit per term and 320 GB/s.
The special pairing uses a deliberately fixed seed
restriction. The bound applies to expansions representing
the answer across all seeds, leaving evaluation on one
sampled seed or a factored arithmetic circuit open.

## Replay and cost

Run [the program](quadratic_line_pullback.py) in the
[one-core environment](quadratic_line_supply.md).
There were 48 wrapped queries with 300 addresses
and 12 odd answers, and 88 field queries with 488
addresses and 14 odd answers. All 3,264 indicator
levels matched direct residue parity. The replay
used 14,138 and 23,285 nontrivial Boolean products.
The 332 degree-forced empty levels all passed.
In 30 wrapped and 57 field queries odd-support cells
reappeared after an empty level. Replacing the linear
step by XOR lost agreement on 6 and 7 answers.
Omitting square cross terms changed 16 and 16.
Both controls rejected nonintegral projected indices.

| Queries | Literal \(y\) probes | Literal \(b\) probes | After exact fiber parity | Final odd cells |
| --- | ---: | ---: | ---: | ---: |
| Wrapped | 680,923 | 76,270 | 76,270 | 300 |
| Field | 1,140,664 | 127,764 | 72,278 | 286 |

The field reduction equals plain cancellation of
duplicate addresses on the small lines. All 4,590
two-preimage flags and 87,380 triangular cells passed.
The 255 proper eight-bit prefixes confirmed the
pairing. Omitting Gray encoding changed 96 image
sets. All 240 restricted tables on the 256-label
line matched, totaling 1,872 monomials with maximum
rank four. There were 402 four-root checks, 27
exceptional cases and 2,304 crossed valuations.
Using the wrong offset failed all 2,304.

The final M4 replay used .52 CPU seconds, .55 wall
seconds and 60,293,120 bytes peak RSS. The earlier
pass used .51 CPU seconds. At six million positions
the [seed and schedule model](quadratic_line_bch.md)
charges the six seeds, all address visits, two proof
paths, 75 reserve days and 1 ms per position. It
leaves 8.914–10.369 days per parity for all other
work including coefficient evaluation and recovery.
The explicit methods above exceed this budget.
The modeled .50760446 floor remains conditional
on prime density and affordable acquisition. A next
test would need an implicit recurrence that aggregates
the surviving coordinate cells before materializing
their higher lifts.
