# Splitting a start and reading one randomly grouped slot

## Protocol · 2026-12-20

Use the [relabeled one-period sampler](prime_norm_half_lottery_relabel.md)
and charge every ordinary extra, the TF25 wheel, both proofs,
sampling and the same annual prices. Test the proposed recursion
on the actual norm parities. Then try replacing the need to
propagate the entire word with a short randomized first read
and a second address read. The threshold is a conditional
discovery-and-proof lower bound above .50, using only the
established prime moments and an independent short random mask.
Charge for obtaining the two coefficients separately.

1. For each real slot, start half and leading parameter cell
   split the starts \(a=u+2^r t\) by the next bit. Test the
   Hasse moment update on the suffix polynomial. Compare direct
   signed enumeration, an exact-start calculation without a
   prefix table, and a derivative computed from two unary
   quotients. Include the high carry of \(u+ih\), cancellation
   within one cell and the children of an even parent. On the
   actual binary address code determine which next moments are
   forced by the given parity and odd powers. Aim to prove
   exact additional costs at width 25 for the two child
   parities, both first moments and both full words. Consider
   all \(2^d\) children at once through \(d=8\).
2. Test independent continuation costs on real labels after
   cancellation. Split the start at 6,790,000 and 58,000,000
   bits. Try injecting a large identity matrix via two
   inert-prime signatures per coordinate, one per child,
   with all crossed inputs absent. Require the bound even in
   one leading cell. For approximate selection use a two-root
   Selberg square for two prefixes using the same continuation
   state. Try an upper below .000290 for simultaneous success
   at width 25 with at least 50,000,000 suffix bits, without
   Dirichlet GRH. Check the class-lift split and the partially
   filled last suffix too. Price explicit tables and separate
   them from computations on a single path.
3. Write a physical slot as \(i=x+g(y+Rs)\), for
   \(g=2,4,8,16\) and \(R=2^e,\ e=4,\ldots,16\), and choose
   independent uniform \(c_y<g\). Assign it to
   \(x\mathbin{\rm xor} c_y\). With distinct \(y\)'s on the
   primes the groups are independent uniform, irrespective
   of which slots are prime. Charge the probability of a
   repeated \(y\) by the actual pair bound. Read the parities
   of the first \(g-1\) groups together. In the first odd
   group, or the final group by default, read just the XOR
   of \(y+Rs\). Credit only a singleton in the chosen group.
   Also price one word carrying all group replies at once.
   No credit for predicting or discarding a composite without
   the final deterministic proof.
4. Compute the exact first-odd singleton probability \(F_g(z)\)
   by a recurrence and a separate inclusion or generating
   function argument. Find the best lower bound from
   \(A z-B z(z-1)\le F_g(z)\) with \(B\ge0\), zero credit
   beyond 32 and a proof for all larger counts. Maximize the
   expected lower bound over the polygon vertices at all
   widths 23, 24, 25. The primary comparison is width 25,
   four groups, \(R=256\). Compare the first passing \(R\)
   and the smallest adaptive bit count, including ties.
   Require an exact finite mask circuit using the existing
   ordinary circle, with explicit counts of large shifts and
   domain lengths. Compare the unfactored 251-bit response.

### Controls before any measurement

* For \(N=128,256,512,1024,2048\), \(n=4,8\), take \(U\)
  the least odd above \(N/(8n)\), \(O=1,5\) when \(O\mid U\)
  and \(h=U/O>1\). Use the first four earlier admissible
  origins, common clip, both real halves, signed branches
  and all starts. Test the common grid of \(64n\) and,
  to see cancellations, coarsen it to 2, 4, 8 and 16.
  Compare all children through the final low bit, actual
  scalar and joint ranks and counts before and after XOR.
  Test dropping the slot shift, wrong lift and propagation
  of a zero parent. Compare exact starts to the complementary
  low-residue lookup. Check a positive-count panel if needed.
* In the actual degree-25 field test binary rotation orbits,
  restricted ranks using evaluation on all input vectors of
  weight through four and an explicit pair of supports
  indistinguishable by the parent but separable at a child
  moment. Check Hasse ranks by an independent subset test.
  For the orientation proof use two small inert primes,
  actual prime labels and the two adjacent children. Test
  the forced-zero crosses and an incorrect one-prime mask.
  Check the state bound by exhaustive small group statistics
  and rational inequalities at physical sizes.
* Exhaust assignments of up to eight marks when \(g^z\le
  65536\). Also compare direct mask sums to factored sums
  through width eight on deterministic patterns, both
  endpoints, even groups and a missing inverse. Test
  correlations from deliberately repeated \(y\). Use
  pre-existing prime-rate bounds only. These are arithmetic
  controls, without a fitted holdout or any target prime test.

### Shortening the query after the registered group comparison

The primary 25-bit, four-group experiment cleared .52 and the
shortest passing adaptive answer in that grid was 25 bits at
width 24. Now credit only the first \(k\) groups, using the
\(k\)-th by default if none of the first \(k-1\) was odd.
Try all \(2\le k\le g\) in the same grid. Use the exact
first-odd formula and an independent count stopping at a
specified group. Test all assignments through eight marks
when the total is at most 65,536. Retain the repeated-index
debit, compare the answer lengths, and price the best
two-stage and one-stage designs separately. If the same
effective number of slots is obtained at several widths,
price actual contributing positions as well as the full
parent envelope. Charge the original full ordinary extra
debit in either case.

Next test a direct deterministic one-stage design. On
**three disjoint groups of \(2^{22}\) slots** use just
two parity bits and the three shortened address XORs.
For each nonnegative occupancy vector, credit the first
odd group only if it is a singleton. Average over an
independent uniform priority order if necessary. Try a
minorant in total, within-group and cross-group factorial
counts, with nonnegative pair charges. Compare to the
random grouping certificate and test failure if the
uniformity assumption on the groups is removed. Only
arithmetical replays will run.

### Follow-up on the 68-bit answer and actual child ranks

The width-24 plan with three of four groups achieved the
shortest single answer in the registered grid. Try reducing
the period by separately charging two kinds of repeated
\(y\), according as the low \(x\)'s agree or differ. Keep
the earlier minorant \(z(32-5z)/64\) and classify all
multiplicity patterns at \(z\le6\). Minimize the expected
pair charge by enumerating the two-coordinate polygon's
vertices. Check each pattern by exact independent shifts
of its repeated blocks and a multinomial calculation for
singleton blocks. Use the first passing power of two \(R\)
and its neighbor. Compare the Taylor orders of the second
address and first parity masks, verify a sharp choice of
shifts and compare actual shift costs. Also price a
one-pass filter over supplied raw pairs, with all necessary
tail debits and no second charge for a stored index.

For the physical child rank use slot zero and a common
complete rectangle in the first start half. Impose an inert
valuation-one cross at both adjacent suffixes using paired
signatures. Test a small example by searching the first
\(256\times256\) prefix and high-index pairs at
\(A=31+96(u+256(2s+c))\), \(c=0,1\), inert primes five
and eleven. If no orientation pair exists in that clip,
extend only the high interval to 4096 or work directly
with swapped CRT offsets. Test the same-cell minor by
the proof's pigeonhole argument. For the binary code use
all low-prefix splits zero through eight. Prove the
restriction result by alternating polar forms and compare
small ranks with the physical degree-25 field by evaluation
on the degree-four interpolation set. Retain the costs
of every earlier run.

### Last numerical comparisons

After the collision-aware 68-bit test, check the independent
prime-researcher suggestion to withhold one final-group address
bit and fill it with a fresh fair coin. Use \(R=1024\) and
debit any repeated \(y\) for this comparison. Recompute the
minorant and compare guessing two bits instead. Check the
linear program dual for the 68-bit collision penalty at every
power-of-two \(R=16,\ldots,65536\). For a separate single-pass
price on hits in the true annulus only, use \(R=64,256\) with
\(2^{29}\) reports at .005 seconds each. Count all locator and
rejection costs as still due. Test the Selberg bound at suffix
lengths \(2^{2000000},2^{50000000},2^{48575119}\) and check
the prefix-state interpolation on all binary success patterns
of up to four rows on four continuations. Verify the paired
rank argument with 62,000 or 536,000 pairs of inert primes at
the respective two depths.

## Results

At width 24, **two parity bits followed by 22 address bits**
suffice for a conditional lower bound of .50964762. One
nonadaptive 68-bit response gives the same bound. Both use
four random bytes and a mask repeating every 64 slots.
The key selection step is to ask about **only three of four
groups**. The fourth is left out before looking at any answers.
The first two parity bits are enough to decide which address
to read. An affordable way of evaluating the coefficients is
still missing.

### One exact split of a start class

Use the notation of [the shared leading-bit rule](prime_norm_half_lottery_relabel.md).
In particular \(n=2^w,\ w=23,24,25,\ T=4NO,\ q=96T,\ F=Th\)
and \(h=h_0+2b\) is odd. The degree is \(S=f+g_*\), with
\(f=6v^2+(6\epsilon-1)v+\epsilon,\ g_*=8t^2+3t\).
For every mixed pair write \(z=(S-E_C)/T=a+ih\) with
\(a\) the least nonnegative residue modulo \(h\).
Fix the slot \(i\), the real half of the start, one branch
and one leading cell. Keep the common clip. The following
formulas also hold after adding any set of cells.

At a node \(a=u\bmod 2^r\) take \(D_r=T2^r\),
\(B_r=E_C+T(u+ih)\), and
\[
             P(Y)=\sum_{\mathrm{node}}Y^{(S-B_r)/D_r}
                   =\sum_t c_tY^t
\]
over the binary field. Each coefficient already includes all
cancellations at that start. On the node the exponent equals
\[
        t=\lfloor f/D_r\rfloor-\lfloor(B_r-g_*)/D_r\rfloor .
\]
Thus the odd child parity \(P'(1)\) is a sum of two separate
unary bit weights on the parent matches. The even child
parity is \(P(1)+P'(1)\). Replacing \(B_r\) by its remainder
swaps the labels when \(\lfloor B_r/D_r\rfloor\) is odd.
An even parent can have **two odd children**.

If \(P(1+Z)=\sum m_j Z^j\), then
\[
 m^{(1)}_j=m_{2j+1},\qquad m^{(0)}_j=m_{2j}+m_{2j+1}.
\]
Expand \(P(Y)=P_0(Y^2)+Y P_1(Y^2)\) to see both identities.
The needed order doubles at every level if a whole child
profile is being propagated. For one prescribed start we
also compared a direct contraction using the first-degree
dictionary modulo \(F\), looking up \(E_C+Ta-g_*\).
The ordinary inputs are individually injective modulo
\(4N\), so one partner suffices. Traversing either whole
list still takes exponentially many visits.

### What the existing 251 bits can propagate

Within the same fixed slot the parent parity \(p\) and
first natural moment \(M=\bigoplus\iota(z\bmod n)\)
already supply the odd child parity at \(r<w\):
\[
                \operatorname{bit}_r(M)
                +p\,\operatorname{bit}_r(u+ih).
\]
At larger \(r\) the address window would need to move.
Applying this identity assumes the moment is available on
that parent. The global decoded address on one final start
does not supply these separate parent measurements.

For arbitrary parity vectors on the width-25 address space
the [original tag](prime_norm_half_lottery_pull.md) has
binary measurement span
\[
 {\cal S}=\left\{c+\sum_{j=1,3,\ldots,19}
            \operatorname{Tr}(a_j x^j)\right\}
 \quad\text{on }\mathbb F_{2^{25}} .
\]
Trace here is to the binary field. The ten exponent orbits
under cyclic bit rotation are disjoint and all have length
25. Indeed every support fits in a five-position arc and
has a unique longest zero gap. The trace expansions therefore
give 251 independent functions, with algebraic degree at
most four. A linear observable recoverable by any decoder
on all input vectors must annihilate the measurement kernel,
hence be in the displayed span.

The following gives the exact extra **linear measurement**
cost for all \(2^d\) subclasses of a fixed \(d\)-bit affine
partition, through \(d=8\). The existing parent is free in
this count. A prime-researcher derived the polar-form test
and the independent child ranks.

| Desired information | Extra bits | One split | Two splits |
|---|---:|---:|---:|
| All parities | \(2^d-1-d\) | 0 | 1 |
| All first moments and parities | \(2^d(26-d)-26\) | 24 | 70 |
| All original tags | \(2^d(251-d)-251\) | 249 | 745 |

For a proof, each polar form of a quadratic in the span is
\[
 B(x,y)=\operatorname{Tr}(yL(x)),\qquad
 L(x)=\sum_{j=1}^4
       \left(a_jx^{2^j}+(a_jx)^{2^{25-j}}\right).
\]
The products of two Frobenius powers are at cyclic separation
one through four. Every nonzero such form has rank at least
18. Indeed \(L(x)^{16}\) reduces to a nonzero linearized
polynomial of degree at most 256 on the field. The radical
has dimension at most eight and alternating rank is even.
The same bound applies to every nonzero bilinear contraction
of the highest polar tensor of a nonlinear member of
\({\cal S}\). Expanding each trace monomial into products of
Frobenius-linear factors leaves two indices from its original
five-position arc. Multiplication by fixed constants in the
other positions and the trace preserve the displayed form.

If a top tensor of order \(k\ge2\) vanished on \(K^k\)
for a subspace \(K\) of codimension \(d\le8\), fix
\(k-2\) arguments there. The resulting bilinear form would
vanish on \(K\times K\), hence have rank at most \(2d\)
by a basis adapted to \(K\). It must vanish everywhere.
Allow one more argument outside \(K\) and repeat by symmetry.
This would kill the entire top tensor. Thus every nonlinear
member preserves its degree on every such affine subspace.
Only the affine functions vanishing on one coset are lost,
so that each full restriction has rank \(251-d\).
The cosets have disjoint supports. Their joint space contains
the parent. For parities alone its intersection with the
parent consists exactly of affine functions of the selectors.
For parities and first moments the intersection consists of
all affine functions. This proves the table. It concerns
general binary tapes, not a promise of a sparse input.

### Rank after cancellation on actual starts

There is a separate obstruction using the true norm labels.
Fix slot zero in the first half at width 25. The admissible
class and slope law, TF25 wheel and ordinary extra bounds are
those of the [period sampler](prime_norm_half_lottery_period.md).
Put \(R_0=2^r,\ L=\lfloor h_0/(4R_0)\rfloor\) and take
\[
     a=u+R_0(2s+c),\quad 0\le u<R_0,\quad 0\le s<L,
                  \qquad c=0,1 .
\]
For a fixed cell let the entry at \((u,s)\) be the XOR of
the two actual counts in that cell at the two child starts.
These are coefficients of \(P_0+P_1\), before summing over
the remaining suffix. Under Dirichlet GRH, except on a
fraction below \(2^{-380}\) of legal \(C\), at each cut
there is a single branch and cell on which this binary
matrix has the following rank lower bound for every slope.

| \(r\) | Pairs of inert primes | Rank exceeds |
|---:|---:|---:|
| 6,790,000 | 62,000 | \(2^{61910}\) |
| 58,000,000 | 536,000 | \(2^{535910}\) |

To check the mass, \(M=2R_0L>h_0/3\) and all starts are
below \(h_0/2\). Use the [common interval estimate](prime_norm_half_lottery_relabel.md)
on \(0\le a<M\) at slot zero for each of these two lengths.
The prime probability exceeds \(2^{-23}\), since the lower
main term exceeds \(1.34\cdot10^{-7}\). The ordinary extra
rate is below \(2^{-38}\). Explicitly, normalized error over
classes for primes is below \(3\cdot2^{-321}\) in root mean
square. For labels \(pf^2,\ 2^{25}<f\le2^{128}\) it is
below \(3\cdot2^{-314}\) by the same division by \(f^2\).
The small-\(f\) main term is bounded by
\(p_+(H-34)/(2^{25}(H-290))\) with \(p_+\) as there, and
the two larger tails are below \(2^{-120}\) together at
these lengths. Charging \(2^{-40}\) per error and taking a
union over the two cuts is well inside the exception stated.
There are no slope-dependent interval choices.

For fixed \(u\), the two labels as \(s\) varies have
distinct offsets and common step \(2R_0q\). The unconditional
two-prime bound below gives joint density below
\(8.64\cdot10^{-12}\) since \(L>2^{50000000}\).
Consequently more than \(2^{-24}\) of the \((u,s)\)
have different global parities. Indeed each prime contributes
one, a double prime can remove two and each ordinary extra
can remove at most one. At each such entry **some** cell
has differing parities, even if a composite sibling has
representations spread across cells. There are at most
\(2(64n)^2=2^{63}\) branch and cell choices. Some fixed
cell has density above \(2^{-87}\). The chosen cell can
work for all slopes because at slot zero both the degree
and the signed representations are independent of slope,
and the common clip always includes them.

Apply the [orientation construction](prime_norm_prefix_rank.md)
in pairs. For each coordinate choose two different inert
primes \(p_c\in(2^{25},2^{27})\), using distinct primes
throughout. The cited conditional count supplies more than
1,500,000. A coordinate's row and column signatures are the
following two-component vectors, component \(c\) reduced
modulo \(p_c^2\):
\[
      X_c=B+C+qu,\qquad Y_c=p_c-qR_0(2s+c).
\]
Equality of the vectors gives valuation one for both labels
at their respective inert primes. Both are then absent
in every cell. Let \(P\) be the product of all prime squares
for the \(k\) coordinates. We have \(P<2^{108k}\) with
at least 94,000 spare bits on each axis at the stated cuts.
The signature of either axis determines its residue modulo
\(P\) because every multiplier is a unit. A given ordered
set of signatures thus has mass at most
\((1+2^{-100})^2/P^2\).

In each one-entry, at every coordinate the row and column
vectors differ. Group the one-entries by the unordered
pair at every coordinate. There are at most \(P^2/2^k\)
groups. Some group contains more than \(2^{k-90}\) different
orientations. Choose one entry from each such orientation.
Any two differ by a swap somewhere, forcing both cross
entries to zero. This is an identity minor over any field.
The same rank persists over the binary field after taking
all remaining Hasse moments, since Pascal substitution is
invertible on the finite interval. This excludes a small
common linear basis for the complete suffix functions.
No enumeration of this minor is needed for one query.

### Approximate selection with a shared continuation

This bound does not need GRH. Suppose a low-prefix procedure
maps \(R_0=2^r\) starts to \(m\) distinct states and uses
only that state and the suffix to propose one label. Fix
\(C,b\) and all coins. Use a common suffix \(t\) in
\(a=u+R_0t\), with at least \(2^l\) complete suffixes.
Allow the algorithm to select any address and then undo
the [relabeling](prime_norm_half_lottery_relabel.md) using
the actual prefix. Two prefixes sharing a state can give
at most \(n\) ordered pairs of proposed slots over all
suffixes. For natural slots these are \((i,i)\), and for
relabeled slots \(i'-i=(u-u')h^{-1}\bmod n\). Abstaining
is also allowed. The result also applies to any fixed
prefix-specific permutation of the output addresses.

For any such pair, the two labels have a common linear
step with exactly the TF25 prime support and difference
\(q d_0\), where \(0<|d_0|<nh<2^{120000000}\).
This uses \(\log_2 O>48000000\) from the
[wheel bounds](quadratic_line_radius_strip_grh.md).
Apply the [two-root Selberg square](quadratic_line_radius_strip_dense.md)
at \(Z_0=2^{\lfloor l/2\rfloor-100}\), omitting also the
primes dividing \(d_0\). Every other active prime has two
distinct forbidden residues. The inverse product over
omitted primes is at most
\[
        V_0<31\exp(4800000/2^{25})<36 .
\]
There are at most 4,800,000 extra primes since each exceeds
\(2^{25}\). The [square weights](prime_norm_sections_sieve.md)
have magnitude at most one. Grouping
\(\sum_{uv\le Z_0}1/(uv)\) by its active radical gives
\(V_0^2G_2\ge(\log Z_0)^2/2\), since the local factor
\((1-1/p)^{-2}-1\le2/(p-2)\). Counting incomplete periods
costs at most \(Z_0^2(1+\log Z_0)^2/2^l<2^{-150}\) at
the lengths below. Thus double success for two prefixes
in a shared state has probability at most
\[
 \Delta=n\left(2(36/\log Z_0)^2+2^{-150}\right).
\]

Within a state with \(k\) prefixes let \(Y\) count successes
at a uniform suffix. Then \(\mathbb E Y(Y-1)\le k(k-1)\Delta\).
Convexity gives \(\mathbb E Y\le1+(k-1)\sqrt\Delta\).
Sum over the states and bound the discarded last partial
suffix by \(2^{-l}\). The unconditional success upper bound
for this model is
\[
        \sqrt\Delta+(1-\sqrt\Delta)m/R_0+2^{-l}.
\]
Independent coins can be fixed globally and averaged, including
the conditional laws at different \(C,b\). For \(n=2^{25}\)
the following are necessary fractions of distinguishable
states for .50 success. The rounding includes the finite
start-word coupling charge.

| Suffix bits lower | Pair bound times \(n\) | Required \(m/R_0\) exceeds |
|---:|---:|---:|
| 2,000,000 | .181060 | .12966 |
| 48,575,119 | .000307 | .49108 |
| 50,000,000 | .000290 | .49134 |

The middle row also applies when the entire start is processed
before the uniform lift in \(C=C_0+2DWt\). There are exactly
\(q/(2DW)=2^{48575119}\) lifts. Use all \(h\) starts and
the same proof with suffix step \(2DW\). The denominator for
the state fraction is then \(h\). At 50 million suffix bits
one may take \(r=67522204\) since \(h>2^{117522205}\).
A dense table visiting a bit for each of the necessary states
is prohibitive. The logarithm of the state count is the
corresponding storage lower bound in **bits** for an implicit
streaming state. The argument does not prohibit retaining
the start, using unrestricted joint access or consulting
additional measurements that depend on both sides.

### Three groups out of four

Return to the actual prime selection problem. Write \(n=2^w\)
and choose \(g=2^d,\ R=2^e\) with \(gR\mid n\).
This construction uses the natural slot, without applying a
permutation dependent on \(a\). Split
\[
       i=x+g(y+Rs),\quad 0\le x<g,\quad 0\le y<R .
\]
For each \(y\) take an independent uniform \(c_y<g\) and
assign the slot to group \(j=x\mathbin{\rm xor}c_y\).
Its address within that group is \(v=y+Rs\).
Each group contains exactly \(n/g\) slots.
Choose the credited groups \(0,\ldots,k-1\) in advance.

* Read the binary count parities of the first \(k-1\) groups.
  Choose the first odd one or default to group \(k-1\).
* Read the XOR of the \(w-d\) address bits of that group.
  Reconstruct the proposed slot as
  \(gv+(j\mathbin{\rm xor}c_{v\bmod R})\). A single answer
  can contain all \(k\) address XORs with the same first
  \(k-1\) parities.

A mark here is the parity of all representations of a label.
Every contribution to one label gets the **same** group and
address, so pair cancellation is exact before or after tagging.
Credit success only if the selected group is a singleton prime
and there are no ordinary extra marks. Any other decoded slot
must also pass the deterministic proof before it is accepted.
In particular a blank default group can lead to a failed proposal.
This is included in the one-primary budget.

Condition initially on \(z\) prime slots with distinct \(y\)'s.
Their groups are independent uniform. The probability of
the first odd credited group containing exactly one prime is
\[
 F_{g,k}(z)=\frac{z}{g^z}\sum_{j=0}^{k-1}2^{-j}
   \sum_{a=0}^j {j\choose a}(g-1-2a)^{z-1},\qquad z>0 .
\]
Designate that singleton, require each other prime to avoid
its group and average the sign filters for the \(j\) preceding
even counts. Put \(F_{g,k}(0)=0\). For the full list another
calculation distributes \(z-1\) balls among \(g-1\) boxes.
Each placement with \(o\) odd boxes contributes \(1/(o+1)\)
when the designated singleton is given a random position in
the order. The counts move \(o\) up or down with multiplicities
\(g-1-o,o\). The [replay](prime_norm_half_lottery_children.py)
also independently counts even occupancies of the first
\(j\) boxes for truncated lists.

Use the [one-period moments](prime_norm_half_lottery_period.md)
under Dirichlet GRH. Let \(\mu_0\) lower-bound the expected
number of primes, \(\nu_0=n(n-1)P_2\) upper-bound its
second factorial moment, and \(P_2\) upper-bound each
ordered pair. They are applied to the original unconditioned
draw. For \(A,B\ge0\), use
\[
        Az-Bz(z-1)\le F_{g,k}(z),\qquad A\le32B .
\]
It suffices to check \(1\le z\le32\). Maximizing
\(A\mu_0-B\nu_0\) requires only the vertices of these
inequalities. To allow repeated \(y\) unconditionally subtract
\(P_2 n(n/R-1)/2\), the expected upper count of such pairs.
Subtract the ordinary mark, distance, input and execution
debits as before. This uses independence of the extra random
shifts alone. No actual prime flags are assumed independent.

The registered \(w=25,\ g=k=4,\ R=256\) test gave
\(A=1281/4096,\ B=171/4096\), tight at four and six,
a .03950942 collision debit or less and **.52058608**
after charges. It needs 26 adaptive or 95 joint bits.
The shortest passing full-group case used \(w=24,\ g=k=4\)
and \(R=64\), with 25 or 91 bits and floor .53851158.

Among the 42 passing choices of \((w,g,k)\) after truncation,
the minimum adaptive and joint sizes were 24 and 68 bits.
They coincide at \((24,4,3)\) and \((25,8,3)\). At width
24 the polynomial
\[
                 f(z)=z(32-5z)/64
\]
is tight at three and four. The crude repeat debit already
gives .51211702 at \(R=64\). Only two credited groups out
of four top out below .457142 with this minorant optimization
even when repeats are free.

It would be invalid to assume random assignment on three
fixed disjoint groups. For example set \(s=2^{22}\),
\(p=\mu_0/4,\ u=s(s-1)P_2\) with width-24 constants.
A joint law on these groups has all three singletons with
probability \(p-u\), a double in one group and nothing in
the others with probability \(u/2\) per group, and is blank
otherwise. Within a group sample positions uniformly without
replacement. This attains the prescribed marginal lower
probability and within-group pair upper, while cross pairs
have probability \((p-u)/s^2\le P_2\). Its gross success
is only .24613024 or less. This is an adverse law for these
moment constraints alone. The symmetric bound
\(\sum_{j<3}z_j(2-z_j)/3\) gives the matching gross lower.
A group with at least three marks contributes at most
\(-3\), offsetting the two other groups even if both are
singletons.

### Only four random bytes

For \(w=24,\ g=4,\ k=3\), let \(U\) count unordered
prime pairs with the same \(x,y\), and \(V\) those sharing
\(y\) but with different \(x\). Conditional on the actual
prime positions the credited success probability is at least
\[
                  f(z)-11U/16-V/8 .                           \tag{1}
\]
Here we count the singleton event on primes and separately
debit any extra marks later. The check is finite. At \(z\ge7\)
the right side is nonpositive. At smaller counts partition
the marks into blocks by \(y\), keeping multiplicity of each
\(x\) inside the block. Sort each block and replace it by the
lexicographically least of its four common XOR shifts. Sort
the blocks. These operations preserve the law and both pair
counts, including patterns with repeated \(x\). For each
canonical pattern count the four shifts independently per
block, scoring one exactly when the first odd count among
the first three equals one. The integer checks of (1) cover
280 patterns over 21,100 assignments and use a second
occupancy count for the singleton blocks.

The separate coefficients are forced. Two primes with the
same \(x,y\) have zero chance and \(f(2)=11/16\).
Two blocks each with \(x=0,1\) have two identical or two
disjoint occupied pairs with equal probability. They give
\(V=2\), \(f(4)=3/4\), and success \(1/2\).
A prime-researcher independently checked the pattern
calculation and supplied the following optimum test.
Write
\[
       u=P_2 n(n/(4R)-1)/2,\qquad v=P_2 n(3n/(4R))/2 .
\]
For any quadratic minorant \(Az-Bz(z-1)\) with penalties
\(C U+D V\), the two patterns force
\(C\ge2A-2B,\ D\ge2A-6B-1/4\). Substitution bounds the
gross objective by
\[
 A(\mu_0-2u-2v)-B(\nu_0-2u-6v)+v/4 .
\]
For the tested \(R\ge16\) the second parenthesis divided
by the first lies between two and three. Therefore the
two independent-assignment constraints at three and four
give the supporting vertex. Formula (1) attains it.

| \(R\) | Slot period | Random bytes | Conditional floor before a hit cap |
|---:|---:|---:|---:|
| 8 | 32 | 2 | .46766855 |
| 16 | 64 | 4 | .50964762 |
| 32 | 128 | 8 | .53063715 |
| 64 | 256 | 16 | .54113192 |
| 256 | 1024 | 64 | .54900300 |

For one further bit of compression, emit only 21 of the 22
address bits in the third group and fill the last bit with
an independent fair coin. Conditional on distinct \(y\)'s
the score is \((F_{4,2}+F_{4,3})/2\). With
\(A=97/256,\ B=35/512\), charging every repeat at \(R=1024\)
gives **.50191504** for 67 joint bits. Two guessed bits
gave .47829387 with the optimized quadratic. The coin must
be independent of the masks and input. The 68-bit version
has more slack and the shorter period.

### Exact application to the circular product

In the [ordinary circle](prime_norm_half_lottery_period.md)
write \(\rho=X_0^{-F}\) for the inverse slot translation,
where \(X_0^{4nF}=1\) here is the original degree variable.
The two signed unary sums multiplied and shifted by \(X_0^{-E}\)
give a tape \(P\). A scalar mask \(M\) asks for
\([X_0^0]P M(\rho)\). Put
\[
 L=gR,\qquad 2^b=n/L,\qquad
 D_j=\sum_{y<R}\rho^{gy+(j\mathbin{\rm xor}c_y)},\qquad
 G_b=\prod_{\ell<b}(1+\rho^{L2^\ell}) .
\]
Here \(b\) in the circuit is a bit count, independent of
the earlier slope notation. Group \(j\)'s parity uses \(D_jG_b\).
For the low \(e\) address bits restrict \(D_j\) to those
\(y\)'s with the chosen bit set. For the high \(b\) address
bits replace the corresponding factor of \(G_b\) by
\(\rho^{L2^\ell}\). Each original slot appears once at the
correct inverse shift, with precisely its tag.

For all the high masks at once, double the unweighted block
one bit at a time. At step \(\ell\), shift each of its
\(\ell\) previous bit tapes and the unweighted tape by
\(L2^\ell\) slots. Add each shift back to the old tape,
and also keep the unweighted shift as the new high bit.
This takes \(b(b+1)/2\) shifts and as many XORs on full
tapes, shared by all groups. At \(R=16\) it uses **171**
shifts, followed by at most \(3R(1+b)=912\) coefficient
accesses on the resulting tapes to form the joint word.
The earlier full 24-bit field tag used 240 shifts and 792
subset terms. For an adaptive calculation the first two
parities need only 18 shifts and 32 coefficient accesses.
If the second calculation restarts from scratch it needs
171 shifts and at most 304 accesses. Actual tape arithmetic
at these lengths is prohibitive. A short formula for the
mask gives no corresponding price for constructing \(P\)
or even one of the shifted sums.

The common Taylor order at \(\rho=1\) is at least
\(n/2-L+1\) for the joint answer, compared with
\(2^{21}-1\) for the previous 24-bit code. Indeed \(G_b\)
has order \(n-L\), each \(D_j\) has even weight, and the
largest removed factor has order \(n/2\). Low address masks
keep the complete \(G_b\). The first two parity queries
alone have order at least \(n-L+1\). Both bounds are attained
if an odd number of shifts have their low bit set, since
then \(D'_j(1)=1\) for every \(j\). These orders multiply by
\(4N\) in the dyadic Taylor variable of the original circle.
The grouped scheme does not assume that the physical tape
is sparse in the remaining orders.

### Cost and status

Use the same labels, proof depth, intervals and sieve history
as the [ordinary sampler](prime_norm_half_lottery_period.md).
At every fixed slope and accepted residue modulo \(2DW\)
there are more than \(2^{166096420+884}\) proof-eligible prime
anchors per slot under Dirichlet GRH. No prior exclusions
are assumed. Keep the ordinary extra and distance charges,
the finite sampling and proposal caps and .002002 execution
loss. At width 24 the 68-bit plan reads three of four groups
covering 12,582,912 of 16,777,216 slots. All original slots
are charged for preparation even when omitted.

Use a 365-day year, 75 reserve days and 10,800 setup seconds.
Allow 2,411–12,049 seconds for the original capped input of
6,253,088,477 bytes and one more second for the tiny mask
and optional coin. Charge the [trace-three proof and signed
replay](prime_cube_compact.md) each 546,864,323 squares at
.0066899224 T4 seconds and 761,535,842 linear actions at
0–.001 seconds, along with .001 seconds per slot, answer bit
and visit. The following uses the full parent envelope for
each pass or bit, at \(R=16\) for the first four rows.

| Answer | Visits | Remaining seconds |
|---|---:|---:|
| 24 adaptive bits, two passes | 33,554,432 | 16,142,786–17,675,496 |
| 24 adaptive bits, per bit | 402,653,184 | 15,773,688–17,306,397 |
| 68 joint bits, one pass | 16,777,216 | 16,159,564–17,692,273 |
| 68 joint bits, per bit | 1,140,850,688 | 15,035,490–16,568,200 |
| 67 joint bits, per bit, \(R=1024\) | 1,124,073,472 | 15,052,267–16,584,977 |

Counting only contributing positions for the 68-bit plan
leaves 16,163,758–17,696,468 seconds packed or
15,891,128–17,423,838 seconds per bit. These prices still
charge all preparation. As a separate test, assume delivery
of the in-range representations at .005 seconds per event,
with one packed contributing pass and cap \(2^{29}\).
The [annulus mean](prime_norm_half_lottery_period.md) costs
at most \(2^{24}/2^{29}=1/32\) by Markov. The net floor at
\(R=64\) is .50988192 and at \(R=256\) it is .51775300.
Both leave **13,479,403–15,012,113 seconds**. Alternatively,
counting all raw matches on the [common clip](prime_norm_half_lottery_relabel.md),
use only the \(3.22287n\) mean bound and cap \(2^{31}\).
At \(R=64\) this gives .51595325 with 5,426,340–6,959,049
seconds remaining. These alternatives require finding all
events or certifying overflow, covering unsuccessful work,
constructing and testing proposals, access, transformations,
decoding and retries within the residual budget. No such
cost has been demonstrated. The [direct calendar](prime_near_precision.md)
remains 139,017–159,354 years at 50% on one M4 thread and
one T4 at pilot prices with independent final survivors.

### Reproduction

Use the [arithmetic replay](prime_norm_half_lottery_children.py)
with the [offline single-thread environment](prime_norm_half_mix.md).
The independent prime-researchers checked the derivative,
polar forms, two-root bound, shortened group score and
collision correction. Controls are exact integer or rational
computations on miniature or symbolic inputs.

* All 44 panels, 4,416 exact slots, 176 independent positive
  counts, 101,492 node checks and 87,796 rank comparisons
  passed. Dropping the lift changed 50,253 child parities
  and omitting the slot shift changed 29,349.
* Each grid contained 4,095 occurrences before cancellation.
  At grids 2, 4, 8, 16 and \(64n\), respectively, the retained
  slot/start/cell/branch entries were 3,147, 3,803, 3,961,
  4,025 and 4,095. There were 911, 711, 434, 242 and 3
  even parents with two odd children. Across depths 14,558,
  18,902, 20,638, 21,527 and 22,387 nodes had unequal
  continuation words. Peak actual ranks were 4, 4, 3, 3, 2.
  These ranks concern the miniature inputs only.
* Evaluating on the 15,276 weight-through-four address vectors
  gave ranks 251 down through 243 on the nine restrictions.
  A 130-address kernel word had an odd count in the class
  three modulo four. For the small paired signature test the
  rows 31 and 187 and columns 11 and 224 gave an identity
  minor. A single inert condition left a nonzero cross.
  All 69,904 success-array checks passed.
* The exact grouping test enumerated 195,242 assignments,
  with 152 truncated-list checks. There were 2,508 factored
  mask comparisons, 216 singleton decodes, 198 errors without
  the inverse, 1,012 even nonempty cases, and 630 high and 828
  low Taylor order checks. Repeating \(x,y\) on two different
  high positions forced total parity cancellation in their
  group in the adverse control.
* Five low-priority M4 runs used **5.51 CPU seconds**, 7.04
  summed wall and 59,129,856 bytes peak RSS. The additional
  independent inline combinatorial check had no Mac timing.
  No GPU, cloud or target-size prime tests.
