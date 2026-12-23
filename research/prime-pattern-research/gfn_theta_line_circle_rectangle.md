# The prime bit in a rectangle of projected integers

## Protocol before the parent replay · December 21, 2026

Try replacing the entire [Farey assignment](gfn_theta_line_circle_unit.md)
by a primitive lattice count in the projected coordinates.
For an odd nonsquare \(N=1\bmod8\) without proper powers,
choose \(U=\lfloor B\sqrt N\rfloor<N\),
\(V=\lfloor N/(U+1)\rfloor\). Search
\(1\le u\le U,\ 0\le v\le V\) with
\(2u^2-v^2=\Delta N\). Expect a single sign of v
to suffice. Count primitive integer points after checking
every hit for a nonunit u. Correct duplicate occurrences
of opposite root classes by a determinant equation.
Use the [old shortest-ray idea](prime_norm_fan_batch.md#unique-assignment-to-a-short-direction)
with the integer rectangle tailored to this norm.
The output needed here is the prime indicator on every
rank, including repeated factors.

Predict that every primitive lattice ray needed in
the proof has no inert prime divisor of \(\Delta\), and
\(4\nmid\Delta\). Test this through all small primes on
exhaustive cases. Nonunit detection must occur before
removing common content. A separate preliminary review
saw false positives without that step at 2,009 and
3,577. Retain those examples and test every admissible
level through 8,192, with unseen larger levels and
\(B=7,11\) for transfer. Compare a direct rectangle
and quadratic congruence, full discriminant scan, exact
root count, one-sided determinant flags and independent
primality by division. Include empty rectangles,
opposite signs, a multiple of a nonunit at the boundary,
imprimitive integer points, squares and higher powers
as out-of-scope controls. Try dropping the determinant,
retaining both owners, swapping the order of the gcd
tests, ignoring nonunits and using a smaller rectangle.
Reject the prime rule on any false positive or negative
in scope. Price setup, empty scans, rejected projections,
all checks and independent replay on the 112M-shift
progression. Give no credit for physical time on
exponential indexed tables.

Test \(B=2^{54580587}\) with the [larger projected
wheel](gfn_theta_line_circle_auxiliary.md), use the
same 291,000 auxiliary primes and count every projected
interval. Recalculate the full-mask success model
without the possible nonsquarefree false positives.
Check the actual power exclusion and complete
progression supply. No production candidates,
GPU, cloud or training. Aim for one low-priority
M4 CPU second, separate from independent audit.

### Extension before the second pricing check

The full rectangle and grouped controls passed after
two corrections to assertions about vetoed ranks.
Shrink the reference width, sieve the four low
classes directly and bound the retained mass on each
progression by a second large sieve excluding the
primes of M. Use the original factor three for
the expected count in a closed interval. Test
\(b=54580581,\ \omega(Q)=291000\) and
\(b=54580487,\ \omega(Q)=291282\). Require
a total below \(.00014nB^2\) including a separate
hit contribution. Check the latter setting also
with \(b\) one less, using an upper bound for each
rank's square root, before committing to the price.
Compare to the original bound with every discriminant
charged and to omitting the inert-prime loss in the
conditional estimate. Check low-class progressions
with steps \(8M,16M\) and the off-by-one end cases
against the earlier implementation, also on moduli
containing the inert prime three. Check the changes
on small grids without fitting the thresholds there.

### Final prefix check before measuring the products

A separate 16-band quotient-count calculation puts
\(\log_2 Q\) between 7,351,177 and 7,355,235
at 292,905 primes. The sparse lists become expensive
near this point. Try a certified binary product of
the actual prime prefix with outward rounding to 96
bits. Enumerate only the additional odd primes in
\((2^{25},39000000]\) by a segmented sieve. Test the
rounding against exact products on the first 512
primes, the independently bracketed prefix and the
quotient count. Among multiples of three from 292,905
through 293,073 take the last that leaves at least
128 bits of slack for list records relative to
\(B^2\), at the smaller end of each pair of b
values above. Require the same setup and tail margins.
Charge the exploratory check separately. The bound
concerns a fixed scan, with no empirical input
about the candidates.

## Counting the conjugate pairs directly

Take the [same progression of starts](gfn_theta_line_circle_cofactor.md#a-longer-interval-of-starts)
with \(n=2^{23},\ s=112000000,\ Y=2^{25}\),
\(P=\prod_{5\le p\le Y}p\) over primes and
\(H=2^sPw\). Choose w uniformly from the
\(W>2^{171700000}\) consecutive step-six odd starts
giving \(H=1\bmod3\) and
\(2^{332192808}\le H<2^{332192808}(1+2^{-26})\).
The ranks \(N_i=1+H(1+3i),\ 0\le i<n\), give
nW distinct integers of at least 100 million digits.
Every coefficient is below Y and every prime divisor
of each rank exceeds Y. Use zero prior exclusions.
The residue two modulo three excludes squares. If
\(N_i=a^e\) for odd \(e\ge3\), then
\((a^e-1)/(a-1)\) is odd, so \(a=1\bmod 2^s\).
This contradicts \(1<a<2^s\), since \(N_i<2^{3s}\).

Fix one rank N and an integer \(1\le B<\sqrt N\).
Use
\[
 U=\lfloor B\sqrt N\rfloor,\qquad
 V=\lfloor N/(U+1)\rfloor,\qquad D=2B^2.
\]
Here \(UV<N<(U+1)(V+1),\ V^2<N,\ U<N\).
For \(1\le u\le U,\ 0\le v\le V\) every
integer quotient \(\Delta=(2u^2-v^2)/N\) is positive
and at most D. Indeed the numerator exceeds \(-N\)
and cannot vanish. For each retained \(\Delta\) scan
just the integers in
\[
 1+\left\lfloor\sqrt{(\Delta N-1)/2}\right\rfloor
 \ \le u\le\
 \min\left(U,\left\lfloor\sqrt{(\Delta N+V^2)/2}\right\rfloor\right).
\]
Require \(2u^2-\Delta N\) to be a square and take
its nonnegative square root v. The following rules
use one parity bit and one veto bit per rank.

1. On any hit with \(\gcd(u,N)>1\), veto that rank.
   It is composite since \(u<N\). This overrides all
   earlier and later contributions.
2. Otherwise discard the hit if \(\gcd(u,v)>1\).
   A unit hit always has \(v>0\).
3. Seek a positive partner \(u'\le U,\ v'\le V\)
   such that \(v u'+u v'=N\). Toggle the parity
   if the partner is absent or \(u<u'\).
4. Return one exactly for odd parity without a veto.

For step 3 solve \(u'=N v^{-1}\bmod u\), using
the sole class at \(u=1\). Take its first positive
integer at least \(\lceil(N-uV)/v\rceil\). Check
\(u'\le U\) and \(v'=(N-vu')/u>0\).
This single test suffices since the height decreases.
The partner can never tie in u. A tie would imply
\(u\mid N\), hence \(u=1\) and \(N\le2V\), impossible.

### Why the sieve preserves every needed ray

For each square root r of two modulo N take the
index-N lattice \(v=r u\bmod N\). Among the
\((U+1)(V+1)>N\) points with both coordinates
nonnegative through the bounds, two have the same
residue of \(v-r u\). Their difference belongs to
the lattice and has both coordinates nonzero since
r is a unit and the bounds are below N. Take the
first lattice point on that ray and change signs
to make both coordinates positive. This can exchange
r and \(-r\). Thus every conjugate pair supplies a
positive point primitive in its own lattice.

Each such point survives the [discriminant sieve](gfn_theta_line_circle_discriminants.md#which-discriminants-to-generate).
Write \(\chi=\chi_8=(2/\cdot)\) on odd arguments.
Every prime of N is split, meaning \(\chi(p)=1\),
whenever r exists. An inert prime dividing
\(\Delta\) would force both u and v divisible by
that prime, and division would preserve the lattice
because that prime is coprime to N. Likewise
\(4\mid\Delta\) forces u and v even, so division
by two preserves the lattice. Both contradict
primitivity there. Consequently every required
\(\Delta\) is in \(1,7\bmod8\) or \(2,14\bmod16\)
and has no inert prime divisor at any depth.

On a rank with no veto, each of these lattice points
has unit u. A common prime of u and v would then
allow division in the lattice. Hence the point is
ordinary primitive too. Conversely a primitive unit
hit supplies the unique root \(r=v/u\bmod N\).
In a single positive quadrant two points of a fixed
root have determinant divisible by N with magnitude
at most \(UV<N\), so they are on the same ray.
There is at most one primitive point there per root.

Two positive representatives of opposite roots have
\(v u'+u v'\) divisible by N and strictly between zero
and \(2N\), hence equal to N. Conversely at a unit hit,
the determinant equation in step 3 puts the partner
on the opposite root lattice. The partner must be
primitive in that lattice since division there would
give a positive determinant strictly below N divisible
by N. Thus it survives the sieve and on a nonvetoed
rank it too is ordinary primitive. On vetoed ranks
ordinary content can exceed one, even for this partner.
The rule counts each conjugate pair exactly once on
every nonvetoed rank.

An odd inert factor gives zero roots. Otherwise the
two simple roots at each distinct odd prime lift
uniquely at all higher powers by the invertible
derivative. CRT gives \(2^{\omega(N)}\) roots.
Conjugation has no fixed root, so the number of
pairs is odd precisely for a single split prime
power. The supply excludes proper powers and each
prime in it is one modulo eight. The rule is an
exact prime indicator, including on nonsquarefree
inputs. It needs neither a signed output nor the
[recovery of an angular owner](gfn_theta_line_circle_recover.md).

## An upper bound on the full traversal

Use the shared [discriminant stream and chunks](gfn_theta_line_circle_discriminants.md#sharing-the-sieve-across-every-rank).
Take \(B=2^{54579918},\ T=2^{53400000}\) and
Q the product of the first 292,986 primes above Y.
The [checker](gfn_theta_line_circle_rectangle.py)
sieves only the new odd segment. After multiplying
both bounds by a prime, shift the two integers right
by a common amount, rounding the lower one down and
the upper one up, keeping the total shift separately.
This retains a rigorous bracket by induction. The
result for \(M=PQ,\ K=\omega(M)\) is
\[
 7355253<\log_2 Q<7355254,\qquad
 55758169<\log_2 M<55758173,\qquad K=2356673.
\]
At each \(1\le d\le M\) go directly to the four
progressions \(\Delta=d\bmod M\) in the required
low classes. Their steps are \(8M,8M,16M,16M\).
For inert primes in M discard the group if they
divide d. For other inert primes through T strike
one residue of the progression index. Use the
result across all n ranks before advancing d.

The [global large sieve](gfn_theta_line_circle_discriminants.md#from-the-harmonic-sum-to-a-count)
still gives fewer than \(.000126B^2\) survivors.
For setup, these four low classes contain \(3D/8\)
integers in total. Each odd prime p strikes at most
\(3D/(8p)+4\) across all groups, by counting on
the four original low classes before separating d.
With two visits for initialization and scanning and
\(\sum_{p\le T}1/p<48\), this costs at most
\(50\cdot3D/8+4T\) indexed items. Include the primes,
group setups and \(4MT\) progression setups, where
\(\log_2(MT)<109158173\). The shared charge is below
\(40B^2\). Even the unsplit list at one d has length
at most \(D/M+1<2^{53483308}\).

For each d and rank generate the \(L_d\) distinct
residues \(u\bmod M\) with \(2u^2-dN\) square modulo M,
including zero as a square. Stream sorted chunks of
capacity \(C=2^{54566300}\), testing every retained
interval against each chunk. Full periods can be
charged to their outputs. The [local product calculation](gfn_theta_line_circle_discriminants.md#the-projected-lists-and-their-repeats)
includes ranks singular on Q. At this size
\(\exp(2\cdot292986/Y)<1.02\), so
\[
 \mathbb E\sum_d L_d<10M^2 2^{-K}<2^{2b-159},
 \qquad b=\log_2 B.
\]
The repeat count at a rank is at most
\((D/M+1)\sum_d L_d/C\). Group headers, CRT records,
all repeats, prime-local tables, input and bitmap
preparation together fit below \(2^{-100}nB^2\)
in expectation in this accounting. Memory is
\(O(C)\) indexed words plus polynomial workspace
and two 1 MiB bitmaps. Sorting, search, square roots,
the two gcds and the determinant test each use at most
polynomial bit work per indexed item.

### Bounding the retained mass within each group

For a fixed d, let \(A_d(Z)\) count surviving
\(\Delta\le Z\) there. Put \(T'=2^{26000000}\)
and \(Z_0=2^{108000000}\).
The [smoothed inert harmonic sum](gfn_theta_line_circle_discriminants.md#smoothing-the-convolution)
gives \(I(T')>4150\). Remove the primes in M from
that harmonic sum. Splitting each integer into its
M-supported part and its coprime part shows the
remaining sum is at least \(I(T')/J_M\), where
\[
 J_M=\prod_{\substack{p\mid M\\\chi(p)=-1}}(1-1/p)^{-1}.
\]
This loss matters because a prime dividing M cannot
strike one class of indices along the progression.

The [finite axial product and character estimate](gfn_theta_line_circle_edges.md#after-subtracting-adjacent-values)
give \(\prod_{p\mid P}(1+1/p)<9.382\) and
\(\prod_{p\mid P}(1-\chi(p)/p)<3/(4\cdot.623)<1.205\),
using \(L(1,\chi)>.623\) and the mean below one.
Multiply the factors of \(\prod_P(1-1/p)^{-1}\)
by the character product. Split primes cancel and
inert primes need one more \((1-1/p^2)^{-1}\)
to give the square of the desired factor.
Since \(\prod_{p\ge5}(1-1/p^2)^{-1}=2\zeta(2)/3<1.10\)
and \(\prod_Q(1-1/p)^{-1}\le\exp(292986/(Y-1))<1.01\),
\[
 J_M^2<9.382\cdot1.10^2\cdot1.205\cdot1.01^2<3.75^2.
\]
The restricted harmonic sum exceeds 1,106. Applying
the same additive large sieve to the four progressions
at this d with primes outside M through \(T'\) yields
for \(Z\ge Z_0\)
\[
 A_d(Z)\le\frac{3Z/(8M)+4T'^2}{1106}
        <\alpha Z/M,\qquad \alpha=.00034 .
\]
Indeed each nonempty length minus one is at most
Z divided by its step, and \(4MT'^2/Z_0<2^{-100}\).
This reuses a subset of primes already imposed.

Bound the prefix through \(Z_0\) by all integers
in the class. Apply partial summation to the tail,
dropping the negative boundary term. This gives
\[
 \sum_{\Delta\ \mathrm{kept\ at}\ d}\frac1{\sqrt\Delta}
 \le d^{-1/2}+\frac{2\sqrt{Z_0}}M
                  +\frac{2\alpha\sqrt D}M .
\]

### Returns and exact decisions

For \(k_i=1+3i\) put \(X=2^{166096418}\) and
\(X_i=2^{166096404}(1+2^{-25})\sqrt{k_i}\).
We have \(\sqrt{N_i}<X_i\) and
\(\sum X_i/n<.205X\) by bounding the increasing
sum of \(\sqrt{1+3i}\) by the integral on \([0,n]\).
Since \(V<\sqrt{N_i}/B\), the entire real interval
above lies within a distance
\[
 w_{\Delta,i}=\frac{X_i}{2\sqrt{2\Delta}B^2}
 \quad\text{above}\quad \sqrt{\Delta N_i/2}
\]
by rationalizing the two square roots. These larger
analysis intervals also cover equality at an endpoint.

Condition on w modulo Q as in the
[short-interval proof](gfn_theta_line_circle_auxiliary.md#the-short-intervals-depend-on-the-new-residues).
The conditional length exceeds \(2^{164344745}\).
For the phase \(\sqrt{\Delta N_i/2}/M\), the same
minimum second derivative bounds \(2^{-218700000}\)
and \(2^{-163900000}\) hold throughout. With cutoff
\(2^{54000000}\) the conditional error per allowed
residue stays below \(2^{-53900000}\), and
\(w_{\Delta,i}\ge2^{166096404}/(4B^3)>M2^{-53900000}\).
Thus the conditional mean is at most
\(3w_{\Delta,i}L_d/M\). The calculation allows all
ranks to share their start.

Use \(L_d/M\le1\) on the first term of the weighted
sum and the mean list size on the rest. The expected
number of returned integers at rank i is below
\[
 \frac{3X_i}{2\sqrt2 B^2}
 \left[2\sqrt M+20\left(\sqrt{Z_0}+\alpha\sqrt D\right)2^{-K}\right]
 < .01021\, X_i 2^{-K}/B.
\]
The leading coefficient is \(30\alpha=.0102\).
The other terms fit in the difference since both
\(\sqrt M\,2^K\) and \(\sqrt{Z_0}\) are less than
\(2^{-1000}B\). Charging every discriminant without
the within-group bound would give 30 in place of
.0102, failing this price test.

Charge a square test for every return and one extra
record even if every return produces a nonnegative v.
Since \(166096418-3b-K=-9\), the full expected count is
at most
\[
 nB^2\left(.000126+\frac{40}{2^{23}}+2^{-100}
                     +\frac{2\cdot.205\cdot.01021}{512}\right)
 <.00014 nB^2 < 2^{109159847}.
\]
The [earlier direction traversal](gfn_theta_line_circle_discriminants.md#price-and-scope)
pays over \(.30 n\,2^{2\cdot54580611}\) fraction
requests for the same panel. Its count divided by
this new ceiling exceeds \(2^{1397}\). The old
traversal also provides signed counts, while the
rectangle returns just the prime bits. The ratio
compares indexed items needed to answer the search
question, with different arithmetic per item. The
outer loop alone has over \(2^{55758169}\) groups.

## Controls and campaign price

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_line_circle_rectangle.py
~~~

The [replay](gfn_theta_line_circle_rectangle.py)
checked 1,532 boxes through 4,096 at orders 1, 2
and 4 and 1,024 further boxes through 8,192 at
orders 7 and 11. It found 2,000 filtered hits and
335 vetoed boxes with 519 positive partner lookups
that succeeded. All 2,436 in-scope outputs agreed
with trial division. Keep the 120 proper-power cases
outside the theorem. Omitting the veto or applying
it after ordinary content removal made seven errors
each, omitting the determinant correction made 222,
and reducing the vertical bound by one lost all
points on 17 prime cases. The first two runs assumed
ordinary primitivity for every opposite partner and
a unit representative for every root class. These
oracle assertions failed respectively on 31 partner
occurrences and 15 classes in the corrected run.
Both failures were confined to vetoed ranks. An
independent implementation checked 1,919 boxes and
found four false positives without the veto, including
2,009 and 3,577, and 201 errors without pairing.

On 24 grouped levels including nine nonunits,
4,971 chunk queries included 4,299 empty intervals,
75 returns and 45 exact hits. The four narrow
progressions matched the original wide scan on
1,461 groups, with 599 empty groups, 12,259 retained
integers and 18 included right endpoints. The odd
segment gave 312,713 primes by both counts. A
separate 16-band computation bounded each band's
logarithm by the bit lengths of the endpoints
raised to 4,096, using quotient counts on
\(Y+340000j,\ 0\le j\le16\). Both independently
bracketed products agreed with the tighter 96-bit
calculation. The last accepted three-prime increment
left 159 bits of slack, the next left ten.

Final single-thread M4 run .47 CPU / .56 wall
seconds. Including pilots and extensions 1.77 CPU /
2.24 wall seconds, peak 27,607,040 bytes. The
independent rectangle and sieve review used .28 CPU /
.33 wall seconds and the pricing and band checks
.54 CPU / .64 elapsed. No GPU, cloud, production
primality tests or training.

An exact full bitmap removes the earlier
nonsquarefree false-mark allowance. Under the
[conditional rate model](gfn_theta_line_circle_cofactor.md)
with independent terminal events at fresh starts,
the nominal / .99 expected prime masses are
1.119114209560 / 1.107923067465. Using
\(1-e^{-\mathrm{mass}}\) and subtracting .0040042001
for execution, \(1.2^2/(Y-1)\) for local dependence
and \(2^{-127}\) for sampling gives conditional net
.669426818797 / .665751612888, **if** the entire
reader finishes within budget. These are modeled
probabilities. A winner still needs its own
[base-three proof with the discriminator](gfn_theta_line_linear.md#certificate)
and independent reconstruction and replay.

The [budget](gfn_theta_line_circle_half.md#cost-and-validation)
allows 10,295,930.931 seconds for all acquisition
and overruns after 75 days of generation and reserves
and 7,390,834.534344016 modeled seconds each for
proof and replay. This traversal is infeasible.
Same-panel direct costs are 1,231,257.695553 /
1,243,694.493227 T4-years at the common success
floor. Keep the [matched campaign projection](gfn_wave_dispatch.md#repricing-on-the-same-valuations)
of 112,704.968230 / 113,828.111210 T4-years for
.50008825 / .50008846 success including proof.
Measured campaign saving 0%, 1.0000×. Next bound
the best cost attainable by varying both B and
the auxiliary prefix and by skipping empty groups.
