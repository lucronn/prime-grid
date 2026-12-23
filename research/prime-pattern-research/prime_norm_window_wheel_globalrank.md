# Ranking across all panels on a shifted wheel

## Protocol · December 20, 2026

Can ranking the whole 9,834,280-position draw escape
the [one-panel restrictions](prime_norm_window_wheel_targetvariation.md)?
At fixed slope use each panel's relative offset in the
cyclic progression with step \(M=2^{221459963}\).
Keep all 20 wheel constraints. Test three claims.

1. At fixed offsets the entire set of labels should be
   piecewise affine in any one reference label with
   at most one wrap per position. The offset law must
   be tilted by the simultaneous wheel density. For each
   wheel prime let \(v_p\) count distinct forbidden
   values including zero and use
   \(u_p=(p-v_p)/(p-1)\). Predict cancellation of
   \(\prod u_p\) in the Selberg main term by grouping
   products of the old denominator weights and extra
   wheel weights \(u_p^{-1}-1\) according to their lcm.
   Include impossible offsets and coincident roots.
2. At \(0\le k\le6900000\) in the shortened
   [sector law](prime_norm_window_wheel_sectorcost.md)
   test the angular \(1/292\) and scalar \(1/14\)
   thresholds unconditionally for the entire draw.
   Use \(Z=2^{3005000}\) for signed sites and
   \(Z_1=2^{62857000}\) for whole positions. Retain
   the full variation bound \(28K2^{245000-a}\) with
   \(D_0=8\cdot2^a\). Allow selection by global score
   rank, deterministic ties and all wraps. Require a
   proof that averaging over offsets covers the
   potentially very small joint wheel density.
3. For the original band \(k=0\), condition instead on
   the offsets, slope, reference wheel residue and up
   to \(s\) more low bits beyond the original step
   \(B=2^{110730963}\). At fixed such data allow up
   to \(2^{6900000-s}\) selected runs as the remaining
   reference index varies. Apply the [two-endpoint
   Dirichlet GRH bound](quadratic_line_radius_strip_grh.md)
   to each selected interval. Seek a two-sided
   comparison to the mean yield of uniform selection
   within 1 part in \(10^7\) for ≥1 expected selection,
   and a necessary list size for .50. Distinguish
   expected prime count from probability of a hit.
   Include a concrete score class justified by the
   interval count and a counterexample on bit features.
4. Check all cyclic offsets against direct laws on
   small odd wheels, including nonunits and impossible
   offsets, and all high wraps and ties for a top-ranked
   list. Test scalar and two-coordinate local forbidden
   counts, lcm weights and finite square diagonalization.
   Require a disagreement when using uniform offsets
   after wheel conditioning. Test costs and exponent
   margins using conservative inequalities. Use one
   offline M4 thread with a target under two CPU seconds.
   No model fitting, production labels, GPU or cloud.

### Stronger top-list control after the first replay

The first joint replay matched 82,944 vectors and 4,830
top-list cases with tied scores. The miniature bound
of 32 changes exceeds its 24 feasible inputs. Add a
longer independent rank sweep using the prime
wheel factor \(P=7\), odd period 101, two panels and
four ranks. Compare a root-count prediction against
all 101 indices at fixed wheel residue for all 101
slopes and nine fixed offsets, including exact ties
and repeated labels. Select two of eight by squared
distance and fixed index. Require a high-frequency
bit control to violate that same change bound. Test
the run bound for two distinct score classes at the
physical size. Recompute the enrichment ratio using
the identical exact wheel in numerator and denominator.

## Result

On the original 20-panel draw, a large class of global
rankings has **at most 1.000000003011× the expected
prime yield of a uniform list of the same size** under
Dirichlet GRH. Both lists use the same wheel and
sampling law. This includes sorting all 9,834,280
labels by polynomials of degree one million even when
each score uses all the other labels. A fixed list
requires at least **3,730,208 positions** for a .50
chance of containing a prime, before charging any other
losses. This is a necessary count, not a sufficient
discovery schedule. The proof bounds expected counts
and gives no independence assumption for the selected
positions.

Without GRH a separate joint sieve keeps the .50
ceiling out of reach at mean angular fraction \(1/292\)
or mean whole-label fraction \(1/14\) in the broader
low-data variation class below. It allows arbitrary
comparison across the panels subject to the variation
bound. Discrete features such as high-frequency bits
can escape both restrictions.

### Parameterizing a whole draw by one reference

Use the [single band](prime_norm_window_wheel_sameband.md)
and the [shortened variants](prime_norm_window_wheel_sectorcost.md).
Write
\[
 N_*=17+72F_0,\quad M=2^{221459963},\quad
 C=2^{1907}PJ',\quad V^2=M2^{1907},\quad
 \mathcal B=72MC .
\]
Before imposing the wheel, and at fixed slope \(D\)
and shared low word \(v_0\), each panel's rank \(i\)
has label \(N_*+72Bv_0+72M y_j\) with independent
uniform \(y_j\bmod C\). The low 1,907 bits encode
the panel digit. The higher index combines a uniform
residue modulo \(P\) with \([A_j+iD]_{J'}\). This
description is exact in the ideal random law. Keeping
the panel only when its label is a wheel unit gives
the original draw, since the pass fraction \(1/G\),
\(G=P/\varphi(P)\), is the same at every prefix and
digit. Every rank of this panel has the same wheel
residue.

Fix one reference position of rank \(i\) and label
\(N\). Use same-rank offsets \(\delta_j=y_j-y_{\rm ref}
\bmod C\), with \(\delta_{\rm ref}=0\). They are
independent uniform before wheel conditioning and
independent of the reference. Every label in the draw
is
\[
 N_{j,r}=N_*+
 [N-N_*+72M\delta_j+72V^2P(r-i)D]_{\mathcal B}.
 \tag{1}
\]
This follows by adding the rank shift modulo \(C\)
on the high register. The term \(72Bv_0\) is less than
\(72M\) and is carried along exactly through the wrap.
All labels are piecewise affine in the reference with
common slope one. Each other label has at most one
wrap on the full reference band. In particular, the
joint vector has at most \(n=9834280\) affine pieces.

### The conditional global ranking bound

Take \(k=0\) and condition on the offsets, slope, a
feasible reference residue modulo \(P\), and the
lowest \(s\) bits of \(v_0\), \(0\le s\le6900000\).
All the other wheel residues are then fixed by (1).
The reference has a uniform distribution on a
complete progression of length and step
\[
 L=\frac{V^2J'}{B2^s}
   =2^{110730907-s}J'>2^{173058915-s},
 \qquad Q=72BP2^s .
\]
In fact the full \(B\)-step band has length
\((V^2/B)PJ'\). The extra low bits and wheel residue
specify a single class of index \(2^sP\), an exact
divisor. Before the wheel all references have the
same probability, and the entire class passes the
joint wheel. The residue is reduced at every prime
of \(Q\) and \(Q/\varphi(Q)=3G\).

For each position allow **any** final selection rule
with at most \(2^{6900000-s}\) selected runs as its
own reference traverses this progression. The rule
can depend on all the conditioned data and independent
randomness fixed before the traversal. A run of
length \(l\) starting at \(N_1\) is counted on
\((N_1-1,N_1-1+lQ]\). Both endpoints lie in
\([T^2,2T^2]\), since the original band is below
\(1.071T^2\) and \(Q<2^{166033889}\).
Under Dirichlet GRH apply the [explicit cyclotomic
two-endpoint estimate](quadratic_line_radius_strip_grh.md)
at both ends. The combined error is below
\(2\sqrt{2T^2}\log(2T^2)<2^{166096436}\).
The logarithmic integral main term lies between
\(l p_-\) and \(l p_+\), where
\[
 p_-=\frac{3G}{\log(2T^2)},\qquad
 p_+=\frac{3G}{\log(T^2)} .
\]
Sum over runs, divide by \(L\), average the
conditioning, and sum over \(n<2^{24}\) positions.
For the number \(S\) selected and number \(Z_{\rm hit}\)
of selected prime positions this gives
\[
 p_- E S-2^{-62455}
 \le E Z_{\rm hit}\le
 p_+ E S+2^{-62455}.
 \tag{2}
\]
The error exponent uses
\(173058915-6900000-166096436-24=62455\).
The same bound holds for uniform selection with
matched expected size. In their ratio the exact
wheel cancels. The main-term ratio is
\(1+1/332192808\). For at least one expected selection
the additive error fits the displayed rounded ceiling.
Finite seeds have total variation below \(2^{-110}\)
in the inherited law, costing less than \(2^{-86}\)
on either count. Even if discarding a bad draw for
duplicate digits or a zero slope at the old debit,
the additional count change is below \(2^{-86}\).
Apply these transfers to a rule on the ideal draw
before the separate execution costs. The margin in
the displayed ceiling covers them.

Using the [wheel bounds](prime_norm_window_wheel_highfilter.md)
and outward rounding gives
\(1.34040796169986\cdot10^{-7}<p_-\) and
\(p_+<1.34040801323517\cdot10^{-7}\).
The upper rate gives \(.5/p_+\) greater than
3,730,207.48. Since the presence of any selected prime
requires at least one prime position, (2) proves the
necessary list size. It gives no estimate of the
time required to recognize a prime on that list.
The first moment permits different amounts of
clustering at the same yield.

### Which global rankings qualify?

Select a fixed number of lowest scores and break ties
by fixed position order. For a reference position,
compare its score with each rival's. If every score
is a polynomial of total degree at most \(d\) in all
the labels, each difference on a joint affine piece
is a univariate polynomial of degree at most \(d\).
Identically equal scores use the fixed tie order.
At the other roots include even an isolated tie.
There are at most \((n-1)d\) distinct roots per
piece, and hence at most \((n-1)d+1\) runs of
selection there. The entire decision has at most
\(n^2(d+1)\) runs. At \(d=10^6\) this is below
\(2^{67}\), allowing \(s\le6899933\).

If every score depends polynomially on its own label
alone, each pair has just one possible wrap apart
from the fixed reference. On each side a weak or
strict inequality changes at most \(d\) times,
counting multiplicities. Thus \(1+n(2d+1)\) bounds
the runs, below \(2^{45}\) at degree one million.
These are sufficient examples. A feature extracting
an alternating bit on the reference progression can
produce roughly \(L/2\) runs even in a single linear
classifier of that feature. Fitting, feature computation
and tie-breaking must all be included in the final
run count if they depend on the current draw.

### A joint wheel bound without GRH

Now take any \(0\le k\le6900000\). Return to the
[low-word conditioning](prime_norm_window_wheel_targetvariation.md)
through \(D_0 U^2,\ D_0=8\cdot2^a,\ 0\le a\le245000\),
and the fixed slope. This exposes much more of the
low label than in (2). The angular test uses the
indicator after substituting the genuine norm and
(1) into the rule. Require variation at most
\(V_*=28K2^{245000-a}\) on each coordinate line
and each ray. For whole positions require this many
changes or fewer on the raw integer target index.
A decision may compare all panels, paying for all
pieces, isolated ties and wraps. For example the
polynomial score calculation with \(d=10^6\) fits
the scalar bound even at \(K=1,\ a=240000\).

For each \(p\mid P\) count the distinct forbidden
reference residues \(-72M\delta_j\bmod p\), including
zero. Denote their count by \(v_p\) and put
\[
 u_p=(p-v_p)/(p-1),\qquad u=\prod_{p\mid P}u_p .
\]
The wrap length is divisible by \(P\). At fixed
offsets, the raw low-conditioned reference index
has length \(S_0=m/D_0>2^{132877108-a}\), a multiple
of \(P\), with step coprime to \(P\). The simultaneous
pass fraction is \(u/G\). Offsets with \(u=0\)
are impossible after conditioning. The **density of
the offsets relative to raw uniform** is \(G^{19}u\),
by division by the unconditional \(G^{-20}\) pass
probability. Conditional mass per allowed reference
is \(G/(uS_0)\). Averaging any error proportional to
\(G/u\) thus costs at most \(G^{20}<2^{70}\) times
the corresponding uniform bound. A uniform
post-wheel offset assumption would be incorrect.

For a one-dimensional sieve of the reference indices
the original forbidden density is \(g_p=1/p\).
For the signed two-coordinate sieve it is
\[
 g_p=(p+(p-1)\chi_p)/p^2,\qquad \chi_p=(-2/p).
\]
Each additional nonzero forbidden value has
\(p-\chi_p\) preimages under the norm, by the split
product or the nonsplit finite-field norm. In both
cases the new density satisfies
\[
 1-g'_p=(1-g_p)u_p,\qquad
 h'_p=(1+h_p)/u_p-1,\quad h_p=g_p/(1-g_p).
\]
At other primes above three retain \(g'_p=g_p\).
For a true prime reached in a passing draw every
forbidden event is absent through either sieve level.
One may therefore majorize the desired count by a
[Selberg square](prime_norm_window_wheel_singleton.md)
over the selected raw sites, with denominator
\(\sum_{d\le Z}h'_d\) on squarefree indices
coprime to six and weights bounded by one.

Set \(e_p=u_p^{-1}-1\) on the wheel and zero elsewhere.
The local identity \(h'_p=h_p+e_p+h_pe_p\) gives
\[
 \sum_{d\le Z} h'_d =
 \sum_{[b,c]\le Z} e_b h_c
 \ge \sum_{b\mid P} e_b \sum_{c\le Z/b} h_c .
\]
The inner sum is at least \(A(\log(Z/b)-B_0)\)
with \(A=1/3,\ B_0=0\) in one dimension, by grouping
reciprocals of integers by radical and removing the
Euler factors at two and three. In two dimensions
use the [ideal norm argument](prime_norm_window_wheel_singleton.md)
with \(A=(2/9)\pi/(2\sqrt2),\ B_0=4\).
The lower bound remains valid when \(b>Z\) since
the right side is then negative. The normalized
weights \(u e_b\) are independent prime choices
with inclusion probabilities \(1-u_p\). Consequently
\[
 \sum_{d\le Z}h'_d\ge
 \frac{A}{u}\big(\log Z-B_0-E\log b\big),\qquad
 E\log b\le1187.5\log2.
\]
For the last inequality set \(x=2^{25}\).
Use \(1-u_p\le19/(p-1)\),
\(1/(p-1)\le5/(4p)\) and
\(\lfloor x/p\rfloor\ge x/(2p)\). The sum of
\(\lfloor x/p\rfloor\log p\) is at most
\(\log(x!)\le x\log x\). This proves the bound
without an asymptotic approximation. The reciprocal
of the denominator cancels the \(1/u\) in the
conditional target mass.

### Rounding and numerical ceilings

For angular selection use \(Z=2^{3005000}\). The
number \(c'_p\) of forbidden pairs satisfies
\(c'_p/p=v_p+(1-v_p/p)\chi_p\le21\) on the wheel,
and the same upper bound elsewhere. In the
[sector discrepancy](prime_norm_window_wheel_sectorcost.md)
replace the divisor factor \(\tau(d)\) by
\(21^{\omega(d)}\) and \(K\) by \(K2^{245000-a}\).
For a least common multiple \([d,e]\), this factor
is at most \(\tau_{21}(d)\tau_{21}(e)\), where
\(\tau_j\) counts ordered \(j\)-fold products.
Summing over \(j-1\) divisors first gives
\(\sum_{d\le Z}\tau_j(d)\le Z(1+\log Z)^{j-1}\).
Use \(D_0Z^2\le R^{3/2}\) as before. After averaging
the offsets, all 9,834,280 positions together have
rounding error below
\[
 2^{20+70+24} 2^{245000}K^3
   Z^2(1+\log Z)^{40}/R^{3/2}\ \le\ 2^{-3644}.
\]
Here \(420\cdot8\cdot256<2^{20}\) and
\(1+\log Z<2^{22}\). The angular main coefficient
is \(3G/(\log Z-4-1187.5\log2)\).

For the scalar calculation take \(Z_1=2^{62857000}\).
On each selected integer run the residue error at
a squarefree modulus \(d\) is at most
\(20^{\omega(d)}\). The same summation now yields
total error at most
\[
 2^{70+24}(V_*+1)Z_1^2(1+\log Z_1)^{38}/S_0
 <2^{-17020}.
\]
Use \(V_*+1<2^{5+k+245000-a}\) and
\(1+\log Z_1<2^{26}\). The scalar coefficient is
\(3G/(\log Z_1-1187.5\log2)\).

Every complete wheel block still has the same
number of allowed indices at fixed feasible offsets.
Thus the [oscillation argument](prime_norm_window_wheel_targetvariation.md)
again replaces raw means by discrete post-wheel means
at cost at most \(V_*P/S_0\) in the fraction. The
ceilings below include room for rounding and the
\(2^{-110}\) finite-seed debit. They use
\(G<10.289,\ \log 2>.6931\).

| Global selector | Mean coverage | Ceiling for reaching any prime |
|---|---:|---:|
| Angular | 1/292 | .499329 |
| Whole positions | 1/14 | .497700 |

The scalar bound requires over 705,694.81 expected
selections for .50. The two-coordinate argument
applies to success requiring the prime's signed site
to be covered. Neither test assumes that different
ranks or different panels have independent primality.

### Checks and implications

The [replay](prime_norm_window_wheel_globalrank.py)
verified 82,944 joint label vectors by direct and
re-anchored generation. Raw offset pairs gave 24,
18 or 12 allowed reference values in respectively
72, 864 and 864 cases across two prefixes. All five
distinct forbidden values at five leave zero.
There were 4,830 tied reference scores in the first
top-list comparison. All 2,400 finite square terms
across six laws gave the inverse of the corresponding
denominator, and lcm expansion agreed at every index.
The longer comparison classified 91,809 references
on a wheel at seven with period 101, including 13,433
ties. Direct sorting and differences of squares agreed.
At most two observed changes fit the predicted bound
of 21. The parity control changed 100 times. These
small cases verify the identities, not the GRH premise.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B prime_norm_window_wheel_globalrank.py
~~~

The initial and extended passes took .58 CPU and .62
wall seconds on one M4 thread, peak 18,939,904 bytes.
The prime-researcher independently checked the cyclic
conditioning, tilted density, Selberg denominator,
error accounting, GRH progression, endpoints and tie
rules. No cloud, GPU, training or full candidates.

The original \(k=0\) wheel through \(2^{25}\) still
has common prime supply exceeding \(2^{221461835-27}\)
per rank under GRH. Keep the [original charges](prime_norm_window_wheel_harmonic.md)
for the tape, setup, scan, guarded proof plus independent
replay at 4,999,095.757407 projected seconds, execution
and 75 reserve days. The .50 schedule needs the complete
reader in 19,682,996.541249 seconds. The shortened
draw has no positive discovery projection here.
The [direct .50 estimate](prime_norm_window_queueprice.md)
remains about 138,000 years on one T4 with an M4 thread.
The next question is which high-frequency bit features
can evade the progression comparison after paying for
extraction and comparing against the same wheel.
