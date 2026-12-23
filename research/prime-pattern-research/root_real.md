# Real quadratic auxiliaries on both signs

## Protocol · 2026-12-16

Use the same TF28 population and signed probes as in
[the power experiment](root_power.md). Let \(N=k2^n-1\),
\(q=\operatorname{sf}(2k)\), \(A^2=q(N+1)\),
\(D=qN=A^2-q\), and \(d=\sigma\ell\) for
\(\sigma=(\ell/N)\) with a fresh odd prime \(\ell\).
Try
\[
                 x^2-Dy^2=d z^2\quad\text{or}\quad
                 x^2-Dy^2=qd z^2 .
\]
The known unit could reduce large generators, and
the second norm could change the local conditions.
A free choice of a prime \(Q=7\bmod8\) in place
of \(q\) is the comparison with a freely fitted
real field. Count every attempt to select the
auxiliary. Check local obstructions, changing the
norm by \(q\), the effect of the unit on a returned
fraction, the shortest possible real period in
the known field and how to generate an initial seed.

1. Derive all local conditions on a prime candidate
   and their joint rank, including the place above two.
   Verify by direct residue sums for the eight
   squarefree residue types when possible, counting
   the exact profile at the reused 25 TF64 inputs
   with 17, 19, 23, 29 and 31. At composites use
   the hidden factors for a separate oracle audit
   of rational and unit-denominator solubility.
   Try to falsify the prime-only conclusions using
   repeated factors at 175. Check both directions
   of the integral twist, unit jumps, and whether
   a genuinely different square root on a composite
   gives a proper divisor. Test the claimed regulator
   with a second, continued-fraction calculation.
2. For positive and negative signs choose a real
   auxiliary from the first 96 primes seven modulo
   eight using the required local sign. Give both
   methods the same small-prime information and
   a separate nonresidue for Tonelli–Shanks.
   Test every power and shift in the prior small
   experiment, skipping unavailable dyadic roots.
   Also try an indefinite shortest-vector search
   by taking the two continued fractions of
   \((a\pm\sqrt D)/L\) in the oriented lattice
   \(x\equiv ay\bmod L\), including the initial
   vector and the first 16 convergents per sign.
   Price the search, failures, proof and replay
   against uniform, TF997 and literal signed powers.
   Compare counts at first failure to the full grid.
   A failed incomplete search is never a certified
   exclusion. Use no new ranking holdouts.
3. Replace the 32 shared requests by the first
   32 passing the near-square field's local
   restrictions at each candidate. Try to prove
   that the actual composite test still has a
   necessary unbiased bit even when two positions
   share the whole stream. Bound both acceptance
   and the pairwise cost covariance under the
   previous even Dirichlet GRH estimates. Price
   32,768 and 65,536 shared short primes, allowing
   blocks of 32 sampled by the existing capped
   procedure. Time a small seeded diagnostic only,
   using 128 draws at seed 20261216 and
   \(k=1,4,\ldots,46\) at the target exponent
   reduced on the short arguments. Supply no
   trial or primality labels at those positions.
   Try on TF64 instead the first five passing
   primes starting at 17, skipping nonunits and
   any primes dividing \(q\). Also test a complete
   fallback to literal powers when a cheap search
   fails. Pay for every fallback. Use the earlier
   61% prefix, 76 days, all lookups and two proof
   paths. The target is 50% through independent
   replay. The comparison price is 2.15798 seconds
   per reached signed square.
4. Test whether an auxiliary \(D'=cN\,T\) with
   \(T=v^2-dw^2\) can be forced to have a known
   unit by taking \(v^2-dw^2=1+cNu^2\).
   Check denominators, modular orientation, both
   conic transfers and whether a rational point
   on this quadric produces a new returned root.
   Try a second test of the known-unit branch
   using the previous class-group power spacing
   with a small positive or negative norm.

### Exact checks fixed before running

Use both signs of the free auxiliary on the full
125-request grid. Test all short classes modulo
eight via the local unit symbols and the reciprocity
condition at \(\ell\). On the fixed 25 inputs
compare the predicted number of local labels with
every independent sign vector and with a literal
CRT census when the conductor is small. For
continued fractions of \(\sqrt D\) check all
squarefree \(2\le q\le31\), \(A=qj,\ 2\le j\le16\)
with \(N=A^2/q-1\) squarefree, \(N=7\bmod8\).
Include a check of half-integral units of the
maximal order. Use only low-priority CPU runs.
Report any exception to the predicted criteria.

### Refinements after the control profiles

The free real fields recovered every prime request.
The common near-square field kept no prime on the
five original arguments. The filtered continued
fractions kept 14 primes. Price the filtered
proposal and the fraction of the long powers it
could afford as fallback. Give each raw argument
test 0.1 ms, with 640 checks per visited candidate
on average and a separate covariance bound. Reserve
1,800 seconds for the shared stream, 1 ms per
visited multiplier for finding its squarefree part,
and retain the earlier room and full proof charges.
Check 32,768 and 65,536 shared draws separately.
Measure the public filter and short orientations on
the seeded diagnostic, including rejected inputs.

The suggested rational line seed gives a point of
norm one with a potentially large trace denominator.
Test the trace and both directions of the conic transfer
on all small signed requests where the base solution is
known, deriving one point by a literal short box when
needed. For an integral unit try a stronger obstruction
with \(g=cN\operatorname{Nm}U\),
\(1+g=\operatorname{Nm}V\), over
\(\mathbb Q(\sqrt d)\). Require \(4g\) a nonzero
integer divisible by \(N\) and \(c\le2^{29}\).
First allow polynomials and quotients in the natural
dyadic variable. Next allow arbitrary sparse binary
shifts fitted to the actual candidate. Lift the
equation by gap constraints of degree four and
require formal growth by preserving the bit heights
of the norms. Test a union of eight shifts with
128-bit integral coefficients and dense polynomials
in a single large power of two. Try to force
\(2kc\) to be a rational norm, which would reinstate
the public signs of the near-square field. Check
against planted polynomial solutions, short cases
where a gap vanishes, and independent exact equation
and slope calculations. Include the effect of
half-integral units and of a common factor at \(N\).

### Pricing rule before the timing run

The shared acceptance decisions can be highly
correlated. Use a separate uniform random permutation
of the same stream at each position, implemented as
a lazy partial shuffle. Conditional on the accepted
order and the stream, compare the number of raw
checks to the rank of the last reached accept in a
uniform subset. Enumerate the identity on small lists.
For rank at most seven require at least half the
minimum expected number of accepts. For rank eight
bound the number of possible multipliers directly
from products of seven distinct odd primes and charge
a full scan on each one. The exploratory product
count gave 223 raw multipliers even before TF28.
Use a full-prefix upper envelope for the costs and
the first true prime only. Compare the two stream
lengths at the same raw and root caps. Include fresh
permutation randomness in the raw price.

### A second unit test before measurements

For a fitted prime \(Q=7\bmod8\) the agent proposed
bounding short units by writing the trace as
\(vN+2\epsilon\) at a prime \(N\). First reduce
fundamental units to \(v=4t^2\) by coprimality
and the impossibility of a negative norm. Use
the dyadic congruence \(Qz^2\equiv\epsilon-t^2\bmod2^n\)
to bound the number of possible multipliers for
each \(t\) outside the known near-square case.
Check exact units and signs through a small independent
grid with \(Q\) from the original menu through 103,
prime \(N=7\bmod24\) from the reused pool, and
continued fractions of \(\sqrt{QN}\). Use integer
checks of the short-trace conclusion and its converse
at \(t\le64\), recording any boundary exception.
Price a whole bank needing multiple eligible fields
at \(t\le 2^{12},2^{14},2^{16},2^{18}\).
Allow the near-square field for free when locally
available. Use at most one field per argument.
Check the chance averaged under the original
first-moment prime model against the optimistic
free selection of fields on actual primes.

Also test how powers of a nonintegral norm-one
element change its trace denominator. Include
examples with a canceled denominator and verify
the trace recurrence independently using exact
quadratic arithmetic. For the ideal spacing check
reproduce the agent's obstruction at
\(N=770047,\ q=47\) and the elementary bounds on
balanced representatives, including negative norms.

### Small residue refinement before the supply check

Use \(N=7\bmod24\) to discard impossible \(t\)
and signs modulo 3 and 256. For every odd prime
\(p\mid t\), require \(\epsilon Q\) to be a nonzero
square modulo \(p\), testing just the primes through
43 for the upper bound. Include \(t\le 2^{19},2^{20}\)
and \(2^{21}\) if the arithmetic remains small.
Implement the count as a repeated 768-position mask
with strided deletions. Check a smaller direct
enumeration. For \(w\) additional eligible fields
bound the per-draw chance by \(1-2^{-w-1}\)
plus the Fourier error, allowing the near-square
field. Use the best linear upper bound through the
zero-field intercept on the 32-fold probabilities.
No candidate labels are needed for the count.

### Full divisor refinement

Through \(2^{21}\) the first small sieve gave a
0.614 ceiling. Refine the last count by enforcing
the full 2-adic square test and requiring every
odd prime dividing \(t\) to split correctly, in
blocks through \(2^{22}\). Use a 96-bit mask per
test integer. Compare cumulative counts through
\(2^{16}\) against the independent agent's exact
small enumeration, and check both signs separately.
Record the last dyadic cap below 50% with the
original supply model. Charge this census separately
from every proposed search.

## What the real field supplies

Use the [same population](eta.md) with \(n=332192807\),
\(1\le k\le2^{28}\), \(k=1\bmod3\). The TF28 sieve,
pure-power and algebraic exclusions leave 7,766,338
pairwise coprime candidates \(N=7\bmod24\). In particular
\(q>1\), since \(q=1\) would make \(N+1\) a square.
The short primes have the [weighted law](cubic_short.md)
with \(X=2^{192}\), weight \((x-x^3)\log\ell\)
at \(x=\ell/X\), and 96-bit tickets. Remove primes
through \(2^{65}\) and divisors of the candidates in
the probability accounting below.

Multiplying by \(A+\sqrt D\) sends \((x,y)\) to
\((Ax+Dy,x+Ay)\) and multiplies the norm by \(q\).
For a solution \((x',y')\) of the twisted equation,
\(q\mid x'\) by squarefreeness. The inverse
\((Ax'-Dy',Ay'-x')/q\) is integral, since \(q\mid A,D\).
Either way, after removing the known \(A\bmod N\)
the root \(x/z\) is identical. The unit
\[
 U=(A+\sqrt D)^2/q=2N+1+(2A/q)\sqrt D
\]
preserves \(x\bmod N\). At a prime this is the
fundamental unit in the maximal order. For any unit,
double the coordinates, balance by powers of \(U\)
and apply the [norm gap](root_descent.md) at norm
\(\pm4\). Negative norm is impossible. The positive
case requires \(y=0\) or \(|x|=A|y|\) after balancing,
and \(qy^2=4\) is impossible. This leaves only signed
powers of \(U\). At a composite different signs on
different prime factors can expose a divisor by gcd.

For \(\ell\nmid 2qN\), the odd local tests apart from
the factors of \(N\) are
\[
 (d/r)=1\quad(r\mid q,\ r\text{ odd prime}),\qquad
 (D/\ell)=\sigma(-q/\ell)=1 .
\]
At each \(p^e\parallel N\) rational solubility requires
\((d/p)^e=1\). A unit denominator requires
\((d/p)=1\), automatic at prime \(N\) by its sign
modulo four. The real place splits, so the product
formula supplies the dyadic test after all other
places pass. Hasse–Minkowski and weak approximation
give sufficiency as in [the conic argument](root_descent.md).
For \(N=175,\ q=11,\ d=-13\) the primitive point
\((40,1,5)\) has a nonunit denominator. Five is inert.

Put \(\delta=v_2(q)\) and let \(u\) count the odd
prime divisors of \(q\) congruent to three modulo four.
Dividing the last public test by the product of the
others leaves
\[
 (2/\ell)^\delta[\sigma(-1/\ell)]^{u+1}.
\]
All these characters in \(\ell\) are even. Each
odd test has a private prime \(r\), and the extra
test, when nontrivial, has the independent dyadic
or candidate character. Thus the exact rank is
\(m=\omega(q_{\rm odd})+{\bf1}_{q\not\equiv3\bmod4}\).
The rank is 1 to 8. In particular a fresh argument
works locally at a prime with probability approximately
\(2^{-m}\). The precise bias bound appears below.

For a freely fitted prime \(Q=7\bmod8\) the entire
public test reduces to \((\ell/Q)=\sigma\).
Also select a prime with \((\ell/Q')=-1\) so that
\(-Q'\) supplies a nonresidue at \(\ell\). Failure
of either selection requires all 96 labels to agree.
The [even subset identity](root_descent.md) bounds
its probability by \(2^{-95}+10^{-19}\) under
Dirichlet GRH. These primes run through 2,591, well
inside the known factor sieve.

## Measured controls

Use the 25 previously labeled TF64 survivors with
exponents 7, 9 and 11, \(k\le64,\ k=1\bmod3\).
The fixed probes are 17, 19, 23, 29 and 31. For the
filtered stream take the first five eligible primes
from 17, checking for ramification and nonunits.
The [generator](root_real.py) uses odd exponents
1 through 15, both short orientations, and even
dyadic shifts through the exponent wherever roots
exist. It checks the centered vector, then either
both Gauss basis vectors or 16 convergents per sign
of \((\pm v+\sqrt D)/L\). Each convergent \(h/y\)
gives \(x=vy\mp Lh\). All fractions must pass the
[original certificate](root_power.py). All retained
candidates pay for Lucas testing and each proved
prime pays for an independent U-ladder replay.

| Stopping rule | Kept | Primes out of 19 | Total ms |
| --- | ---: | ---: | ---: |
| Uniform | 25 | 19 | 0.305 |
| TF997 | 19 | 19 | 0.388 |
| Direct powers | 19 | 19 | 0.571 |
| Near, basis | 0 | 0 | 2.619 |
| Near, continued fractions | 0 | 0 | 24.593 |
| Free, basis | 19 | 19 | 85.649 |
| Free, continued fractions | 19 | 19 | 133.098 |
| Filtered powers | 19 | 19 | 1.403 |
| Filtered basis | 12 | 12 | 17.070 |
| Filtered continued fractions | 14 | 14 | 37.983 |
| Filtered continued fractions with fallback | 19 | 19 | 30.165 |

Every nonempty screened set has descriptive enrichment
\(25/19\). Filtering with the basis missed seven primes,
and continued fractions missed five. In the fallback
run 14 of 107 reached requests used a full power after
17,658 norm tests. Both free runs used 403 auxiliary
trials. The basis used 14,206 norm tests and continued
fractions used 59,342. These are single timings on
reused controls with appreciable timing noise. They
supply no estimate of predictive transfer. A failed
short search never establishes compositeness.

On the full 125 requests the near field admitted
17 positive and 22 negative requests. The basis
answered 29, continued fractions 34, including 28
and 32 prime requests. Both free methods answered
all 108 soluble requests (56 positive and 52 negative)
including all 95 prime requests. With filtering
all 125 passed the public tests, and 107 had the
necessary unit roots at \(N\). The basis answered
87 including 77 prime requests, continued fractions
99 including 87 prime requests.

The [independent check](root_real_check.py) counted
8,136 CRT cases and 768 independent patterns across
the six possible squarefree residues modulo eight.
The local ranks 1, 2 and 3 occurred 8, 15 and 2 times.
Six fixed requests ramified. Of 39 public passes,
35 had rational points and 35 had unit solutions,
including 33 at primes. It checked 89 fundamental
units and 7,110 half-integral equations. Of 107
integral twists, three comparisons between different
composite roots exposed proper factors. A separate
agent check found 65 soluble cases in 231 trials,
including 27 of 110 positive requests.

## Conditioning the shared probes

A generator that always succeeds at primes could
draw a much longer shared list, selecting the first
32 publicly compatible arguments in a separate random
order at each position. We quantify the cost of
this change, including the correlation from sharing.

Let \(M=32768\) or \(65536\). For any composite
there is a necessary hidden even character \(H\).
Use a factor \(p=1\bmod4\) and take \((\ell/p)\),
or take the product at two distinct factors three
modulo four. These cases exhaust the pool by the
proper-power exclusions. A unit square root forces
\(H=1\). Every public character restricts at the
factors of \(N\) to the identity or the odd character
\(\sigma\). The nonprincipal even \(H\) is independent
of their span. For two different candidates each
hidden character has its own support, since the
candidates are coprime and their factors exceed
the public multiplier bound. The public characters
of the two candidates can be dependent.

Use the [even-character formula](cubic_short.md)
with [mass exceeding \(0.123X\)](root_power.md).
For \(L=(2(n+28)+64)\log 2\), an upper bound on
the conductor logarithm, even nonprincipal bias
including rounding and missing primes is at most
\[
 \frac9X\{\sqrt X(2L/3+2+\log X)+2\}
 +4\cdot13400/2^{96}+18L/X < 3.49\cdot10^{-20}.
\]
Use \(\epsilon=10^{-19}\). The ideal law is uniform
on the joint group of labels with all actual linear
relations. A public acceptance indicator has Fourier
one-norm one by subgroup orthogonality. Its complement
costs at most two. Each hidden sign indicator costs
one. The 16 possible pairs of public flags and hidden
signs therefore have errors at most \(4\epsilon\)
each. This gives total variation at most
\(\Delta=32M\epsilon\) on the entire pair of streams.
Nonunits may be coupled to arbitrary signs on the
exceptional draws, charged separately. Under the
ideal law, conditional on the two public masks, the
selected hidden signs are independent fair bits.
Append independent fair dummy signs at exhaustion,
charging exhaustion separately.

Use a uniform prefix \(h=4,737,467\), or 61% of the
mask, and stop after the first true prime. For the
root cost bound, dominate every composite by its
first failed hidden bit or 32 calls. Include the
whole prefix of composites even past the first prime.
If \(\mu,\nu\) are the first two moments of the
truncated fair geometric, \(b=2.009,\ T=32\), take
\[
 s=h(b-\mu-T\Delta)-T,\qquad
 V=h(\nu-\mu^2+T^2\Delta)+3h^2 T^2\Delta .
\]
The reserve \(T\) is for the prime. The covariance
bound follows from the two marginal mean errors and
the joint second moment error. Cantelli costs
\(V/(V+s^2)\). Any false completion costs at most
\(h(2^{-32}+\Delta)\) by a union bound.

At ranks through seven require at least \(M/256\)
accepts per row. For rank eight require at least 32.
Seven distinct odd prime factors of \(k\) already
give 367 possible products, 467 multiples and only
223 distinct multipliers one modulo three. This
counts every possible rank-eight row before sieving.
Chernoff with means at least \(M(1/128-\epsilon)\)
and \(M(1/256-\epsilon)\) bounds shortage by
\(h2^{-46}+223\cdot2^{-52}\).

Conditional on the whole stream and accepted orders,
the locations of the \(K\) accepts in each lazy random
permutation are independent uniform subsets across
rows. The expected location of the \(j\)-th accept
is \(j(M+1)/(K+1)\), at most \(256j\) on ordinary
rows. For this bound use the dominating number of
accepted probes, determined before the interleavings.
Allow all \(M\) on each exceptional row. On the
root-cap event the raw mean is at most
\(E=256hb+223M\). Each row costs at most \(M\),
hence its variance is at most \(M\) times its mean.
At cap \(640h\), Bernstein gives exponent
\((640h-E)^2/(2M(E+(640h-E)/3))>973\).
The [price check](root_real_price.py) verifies 45,057
subset ranks and 70,866 hidden-sign comparisons.

Keep the original [prefix supply moments](bank_order.md),
76 days of reserves, 1 ms lookup on all 7,766,338
positions and two full proof paths. Charge another
1,800 seconds for the stream, 1 ms per visited
multiplier for its squarefree part and 0.1 ms per raw
check, including permutation and rejected probes.
This leaves **2.125438 seconds per reached root**
for everything else, including orientation, lifting,
reduction, checking and fallback. This is 317 historical
products. Even a free primary solver could spend
only \(9.564\cdot10^{-7}\) of its calls on full
fallback powers at the assumed cost.

| Shared draws | Root overrun | False completion | Conditional chance floor |
| ---: | ---: | ---: | ---: |
| 32,768 | 0.0051966 | 0.00110352 | 0.5026482588 |
| 65,536 | 0.00520054 | 0.00110402 | 0.5026438206 |

Both floors charge shortage below \(6.74\cdot10^{-8}\),
raw overrun below \(2^{-128}\) and combined setup risk
below \(6.61\cdot10^{-15}\). Setup includes \(2^{-65}\)
per block of 32, auxiliary failures, collisions, short
arguments and divisors, using a maximum atom of
\(3.14\log X/X\) and the log sum for divisors.
The arrays of raw primes occupy 786,432 and 1,572,864
bytes, plus residues and shuffle work space.
Both floors **require** a bounded-cost prime-correct
solver, Dirichlet GRH, the supply moments and the
projected throughput. No solver has met that price.

Seed 20261216 yielded 128 probable primes from 70,079
proposals and 9,931 strong tests in 0.85584 s with
0.001087 s preparation. Reducing the target exponent
only at short moduli, 2,048 checks averaged 48.51
microseconds. The 670 accepted orientations (320
positive and 350 negative) averaged 155.27 microseconds
per short root. These times describe setup and local
arithmetic. The target conic search remains unpriced.

## Fitting a unit to the request

Put \(C=cN\), \(L=t^2-d-C\) and
\[
 H=L^2+4t^2 C=(t^2+d+C)^2-4t^2d,\quad D'=CH.
\]
Taking \(u=w=-2t/L,\ v=(L-2t^2)/L\) solves
\(1+Cu^2=v^2-dw^2\). A rational norm-one element is
\[
 \eta=(L^2+8t^2 C+4t\sqrt{D'})/L^2 .
\]
To transport \(x^2-dz^2=Cy^2\), multiply \(x+z\sqrt d\)
by \(\gamma=t^2+d+C+2t\sqrt d\), of norm \(H\).
The inverse multiplies by \(\bar\gamma/H\).
Modulo \(N\), \(\gamma=(t+\sqrt d)^2\).
When \(t^2-d\) is a unit, the new denominator stays
a unit and the root stays the same. At \(\ell\)
multiply the orientation by \(t^2+C\), guarding
against zero. The checks recorded 306 transfers,
15 skipped seeds and zero integral traces.

Write the reduced trace of \(\eta\) as \(a/b\).
The power traces satisfy \(T_{j+1}=(a/b)T_j-T_{j-1}\)
with \(T_0=2,\ T_1=a/b\). Multiplying by \(b^{j+1}\)
and reducing at each prime of \(b\) proves the exact
denominator \(b^{|j|}\) for \(j\ne0\).
If \(\beta\eta^i,\beta\eta^j\) are both algebraic
integers, the trace of the first times the conjugate
of the second forces \(b^{|i-j|}\mid\operatorname{Nm}\beta\).
Here \(b=L^2/\gcd(L^2,16Ct^2)\). For \(1\le t\le3\),
\(1\le c\le2^{29}\), \(t^2-d+c\ne0\), we have
\(v_2(L)\le193\) and \(|L|>C/2\). Thus the odd part
of \(b\) exceeds \(C/(64t^2\,2^{386})\).
When \(\ell\nmid L\) it is coprime to \(\ell\).
No two distinct steps can be integral at norms of
absolute value \(2^j\ell^T r s^2\) with \(r\le2^{29}\),
\(s\le2^{64}\). The [trace check](root_real_units.py)
compared 592 powers and included 37 initial cancellations.

### An obstruction for sparse formulas

Let norms in this paragraph be over \(\mathbb Q(\sqrt d)\).
Suppose
\[
 g=cN\operatorname{Nm}U,\qquad 1+g=\operatorname{Nm}V,
 \qquad 4g\in N\mathbb Z\setminus\{0\},\quad 1\le c\le2^{29}.
\]
For instance, an integral norm-one unit \(x+y\sqrt{QN}\)
with \(Q/c=\operatorname{Nm}W\) gives \(U=yW,\ V=x\).
For prime \(N\) and \(Q,c\) units at \(N\), \(2x\)
is integral and \(y\) is integral at \(N\) because
\(4QNy^2=4x^2-4\). Assume \(U=(P+R\sqrt d)/B\)
and \(V=(S+T\sqrt d)/F\). Each of the six integers is
a linear combination of the **same at most eight**
binary shifts with integer coefficients of magnitude at
most \(2^{128}\). Both shifts and coefficients may
be fitted after seeing the input.

**Claim.** \(cq\) must be a rational norm, so \(cN\)
and \(qN\) have identical local norm obstructions.
In the untwisted scalar case \(U=y,\ V=x,\ c=Q\)
with \(Q\) squarefree this forces \(Q=q\).

Clear denominators to obtain
\[
 B^2(S^2-dT^2-F^2)-c(k2^n-1)F^2(P^2-dR^2)=0.
\]
The sum of absolute coefficients before collecting
equal binary powers is less than
\((8\cdot 2^{128})^4(2+2^{192}+2^{29}(2^{28}+1)
(1+2^{192}))<2^{774}\).
Subtract the common minimum shift. Sort all sums of
four shifts with an optional extra \(n\), and break
at gaps of at least 774. Each component sums to zero
on its own, since the total below any break has
absolute value below the next power of two and is
divisible by it.

Choose formal slopes for the shifts and \(n\) so
that consecutive slots within each component have
equal slope. Also equate consecutive raw slopes
when the shifts differ by less than 774. Keep zero
at zero. Restricting to the shift columns, each row
is the sum of at most four incidence differences.
Multilinearity and total unimodularity give a bound
\(4^j\) on every \(j\)-minor of those columns. The
actual vector misses each constraint by at most 773.
If the last column, for \(n\), were independent of
the shift columns, an invertible pivot minor including
it would give by Cramer's rule
\(n\le8\cdot4^7\cdot773=101318656\), impossible.
Keep the slope of \(n\) equal to \(n\). Solve for
at most seven pivot slopes, moving each by at most
\(\Delta=7\cdot4^6\cdot773=22163456\) by the same
cofactor bound. Substitute \(2^{a_i}Z^{b_i}\) for
shift \(2^{a_i}\) and \(2^n Z^n\) for \(2^n\).
Equal slopes on each component yield an identity
of Laurent polynomials after clearing slope denominators.

Measure degrees in the original slope units. For
each nonzero raw scalar \(J\),
\[
 \log_2|J|-\Delta-131\le\deg\widetilde J
 \le\log_2|J|+\Delta+7\cdot773+1.
\]
Indeed group the raw shifts at the same gap threshold,
discarding groups summing to zero. The highest surviving
group has minimum shift \(a\), magnitude at least
\(2^a\) and width at most \(7\cdot773\). The entire
lower tail has magnitude below \(2^{a-1}\).
Thus even a merger of slopes cannot cancel this group.
The lower degree estimate follows from the coefficient
mass and the displacement of the group's highest shift.
The same dominance shows that a zero scalar lifts to zero.

Since \(|1+g|\ge2^{n-4}\), we have
\(\max(|S|,|T|)/|F|\ge2^{(n-197)/2}\).
The degree bounds imply positive growth of the
lifted norm of \(V\) for \(n>88665107\). Leading
coefficients in each norm cannot cancel because
\(d\) is nonsquare. Comparing the leading terms
therefore makes \(ck2^n\) a quotient of rational
norms. Its square class is \(cq\), proving the claim.
For scalars the quotient is a square.

The claim also holds for up to \(2^{24}\) terms
per integer on powers of one \(Y=2^a,\ 2048\le a\le n\),
with the same coefficient limit. Write \(n=ea+r\)
by nearest integer so \(|r|\le a/2\). Clear the
negative power of two with \(2^{\max(-r,0)}\).
The polynomial's coefficient mass is below
\(2^{858+|r|}<Y\), forcing an identity by successive
reduction modulo \(Y\). A nonzero raw polynomial
of degree \(j\) has magnitude between \(Y^j/2\)
and \(2^{152}Y^j\). The same growth test applies.
The norm degrees are even, so \(e\) is even and
\(ck2^r\) is a norm, with square class \(cq\) again.

The [gap checks](root_real_sparse.py) gave 195 systems,
77 forced last columns, 145 corrected coordinates,
238 row checks, 690 degree checks and nine planted
specializations. The small equality \(55^2-3\cdot7
\cdot12^2=1\) illustrates failure without separation.
The result concerns explicit bounded representations
of all six integers. General dense large units remain
outside this argument.

## A count allowing dense units of bounded size

Let \(Q\) be one of the 96 primes seven modulo eight,
\(N\) prime and \(D=QN\). For the fundamental unit
\(x+y\sqrt D>1\), norm minus one is impossible modulo
\(N\). Half-integral odd coordinates are impossible
modulo eight in the doubled equation. With integer
coordinates, \(x\) is odd and \(y\) even by reducing
the equation modulo eight. Now
\[
 x=2uN+\epsilon,\qquad Q(y/2)^2=u(uN+\epsilon),
 \qquad\epsilon=\pm1 .
\]
The factors on the right are coprime, so \(u=t^2\)
or \(Qt^2\). In the latter case \(uN+\epsilon\)
is a square, forcing \(\epsilon=1\) modulo \(N\).
Its square root together with \(t\) would give a
smaller norm-one unit. Consequently
\[
 Nt^2+\epsilon=Q Z^2,\qquad x=2Nt^2+\epsilon,\quad y=2tZ .
\]
These equations also generate units in the reverse
direction. A fixed composite squarefree \(Q=7\bmod8\)
allows \(u=a t^2,\ Q=ab,\ bZ^2=Na t^2+\epsilon\)
with \(a=Q\) excluded by the same reasoning. The
count below is only for prime auxiliaries.

For \(t\le2^{22}\), reduce modulo \(2^n\) to obtain
\(QZ^2\equiv R=\epsilon-t^2\). The case \(R=0\)
gives the known field \(Q=q\). Otherwise
\(v=v_2(R)\le44\) must be even. The odd part of \(Z\)
is fixed up to sign modulo \(2^{n-v-1}\) by the
odd square root rule. But \(0<Z<2^{(n+28+44+1)/2}\),
well below half this modulus. There is **at most
one multiplier** for each triple \((t,\epsilon,Q)\).
The same argument works for the composite extension
with \(R=\epsilon-at^2\) while the size inequality holds.

Even \(t\) must be a multiple of four and use the
negative sign. Odd \(t>1\) must use the positive sign
with \(v_2(t^2-1)\) even and its odd part one modulo
eight. Also \(QZ^2=t^2+\epsilon\bmod3\) since
\(N=1\bmod3\). For each odd prime \(p\mid t\)
we require \((\epsilon Q/p)=1\), including the
exclusion of \(p=Q\). The preliminary sieve through
43 gave an upper bound of 0.614 at \(t\le2^{21}\).
The [segmented count](root_real_sieve.c) applies
all the constraints simultaneously using 96-bit
masks. The separate agent count agreed at each
dyadic cap from \(2^{12}\) through \(2^{16}\)
with both signs counted separately.

For a fixed prime with \(w\) extra eligible fields
the ideal probability of failure on all their local
tests is \(2^{-w}\). If one of these primes divides
\(q\), failure there forces near-field failure too.
Otherwise at least one independent near-field test
remains. Hence a single request fails with probability
at least \(2^{-w-1}-10^{-19}\) under Dirichlet GRH
by the character bound on one affine intersection.
Grant the near field whenever locally usable, free
choice among the eligible fields and free computation.
On the **original unfiltered stream** the 32-request
probability is at most
\(P_w=(1-2^{-w-1}+10^{-19})^{32}\).
The largest \((P_w-P_0)/w\) for \(1\le w\le96\)
is 0.129672770966 to the displayed precision at six.
Each counted triple supplies at most one possible
position determined independently of its prime label.
Use the [original per-position upper rate](binomial_bounds.py)
and a first moment over the fixed mask. For \(C\)
viable triples this gives the upper estimate
\(p_{\rm high}(7{,}766{,}338P_0+C\max_w (P_w-P_0)/w)\).

| Maximum \(t\) | Positive | Negative | Modeled upper, any prime |
| ---: | ---: | ---: | ---: |
| \(2^{16}\) | 39,796 | 432,515 | 0.00919446 |
| \(2^{18}\) | 150,002 | 1,602,419 | 0.0341143 |
| \(2^{20}\) | 567,508 | 6,002,734 | 0.12790265 |
| \(2^{21}\) | 1,106,166 | 11,654,183 | 0.2484052 |
| \(2^{22}\) | 2,157,782 | 22,663,963 | 0.48320396 |

Values are rounded, with the negligible finite sampler
risk charged separately. These are ceilings for this
particular strategy and supply model. Filtering first,
using a longer unit, or avoiding a unit entirely changes
the problem. The [Pell controls](root_real_units.py)
covered 133 fields and 109,900 continued-fraction
steps. Of 17,024 short equations one gave a solution.

### Spacing in the known field

Write \(w=x^2-Dy^2\) for an integral representative
balanced by \(U\). Use nonnegative coordinates and
put \(\delta=|x-Ay|\). The [embedding bounds](root_descent.md)
give \(Ay\delta\le |w|+qy^2\le3|w|\).
For \(y\delta\ne0,\ 2^m\mid A\), this yields
\[
 2^{\min(v_2(w),m+1)}\mid qy^2+\delta^2,\qquad
 qy^2+\delta^2\le 9(q+1)|w|^2/A^2.
\]
If the odd part is at most \(2^h\), then
\(2v_2(w)\ge2m+\min(v_2(w),m+1)-2h-\log_2(9(q+1))\).
For small \(h\) this forces a dyadic gap of roughly
\(3m/2\), with \(m=(n-1)/2\). The checks included
26,112 negative, 34,816 positive and 17,408 central cases.

For split two, consider a one-sided ideal relation
whose dyadic exponent is even and whose odd factor
is a square ideal up to the principal ramified product
\((A+\sqrt D)\) of norm \(q\). After removing that
product its ideal square root has class of order at
most two. Such a class has a ramified representative.
Indeed if \(\bar I=(\lambda)I\), then
\(\operatorname{Nm}\lambda=\pm1\), with the minus
sign impossible locally at \(N\). Hilbert 90 rescales
\(I\) to a conjugation-invariant ideal. Remove rational
factors, then the prime above \(N\) via \(\sqrt D\),
leaving only a product of norm dividing \(q\).
Making the half relation principal this way and
doubling coordinates if necessary gives the same
gap on the half exponent up to the small odd cost
and two dyadic bits. The noncentral case follows
from one-sidedness at two. Thus a first halving
can raise the original gap to about \(3n/2\).

Repeating this argument can fail. At \(N=770047\),
\(q=47,\ A=6016\), take
\(\alpha=(42111+7\sqrt D)/2\) of norm \(-5\cdot2^{12}\).
Then \(2\alpha^2=1773377281+294777\sqrt D\)
has norm \(2^{26}\cdot25\). The split prime above
five occurs to odd valuation in \(\alpha\) on
one side only. Rational and ramified factors cannot
make both valuations even. Exceptional class powers
remain open.

## Reproduction and decision

~~~sh
/usr/bin/time -l nice -n 15 python3 -B root_real.py
/usr/bin/time -l nice -n 15 python3 -B root_real_check.py
/usr/bin/time -l nice -n 15 python3 -B root_real_price.py
/usr/bin/time -l nice -n 15 python3 -B root_real_sparse.py
/usr/bin/time -l nice -n 15 python3 -B root_real_units.py
~~~

On Apple M4 with Python 3.14.6, NumPy and the system C
compiler, final runs used 0.89, 0.50, 1.26, 0.12 and
2.10 CPU seconds respectively. They took 7.14 summed
wall seconds and under 50 MiB peak RSS per run.
The last command compiles in a temporary directory.
Its C census used 0.719 CPU seconds. Earlier trials
added 4.66 CPU seconds and separate agent runs 1.61
plus scratch checks. No GPU, Colab, target powers
or new ranking labels were used.

The free field succeeded on small controls. The
known unit, its twists and the bounded alternatives
provide no demonstrated saving at target size.
Keep the [baseline](eta.md) of 4,617,173 tests with
one independent replay, about 325,150 T4-years for
50% before overhead. The next question is whether
a witnessed class square can be constructed directly
from the short orientation without a fundamental unit.
