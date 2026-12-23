# How much information does the shifted comparison need?

Use the [same experiment](shift_test.md) with a uniform root and a shift
uniform on the central \(L=(n+1)/2^{20}\) integers. Each sign sees only
its own square and the modulus. The new bound for every screened
composite is **below 66.928%**. It improves the earlier 75.196% bound.
The proof uses two independent uniform coordinates and a rounding step.

On a prime \(p=k2^m-1\) of the [screened block](sieve.json), first allow
the square to be replaced by \(x=A t^2+B\bmod p\) for any fixed
\(A\ne0\) and \(B\). Erase one or two fixed binary positions below
\(m=332192808\). A predictor may use any function of all remaining bits.
The bounds below also cover independent internal randomness by taking
the mean sign at each input. They apply to a quantum routine given
these truncated classical inputs and measured separately on each call.

| Input to each sign | Upper bound on prime pass | Constructed prime pass, within \(2^{-19}\) |
|---|---:|---:|
| One bit erased | \(19/24+2^{-70}\) | \(19/24\), about 79.167% |
| Two bits erased | \(85/128+2^{-70}\) | \(377109/573440\), about 65.763% |

Erasing one bit already precludes the 95% target. With two erased bits
the upper bound falls below the general composite ceiling. A stronger
bound for a particular predictor on composites could still matter.
The constructions compute modular roots for up to two or four labels,
so they fail the [time budget](shift_budget.md).

## An exchangeable pair inequality

Let \(X\) be uniform modulo \(n\), \(X'=X+S\) for the stated shift.
The shift law is invariant under negation, so \(X,X'\) are exchangeable.
For any real profile \(h\) with \(|h|\le1\) define
\[
 C(h)=\mathbb E h(X)h(X'),\qquad P(h)=(1-C(h))/2,\qquad
 U=(h(X)-h(X'))/2,\qquad w=\mathbb E U^2 .
\]
Then \(U\) has symmetric law and
\[
 \mathbb E h(X)U=w,\qquad -C(h)\le w
\]
by expansion and \(\mathbb E(h(X)+h(X'))^2\ge0\).

For independent copies \(W,W'\) of a symmetric variable with probability
at least \(q\) of zero, let \(Q\) be the quantile function of \(|W|\).
Averaging over signs and using the maximum of two uniform quantiles gives
\[
 \mathbb E|W+W'|=\mathbb E\max(|W|,|W'|)
 =\int_q^1 2r Q(r)\,dr
 \le \sqrt{\tfrac43(1-q^3)\mathbb E W^2}.
\]
This argument uses symmetry of a difference on the shifted pair.
An arbitrary mean-zero function can have an asymmetric law.

## Composite inputs

Use the [coprime split](stream_signs.md) \(n=ab\), \(2^{27}<a<b\).
Write \(g(t)=f_n(t^2\bmod n)\). Take independent uniform \(X,Y\bmod n\).
The two coordinates \((X+Y)/2,(X-Y)/2\) are independent and uniform
since 2 is a unit. Round each to the nearest multiple as follows,
using equalities modulo \(n\).
\[
 (X+Y)/2=ib+e,\quad (X-Y)/2=ja+d,\quad T=ib+ja .
\]
Here \(i,j\) are uniform modulo \(a,b\), respectively, and \(e,d\)
are uniform centered integers on the \(b,a\) grids. All four are
independent by the unique decompositions. Swapping \(X,Y\) negates
the second coordinate and its rounded value. The difference of the
two resulting squares is \(4ijab\), so \(H(X,Y)=g(T)\) is symmetric.

Put \(h(X)=\mathbb E[H\mid X]\). Give \(Y\) an independent copy of
the shift and form \(V\) from \(Y,Y'\) as \(U\) was formed from \(X,X'\).
Then \(U,V\) are independent copies and symmetry gives
\[
 w=\mathbb E HU=\tfrac12\mathbb E H(U+V)
 \le\tfrac12\mathbb E|U+V|\le\sqrt{w/3}.
\]
Thus \(w\le1/3\) and \(P(h)\le2/3\).

Since \(X=T+e+d\) and \(T\) is uniform independently of the errors,
\(h\) averages \(g\) over this rounding noise. The pass probability
\(P(h)\) equals the pass probability for \(g\) with the shift perturbed
by the difference of two independent noises. Translating a uniform
interval by an integer \(u\) changes its law by total variation at
most \(|u|/L\). Two independent uniform integers on a grid of size
\(c\) have mean absolute difference \((c^2-1)/(3c)\), by summing
\(2j(c-j)/c^2\) for \(1\le j<c\). Consequently
\[
 P(g)\le\frac23+\frac{a+b}{3L}
 <\frac23+\frac1{384}+2^{-100}<0.66928 ,
\]
using \(b>\sqrt n\). No input split is needed to run the test.

The constant \(2/3\) is close to attainable on distinct-prime products.
Given that split, the sign
\(\operatorname{sgn}\cos(2\pi i/a)\operatorname{sgn}\cos(2\pi j/b)\)
for \(t=ib+ja\) descends to a function of the square because equal
squares only change the signs of the two coordinates. For a shift
\(s=Ib+Ja\) the correlation is \(v(I/a)v(J/b)\) with
\(v(x)=1-4\operatorname{dist}(x,\mathbb Z)\), by counting transitions
of each interval sign. The second factor is within \(2L/n\) of the
negative of the first since \(s/n\) is near a half-turn. The law of
\(I\) is within \(a/(4L)\) of uniform by counting each residue of
the consecutive shifts. The uniform mean of \(v(I/a)^2\) is
\(1/3+2/(3a^2)\). Thus the pass rate is at least
\(2/3+1/(3a^2)-a/(8L)-L/n\).

## Prime inputs and missing bits

Partition \(t/p\) into \(D=2^{100}\) equal half-open bins on the circle.
Let \(g(t)\) be the predictor and \(h(t)\) its mean on the bin of \(t\).
Replacing either factor in the correlation by its bin average costs
at most \(4\lceil p/D\rceil/L\) in correlation. For the other argument
fixed, all complete bins cancel and at most two partial bins contribute.
Replacing both gives
\[
 |P(g)-P(h)|\le 4\lceil p/D\rceil/L<2^{-77}.
\]
Let \(l(I)=\mathbb E[U\mid X\text{ in bin }I]\), with \(U\) formed
from \(h\). Then \(w=\mathbb E g(X)l(I_X)\) by bin averaging.

For \(s=1,2\) missing bits put \(M_0=2^s\). A bucket of retained bits
contains \(M_0\) possible integers \(x_0+\delta_i\), with \(x_0\) the
integer with the missing bits set to zero. The \(\delta_i\) run through
subset sums of the missing powers of two. In \(0,\ldots,p\) all
buckets are complete since \(2^m\mid p+1\). Discard the bucket containing
\(p\) and the one containing \(B\bmod p\) to avoid a missing label or
a zero root.

For a uniform bucket, mark slot \(i\) valid if
\((x_0+\delta_i-B)/A\) is a square, and choose either root uniformly
and independently for each valid slot. Write \(B_i\) for validity and
\(I_i\) for the bin of the chosen root. At this bin resolution the
joint law is within \(2^{-1000}\) in total variation of independent
fair validity bits and independent uniform-residue bins, with the
discarded buckets included in the error. A proof follows below.

Each valid slot supplies two roots. One common sign applies to the
whole bucket. Averaging over all roots and bounding this sign by one
therefore gives
\[
 w\le \frac{2}{M_0}\mathbb E\left|\sum_i B_i l(I_i)\right|+2^{-990}
 \le \frac{2}{M_0}\mathbb E\left|\sum_i B_i U_i\right|+2^{-990}.
\]
The first inequality uses the independent law and absorbs the
\((p+1)/p\) normalization. In the second, sample an independent shifted
pair conditioned on each first bin. Jensen's inequality allows
replacing each conditional mean by its draw. Now the \(U_i\) are
independent copies of the symmetric variable \(U\).

Take \(W\) to be the sum of the first \(M_0/2\) terms \(B_iU_i\).
The other half is an independent copy. We have
\(\mathbb E W^2=M_0w/4\) and \(\Pr(W=0)\ge 2^{-M_0/2}\).
The quantile bound gives
\[
 w\le K\sqrt w+2^{-990},\qquad
 K^2=\frac{4(1-2^{-3M_0/2})}{3M_0}.
\]
Using \(2K\sqrt w\le K^2+w\) proves \(w\le K^2+2^{-989}\).
The two values of \(K^2\) are \(7/12\) and \(21/64\).
Combining the bin error and \(P(h)\le(1+w)/2\) proves the table.

### Why the bucket bins behave independently

Since \(-1\) is a nonsquare, the invalid slots can be assigned uniform
roots of the negatives of their values. Fix any choice of signs
\(\eta_i\in\{1,-1\}\) for the slot validities. Count points on
\[
             t_i^2=\eta_i(x+\delta_i-B)/A,\qquad 1\le i\le M_0.
\]
The distinct linear factors have independent square classes over
\(\overline{\mathbb F}_p(x)\), by the valuation at each individual
zero. This gives a geometrically connected cover of the \(x\)-line
of degree \(2^{M_0}\). It is smooth on the affine part by the Jacobian
criterion, since at most one root vanishes. There is ramification
of index 2 over each of the \(M_0\) distinct zeros and at infinity.
At infinity ratios of the linear factors have local square roots
over the algebraic closure. There are \(2^{M_0-1}\) geometric points
above infinity. Riemann–Hurwitz gives
\(2g-2=2^{M_0-1}(M_0-3)\), so \(g=0\) or \(5\).

Every nonzero linear combination of \(x,t_1,\ldots,t_{M_0}\) is
nonconstant by the independent sign flips. Its poles are at infinity
of order at most two, since \(x\) has order two and each \(t_i\) order
one there. A pole of positive order below \(p\) excludes an
Artin–Schreier phase. The standard Weil bound for additive character
sums on a curve bounds the sum on the affine part by
\((2g-2+3\cdot2^{M_0-1})\sqrt p\le32\sqrt p\). Here each puncture
costs one plus the pole order, including the punctures where the phase
is regular. At zero frequency the Hasse–Weil bound gives \(p\) with
error at most \(32\sqrt p\) after omitting infinity.

Insert the base mask on \(x\) and one bin indicator on each \(t_i\).
Each bit condition below \(m\) is a dilated interval as in the
[power calculation](power_readout.md). Each interval has normalized
Fourier absolute sum below \(2^{29}\). By expansion the point count
for any fixed validity pattern and bin tuple is
\[
 \#\{x\text{ in the base mask}\}\prod_i \frac{\#I_i}{p}
       + O(32\cdot 2^{29(s+M_0)}\sqrt p),
\]
where the displayed error can be taken with constant one before
discarding the exceptional buckets. Each regular bucket of this
pattern contributes \(2^{M_0}\) root tuples before bin constraints.
Divide by that multiplicity and the bucket count \((p+1)/M_0\).
The base mask has that same count, since \(p\) has all low bits set.
Summing over at most \(2^{M_0}D^{M_0}\) choices costs less than
\(2^{640}/\sqrt p\) in total, including the exceptional points.
This is below \(2^{-1000}\) at the target width.

## Constructions and exact controls

Reinsert each possible missing-bit pattern, undo the affine map,
compute \(r=z^{(n+1)/4}\bmod n\), and keep only labels with
\(r^2=z\bmod n\). Skip the label \(n\). Return the sign of the sum of
\(\operatorname{sgn}(v(r/n))+v(r/n)\) over the retained roots, taking
positive at a tie. This is a deterministic function of the retained
bits, including on composites.

For an independent uniform angle \(x\), \(v(x)\) is uniform on
\([-1,1]\). Condition on a particular valid slot with
\(v(x)=\sigma d\), \(0\le d\le1\), \(\sigma\in\{-1,1\}\).
The conditional mean of the returned sign is \(\sigma H(d)\) with
\[
 H_2(d)=(1+d)/2,\qquad H_4(d)=(21+27d+3d^2-2d^3)/64 .
\]
To see this, take a positive focal slot. For zero, one, two or three
other valid slots the mean is respectively \(1,d,1/2,3F(d)/4\), where
\(F(d)=((1+d)^3-3d^3)/6\) is the chance that two independent uniforms
on \([0,1]\) minus a third are below \(d\). The last case follows by
grouping the eight sign patterns according to the number of positive
votes. Averaging over the binomial count gives the formulas.

For precision, couple the actual bins to independent continuous
uniform bins at extra cost at most \(M_0 D/p\). Each vote changes
by at most \(4/D\) inside a bin since the sign jumps are bin boundaries.
Given any nonempty validity pattern the ideal sum has density at most
\(1/2\) by convolution. The chance of a decision change is at most
\(4M_0/D\) plus the coupling error. Weighting by the number of valid
slots relative to the mean costs a factor of at most two. Testing
against any bin weights of modulus at most one as in the upper bound
therefore shows that the bin means \(h\) differ in mean absolute value
from \(\sigma H(d)\) on the residue grid by less than \(2^{-90}\).
Here each profile varies by at most \(4/D\) inside one bin, and the
grid bin probabilities differ from the continuous ones by at most
\(D/p\) in total.

Each profile changes sign under a half-turn, has absolute value at
most one and total variation at most four. The integral of its square
is \(7/12\) or \(90389/286720\) by integrating \(H(d)^2\).
A translation by \(u\) changes the profile by at most \(4|u|\) in
integrated absolute value. The grid error for a product of translated
profiles is at most \(8/p\) by total variation. Using
\(|S/p-1/2|\le L/(2p)\) gives the stated \(2^{-19}\) tolerance after
including the bin errors.

The [replay](erased_bits.py) checked every sign table modulo 15 over
all even lengths, 448 cases, comparing explicit rounding with sliding
sums. On the two larger semiprimes the CRT example passed about
66.65% and 66.35%, checked independently from the two triangular
correlations. The six small primes used the wider \(L=(p+1)/32\).
Across all 56 single-bit masks the rates were 76.60%–79.67%.
Across all 240 double-bit masks they were 63.64%–66.42%.
The [record](erased_bits.json) counts 3,991,858,016 pairs by prefix
sums, with direct enumeration on the first prime. Every prediction
was checked by a separate enumeration of preimages. The first run
took 1.70 seconds on a low-priority CPU thread.

    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B erased_bits.py
