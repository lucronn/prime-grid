# When testing fewer valuation layers can save work

## Protocol · December 20, 2026

The [merged check](prime_norm_window_wheel_quarticaxis.md)
looks at some of the binary representations and adds
a ternary coefficient. Compare against a single
ordinary parity on the **same** inputs, and price the
cost of literal second-coordinate probes. The agent
predicts the fraction of probes on an axis equals its
prime mass. Derive a soundness criterion for every pair
of masks and an adaptive coverage bound that permits
nonlinear tests, exact counts and pre-existing screening
information. Treat contiguous low layers and sparse
lists on equal terms. Establish the necessary joint
valuation law, without assuming independent norm forms.

Use the fixed progression \(N=1\bmod32\). Label layers
by \(j=\nu_2(b)\) in \(x^2+2b^2\) and
\(j=\nu_2(y)-1\) in \(x^2+y^2\). Start at layer one.
Check all 16 masks of \(1,2,3,\ge4\) on each axis.
Try to prove the prime share is \((ab+uv)/2\)
and the distinct-product share is
\(u(1-u)v(1-v)/2\) when both parities must be one.
Here \(a,b\) indicate first-layer selection and \(u,v\)
are the conditional selection fractions on higher
layers. The analogous single-axis error prediction is
\(\alpha(1-\alpha)\) at prime coverage \(\alpha\).
Check these fractions by exact finite group counts
and require counterexamples to independence of the axes
and to varying both higher masks while keeping zero
squarefree error. For arbitrary finite congruences keep
the prime-factor exclusion list fixed in the limit.

Compare counts on the earlier overlap through \(2^{18}\)
and a disjoint continuation through \(2^{20}\) using
positive norm coordinates, sieve labels and factorization
of the toy integers. Check the ternary-assisted wider
detector from the previous replay, the two high tails,
the first layers, the unrestricted counts, and the
two-odd-prime leak at 6,273. Validate the ordinary and
high-tail error sets without a probabilistic screen.
Treat the degree-25 computation as free for a lower
cost bound and also count its literal pair probes.
Charge the exact M4 process time, and keep the physical
projection unchanged absent a fast scalar reader.
No GPU, cloud work or large integer expansion.

## The full count wins under literal coordinate probing

On primes in a fixed class one modulo 32, the two wider
binary lists plus \(C_{25}\) retain \(5/8\) of primes.
They cost \(7(1+\sqrt2)/8\) times the full Gaussian
second-coordinate scan, even before the third count.
This gives **3.379899 times** as many probes per hit.
No gain is available by adapting those valuation lists
alone. This conclusion prices distinct second-coordinate
trials, allowing free reuse and arbitrary postprocessing.
It leaves implicit evaluation of many terms at once open.

### The joint distribution of the two valuations

Use \(D\) for the ring of integers of \(\mathbb Q(\sqrt{-2})\)
and \(G\) for the Gaussian integers. For a split prime
let \(a+b\sqrt{-d}\) generate one prime ideal, with
\(a\) odd, and take the index of the slope \(s=b/a\)
in the two-adic integers. In the Gaussian case choose
the associate with even imaginary part. The slope law
after removing odd rational scalar units is
\[
            (s,t)\longmapsto (s+t)/(1-dst).
\]
In \(D\) all integral slopes occur, in \(G\) all even
ones. Doubling increases the valuation by one, so the
elements \(1+\sqrt{-2},1+2i\) respectively generate
every finite slope quotient. In additive index coordinates
\(n_D,n_G\) this identifies the inverse limits with
\(\mathbb Z_2\). Conjugation negates the index. In either
case its valuation equals the layer number \(j\)
specified above. At primes one modulo eight both
indices are even; put \(J_D=n_D/2,\ J_G=n_G/2\).
The layer is now \(1+\nu_2(J)\).

For clarity about the arithmetic input, these groups
are quotients of the dyadic ray groups over the two
class-number-one rings. At finite precision divide
local units by global units and odd scalar units.
For the Gaussian case the choice of odd real coordinate
removes the unit \(i\). The corresponding fields are
Galois over the rationals, with conjugation acting by
inversion. Use the compositum of both towers and
the dyadic cyclotomic field, always at finite precision
before taking a limit. The intersection with any odd
cyclotomic field is trivial by disjoint ramification
and the discriminant bound for number fields. Finite
prime exclusions and any fixed coprime odd congruence
therefore do not affect the following proportions.

Let \(c\) be complex conjugation and \(u\) a lift of
Frobenius at 5 oriented so that its Gaussian rotation
is 1. On \(D\) it is a reflection. The product \(cu\)
is a rotation of odd index there, since its cyclotomic
class is 3 modulo eight and such split primes have an
odd second coordinate. For \(c_j=u^jcu^{-j}\), the
two elements \(c_0c_1,c_0c_2\) have trivial cyclotomic
character. In \((J_D,J_G)\) coordinates their translations
are \((\eta,-1),(0,-2)\) with \(\eta\) odd. Indeed
\(u^2\) acts trivially on the first tower and the
first product acts there as \((cu)^2\). They generate
all translations with the two parities equal.

By the [first-layer reciprocity rule](prime_norm_window_wheel_quarticrayspin.md#what-partial-parity-detects-on-actual-integers)
the only admissible pairs have
\[
 J_D+J_G=[p=9\bmod16]\pmod2 .
\]
Chebotarev and the translations give the uniform law
on precisely that coset at every finite depth. Statements
about valuations ignore the orientations. An infinite
list of layers follows by truncation since the marginal
tail above layer \(j\) has mass \(2^{-j}\). In particular
the chance of layer \(j\) is \(2^{-j}\), exactly the
fraction of probes in that layer on each axis.

### Rates for one and two masks

All probabilities below condition on a fixed product
or prime class one modulo 16. For product probabilities
draw two distinct primes independently up to the same
increasing bound. As in the
[earlier trace calculation](prime_norm_window_wheel_quarticsemiprime.md#quantitative-cost-of-using-one-coefficient)
the limits also apply to increasing bounds on the product.

For a single mask of mass \(\alpha\) among primes,
the odd-count error on products is exactly
\(\alpha(1-\alpha)\). The two factors split on that
axis with probability \(1/2\). Given splitting,
their indices \(n_1,n_2\) have matching parity, even
or odd with equal probability. Indeed the two possible
split residues modulo eight have those parities;
the half-index is uniform in either case. For the odd
case this follows from the same translations in that
single ring. The two product representations have
half-indices \((n_1+n_2)/2,(n_1-n_2)/2\), independent
uniform two-adic integers by the inverse linear map.
Exactly one must hit. In particular any nonconstant
mask has false positives arbitrarily far out. The
same construction can prescribe any two distinct
layers of a product. Along an accepting prime path
using only exact counts on one axis, an unqueried
second layer could therefore hide the extra term of a
semiprime. An all-zero path is matched by inert pairs.

For two masks, the indicators \(a,b\) on the first
layer and the conditional shares \(u,v\) above it give
\[
 \Pr(\text{both odd}\mid\text{prime})=(ab+uv)/2,
 \quad
 \Pr(\text{both odd}\mid\text{distinct product})=
                  u(1-u)v(1-v)/2.
\]
For primes the two indices are both odd or both even,
with independent higher digits. For products both
factors split on both axes with probability \(1/4\).
Conditional on that event, each is one modulo eight,
and both residues are 1 or both 9 modulo 16 with equal
probability. The four half-indices are therefore uniform
subject to just one even-total parity constraint.
On each axis take their sum and difference. Together
these are uniform on the lattice where all four
outputs have the same parity, by inversion via halving.
In the odd half all products are first-layer pairs.
In the even half divide by two to get four independent
uniform indices. This gives the displayed result.
The prime-researcher agent independently checked the
normalization and the factor \(1/2\).

Hence both parities together reject every squarefree
composite exactly when at least one mask is constant
on the layers above the first. For sufficiency, the
existence of both representations forces all factors
to split on both axes. Then both the total count
and the first-layer count are even on either axis
at a squarefree composite: every choice of local
conjugates preserves the first bit. A constant-tail
mask is a linear combination of those counts.
Necessity follows from the positive product error.

### An adaptive cost bound

Fix any finite policy of queries to the two lists,
including exact counts and nonlinear choices. Give it
the fixed congruences and finite sieve history for
free. A policy sound on squarefree inputs must reject
its all-zero transcript, by pairs of primes seven
modulo eight. Write \(f_D,f_G\) for the union fractions
on that path. A recovered prime has a first nonzero
reply, hence its representation occurs in one of the
two unions. The recovered fraction \(\rho\) satisfies
\[
          \rho\le f_G+f_D\le f_G+\sqrt2 f_D .
\]
The right side is the literal cost relative to all
\(\sqrt N/4+O(1)\) Gaussian trials. The second form
needs \(\sqrt N/(2\sqrt2)+O(1)\) trials, and
the second addends \(16w^2,8z^2\) never coincide
at positive indices. This model counts one test of a
distinct residual square as one probe.

The all-zero path occurs at density one among all
integers in the fixed progression, also after fixed
screening and conditioning on squarefreeness. An odd
multiplicity of any prime seven modulo eight excludes
both forms. For any finite set of fresh such primes
the fraction avoiding even just multiplicity one
is \(\prod(1-1/p+1/p^2)\) by CRT, tending to zero
as the set grows by divergence of the reciprocal sum.
Squarefree integers have positive density in the
unit progression. Thus the cost per retained prime
cannot improve in this model even when all duplicate
probes and all other work are free. This is a statement
about complete progressions. No distribution on the
sparse physical quartics is used or implied.

### Exact counts with and without repeated factors

For a nonsquare \(N=1\bmod8\) both full ordinary counts
have parity \(\tau(N)/2\) by the
[three-form calculation](prime_norm_window_wheel_quarticthreeforms.md).
They detect precisely \(N=p m^2\) with \(\nu_p(m)\)
even. Requiring both **unbounded high tails** to be
odd detects exactly the same shape with \(p=1\bmod16\)
and both first-layer prime tags zero. To see this,
subtract the first layer from each full count. If
the full parity is zero, the two first bits cannot
both be one: existence in both rings requires all
odd-multiplicity primes to split in both, and on
those primes the two-factor exceptions are impossible.
Otherwise use the [ordinary cofactor rule](prime_norm_window_wheel_quarticsemiprime.md)
and the two prime tags, which are opposite at
\(p=9\bmod16\). Thus testing the first pair and the
two high tails covers all primes one modulo 16,
admitting just the \(p=1\bmod16\) part of the full
ordinary errors.

Finite truncation can introduce other errors. I first
expected \(6273=3^2\cdot17\cdot41\) to pass the merged
test. Its Gaussian second coordinates are 48 and 72,
so both selected layers cancel. It passes the individual
orientation test. The corrected replay found a genuine
merged example \(147969=3^2\cdot41\cdot401\) and the
disjoint example \(273249=3^2\cdot97\cdot313\).
Each case contains two odd multiplicities.

## Cost and controls

For primes one modulo 32 the first two pure quadratic
bits of the two axes indicate layer two. By the
[cyclotomic constraint](prime_norm_window_wheel_quarticnormal.md)
\(C_{25}=1\) precisely on the joint first layer
or when exactly one axis has layer two. Thus even
with all layers its coverage is \(3/4\). Restricting
both to layers one through three gives \(5/8\); the
two new orientations contribute \(1/8\).
Allowing one layer two and the other from three
through \(H+1\) contributes \(1/4-2^{-H-1}\).
In each case the density is on the given prime
progression, with no assumption about transfer.

| Method | Probe units before ternary | Prime share | Cost divided by share |
|---|---:|---:|---:|
| Full Gaussian | 1 | 1 | 1 |
| Two first layers | 1.207107 | .5 | 2.414214 |
| Two unbounded high tails | 1.207107 | .5 | 2.414214 |
| Merged layers 2 and 3, plus \(C_{25}\) | .905330 | .125 | 7.242641 |
| Merged layers 1 to 3, plus \(C_{25}\) | 2.112437 | .625 | 3.379899 |

Direct positive odd \(z,w\) enumeration in
\(x^2+8w^2+16z^2=N\) would add
\(\pi N/(128\sqrt2)+O(\sqrt N)\) probes, from
the area of the quarter ellipse on the odd grid.
For \(N=2^{4a}+2^{3a}+2^{2a}+1\) at heights 8 and
12, the wider method including that term costs
4,560.56 and 1,164,819.44 full Gaussian scans.
The replay sums the exact lengths of those rows
without visiting the individual pairs.

The [checks](prime_norm_window_wheel_quarticmasklaw.py)
used 32 joint prime states, 2,048 product states,
128 single-axis split states and all 256 pairs of
masks. Exactly 112 mask pairs had zero product error.
The arithmetic check used direct binary representation
counts and a compressed carry-free ternary convolution.
Entries below are prime hits and composite hits, in that
order, on nonsquares one modulo 32 before any sieve.

| Test | Through 262,144 | 262,145 through 1,048,576 |
|---|---:|---:|
| Available | 1,428 / 6,700 | 3,705 / 20,807 |
| Full ordinary | 1,428 / 457 | 3,705 / 1,146 |
| First pair | 718 / 74 | 1,844 / 158 |
| High tails | 710 / 48 | 1,861 / 131 |
| Merged wider | 903 / 150 | 2,320 / 382 |
| Merged higher | 185 / 62 | 476 / 151 |

The wider method admitted five and 25 composites
respectively with two odd multiplicities. Neither
merged method admitted a squarefree composite.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u prime_norm_window_wheel_quarticmasklaw.py
~~~

Two low-priority M4 runs including the corrected check
used 1.35 CPU and 1.79 wall seconds, peak 32,882,688 bytes.
No GPU, cloud or physical verdict. Retain the
[269,031.04-year projection](prime_norm_window_wheel_quarticturn.md)
at .500091001 including proof and independent replay.
Next bound the cost of the actual modular rectangles
when each prefix can choose a different lift depth.

