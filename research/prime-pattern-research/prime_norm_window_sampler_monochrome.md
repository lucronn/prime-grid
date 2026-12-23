# Two signed rank sums on supplied color lists

One synthetic row of 32,767 slots took **3.996087 process seconds**
in the [C pilot](prime_norm_window_sampler_monochrome.c). It read
153,349,560 generated entries and evaluated a sum over 89,776,956,707
included pairs. The missing operation is supplying those lists for
the actual slots. A supplier that discloses each list length already
supports a simpler screen with a higher conditional probability floor.

| Hypothetical input delivered within the calendar | Conditional one-year lower bound |
| --- | ---: |
| One bit per slot saying both lists consist solely of the constant | .55117096 |
| Both sorted signed lists per slot, with the caps below | .50611555 |

The [replay](prime_norm_window_sampler_monochrome.py) uses the
[300 cubic rows](prime_norm_window_sampler_cubic.md) and their
Dirichlet GRH supply assumption, three primary proofs, one independent
replay, the earlier proof timings and 75 reserve days. After charging
the optional first screen through \(2^{32}\), both input services
have 7,199,776.88 seconds, or 23,999.25 seconds per row and .73242153
seconds per raw slot. These are price ceilings. Neither acquisition
service has a measured implementation.

## What the lists reveal

Use \(K=2^{219000000}, W=2^{20}, z=2^{109499900}, L=\log z\).
All eligible indices are coprime to the wheel modulus \(m\).
Color the primes above \(W\) through \(2^{46800}\) red and
those above \(2^{46800}\) through \(z\) blue. For each slot suppose
each color supplies one entry for every squarefree index through
\(z\) of that color supported at the slot, including 1. Each
squarefree \(d\le z\) then has exactly one representation \(ab\)
with red \(a\), blue \(b\), and \(\mu(d)=\mu(a)\mu(b)\).
The hypothetical records need only signs and rounded coordinates.
Order equal coordinates deterministically before any random seeds
are drawn.

A prime index appears by itself in its color. Thus both lists
are singletons exactly when no nonconstant index through \(z\)
occurs. Mark these slots and choose the first marked position in
each nonempty row. Count a row as a win only for a lone mark that
is prime. Charge every other nonempty row as a failed proof.
Use the first three nonempty rows in independent uniform order.

The [Möbius harmonic score](prime_norm_window_sampler_implicit.md)
is one at every mark. Its second moment bounds the mark probability
by \(c=(1+2^{-122})/(V_-L)\), with \(V_-=.04049846092781\).
Given a prime at another position, use \((1+2^{-20})c\)
by the [conditional line bound](prime_norm_window_sampler_bulk.md).
For \(w=32767\) and the earlier prime lower bound \(\rho\), use
\[
 p=w\rho(1-(w-1)(1+2^{-20})c),\qquad q=wc .
\]
The [degree-four minorant](prime_norm_window_sampler_order.md)
at \(p,q-p\) gives gross success above .55327297. Subtract
\(.002102+2^{-60}+10^{-9}\) for execution and tape. This price
assumes timely flags and requires 219,000,288 random input bytes.
If the only delivery guarantee concerns complete lists under
the storage or input caps, also debit any corresponding service
failures. A useful further experiment needs an aggregate that
can be obtained more cheaply than these flags.

## Packed arithmetic and inclusion

Let \(R=2^{24}, Q=2^{64}, D=L+\gamma\). Store
\(A_a\) within one unit of \(RQ\log(a)/D\) with exact zero for
the constant, and likewise \(B_b\). Each coordinate has 88 bits.
Include a pair if
\[
 A_a+B_b\le\lfloor RQL/D\rfloor+2
 =309485007467713175971994704.
\]
This includes every true pair. Extra pairs have
\(z<ab\le z\exp(4D/(RQ))\). For a fixed slope, a given integer
\(d\) coprime to the wheel hits with probability at most
\(1/d+1/K\). Count each integer in this short interval once and use
\(e^t-1\le 2t\) for \(0\le t\le1\). Across \(N=9830100\)
positions the extra-pair debit is at most
\(N(8D/(RQ)+1/z+2z/K)<2^{-35}\). Analyze the ideal true pairs
before debiting this event.

Per color and row take independent uniform 128-bit words \(c,h\)
and form the high 64 bits of \(c k+h\bmod 2^{128}\).
Here \(k=2^{36}i+j\) for slot \(i\) and ascending ordinal \(j\)
in that color. Under the total input cap the ordinals fit. For
the ideal uncapped model extend larger ordinals by fresh independent
words. Distinct ordinary keys give pairwise independent high words
since the first residue is uniform independent of \(c\), and the
second, conditional on the first, is uniform on a coset of stride
dividing \(2^{64}\). Given lists, write \(u_a,v_b\) for these
integers. The offsets \((u_a+v_b)\bmod Q\) are uniform and pairwise
independent even with a shared endpoint, by conditioning on that
endpoint. Two 15-bit mask words per row and 512 seed bits bring
the random input to 219,020,613 bytes.

For an included pair use its product sign times
\[
 T_{ab}=\left\lfloor R+
 \frac{(u_a+v_b)\bmod Q-A_a-B_b}{Q}\right\rfloor .
\]
The mean is \(R-(A_a+B_b)/Q\) and variance at most \(1/4\).
The constant pair always has weight \(R\). Split
\(u_a-A_a=Qc_a+p_a,\ 0\le p_a<Q\), and likewise for blue.
Then
\[
 T_{ab}=R+c_a+c_b+[p_a+p_b\ge Q]-[u_a+v_b\ge Q].
\]
Index the shorter input ascending and traverse the other descending,
keeping each color's original ordinals and seeds. At each step
insert every newly included point from the shorter input. Maintain
the signed count and signed sum of its constants \(c_b\). Two
Fenwick trees give the signed suffix ranks for the two carries.
Each query resolves equality by scanning just the boundary bucket.
Zero addends have zero carry. The low 26 bits suffice for the
[admission logic](prime_norm_window_sampler_admission.md) including
negative sums. The pilot computes the masked root and retains the
slot residues for follow-up decisions.

### Concealing slot names

On two synthetic slots use positive mask signs and include the
constant in both colors at both slots. Give each color one negative
entry, with coordinate \(RQ/8\) for red and \(RQ/4\) for blue.
These integer weights eliminate rounding randomness. Placing both
in the same slot gives total \(R\). Placing them in separate slots
gives \(3R/8\). The separate signed coordinate multisets agree
in both cases, yet the admission bit flips. This difference
survives the allowed \(1/32\) error in prime units.

More generally, suppose one fixed-length deterministic red message
must support every blue input on synthetic rows. Use the all-positive
mask, 16,384 distinct red locations among 32,767 slots, and one
blue location. With different locations the baseline is
\(32767R-16384(7R/8)-3R/4\), congruent to \(R/4\) modulo \(R\).
At a shared location the mixed pair adds \(5R/8\), flipping the
bit. Any two different red sets are distinguished by a blue query
at a location in their symmetric difference. Thus the message
must distinguish all sets, costing at least
\(\lceil\log_2\binom{32767}{16384}\rceil=32760\) bits. This is
a worst-case one-way statement for arbitrary synthetic lists.
Joint access, input-specific arithmetic structure and average-case
error remain open.

## Score bound

For true pairs first use deterministic coefficients
\(\mu(d)(\log(z/d)+\gamma)/D\). In the
[orthogonal projection calculation](prime_norm_window_sampler_stair.md)
the harmonic denominator changes by at most \(1/z\), and the
log numerator has the same bound as there. In units of the
projection argument take
\[
 \eta=\sqrt{1-\frac{\exp(-2^{-20})}{1+251/L}}+2^{-40}
 +.041\sqrt{(1+251/L)(.04101)^2+(530000\log2+1)/L}.
\]
The coefficient at 1 stays one, so the residual is orthogonal to
the minimum-norm vector. The second moment, also conditional on
a different position being prime, is at most
\(u_0=(1+2^{-20})(1+2^{-122})(1+\eta^2)/(V_-L)\).

Coordinate error costs at most \(2/(RQ)=2^{-87}\) per active
pair in prime units. Apply the [active divisor second moment and
first moment](prime_norm_window_sampler_bulk.md) and the pairwise
independence of the centered rounding errors to obtain
\[
 u=\left(\sqrt{u_0}+2^{-87}\sqrt{2(1+L)^3}\right)^2+
 \frac{.041(L+251)}{4R^2}<3.281023\cdot10^{-7}.
\]
Use the [same admission rule](prime_norm_window_sampler_admission.md)
with \(1/32\) aggregate tolerance, 32 follow-up rows and quartic
roots \(10,11,17,18\). The win and loss bounds are .0032614324
and .0082341926, respectively. The gross floor exceeds .51591603
and the admission overflow debit is below .00371532. Subtract
the common execution and tape losses, extra-pair debit and the
workload debits below.

## Input and query caps

Write \(A,B\) for the two list lengths including 1. By the
[Rosser–Schoenfeld product estimates](quadratic_line_radius_strip_square_budget.md)
with \(t=46800\log2,\ V_+=.04049846092782\), the two reciprocal
sums are bounded by
\[
 U=V_+e^\gamma(t+1/(2t))<2339.869,\qquad
 J=(L+1/(2L))/(t-1/(2t))<2339.742.
\]
The expected lengths differ from the actual reciprocal sums by
at most \(z/K\) each. For a single slot
\(\mathbb E AB\le UJ+z^2/K\) by disjoint alphabets. Also
\(\mathbb E A^2\le U^3+z^2/K\) by expanding the two index
choices at each prime and using \(1+3/p\le(1-1/p)^{-3}\).
The blue bound uses \(J\).

For distinct positions \(i,j\) in a row the map
\((x,y)\mapsto(x+iy,x+jy)\) is invertible modulo the least common
multiple of any two eligible indices, since \(|i-j|<W\).
For indices \(a,b\) and modulus \(l=[a,b]\), the joint upper
bound is \((1+l/K)^2/(ab)\le1/(ab)+3/K\). Each individual
probability is at least its reciprocal minus \(1/K\), so the
covariance is at most \(5/K\). Four color combinations and all
ordered slot pairs cost less than \(20N^2z^2/K\). Different rows
are pairwise independent in the ideal box. Since \(z^2/K=2^{-200}\),
the total input has mean below 46.002 billion and variance at
most \(N(U^3+J^3+2UJ+1)\). Cantelli at 62 billion costs less
than .000983335. Requiring \(\min(A,B)\le2^{27}\) at every
slot costs at most \(N(UJ+1)/2^{54}<.002987429\).

In each slot choose \(M\) the next power of two at least the
shorter length and at least two. A boundary visit requires the
stored word and the negative query addend modulo \(Q\) to agree
in the top \(\log_2 M\) bits. Include zero queries in this
upper bound. Conditional on the lists the indicators per tree
are pairwise independent with probability \(1/M\), including
shared endpoints. Subtracting a fixed coordinate preserves the
uniform pair law. Within either tree the mean and variance are
thus at most 62 billion on the input cap. Chebyshev charges both
trees together at most .0000124 for crossing 62.1 billion visits
apiece. The two trees need no independence from each other.

The 62 billion cap at 12 packed bytes per entry permits 744
decimal GB of cumulative traffic before headers. It requires
8,612 records and 17,251 boundary visits per second if the full
calendar is available. At the shorter-list cap the two shared
arrays of 32-byte nodes and 16-byte buckets need about 6.45 GB,
plus buffering and other state. The pilot uses bounded synthetic
arrays through 16,384 entries per color. A streaming implementation
at the larger caps would need wider length and ordinal counters.

## Controls and timing

The pilot matched direct evaluation on 512 synthetic slots,
669,561 contributing pairs and 180,334 carry equalities. At
1,048,576 total inputs the measurements were

| Entries per color and slot | Slots | Included pairs | Boundary visits | CPU seconds |
| ---: | ---: | ---: | ---: | ---: |
| 32 | 16,384 | 8,650,752 | 540,911 | .021243 |
| 256 | 2,048 | 67,371,008 | 526,246 | .022871 |
| 2,048 | 256 | 537,133,056 | 525,140 | .025792 |
| 16,384 | 32 | 4,295,229,440 | 525,610 | .030537 |

The full row at 2,340 entries per color gave 43,826,889 visits,
checksum 0b50804c and root residue 64,003,023. Repeating that
synthetic shape 300 times projects to 1,198.83 CPU seconds.
The timing includes a synthetic generator with regular coordinate
spacing. The 192-bit replay checks six offset joint laws, 256
two-bit carry cases including 96 ties, 16 singleton controls,
the concealed-slot example and the probability arithmetic. The
initial scalar cutoff check, compile, both C runs and two replays
together took 5.20 CPU and 5.46 summed wall seconds with peak
RSS 73,285,632 bytes.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 cc -O3 -Wall -Wextra -Werror -std=c11 prime_norm_window_sampler_monochrome.c -o /tmp/prime_norm_window_sampler_monochrome
rtk proxy /usr/bin/time -l nice -n 19 /tmp/prime_norm_window_sampler_monochrome
rtk proxy /usr/bin/time -l nice -n 19 /tmp/prime_norm_window_sampler_monochrome --row
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_sampler_monochrome.py
~~~
