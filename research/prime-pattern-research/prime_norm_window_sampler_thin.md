# First four marks on short cubic segments

At screening exponent 31 million, **10,616,832 positions and 93
binary replies** give a conditional discovery floor above .50020819.
The [one-cubic schedule](prime_norm_window_sampler_project.md)
used 67,108,864 positions. The new sample has 162 short cubic
segments and one small random displacement between successive
coefficient vectors. It uses the first four marked positions in
order. With 168 segments, an optional shared 34-bit projection
clears .50139963 even after charging every possible false acceptance.

This reduces the required number of positions. Each reply still
requires a nonlinear aggregate over a large arithmetic screen.
No generation method has met the remaining calendar.

At the slower end of the earlier T4 extrapolation, the four
primaries and replay alone require over 346 days. With 75 days
reserved, [two attempts](#two-or-three-attempts-at-the-slower-rate)
at exponent 70 million give a conditional .50260362 floor
and leave 7,004,379 seconds for acquisition. Even after charging
the initial screen and a separate millisecond per linear
operation, 3,433,884 seconds remain for 48 binary replies
and all other work.

## Candidate law

Use the [ternary wheel](prime_norm_window_sampler_origin.md),
\(W=2^{20}, K=2^{219000000}\) and initial independent uniform
coefficients \(a,b,c,d\) in \([0,K)\). On segment \(s\) take
\[
 n_{si}=o+m\{s\,2^{50}K+a+(1+b)i+ci^2+di^3\},
 \qquad 0\le i<w\le2^{16}.
\]
Use fewer than 1,024 segments. Each polynomial increases strictly
and its variable part is below \(2^{50}K\). The successive ranges
are disjoint, with no prior exclusions. The earlier size proof
applies since \(m2^{60}K<2^{332192810}\). All labels are at least
100 million digits and qualify for the same deterministic proof
and independent replay. At fixed \(b,c,d\) each address has over
\(2^{218999976}\) prime choices of \(a\) under Dirichlet GRH.

Between segments use a fresh prime \(q\) uniform on
\([2^{56},2^{57})\). For each coefficient independently given
\(q\), draw \(u\) uniform in \([0,q)\), \(v\) uniform in
\([0,2^{36})\), and apply
\[
             a'=(a+\lfloor Ku/q\rfloor+v)\bmod K .
\]
All four coefficients use the same \(q\). The [rational shift
identity](prime_norm_window_sampler_rotate.md) gives
\(q(a'-a)=(u-q\,\mathrm{wrap})K+qv-(Ku\bmod q)\).
This specifies the changes with small words and the common
constant \(K\).

The walk preserves the uniform distribution on the four-dimensional
box. Its centered \(L^2\) norm is at most
\[
 \lambda=\frac{\lfloor219000000/56\rfloor}
 {2^{57}/(57\ln2)-1.25506\,2^{56}/(56\ln2)}
 +\frac{\pi}{2^{36}}<3.014\cdot10^{-9}.
\]
For any nonconstant character choose a coordinate of nonzero
centered frequency \(k\). Given \(q\), the multiplier factors.
The other coordinates have magnitude at most one, and the chosen
one has magnitude at most \([q\mid k]+\pi/2^{36}\) by the
rounding and jitter estimate. Average before bounding the
operator norm. Charge 4,096 independent 56-bit words for odd
denominator trials, discarding one bit per word, and four
192-bit words reduced modulo \(q\) for the numerators. Include
the jitter. At 28,786 bytes per transition the abort and finite
tape cost is below \(2^{-128}\) per transition.

## Queries and success criterion

A mark means no hit through \(2^\ell\). Partition the segments
in order into six equal groups of \(G\) positions. Each call
returns one bit indicating a nonzero number of marks modulo
\(B\) on a specified interval within one group.

Ask if the unexamined suffix gives a nonzero answer. On zero,
move to the next group. Otherwise bisect, querying the left
half and continuing there if nonzero, or in the right half
otherwise. Try the resulting address and resume just after it.
Stop on the first successful proof and replay or after four
attempts. A positive suffix needs at most \(\lceil\log_2 G\rceil\)
additional replies. At most five empty suffixes precede the
fourth positive suffix. With fewer successes one can afford all
six empty suffix replies. Thus the cap is
\(5+4(1+\lceil\log_2 G\rceil)\).

Credit only the event \(H_*\) that every group has fewer than
\(B\) marks and a prime occurs among the first four marks in
the whole list, taking all if fewer than four exist. On this
event the comparisons locate those addresses exactly. Inserting
a marked composite at any unmarked address can only decrease
the indicator of \(H_*\). The position of the first prime in
the list of marks can only move later, and an overflow persists.

This event can be tracked across segments with at most \(5B\)
live states. Track the number of earlier failed attempts from
zero to three or a success flag, and the current group count
from zero to \(B-1\). Continue checking overflow after a
success. Permanent failures need no continuation. Replace
transitions one by one with fresh uniform coefficient vectors.
At a cut each state's prefix probability given the left vector
and future acceptance probability given the right vector lie
between zero and one. Their centered norms are at most \(1/2\).
The resulting probability change for \(b_0\) segments is at most
\[
       (b_0-1)(5B\lambda/4+2^{-128}).
\]
This comparison concerns the specified event, even when
queries span many segments.

## Four-address probabilities

For a uniform segment use two active symbols, prime \(P\)
and marked composite \(F\), with an empty symbol elsewhere.
Set \(a_0=\ell\ln2,\ H=332192840\) and take \(V_-,V_+\)
from the [wheel calculation](prime_norm_window_sampler_log.py).
Use the two sides \(E^\pm\) of the [least-hit bound](prime_norm_window_sampler_mix.md)
at mesh index \(\lfloor218999000\cdot1024/\ell\rfloor\). Define
\[
 p_-=\frac1{V_+H\ln2},\quad p_+=\frac1{V_-(H-34)\ln2},
 \qquad
 m_\pm=\frac{(1\pm E^\pm)e^{-\gamma}}
             {V_{\mp}(a_0\mp1/(2a_0))},
 \qquad f_\pm=m_\pm-p_\mp .
\]
Use \(q_\pm=p_\pm+f_\pm\).

After fixing any active-symbol events at up to three addresses,
the [integer coefficient lines](prime_norm_window_sampler_cubicgate.md)
have directions given by the coefficients of
\(\prod_{j\ \mathrm{fixed}}(X-j)\). All earlier labels are
constant on each line. The new step is \(m\prod_j(i-j)\).
Every gap is below the wheel limit, so the prime support is
exactly that of \(m\). There are at most \(2^{48}K^3\) lines.
The additive errors, averaged over the box, are bounded by
\(2^{H/2+30+48}/K\) for primes and
\(2^{218999000+90+48}/K\) for marks, both below \(2^{-180}\).
The second estimate uses the finite interval form of the
least-hit result before conditioning or dividing by a prime
probability.

Thus for any \(r\le4\) active symbols at distinct named sites,
their joint probability lies between the products of the
corresponding lower and upper rates, allowing
\(\epsilon=2^{-176}\) on either side. Indeed each extension
multiplies the previous probability by a rate below .001 and
adds at most \(2\cdot2^{-180}\) by subtracting the prime
probability from the mark probability for \(F\). This argument
allows short lines and rare conditioning events.

## Comparing a segment to independent symbols

Replace one whole segment by independent symbols with probabilities
\(p_+,f_+,1-q_+\). Write \(\Delta\) for its true law minus
this reference law, and \(\delta_{it}\) for the point mass
on a word with just symbol \(t\) at \(i\). Let \(\delta_0\)
be the point mass on the empty word. Remove the first-order
terms by setting
\[
 R=\Delta-\sum_{i,t}\Delta(X_i=t)(\delta_{it}-\delta_0),
 \qquad t\in\{P,F\}.
\]
Conditional on all other segments, adding \(F\) to the empty
word can only hurt \(H_*\). The coefficient of this correction
is at most \(\epsilon\), so the loss is at most \(\epsilon\)
per \(F\) term. For \(P\) use \(p_+-p_-+\epsilon\).
The signed remainder has mass zero, hence costs at most half
its absolute mass.

For an exact word with \(k\le3\) active sites, expand the
requirement of emptiness at all others by inclusion-exclusion
through \(3-k\) further active sites. The constant and linear
terms in the difference are exactly those already removed.
For orders \(r=2,3\), the absolute differences summed over
all active symbols at a fixed set are at most
\(D_r=q_+^r-q_-^r+2^r\epsilon\). Each such set is used in
at most \(2^r\) choices of the original active subset.
At order four both omitted remainders have the same sign, so
their difference costs at most the larger bound. Summing over
symbols gives \(D_4=q_+^4+16\epsilon\). Each four-set occurs
in 15 proper subsets. The mass of words with four or more
active sites costs at most another \(\binom w4D_4\) for each
law, by the fourth factorial moment. In total the loss per
segment is bounded by
\[
 w(p_+-p_-+2\epsilon)+
 \frac12\left(\sum_{r=2}^3 2^r\binom wr D_r+
                         17\binom w4 D_4\right).
\]
Using the favorable sign of the first-order \(F\) terms
improves the earlier absolute comparison at 168 segments from
.50149340 to .50237619 after all charges.

## Schedule

For \(N=b_0w,\ T\sim\mathrm{Bin}(N,q_+)\) and
\(r=f_+/q_+\), the independent chance before overflow is
\[
 1-r^4-\sum_{j=0}^3\Pr(T=j)(r^j-r^4).
\]
Subtract \(6\Pr(\mathrm{Bin}(G,q_+)\ge B)\), the segment
comparison, the walk error and \(.002102+2^{-60}\). All
values below are conditional on Dirichlet GRH and completing
the work on time. The first row uses \(w=32768,\ B=16\)
and 97 replies. The others use \(w=65536,\ B=8\) and 93.

| Exponent | Segments | Positions | Net floor | Seconds per position |
| ---: | ---: | ---: | ---: | ---: |
| 29,900,000 | 576 | 18,874,368 | .50035234 | .16531 |
| 31,000,000 | 162 | 10,616,832 | .50020819 | .29468 |
| 31,000,000 | 168 | 11,010,048 | .50237619 | .28412 |
| 32,000,000 | 150 | 9,830,400 | .50378255 | .31834 |
| 34,000,000 | 132 | 8,650,752 | .50417402 | .36189 |
| 38,000,000 | 120 | 7,864,320 | .50862502 | .39818 |
| 44,000,000 | 114 | 7,471,104 | .51474807 | .41919 |
| 48,000,000 | 108 | 7,077,888 | .50575414 | .44253 |

For 168 segments the independent success is .5050554129.
The group, segment and walk charges are below .000202162,
.000370025 and .000005033. Use 114,307,262 tape bytes,
75 reserve days, 10,800 setup seconds, 120 input seconds,
.001 second per position and .25 second per transition.
Four projected primary proofs and one independent replay take
21,905,764.14 T4 seconds under the [existing price model](prime_norm_window_sampler_stages.md).
That leaves 3,128,264.06 seconds, or 33,637 whole seconds per
binary reply. Every unpriced cost including acquisition,
handling variable intervals, coefficient changes and handoff
must fit this amount.

An optional [shared random projection](prime_norm_window_sampler_project.md)
can use 4,428,572 base-128 digits and 34 projection rows.
Keep exact eligibility through \(2^{26}\). Its error for any
one nonempty tail is at most \(127\cdot4428572/2^{64}+2^{-34}\).
Charge all 11,010,048 positions, even the ineligible ones.
The chance of any changed mark is below .000976558. All
queries on the unchanged event give the same result, including
the adaptive decisions. This gives .50139963 net for 35,428,848
extra input bytes, assuming the enlarged input still fits the
120-second charge. It retains the [explicit expansion obstacle](prime_norm_window_sampler_project.md).

## Replay

The [script](prime_norm_window_sampler_thin.py) recomputed both
mesh arrays and matched the existing upper table. On two
seven-position groups with modulus four all 4,096 nonwrapping
panels returned the correct first four. Of 12,288 wrapped
panels, 11,098 disagreed. The observed maximum matched the
17-call cap. All 2,944 displacement identities passed. A toy
signed perturbation preserved 405 four-coordinate probabilities
exactly but changed the full law by \(1/65536\) in total
variation. All 405 additional false-mark controls passed.
Three probes and two replays used 3.80 M4 CPU seconds, 3.95
summed wall seconds and 87,310,336 bytes peak RSS. The final
replay took .83 CPU seconds. All checks were synthetic and
offline, with no production data or accelerator work.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_sampler_thin.py
~~~

## Two or three attempts at the slower rate

Use \(k\in\{2,3\}\) primaries and \(g\) groups, with
\(G=N/g\) positions per group. Use the same order and charge
all groups reaching \(B\) marks. The query cap is
\(g-1+k(1+\lceil\log_2G\rceil)\). The walk has \((k+1)B\)
states. Use the earlier success expression with the powers
and sum ending at \(k\) and \(k-1\) respectively, and charge
\(g\Pr(\mathrm{Bin}(G,q_+)\ge B)\) for overflow.

### Comparing two specified positions

When replacing independent segments by their product-symbol
references, replace the rightmost segment first. At each
replacement, the future then has independent symbols with the
upper rates. Hold all other segments fixed and write \(h(x,y)\)
for the indicator of the credited event with just two named
positions filled on this segment. Other positions on that
segment are empty. Let
\[
 U=h(0,0)-h(F,0)=h(0,0)-h(0,F).
\]
The two positions precede the same remaining segments and lie
in the same group. The equality follows because a single
marked composite has the same rank in either position.
Monotonicity gives \(U\in\{0,1\}\).

The order-two inclusion-exclusion coefficient is
\(h(x,y)-h(x,0)-h(0,y)+h(0,0)\). Its absolute value is
at most two. If either symbol is \(F\), the coefficient
is at most \(U\) since inserting that symbol can only hurt.
When \(U=1\), either the other segments of this group have
exactly \(B-1\) marks, or inserting \(F\) pushes the first
successful attempt past the last available rank. In the latter
case, given the prefix with \(c<k\) marks, the \((k-c)\)-th
future mark must exist and be prime. Its chance is at most
\(p_+/q_+\) since the future has independent symbols. This
argument uses the fixed prefix before enforcing the absence of
group overflows.

For the group-count exception, any four named positions in
the other segments are all marked with probability at most
\(q_+^4+64\epsilon\). Within a segment sum the upper joint
bound over active symbols. Across segments multiply the
bounds and use at most four additive errors of at most
\(16\epsilon\), with each probability factor bounded by one.
Thus
\[
 \mathbb E U\le v=
 \frac{p_+}{q_+}+
 \binom{G-w}4\frac{q_+^4+64\epsilon}{\binom{B-1}4}.
\]

Remove the second-order terms in the signed comparison as
well as the first-order terms. Each pair contributes its
coefficient times the true joint mass minus the upper-rate
product. This mass difference lies between minus the width
of the corresponding product bounds and zero, up to
\(\epsilon\) at either end. It is independent of the other
segments. Put \(P=p_+^2-p_-^2\). Replace the former
\(2\binom w2 D_2\) charge by
\[
 \binom w2\left[2P+v(q_+^2-q_-^2-P)+8\epsilon\right].
\]
The first summand covers the pair of primes and the second
covers the other three pairs. Their four endpoint errors
each cost at most \(2\epsilon\). The remaining signed measure
has mass zero and its orders three and four have the same
absolute bounds as before.

### Calendar sensitivity

The [original timing spread](LEDGER.md) extrapolated four
different short T4 plans to 26.11–35.73 days. Apply their
ratio \(3573/2611\) to the .0066899224-second square price
for both the primary and the replay. This is a sensitivity
test of transferring the measured plan spread to unmeasured
ternary ladders. At two squares per general product, the
resulting full proof and replay charges are 29,976,750.39
seconds for four attempts, 24,003,136.57 for three and
18,029,522.75 for two. After the 75-day reserve, the full
year supplies 25,056,000 seconds. The following table charges
the same setup, tape, position and transition costs as above.
The seconds column includes all remaining screening and other
work, rounded down. Each probability assumes timely completion.

| Attempts | Exponent | Segments × width | Groups | Modulus | Positions | Calls | Net floor | Seconds left |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 3 | 39,000,000 | 960 × 16,384 | 6 | 16 | 15,728,640 | 74 | .50049825 | 1,025,975 |
| 3 | 42,000,000 | 624 × 16,384 | 6 | 8 | 10,223,616 | 71 | .50405647 | 1,031,564 |
| 3 | 48,000,000 | 256 × 32,768 | 4 | 8 | 8,388,608 | 69 | .50678160 | 1,033,491 |
| 3 | 60,000,000 | 224 × 32,768 | 4 | 8 | 7,340,032 | 69 | .50300112 | 1,034,547 |
| 3 | 70,000,000 | 868 × 8,192 | 4 | 8 | 7,110,656 | 69 | .50123636 | 1,034,616 |
| 3 | 72,000,000 | 864 × 8,192 | 4 | 8 | 7,077,888 | 69 | .50008797 | 1,034,649 |
| 2 | 58,000,000 | 600 × 32,768 | 6 | 16 | 19,660,800 | 51 | .50013442 | 6,995,746 |
| 2 | 60,000,000 | 864 × 16,384 | 6 | 8 | 14,155,776 | 51 | .50156280 | 7,001,185 |
| 2 | 62,000,000 | 768 × 16,384 | 3 | 16 | 12,582,912 | 48 | .50139035 | 7,002,782 |
| 2 | 66,000,000 | 720 × 16,384 | 3 | 16 | 11,796,480 | 48 | .50516643 | 7,003,581 |
| 2 | 70,000,000 | 672 × 16,384 | 3 | 8 | 11,010,048 | 48 | .50260362 | 7,004,379 |
| 2 | 72,000,000 | 870 × 12,288 | 3 | 16 | 10,690,560 | 48 | .50046512 | 7,004,649 |

Charge a further .03 seconds per position for the
[first screen](prime_norm_window_sampler_cubic.md) as a
separate sensitivity case. For the two-attempt 70-million
row that leaves 6,674,078.01 seconds. Under the
[linear operation count](quadratic_line_radius_strip_third.md)
the sum ladder takes at most \(4b+69863450-3\) linear
operations at \(b=H-110730948-2\), and the difference replay
at most \(4H-2\). Charging .001 seconds per operation on
all 3,240,193,372 operations leaves 3,433,884.64 seconds
or .311886 per slot for deeper acquisition and all other
expenses. A separate case with fused linear work and a second
full replay leaves 591,782.91 seconds after the initial screen.
At three attempts and exponent 48 million, the initial screen
leaves 781,832.83 seconds. Even assigning every remaining
second to 4,195,904,379 linear operations would allow only
.18633 ms each.

The [replay](prime_norm_window_sampler_thin.py) checks all 12
additional schedules with 192-bit interval arithmetic. The
pair test checked 5,832 signed differences and identified 66
last-rank events and 390 group overflows. The original eight
four-attempt floors matched the earlier calculations. Two
exploratory sweeps and two full replays used 3.14 additional
M4 CPU seconds, 3.52 summed wall seconds and at most
87,834,624 bytes RSS.
