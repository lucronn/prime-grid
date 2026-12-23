# Can the first reduction of an Euler test predict a prime?

The first nontrivial base-two remainder and its overlaps put a prime
in the first seven picks on **231 of 512** fresh reduced grids. Uniform
ordering of the same survivors gives **227.36** wins in expectation.
The model averaged 12.365 tests to the first prime against 12.352
for uniform ordering, before paying for the predictor.
[Replay](grid_order_new_theta36_rowwords.py)

For a 64-start prize-size grid with the restricted start interval
below, a selector can read a million bits at each end of the first
remainder for every position, along with the first-strike histories
and early congruence checks. Even with those observations free,
a 50% discovery chance requires at least **289,360 choices** under
the specified information limits. The bounds here concern this draw,
which differs from the [single progression](grid_order_new_theta36_axis.md).

| Annual budget model | Choices | Discovery upper bound |
|---|---:|---:|
| One N-bit write per binary square | 731 | 0.14128% |
| Explicit rational operands, complete Euler | 281,316 | 48.611% |
| Explicit rational operands, threshold \(2^{81900000}\) | 282,301 | 48.781% |
| Binary gates with 20 MiB allowance | 151,893 | 26.254% |

The limits use the [explicit-operand](grid_order_new_theta36_rowuniform.md)
and [binary](grid_order_new_theta36_rowcache.md) charges from the
[joint analysis](grid_order_new_theta36_rowjoint.md). A nomination
returns the primality bit. Every unsuccessful distinct nomination
requires the full charged calculation, or the stated formal exponent
in the threshold case. Observations guide selection. Supplying them
as free gates inside the charged calculation would change the model.

## First reduction at bit 29

Keep the [64-stripe distribution](grid_order_new_theta36_rowjoint.md#what-the-selector-sees)
with 256 sampled row indices per stripe, width 9,770, no extra rows,
\(Y=2^{50}\) and \(B=3200000\). Fix an eligible q. Write
\(N=332192810,\ X=2^N,\ D=\lceil X/q\rceil>2^L,\ L=221243946\).
Use a common V uniform from 1 through \(\lfloor D/2^{48}\rfloor\)
and independent indices \(0\le t<2^{24}\). Choose each independent
start Z uniformly in \([D/4,5D/8)\) over the integers. Then
\[
 n=1+q(D+Z+tV+i),\qquad 5X/4\le n<(13/8+2^{-23})X.
\]
Indeed \(qD/X\) lies between 1 and \(1+2^{-L}\), and the shift
\(tV+i\) is at most \(D2^{-24}+9770\).

For odd n, the exponent \((n-1)/2\) has N bits. Its leading 29
bits give
\[
 e=\left\lfloor2^{28}(n-1)/X\right\rfloor,\qquad
 N<5\cdot2^{26}\le e<N+h<2N,\quad h=105000000 .
\]
The first 28 bits give \(\lfloor e/2\rfloor<N\), so the residue
has stayed equal to its ordinary integer power of two. At the next
bit \(2^e>n\). This is the first modular reduction of the binary
Euler chain using canonical representatives.

## A small partition for many remainder words

In addition to the first-strike data, reveal the low \(b=1000000\)
bits of each start and the leading 29 bits of every label. At every
position allow a list of at most \(2^{1024}\) nonnegative integer
numerators \(A\le2^{N+h}\) fixed before drawing the starts. The
lists may depend on q, V, the sampled indices and independent coins.
For every A write \(d=\lfloor A/n\rfloor,\ r=A-dn\).
Reveal the quotient and three words
\[
 d,\qquad r\bmod 2^b,\quad
 \left\lfloor 2^b r/n\right\rfloor,\quad
 \left\lfloor r/2^{N+1-b}\right\rfloor .
\]
One list can include \(2^j\) for every \(0\le j\le N+h\), so the selector
can recover these words at the actual Euler prefix e. It can also
read the same words for other predeclared probes. The selector gets
the [early Boolean checks](grid_order_new_theta36_rowjoint.md#early-queries-including-repeated-positions)
with depth \(10^7\) and up to \(2^{80}\) queries.

For fixed q, V and indices, each quotient is nonincreasing in Z
and takes at most \(2^h+1\) values. At each fixed quotient the two
high words are nonincreasing in Z as well. Each has at most \(2^b\)
values. Consequently a single numerator needs at most
\((2^h+1)2^{b+1}\) intervals, with any joint high response occupying
one interval. When combining different numerators and positions, the
interval boundaries add. The low word is determined by d and the low
bits of Z. Thus all high observations on one stripe split the start
range into at most \(2^{28+1024+h+b+3}\) intervals, including the
label prefixes. Each interval splits into at most \(2^b\) progressions
of step \(2^b\). The probability any stripe lands in a progression
shorter than \(2^H\), for
\[
 H=L-h-2b-4096,
\]
is below \(2^{-3000}\). Sum the counts times \(2^H\) over 64 stripes
and divide by the start interval size, which exceeds \(D/3\).

The numerator list must be fixed independently of the starts.
Unrestricted adaptive numerators can ask threshold questions about n
using the quotient. Later Euler powers can exceed the numerator limit.

## Applying the joint bound

Within each progression the original conditional
[pin and miss argument](grid_order_new_theta36_rowjoint.md#conditional-bounds-at-a-fixed-history)
applies with the new H. Parity is known, so remove 2 from the pinned
product. The compatible starts remain independent across stripes.
The unconditional second moments controlling overcrowding and the
history excess on one stripe increase by at most three on restricting
Z, since at least one third of starts remain. All unconditional
transfer exceptions and the large-prime exception in the early checks
were bounded by sums of single-position and position-pair risks.
Multiply those bounds by at most nine. The new progression loss and
these errors together fit \(2^{-33}\). Conditional polynomial and
smoothing errors use the original 32-million-bit reserve.

With k = 64, let \(F_*,\sigma_F\) denote the original history cost
and deviation for one stripe, and let \(b_0\) be the sum of the
original overcrowding bounds. These give
\[
 S=H-130-F_*-700000,\qquad u=\sqrt{3k}\sigma_F/S.
\]
The [discovery ceiling](grid_order_new_theta36_rowjoint.md#total-chance)
for g choices becomes
\[
 3b_0 + 3k\left(\frac{\sigma_F}{S-32000000}\right)^2
   +u^2+2^{-33}+\frac{2gC}{S}(1+u).
\]
The same C includes the Bernstein tail and the primorial ratio
through \(2^{50}\). The replay obtained \(F_*=9721853.923\),
\(\sigma_F=51511.703\), \(S=103817866.077\). The ceiling is
approximately \(0.00015002429+0.00000172743482g\). Arb intervals
verified the two adjacent integers at 50%.

An exact control used \(N=19,\ q=17,\ b=2,\ h=7\), three positions
and ten numerators. All 346,950 word checks passed. The 11,565
possible starts split into 796 contiguous high-response intervals
and 2,721 progressions, with up to 33 starts per progression. The
replay checked contiguity, the step in each class and every low word.

## Frozen ranking experiment

Use \(X=2^{158}\) and a new 55-bit prime q per grid. Keep 64 starts,
two sampled rows per start and eight columns. The same restricted
Z interval puts the first reduction at exponent bit eight, with
\(160\le e\le208\). Screen through 127. For every position form the
three eight-bit words at \(2^e\bmod n\) above, with padded width 159.
The features for each survivor are the 24 bits, six counts of agreeing
bits with the other row and adjacent columns in the same start, and
16 counts comparing the low byte with each cyclic shift of the two
high bytes. Features use neighboring words even on struck cells.

Use the [previous logistic fit and evaluation](grid_order_new_theta36_rowlearn.md#what-the-model-sees)
with 128 training grids at seeds 5,100,000 through 5,100,127. Apply
the frozen weights to 256 grids beginning at seed 5,200,000, then
repeat with 256 grids beginning at 5,300,000. The first holdout's
within-grid pair accuracy prompted the repetition. Each list of
seven picks per grid was hashed before classifying that block. No
tie could change any seven-test result for this fit.

| Grids | Survivors | Primes | Seven-test wins | Uniform expected | Within-grid pair accuracy |
|---|---:|---:|---:|---:|---:|
| Fit | 15,169 | 1,285 | 83 | 59.28 | 55.261% |
| First holdout | 29,906 | 2,360 | 115 | 112.23 | 51.182% |
| Replication | 29,992 | 2,456 | 116 | 115.13 | 49.333% |

The first pair-accuracy bootstrap interval was 50.014%–52.374%.
The replication gave 48.158%–50.485%. Across both blocks the rate
was 50.239% with a 95% whole-grid bootstrap interval of
49.405%–51.053%. The relative number of tests was 1.0011 with
interval 0.9270–1.0764. Independent uniform rankings of these same
grids reach at least 231 wins with probability 0.3870, by convolving
the per-grid Bernoulli laws. Ordering by smaller leading exponent
with random tie breaking gave 116 and 118 wins. Using the completed
Euler decisions to rank gave a prime on all 512 evaluation grids.

The continuation from each saved prefix agreed with a separate Python
modular power. Every prime passed the linked order and discriminant
proof, and every composite failed the Euler check. The initial run
also checked all training and first holdout survivors with FLINT.
The fast replay samples every 31st survivor per grid and independently
checks every winning pick list with FLINT. On one low-priority thread
it took about six CPU seconds.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_order_new_theta36_rowwords.py
~~~
