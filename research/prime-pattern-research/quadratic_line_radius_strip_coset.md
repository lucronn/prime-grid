# Strike-free arithmetic progressions inside one split-prime coset

## Frozen plan · 2026-12-18

Keep the [signed strip](quadratic_line_radius_strip.md)
and its one-sided core-density assumption. Use \(P\)
equal to the product of all split primes between
\(2^{20}\) and \(2^{26}\). Choose the first
\(H>Y/P\) congruent to one modulo all primes through
\(2^{20}\) and put \(Q=PH\). Per array, draw one
uniform surviving residue \(r\bmod P\) and independent
uniform \(a,b\bmod H\). Use
\(j_i=r+P((a+bi)\bmod H)\) with the signed representative
of \(1+2j_i\bmod 2Q\). Repeat independently across arrays.

* Verify the absence of merged roots through the new
  cutoff by the possible orders dividing 166096417.
  Certify the bounds \(.76788<s<.77061\) on the surviving
  fraction and \(47597000<\log_2P<47708000\) by the
  explicit Chebyshev estimates. Test the conditional
  one-slope ceiling \(2.75\cdot10^{-6}\) at level
  \(2^{16895000}\). Also check the higher level
  \(2^{17292300}\) if the endpoint is small enough.
* For dyadic widths \(2^{12}\) through \(2^{17}\)
  use the first nonzero whole word, and charge every
  unsafe priority event. Prove the full-range lower
  bound including all conditioning, sampling, exterior
  and composite losses. Try to beat 7,340,032 raw
  positions with fewer than 64 calls. Check homogeneous
  widths and mixed widths at caps 50, 64, 88, 128,
  166, 256, 323, 512, 638, 1024 and 1267 calls.
  Include selection entropy, setup and terminal costs.
* On toy exponents and moduli \((11,7),(13,7),(13,17),
  (15,17),(17,17),(19,119)\), use \(L=1\), \(H=1\bmod6\)
  and four positions. Enumerate every surviving coset
  and every start and stride, including zero and nonunit
  steps and periods sharing factors with \(P\). Check
  conditional pair probabilities, true-prime words, the
  signed mask, and the failure of substituting the
  unconditional square of the mean. Check prime flags
  through exponent 13 independently by trial division.
  Use a single low-priority local thread, no production
  powers, predictors, cloud or GPU.

The higher-level calculation predicts a 49-call
crossing. Include that cap in the same comparison
and test the previous call count.

## One complete coset

Write \(k=83048208,\ X=2^{2k+1},\ A=X-1\), and let
\(L\) be the [755,450-bit wheel](quadratic_line_proth_density.md)
of primes \(1,7\bmod8\) through \(B=2^{20}\).
Keep \(Y=A/(L\sqrt X),\ Y_c=(1-2^{-27})Y\).
The [prime labels and markers](quadratic_line_radius_strip_direct.md)
are \(N_y=A^2-XL^2y^2\) and
\(c_y=[q^{N_y}]\Delta^9\) over the binary field on
\(|y|<Y\), with zero outside. Every prime contributes
one. Count true primes only for \(|y|<Y_c\), where
the old digit and deterministic proof bounds apply.

Let \(P\) be the product of primes \(q=1,7\bmod8\)
in \((B,2^{26}]\). No such prime divides \(A\).
Indeed the order \(d>1\) of two must divide
\(166096417=67\cdot751\cdot3301\) and \(2d\mid q-1\).
The replay tests all 273,896 possible split integers
\(q=1+2dj\) in the interval at these seven possible
orders, allowing composites in the check. None gives
\(2^d=1\bmod q\). Consequently at each prime there
are two different forbidden residues, given by
\[
          1+2r=\pm A(2^k L\sqrt2)^{-1}\pmod q .
\]
The exact number of valid residues \(r\bmod P\)
is \(S=\prod_{q\mid P}(q-2)=sP\).

Use \(D=\prod_{q\le B}q\) over primes and the first
\(H>Y/P\) with \(H=1\bmod D\), then \(Q=PH\).
For independent uniform \(a,b\bmod H\) and uniform
valid \(r\), set
\[
 t_i=(a+bi)\bmod H,\quad j_i=r+P t_i,\quad
 y_i=(1+2j_i+Q)\bmod(2Q)-Q .
\]
The tie goes to \(-Q\). The reduction changes the odd
number by a multiple of every prime in \(P\). Hence
every position avoids all added strikes, including
after modular wraps. Every \(j\in[0,Q)\) has a unique
quotient and remainder on division by \(P\), even
if \((P,H)>1\). A single position is uniform on all
\(SH\) surviving residues in that interval.

Conditional on \(r\), two distinct positions in the
same array are independent uniform samples of \(t\).
Indeed their index difference is a unit modulo \(H\)
for every width here, so the two affine equations
determine \((a,b)\) uniquely. Independent arrays use
fresh \(r,a,b\), with all repetitions allowed. The
same seed or opposite signs need no special exclusion.

### A geometric mask with no exceptions

Use the [fixed norm-one tag](quadratic_line_radius_strip_direct.md)
\(\alpha\) of order \(2^{32}+1\). Define
\(C_r(z)=\sum_{t=0}^{H-1} c_{y(r+Pt)}z^t\), with
\(y(j)\) the signed representative above. An array
of length \(n=2^d\) requests a single field element
\[
 \bigoplus_{i<n}\alpha^i c_{y_i}
   =[z^a]C_r(z)\prod_{j=0}^{d-1}
       (1+\alpha^{2^j}z^{-b2^j}),\qquad z^H=1 .
\]
In particular the sieve introduces no discontinuity
in the geometric weights. A singleton or pair decodes
uniquely by the same norm-one argument as before.
Stop at the first nonzero word. Debit every oversized
nonzero word as a possible failure. On a valid
decoding check the proposed position by the rigorous
base-two quarter-power test and independent replay.

## Finite sieve bounds

For either split class use
\(\left|\theta(v;8,a)-v/4\right|\le2.072\sqrt v\)
on this interval. With \(Z=2^{26}\) this puts
\(\log P\) within \(2(2.072)(\sqrt Z+\sqrt B)\)
of \((Z-B)/2\). By the
[partial summation estimate](quadratic_line_triple_sum.md),
\[
 \left|\sum_{q\mid P}2/q-\log(26/20)\right|
 \le e=\frac{12(2.072)}{\sqrt B\log B}.
\]
These are applications of the small-modulus bound of
[Bennett, Martin, O'Bryant and Rechnitzer, Theorem 1.9](https://arxiv.org/pdf/1802.00085#page=8).
The replay bounds the survival product by
\[
 \frac{10}{13}\left(1-\frac{e+.6/B}{1-2/B}\right)
       \le s\le\frac{10}{13(1-e)}.
\]
Here \(\log(1-u)\ge-u/(1-u)\),
\(\log(1.3)<.3\) and \(1-v\le e^{-v}\le1\)
for \(v\ge0\) give the lower estimate. The resulting
outward bounds are
\[
 47597000<\log_2 P<47708000,\quad
 s_-=.76788 <s<.77061=s_+ .
\]
Since \(\log_2D<2^{21}\) by the dyadic binomial
argument, \(0<Q-Y\le PD\) is a relative change
below \(2^{-200}\). Also
\(2^{34584758}<H<2^{34695760}\).

Suppose the original positive odd core has actual
prime fraction at least \(.87/W,\ W=2^{23}\).
Every such prime avoids the new sieve because it
exceeds \(2^{26}\). For \(p_r\) the core prime
fraction on one coset, write \(x=\mathbb E_r p_r\).
Uniformity on the surviving arguments, the two signs
and the core rounding give
\[
 x\ge x_0=(1-2^{-27})\frac{.87}{W s_+}-\epsilon
    \simeq 1.345844\cdot10^{-7},\qquad\epsilon=2^{-100}.
\]
The [composite and exterior charges](quadratic_line_radius_strip_slide.md)
on positive odd arguments transfer by symmetry and
division by \(s_-\). After \(T\) planned positions pay
\[
                E_T=T(.0004/W+2^{-45})/s_-+\epsilon .
\]
This counts every possible false mark even if the
coset sieve removed it. The final term covers sampling.

At fixed \(r\), the signed representatives form one
step-\(2P\) progression of length \(H\), when sorted.
Each active split prime outside \(ALP\) still has
two distinct roots. The
[one-slope upper sieve](quadratic_line_radius_euler_minor.md)
therefore applies to the entire interval. Core prime
labels all exceed the sieve level. Deleting the
additional primes in the ideal sum costs
\(\prod_{q\mid P}(1-1/q)^{-2}<1/s\) since
\((1-1/q)^2>1-2/q\). At \(z=2^\ell\),
\[
   p_r\le
    \frac{7.696031554}{s_-\cdot.31161166(\ell-20)\log2}
               +\frac{z^2(1+\log z)^2}{H}.
\]
The endpoint is below \(\epsilon\) at both levels.
At \(\ell=16895000\) the bound is below
\(2.746482\cdot10^{-6}\). At \(\ell=17292300\) it is
below \(2.683380\cdot10^{-6}\). Use the respective
upper caps \(U=2.75\cdot10^{-6},2.684\cdot10^{-6}\)
throughout the optimization.

## Pair loss and priority

For two different positions the joint probability of
prime flags is \(\mathbb E_r[p_r^2]\). It can exceed
\(x^2\). The uniform bound just proved gives
\(\mathbb E_r[p_r^2]\le Ux\). With \(K\) flags,
\([1\le K\le2]\ge K-\binom K2\), while at least
three flags give at least three pairs. Therefore
the good-word probability is at least \(g_n x\)
and the unsafe nonzero probability at most \(b_n x\)
where
\[
          g_n=n-\binom n2 U,\qquad b_n=\binom n2 U/3 .
\]
All widths have \(g_n>0\) and \((g_n+b_n)U<1\).
For independent arrays, a suffix with success floor
\(v\) gives the previous step
\[
        F_n(v)=g_n x + (1-(g_n+b_n)x)v .
\]
Iterate from zero, then subtract \(E_T\) once.

An exchange of two adjacent calls \(n,m\) favors
\(n\) first precisely when \(g_n b_m\ge g_m b_n\),
since their order difference is
\(x^2(g_n b_m-g_m b_n)\). The ratio
\(g_n/(g_n+b_n)\) decreases with width. Thus use
nondecreasing widths. A suffix in this order is
bounded above by the first fixed point of its
maps, since each update takes a convex combination
of its input and its own fixed point. Induction now
shows the entire expression increases with \(x\),
as every update has nonnegative slope in both \(x\)
and its suffix on this range. It suffices to use
\(x=x_0\) without an assumed upper density.

### Optimizing both resources

Use 4,096 positions as one unit. At most \(c\) calls
and at most \(t\) units give the best **pre-debit**
floor \(V(c,t)\). Start with zero at \(c=0\), retain
the previous value or prepend each allowed width \(n\)
to \(V(c-1,t-n/4096)\). This maximizes over every order
at \(x_0\). Sorting a returned solution never worsens it.
Compare the result to \(.5+E_{4096t}\). Every shorter
plan is checked at its own debit.

All coefficients, updates and comparisons in the
dynamic program are rounded down on a \(2^{-31}\)
grid, with the required threshold rounded up. The
two coefficients and the multiplication cost below
three grid units per step, since all continuation
values and multipliers lie in \([0,1]\). Taking a
maximum cannot increase that bound. The replay
adds \(3c\) units when ruling out every smaller
budget. All intermediate products fit signed 64 bits.
Each selected schedule is checked again on a
\(10^{-24}\) grid with the same downward convention.

At the original cap the first homogeneous crossings
in increasing width are 1,267, 638, 323, 166, 88
and 50 calls. Mixing cuts the 50-call cost to
6,455,296 positions with one width 32,768 and
49 of width 131,072. At the higher level the first
homogeneous crossings are 1,267, 637, 323, 166, 88
and **49** calls. The table reports minimum positions
at each tested cap for this second level. Counts in
the third column are ordered by widths \(2^{12}\)
through \(2^{17}\). Floors are rounded for display.

| Call cap | Positions | Numbers of arrays by width | Conditional floor | Allowed seconds per word |
| ---: | ---: | --- | ---: | ---: |
| 49 | 6,422,528 | 0,0,0,0,0,49 | .500494362641 | 375,153–420,507 |
| 50 | 6,422,528 | 0,0,0,0,2,48 | .501502082761 | 367,650–412,097 |
| 64 | 6,127,616 | 0,0,0,1,33,30 | .500989477695 | 287,231–321,955 |
| 88 | 5,718,016 | 0,0,1,0,87,0 | .500507598871 | 208,900–234,154 |
| 128 | 5,554,176 | 0,0,1,85,42,0 | .500446226039 | 143,620–160,982 |
| 166 | 5,423,104 | 0,0,1,165,0,0 | .500368583180 | 110,744–124,131 |
| 256 | 5,337,088 | 1,1,183,71,0,0 | .500097401218 | 71,811–80,492 |
| 323 | 5,283,840 | 0,1,322,0,0,0 | .500069811249 | 56,915–63,795 |
| 512 | 5,242,880 | 0,384,128,0,0,0 | .500089832399 | 35,905–40,246 |
| 638 | 5,218,304 | 2,636,0,0,0,0 | .500016308339 | 28,814–32,297 |
| 1,024 | 5,197,824 | 779,245,0,0,0,0 | .500023548947 | 17,952–20,123 |
| 1,267 | 5,189,632 | 1267,0,0,0,0,0 | .500217739225 | 14,509–16,263 |

Every 48-call plan has at most 1,536 units, below
the 1,568-unit minimum at cap 49. Conversely every
plan with fewer than 1,267 units has fewer than
1,267 calls. These observations certify both extremes
for the displayed bound over the six widths.

## Selection and true work

The surviving class can be sampled by one rank modulo
\(S\). Expand it in mixed radices \(q-2\), skipping
the two sorted forbidden residues at each digit,
then use CRT modulo \(P\). Precompute the two roots per
prime, the radices, a product tree and its inverses.
There are fewer than 2,385,400 added primes using
\(\log_2P<47708000\) and \(q>2^{20}\). Charge prime
generation, reduction of the original wheel and
fixed-coordinate powers at these primes, modular roots,
and CRT preparation. A balanced product and remainder
tree can reuse the fixed moduli across calls. Computing
\(H\) uses the integer part of
\(\sqrt{A^2/(XL^2P^2)}\) and the next eligible
residue class.

Selection entropy per planned array is
\(\log_2(S H^2)=2\log_2 Q-\log_2P+\log_2s\),
strictly between 116,877,515 and 116,988,520 bits.
Use one block of 14,623,581 random bytes and reject
the incomplete last multiple of \(SH^2\). Reduction
and splitting the accepted rank gives independent
uniform \(r,a,b\) by the digit rule. Abort on a
rejection. Even 1,267 failures charged by a union
bound cost less than \(1267\cdot2^{-128}<\epsilon\).
The 49- and 1,267-call schedules use 716,555,469
and 18,528,077,127 random bytes respectively when
all calls are made. They can be streamed. For an
explicit enumeration, initialize \(r+Pa\) and \(Pb\)
once per array and advance by modular additions
modulo \(Q\). Include all lookups, scans and the
terminal proof test.

At the [three-word reference](quadratic_line_radius_strip_direct.md),
7,340,032 raw inputs would give between 5,636,263
and 5,656,303 expected survivors of the same
additional sieve. Indeed a signed interval differs
from a whole number of periods by fewer than \(P\)
positions. The 49-call plan saves 12.5% in raw
positions but visits more surviving positions than
this reference if expanded. At 128 calls the
5,554,176 clean taps already undercut the matched
expectation. The new construction keeps the simple
geometric mask within every coset.

The price table uses 75 days for setup, selection,
field decoding, validation and retries, 1 ms per
planned slot and two complete proof paths of
\((4k-1)\cdot.0066899224+2k\delta\) seconds, with
\(0\le\delta\le.0066899224\). One path is independent
replay. If expanded, all remaining arithmetic and
shared work must average at most 2.8622–3.2083
seconds per tap at 49 calls, or 3.5425–3.9707 at
1,267. At the lower marginal \(x_0\), testing fully
independent uniform survivors directly takes
5,150,279 trials for half odds, or 362,941–544,411
projected T4-years including one independent replay
after success. A 64-bit word costs one joint
acquisition whose actual time remains unknown.

The [cyclic prefix inverse](quadratic_line_radius_strip_mask.md)
exists since \(641\nmid H\), so the tag order
\(641\cdot6700417\) cannot divide any orbit length.
There are at most \(J^2\) steps of order at most
\(J=2^{17292300}\) by counting each possible order.
Their probability is below \(2^{-158}\) per array.
Even one streamed bit per site of a longer orbit
at 320 decimal GB/s costs more than \(2^{17292233}\)
years. This prices a literal orbit. A new arithmetic
method for the sampled coefficient is still needed.
The core density is unverified, and no training or
inference gain enters these bounds.

## Checks and cost

The [replay](quadratic_line_radius_strip_coset.py)
checked 130 cosets and 17,410 miniature arrays,
including \(P=H=7\) and nonunit steps at \(H=25\).
At every coset it exhaustively checked all six
pairs of positions and their joint uniform law.
The 104,460 pair occurrences agreed. All 17,410
geometric words agreed with explicit prime flags,
using the first four powers of the order-five
generator in its polynomial basis. All 205 selected
trial divisions agreed with the deterministic
quarter-power result. The six variances
\(\mathbb E[p_r^2]-x^2\) were strictly positive,
ranging from .00094674 to .06857143. This finite
experiment checks the law and the arithmetic. It
supplies no estimate at production size.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_coset.py
~~~

On the M4 the bounds, optimization and toy controls
took .63 user plus .11 system CPU seconds, 1.92 wall
seconds and 39,387,136 bytes peak RSS. The additional
direct-price check took .11 user plus .02 system
seconds, .16 wall seconds and 34,947,072 bytes peak
RSS. The combined replay above includes both parts.
