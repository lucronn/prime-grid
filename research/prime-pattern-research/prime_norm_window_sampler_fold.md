# One modular bit per signed block

## Question and protocol · 2026-12-20

Can a single periodic bit of a signed sum replace a full real or
complex response? Use the [unwrapped population](prime_norm_window_sampler_bulk.md)
with the wheel through \(2^{20}\), independent fresh starts and slopes,
no prior exclusions, \(K=2^{219000000}\), \(z=2^{109499900}\).
Use the integer harmonic weights of scale \(R=2^{24}\) in that note.
Retain its conditional second moment \(V\mathbb E[a_j^2\mid i\text{
 prime}]\le u\) for \(j\ne i\), \(V=\varphi(m)/m\in(.04,.041)\),
and its prime supply under Dirichlet GRH. Every prime has score one.

The experiment tests the selection rule on the actual finite multiplier
law, including inclusive error edges, aligned ties and many wraps.
Exhaust the mask law on short arrays, try all allowed branch errors
on a planted target, compare arithmetic progression sums to direct
scores and replay the proof on miniature labels. Price the current
proof calendar and the amount of work needed to acquire each bit.
A [variant with triangular thresholds](prime_norm_window_sampler_triangle.md)
reduces calls at the expense of a more complicated mask. The
[one-sign bound](prime_norm_window_sampler_witness.md) tests the
possibility of answering that variant by separate nonlinear functions
of the two halves of a start.

## Reusing one linear phase

Divide the \(N=bn\) positions into \(b\) consecutive blocks of
\(n=2^p\). Take uniform independent \(a,b_0\bmod n\). Use the same
sign at local address \(i\) in every block,
\[
 s_i=1-2[(a i+b_0)\bmod n\ge n/2].
\]
Given \(ai+b_0\), the multiplier is uniform. For any other local
address \(j\), the difference \((j-i)a\) ranges uniformly over
a subgroup with stride dividing \(n/2\). Hence
\(\mathbb E s_i s_j=0\). Restricting to odd multipliers would
make addresses half a block apart antipodal.

For any interval let \(Z=\sum s_i a_i\) and \(S=RZ\).
For a contributing divisor index the selected positions are a
progression after removing the gcd of step and modulus and clipping
to the interval. For \(L\) visits with step \(h\) and initial
phase argument \(v\), its signed count is
\[
 L-2\{F(L,n,ah,v+n/2)-F(L,n,ah,v)\},\qquad
 F(L,n,c,d)=\sum_{k=0}^{L-1}\left\lfloor\frac{ck+d}{n}\right\rfloor.
\]
Two applications of [Euclidean reciprocity](quadratic_line_radius_strip_singular_bridge.py)
thus handle the entire progression, including repeated sites.
This removes the per-visit phase traversal of the
[quadratic masks](prime_norm_window_sampler_implicit.md). The
new selection law only uses pairwise orthogonality.

## Tests and error model

Use \(q=64\) and \(Q=qR=2^{30}\). Return bit 31, numbering from zero,
of a sum modulo \(4Q\). Use three types of queries.

* At each root read \(Q+c S\). This flags the intervals
  \([\tau,3\tau)\bmod 4\tau\) of \(Z\), with \(\tau=q/c\).
  Choose the flagged block of least independent 128-bit priority.
  No flag loses the draw. Scanning blocks in priority order can
  stop at the first flag.
* In that block read \(qS\). The bit is the orientation, zero
  on \([0,2)\bmod4\) for \(Z\).
* At each binary split read \(q(S_{\rm left}-S_{\rm right})\).
  Take the left if its contrast bit matches the original orientation
  and the right otherwise. Keep the original orientation for all cuts.

An arbitrary answer is allowed when the real argument in score units
lies at distance at most \(\delta\) from a bit edge. Thus the uncertain
width in integer numerator units is \(\delta c R\) or \(\delta qR\)
on either side of the edge. The selector never receives an ambiguity
indicator. This error assumption covers correlated mistakes.

Use one common random integer \(c\) per draw. For integer \(j\)
starting at \(q\) put
\[
 T_j=\max(0,\lceil 2^{32}[1-A(1-q/j)^2]\rceil),\qquad
 \Pr(c=j)=(T_{j-1}-T_j)2^{-32}\quad(j>q).
\]
For \(0\le t\le1\), \(\Pr(\tau<t)\ge1-A(1-t)^2\).
At a jump \(t=q/j\), the strict probability is \(T_j/2^{32}\).
Between jumps use the next jump. For \(t>1\) acceptance at the
lower edge is certain. A fixed alternative uses \(q=4,c=5,A=25\)
and reads bit 27. Its threshold is .8 and satisfies the same inequality.

## Accounting for mistakes

At a prime position \(i\) write \(s_iZ=1+Y\) for its root.
With fixed scores the mean of \(Y\) is zero and its variance is
the sum of the other squared scores in that block. When
\(|Y-\delta|<1/\sqrt A\), the sufficient event
\(\tau<1+Y-\delta\) guarantees both a flag and the right orientation.
Indeed at every priced setting
\[
  1+1/\sqrt A+2\delta < \min(2,3\min \tau).
\]
This keeps the target inside both first lobes for either sign.
The sufficient probability is at least \(1-A(Y-\delta)^2\),
also valid when that lower bound is nonpositive. Averaging eliminates
the linear error term.

Each contrast on the target path has the target sign or its opposite
with signal magnitude one. Noise smaller in magnitude than
\(1-\delta\) guarantees the correct child. Sum the second-moment
charges on that fixed path. The number of nontarget slots counted with
multiplicity is \(\sum_{j=1}^p(2^j-1)=2n-2-p\).
With \(E=u/V\) the event of guaranteed root and descent has probability
at least
\[
 P=1-A((n-1)E+\delta^2)-(2n-2-p)E/(1-\delta)^2 .
\]
A different root can be flagged only if \(|Z|\ge\tau-\delta\),
even after wrapping. Its possible-flag probability is at most
\(B Z^2\) at fixed \(Z\), where
\[
 B=\max_{j:\Pr(c=j)>0}\Pr(c\ge j)/(q/j-\delta)^2 .
\]
The expected count \(J\) of possible rival flags is thus bounded
by \(D=B(N-n)E\), conditional on the target prime.

The guaranteed event and all possible rivals are defined before
the priorities. Even adversarial replies knowing the priorities
must select the target on that event if it wins against all possible
rivals. The conditional probability of winning is \(1/(1+J)\)
with continuous priorities. Couple to 128-bit words and debit
\(\binom b2 2^{-128}\) per draw. For each positive integer \(k\),
\[
 \frac1{1+J}\ge\frac{2k-J}{k(k+1)}
\]
by \((J-k)(J-k+1)\ge0\). Multiply by the guaranteed event and
pay the full expected count of possible rivals. The target events
are disjoint by the selected position. The per-draw floor is
\[
 p_*=\min_{V\in\{.04,.041\}} N\rho(V)\frac{2kP-D}{k(k+1)},
 \qquad \rho(V)=1/(332192840 V\ln 2)-2^{-180}.
\]
The expression is concave in \(1/V\). This proof needs no
independence among the blocks, among the path decisions or among
prime occurrences on a line.

## Conditional budgets

Use \(1-(1-p_*)^d\) for \(d\) fresh draws, subtract the priority
debit and \(.002002+2^{-60}\). The [proof schedule](prime_norm_window_sampler_bulk.md)
includes a primary per draw, independent replay, input and setup,
one millisecond per slot and 75 days reserve. The first plan is
768 modular bits in all, with 3,116,247 seconds left to generate
them and handle all other uncharged work. The packed randomness for it
is 328,511,291 bytes. Each draw needs one mask, one multiplier,
the priorities, the two rounding seeds and the two line coordinates.

| Draws | Blocks | p | A | Error | k | Calls | Net bound, rounded | Available s/call |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 4 | 176 | 15 | 6 | 1/128 | 3 | 768 | .5013744 | 4,057.61 |
| 4 | 192 | 15 | 6 | 1/64 | 3 | 832 | .4992076 | 3,742.97 |
| 4 | 240 | 15 | 6.25 | 1/32 | 4 | 1,024 | .5042712 | 3,035.02 |
| 4 | 512 | 15 | 6.25 | 1/16 | 9 | 2,112 | .5014757 | 1,454.64 |
| 3 | 832 | 14 | 9 | 1/128 | 6 | 2,541 | .5041011 | 2,937.30 |
| 4 | 2,304 | 13 | 25, fixed | 1/128 | 11 | 9,272 | .5021388 | 330.44 |

The [integer staircase version](prime_norm_window_sampler_word.md)
uses an even shorter rounding seed and one bit of a 42-bit word.
The [record calculation](prime_norm_window_sampler_records.md)
prices the alternative of explicitly emitting full contributor indices
during acquisition. No call-time target has been met on the physical inputs.

## Verification

The [replay](prime_norm_window_sampler_fold.py) checked 340 mask inner
products, 6,800 clipped signed counts, 149,660 edge bits, 8,686
guaranteed directions and 192 small panels with all allowed descent
outcomes. Of the last group, 54 gave a positive lower bound.
The final draw implementation uses the exact 32-bit code masses.
On 256 small panels all 4,680 interval sums matched direct scores.
Flipping the 50 ambiguous replies changed 43 outcomes. Ignoring
wraps changed 110 flags. There were 67 empty noisy draws and 34
prime selections on overlapping miniature populations. All 481
labels agreed under trial arithmetic and the proof ladders.
An earlier replay with a floating choice of the multiplier changed
64 flags when wraps were omitted. The exact seed replay supersedes
that sample. Two timed low-priority runs took 1.44 CPU seconds,
1.62 summed wall seconds, peak RSS 71,761,920 bytes.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_sampler_fold.py
~~~
