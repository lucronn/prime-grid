# Short lines with 16 fresh bytes per transition

At cutoff \(2^{32000000}\), scan at most 160 lines of 65,536
positions each. Skip empty lines, choose a uniformly random mark
on each nonempty line and allow four primary proof attempts.
The conditional probability floor is .50139045, with 3,128,790
seconds for screening. The position cap falls from 96,468,992 in
the [four long lines](prime_norm_window_sampler_smooth.md) to
10,485,760. The [independent short lines](prime_norm_window_sampler_iid.md)
give this reduction. The walk below reduces their random input
from 8,760,002,560 bytes to 54,752,608.

A second version uses just one 15-bit XOR per 32,767-position
line. In both cases, computing the screening responses within
the calendar remains open. The probability floors use Dirichlet
GRH for the supply of primes. Each selected prime would need a
deterministic proof and independent replay.

## Reusing the line parameters

Draw the initial pair \(x,y\) uniformly with 219,000,000 bits
each. Pack it into \(r=6843750\) words in the field
\(F=\mathbb F_2[t]/(t^{64}+t^4+t^3+t+1)\). Each subsequent
line adds the following vector by bitwise XOR, with independent
fresh uniform \(a,b\in F\) at each step.
\[
                 (b,ba,ba^2,\ldots,ba^{r-1}).
\]
The [replay](prime_norm_window_sampler_walk.py) checks the
irreducibility criterion by reducing \(t^{2^{64}}-t\) to zero
and taking the gcd with \(t^{2^{32}}-t\), which is one. Every
proper divisor of 64 divides 32.

The full hypothetical path is stationary even beyond stopping.
For each nonconstant additive character, use the trace pairing
to write its value on a step as
\((-1)^{\operatorname{Tr}(bP(a))}\), with nonzero \(P\)
of degree at most \(r-1\). Averaging over \(b\) gives the indicator
of \(P(a)=0\). Thus the transition \(T\) contracts centered
functions in uniform \(L^2\) by at most
\[
              \lambda=(r-1)/2^{64}<4\cdot10^{-13}.
\]
Independence of the full starts would give zero. This estimate
holds for arbitrary fixed tests of the two parameters.

## Error for the stopping rule

Use the ideal no-hit mark and the [independent calculation](prime_norm_window_sampler_iid.md)
with \(B\) blocks, \(w\) positions each, \(d=4\) attempts,
upper mark probability \(f\), upper nonempty probability
\(q=wf\), and \(u=(w-1)(1+2^{-20})f\).
Replace one independent transition at a time by a walk step,
maintaining a walk prefix and an independent suffix.

For each continuing state \(s=0,\ldots,d-1\) counting used attempts,
let \(g_s(x)\) denote the probability of being in state \(s\)
conditional on current packed start \(x\), **after** its block is
read. This function takes values in \([0,1]\). Before the block is
read the corresponding function is constant initially, or \(T\)
applied to the preceding subdensity by reversibility. Its centered
norm is at most \(\lambda\). Reading the block changes the function
only on the nonempty set and by at most one. The resulting centered
norm is at most \(\lambda+\sqrt q\).

Let \(h_s(y)\) be the probability of eventual success when the next
start is \(y\) and all further starts are independent. It differs
from its empty-block value only on the nonempty set, so its centered
norm is at most \(\sqrt q\). The change in success probability across
this transition is the sum of
\(\langle g_s,(T-\mathbb E)h_s\rangle\) over continuing states.
The already absorbed outcomes agree. Cauchy–Schwarz gives the total debit
\[
              (B-1)d\lambda(q+\lambda\sqrt q).
\]
This compares the ideal walk to the ideal independent process
before applying the stochastic lower bound for independent blocks.
The arithmetic exception debit carries over by the union bound on
the full stationary path. Fresh uniform ranks on the first four
nonempty blocks use four independent 128-bit words, coupled to ideal
ranks at cost at most \(2^{-102}\) in these schedules.

## A single XOR answer

For \(w=2^h-1\), label positions from 1 through \(w\).
Request the XOR of all marked indices. Skip a zero reply.
For any nonzero reply try the indexed label even when a collision
might have produced it. If a prime is the sole mark its position
is returned exactly. Given the prime, the chance of any rival is
at most \(u\) by the conditional mark bound. Thus the single-block
success lower bound is \(w\rho(1-u)\), with \(\rho\) the same
prime density lower bound as before.

For the estimate charge every nonempty block against the four
attempts, recording a success only for a singleton prime. This
pessimistic process is pointwise dominated by the implemented rule
because an uncharged skip saves a trial. It still has the same
empty-block support and the same walk debit. No rank coupling
is needed. With several marks a reply can point to an unmarked
position. Exhausting all \(3^7=2187\) assignments of empty,
composite mark or prime at seven positions gave 297 skips, 1,134
marked and 756 unmarked outputs. All singleton positions passed.

## Calendar

Charge 75 reserve days, three setup hours, 120 input seconds,
.001 second per position, .25 second per transition, four primary
proofs and one independent replay using the
[previous square prices](prime_norm_window_sampler_bulk.md).
All checks include the full block cap, \(.002102+2^{-60}\)
arithmetic and execution losses, the walk debit below \(2^{-35}\)
and rank coupling where used. Floors are rounded down.

| Level | Selector | Width | Blocks | Positions | Packed bytes | Net floor | Seconds left per block | Per position |
|---:|---|---:|---:|---:|---:|---:|---:|---:|
| 30,000,000 | XOR | 4,095 | 6,144 | 25,159,680 | 54,848,288 | .50000088 | 506 | .12371 |
| 30,613,116 | Rank | 8,192 | 1,536 | 12,582,912 | 54,774,624 | .50249701 | 2,035 | .24845 |
| 30,613,116 | XOR | 8,191 | 1,536 | 12,581,376 | 54,774,560 | .50147004 | 2,035 | .24849 |
| 32,000,000 | Rank | 65,536 | 160 | 10,485,760 | 54,752,608 | .50139045 | 19,554 | .29838 |
| 32,000,000 | XOR | 65,535 | 192 | 12,582,720 | 54,753,056 | .50285627 | 16,284 | .24849 |
| 32,000,000 | XOR | 32,767 | 320 | 10,485,440 | 54,755,104 | .50090370 | 9,777 | .29839 |

The 320-block schedule requests 4,800 bits total. This counts
the final replies. Each combines a nonlinear test on all of its
positions. There is no target-scale timing for that operation.

## Traffic bound including early stopping

The [full-line bound](prime_norm_window_sampler_periods.md)
concerns longer panels. For these short panels grant the winning
block for free. Charge for complete lists of unordered tuples on
every preceding block in walk order, with separate lists per block.
Grant a whole year at 320 decimal GB/s for this alone. Test three
implementations separately, one with 64 bits per triple, one with
one bit per quadruple, one with one bit per quintuple.

Set \(Z=2^{30613112}\), and take squarefree indices through \(Z\)
with exactly \(k\) primes all above \(W=2^{26}\). A common prime
of a hitting index and the slope must divide both \(y\) and
\(o+mx\). With \(K=2^{219000000}\), this costs at most
\(\sum_{W<p\le Z}(1/p+1/K)^2\le1/W+3Z/K<2^{-25}\)
per block. Outside this exception each counted period hits at most
one position. For triple, quadruple or quintuple lists each hit
charges \(U_k\) bits, the per-tuple price times the Stirling
number of the second kind for \(k\) primes and that tuple length.

Reuse the unconditional full-line moments for the count \(L\) of
such incidences in one block. They give
\(\mathbb E L\ge wm_k,\ \operatorname{Var}L\le w b_k m_k^2\).

| \(k\) | \(m_k\) | \(b_k\) |
|---:|---:|---:|
| 16 | 46,134 | 95,280 |
| 17 | 34,637 | 319,020 |
| 18 | 24,459 | 1,113,823 |

Covariance at distance \(s\) is bounded by \(\lambda^s\operatorname{Var}L\)
by the same contraction. For a prefix of \(n\) positions in complete
blocks, the variance bound becomes
\(n b_k m_k^2(1+2\lambda/(1-\lambda))\le n(b_k+1)m_k^2\).
Let \(v_k\) be the whole-year bit budget divided by \(m_k U_k\),
rounded up. For the event that the counted prefix fits for every
\(k\), Cantelli gives the upper probability
\[
 C(n)=\min_k\frac{n(b_k+1)}{n(b_k+1)+(n-v_k)_+^2},\qquad C(0)=1 .
\]
For one specified slot in the following block the
[upper prime probability](prime_norm_window_sampler_records.md)
is below \(p=1.086\cdot10^{-7}\) under Dirichlet GRH. Conditioning
the prefix event on its last start gives a function in \([0,1]\).
One walk step and Cauchy–Schwarz bound its joint probability with
that prime by \(p C(n)+\lambda\sqrt p\). Use \(\sqrt p<1/3000\).
Sum over all possible winning slots and add \(B2^{-25}\) once.

| Width | Blocks | Triple | Quadruple | Quintuple |
|---:|---:|---:|---:|---:|
| 65,536 | 160 | .329190 | .440575 | .166610 |
| 32,767 | 320 | .327458 | .438910 | .164868 |
| 8,192 | 1,536 | .330374 | .449675 | .166103 |
| 8,191 | 1,536 | .330371 | .449668 | .166102 |
| 65,535 | 192 | .333395 | .452606 | .169139 |

These ceilings retire the specified tuple streams. A direct sum
that combines events before emission, reuses events across blocks
or changes block order requires separate analysis.

## Reproduction

The [Python replay](prime_norm_window_sampler_walk.py) verified
225 exact walk probabilities against the hybrid bound on a
16-state example. The largest actual deviation from independence
was \(23103/262144\). The [C timing control](prime_norm_window_sampler_walk.c)
uses a 16 KiB byte table and eight interleaved lanes on a dummy
54,750,000-byte state. Two runs of two updates took 14.009, 9.350,
10.738 and 7.838 milliseconds for the individual updates on one
low-priority M4 thread. Independent polynomial arithmetic by binary
splitting checked midpoint, last word and XOR of every word after
each update. The charge of .25 seconds is an allocation. This
timing covers only the transition. The two parent runs used
1.38 CPU seconds and 1.61 wall seconds, peak 74,579,968 bytes.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_sampler_walk.py
~~~
