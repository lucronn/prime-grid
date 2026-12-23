# How many additive bits does a hidden zero require?

At width \(w=32767\), \(B=320\) blocks and \(d=4\) attempts,
a guarantee based only on the [mark and prime probabilities](prime_norm_window_sampler_iid.md)
requires **at least 12,379 additive bits per block** in the model
below. A 15-bit additive summary of raw counts gives success below
.000987 on one admissible distribution, even with free arithmetic
and proofs. The [15-bit XOR selector](prime_norm_window_sampler_walk.md)
acts on the results of nonlinear zero tests. Its guarantee therefore
depends on acquiring those tests.

## Inputs, observations and scope

Use cutoff exponent 32,000,000. Take the same constants
\(f=.0000006278750315806199\ldots\) and
\(\rho=.0000001072372707664595\ldots\) from the smooth mark
upper bound and prime lower bound. Define a synthetic law of
independent blocks with counts in \(\{0,1,2\}\). A zero is a mark.
Choose \(\pi=13/32,\ q=wf,\ \theta=\rho/f\).

* With probability \(1-q\) the block is empty. Its counts are
  independent with probability \(\pi\) of 1 and \(1-\pi\) of 2.
* With probability \(q\) the block is active. Replace one uniformly
  chosen count by 0. That slot wins with probability \(\theta\),
  independently of all counts and the other blocks.

Each slot has mark probability \(f\) and win probability \(\rho\).
The probability of a rival mark given a win is zero within the
block. These satisfy the inequalities of the sampling calculation.
This construction tests what can follow from those inequalities
alone. The distribution of counts on actual arithmetic lines may
have additional structure.

The decoder has at most one additive message per block. Write it as
\(M(c)\) with at most \(2^s\) possible values on the full count
cube \(\{0,1,2\}^w\), including intermediate inputs, such that
\(M(x+y)\) is computable from \(M(x),M(y)\) whenever the inputs
and sum are in range. This covers a fixed collection of modular
sums, parity masks or exact weighted sums with bounded total message
length. The combining rule can be any publicly known function.
Assume the decoder's only further observations on this block are
binary win or failure replies for its guesses. A separate status,
timing or mask carrying count information would also need charging.

Random tapes, including public coins, are independent of the input.
The decoder may adaptively order blocks, select the summary rule
before observing a block, use previous messages to choose later
rules, revisit summaries and adapt its next guess to failure. Access
to a second adaptive summary of the same counts, raw label features
or a nonlinear transform before forming the message is outside
this bound unless the whole resulting observation admits the same
additive encoding.

## Removing the dependence on proof replies

On each input and tape run the decoder with every guess answered
by failure. Let \(D_j\) be the resulting set of distinct positions
guessed in block \(j\), so \(\sum_j |D_j|\le d\). Until a first win,
the actual and hypothetical paths agree. A win occurs exactly when
the latter path contains a winning position. Repeated guesses count
once. Let \(A\) be the number of marks in these sets. Conditional
on the counts and tape the probability of success is
\(F(A)=1-(1-\theta)^A\).

To analyze one distinguished block, grant the simulator the
independent tape, its block index and the full raw data of every
other block. Call this side information \(R\). Even future summaries
of other blocks can be recomputed from \(R\) and the distinguished
message if the decoder chooses their masks adaptively. Prior to
accessing the distinguished block its summary rule depends only
on \(R\). If it is never accessed take a constant summary. This
defines a set \(D_R(c)\) from \(R\) and \(M_R(c)\) alone.
The conditioning is on independent raw inputs. Realized transcripts,
the decision to reach a block and survival through earlier proofs
can depend on its message. Conditioning on those events as though
independent would invalidate the argument.

## A random coordinate

Choose the distinguished block uniformly and independently.
Sample iid bits \(X_i\) with \(\Pr(X_i=0)=\pi\), and an independent
uniform coordinate \(T\). Send \(M_R(X)\). Given \(T\), combine
it with \(M_R(\mathbf 1-e_T)\), then simulate the decoder on
\(c=X+\mathbf 1-e_T\). The decoder sees the combined message.
Only the simulator uses \(T\) to form the sum and check
\(Y=[T\in D_R(c)]\).

Set \(\alpha=\Pr(Y=1\mid X_T=0)\) and
\(\beta=\Pr(Y=1\mid X_T=1)\). The first conditional law is exactly
an active block, so \(\mathbb E A=Bq\alpha\). In the second law
the hidden position has count 1, and every other count has the
ordinary positive distribution. For a fixed \(T=i\), its density
relative to the empty-block law is \([c_i=1]/\pi\). Therefore
\[
 \beta=
 \frac{\mathbb E\sum_{j:\,j\ {\rm empty}}
                 |\{i\in D_j:c_i=1\}|}{Bw(1-q)\pi}
 \le\frac{d-\mathbb E A}{Bw(1-q)\pi}.
\]
Every null guess uses an attempt outside the \(A\) marked guesses.
This reasoning allows general additive responses and randomized
decoding.

For a separate weaker check, grant \(d\) guesses **per block**.
Given \(c\) when \(X_T=1\), the hidden coordinate is uniform
among its entries of value 1, by the same density formula. Their
number is \(1+\mathrm{Bin}(w-1,\pi)\). Even seeing all of \(c\)
gives
\[
 \beta\le d\int_0^1(1-\pi+\pi t)^{w-1}\,dt
       =\frac{d(1-(1-\pi)^w)}{w\pi}.
\]
The bound \(2d/w\) follows at \(\pi=1/2\) for any combining
operation satisfying the observation model.

## Information and attempt budget

Write \(h\) for binary entropy in bits. The information in the
single decision about \(X_T\) is
\[
 J_\pi(\alpha,\beta)=h(\pi\alpha+(1-\pi)\beta)
                     -\pi h(\alpha)-(1-\pi)h(\beta).
\]
By data processing and conditional independence of the bits,
\[
 J_\pi(\alpha,\beta)
 \le I(X_T;R,T,M_R(X))
 =\frac1w\sum_i I(X_i;M_R(X)\mid R)
 \le\frac1w I(X;M_R(X)\mid R)
 \le s/w .
\]
The penultimate step uses subadditivity of conditional entropy.
The message \(M_R(X)\) precedes the choice of coordinate
in this simulation. The bound applies to randomized messages by
including their independent random tapes in \(R\).

For a fair prior, Pinsker gives
\(\alpha\le 2d/w+\sqrt{2s\ln(2)/w}\). A union bound
\(Bw\rho\alpha\) then gives .028601 as an upper bound at
\(s=15\), and a necessary 4,669 bits for .50. This check needs
only the per-block limit on guesses.

For the stronger calculation return to the shared attempt cap
and \(\pi=13/32\). Let \(C\sim\mathrm{Bin}(B,q)\) be the active
count, and \(L=\min(C,d)\). Since \(A\le L\) and all increments
of \(F\) through \(d\) are at least
\(v=\theta(1-\theta)^{d-1}\),
\[
 \mathbb E F(A)\le \mathbb E F(L)-v(\mathbb E L-\mathbb E A).
\]
The [stopping law](prime_norm_window_sampler_iid.py) gives
\(\mathbb E F(L)=.510904710462\ldots\) and
\(\mathbb E L=3.845896258780\ldots\). Thus reaching .50
requires \(\mathbb E A\ge3.733912704358\ldots\). At equality
the bounds give \(\alpha=.567158294440\ldots\) and
\(\beta\le6.377821\cdot10^{-8}\). For \(\alpha>\beta\),
\(J_\pi\) increases with \(\alpha\) and decreases with \(\beta\)
by concavity of \(h\). The required message length is at least
\(12378.5184388396\ldots\) bits. Applying just the union bound at
target .000987 forces more than 15.00328 bits.

## Replay

The [control](prime_norm_window_sampler_planted.py) uses 180-bit
Arb intervals. A separate 50-digit calculation sums all 321
binomial masses and evaluates the information as two relative
entropies. The midpoints agree within \(10^{-37}\). Exhaustive
width-three controls with two blocks, both public-coin orders and
moduli 2, 3 and 5 checked 2,400 failure paths, 6,144 outcome
replays and 5,760 additive reconstructions. The first response
selects the second mask. Failure can return the decoder to the
first block. A further 1,022 cases checked the reciprocal count
of indistinguishable entries.

Three low-priority M4 runs including a precision diagnostic used
1.32 CPU seconds, 1.39 summed wall seconds and peak RSS
71,909,376 bytes. The first check required the entire inherited
smooth-level interval to agree to \(10^{-35}\). The final check
uses \(10^{-28}\) on enclosures and the separate midpoint test
above. Both physical thresholds are tested directly with intervals.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_sampler_planted.py
~~~
