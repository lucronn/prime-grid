# How much can a residue predictor replace?

Consider the [eight lines](proth_diffusion_pascalprefix.md) on a fresh
draw. Even unlimited training and computation on the features specified
below give at most **0.0001802%** chance that a list of 14 guesses
contains a prime. A prediction of the first requested parity must be
wrong on more than **20.78136%** of draws. These are conditional
bounds under Dirichlet GRH. They apply to nonlinear, randomized and
adaptive selection rules with the stated input restrictions.

The predictor knows the common e and v in full. Divide \([J/2,J)\)
into \(2^d\) equal intervals and reveal which one contains each start y.
Give the predictor one of these options for learning residues.

* One modulus \(R\le2^a\) per start, fixed before seeing e or the
  unrevealed parts of the starts, with \(d+a/2\le3600\).
* Adaptive residue requests. On each path, for each start, the least
  common multiple of all moduli used for that start is at most \(2^a\),
  with \(d+3a/2\le3600\).

Thus at \(d=0\) a fixed modulus can be as large as \(2^{7200}\), or the
adaptive combined modulus as large as \(2^{2400}\). The model can use
any function of these inputs. Extra advice from outside the draw must
be independent of the draw. We also allow q further binary replies,
each an arbitrary function of the whole draw and previous history.
These replies can be interleaved with the permitted features. The
outputs must be at most k positions among the eight lines.

Under these conditions
\[
 \Pr(\text{some output is prime})
 \le k\,2^q b+2^{-69},\qquad
 b=p_+(1+1/Z)^{300}<1.286975\cdot10^{-7}.                     \tag{1}
\]
Without extra replies a 50% chance requires listing at least 3,885,083
positions. With one output, even 21 perfect additional replies give
at most **26.98981%**. So a scheme using these features needs at least
22 further binary replies for one output, or 21 for two. The exact
decoder uses 23 or 22. These are information requirements for the
stated features. A computation that operates directly on the other
bits of y can fall outside this model.

[Checks and constants](proth_diffusion_pascalprefixpredict.py) ·
[Separate exact table bound](proth_diffusion_pascalprefixrank.md)

## Conditioning on visible features

Fix a line, position i, slope v and high interval \([L,L+B)\),
\(B=J/2^{d+1}\). For the moment fix any allowed R. Put
\(r=(y-L)\bmod R\) and let \(m_r\) count the starts in this class.
The step in the candidate is \(Q_R=3FAR\). Take the common interval
\[
 [N_i(L,e=0),\ N_i(L,e=0)+Q_R\lceil B/R\rceil).
\]
The offsets \(3F(e+Ar)\) are distinct and less than one step for
\(0\le e<A,\ 0\le r<R\). The interval contains all the desired
terms, including when R does not divide B. The step is below
\(2^{197264346}\), much smaller than any candidate. The extra endpoint
therefore still lies below X. A nonunit class contains no primes.
At most 300 new distinct prime divisors of R can be larger than
\(Z=2^{24}\), since \(R\le2^{7200}\). Their totient correction is at
most \((1+1/Z)^{300}\). All smaller primes divide \(3F\).
The progression main term for each unit class is consequently at
most \(b\lceil B/R\rceil\).

Let \(P_{e,r}\) denote the conditional prime probability for the true
cell with \(m_r\) starts. Weighting each cell by its actual size gives
\[
 \frac1{AB}\sum_{e,r}m_r(P_{e,r}-b)_+
 \le \frac{2^{81}\sqrt{XAR}}{AB}+\frac{bR}{B}
 = 2^{d+1}\sqrt R\,\xi+\frac{bR}{B}.                          \tag{2}
\]
Indeed the first term is Cauchy applied to the
[progression error](proth_diffusion_pascalsharedodds.md#a-common-interval-for-distinct-residue-classes)
over the distinct unit classes. The second pays for the fewer than
R padding positions per e. This use of \(m_r\) cancels the denominator
in the true conditional probability. The bound holds for each fixed
choice of all other starts, by independence.

## Adaptive choices and arbitrary extra replies

Fix independent randomness. Simulate each of the \(2^q\) possible
extra reply words, padding early returns. Stop any forced simulation
that exceeds a budget and ignore paths with no output. For one candidate position,
fix all other starts along with e, v and the high interval of its line.
Given one simulated word, each possible transcript of the permitted
residue requests is a single class r modulo their least common multiple
R on this interval. This follows by induction, since each next modulus
is determined by the transcript so far. Empty classes can be dropped.
A coarser observation can always be refined by giving the full residue.

For that candidate retain the classes where a simulated output includes
it. Merge identical \((R,r)\) pairs across words. Their union covers
all actual opportunities to select the candidate. When different R
give overlapping classes, count both for an upper bound. For the main
term b, the total mass of the classes summed over positions is at most
\(k2^q\), since before merging, each word on each input supplies at most
k outputs. For the positive errors, each cell is used at most once for
its position. Thus we may charge all cells in (2), even when the
selection rule depends on e and the other starts.

For a fixed allowed modulus the first term costs at most
\(2^{3601}\xi\) per position. In the adaptive case sum over all
\(R\le2^a\), using \(\sum\sqrt R\le2^{3a/2}\), for the same bound.
In both cases the padding error is below \(2^{-100000000}\), even
after summing moduli for a position. As \(\xi=2^{-3694}\) and the
total number of positions is below \(2^{23}\), the entire positive
error is less than \(2^{-69}\). This proves (1).

## Error in guessing the opening bit

Now allow only the stated visible features, with no extra replies.
Write O for the event of an odd number of primes on the first line,
\(T=2^{22}\), \(\mu=\Pr(O)\), w for the probability of predicting one
and z for the true positive probability against O. By the
[shared-slope estimate](proth_diffusion_pascalprefix.md#shared-slope-probability),
\[
 \mu\ge a_T-2^{-1000},\qquad a_T=Tp_- -T(T-1)p_+^2.
\]
Whenever O holds there is at least one prime. Running the same cell
bound on the event of a positive prediction yields
\(z\le Tb\,w+2^{-69}\), since the list is the whole first line on
that event and empty otherwise. Here \(1/2<Tb<1\). It follows from
\(z\le\mu\) that
\[
 \mu+w-2z\ge (1/(Tb)-1)\mu-2^{-69}/(Tb).
\]
The true first coefficient can differ from O if an omitted point or
composite mark changes the parity. Subtracting the
[per-position charges](proth_diffusion_pascalprefix.md#charging-incorrect-marks)
gives the error floor
\[
 (1/(Tb)-1)a_T-T(f+u_{30})-3\cdot2^{-69}>.2078136 .
\]
This is a bound on predicting the first bit. Formula (1) separately
bounds the probability of selecting an actual prime.

## Reduced checks

The replay used integer counts to check 588 common intervals, including
420 uneven divisions, 12,768 residue cells and 672 nonunit classes.
Across 27 adaptive scenarios it checked 1,585 candidate incidences
and removal of 1,134 duplicate cells. The analytic constants used
128-bit Arb intervals. One low-priority thread used 0.022335 Python
CPU seconds and 64,847,872 peak resident bytes.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u proth_diffusion_pascalprefixpredict.py
~~~
