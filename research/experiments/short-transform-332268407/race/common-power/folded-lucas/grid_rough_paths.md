# Sampling the rough progression with a short random walk

The [one-draw law](grid_rough_draw.md) at \(b=96,878,845\) can be
sampled within **0.019141 total variation** using ordinary primality
queries and uniform random integers. The generator omits triples and
directly places a prime or a product of two primes in the progression.
It uses **546.66 to 546.83 million full-size primality queries per
output on average**. Counting only the final hit gave an earlier
lower bound of 60.8 million. The walk also finds primes on paths
it subsequently discards. Stopping at the first such hit reduces the
discovery procedure to independent uniform draws from the progression.

The [replay](grid_rough_paths.py) tested 16,384 draws on the reduced
progression. Its calculated TV distance was 0.00312271. The sampler
returned 9,263 primes after testing 686,178 whole labels. Direct
uniform draws reached the same number of positives in 75,247 tests.
Both counts allow repeated draws. The deep screen is used only for
validation at small size.

## Constructing a path

Fix a good q, and use \(X=2^N,\ N=332192810,\ m=2q\) and the M labels
\(n_0+mk,\ 0\le k<M\) through V as in the linked calculation. Write
\(R=\lfloor\sqrt V\rfloor,\ Y=2^b\). Here \(Y<R\) and \(Y^4>V\).
The constants are \(K=2^{22}\) and \(h=10\).

1. Run the [descending chain](grid_norm_sampling.md#an-exact-alternative-using-a-descending-chain)
   from R, repeatedly replacing its value j by a uniform integer
   from 1 to j. Stop at the first value at most Y. Among visits
   above Y, keep only prime visits. Restart on the second prime
   visit, even if the same prime was visited twice. Set d to the
   sole prime visited or to 1 if there was none.
2. Take \(k_0=-n_0/m\bmod d\) in the range 0 through \(d-1\), with
   zero for \(d=1\). Start at height 1. With probability \(1/(K+1)\)
   move up one and restart from step 1 on hitting h. Otherwise try a
   complement as follows.
3. Draw U uniformly from 0 through \(M+R-1\). Put
   \(k=k_0+d\lfloor U/d\rfloor\). If \(k<M\), put
   \(P=(n_0+mk)/d\). Move down one only if \(P\ge d\) and P is prime.
   On reaching zero return \(dP\). Otherwise continue the same walk,
   retaining the current height on a failed complement.

Each prime label has exactly the path \(d=1\). Each surviving
semiprime, including a square, has the unique path with d its smaller
prime. All returned labels are in these two classes. Each allowable k
has exactly d preimages U because the last interval ends before \(M+d\).

The independent geometric visit counts of the descending chain give
unconditional probability \(C/d\) of starting the walk for d, where
\(C=\prod_{Y<p\le R}(1-1/p)\). This follows by setting all visit
variables through Y to one in the linked recurrence. Let \(A_d\)
count valid complements. A complement attempt hits with probability
\(p_d=dA_d/(M+R)\). Ignoring stays, the ratio of down to up probabilities
is \(r_d=Kp_d\). The elementary two-boundary walk started at one
reaches zero with probability
\[
 r_d\,\frac{1-r_d^{h-1}}{1-r_d^h}.
\]
Indeed the hitting probabilities solve the linear recurrence with
boundary values 1 and 0 and basis \(1,r_d^j\) at height j.
The last down step is uniform among the valid complements. Each
retained label thus has probability per chain
\[
 \frac{CK}{M+R}\,\frac{1-r_d^{h-1}}{1-r_d^h}.
\]
The walk allows millions of complement attempts on the same d while
keeping the distortion small.

## Bounding the distortion

Write \(L=V-X\). Since \(L>X/3,\ m<2^{110948865}\) and
\(R<2^{166096406}\), we have \(L/(dm)>2^{55147537}\).
The interval Brun–Titchmarsh inequality of Montgomery and Vaughan for
the reduced class \(P=d^{-1}\bmod m\) gives
\[
 A_d\le\frac{2L}{d\varphi(m)\log(L/(dm))},\qquad
 r_d\le\frac{4.0001 K}{55147537\log 2}<0.44 .
\]
Here \(L\le mM\) and \(q/\varphi(q)<1+2^{-492}\).
The walk therefore acts like thinning a uniform draw on the retained
labels by a relative loss at most \(0.44^9<0.000619\).

To bound the omitted fraction, apply the [bilinear estimate](grid_rough_draw.md#counting-the-surviving-composites)
separately to d prime and to d the product of two primes above Y,
allowing repeats. These two extra coefficient sequences have the same
support and energy bounds. Their additional failure probability is at
most \(2\cdot2^{-91}\). In the log-weighted decomposition they select
semiprimes and triples respectively. The repeat correction remains
bounded by the original one. The positive partial summation there gives
the following bounds in units of the number of prime labels. Write
\(v_-=N/b-1,\ v_+=(N+1)/b-1,\ e=2^{-70}\), and
\[
 J(v)=\int_2^v\frac{\log(t-1)}t\,dt .
\]
The semiprime ratio is at most \(\log v_++e\), the triple ratio at
most \(J(v_+)+e\), and the total ratio at least
\(1+\log v_-+J(v_-)-e\). These are the two separate contributions to
the same harmonic sum. Thus the triple fraction is below 0.018522.
Coupling by rejection gives TV below \(0.018522+0.000619=0.019141\).
The prime probability exceeds
\((1-0.44^9)/(1+\log v_++e)>0.52948\).
These assertions are conditional on the good q event. Its failure
and duplicate abort together cost less than \(2^{-60}\).

## Cost

The harmonic prime estimate gives
\(\log C=-\log(\log R/\log Y)+O(2^{-980})\), since the higher
terms cost at most \(1/(Y-1)\). Thus \(C>0.58\).
The prime-window bounds and \(M\ge2^{221243944}\) give
\(8.65\cdot10^{-9}<p_1<8.70\cdot10^{-9}\), using
\(m(M-1)\le L\le mM\) and \(R/M<2^{-1000}\).
The prime branch alone gives acceptance per chain above
\(0.58K(8.65\cdot10^{-9})(1-0.44^9)>0.021\).

The expected number of prefix tests is at most
\(1+\log(R/Y)\) by summing \(1/(j-1)\) over all visits above Y.
The expected upward drift per moving step is at least \(0.56/1.44\),
so the expected number of moves is at most \(9(1.44/0.56)\)
by summing the drift until absorption. At most K complement attempts
are needed in expectation until a move. Dividing by acceptance bounds
the total expected number of primality calls below seven billion.

### Counting abandoned walks

Only \(d=1\) can return a prime. Each valid test on this branch
draws a fresh uniform whole label. Write \(p=A_1/M\) for its prime
fraction, \(\lambda=M/(M+R)\) for the chance an attempted index is
valid, \(r=K\lambda p\), \(w=(1-r^{h-1})/(1-r^h)\) and \(s=rw\).
A walk on this branch returns a prime with probability s. Its mean
final height is \(h(1-s)\). If U is the expected number of upward
steps, the expected number of downward steps is \(rU\). Each step
opportunity gives a valid test with probability \(K\lambda\) times
its up probability. Summing these conditional expectations until
absorption gives
\[
 U=\frac{h(1-s)-1}{1-r}, \qquad
 \mathbb E[\text{whole-label tests per visit}]=K\lambda U .
\]

Let \(\theta\) be the fraction of outputs that are prime. The expected
number of visits to this branch per output is \(\theta/s\), since each
visit has the same chance s to end in success. From the path weights
above, \(\theta=w/(w+B)\) where
\[
 (1-0.44^9)(\log v_- - e)\le B\le \log v_+ + e .
\]
Using the [raw prime bounds](grid_select_fourier.md#full-interval)
with relative error widened to \(2^{-47}\) to absorb \(q/\varphi(q)\)
and \(1-2^{-1000}<\lambda\le1\), interval arithmetic gives
\[
 0.52981<\theta<0.52997,\qquad
 546666000 < K\lambda U\theta/s < 546826000 .
\]
Waiting for a **returned prime** costs \(K\lambda U/s\) whole-label
calls on average, about 1.032 billion. This is 8.962 times the mean
for direct draws, before charging prefix and smaller complement work.

For discovery, every positive whole-label test already identifies a
prime. Skipping all other branches and stopping there costs \(1/p\),
about 115.13 million calls on average. The 50% crossing is
\(\lceil-\log 2/\log(1-p)\rceil=79,801,519\) uniform raw draws.
These figures assume the stated good q and exact primality answers.
They count inputs, including easy composites, and give no runtime
estimate for an individual test. The [archived Mersenne schedule](grid_census.md)
uses a different population and a separate timing model.

## Reduced checks

At \(X=2^{25}, q=29\cdot31, M=16384, b=8, K=1, h=10\), independent
enumeration of the complement progressions found 1,987 prime labels
and 1,525 semiprimes. The small primorial check found 3,523 survivors.
The missing eleven are triples. Every walk ratio was below 0.59. Direct
summation of the path weights gave prime share 56.57806%. The simulated
draws used 183,893 chains, 615,523 prefix tests and 997,685 complement
tests. Among the latter, 686,178 tested whole labels and **82,698**
were positive. Only 9,263 positives reached the final output. The drift
formula predicts 41.572 whole-label calls per output and the replay
used 41.881. A separate direct run used the same progression and
FLINT predicate. One low-priority run took 1.230 CPU seconds for
the instrumented walk and 0.022 seconds for direct draws. These times
include Python sampling and bookkeeping on the small inputs.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B grid_rough_paths.py
~~~
