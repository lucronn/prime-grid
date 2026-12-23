# Can a changing screening depth rescue the search?

On one fresh [affine line](grid_affine_depth.md#drawing-the-line), even allowing
the screen to change after each unsuccessful uniform draw, the chance of
finding a prime in one T4-year is **below 0.03842%** under the
[explicit traffic assumptions](grid_affine_depth.md#what-one-gpu-could-cover).
The same calculation stays below 50% at 1,556 T4-years. An independent
bound using just Brun–Titchmarsh for the prime count stays below 50%
at 529 T4-years for any eligible fixed q with fresh A and B.

| How q is chosen | T4-years | Upper bound on success |
|---|---:|---:|
| Fresh, prescribed sampler | 1 | 0.03842% |
| Fresh, prescribed sampler | 1,556 | 49.9775% |
| Any eligible fixed q | 1 | 0.1151% |
| Any eligible fixed q | 529 | 49.964% |

These are ceilings on finding a prime. They give no completion time for a
discovery. Both cases use the original acceptance rule through 4,096
and fresh random A and B. They allow free proof completion, free
replay and advance knowledge of how many primes survive. Choosing
specific positions by a predictor or testing a group with a shared
operation falls outside the model. The saved deterministic line has
fixed A and B, so its outcome requires separate evaluation.

[192-bit interval replay and exact controls](grid_affine_sanity.py)

## How much can a change after a miss help?

For a fixed line let P count primes. All screens under consideration
preserve them. The sets of surviving labels are nested. A test selects
one uniformly from the current survivors excluding earlier tests.
Charge for the deepest screen visited and each attempted test.

Follow a random path of misses by drawing uniformly from the nonprime
choices at each step. Multiply the successive conditional miss
probabilities from the original policy. End the path with product zero
when a hit is certain. The expected product is the original probability
of failure by expansion over paths. This handles a policy that changes
the cutoff based on the identities of previous failures.

For any such path let S be the number of survivors at the deepest
screen and r its test allowance. Before draw i, starting at zero,
there are at least \(S-i\) choices remaining. The path product is
at least the miss probability of taking \(\min(S,r)\) draws at that
deepest screen from the start. Hence even an adaptive policy is
bounded by the best fixed depth **for that particular line**. The
best depth may vary across lines. Exact recursion recovered this
upper envelope for 1,372 small nested populations with one to four
primes, zero to six composites in each of three groups and test
caps 5, 4 and 3.

For the budget calculation group cutoffs at
\(Y=\lfloor 2^{j/4}\rfloor,\ 240\le j\le344\). Grant the screen
through \(2^{60}\) for free. In each later group charge at its lower
endpoint y, allowing at most
\[
 r=\left\lfloor\frac{\text{available bytes}-
 ((1-0.05/\log^2 y)y/\log y-8)/8}{9186953301800082}\right\rfloor
\]
tests, using the [theta bound](grid_reciprocal_flat.md#bounding-the-benefit-of-small-prime-screening)
and 320 GB/s for 365 days per T4-year. Grant survival at the upper
endpoint Y. Once the screen alone exceeds the budget, all deeper
cutoffs are excluded. With \(S_Y\) survivors at that endpoint, the
bin's hit probability is at most
\(1-(1-P/(S_Y-r+1))_+^r\) when \(S_Y\ge r\), and at most one
otherwise. When \(P=0\) take zero throughout.

## Survivor count at fixed B

Use the [line notation](grid_affine_depth.md#drawing-the-line) and
fix B and q while varying A. Products here run over eligible primes
\(p\le Y,\ p\nmid qW\). Set
\[
 V=\prod_p (1-1/p),\quad \mu=MV,\quad
 C_Y=\prod_{p\mid B}(1-1/p)^{-1}.
\]
Write \(I_Y\) for the indicator that none of the eligible primes
dividing B divides the first label. Outside this event \(S_Y=P=0\).
The product of these common primes divides \(B\le K/2^{54}\).
Thus \(|E_A I_Y-1/C_Y|\le2^{-54}\) by complete periods.

For a single position the ideal survival probability is V.
For two positions at gap d the ideal probability is
\[
 V^2 C_Y\prod_{p\nmid B}
 \frac{p(p-2)}{(p-1)^2}\left(1+\frac{[p\mid d]}{p-2}\right).
\]
Indeed, one residue of A is excluded when p divides B or d, two
otherwise. Expanding the latter product and bounding the number of
ordered distinct pairs whose gap is divisible by t by \(M^2/t\)
replaces each \([p\mid d]\) by \(1/p\) in the upper bound. Each
factor then equals one. The ideal first and second moments of
\(S_Y\) therefore equal \(\mu\) and at most \(\mu+\mu^2 C_Y\),
respectively.

The replacement by complete periods costs less than \(2^{-827}\)
per single or pair event. For \(Y\le2^{86}\) the sum of local
exclusion probabilities is bounded by \(2\sum_{p\le Y}1/p<10\)
and \(V>1/20\) by the same [primorial bounds](grid_reciprocal_flat.md#bounding-the-benefit-of-small-prime-screening).
Use inclusion–exclusion through orders 255 and 256. The gap between
the ideal truncations is at most \(10^{256}/256!\). Up to these
orders there are at most \(257\cdot2^{87\cdot256}\) residue classes
to count, each with error at most \(1/K\). These errors combined
give the stated tolerance.

Since \(S_Y I_Y=S_Y\), expanding the square yields
\[
 E_A\big(S_Y/(\mu C_Y)-I_Y\big)^2
 \le 1/\mu+2^{-53}.
\]
The terms \(1/C_Y\) from the pair bound and the indicator cancel
the cross term. The replay also checks the unnormalized variance
bound exactly for 6,930 small choices of A and B over complete periods.

## A simultaneous bound across all depths

Write \(I_0,C_0\) for the common-prime quantities through 4,096,
\(J=E I_0\). Let \(m_Y\le\mu\) be M times the lower bound on V from
the primorial estimate. Put \(L_Y=m_Y-r+1>0\). Set
\[
 t=\max_Y I_Y\left(1-\frac{(S_Y-r+1)_+}{C_Y L_Y}\right)_+,\qquad
 v=\frac1J\sum_Y (m_Y/L_Y)^2(1/m_Y+2^{-53}).
\]
Each term in the maximum is at most \(m_Y/L_Y\) times
\(|I_Y-S_Y/(\mu C_Y)|\), since \(C_Y\ge1\) and
\(m_Y\le\mu\). The square of a maximum is bounded by the sum
of the squares. Thus \(E[t^2\mid I_0=1]\le v\).

Choose R equal to half the free-screen test allowance rounded down.
Define
\[
 a=\max_Y \frac{\max(r,R)}{L_Y},\qquad
 g(x)=1-(1-ax/R)_+^R,\quad H=g(P/C_0).
\]
For \(P>0\) all \(I_Y=1\) and \(C_Y\ge C_0\).
If \(t<1\), the hit probability for every bin is at most
\(g(P/(C_0(1-t)))\). To see this, first increase r to
\(\max(r,R)\) in the exponent while holding its denominator fixed.
Then use that \(1-(1-x/n)_+^n\) decreases with n at fixed
\(x\ge0\). Concavity of g bounds the result by \(H/(1-t)\).
Capping at one gives the bound \(H(1+t)+t^2\), also valid for
\(t=1\).

Let \(p_*\) bound \(E_A P\) uniformly in B. Averaging
\(1/C_0\) over B gives at most \(J+2^{-54}\).
As \(P=0\) outside \(I_0\) and \(J>0.98\), Jensen gives
\(E[H\mid I_0=1]\le h=g(p_*(1+2^{-53}))\).
Cauchy–Schwarz and \(H^2\le H\) give the final upper bound
\[
                    h+\sqrt{hv}+v .
\]
At one year, 49 bins contribute, \(R=549\), and the maximum rate
occurs in the bin ending at \(\lfloor2^{66.5}\rfloor\) with
1,072 draws. Here \(v<1.004\cdot10^{-8}\).

For fresh q use the [first moment](grid_affine_depth.md#prime-count-on-one-attempt)
\(p_*<1745.046637\) for good q and add the global loss below
\(2^{-53}\). For any eligible fixed q, the K values of each
position as A varies occupy a single reduced class modulo qW.
[Brun–Titchmarsh](https://doi.org/10.1112/S0025579300004708) gives
\(p_*\le 2M(qW)/(\varphi(qW)\log K)<5240.298\).
This separate check uses neither the exceptional-conductor estimate
nor a prime-pair estimate. Failure to draw an accepted line or to
complete a proof can only reduce success.

Run the replay from this directory.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_affine_sanity.py
~~~
