# A price target for an exact interference sign

On the first five million [sieved Riesel survivors](sieve.json), the
[aggregate sign](all_pairs.md) would need to cost **about 2.67 seconds
per sign**, including all screening overhead, to meet a one-year model
with two proof slots. The [current code](stream_signs.py) still examines
more than \(2^{332192836}\) rows per full-sized input. The price is a
research target. No prize-sized input has been screened this way.

The exact test kept all 10 primes and rejected all 22 composites
in three small blocks. The composites required **44 signs in total**.
The CPU spent 0.265 seconds on the screens, including inverse tables.
Two deterministic Lucas calculations on each passing input agreed
with ordinary trial division. [Replay data](stream_signs.json)

## A sign that needs no chosen factor

Let \(n=k2^m-1\) with \(m=332192808\) and \(k=2^{30}+1+6j\)
in the [block](proof.md). Every input has 100,000,009 decimal digits
and bit length \(b=332192839\). An even power cannot be 7 modulo 8.
For an odd proper power \(a^u=n\), the odd quotient
\((a^u+1)/(a+1)\) implies \(2^m\mid a+1\), impossible since
\(2^m-1>\sqrt n\). Each composite therefore has at least two
distinct prime factors. The surviving inputs are pairwise coprime
and all their prime divisors exceed \(2^{27}\).

For each input choose a start \(t\) as described below.
For \(j=0,\ldots,127\), set \(v=2^jt\bmod n\) and
\(I=\{x:n/4<x<n/2,\ \gcd(x,n)=1\}\). Compute the parity
\[
 A(v)=\#\{(x,y)\in I^2:xy=v^2\bmod n\}\bmod2 .
\]
Reject immediately if \(A(v)\ne[n<4v<3n]\).
For a unit \(t\), off-diagonal pairs cancel and the surviving
diagonal gives exactly the aggregate sign test. For a nonunit the
left side vanishes because both entries are required to be units.
This includes \(t=0\), which passes. Every prime passes.

For uniform \(t\) on a composite, the original all-roots discrepancy
word on all starts has the probability of any given prefix of length
\(j\le128\) within \(2^{-600}\) of \(2^{-j}\). This follows directly
from the [two bounds](all_pairs.md) with \(b\) replacing the reference
bit length. The code checks both ranges of factor counts.
On nonunits the revised test can pass only if the ordinary signs are
all positive. This set lies in two arcs of total length \(2^{-128}\)
and grid probability at most \(2^{-128}+2/n\). Adding the unit and
nonunit bounds gives \(2^{-127}+2^{-600}+2/n\).

## Sharing random bits across five million inputs

Use \(B=b+160\), \(r=22\). Draw two independent uniform
\((B+r)\)-bit integers \(a,c\) once. For the survivor at rank \(i\)
starting at zero use
\[
 U_i=\left\lfloor((a+ic)\bmod 2^{B+r})/2^r\right\rfloor,\qquad
 t_i=U_i\bmod n_i .
\]
This takes 83,048,256 bytes of initial randomness, rounded up.
Each new position takes one addition for the progression and a
reduction for the start. The \(U_i\) are pairwise independent. Given
the full state at \(i\), the increment \(c\) is still uniform. For
\(0<|i-j|<2^{23}\), the valuation \(v_2(i-j)\le22\), so the state
at \(j\) is uniform over one congruence class modulo at most \(2^{22}\)
with all high \(B\) bits uniform. This holds for every pair of ranks.
The program also checked all 28 pairs of eight indices over all 1,024
seed pairs in a scaled example.

Reduction to each \(n_i\) adds less than \(2^{-160}\) in total
variation. The union bound over five million inputs for even one
false pass is then **below \(2^{-104}\)**. No density assumption
enters this error bound.

## Work until the first successful proof

For a fixed set of composite inputs define \(T\) as the number of
signs the original all-roots rule would read, capped at 128. With
\(\epsilon=2^{-600}+2^{-160}\), its tail \(\Pr(T>j)\) lies within
\(\epsilon\) of \(2^{-j}\) for \(1\le j<128\). The first moment is
\(1+\sum_{j=1}^{127}\Pr(T>j)\). Telescoping gives
\[
 \mathbb E[(T-2)^2]=1-\Pr(T>1)+\sum_{j=2}^{127}(2j-3)\Pr(T>j).
\]
Each expression is below \(2+1/5000000\). The revised rule agrees
on unit starts. Across all five million positions, the sum of nonunit
probabilities is less than 14. Indeed at most
\(R=5000000\lfloor b/27\rfloor\) distinct primes occur, each at one
position. Their reciprocals sum to at most
\(\log(1+R/2^{27})\) by using the first \(R\) integers above \(2^{27}\)
and bounding the sum by an integral. Add \(5000000\cdot2^{-160}\)
for the reductions.

Charge all composites, even those after the first prime, and reserve
128 more signs for one prime. Nonunits add at most \(128\cdot14\)
to the expected cost and \(128^2\cdot14\) to the sum of centered
second moments. Since each workload is a function of its own start,
pairwise independence adds the variances. The total mean is below
10,001,921 and variance below 10,229,377. Chebyshev's inequality
bounds the probability of exceeding 10,100,000 signs by 0.001063402.
This remains valid for every fixed placement of primes.

Assume the [same independent prime model](quantum.md) with
per-position probability at least \(144762167/10^{15}\). The chance
of at least one prime in five million positions is then at least
0.515099172. Deducting every workload overrun and every false pass
gives **at least 0.514035770** under that model, conditional on the
time allowances being met. The model concerns finding and verifying
a prime. Award priority and publication are separate.

Allow two slots of 2,256,001 seconds, each rounded up from the
[Mersenne T4 timing](../../broad-screen/cuda/summary.json), for a
[deterministic Lucas proof](../folded-square/batch.md#independent-proof-for-a-selected-index)
and independent verification. Riesel timings at this scale remain
unmeasured. That leaves 27,023,998 seconds in 365 days for all
selection, sign production and overhead. Dividing by the cap gives
2.675 seconds per sign rounded down. Even the first sign needs a
different evaluation algorithm to approach this cost. The small
implementation caches inverses and scans the entire unit interval
per sign. An independent diagonal counter checked every decision.

    rtk proxy nice -n 19 python3 -B sieve.py
    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B stream_signs.py
