# Classical sampling of the signed grid

The [signed Fourier grid](grid_select_fourier.md#signed-input-and-ideal-output)
can be sampled classically without listing its denominator groups.
On 16,384 labels, the resulting probability of drawing a prime is
**34.4539%**. Uniform sampling gives **12.1277%**. Uniform sampling
after ordinary screening through the same 63 gives **43.10195%**.
The classical method samples the ideal real-space wave exactly.
The earlier projected transform has a separate loss from bin erasure.
[Replay](grid_select_recursive.py)

At 1,537 bits, a 289-column recurrence with 124 prime inputs represented
**13,425,454,041,458,315,855,793,063,779,647** denominator groups and
over \(2^{370}\) frequencies. The gain at a prime was only **5.86666**
times uniform on a complete period. The number of distinct prime
inputs controls the attainable gain.

For the full 100,000,001-digit candidate interval and a fresh
[candidate step](grid_select_fourier.md#full-interval), even
\(2^{9,009,449}\) distinct prime inputs give less than **50% in 14
attempts** within the divisibility model below. This bound also covers
arbitrary interactions between the divisibility bits. It counts prime
inputs even if they are represented implicitly.

## A recurrence for drawing a residue

Write \(n_k=L+mk\) with \(0\le k<T\). Choose distinct odd primes p
coprime to the step m. Let \(h_p=p-1\) for \(p\le31\), \(h_p=p\)
otherwise. Give p cost \(e_p=\lceil s\log_2p\rceil\) for a positive
integer resolution s. At cap B take the real amplitude
\[
 A(n)=\sum_{j\le B}[z^j]\prod_p\big(h_p+(1-p\,1_{p\mid n})z^{e_p}\big).
\]
After division by the common factor \(\prod_p h_p\), this is the signed
Ramanujan wave over all squarefree d made from the chosen primes
with total cost at most B. Indeed \(\mu(p)c_p(n)=1-p\,1_{p\mid n}\)
and the summands multiply. With \(B=sb\), the subset has \(d<2^b\).
Some denominators near the cutoff may be lost to rounding. We verify
exact agreement with the sharp cutoff separately for the small grid.

On a complete residue system modulo \(Q=\prod_p p\), the variables
\(b_p=1-p\,1_{p\mid n}\) are independent, of mean zero and second
moment \(p-1\). After fixing a prefix of their values, let F be the
prefix product polynomial above. For the remaining suffix calculate
\[
 H(z)=\prod_{p\text{ in suffix}}(h_p^2+(p-1)z^{e_p}),
 \qquad
 V(F,H)=\sum_{a\le B} H_a\Big(\sum_{j\le B-a} F_j\Big)^2.
\]
Distinct subsets of suffix variables are orthogonal, since a variable
in their symmetric difference appears exactly once. Thus V is exactly
the conditional mean square of A. If the next prime p divides n, let
\(V_1\) be the new conditional mean square. Let \(V_0\) denote the value
on a miss. Then \(V_1+(p-1)V_0=pV\).

Choose divisibility with probability \(V_1/(pV)\). In the miss branch
choose a uniform nonzero residue of n modulo p. The conditional
probabilities telescope, so each residue k modulo Q is returned
with probability proportional to \(A(n_k)^2\). The implementation
uses integer draws. All polynomials truncate at B. Computing suffixes
and drawing one mask use \(O(r(B+1))\) arithmetic operations for r
prime inputs, plus the residue lift. The coefficients can have
\(O(\log Q)\) bits. These are arithmetic counts.

Generate a uniform lift into \([0,Q\lceil T/Q\rceil)\) and reject if
\(k\ge T\). This gives the exact finite-block law. The direct lift
becomes expensive when Q exceeds T. In the 1,537-bit control,
\(q=2^{521}-1,\ m=2q,\ X=2^{1536}\), with L and T chosen as in the
original full-interval rule. Here \(T=2^{1014}\), Q has 961 bits, and
\(Q/T<2^{-32}\). We used all odd primes through 700, \(s=1,\ B=288\).
Four complete draws matched all divisibility bits after lifting.
Counting complete periods bounds the finite-block gain at any prime
between the stated period gain divided by \(1+Q/T\) and by \(1-Q/T\).
The 1,537-bit check exercises selection and residue consistency.

## When the full period exceeds the block

Take \(L=33556075,\ m=1798,\ T=16384\), and use all admissible
primes through 63 at \(s=16,\ B=96\). For each of the 32 masks on
the first five primes through 13, compute its prefix polynomial F.
The prefix period is 15,015. Each pair of remaining prime costs has
sum above 96, so the remaining wave is affine in divisibility,
\[
 A(n)=a+\sum_{p\text{ in tail}}c_p\,1_{p\mid n}.
\]
The code forms a and the signed coefficients by convolution with the
prefix. For each mask, start with the product of the known divisors.
Multiply by successive smallest tail primes while the product stays
below or equal to the largest grid label. This bounds the number of
possible tail hits by k. The sum of the k most negative changes and
the sum of the k most positive changes, padding with zeros, bound
the range of shifts from a. Let W be the larger square at the endpoints.

Sample a prefix mask proportional to W times its count of residue
classes. Lift as above on the prefix period. For a valid position,
accept with probability \(A(n)^2/W\). Each label now has the same
proposal constant times its intended weight. This version lists the
32 prefix masks. It evaluates the tail after drawing a candidate.
The wider control uses the conditional recurrence directly.

* Exact acceptance was 8.53154%. Summing the integer weights over
  the 1,987 independently verified primes gave a 34.4538966% prime
  fraction among accepted labels. The resulting signed amplitudes
  agreed with an independent 621-frequency reference on every label
  to within \(10^{-11}\) after normalization.
* A seeded run took 194,250 proposals for 16,384 draws with replacement,
  including 5,512 prime draws. The raw prime classifications and the
  full reference wave serve only for validation.

## How many prime inputs are necessary?

Let \(N=332192810\). The
[step estimate](grid_select_fourier.md#full-interval) gives a good q
except with probability at most \(2^{-38}\). For each good q the whole
grid has prime fraction at most
\[
 P=\frac{2(1+2^{-48})(1+2^{-492})}{N\log 2}.
\]
Use the whole grid or choose a fresh uniform aligned block each trial.
A rule may assign any nonnegative weights depending only on the
divisibility bits of the current label by the selected primes below
\(2^N\). The weights and primes may depend on the block, q and past
history. Draw from normalized weights within the block. An empty
selection is a miss. For adaptive per-label queries with a fixed
decision tree, it suffices to count the primes along the all-miss
branch. Every prime label follows that branch, as does every label
avoiding its primes. Randomized mixtures inherit the same bound.

If that all-miss set occupies a fraction at least v in every block,
the conditional prime probability in a block is at most its raw
prime fraction divided by v. This follows because the weight is
constant on the all-miss set. Averaging over the fresh uniform block
gives \(P/v\). Selecting the block using extra information or
distinguishing the nonzero residues of a prime needs a different
analysis.

| Minimum block bits | Distinct prime inputs allowed | Cutoff exponent b | Upper chance in 14 attempts |
|---:|---:|---:|---:|
| 32,292,712 | \(2^{29}\) | 35 | 0.00026282% |
| 32,292,712 | \(2^{84}\) | 90 | 0.00067560% |
| 32,292,712 | \(2^{1509980}\) | 1,510,000 | 10.756780% |
| 221,243,944 | \(2^{9009449}\) | 9,009,472 | 49.99999830% |

Here block bits mean \(\log_2 T\). The last row includes using the
entire grid. The displayed upper bounds allow the
[projection error](grid_select_fourier.md#removing-the-frequency-labels)
for a normalized signed input when that estimate applies. In each
block the ideal wave has norm at most \(1+\epsilon\) for
\(\epsilon=2^{-52}\), as the retained wave has norm at most one.
Apply the triangle inequality on the uniform direct sum of blocks.
With erasure loss at most \(2^{-132}\), the rate per good step is bounded by
\[
 r=\frac{((1+\epsilon)\sqrt{P/v}+\epsilon)^2}{1-2^{-132}}.
\]
The reported bound is \(1-(1-2^{-38})^{14}(1-r)^{14}\), granting
success for a bad step and allowing a fresh step at every attempt.
It also covers a single common step for all attempts.

## A lower sieve uniform in the chosen primes

Write \(M(y)=\prod_{p\le y}(1-1/p)^{-1}\).
For each row there are at least the allowed number of odd primes up
to \(2^b\), by \(\pi(y)>y/\log y\) and the checked margin. Pair the
chosen primes in increasing order with that many initial odd primes.
Each chosen prime is at least its partner. Ignore primes dividing m,
which never hit. Place each chosen prime in the layer of its partner.
This allows very large actual primes with no assumption on the size
of their product.

Begin at \(b_0=b\). While \(b_i>256\), put
\(b_{i+1}=\lceil b_i/4\rceil\). Use layers of partner primes in
\((2^{b_{i+1}},2^{b_i}]\), then all remaining odd partner primes.
Use even inclusion-exclusion cutoffs \(t_i=16\) except for 128 in
the last layer. For a label with \(a_i\) hits, put
\[
 U_i=\sum_{j=0}^{t_i}(-1)^j\binom{a_i}j,\qquad
 E_i=\binom{a_i}{t_i}.
\]
Then \(0\le 1_{a_i=0}\le U_i\) and \(U_i-E_i\le1_{a_i=0}\).
Telescoping the product bounds the all-miss indicator below by
\[
                 \prod_i U_i-\sum_i E_i\prod_{j\ne i}U_j .
\]

First take the ideal product measure of independent hits of
probability \(1/p\). With \(V_i=\prod_{p\text{ in layer i}}(1-1/p)\),
the mean of \(U_i\) is at least \(V_i\). The mean of \(E_i\) is at
most \((\sum 1/p)^{t_i}/t_i!\). By the rank pairing and
[explicit Mertens bounds](https://arxiv.org/pdf/1002.0442#page=11),
in each outer layer \(1/V_i\le M(2^{b_i})/M(2^{b_{i+1}})<4.001\)
and \(\sum 1/p<1.39\). In the last layer \(1/V_i\le M(2^{b_i})/2\)
and \(\sum 1/p<6\). Hence the ideal polynomial mean is at least
\[
 \frac{2}{M(2^b)}
 \left(1-\sum_i \frac{(\sum_{p\text{ in layer i}}1/p)^{t_i}}{t_i!V_i}\right).
\]

On the actual block each joint hit forms a single residue class by
the Chinese remainder theorem. Its probability differs from the
ideal by at most \(1/T\). A layer's subset of at most \(t_i\) partners
can be encoded by a sorted list padded with zeros in \(t_i b_i\) bits.
The expansion has at most \((1+\#\text{layers})2^{\sum t_i b_i}\)
terms counting multiplicities. In the last row the exponent equals
192,216,832, below the block width by over 29 million bits. Including
this endpoint error, the replay verifies in all four rows
\[
                 v=\frac{2(1-2^{-31})}{M(2^b)}
\]
as a lower bound for the all-miss fraction. It also checks the
pointwise product inequality on 512 reduced configurations.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_select_recursive.py
~~~
