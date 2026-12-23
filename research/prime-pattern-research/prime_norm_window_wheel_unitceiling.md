# How much information must a selector supply?

## Protocol · December 20, 2026

Use the [actual TF19 cells](prime_norm_window_wheel_unitwindow.md)
and give each of two proposals a favorable cost bound
before doing any more prime walks. No new label generation.

1. Find the most primary proofs and one replay that
   fit in one year on the stated 6M square price.
   Use first the 75-day reserve alone, then actual raw
   setup, routing and TF19 allowance with worst-case
   power length and correction count. Compute the
   per-trial probability required at .50 after .002002
   loss. Bound a perfect oracle using only the eight
   observed classes and uniform sampling within each.
   Allow arbitrary dependence, arbitrary concentration
   of the total expected prime count, and even knowledge
   of all eight genuine counts. Test the first-moment
   argument by exact sampling on small populations.
   State the aggregate mean needed to evade the bound.
2. Under the ideal \(je^\gamma/(2r+1)\) sensitivity,
   give every deeper cutoff all the distinct labels
   required and the shortest proofs. Calculate the
   least integer depth that could beat 138,000 years
   ignoring sieve cost, and the threshold for one
   year under the same assumption. Include the replay,
   reserve and loss throughout. Compare the previously
   charged phase allowance, plus ideal constant prices
   of one nanosecond and one microsecond per enumerated
   prime, including skipped ones. Bound the largest
   such price compatible with beating the leading
   projection using a lower count \(2^j/(j\log2)\).
   Include the current TF19 fixed preparation once.
   Keep rigorous count inequalities separate from
   conditional timing and prime models.
3. Check both adjacent thresholds and the integer
   minimum over every depth still capable of beating
   its own best price. One low-priority M4 thread.
   Target below one CPU second. No full new sieve,
   GPU, cloud or production powers.

### Additional necessary condition after the depth sweep

The ideal price ceiling exceeds a nanosecond per input
prime. Check what fraction of them could actually receive
an entire order-of-two walk at one nanosecond per step.
Include a one-picosecond sensitivity. Use a product
bound for the number of primes with short periods and
charge even skipped primes zero. Compare with the
observed active fraction in the last band. Do not
extrapolate this fraction as a theorem.

## The annual test budget

Use \(n=3\cdot2^{20}\) digit pairs and the illustrative
price \(s=.0066899224(6\cdot128)/(9\cdot92)\) seconds
per square. A proof path takes 23.85769 to 23.89757
days in squares alone. On one T4 and an M4 thread
the 75-day reserve leaves room for **11 primary proofs
and one independent replay** even granting zero other
work. The same count fits with all 259,357.846 seconds
for initial TF19 preparation and transfer, worst-case
exponents, 1,455 corrections per path and the
[stated handoffs](prime_norm_window_wheel_unitsieve.md).
The cost of publication itself is open.

At a common independent per-test rate the necessary
threshold is \(1-.497998^{1/11}=.06141148\), or
one in 16.28. This requires a factor of 602,844
relative to the most favorable TF19 reference rate
\(19e^\gamma/(2\cdot166096404+1)\) in the panel.
This extrapolation presumes the selected positions
still permit the original proof paths.

## An oracle for all eight counts

Let each class have \(n_i\) survivors and \(H_i\)
actual primes. Grant a selector exact knowledge of
the eight \(H_i\), with no restriction on correlations
between the prime labels. Give it \(K\) choices,
using independent uniform permutations within classes.
Fix its other randomness and follow the path on which
every test fails. Let \(k_i\) be the prefix lengths
on that path. A discovery requires a prime in one
of those prefixes, so conditional on the entire label
assignment the union bound is
\[
 P(\text{hit})\le \sum_i k_i H_i/n_i
 \le K\sum_i H_i/\min_i n_i .
\]
This also covers reallocating tests in response to
failures using only the class counts and success flags.
A predictor distinguishing positions within a class
would need its own bound. The [exact checks](prime_norm_window_wheel_unitceiling.py)
compared 41,209 small two-class hypergeometric cases,
including 280 positive equalities.

The [measured TF19 class sizes](prime_norm_window_wheel_unitwindow.md)
sum to 22,819,458 and the smallest is 2,000,077.
Keeping only the upper aggregate reference mean
\(\mathbb E\sum H_i\le2.324611\), even concentration
of the entire mean on the smallest class gives
at most **.001279%** discovery probability in 11
tests before execution losses. To reach .502002
before the debit would require at least 91,276.60
expected primes over the panel, or at least 431,919
trials under the reference mean. With 11 tests and
this mean the same argument would still rule out a
partition whose every cell has at least 51 members.
A smaller cell is only a necessary condition.
The result depends on the aggregate mean assumption.
It does not require equal prime probabilities in the
eight cells.

## Sieve depth as a competing explanation

Give every depth \(j\ge19\) a sufficient supply at
the first exponent and independent rate
\(j e^\gamma/(2r+1)\). Keep the full TF19 preparation,
75 reserve days and one additional proof. Ignore all
further costs except the explicitly charged sieve.
The primary count is the ceiling of
\(\log(.497998)/\log(1-j e^\gamma/(2r+1))\).
This deliberately optimistic sensitivity gives a
necessary depth within this prime law. It is not
a prediction of survival on an unmeasured list.

Even a free sieve first beats 138,000 years at
\(j=62\), from 139,235 to 136,990 years. To fit one
year the corresponding depth is 11,454,028, moving
the budget from 1.06270 years to .99738. Extrapolating
a prime-density law to this last cutoff has no empirical
support. The enormous count of primes to visit already
rules out ordinary enumeration in this price model.

For each cutoff add one of three costs. First use
\((4^j-4^{19})/4{,}000{,}000\) seconds. For the two
constant-price sensitivities use the classical
Rosser–Schoenfeld lower bound
\(\pi(x)>x/\log x\) for \(x\ge17\), subtracting
the 43,390 primes already covered. These latter costs
only price a visit to each new prime and allow all
other work to be free.

| Additional cost | Best optimistic years | Depth | Primaries |
|---|---:|---:|---:|
| Previous phase allowance | 292,245 | 30 | 4,334,304 |
| One ns per prime | 120,962 | 72 | 1,805,960 |
| One microsecond per prime | 140,390 | 62 | 2,097,244 |

Divide the margin to 138,000 years after proof costs
by the visit lower bound wherever positive. The
maximum is 475.829 ns per new prime at depth 63.
The integer sweep ends at 78. There each incremental
cost already exceeds its own incumbent total and
even the full 138,000 years divided by the visit
lower bound falls below the best margin. Monotonic
growth of the cost terms closes all larger depths.

## How many full walks can fit?

In the current algorithm a visited prime receiving
a walk costs \(D=\mathrm{ord}_p(2)\) steps. The number
of primes with \(D\le T\) is bounded by
\[
 2^{36}+\frac{T(T+1)}{72}.
\]
Indeed every such prime divides some \(2^i-1\) with
\(i\le T\). The total binary logarithm of the product
of those integers is below \(T(T+1)/2\) and each
prime above \(2^{36}\) contributes more than 36 bits.
The small-prime term is deliberately loose. For any
depth capable of beating the direct reference there
are at least \(M=2^{62}/(62\log2)-43390\) new primes.
Even granting all short walks free, the active
fraction is bounded by
\[
 \frac{2^{36}+T(T+1)/72}{M}
 +\frac{475.829}{T\,\tau}
\]
for a cost of \(\tau\) nanoseconds per step and
zero cost on skipped primes. At one ns and
\(T=12{,}800{,}000\) the necessary active fraction
is below .005903%. At one picosecond and
\(T=128{,}000{,}000\) it is below .584%.
The last measured band walked 4,603 of 20,390 primes
or 22.575%. That fraction may change. This retires
straight scaling of the current walks as a priority.
A method bypassing complete periods would have
different costs. The [leading projection](prime_norm_window_queueprice.md)
remains near 138,000 years at .50.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B -u prime_norm_window_wheel_unitceiling.py
~~~

The two M4 replays used .35 CPU and .50 wall seconds
on one low-priority thread, peak RSS 25,509,888 bytes.
No production powers, GPU or cloud.
