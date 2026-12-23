# Decoding one sum per possible label

Using the trial sieve inside the [weighted inverse-pair calculation](proth_eta_moments.md)
cuts the required sums from 69,206,016 to **5,438,811**. The new sums
have two additional coprimality conditions, one per operand. The
12.724× ratio measures the number of field values requested. The cost
of supplying those values for the full divisor range is unknown.

For the first complete interval of divisors I generated the 5,438,811
actual contributions, decoded them in **16.59 seconds** and checked
every output. The interval proves **7,886 new composites**. The complete
replay including compilation, sieving, encoding and checks took 35.38
seconds on one low-priority Mac process. The other intervals extend
to exponentially larger divisors.

[Python replay and masks](proth_eta_erasure.py) · [Native transforms](proth_eta_erasure.cpp)
· [7,920 verified pairs](proth_eta_erasure.u32le)

## Support and target population

Write
\[
 \begin{aligned}
 W&=2^{332192807},& n_t&=1+W(2+3t),& Y&=2^{30},\\
 T&=2^{26}, & N&=\lfloor32T/33\rfloor=65075262,&
 p&=469762049=7\cdot2^{26}+1 .
 \end{aligned}
\]
Let \(Q=\prod_{q\le Y,\ q\text{ prime}}q\). The [trial sieve](proth_eta_band.md)
specifies the support \(I=\{0\le t<T:\gcd(n_t,Q)=1\}\) in advance.
It contains **5,438,811** labels, including 484 special cases, one
algebraic composite and the [700 additional exclusions](proth_eta_poles.md).
Those 1,185 labels remain in the transform. Only the final selection
uses the clean mask.

Use the same \(a,b,A\) and band weights as in the earlier calculation.
Explicitly, for odd \(Y<a<2^{166096418}\) let \(b=a^{-1}\bmod W\)
in \([1,W)\), \(i=\lfloor\log_2 a\rfloor\), and \(A=2^{i-5}\lfloor a/2^{i-5}\rfloor\).
Keep pairs with
\[
 b>Y,\qquad A b\le3WN,\qquad ab=2\bmod3,\qquad
 \gcd(a,Q)=\gcd(b,Q)=1 .
\]
Each coprimality test depends on just one operand. In direct
enumeration the known mask of \(t\) checks their conjunction once
\(ab\) is identified. A method summing each side separately would
have to account for these tests itself.

For each pair, \(ab=1+Wh\) with \(h=2\bmod3\) and
\(0<h<(33/32)3N\le3T\). Consequently its label lies in \(I\).
Conversely for a target \(t<N\), every pair in the specified
\(a\) range with \(ab=n_t,\ b>Y\) passes the upper cutoff. In
particular every surviving composite in that prefix supplies its
smallest prime divisor. Labels in the upper margin \(N\le t<T\)
may have only partial contributions and are excluded from selection.

Set \(x_t=n_t\bmod p=58456253+87684378t\bmod p\). These residues
are distinct on the whole interval, and nonzero on \(I\) because
\(p\le Y\). The single zero at \(t=9797751\) was sieved out.
For \(d(a)=\lfloor\log_2(i/30)\rfloor\) and 23 independent uniform
weights \(w_0,\ldots,w_{22}\) in \(\mathbf F_p\), define
\[
 C_t=\sum_{ab=n_t\ {\rm kept}} w_{d(a)},\qquad
 S_j=\sum_{t\in I} C_t x_t^j=\sum_{\rm kept}w_{d(a)} a^j b^j .
\]
Every target prime gives \(C_t=0\). In the band containing the
smallest factor of a target composite all contributing divisors
are prime, with a count between 1 and 11,073,094. That count is
nonzero modulo \(p\). Thus \(\Pr(C_t=0)=1/p\) for each such
composite, including those with repeated factors. This probability
uses the complete range and fresh weights.

## An exact schedule of exponents

Use \(B=32768,\ D=(p-1)/B=14336,\ \omega=3^D\bmod p\).
The replay certifies the prime and primitive root. Put a label in
bucket \(i\) if \(x_t^D=\omega^i\). There are \(k_i\) entries there,
ranging from 117 to 223. Define
\[
 V_i(s)=\sum_{t\ \text{in bucket }i} C_t x_t^s,\qquad
 S_{s+Dr}=\sum_i V_i(s)\omega^{ir}.
\]
Compute rows in order \(s=0,\ldots,222\). At row \(s\), bucket
\(i\) is unknown precisely if \(s<k_i\). For later rows,
\(P_i(X)=\prod_{t\text{ in bucket }i}(X-x_t)=\sum_j p_{ij}X^j\)
gives the recurrence
\[
 V_i(s)=-\sum_{j<k_i}p_{ij}V_i(s-k_i+j).
\]
This follows by evaluating \(P_i\) at each \(x_t\).

For a transform of even length \(b\) with root \(\rho\), pair the
positions \(i,i+b/2\). Call their values \(v,w\). Even-frequency
samples are the length-\(b/2\) transform of \(v+w\) with root
\(\rho^2\). Recover those sums recursively first. Odd-frequency
samples are the same transform of \(\rho^i(v-w)\). Once the sum is
known, the difference is known whenever either original value was
known. Recover the remaining differences recursively and invert
each pair using \(2^{-1}\). At length one read the sample if the
value is unknown.

Thus for a pair of row thresholds \(k,l\), pass \(\max(k,l)\)
to the even child and \(\min(k,l)\) to the odd child. The resulting
leaf thresholds \(u_r\) are a permutation of the input counts.
We request precisely
\[
      S_{s+Dr},\quad 0\le r<B,\quad 0\le s<u_r.
\]
The exponents are distinct because \(223<D\). This uses exactly
\(\sum k_i=5438811\) samples. Two implementations matched the
full bucket counts and the schedule in increasing frequency order.

For a bucket of size \(k\), take the polynomial part at infinity
\[
 R(X)=\left[P_i(X)\sum_{s=0}^{k-1}V_i(s)X^{-1-s}\right]_{\ge0}
     =\sum_{t\text{ in bucket }i}C_t\,P_i(X)/(X-x_t).
\]
Hence \(C_t=R(x_t)/P_i'(x_t)\). All denominators are nonzero.
The implementation emits one pair \((t,C_t)\) per nonzero bin.

The schedule is minimal for recovering every arbitrary field
vector on \(I\) by field-valued samples, by counting the \(p^{|I|}\)
possible vectors. Actual divisor vectors have structure beyond
the support, and discovery needs only one true zero. This lower
bound does not apply to those narrower goals.

## Full-size calculation on the first interval

Set \(2^{30}<a<2^{30}+2^{25}\), so \(A=Y\). Here a rough \(a\)
must be prime since \(a<Y^2\). There are 1,612,818 primes in the
interval. Each has exactly one possible \(h=-2^{-332192807}\bmod a\)
in \([1,a)\), since \(3T<a\). For this residue the quotient
\(b=(1+Wh)/a\) exceeds \(Y\) and is below \(W\). The cutoff is
equivalent to the strict integer test \(Ah<3Na\) since \(A<W\).
The 97,249 residues meeting the cutoff and \(h=2\bmod3\) give
**7,920** pairs after the support mask. Direct positive powering
checked every divisibility claim. An independent prime sieve and
residue calculation matched the entire sorted list.

There are 7,910 single and five double hits. Of the 7,915 distinct
positions, 29 were already among the 700 exclusions and none are
special cases. Of the **7,886** new exclusions, 7,767 are below
\(N\). The whole list now has 61,678,640 proven composites, 484
unresolved special cases and **5,429,740 eligible positions**.
Restricting selection to \(t<N\) leaves **5,265,118**.

For the interval replay set \(w_0=1\). Ordinary forward transforms
of the 7,920 terms supply the scheduled sums in 2.06 seconds.
Direct summation without buckets agreed at 19 exponents. The
recursive decoder recovered the precise counts at all 5,438,811
bins. A zero for this interval says only that this interval supplied
no factor. The factor search itself had already identified the
7,920 pairs before encoding. This experiment validates the shared
calculation on real data without claiming a faster way to find those
pairs. There are \(32(166096418-30)=5315084416\) leading-bit intervals
in the full setup, with lengths doubling every 32 intervals.

## Conditional budget

Using the [density and joint assumptions](proth_eta.md) at the
[30-bit marginal range](proth_eta_band.md) of 160 to 162 parts per
billion gives a modeled presence floor above 56.933%. All the
new trial primes apply throughout the target prefix. The possible
increase to the estimated marginal rate is bounded in this model by
\(\exp((1612818+198531)/(2^{30}-1))\), retaining the upper endpoint.
Uniform choice from the zero bins gives, by the
[random-order bound](proth_eta_moments.md), a modeled discovery floor
\[
  0.5693324988\left(1-\frac{5265118-1}{2p}\right)>0.56614 .
\]
A selected candidate still needs the base-three Proth proof and an
independent repetition. After reserving 1,000 seconds for setup and
[2,256,001 seconds per proof](proth_root_budget.md), the remaining
27,022,998 seconds allow **4.96855 seconds per sum** on average,
including all intervals and any additional overhead. The earlier
budget allowed 0.39047 seconds per sum. The new decoder does more
arithmetic per output. Neither budget is a measured discovery time.

## Reproduction

Run in this directory. The first command verifies the archived
little-endian 32-bit \((a,t)\) pairs in increasing \(a\) order and
the updated mask. The second rebuilds them and runs the full first
interval calculation.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_eta_erasure.py
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_eta_erasure.py --rebuild --tile
~~~

The option `--moments PATH` takes 5,438,811 little-endian unsigned
32-bit field elements in increasing \(s\), then increasing \(r\)
where \(s<u_r\). It expects all intervals with the same random
weights and selects uniformly among eligible zeros. To obtain
the schedule, supply the 8 MiB low-bit-first mask returned by
`trial_support()` to the native `--plan` command. Its output is the
32,768 bucket sizes followed by the 32,768 thresholds as native
32-bit unsigned integers on the little-endian replay host.
`current_mask()` returns the updated eligibility mask for the
whole list. The source records SHA-256 checks for both masks,
the pairs, the sizes, the thresholds and the partial moments.
