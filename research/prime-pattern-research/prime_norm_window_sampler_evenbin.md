# Binary parity in 903 bins of the hit index

On the [single cubic](prime_norm_window_sampler_cubicgate.md) with
\(N=2^{26}\) positions, keep the exact eligibility test through
\(2^{26}\). At each eligible address suppose the Boolean incidence
inputs \(X_d\), for \(2^{26}<d<2^h,\ h=31000000\), are available.
Put \(X_d=1\) for a hit at index \(d\). Every index in this range
is included. Take the parity of the hits in each of **903 bins**.
Mark the address if all the parities vanish. The resulting
conditional discovery floor exceeds **.50198926**. A shared
28-bit projection needs just 117 additional random bytes and gives
a floor above **.50034837**.

Here \(r=1+1/s\) and bin \(j\) has
\(26r^j<\log_2d\le\min(26r^{j+1},h)\). The logarithmic endpoints
are used for the proof. The replay certifies 96-bit leading words
for implementation and charges any altered hit. The last endpoint
cannot be hit since the labels are odd. For the projected test,
a supplied incidence toggles just the binary column of its bin.

| \(s\) | Bins | Projected bits | Extra random bytes | All-even floor | Projected floor | Extra mean after projection, upper |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 64 | 903 | 28 | 117 | .50198926 | .50034837 | .999491 |
| 128 | 1,798 | 27 | 228 | .50633662 | .50305485 | .681792 |
| 160 | 2,246 | 26 | 284 | .50675281 | .50018927 | 1.018167 |
| 4,096 | 57,316 | 26 | 7,168 | .50809805 | .50153452 | .860256 |

These floors assume the [same prime supply and proof
calendar](prime_norm_window_sampler_project.md), including Dirichlet
GRH and four attempts with independent replay. They require the
eligibility test, all tail processing and selection to fit in
3,072,206.99 seconds. The columns describe a much smaller set of
weights than the earlier field polynomial. Obtaining the weighted
incidences within that calendar remains open.

## Why only the first five groups are charged

A bin can contain both a prime hit and a product involving it.
For example in synthetic log units 4,100 and \(4100+27\) both
lie in \((4096,4160]\). Their parities cancel there. Treating every
bin as a free choice of prime pairs after correcting for earlier
products would therefore require a width argument.

For the probability proof set aside labels with any \(p^2\) hit
for \(p>2^{26}, p^2\le2^h\). Every tail incidence remaining on
an eligible label is a nonempty subset of its distinct prime hits,
with the sum of their logs at most \(h\). Throughout this section
logs of hits are in base two. Suppose all parities vanish and there
is at least one prime hit. Let \(t\) be its least log. Sort the
prime hits by log. In each occupied bin of prime hits, if its count
is odd use the smallest as a singleton first. Group the rest into
successive pairs.

Let \(g=1+r+r^2\). In each listed plan
\[
 (r-1)r^2(1+r)g^3<1.
\]
The first bin has width below \(t\), so the first group is a pair.
Its total log is at most \((1+r)t\). Consider the first \(j\)
groups for \(1\le j\le4\). Inductively their total log satisfies
\(T\le(1+r)g^{j-1}t\). Whenever \(T<h\), there must be a next
prime hit of log at most \(rT\). Indeed the subset of all hits
so far gives a product in the bin of \(T\), of width below \(t\).
Every proper subset is at least \(t\) below it. An offsetting hit
in that bin therefore uses a new prime. The next group can add
one log at most \(rT\), or two logs at most \(rT,r^2T\). Its
new total is at most \(gT\), proving the induction. Every bin
up to and including this new group has width below \(t\), by
the displayed inequality.

If the next group is a singleton, it starts a new bin. From the
already chosen hits, form the parities of their nonempty subset
sums in bins strictly after the last chosen bin. The next
singleton's bin **must be the first odd one**. Earlier intervening
bins have no contribution from new hits. In the singleton's bin
each new prime contributes just itself, since adding any other
log would move it beyond the bin. Thus the singleton has at
most one possible bin given the past. This reasoning only bounds
probabilities. The actual parity test uses the supplied bits
without constructing the subset sums.

For first bin \((u,ru]\), start with one group. Whenever
\((1+r)g^{j-1}ru<h\), require one more group after the first
\(j\), stopping at five. Write \(J\) for the resulting number of
required groups. Subsequent hits can have arbitrary parities.
The selected primes have product \(q\) with
\(\log_2 q\le2h\) for \(J=1\) and \(\log_2 q\le gh\) for \(J>1\).
In the latter case \(u<h/(1+r)\). Thus
\(\log_2 q+4u\le6h\) in both cases.

## Reciprocal mass of a bin

Write \(a=u\ln2,\ D(a)=1/(a^2-1/2)\). For \(b\ge a\) the
[Rosser–Schoenfeld bounds on the reciprocal prime
product](quadratic_line_radius_strip_square_budget.md) give
\[
 \sum_{e^a<p\le e^b}\frac1p
 \le \ln(b/a)+\ln\frac{1+1/(2b^2)}{1-1/(2a^2)}
 \le \ln(b/a)+D(a).
\]
The first inequality uses \(1/p\le-\ln(1-1/p)\). The second uses
\(\ln(1+x)\le x\) after replacing \(b\) by \(a\) in the correction.
The smallest log \(26\ln2\) gives \(D(a)<.003085\). Apply the
actual decreasing correction separately for each first bin.
Every bin from there on has reciprocal mass at most
\(m=\ln r+D(a)\).

The initial unordered pair costs at most \(m^2/2\) in reciprocal
mass. After \(j\) groups containing \(k\) primes, let \(v\) denote
the largest chosen log. A new singleton costs at most \(m\).
A new pair must have both logs in \((v,r^2 k v]\), since
\(T\le kv\), and must occupy one bin. Sum the squares of the
clipped bin masses divided by two. This is at most \(m/2\)
times their total mass, giving the following recurrence.
\[
 U_{J,k}=1,\qquad
 U_{j,k}=m\left[U_{j+1,k+1}
       +\frac{\ln(r^2 k)+D(a)}2\,U_{j+1,k+2}\right].
\]
The sum of \(1/q\) for assignments with this first bin is at most
\((m^2/2)U_{1,2}\). No independence of the hits is required.

## Clearance below the first bin

For one fixed cubic address, freeze its three nonconstant
coefficients. Its label runs over \(K=2^{219000000}\) values
with wheel step and unit offset. Requiring all prime hits in
an assignment restricts the free coefficient to one residue
modulo \(q\). There are at most \(K/q+1\) such values. Each
selected prime exceeds \(y=2^u\), and hits up to \(y\) must
be absent. Apply the [smooth denominator
majorant](prime_norm_window_sampler_smooth.md) on this restricted
interval with denominator limit \(R=y^2\). Its step is coprime
to every retained denominator. The reciprocal smooth sum is at
least
\[
 S_0(a)=(3-2\ln2)a-\ln2-(a+1)D(a).
\]
Indeed \(H_R\ge\ln R=2a\). The discarded mass is at most
\(\sum_{y<p\le y^2}(1+2a-\ln p)/p\) by the upper harmonic
bound. With \(M(v)=\sum_{y<p\le e^v}1/p\), Abel summation gives
\(M(2a)+\int_a^{2a}M(v)\,dv\). Inserting \(\ln(v/a)+D(a)\)
gives exactly the subtracted upper bound.

The line endpoint penalty, relative to \(K/q\), is at most
\[
 q[1+R^2(1+2\ln R)]/K
 \le 2^{6h}(2+4h\ln 2)/K<2^{-180}.
\]
Thus multiply each bin's reciprocal bound by
\((1+2^{-180})\min(1,1/(V_- S_0(a)))\),
\(V_-=.04049846092781\). This controls the joint event of
the chosen hits and clearance below their first bin. All factors
decrease with \(a\) at fixed group count. The replay can charge
a block of consecutive first bins using the left endpoint
for masses and the right endpoint for the guaranteed number
of groups.

## Other errors and the final projection

For \(w=2^{26}\), bound the repeated-prime exception on one
address by
\[
 \sum_{p>w}\frac1{p^2}+\frac{2^{h/2}}K
 \le \frac{1.51012}{w\ln w}+\frac{2^{h/2}}K
 <1.248628\cdot10^{-9}.
\]
Here partial summation gives
\(-\pi(w)/w^2+2\int_w^\infty\pi(v)v^{-3}\,dv\).
Use the [Rosser–Schoenfeld prime counting estimates](https://doi.org/10.1215/ijm/1255631807),
\(\pi(w)\ge w/\ln w\) and \(\pi(v)\le1.25506v/\ln v\).
The finite endpoint term counts every possible square through
\(2^h\). Charge this exception in expected extra marks.

For an internal threshold \(T=2^x\), store \(e=\lfloor x\rfloor\)
and \(A=\lfloor2^{95+x-e}\rfloor\). Use
\(\lfloor A2^{e-95}\rfloor\) as the inclusive endpoint. It agrees
with \(\lfloor T\rfloor\) for \(e<95\). Otherwise the downward
shift is at most \(2^{-95}T\), so at most \(2^{-94}T\) integers
can change bins. Each hits with probability below \(2/T\) by
the one-interval bound. Fewer than \(2^{16}\) thresholds give
debit below \(2^{-77}\) per address. All 62,259 internal words
across the four plans were certified with 192-bit intervals,
including 5,764 direct short checks.

For \(s=64\) the contributions from first bins requiring one
through five groups are bounded respectively by
\(5.737403\cdot10^{-9},4.879382\cdot10^{-10},
3.703085\cdot10^{-11},3.120304\cdot10^{-12},
4.509267\cdot10^{-9}\). Including repeats and threshold changes,
the total per-address probability of a spurious all-even result
is below \(1.202339\cdot10^{-8}\).

For \(B\) bins and \(b\) projected bits draw \(B+b-1\) fair
independent bits \(t_i\). Assign bin \(j\) the column
\((t_j,\ldots,t_{j+b-1})\). For any fixed nonzero parity vector,
its last nonzero position \(j\) gives a fresh bit \(t_{j+i}\)
in each successive output coordinate \(i\). The whole projection
is therefore uniform. The same tape can be shared across addresses.
Use the [eligibility estimate](prime_norm_window_sampler_occupancy.md)
to charge at most \(.770460174\cdot 2^{-b}\) more false accepts
per address. Every prime is still marked.

For the all-even error \(E\) and exact early eligibility probability
upper bound \(p_0\), insert \(N(E+p_0 2^{-b})\) into the
[affine coefficient](prime_norm_window_sampler_cubicgate.md)
of the mean extra composite count. The replay starts from the
exact no-hit floor .5088630207868 and uses slope approximately
\(-.0085189804321\). The calculation permits correlated errors.
For 903 bins the upper bound on the projected extra probability
is \(1.489358\cdot10^{-8}\). No elapsed time has been measured
for acquiring the incidence inputs at this cutoff.

## Reproduction

The [offline replay](prime_norm_window_sampler_evenbin.py) checked
3,647 nonempty synthetic hit patterns and the wide-bin cancellation
example. Nine all-even patterns exercised 16 forced singleton
groups and 11 free pairs. Exhausting the possible tapes gave
exact uniformity for all 158 nonzero vectors in two small
projection sizes. Two timed runs took 1.80 CPU and 1.90 summed
wall seconds with peak RSS 84,574,208 bytes.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_sampler_evenbin.py
~~~
