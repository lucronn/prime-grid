# Pricing stopped four-bit screens across cubic segments

For the [short cubic segments](prime_norm_window_sampler_thin.md)
a schedule with **two primary attempts and one independent replay**
can tolerate the slower T4 projection, a separate initial pass and
unfused linear operations. It leaves **3,385,101.85 seconds**
for all further acquisition, counting and selection. A sufficient
charge per visited band is 10 milliseconds plus 250 microseconds
per additional bit of screening cutoff exponent, including the
cost of constructing the data. This yields a conditional net
floor above **.50289487** under Dirichlet GRH. No implementation
has demonstrated that price.

## Population and clock

Use 768 segments of 16,384 increasing labels at exponent
70,000,000. There are 12,582,912 positions, three groups with
\(2^{22}\) positions each, a group count modulus of eight and
at most 48 binary interval replies. Use the [same candidate
law and bounds](prime_norm_window_sampler_thin.md) with zero
prior exclusions. The independent symbol model gives .51877756
before debits. Charge the full absolute second-order comparison
in the segment argument. The segment debit is .01127690, group
overflow .00031178, walk and finite movement .00001387, and
arithmetic and execution .002102 plus \(2^{-60}\). The net
before the new cost and counter bounds exceeds .50507302.
The first-order sign argument remains in use.

The year reserves 75 days, 10,800 setup seconds, 120 seconds
for 131,578,862 random bytes, .001 seconds per position and
.25 seconds per transition. Two primary proofs plus replay
cost 18,029,522.75 projected T4 seconds at the slower
\(35.73/26.11\) multiplier. Also charge 3,240,193,372 separate
linear operations at one millisecond apiece and .03 seconds
per position for an initial pass. Both are sensitivity inputs.
This leaves the 39.18 days above. Four attempts at the same
slower rate plus replay consume 29,976,750.39 seconds before
screening, already beyond the 290 available days.

## Stopping and counter errors

Start with the wheel through \(2^{20}\). At exponent \(u\)
take \(v=\min(h,u+\lceil u/s\rceil)\) and query the count
of supplied hits in \((2^u,2^v]\) modulo 16. Stop a position
on its first nonzero count. Its mark is one if all bands are
clear. For \(s=4\) this gives 68 bands. Cache the marks for
selection. The group count and single-band count have different
moduli.

Couple to the exact process stopping at the first occupied band.
If no first occupied band wraps, the marks, visited positions,
and selection agree. The [first-wrap calculation](prime_norm_window_sampler_scalar.md)
sums to less than \(1.328\cdot10^{-10}\) for the full draw.
It allows arbitrary behavior after the first discrepancy.
Analyze the charge on the exact path, including every position
even after a proof would have stopped the run.

## Mean and variance of the price

Write \(I_{iu}\) for survival through \(2^u\) at site \(i\),
\(c_u=.01+x(v-u)\) seconds, and
\(C_i=\sum_u c_u I_{iu}\). Use \(U_{20}=1\). For
\(20<u\le10^6\) use the upper endpoint of the
[early occupancy law](prime_norm_window_sampler_occupancy.md).
For \(u>10^6\) use \(U_u=36/u\), from the separated-frequency
square with denominators through \(2^u\). Its main term is at
most \(1/(V_-u\ln2)\). Its additive endpoint cost, even after
a gap of \(2^{16}\), is below
\((1+2u\ln2)2^{2u+16}/K<2^{-180}\) through 70 million.

For two distinct sites in one segment, freeze one label using
the coefficient lines of \(X-i\). There are at most \(2^{16}K^3\)
lines and every gap prime belongs to the wheel. If one indicator
is early, freeze the other, even if late. The order 199 and
200 Bonferroni comparison to the same Euler product gives
absolute covariance below \(2^{-351}\) after averaging the
endpoints. For two late indicators, the bound on their joint
expectation is \(U_u U_v+2^{-180}\), using the line estimate
above. This permits very short individual lines.

The indicators at a single site are nested. Put
\[
 \mu=\sum_u c_u U_u,\qquad
 L=\sum_u c_u U_u\left(c_u+2\sum_{v<u}c_v\right),\qquad
 R=\left(\sum_{u>10^6}c_u U_u\right)^2+
                  2^{-170}\left(\sum_u c_u\right)^2.
\]
These bound the mean and second moment at one site and the
upper covariance across distinct sites within one segment.
For width \(w\), total positions \(N\) and the centered norm
\(\lambda\) of the stationary walk, the total variance is at most
\[
 V_* = N\frac{1+\lambda}{1-\lambda}\{L+(w-1)R\}.
\]
Indeed the covariance between segment costs at distance \(k\)
is at most \(\lambda^k\) times the product of their standard
deviations. The segment functions may differ with the offsets.
Use the ideal walk for both cost and selection and couple the
finite tape once for the full path. With time left \(T>N\mu\),
Cantelli charges \(V_*/(V_*+(T-N\mu)^2)\) for running late.
Union this with the first-wrap and discovery losses.

## Results and scale

At \(x=.000250\) the expected number of visits is bounded by
61,718,134 and the mean charge by 1,909,619 seconds. The upper
standard deviation is 68,937 seconds. The late debit is below
.00217815. A separate evaluation summing all \(68^2\) pairs
of stage costs reproduced the moments and rate. At 306 and 307
microseconds per added bit the same calculation gives .50003686
and .49995980 respectively.

The expected sum of visited exponent increments is below
5.170 billion. Evaluating the entire span at every position
would cost 880,803,588,341,760 increments. These are units in
a hypothetical incremental pricing law. Actual work may grow
far faster than linearly in exponent. Even giving the full
remaining 39.18 days to a single explicit traversal from
\(2^{32}\) to \(2^{52}\) allows only 27.10 ns per public
prime using the [count bound](prime_norm_window_sampler_rotate.md).
The earlier M4 pilot spent 37,013 ns on input reduction alone
in its different, three-row layout. An explicit visit to each
period through the final cutoff is infeasible.

The [interval replay](prime_norm_window_sampler_meter.py) also
prices schedules with three and four proof attempts using the
earlier combined-operation calendar. For the 31-million exponent
with 168 segments the original T4 price supports 314 microseconds
per added bit at \(s=4\). For the 48-million exponent with 256
segments and three attempts the slower price supports 109
microseconds before separate linear charges. The two-attempt
case above includes both of those extra charges. The synthetic
controls checked 10,240 first-band and stopping cases including
323 missed occupancies from deliberately small moduli.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_sampler_meter.py
~~~
