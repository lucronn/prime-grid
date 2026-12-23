# Adaptive observations after the first two occupancy bands

Consider one [metered draw](prime_norm_window_sampler_meter.md)
on \(768\times16384\) slots. Give the selector all the
[first two bands' observations](prime_norm_window_sampler_forecast.md),
including 100,000 leading and trailing bits in total of the initial
intercept, all other wide coefficients, all movement words, wraps,
residues through \(2^{24}\), and first strikes through \(2^{32}\).
Now let it inspect surviving slots of its choice. Each new choice
may depend on the earlier replies. Grant independent training,
unlimited computation and two final proposals anywhere on the grid.

| Further observations, one alternative per row | Unconditional upper bound on choosing a prime |
| --- | ---: |
| First strike through \(2^{40}\) at 65,536 chosen slots | .130476 |
| First strike through \(2^{40}\) at 88,000 chosen slots | .450380 |
| Complete strike reports for up to 78,000 slots per prime in \((2^{32},2^{40}]\) | .438145 |
| First strike through any later cutoff at 1,024 chosen slots | .478350 |

The third alternative allows different slots at each prime, arbitrary
query order and repeated strikes. It includes all four-bit third-band
counter values on 78,000 selected survivors. A first strike checks
all primes from just above \(2^{32}\) up to the requested cutoff and
gives the first identity or a blank. Returning only the blank flag
is covered. The
last row includes the entire sequence of stop/continue flags through
the 70-million exponent on those slots. Binary feedback after a failed
proposal is handled by following the all-failure branch. These bounds
concern one draw. The full anonymous third-band bitmap on every
survivor remains open. The comparison reveals the first identity
even for a blank-only selector. At seven million lookups its
third-band mean allowance alone would exceed 151 million bits,
while the inherited budget has less than 2.54 million bits left
above its mean before the other charges.

## Extending a record

Use the notation of the first two bands. Let \(Z=2^{32}\),
\(N=768\cdot16384,\ H=332192840,\ K=2^{219000000}\).
Within an intercept window and wrap cell every label is \(A_i+ma\).
In the reference law each prime above the wheel has an independent
uniform residue of \(a\). Every realized adaptive path fixes a
residue at each positive prime. At a prime with only negative
answers it rules out a known set of residues. This description
is exact by replaying the deterministic queries with the external
coins fixed. Thus the path weight remains
\(D^{-1}\prod_{\rm negative}(1-\nu_p/p)\), where \(D\) is the
product of the fixed primes and \(\nu_p\) counts distinct exclusions.
Repeated tests of a determined answer are free.

Write \(t_p=\log_2 p\). Beyond \(Z\), charge \(t_p\) for a
newly fixed residue and \(2t_p/p\) for each fresh exclusion.
Keep earlier charges even if a later hit fixes the entire residue.
This nondecreasing total plus the original cost bounds
\(\log_2 D+2E\), where \(E=\sum_{\rm negative}\nu_p t_p/p\).
After \(j\) exclusions the conditional probability of a fresh hit
at that prime is \(1/(p-j)\).

The stopped-record argument uses a missed-residue upper square
with log cutoff \(\lceil E+e\rceil\). For any stopped prefix
let \(V_m\) bound \(\sum_{\rm negative} \nu_p t_p^2/p\).
By Cantelli the transfer from reference probability to actual
probability costs a factor
\[
       F=(1+2^{-450})(1+V_m/e^2).
\]
This applies path by path with variable \(e\), provided the cost
plus \(2e+2\), the 100,000 window bits and twice any extra prime
sieve level leave at least 1,000 bits below \(\log_2 K\). The
spacing proof sums reference weights over disjoint stopped paths.

Use the following rounded constants from the
[forecast replay](prime_norm_window_sampler_forecast.py).
On the actual grid the original full compensator exceeds
\(216362690+s+u\) with probability at most
\[
       L(s,u)=\frac{231000^2}{231000^2+s^2}+\frac{616}{u}.
\]
This formula omits flat segments, finite movement and metered
counter wrap discrepancies, which cost under \(1.35\cdot10^{-10}\)
in total, charged once below. The early upper square variance
and the reference conditional variance of centered record cost
are both bounded by \(V=32^2(.29)N\). For a reference process
with total conditional variance at most \(v\) and centered
increments bounded above by \(b\), the stopped exponential bound
for excess \(d\) is
\[
 P(v,b,d)=\exp\left\{\frac v{b^2}(e^{bd/v}-1-bd/v)-d^2/v\right\}.
\]
As in the earlier argument, the actual compensator bound is used
on the full draw. Only the centered deviation needed at the first
cost crossing is transferred from the reference law.

## The third band

For \(32\le t\le1410001\), let the prime sums below run from
just above \(Z\) through \(2^t\). The
[Rosser–Schoenfeld product bounds](quadratic_line_radius_strip_square_budget.md)
give \(\sum_{p\le2^t}-\ln(1-1/p)=\gamma+\ln(t\ln2)+e(t)\)
with \(|e(t)|\le1.1/t^2\). Partial summation against \(t,t^2\)
and \(1/p\le-\ln(1-1/p)\) gives
\[
 \sum t_p/p\le t-32+.11,\qquad
 \sum t_p^2/p\le (t^2-32^2)/2+27 .
\]
The errors are at most \(3.3/32\) and \(2.2(1+\ln(t/32))\).

For repeated observations on up to \(n\le100000\) slots per
prime, use single fresh tests as increments. The total conditional
mean after \(Z\) is at most \(n\mu\) for
\[
   \mu=8.11\,A,\qquad A=2+(1-100000/Z)^{-1}.
\]
For first strikes instead, use each whole reply as one increment,
capped by \(40+2(8.11)<57\). At fixed earlier history, the
ordered list of fresh tests on this address is determined along
the all-miss continuation. Removing any deterministic stopping hit
can only raise cost. Inserting any missing fresh test also raises
the expected cost: it adds at least \(t_p\) on a hit in place
of future expected charges bounded by \(8.11A<25\), and a
nonnegative cost on a miss. Thus one can use the full list and
bound the probability of reaching \(p\) by
\(\prod_{Z<l<p}(1-1/l)\). Let \(Q(t)=\prod_{Z<l\le2^t}(1-1/l)\)
over primes \(l\). Partial summation gives the sharper bound
\[
 \mu=A\left[32-32/R+32R\ln(40/32)\right]<21.661,
 \quad R=\frac{1+1/(2(32\ln2)^2)}{1-1/(2(32\ln2)^2)}.
\]
Indeed the weighted sum before the endpoint estimates is
\(32-40Q(40)+\int_{32}^{40}Q(t)\,dt\), with
\(32/(tR)\le Q(t)\le32R/t\).

For either protocol set \(V_m=V+40(8.11)n\).
Since each new increment lies in \([0,57]\), total reference
conditional variance is at most \(v=V+57n\mu\).
Set \(C_*=219000000-100000-2(e+h)-2000\) and stop on cost
above \(C_*\). Overshoot is at most 57. The upper bound is
\[
 L(C_*-216362690-n\mu-d-u,u)
 +F\left[P(v,57,d)+\frac{2}{.0202\,h\ln2}\right]
 +1.35\cdot10^{-10}.
\]
Here the two proposals use the disjoint prime upper sum of log
level \(h\) supported above \(2^{40}\). The wheel product
through that point exceeds .0202. Use \((e,h,d,u)\) in thousands
of bits equal to \((45,25,220,50)\) at 65,536 first strikes
and \((35,15,200,20)\) in the other two third-band cases.

## First strikes at arbitrary depth

Analytically extend every requested address to its first hit,
even if the selector requests a shallower flag. Cache its answer
for any repeat request. Treat the two final proposals as two
more such lookups, for at most \(k=1026\) distinct addresses.
An initial nonsurvivor is known to fail. Test the other addresses
only until the cost threshold below. Every prime will reach this
threshold, since the largest exponent examined is at most 1,410,001
and all labels exceed \(2^{H-34}\). Thus it suffices to bound the
chance of exhausting the information budget.

### Limiting what earlier answers reveal about a new address

The shifted label ranges are disjoint. In a fixed wrap cell the
nonzero difference of two labels is constant and below \(2^H\)
in magnitude. Outside an event of probability \(2\cdot10^{-8}\),
every pair except nearby slots with equal within-segment index
has fewer than 5,000 common possible hit roots in \((Z,2^{40}]\).
This event is determined by the granted coefficients, shifts and
wraps, before the later queries.

To see this, let \(d\) be a product of five distinct primes in
that interval. For different indices, vary the initial linear
coefficient with the translations frozen. On at most three wrap
intervals the difference has invertible step \(m(i-j)\)
modulo \(d\), so agreement costs at most \(1/d+3/K\). For
equal indices separated by at least ten segments, sum the
[walk covariance bound](prime_norm_window_sampler_thin.md)
over residue indicators, using Cauchy on their centered norms.
Agreement costs at most \(1/d+1/K+\lambda^{10}\), with
\(\lambda<3.014\cdot10^{-9}\). Since the reciprocal prime sum
is below \(\ln(40R/32)<.23\), the fifth factorial moment and
a union bound give the asserted exceptional probability from
\[
  \binom N2\,\frac{.23^5/5!+2^{200}(3/K+\lambda^{10})}
                         {\binom{5000}5}.
\]

At a new address, every prime still having a fresh root has hit
probability at least \(1/p\) in the reference law. Known hits
at that address only shorten the search. Omitting determined
primes and previously excluded roots can inflate survival.
Each omitted prime costs at most \(1/(p-1)\) in the natural
logarithm of the ratio. There are at most 18 nearby equal-index
addresses. Each such difference admits at most \(H/32\) relevant
primes. For the others use the 5,000 bound in the third band.
Above that band each difference admits at most \(H/40\) relevant
primes. At most \(k\) primes were positively identified in the
continuation. For the exponent \(T\) of the next first hit,
uniformly given earlier history and the fixed good cell,
\[
 \Pr_0(T>t)\le
 \min\{1,(32R/t)\exp[18H/(32Z)+k(5001/Z+H/(40\cdot2^{40}))]\}
 \le \min(1,34/t).
\]
This holds for \(32\le t<1410001\) with \(T\) capped at 1,410,001.
Drawing one fresh conditional quantile at a time therefore
dominates all the depths by independent variables with survival
\(\min(1,34/t)\). This is a comparison in the reference record
law, before transfer.

### Stopping with a variance allowance

A lookup reaching exponent \(t\) costs at most \(w=3t-63\)
by the first partial summation. The second shows its added
missed-residue variance is at most \((w^2+126w)/18\).
Use \(B=1410000,\ V_*=V+7B,\ m_*=1.8\) and
\[
 \Phi(w)=w+2m_*\left(\sqrt{V_*+w^2/18}-\sqrt{V_*}\right).
\]
Stop the early record above \(C_*=217255000\). For a retained
record, stop **before** the next test would put the sum of
\(\Phi\) over lookups above \(B\). During a lookup use its latest
tested depth. Since \(\sum w\le B\), the full missed variance
is at most \(V_*+\sum w^2/18\). Set \(e=m_*\) times the square
root of this upper bound. Subadditivity of
\(\sqrt{V_*+x}-\sqrt{V_*}\) gives
\[
  \sum w+2e\le B+2m_*\sqrt{V_*}.
\]
Including \(C_*\), the early overshoot, rounding and window
bits leaves more than 1,000 bits of margin. Hence
\(F=(1+2^{-450})(1+1/m_*^2)\) covers both stopped events.
If a lookup is interrupted early, extend the reference process
hypothetically to its first hit or the cap. Its completed
potential is at least the threshold that caused interruption.

For the independent dominating depths, round each
\(\Phi(3T-63)\) upward in units of 128. With \(a=18V_*\),
\(\tau=2m_*/\sqrt{18}\), the inverse at \(y\ge0\) is
\[
 z=y+\tau\sqrt a,\qquad
 w(y)=\frac{y(y+2\tau\sqrt a)}
 {z+\tau\sqrt{z^2+(1-\tau^2)a}} .
\]
The rounded integer has survival at \(j\) equal to
\(\min(1,102/(w(128j)+63))\). Difference adjacent tails to
obtain its mass polynomial, raise to power 1,026, and retain
orders through \(\lfloor B/128\rfloor\). One minus its value
at one is below .260063. The final bound is
\[
 L(C_*-216362690-230000-50000,50000)
 +F[P(V,32,230000)+.260063]+2\cdot10^{-8}+1.35\cdot10^{-10}.
\]
The table uses the unrounded convolution result.

The [interval replay](prime_norm_window_sampler_afterhit.py)
checked all 385 assignments of three miniature residue coordinates,
including 2,043 repeat tests and 3,746 fresh tests on 125 terminal
records. A separate bisection and cubic enumeration checked the
inverse and convolution. One low-priority replay used .58 CPU
seconds, .74 elapsed and 175,718,400 bytes peak memory.
