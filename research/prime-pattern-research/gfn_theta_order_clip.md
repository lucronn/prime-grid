# High circle bins forced out by the base order and a modular test

## Protocol before the calculation · December 21, 2026

For the [shift-48 list](gfn_clipped.md#supply-and-independent-checks)
put \(B=2^{48}D,\ X=B^{2^{21}},\ h=\nu_2(X)=100663296,\)
\(N=X^2+1<2^H,\ H=333192839\). The odd ordinary count case
at a composite has a Gaussian representation
\[
      1+iX=(A+i2l d)(u+i l t)^2,\quad l=2^{v-1}
\]
at the first odd full bin v. The parameters A,d,u,t are odd,
t positive and d signed. The [previous clip](gfn_theta_family.md)
pools bin \(J=55532140\) and above. Test the following stronger
exclusion, without assuming randomness of any factor.

* Force \(d\equiv\pm t\bmod 2^{22}\) through the order of B
  at each prime and a congruence from the imaginary part.
  Rule out \(|d|=t\) with an elementary divisibility proof.
  Test more generally whether exact equality
  \(R=3s,\ s^3=d^2t,\ R=tA-2du\) is ever possible
  for an integral primitive representation. Check the
  argument on constructed Gaussian controls and try omitting
  the exponent loss of one in taking a square root of unity.
  Require a counterexample in the local model to claim
  sharpness there. Include an explicit failed implication
  if the odd part of the exponent condition is dropped.
* Require the order alone to exclude at least six more bins
  at this height. Try to exclude all \(J-12\le v<J\)
  on the physical axes. Use a necessary lower bound on X
  to work only with the top 20,000 possible D values by
  integer value. Verify the omitted interval with an upper
  endpoint bound. Enumerate all clipped axis products in
  this short interval including perfect powers and earlier
  strikes. No new deep census. For each signed pair left by
  the order and common height, check the imaginary part of
  the Gaussian quotient modulo every odd prime through 401,
  stopping on an empty intersection. Omit primes dividing t.
  Use a table of exact D masks versus \(2^{3v-2}dt^2\bmod p\).
  Confirm the modular table by an independent computation
  retaining the original complex factors on small primes.
  Require zero survivors for each claimed bin.
* Use scaled genuine ambiguous composites and the entire
  constructed panel from the previous family study. Include
  controls where the local check fails when the sign of d
  is reversed, a required t is divisible by the modulus,
  and a nonsquare or nonprimitive point invalidates a stronger
  assertion. Cross-check count bounds by reversing the pair
  enumeration or using interval sums. Record every rejected
  refinement. Bound the change in the earlier field risk
  and the ordered annual quota. A change in degree alone
  earns zero campaign speed credit. Keep local work tiny
  and serial, with no physical-size power or primality test.

For clarity, the order test uses the power of two in the
exponent. Any additional odd part of the exponent can be
discarded since the order at each odd divisor still has the
required two-part. The negative control will drop the order
hypothesis on the **odd prime divisors** and apply a stronger
congruence to ordinary even X. Test the need for primitivity
also by allowing an arbitrary nonprimitive norm instead of
a Gaussian product with real part one.

## A stronger exclusion of cubes

Use the [signed cubic congruence](gfn_theta_family.md#one-congruence-shared-by-an-entire-strip)
for \(R=tA-2du\). When \(4h>H+8,\ 8v>H+12\), we have
\(R^3\equiv27d^2t\bmod 2^{\min(2(h-v),2v-2)}\), with R
strictly inside the centered residue range. If \(d^2t=s^3\),
then \(3s\) also lies inside this range by \(2l^3|d|t^2\le X\).
Cubing permutes odd residues, hence \(R=3s\).

In fact such an equality is impossible for **any** integral
primitive representation with the stated odd parameters. Put
\(Q=du,\ z=\operatorname{sign}(d)u\). Write the positive fraction
\(s/|d|=n/m\) in lowest terms. Since \(t/|d|=n^3/m^3\),
\(|d|=km^3,\ t=kn^3,\ s=km^2n\) for an odd integer k.
Substitute into the [factored identity](gfn_theta_family.md#cubes-and-the-improved-shift-48-clip)
\((2Q-s)(Q+s)^2=3(2Q+s)l^2 d^2t^2\) and divide by \(k^3m^6\).
This leaves
\[
 (2mz-n)(mz+n)^2=3(2mz+n)l^2 k^2m^2 n^6 .
\]
Reduction modulo m gives \(m\mid n^3\), hence \(m=1\).
Reduction modulo n now gives \(n\mid 2z^3\). The Gaussian
square divides \(1+iX\), so \(\gcd(u,t)=1\) and \(n=1\).
Multiplying the left side by four and reducing modulo \(2z+1\)
leaves \(-2\). Thus \(2z+1=\pm1\). The value \(z=0\) violates
oddness and \(z=-1\) gives a vanishing left side with a nonzero
right side. This removes the additional \(7v>H+5\) condition
from the earlier cube exclusion. In particular \(|d|=t\) is
impossible in the uniqueness range.

## Lifting the base order to the Gaussian factors

Every prime divisor of N sees the base with order exactly
\(2^{23}\). Hence \(Y=u^2+l^2t^2\), a divisor of N, is one
modulo \(2^{23}\). At these high v this puts \(u^2\) in that
class, so \(u\equiv\pm1\bmod K,\ K=2^{22}\). The real part
gives \(Au^2\equiv1\bmod l^2\), and multiplying the imaginary
part divided by \(2l\) by u gives
\[
         du^3+t\equiv0\bmod 2^{\min(h-v,2v-2)} .
\]
Consequently \(d\equiv\pm t\bmod K\). If \(t<K\), excluding
\(|d|=t\) forces \(|d|\ge K-t\), and \(t(K-t)\ge K-1\).
Larger t satisfy the same product bound trivially. Thus
\[
      K-1\le |d|t^2,\qquad (|d|t^2)^2<2^{H-6v+4}.
\]
This rules out \(v=J,J-1,\ldots,J-6\) at every D in the
strip. For the remaining six levels a hit requires
\(X\ge 2^{3(J-12)-2}(K-1)\). Put \(U=2911999968\).
The ratio of X at \(U-20000\) to X at U is at most
\(e^{-20000\cdot 2^{21}/U}<e^{-12}<2^{-16}\).
At U we have \(X^2<2^H\). The [independent audit](gfn_theta_order_audit.py)
checks both endpoint inequalities by 21 upward-rounded squarings.
Since \(2^{H-32}\le 2^{6(J-12)-4}(K-1)^2\), only the upper
20,000 values need to be checked.

## Small-prime intersections

On the clipped axes there are 215 pairs in this final range,
giving 206 distinct D from 2,911,980,071 to 2,911,999,925.
Retain even the earlier rejected products. For any odd prime
\(p\le401\) with \(p\nmid t\), put \(z=u/(lt)\) in the prime
field. The order restriction gives \(p\nmid N\), so
\(z^2+1=Y/(lt)^2\) is nonzero. The imaginary part of
\((1+iX)/(z+i)^2\) requires
\[
       X(z^2-1)-2z=w(z^2+1)^2,\qquad w=2^{3v-2}dt^2 .
\]
Store the possible products D as a bit mask for each residue
w. Intersect the masks for a fixed signed pair d,t, allowing
a different z at every prime. The relaxation includes every
true row. Set \(C=\lfloor\sqrt{2^{H-6v+4}-1}\rfloor\).
Here \(t\le\sqrt C<K/2\), so \(|d|\ge K-t>K/2\).
It suffices to scan odd t through \(\sqrt{2C/K}\), with
\(|d|=aK\pm t,\ a\ge1,\ |d|t^2\le C\).

| \(J-v\) | Signed pairs | Mask probes | Last prime needed | Surviving tuples |
| ---: | ---: | ---: | ---: | ---: |
| 7 | 4 | 21 | 31 | 0 |
| 8 | 48 | 365 | 83 | 0 |
| 9 | 420 | 3,100 | 97 | 0 |
| 10 | 3,492 | 25,850 | 127 | 0 |
| 11 | 28,364 | 211,284 | 163 | 0 |
| 12 | 228,052 | 1,703,488 | 179 | 0 |

The [main calculation](gfn_theta_order_clip.py) and separate
audit agreed on each count. The audit reversed the enumeration
of axes, tightened the t limit and generated masks in z order.
It checked the original two field equations through 31.
The main replay checked 69 complete local images and ten
strict one-bit losses on lifting a square root of unity.
Its 64 constructed rows and 60 genuine small ambiguities
included four cube cases. The 1,446 applicable field checks
passed. Reversing d failed 485 times, dividing at a prime
of t failed ten times and ignoring the required order of
the prime divisors failed 121 times. A nonprimitive control
admits a real coordinate divisible by nine and cannot have
real part one.

Thus on the **clipped product list** the first odd full bin
of an odd-count composite is below **55,532,128**. Pooling
this bin and higher into that index preserves the exact
prime criterion. An even ordinary count gives odd interior
size, and on an odd-count composite the first odd bin stays
below both the pool and the removed endpoint. Individual
high-bin parities remain unrestricted by this conclusion.

## Price and replay

The degree decreases by twelve. The whole-list field risk
bound falls by \(6151504\cdot12/2^{64}<4.01\cdot10^{-12}\).
Using .282 and \(1.47\cdot10^{-9}\) for the [ordered gate](gfn_theta_occupancy.md#dispersion-pays-for-the-nonuniform-part-of-the-charge),
the [price replay](gfn_theta_price_replay.py) found the same
4,100,263 and 4,141,680 quotas with each degree. Nominal and
.99 net floors round down to .500087599248 and .500087584490
with the new clip. There is no measured time saving.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_theta_order_clip.py
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_order_audit.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_theta_price_replay.py
~~~

Two M4 main runs used .77 CPU / .86 elapsed seconds, peak
35,880,960 bytes. Two independent audit runs used .54 CPU /
.56 elapsed seconds, peak 18,006,016 bytes. The joint annual
and conventional price check took 1.50 CPU / 1.60 elapsed
seconds, peak 95,223,808 bytes. All ran offline on one
low-priority thread. No physical labels or accelerator work.
