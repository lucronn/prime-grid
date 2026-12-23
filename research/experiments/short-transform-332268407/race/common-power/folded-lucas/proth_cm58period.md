# Period-six progressions on the prize-size pool

The [real quadratic cycles](proth_cm58real.md) suggest
checking \(S\equiv r\bmod 1+58r^2\).
Extend this to both signs and every large prime divisor
of \(1+58r^2\), for \(1\le r\le65\,536\).
On the [previous mask](proth_cm58support.md) this removes
**6,136 additional composites**. The arithmetic progressions
supply actual prime factors. They require no diffusion scores.
[Rebuild and verify](proth_cm58period.py)

## Method

Use
\[
 S=2^{166096403}(3073+6i),\quad n_i=1+58S^2,\quad
 0\le i<2^{26}.
\]
For \(p>2^{24}\) prime dividing \(1+58r^2\), the two root
progressions are
\[
           i\equiv(\pm r\,2^{-166096403}-3073)/6\bmod p.
\]
There is at most one such prime for each \(r\), since
\(1+58\cdot65536^2<2^{48}\), and each prime occurs at most
once since \(2\cdot65536<2^{24}\). Every smaller prime was
already covered by the complete trial sieve.

One implementation factors each small polynomial value with
FLINT. The second sieves the polynomial at possible cofactor
primes through \(\lfloor(1+58\cdot65536^2)/2^{24}\rfloor\),
dividing out every power. Any residual above the bound
\(2^{24}\) is retained if prime. The prime lists agreed.
For each prime the second implementation solves
\(x^2=-a\bmod p\) by Tonelli–Shanks with \(a=29\cdot2^{332192807}\).
It then uses \(i=(x-3073a)/(6a)\bmod p\).
Both implementations generated the same indices at every prime.
They produced identical masks byte for byte. Each newly removed
candidate additionally passed the direct modular divisibility
check \(1+29(3073+6i)^2 2^{332192807}\equiv0\bmod p\).

## Counts

| Quantity | Count |
|---|---:|
| Distinct primes above the trial cutoff | 33,582 |
| Of those, equal to the whole polynomial value | 16,543 |
| Raw index incidences across the primes | 29,826 |
| Newly removed indices | 6,136 |
| Distinct primes used for new exclusions | 4,491 |
| New witnesses using a whole polynomial value | 265 |
| Of those, positive sign | 136 |
| Positive whole witnesses with \(p^2\nmid n_i\) | 136 |

The last row supplies genuine period-six examples, confirmed
by reducing modulo \(p^2\). When multiple primes hit the
same label, the first in increasing \(r\) receives credit.
At \(i=430624,\ r=14999\), the positive root gives
\(p=13048260059\). At \(i=514,\ r=15907\), the negative
root gives the proper factor \(p=24177749\) of the small
polynomial value. The largest fresh divisor was 85,863,349,409
at index 38,832,918.

The new mask has 53,228,043 excluded indices and **13,880,821
unresolved**. In index order each byte is zero for excluded
and one for unresolved. SHA-256 follows.

~~~text
673c61ac7141fd9e77c939bb6f1f3d511e4c6170cc8f7f20f444110258a7ccf2
~~~

## Cost model

Keep the [provisional total prime mean](proth_diffusion_fareypool.md)
of 1.78825 and spread it uniformly and independently among
the survivors. Then 50% discovery probability takes
5,380,373 tests, down 2,378. With 2,300,000 T4 seconds per
test and one repeat plus 1,000 seconds setup, the estimate
is **392,404.24 T4-years**, a 0.04418% reduction. The
[one-final-test parity plan](proth_cm58strict.md) would allow
1.94044 seconds per survivor. With twelve final attempts and
one repeat it is about 0.118 seconds per survivor and the
required independent per-pick rate is \(1-2^{-1/12}=5.613\%\).
This would require a roughly 435,661-fold lift from the
modeled average if selection were the only improvement.

The nice-19 single-thread M4 replay used 15.957 CPU seconds
to rebuild the prior mask and 2.433 for the extension and
independent checks. Total elapsed was 22.85 seconds with
290,455,552 peak resident bytes. The measured run printed
the new hash and count, subsequently pinned in the replay.
GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_cm58period.py
~~~
