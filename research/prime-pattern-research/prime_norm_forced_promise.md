# Forcing one promised slot at a time

## Protocol · 2026-12-20

The [exact elimination test](prime_norm_slope_order.md)
fails on arbitrary completions at weight two or more.
Instead isolate the target by making every other label
divisible by its own inert prime. The intended result
applies even when a reader is correct only on blanks
and singletons, and its choice of field and target slot
can depend on the slope. Require a lower bound above
\(2^{10000000}\) on the consecutive-anchor order on
all but \(2^{-10}\) of slopes at the full \(2^{22}\)
width. Use the same TF25 inputs, GRH, zero previous
exclusions, hardware and proof prices. Exact promises
and small average error are separate tests.

* Try primes in \((2^{35},2^{36})\). For one target
  freeze the upper half of its translated anchor. Use
  a random 4,550,000-prime pool, then a random subset
  with one prime per other position. Center at the
  uniform density on unit classes. Check a GRH cutoff
  of seven prime factors. For eight through 1,999 use
  one large sieve over all possible denominators. For
  higher orders test suppression by subsampling the
  pool. Require total mean squared error below
  \(2^{-34}\) times squared prime density, including
  the unit-class correction. Try using the full product
  in the large sieve as a cost control. Test the
  eighth-order GRH sum separately.
* Charge the fraction of slopes with too many band
  divisors, field exclusions, every lift to valuation
  two, all targets and finite interval edges. For
  a surviving progression try a product of twists
  excluding the lifts, counting all terms even when
  many cancel. Require enough prime witnesses after
  this charge. Check the actual order exponent at all
  registered widths. No physical guard construction.
* On reduced \(m=480,A_0=127,\Delta_0=23\) use three
  slots, every ordered pair of different primes in
  \(11,17,23,29\) and complete slope periods. Check
  the CRT map and every lift, including nonunits,
  and verify ordinary norm parities directly at a
  sample of actual labels. Deliberately leave out
  the lift guard. On four small moduli check the
  exact centered energies at all subset denominators,
  the two-stage projection identity and failure of
  treating composite denominators as independent.
  Verify the twist on small finite fields with
  multiple exceptional residues. Use independent
  exact arithmetic for the physical inequalities.
  No large arrays, fitting, GPU or cloud.

## Result for a promise reader

Under Dirichlet GRH, at **more than 99.96% of slopes**
every homogeneous linear recurrence for this promise
needs at least the order in the table. This is a
simultaneous statement over target positions. At each
slope allow any field, any fixed blank value, and
any different value required when just the chosen
slot is marked. Other values are unrestricted.
The field, chosen slot and required values can all
depend on the slope. The underlying input is the
entire consecutive anchor range for one row.

| Slots | Lower bound on order |
|---:|---:|
| 2,097,151 | \(2^{88502235}\) |
| 4,194,303 | \(2^{10907611}\) |
| 4,194,304 | \(2^{10907574}\) |

The displayed bounds apply directly if the blank is
zero, or after subtracting the blank and charging
one order. The length slack below also covers that
extra order for the original sequence. Any linear
projection distinguishing a singleton and blank
suffices. In particular the promise concerns only
one specified singleton and blanks. It does not
require correct outputs even on other singletons.
It does require correctness everywhere on these two
kinds of inputs. The forced progressions can be
very rare. An average-error guarantee is different.

### Fixed label and moving slope

Use the [common phase population](prime_norm_shared_phase.md)
with \(k=166096420,\ K=2^{k+400},\ J=2^{k+368}\)
and \(1\le n\le2^{22}\). Recall \(A=A_0+ma\),
\(s=m(\Delta_0+b)\). The ordinary mark is the parity
of positive \(4x^2+3y^2\) representations.
Fix target \(i\). In the translated variable
\(x=a+i b\) keep the common half interval
\(K/2\le x<K\), of length \(H=2^{166096819}\).
It lies inside every translated domain since
\(nJ<K/2\). The labels become
\[
 N_i(x)=A_0+m(i\Delta_0+x),\qquad
 N_j=N_i(x)+m(j-i)(\Delta_0+b).
\]
Write \(f(x)\) for the genuine prime indicator of
\(N_i(x)\) and \(\rho=H^{-1}\sum_x f(x)\).
The [same GRH estimate](prime_norm_split.md) gives
\(\rho\ge .2811038975/2^{21}\). The endpoint error
doubles to \(2^{-370}\), inside the rounding margin.

Select \(h=n-1\) distinct primes \(p_j=2\bmod3\)
in \((2^{35},2^{36})\), one per other position.
Call their product \(P\). The [modulus-three estimate](prime_row_guard.md)
gives more than 677,439,704 such primes by replacing
the endpoint exponents in the [scalar calculation](prime_norm_slope_order.md)
by 35 and 36. Use the weaker supply \(M=677000000\)
in ratios. At each \(b\), solve \(p_j\mid N_j\)
simultaneously. This specifies one class \(r(b)\)
for \(x\bmod P\). The map \(b\mapsto r(b)\) is a
bijection modulo \(P\) since \(m(j-i)\) is invertible
at \(p_j\). The target class is a unit at every
guard exactly when \((\Delta_0+b,P)=1\). Each
companion is unmarked except possibly in one
lift to \(p_j^2\).

The main issue is ensuring a target prime on this
progression. At full width even \(2^{35h}>\sqrt H\).
Applying a large sieve at the product would lose
more than \(2^{127000000}\) in its error factor.
Using GRH directly at that modulus also fails to
bound the relative error. We use projections of
the prime distribution onto subsets of the guards.

### Projected mean square

For a uniformly random subset of \(h\) guards and
a uniform residue \(r\bmod P\), put
\[
 D_P(r)=\frac P H\sum_{x\equiv r\bmod P}f(x),
 \qquad
 B_P(r)=\rho\frac P{\varphi(P)}
             [\gcd(N_i(r),P)=1].
\]
All sums in \(x\) are on the same half interval.
The squared deviation averaged over the random
subset and residue satisfies
\[
          \mathbb E|D_P-B_P|^2
                    <3.25\cdot10^{-11}\rho^2.             \tag{1}
\]
To see this, use Fourier series with normalized
residue measure. A reduced frequency \(c/q\),
\(q\mid P\), has coefficient
\(H^{-1}\sum_x f(x)e^{-2\pi i c x/q}\) in \(D_P\).
The model coefficient is the corresponding transform
of \(B_q\) by projection. Both depend on \(q,c\)
alone. The constants agree. At a primitive frequency
the model coefficient has magnitude
\(\rho/\varphi(q)\) by the single forbidden residue
at each prime. Hence the model energy at exact
denominator \(q\) is \(\rho^2/\varphi(q)\).
Use Parseval and group by \(t=\omega(q)\).

1. **One through seven.** Use common physical
   endpoints from the first target label minus one to
   that endpoint plus \(mH\), for every residue.
   At a unit class modulo \(q\) the [two-endpoint
   estimate](quadratic_line_radius_strip_grh.md) at
   modulus \(mq\) gives count divided by \(H\)
   within \(2^{-370}\) of the same main term divided
   by \(\varphi(q)\). The common main term is within
   \(2^{-370}\) of \(\rho\) by taking \(q=1\).
   Nonunit counts vanish. Parseval on **all**
   frequencies modulo \(q\) gives an upper bound
   \(4q^2 2^{-740}\) for the exact-denominator
   discrepancy energy. Summing over the chosen
   divisors and dividing by \(\rho^2\) costs at most
   \[
      4\rho^{-2}\sum_{t=1}^7\binom ht 2^{72t-740}
          <9.135\cdot10^{-15}.
   \]
   The same estimate at eight alone exceeds
   \(2.26\cdot10^{13}\) at full width.
2. **Eight through 1,999.** Each possible product
   of \(t\) specified primes is present with
   probability at most \((h/M)^t\). Sum the actual
   uncentered energy once over all reduced fractions
   of denominator at most \(Q=2^{72000}\).
   By the [additive large sieve](selector_sieve.md),
   spacing at least \(Q^{-2}\) gives a sum at most
   \((1+Q^2/H)\rho\). The expected retained
   contribution divided by \(\rho^2\) is at most
   \((h/M)^8(1+2^{-100})/\rho<1.620\cdot10^{-11}\).
3. **At least 2,000.** Draw a uniform pool of
   \(R=4550000\) band primes first, then a uniform
   \(h\)-subset. Its law is unchanged. If \(V\)
   is the pool product, \(V<2^{163800000}\).
   On the entire pool, Parseval gives uncentered
   energy \((V/H^2)\sum_r(\sum_{x\equiv r}f(x))^2
   \le(1+V/H)\rho\), since a class has at most
   \(H/V+1\) terms. Conditioning on the pool,
   a frequency in this range survives with probability
   at most \((h/R)^{2000}\). This costs less than
   \(1.478\cdot10^{-64}\) relative to \(\rho^2\).
4. **Model remainder.** For \(t\ge8\), sum the
   elementary symmetric functions of \(1/(p-1)\)
   on the selected subset. With \(z=h/(2^{35}-1)\)
   the relative cost is at most
   \(z^8/(8!(1-z/9))<1.223\cdot10^{-36}\).
   Take twice the sum of items 2–4 by the squared
   triangle inequality, then add item 1. This proves
   (1). No independence of prime indicators was used.

### All target positions at once

For a random slope \(b<J\) each residue has mass
at most \((1+P/J)/P\), and \(P/J<2^{-100}\).
By (1) the joint probability of a unit class with
\(D_P(r(b))<\rho/4\) is bounded by
\((1+2^{-100})\,3.25\cdot10^{-11}/(.75)^2\).
For one slope with fewer than 40 band divisors
of \(\Delta_0+b\), a fraction at least
\(1-40h/M>.75218\) of subsets avoid those divisors
and any one additional prime, such as a chosen
field characteristic. If no such subset has enough
primes then at least that much of its subset mass
has failed the unit-class test, irrespective of
the choice of characteristic. Use a fixed assignment
of sorted primes to the other positions.

The probability of 40 or more band divisors is
at most \(1/40!+2^{1440}/J\), common to all
positions. Indeed sum \(1/d+1/J\) over products
of 40 distinct band primes, using at most \(2^{35}\)
integers each larger than \(2^{35}\). Divide
the joint bound by the permitted mass and sum over
all \(n\) targets. The [directed replay](prime_norm_forced_promise.py)
using the unrounded constants gives total exception
probability below **.000322**. Even using \(2^{-34}\)
in (1) and .7 permitted mass gives less than .000621.

### Removing the square lifts

For a good slope and target choose a successful
subset outside the characteristic. Put \(T=H/P\),
\(l=166096819-36h\), so \(T\ge2^l\).
The progression has at least \(\lfloor T\rfloor\)
terms and at least \(\rho T/4\) primes. One
exceptional lift at \(p_j\) lies in a single
class modulo \(P p_j\) in \(x\). Apply the
[interval Brun–Titchmarsh inequality](https://doi.org/10.1112/S0025579300004708)
at physical step \(mP p_j\) on an interval of
length \(m(H+P p_j)\). Nonunit classes contribute
zero. Using \(\varphi(m)/m>.03240017066179\)
and \(\varphi(P)/P\ge1-h/2^{35}\), the total
loss divided by \(\rho T\) is at most
\[
 \frac{2(1+2^{-100})}{.03240017066179\,\rho
       (l-36)\,.69314}\cdot
       \frac{h/2^{35}}{1-h/2^{35}} < .005372 .
\]
The first run used .005371. The rounded logarithm
in the replay gives .00537102133 at maximum width,
so that bound was corrected. The retained count
exceeds \(T/2^{34}\).

Suppose the reader output has order \(r\).
Subtract its blank and restrict to this progression
\(x=x_0+Pt\). Restriction by a stride preserves the
order bound by powering the companion matrix, with
one extra state available for the blank. For the
exceptional index \(c_j\bmod p_j\) multiply by
\[
                \prod_{j\ne i}(1-\zeta_{p_j}^{t-c_j})
\]
over the algebraic closure. This removes exactly
the lift union, costing at most \(2^h\) geometric
terms and order at most \(2^h(r+1)\).
At every surviving target prime the new value is
nonzero. It vanishes whenever the target is unmarked,
because away from the lifts every other slot is
unmarked too.

Apply the [scalar lemma](prime_norm_slope_order.md)
with \(s=l-34\) and inert primes in \((2^{25},2^{33})\)
away from the characteristic. They are disjoint
from the guards and invertible at the new step.
The length and nonzero count conditions hold.
This gives \(2^h(r+1)\ge 2^s\). To see the stated
integer bound on \(r\) without a possible unit
loss, suppose \(r<2^{s-h}\). Then the twisted
order is at most \(2^s\). There are strictly more
than \(2^s\) witnesses and the length covers the
same \(2r'\)-term extension for any twisted order
\(r'\le2^s\). Use **one more** available inert prime
in the root count of that proof to force \(2^{s+1}\)
distinct roots. The extra prime changes neither the
required witness threshold nor the progression
length. This contradicts \(r'\le2^s\).

### Evidence and scope

The [replay](prime_norm_forced_promise.py) verified
13,860 CRT classes including 1,404 nonunits, 597,600
progression terms and 27,720 square lifts. Among
841 positive-count checks, 244 odd marks would be
missed by simply discarding all multiples of the guard.
There were 1,055 toy prime anchors, 16 exact centered
energies, 32 projection identities and 450 finite
field twist checks. Omitting one factor let 60
exceptional indices through. A prime-researcher
independently checked the physical argument and an
alternate 8,130-class panel with 4,937 lifts. At
small sizes the centered energy at higher products
was strictly positive. Counting only individual
prime moduli misses that part.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_forced_promise.py
~~~

Two low-priority M4 runs including the corrected
constant used .44 CPU seconds, .51 summed wall
seconds and 32,309,248 bytes peak RSS. The guards
are witnesses in a proof, not a new physical sieve.
The [ordinary coefficient deadlines](prime_norm_shared_phase.md)
and [direct prices](prime_near_affine_trials.md)
remain in force. No probability or speed credit,
new target labels, GPU or cloud.
