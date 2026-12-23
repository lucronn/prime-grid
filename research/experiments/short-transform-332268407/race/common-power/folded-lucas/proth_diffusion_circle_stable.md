# What the small multipliers contribute to the circle sum

The last level covered by the [stabilization theorem](proth_diffusion_cusps.md)
selects exactly one position of the [circle interval](proth_diffusion_circle.md).
Its candidate \(1+268435457\cdot2^{332192807}\) has 100,000,008 digits
and passed trial division through \(2^{31}\). The higher terms determine
whether it survives the full parity test. The same selection rule on
smaller inputs gave 2,088 primes in 11,869 picks, versus 2,171 among
matched controls. [Replay](proth_diffusion_circle_stable.py)

## Direct evaluation

Let \(m=332192807,\ J=m-1,\ h=2+3i\) with
\(45003921\le i<179221650\), and \(n=1+h2^m\). At each such index
the positive two-square representation parity with odd coordinate
first is \(\tau(n)/2\bmod2\). This is the ordinary divisor version
of the sum. A prime gives one, as does a composite with one prime
exponent \(1\bmod4\) and all others even. The final decision still
requires a Proth proof. [Representation argument](proth_eta.md)

In the filtered theta quotient expansion, the initial part at level
\(j\ge2\) is available for \(2j+2^{j-1}\le J\). It is exactly
\[
 c_j(h)=\sum_{d\mid h}[d=2^{j-1}\pm1\bmod 2^j]\pmod2 .
\]
The congruence in the stabilization theorem holds since J is even
and \(h=2\bmod3\). The full bit equals this part plus the subsequent
corrections in the level expansion. At j=29 the only contributing h is
\(2^{28}+1\). The other possible divisor \(2^{28}-1\) is divisible
by three, and twice the positive choice is \(1\bmod3\). Larger
multiples and the next residue representatives exceed 537,664,949.

For the [seven odd sums and parity](proth_diffusion_circle_noise.md)
this gives parity one and the following field elements in increasing
odd exponent order. Their common position has \(i=89478485\) and
\(r=89743165\).

~~~text
21f9926f8233a7 33f4c083369c16 2f3c9711373107 1ee1e58e5e61ae
236919d4295e3e 166a0636253c7b 1d999865adf1de
~~~

## All sparse linear combinations on the actual sieves

Allow arbitrary XOR combinations of the constant and all 28 terms
\(c_2,\ldots,c_{29}\). Count nonzero positions after applying each
trial mask. Every combination with at most 14 positions is contained
in a single union of **21 positions** at 28 bits and **20 positions**
at 31 bits. The later sieve removes \(h=276824066\) from that union.
There are 47 distinct nonempty sets of size at most 14 on each
snapshot.

First, \(c_2\) counts every odd divisor. Each odd \(d>1\) contributes
to exactly one higher level \(j=v_2(d^2-1)\). Level 30 would require
\(d=2^{29}\pm1\) here, and neither can divide any allowed h in this
range, by size and reduction modulo three. Thus \(c_2+\cdots+c_{29}=1\)
and we can absorb a constant.

For each \(j=3,\ldots,15\), a prime multiplier h in the indicated
residue gives the unit vector at j. The replay finds at least 25 such
trial survivors per j at 28 bits and at least 20 at 31 bits. To have
fewer than those counts all these coefficients must vanish. Next use
\(h=2p^2\) with prime \(p=3,5\bmod8\). Its odd divisors give exactly
levels 2, 3, 4. There are 33 and 28 such witnesses, respectively,
eliminating the coefficient at level two.

Enumerating the remaining residue classes and their multiples, then
checking signatures again by factoring h, gives disjoint sets of sizes

| Trial limit | 16 | 17 | 18 | 19 | 20 | 21 | 22 | 23 | 24 | 25 | 26 | 27 | 28 | 29 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| \(2^{28}\) | 2,899 | 1,335 | 649 | 317 | 127 | 63 | 25 | 9 | 7 | 1 | 2 | 1 | 0 | 1 |
| \(2^{31}\) | 2,645 | 1,201 | 588 | 288 | 110 | 54 | 20 | 8 | 7 | 1 | 2 | 1 | 0 | 1 |

Only levels 23 and higher can remain. The argument works through size
24 at the first snapshot and size 19 at the second. Multiply
\(1+z^w\) for each nonzero size w at levels 23 through 29 to count
possible sets by size. Independent trial division reproduced the first
snapshot with 32 witnesses per level through 14 and a direct multiple
scan starting at level 15. The proof concerns sparse position sets.
A dense combination can collide with a sparse set when only its
moments are read.

Under the [shared-residue assumptions](proth_cm58wraplogtags.md),
the 31-bit interval has 10,522,297 positions and at most 1,057
exceptions. Even testing all 20 high-level positions has modeled
success at most \(20\cdot167\cdot10^{-9}=0.000334\%\) by a union
bound. The chance of at least one prime outside that union exceeds
82.37% under the same assumptions. For c clean outside positions,
lower and upper marginals l and u, use
\[
 1-(1-l)^c-\binom c{13}u^{13}-
 \sum_{j=3,5,\ldots,11}\binom cj u^j\frac{\binom j2}{2^{28}-j-1}.
\]
This is Bonferroni through twelve terms with the joint losses charged
to positive terms. These are assumptions on fixed candidates.

## Matched comparison on verified labels

Use each odd m from 63 through 511 and \(h=6t+5\) for
\(0\le t<8192\). Remove prime factors through 65,536. At each m
choose the largest j satisfying the stabilization inequality.
Match positions with \(c_j=1\) to those with \(c_j=0\) within the
same exponent and multiplier bit length, uniformly without replacement
with seed 2026121729. Freeze before testing. The SHA-256 of the
little-endian 16-bit triples (m, selected t, control t) was
90be2facf38bb041f2fcbb1958c8c9651e6a318a40caac8a657c0c7e8860ee08.
Base-three Proth and FLINT agreed on all 23,738 labels.

| Odd exponents | Pairs | Selected primes | Control primes | Discordant pairs | One-sided matched tail |
|---|---:|---:|---:|---:|---:|
| 63–261 | 8,799 | 1,872 | 1,932 | 2,882 | 0.8721 |
| 263–511 | 3,070 | 216 | 239 | 423 | 0.8784 |

The tails use fair independent signs on discordant pairs as a reference.
Both blocks failed to show enrichment. The replay including the optional
31-bit reconstruction took about ten seconds on one low-priority
thread. Omit the flag for the earlier snapshot and matched test alone.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_diffusion_circle_stable.py --later
~~~
