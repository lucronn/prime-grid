# Nonlocal quadratic jumps from near idempotents

An adaptive search that could leave the [cold band](proth_diffusion_fareycold.md)
reached mixed roots from **18 of 1,008** small starting states.
Eight had escaped the initial square test. All 18 were already
detectable by affine gcds on predecessor states. The union of
the initial test, a smooth-order check and a short collision
search covered all 18 and 414 other starts.

For the [unresolved targets](proth_diffusion_fareydouble.md), a
uniform band entry has probability below \(2^{-13\,741\,367}\)
of reaching a mixed root or its affine cold component in up to
ten unrestricted quadratic jumps beyond conventional derivative
gcds. The bound allows adaptive choice among \(2^{128}\) maps
per step. Longer compositions admit bounds depending on the
number of distinct prime factors. [Replay](proth_diffusion_fareypolyjump.py)

## A jump and its immediate factor test

Write \(w=2x-1\bmod n\). Iterate
\[
                   F_c(w)=w+c(w^2-1)\pmod n .
\]
The formal degree doubles with every nonzero coefficient. Both
roots \(1,-1\) are fixed and no intermediate band test is required.
For \(c=\pm1,\pm2\) one full modular square suffices per move.
The factorization
\[
 F_c(w)-1=(w-1)(cw+1+c),\qquad
 F_c(w)+1=(w+1)(cw+1-c)
\]
shows that if the image is a mixed root, at least one of the
four affine factors has a proper gcd with \(n\). Indeed a prime
dividing the first product divides a factor there and neither
factor can vanish modulo all of \(n\). These gcds can expose
factors even if the proposed image misses the target.

## Measured coverage

Use all ten moduli, bands and starting states from the cold walk.
One schedule repeats \(1,-1,2,-2\) eight times. An oracle tries
both choices \(c=\pm1\) at each of eight steps, merging states
that agree within the same layer. Record mixed roots including
time zero, affine predecessor gcds and, on the fixed walk, the
original direct square test at every visit to the band.

For comparison the smooth-order check starts at the same \(w\),
raises successively to \(16,9,5,7,11,13\) and tests \(\gcd(w-1,n)\)
after each update. These exponents multiply to
\(\operatorname{lcm}(1,\ldots,16)\) and cost 25 binary modular
products. The collision check applies \(w\mapsto w^2+1\) 32 times,
taking the gcd of the difference from a saved state at each step.
Save the initial state and replace it after steps \(1,2,4,\ldots\).
The initial square test, smooth-order and collision checks found
factors from 58, 136 and 418 starts respectively, 432 in union.

| Check | Starts covered | Beyond initial square | Beyond three-check union |
|---|---:|---:|---:|
| Fixed mixed root | 8 | 0 | 0 |
| Fixed direct square at any visit | 58 | 0 | 0 |
| Fixed predecessor gcds | 67 | 54 | 9 |
| Oracle mixed root | 18 | 8 | 0 |
| Oracle predecessor gcds | 262 | 222 | 24 |

The oracle evaluated 500,116 edges versus 32,256 fixed steps.
An independent check matched all 256 sign schedules by bit masks
of the local outputs at each prime power. Since both signs are
fixed, a visit by step eight is still present at step eight.
These are repeated starts on small known integers. The controls
have different gcd and multiplication costs. The additional
predecessor hits measure ordinary gcd filtering.

## How large is the cold set?

Put \(M=332\,192\,807\), \(n=1+29s^2 2^M\) on the 24-bit
survivor list. Let \(\omega\) count distinct prime divisors and
\(\Omega\) count them with multiplicity. Both are at most
\(W=\lfloor(M+63)/24\rfloor=13\,841\,369\).
Take \(R=2^{166\,096\,380}, J=2^{83\,048\,191}\), so \(J^2=4R\).
The band \(C\) consists of residues \(w\) with
\(w^2=1+4r\bmod n,\ |r|\le R\).

There are more than \(J/2^{29}\) odd primes \(q\le J\) coprime
to \(n\). Indeed
\[
       2^J/(J+1)\le\binom{J}{J/2}\le J^{\pi(J)}
\]
since the binomial valuation at each prime is at most the number
of its powers through \(J\). This gives
\(\pi(J)>J/(2\log_2 J)\), and removing \(1+W\) primes leaves
more than \(J/(4\log_2 J)>J/2^{29}\).

Group these primes by residue modulo four and the vector of
Legendre symbols at every prime dividing \(n\). There are at
most \(2^{\omega+1}\) classes. Every unordered same-class pair,
allowing repeats, gives a distinct product \(D\le J^2\) with
\(D=1\bmod4\) and \(D\) a nonzero square at every such prime.
It has \(2^\omega\) roots modulo \(n\) by simple lifting and CRT.
All these roots lie in \(C\), and distinct products below \(n\)
give disjoint sets. Cauchy's inequality on the class sizes gives
\[
          |C|>2^\omega\frac{(J/2^{29})^2}{2^{\omega+2}}
                =2^{166\,096\,322}.
\]
The proof counts supplied starting points. It gives no inexpensive
way to sample them.

## Inverse images of a high-degree composition

Allow any quadratic rational map \(P/Q\) with homogeneous
resultant invertible modulo \(n\). The denominator must be a unit
on each applied move. Put
\[
 P=aw^2+bw+c,\quad Q=dw^2+ew+f,\qquad
 H=P'Q-PQ'=(ae-bd)w^2+2(af-cd)w+(bf-ce).
\]
The discriminant of \(H\) equals four times the resultant, so
each prime power admits at most two zeros of \(H\), all simple
modulo the prime. At a regular state with \(\gcd(H,n)=1\),
any fixed image \(v\) has at most two regular preimages per
prime power. Indeed \(P-vQ\) has degree at most two, and its
derivative equals \(H/Q\) at a preimage. Each simple root lifts
uniquely. Both bounds also cover polynomials \(Q=1\).

A proper gcd of \(H\) already supplies a factor. Count paths up
to that ordinary gcd check. At the first other nonregular step
\(H=0\bmod n\), with at most \(2^\omega\) possible predecessor
states. Thus after \(\ell\) moves a specified regular endpoint
has at most \(2^{\ell\omega}\) starting points, and a first full
critical zero at step \(\ell\) costs at most the same number.
This argument charges every prime power, including repeated
ones. A separate enumeration on \(5,5^3,7^2,11^2\) checked
723 local maps, 38,154 regular inputs and 720 full critical zeros.

For the endpoint set take either of the following bounds.

* Every component of the [affine cold walk](proth_diffusion_fareycold.md)
  touching a mixed root uses a signed 65,536-smooth scale. The
  union has fewer than \(2^{98\,611+\omega}\) states, absorbing
  signs in the root.
* Every direct square success has \(w^2=j^2\bmod n\) with
  \(1\le j\le J\). At \(p^e\parallel n\) there are at most
  \(2p^{\min(\nu_p(j),\lfloor e/2\rfloor)}\) roots, by removing
  the common power of \(p\) or counting the roots of zero.
  The total is bounded by
  \(2^\omega\sum_{j\le J}\gcd(j,n)\le2^\omega J\tau(n)
  \le2^{\omega+83\,048\,191+W}\). The middle inequality follows
  by summing \(d\) over common divisors and then over \(j\).

Write either bound as \(2^{\omega+E}\). At each step the controller
may use the entire history to pick from a menu of at most \(2^b\)
maps fixed independently of the entry, allowing a separate menu
per previous word of choices. Taking a union over all lengths
through \(k\), endpoints and first full critical zeros gives
\[
  \Pr(\text{target before a proper derivative gcd})
   < (2k+1)\,2^{bk+(k+1)\omega+E-166\,096\,322}
\]
from a uniform entry in \(C\). Any number of final affine cold
steps is allowed in the component case. This covers intermediate
states outside \(C\). A controller synthesizing arbitrary coefficients
from the entry may have a much larger menu.

| Steps | Cap on \(\omega\) | Target | Upper bound at \(b=128\) |
|---:|---:|---|---:|
| 3 | 13,841,369 | Direct square | \(2^{-13\,840\,899}\) |
| 10 | 13,841,369 | Mixed root or affine component | \(2^{-13\,741\,367}\) |
| 279 | 240,000 | Direct square | \(2^{-1\,971\,040}\) |
| 4,096 | 16,384 | Direct square | \(2^{-1\,557\,212}\) |

Only the first two rows apply unconditionally across the survivor
list. At the [planning rates](proth_diffusion_fareyintervalproduct.md),
charge one product per jump at \(2\,300\,000/M\) T4 seconds
and give away all gcds and setup of the walk. The selection
allowance of 26,935,000 seconds buys 3,890,266,633 products,
279 per survivor if split equally. At most 949,540 labels can
receive more than 4,096 each. The estimates concern the cost
of these proposals. Direct gcd discoveries and deliberately
concentrated entry distributions need their own analysis.

The final nice-19 one-thread M4 replay used 2.05318 internal
CPU seconds, including 0.04302 for fixed paths and 0.69421
for adaptive paths, 2.45 elapsed seconds and 47,644,672 peak
resident bytes. Earlier controls used additional CPU.
GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_fareypolyjump.py
~~~
