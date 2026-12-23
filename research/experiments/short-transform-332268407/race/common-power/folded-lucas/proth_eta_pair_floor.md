# A full interval test and a 23-bit exact decision

The [replay](proth_eta_pair_floor.py) screened a family of factor
intervals on **all 67,108,864 original inputs** in 1.35 CPU seconds.
It found two real factorizations. Both were already excluded. Independent
enumeration on the [4,798,662 eligible inputs](proth_eta_shift_extract.md)
found zero hits in 9.65 CPU seconds. Both timings use one low-priority
process on an Apple M4 and exclude rebuilding the existing eligibility
mask. The intervals cover less than
\(2^{-83048198}\) of the smaller-factor positions.

There is also an exact 23-bit primality decision using one pass over
the full factor pairs. It resolved 140 false positives from simple
parity in 3,584 small controls. Computing the full counts quickly
at prize size remains open.

## The intervals

Let \(m=332192807\), \(H=2^{166096403}\), \(D=2(2+3t)\), \(0\le t<2^{26}\).
Then \(n=1+DH^2=1+(2+3t)2^m\). For every split \(de=n\) and
\(ab=D\) in positive integers, set \(u=bd,\ v=ae,\ x=d-aH\).
The identity
\[
 j=u+v-2DH=\frac{b x^2+a}{d}>0,\qquad
 (u-v)^2=j^2+4D(jH-1)
\]
holds exactly. Conversely every split of \(Dn\) occurs this way since
\(\gcd(D,n)=1\). As \(Dn\equiv2\bmod3\) and \(2DH\equiv1\bmod3\),
we have \(j\equiv2\bmod3\). Testing 17 values \(2,5,\ldots,50\)
therefore covers all \(0<j<53\). A square discriminant suffices to
recover a split by taking the half-sum and half-difference of
\(2DH+j\) and the square root. The parity follows modulo four.

For each \(j\) and small prime \(p\) the discriminant modulo \(p\)
is affine in \(t\). The replay marks its square residues, including
zero, repeats the pattern every \(p\) positions and intersects the
results in tiles of 131,072 bits. Only two \((j,t)\) survive through
199, out of 1,140,850,688 combinations. Both have \(D=a^2\) and
\(aH=2^k\) with \(k\) odd.

| \(t\) | \(j\) | \(a\) | \(k\) | \((k+1)/2\) |
|---:|---:|---:|---:|---:|
| 2 | 8 | 4 | 166,096,405 | 83,048,203 |
| 42 | 32 | 16 | 166,096,407 | 83,048,204 |

The replay multiplies the following factors by collecting signed
powers of two, including the carry at \(k+1\).
\[
 n=(2^k+1-2^{(k+1)/2})(2^k+1+2^{(k+1)/2}).
\]
Both factors exceed one. Both inputs were already absent from the
eligible bitmap. For a second check the replay enumerates classes
modulo \(3\cdot5\cdot7\cdot11\cdot13\cdot17\cdot19\), intersects with
the bitmap, and tests the survivors at successive primes. The first
prime to leave zero eligible labels, in increasing \(j\) order, is
\[
 131,113,97,79,101,101,83,101,89,97,103,103,89,97,109,107,103.
\]
An independent tiled calculation starting with the eligible bitmap
gave the same 17 endpoints. Across 640 smaller inputs, recovering
splits from the discriminant agreed with direct enumeration on all
93 splits of \(Dn\) in range. Of 1,444 proper pairs of \(n\), 88
occurred in a tested interval and 1,356 fell outside them.

## Coverage

Every eligible label has \(j\ge53\) for every such split. Hence it
has no divisor \(d=aH+x\) with
\[
 b x^2+a<53(aH+x),\qquad a\mid D,\quad b=D/a .
\]
In particular this rules out
\(\lvert x\rvert\le(21/20)a\,2^{83048190}\) simultaneously at every
center, using \(D<3\cdot2^{27}\) and
\(2^{2\cdot83048190+27}=16H\).

To upper-bound even the larger, asymmetric intervals, their radii
on the left and right are at most \(a\sqrt{53H/D}\) and
\(a\sqrt{53H/D}+53a/D\) respectively. For \(a>\sqrt D\) the center
is above \(\sqrt n\) by at least \(H/(a+\sqrt D)-1\), larger than
the left radius since \(a\le D<2^{29}\). Sum the widths plus one
over **all** integers \(1\le a\le\sqrt D\). The number of positions
covered is at most
\[
 (\sqrt D+1)\sqrt{53H}+\sqrt D+40.
\]
Dividing by \(\lfloor\sqrt n\rfloor\ge\sqrt D H-1\) gives the stated
bound. This fraction measures integer positions, not the probability
of finding a factor. For a cutoff \(J\) in place of 53 the same
width sum grows as \(O(\sqrt{J/H}+J/H)\) relative to the range.
For \(J=o(H)\) and bounded \(D\), centers above the range eventually
stay outside it. Searching individual offsets this way cannot
cover a fixed fraction with few tests.

## A single pass for the complete decision

Use a nonsquare \(n=\prod q_i^{e_i}\) with
\(\Omega(n)=\sum_i e_i\le9,770,377\). This holds on the eligible
list since \(q_i>2^{34}\) and \(n<2^{m+28}\).
Count the following quantities modulo two.
\[
 B_0=\sum_{d=2}^{\lfloor\sqrt n\rfloor}
 \big(\lfloor n/d\rfloor-\lfloor(n-1)/d\rfloor\big),\qquad
 B_j=\#\{d>1:d^{2^j}\mid n\}\quad(1\le j\le23).
\]
The first count is the ordinary proper pair count
\(C=\tau(n)/2-1\). For each higher count,
\[
 1+\#\{d>1:d^{2^j}\mid n\}
     =\prod_i(1+\lfloor e_i/2^j\rfloor).
\]
Thus \(B_j\) is exactly bit \(j\) of the bitwise OR of all exponents.
When all 23 higher bits vanish, every exponent is one, and
\(C=2^{\omega(n)-1}-1\) is even exactly at a prime. These independent
queries avoid recursively updating the [parity dilations](proth_eta_shift_extract.md).

The bitwise OR is at most the sum of exponents. Bits 22 and 23
cannot both be set, since \(2^{22}+2^{23}>9,770,377\).
Replace them by their XOR. The result is zero exactly at primes,
and the complete 23-bit output on the eligible list occupies
**13,796,154 bytes** at tight packing.

Two evaluations use the same proper pairs.

* Run through smaller factors \(d\) of \(n\). Flip the low bit at
  each hit, then flip successive bits for \(d^2,d^4,\ldots\) while
  those powers divide \(n\). Every such base occurs because
  \(d^2\mid n\) implies \(d\le\sqrt n\). For a batch, sieve the
  unique class \(t=(-2^{-m}-2)/3\bmod d\) for each \(d\) coprime
  to 6, starting at \(n_t\ge d^2\).
* Instead orient each pair so \(a=1\bmod3\). Only this member can
  be a square since \(n=2\bmod3\). If it admits \(s\) successive
  exact square roots, XOR \(2^{s+1}-1\) into the result. Each
  \(2^j\)-th-power divisor greater than one supplies one base for
  the \(j\)-th count and occurs once in this orientation. The
  excluded endpoints are 1 and the nonsquare \(n\).

Both evaluations, floor differences, factorization and independent
primality tests agreed on 3,584 inputs with 5,972 proper pairs and
886 primes. Of the composites 140 passed ordinary pair parity.
The [100,000,002-digit synthetic composite](proth_eta_pair_moduli.md)
with \(2^{515}\mid C\) gave word 510 using its certified exponents.
This last check used the known factorization.

For adversarial examples take primes \(p=17180787353\), \(q=17180787293\)
and \(r=17180787553\) with residues \(17,5,1\bmod24\). At \(n=pq^{2^j}\)
only bit \(j\) detects the composite for each \(1\le j\le23\).
More generally \(pq^e\) and \(prq^e\) for even \(0\le e<2^{23}\)
give words \(e\) and \(e+1\). All meet the upper size and roughness
bounds. These examples need not lie in the search progression.
They realize the full low 23-dimensional binary subspace, so any
linear compression of these counts to fewer than 23 bits would
miss a composite under these general bounds.

## Cost of direct counting

One low-priority process measured the shared progression method on
2,048 inputs at each exponent. All 6,144 additional decisions agreed
with FLINT primality tests. Times exclude the comparison.

| Exponent | Proper pairs | Primes | CPU seconds |
|---:|---:|---:|---:|
| 11 | 4,448 | 404 | 0.0010 |
| 19 | 6,358 | 315 | 0.0155 |
| 27 | 8,276 | 246 | 0.2180 |

Increasing the exponent by eight multiplies the denominator range
by about 16. Even the smallest prize input has square root above
\(2H\). After removing denominators through the sieve cutoff and
multiples of 2 or 3, the direct loop still visits over \(2^{166096402}\)
denominators. The short output and the interval test leave that cost
unresolved. A selected prime would still receive the [base-three
Proth test](proth_eta.md) and an independent check.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_eta_pair_floor.py --crt
~~~
