# Reading an entire diagonal band at 100 million digits

Two modular square roots check **\(2^{27682736}\) starting residues** of
the [shared reader](grid_sphere_four.md#computing-the-answers) at once,
across every live address. I recovered two deliberately constructed
two-square representations at full size. The second took **7.800 CPU
seconds** after randomizing both coordinates. A fresh draw had no
point in this band.

The band occupies just \(2^{-83048210}\) of the starting residues.
Over 54 fresh panels the chance of even one exact point there is
below \(2^{-83048185}\). Selecting known points instead introduces
a different sampling distribution. Drawing uniformly from the
large squares tested below still needs more than **1,023,000 draws**
for a 50% prime chance, even with perfect recognition. [Coverage and sampling proof](grid_sphere_fourphase.md)

A separate change to the address weights reduces the search budget
from 57 to **54 binary scalar queries**. Given exact answers, the
prime selection bound is above **50.5356%** under Dirichlet GRH.
This requires the full sums, including the other directions. The
[direct estimate](grid_inspector.md) stays at 165,480 T4 GPU-years.

[Band reader](grid_sphere_fourband.py) ·
[Independent checks](grid_sphere_fourbandcheck.py) ·
[Balanced masks and controls](grid_sphere_fourbalance.py)

## Two projections

Use the [same CRT panel](grid_sphere_four.md#encoding-the-grid).
Put \(m=332192813,\ D=2^m,\ s=110730981,\ Z=24000000\),
\(K=ZD+B,\ N_r=K-rD\), and \(R=2^{166096419}\).
We have \(B=1\bmod2^s\), and \(0<N_r<R^2\) at every live r.
Take \(x^2+y^2=N_r\), choosing \(x=1\bmod4,\ y>0\) with
\(4\mid y\). This counts each positive odd-first representation once.
At \(g=83048212\), define
\[
 V=-3x+4y,\qquad T=-4x-3y,\qquad V^2+T^2=25N_r.
\]
Select **all** pairs with \(2^g\mid T\). Since \(V=1\bmod4\),
the first projection satisfies
\[
 V=5+5(B-1)/2\bmod 2^{2g-1}.
\]
Indeed the square of the right side equals \(25B\bmod2^{2g}\)
since \(2s-2\ge2g\). The sign fixes the odd root modulo
\(2^{2g-1}\). The interval \(|V|<5R\) is shorter than this
modulus. Reject if the centered residue lies outside.

For \(w=T/2^g,\ \mu=m-2g=166096389\), take
\[
 d=(25B-V^2)/2^{2g},\qquad
 w^2=d\bmod2^\mu,\quad |w|<5R/2^g.
\]
Zero on the right gives all multiples of \(2^{\lceil\mu/2\rceil}\).
An odd valuation below \(\mu\) is impossible. At valuation \(2a<\mu\)
remove the square \(2^{2a}\) to get an odd square equation at
\(\ell=\mu-2a\) bits. At one or two bits check the residue directly
and take all odd roots when it passes. At three or more bits require
one modulo eight and take both signs of an odd root modulo
\(2^{\ell-1}\). Rescale by \(2^a\). This gives at most two
progressions with stride at least \(2^{83048195}\). An odd d
allows at most two values in the entire interval. Even for singular
d the two progressions together have at most 81,922 terms.

On each progression track \((w^2-d)/2^\mu\) by its constant second
difference. Only a value \(25(Z-r)\) at a live address qualifies.
Recover \(x=(-3V-4T)/25,\ y=(4V-3T)/25\), checking integrality,
signs and parities. This tests the exact norm including all high bits.
No enumeration of the 357,998 addresses is needed after preparing
the address set.

## Size of the group

Write \(x=1+4z,\ y=4j\). The old reader uses \(k_0=110730946\)
and one seed per j modulo \(2^{k_0}\). The map from the old
parameter b to \(j=b/(1+4b^2)\) is a permutation since its
difference quotient is odd. At each seed
\(z+2z^2+2j^2=0\bmod2^{k_0}\) fixes z by the same property.
The difference in z is divisible by every power of two dividing
the difference in j. Thus \(j\mapsto1+4z+3j\) is a permutation
at every depth through \(k_0\). The direction test fixes exactly
one class modulo \(2^{g-2}\) in this map, leaving
\(2^{k_0-g+2}=2^{27682736}\) seeds. Each seed represents possible
coordinates. A seed can have zero actual points.

## Full-size checks

The fresh B used the same GMP seed 20261228 as the previous
construction. For the nonempty controls fix \(r=960017\).
For each odd prime power in C, solve the small two-square
congruence of \(N_r\) after dividing the coordinates by
\(2^{(m-1)/2}\). The scaled norm is \(-2r\) at the ordinary
wheel primes. Use the prescribed nonzero residues at three
and the exceptional primes. Try successive small first coordinates
until the complementary square is a unit square, then lift its root.
Every nonzero norm has such a solution by the finite-field count
\(p-\chi_4(p)>2\) at odd p. Carry two extra powers of five so
undoing the rotation preserves residues modulo C.

Combine the V and w residues separately modulo \(25C\). Choose
\(V=5\bmod2^{s-1}\) and \(w=1\bmod2^{60000000}\) in those
classes. Let \(a=2^{(m-1)/2}\sqrt{Z-r+9/16}\). Round V and w
down in their progressions near \(7a\) and \(a/2^g\), using
64 fractional bits for the small square root. Then \(x\) is
near \(-a\) and y near a. The full integer checks give
\[
 B=x^2+y^2-(Z-r)D\in[B_0,B_0+GL),\qquad B=B_0\bmod G .
\]
The length of \(N_r\) is 332,192,838 bits. Both coordinates
have 166,096,419 bits in magnitude. The reader receives B and
the complete address set, with the chosen address and pair
withheld. For this control it can lift the second root immediately
by \(1+\delta/2-\delta^2/8\) when \(d=1+\delta\bmod2^\mu\).
The cubic and quartic errors vanish at this precision.

For the second control add independent uniform multiples of \(4UC\)
to x and y, with \(U=2^{s-3}\) and multipliers from 0 through
\(2^{52300000}-1\), GMP seed 20261229. Each increment is below
\(2^{166080689}\). The small square-root rounding error in a is
below \(2^{166096342}\), and the CRT rounding errors in V,T are
below \(2^{146097930}\). Even at the extremes the norm differs
from \((Z-r+9/16)D\) by less than \(D/1024\). The new coordinates
preserve the B class modulo G and the exact valuation g of T.
The new odd w differs from one at a bit below 32,000,000, forcing
general precision doubling in the reader.

| Input | Addresses returned | Reader CPU seconds |
|---|---|---:|
| Fresh panel | Empty | 0.446 |
| Known point | 960,017 | 3.466 |
| Randomized known point | 960,017 | 7.800 |

Both returned pairs agreed exactly with independent construction.
The runs verify representations on two different legal panels,
each at the same address. Their primality and the full panel
parities remain unknown. The complete replay took 20.074 seconds
of process CPU on a low-priority single thread with zero GPU time.

SHA-256 of unsigned little-endian B, \(|x|\), y in that order
for the known point and then the randomized point follows.

~~~text
9234cd2fb936fe365c8a036a52f67909eebbfc0ec1eb5ea1a1a51246f7e37b46
e1e858912ee672fa11cada87a97956dfb791ac7a976d33fc3a56b36cd5af4e98
c7991c198affa1d5dde7cb781f7a285418e1800300a8070bf4b3ec4b6d81bcf4
5aa5d9e9f2a0417ccfd0907abf5fdebf8acfe9253a8927eb196af9bc33291692
c159a55de885fa14b29c046179e4082fc4398f493aa4d5c446aecfbbd0e8db02
3a68bc083d05a26e2965808a70a08c2af152b60cf8a1260a5784ac314fce8c1a
~~~

Independent enumeration on 5,632 smaller panels found 470 nonempty
bands and 567 points. Every pair and address agreed. Enumerating
all squares modulo \(2^j\) for \(1\le j\le13\) also checked all
16,382 right sides, including singular values.

## Balanced choices at a single index

Keep the [previous stopping rule](grid_sphere_four.md#decoding-and-the-stopping-rule),
but take the following questions, all at K. Use the same
\(W(q)=\sum_{x>0,3\nmid x}q^{x^2}\) modulo two.
\[
 Q_a=[q^K]W^{5+aD},\qquad
 a=5\quad\text{or}\quad a=29+96j,\quad 0\le j<48.
\]
The initial parity uses \(a=5\). For the others the odd part
of \(W^a\) is \((W^5+W^8)W^{a-5}\), supported at 5 modulo 12.
The even part is \(W^{a+3}\), supported at multiples of 32
since \(32\mid a+3\). Every such positive r through Z has all
odd divisors at most \(Z/32=750000<Y\). This is exactly the small-factor condition
used for the even terms in the [address exclusion](grid_sphere_four.md#why-the-shifts-introduce-no-stray-addresses).
Thus the only contributions are at the original prime addresses
with weights \([q^r]W^a\). No negative indices occur.

To generate the masks write \(\Theta(q)=\sum_{x>0}q^{x^2}\).
In characteristic two \(W^3\) counts positive representations
\(x^2+2y^2\) with \(3\nmid xy\). Each norm is \(3^a b\) with
\(a\ge1,\ 3\nmid b\). In the norm-Euclidean ring
\(\mathbb Z[\sqrt{-2}]\), the two factors of three are
\(1\pm\sqrt{-2}\). Exactly one divides \(x+y\sqrt{-2}\), as both
would force both coordinates divisible by three. Choose the sign of
y by conjugation to put all a factors on the plus side. Dividing by
\((1+\sqrt{-2})^a\) gives elements of norm b modulo overall sign.
The inverse multiplication always gives nonzero coordinates since
the result has norm divisible by three with only one factor type.
Conjugation on the norm-b classes pairs all but the real and purely
imaginary elements. Thus the parity is one exactly for b a square
or twice a square. Separating odd and even a gives
\[
 W^3=\Theta(q^3)+\Theta(q^6)+\Theta(q^9)+\Theta(q^{18}).
\]
The first step multiplies the odd part by \(W^{24}\), all later
steps by \(W^{96}\). These are four families of bit shifts on
the axis \(r=5+12i\). Omitting the 9 and 18 terms in an initial
implementation produced collisions. With all four terms, comparison
against a separate positive-pair initialization and individual
Frobenius multiplications verified all **17,541,902** entries.
A direct polynomial test also checked each of the 49 powers through
index 6,143, including the even projections.

The first 38 follow-up masks give 357,997 distinct words.
The first 39 distinguish all addresses. Using all 48 choices at
each split and taking the earliest most balanced one gives

| Follow-ups for a singleton | Address count |
|---:|---:|
| 18 | 166,290 |
| 19 | 191,708 |

This attains the minimum uniform average depth for a binary tree
on 357,998 leaves. A shortest-average tree has depths differing
by at most one, by exchanging a deepest sibling pair with a
shallow leaf and its two new children. The displayed counts
satisfy Kraft equality and average 18.535500.

Stop when 18 or fewer answers remain before a fresh draw.
For the previous [probability recurrence](grid_sphere_four.md#success-with-a-fixed-total-budget)
take \(n=357998,\ h=0.01965434,\ \delta=3.975\cdot10^{-8}\).
At 19 answers remaining the continuation value is zero after
one more parity, and 166,290 singletons can be identified.
From 20 on every singleton fits. A lower bound at total budget b is
\[
 1-(1-166290h/n)(1-h)^{b-19}-b\delta .
\]
At 53 and 54 answers this gives respectively 0.49544027 and
0.50535698, rounded down. These use the same assumptions and
charge odd multiple hits as failures. The proposed label still
requires the [unconditional test and independent replay](proth_diffusion_pascalwheel.md#certificate-for-this-family).
The 54-answer schedule allows 500,425 seconds per answer after
the modeled setup and proof reserves. Table construction took
0.733 CPU seconds and the singleton path census 1.586 seconds.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_sphere_fourband.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_sphere_fourbandcheck.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_sphere_fourbalance.py
~~~
