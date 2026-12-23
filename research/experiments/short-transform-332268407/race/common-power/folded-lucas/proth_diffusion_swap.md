# What exchanging the odd coordinates cancels

At \(h=29\), exchanging the two odd coordinates cancels **zero center
terms** at every level \(j\ge166096379\) of the power-of-two
restriction. At \(j=166096394\), just two ordered points on the
entire restricted sphere have a partner. They exchange with each
other and both lie off the center. At \(j\ge166096405\) even
these points disappear.

Across the full \(2^{26}\)-label progression, only six multipliers
admit a center point exchanged with a distinct point at any level
\(j\ge166096411\). All six give algebraically composite candidates. The
calculation rules out this direct cancellation for the other
multipliers at those levels. It leaves the prime bit at \(h=29\)
open. [Replay](proth_diffusion_swap.py)

## The swap and the prime bit

Let \(m=332192807,\ k=(m-1)/2,\ J=2^k\), and take
\(h=2+3i,\ 0\le i<2^{26},\ n=1+h2^m,\ S=(n+1)/2\).
In the [smaller sphere identity](proth_diffusion_partial.md)
restricting \(z=|S-r^2|\) to multiples of \(2^j\) means
\(r^2=1\bmod 2^j\) for \(2\le j\le m-1\). Consider positive
solutions
\[
 r^2+u^2+v^2=2S,\qquad r,u\ \text{odd},\quad v\ \text{even},
 \qquad r^2=1\bmod 2^j .
\]
At \(r=1\), requiring \(\gcd(u,v)=1\) gives exactly the
[primitive prime bit](proth_diffusion_sphere.md) by parity.
Requiring only \(\gcd(r,u,v)=1\) gives the raw two-square parity
there. If \((2^{j-1}-1)^2>n\), the only allowed \(r\) is 1.

A point has its geometric swap in the same restriction exactly when
\[
 u^2=1\bmod 2^j\quad\Longleftrightarrow\quad
                      2^{\lceil j/2\rceil}\mid v ,
\]
since \(r^2+u^2+v^2=2\bmod2^j\). For the three-coordinate gcd,
each such pair with \(r\ne u\) cancels. For a pair gcd or another
filter one must also check the weights on both points. Absence of
a geometric partner prevents cancellation by this swap for every
such choice of weights. A diagonal point \(r=u\) is fixed.

For \(j\le4\) the geometric swap always acts, since odd squares are
1 modulo eight, forcing \(4\mid v\). For \(h=29\) the prime
\(13037=5\bmod8\) divides \(S\). A diagonal would give
\(r^2+2(v/2)^2=S\), forcing \(13037\mid r,v\) since \(-2\) is a
nonsquare modulo that prime. Thus the three-coordinate primitive
count at those low levels is even. Its center can be paired with
off-center points. Such a cancellation does not evaluate the
center on its own.

## Bounding the center directly

Take a center solution \(u^2+v^2=n,\ u>1\), and let \(d=v_2(v)\).
If \(2d\ge m\), the odd root congruence gives
\(u\ge2^{m-1}-1>\sqrt n\). Consequently \(2d<m\) and
\(v_2(u^2-1)=2d\). Exactly one of \(u-1,u+1\) has valuation one.
For the large \(d\) considered here this gives a unique signed odd
\(a\) and an even \(e\) with
\[
  2d-1=k+e,\qquad u=|1-a2^{k+e}|,\qquad
  (v/2^d)^2=a+h2^{k-e}-a^2 2^{k+e-1}.                      \tag{1}
\]
Here \(e\ge-24\) and \(e\le14\), the upper bound following from
\(2^{k+e}-1\le u\le\sqrt n\) and \(h<3\cdot 2^{26}\).
In this range
\[
 |a|\le\lfloor\sqrt{2h}\,2^{-e}\rfloor,\qquad a=1\bmod8.
\]
Indeed if the magnitude bound fails, the excess of
\(a^2 2^{2e}\) over \(2h\) is at least \(2^{-48}\). Already at
the first excluded magnitude the resulting excess times \(J^2\)
dominates \(2|a|2^{k+e}\), and \(u\) then increases with magnitude
on either sign. The congruence follows from (1) since the left
side is an odd square.

### Shared calculations for all labels

For \(j\ge166096411\), the swap requires \(d\ge83048206\), hence
\(e\ge8\). Put \(H=a^2 2^{2e-1}\). Equation (1) becomes
\[
                (v/2^d)^2=a+(h-H)2^{k-e}.                  \tag{2}
\]
Thus \(h\ge H\), with strict inequality when \(a<0\). Also
\(a=2\bmod3\) is impossible, since then \(3\mid u\) and
\(n=2\bmod3\). For each prime \(5\le q\le139\), one bit mask
of length \(q\) records whether \(6x\) is a square modulo \(q\),
including zero. To check (2) at \(h=2+3i\), use that mask at
\[
       x=i+\frac{(2-H)2^{k-e}+a}{3\cdot 2^{k-e}}\pmod q .
\]
Indeed (2) is \(3\cdot2^{k-e}x\), whose ratio to \(6x\) at
nonzero \(x\) is a square since \(k-e-1\) is even. The replay
checks every offset at every residue directly against \(n-u^2\).

The 819,844,441 possible triples \((i,a,e)\) after the range
and congruence restrictions give exactly six survivors.

| \(e\) | \(a\) | \(h\) |
|---:|---:|---:|
| 8 | 1 | 32,768 |
| 8 | 25 | 20,480,000 |
| 8 | 49 | 78,675,968 |
| 10 | 1 | 524,288 |
| 12 | 1 | 8,388,608 |
| 14 | 1 | 134,217,728 |

Each has \(h=H,\ a=t^2>0\), so (2) gives an actual point.
Writing \(w=t2^{(k+e-1)/2}\), the point has
\(u=2w^2-1,\ v=2w\), and
\[
 n=1+4w^4=(2w^2-2w+1)(2w^2+2w+1).
\]
All belong to the [square exceptions](proth_diffusion_seed.md).
The \(u=1\) center solutions in that family are fixed points
and cannot cancel by exchanging the odd coordinates.

### Stronger threshold for the first eligible label

At \(h=29\), \(j\ge166096379\) requires \(d\ge83048190\), hence
\(e\ge-24\). The magnitude bound gives \(e\le2\).
For each even \(e\) in that range the replay sieves \(a=1+8i\)
directly using the quadratic on the right of (1) at odd primes
through 139. All 42,590,489 choices fail a square test. Also
\(n-1=58J^2\) is nonsquare, which excludes the fixed center
\(u=1\).

## All paired points at the first eligible label

At \(h=29,\ j=k-9=166096394\), let \(R=2^{j-1}=J/1024\).
The two root congruences require
\[
        r=|1+aR|,\qquad u=|1+bR|,\qquad |a|,|b|\le7798.
\]
Here \(a,b\) are arbitrary signed integers indexing the roots.
The bound follows from \(7798=\lfloor1024\sqrt{58}\rfloor\).
The replay checks the 243,266,409 ordered pairs in a bit array.
For each odd prime through 127 it intersects this array with
the periodically repeated square test for
\[
       v^2=(58\cdot 2^{20}-a^2-b^2)R^2-2(a+b)R .
\]
Only \((-7168,3072)\) and its reverse remain. The coefficient
of \(R^2\) vanishes and the linear term is \(8192R=8J\).
The two actual points therefore exchange
\[
              (r,u,v)=(7J-1,\ 3J+1,\ 2^{83048203})
\]
with \((u,r,v)\). Both odd coordinates are coprime to \(v\),
and both squares minus one have valuation \(k+1=166096404\).
The allowed sets are nested as \(j\) increases, so there are
no paired points from \(j=k+2\) onward.

## Small controls and cost

The replay enumerated 67 qualifying small inputs below 20,000 and
354 levels. The parity after removing matched pairs agreed with
direct counting at every level, for both the three-coordinate gcd
and the condition \(\gcd(u,v)=1\). Compared with primality, the
two full counts disagreed at 160 and 163 levels respectively.
The primitive **center** count matched primality on all 67 inputs.
For the prime \(449\), the three-coordinate parities at levels
2 through 5 are \(0,0,0,1\). The final level retains exactly
\((1,7,20)\). For the prime \(641\), levels 2 through 6 give
\(0,0,1,0,1\).

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_swap.py
~~~

The run used 1.4708 CPU seconds inside the script, 3.01 seconds
elapsed and 103,038,976 bytes peak resident size on one
low-priority thread. GPU and Colab use was zero. These timings
measure the swap checks. Computing the unmatched parity remains
open.
