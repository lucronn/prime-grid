# A three-block calculation of the full fixed-point count

Let \(p=2k+1\ge15\) be odd, \(M=2^p-1\). The exact number of
positive solutions of
\[
                         t^2+6v^2=M
\]
can be computed from the [signed sphere walk](grid_inspector_mersenne_sphere.md)
in \(2^{p/3}\operatorname{poly}(p)\) deterministic bit operations
and \(2^{p/6}\operatorname{poly}(p)\) bits of space.
The algorithm counts every [fixed point](grid_inspector_mersenne_fixed.md)
across all valuations. Its parity is \(\tau(M)/2\bmod2\).
The method works for composite exponents as well.

At \(p=61\) the [replay](grid_inspector_mersenne_orbit.py) replaced
536,870,912 walk outputs with 1,048,576 dual vectors, 524,288
table probes and 1,048,343 exact dot products. It found one solution
in 0.45 CPU seconds. At \(p=332{,}192{,}831\) both vector and probe
counts are **\(2^{110730943}\)**. These costs are still exponential.

## Two walks and a common direction

Start a point at \((2,-3,1)\) and apply \(k-2\) moves
\[
       (x,y,z)\longmapsto (2y,3z+\epsilon x,\epsilon x-z),
                         \quad \epsilon=\pm1.
\]
Take both readouts \(\xi=\delta x-y\), \(\delta=\pm1\).
The sphere bijection gives each signed \(\xi=1\bmod4\)
and positive odd \(t,v\) with \(\xi^2+t^2+6v^2=2^p\) once.
Every solution at \(\xi=1\) has odd coordinates by reduction
modulo eight. We need only that readout.

Write the dual pairing as \(xu+yv+3zw\). Moving a sign from the
point to the dual vector gives the exact transpose action for this
pairing,
\[
      T_\epsilon(u,v,w)=(\epsilon(v+3w),2u,v-w).
\]
Start at \((\delta,-1,0)\) and use the signs in reverse order.
After one or more dual moves u is odd, \(v=2\bmod4\) and
\(w=-1\bmod4\). The dual norm \(u^2+v^2+3w^2\) starts at two
and quadruples at each move.

In the dyadic integers put \(U=u/w,\ V=v/w\).
The projective action is
\[
       (U,V)\mapsto
       \left(\epsilon\frac{V+3}{V-1},\,\frac{2U}{V-1}\right).
\]
The denominator is odd. After one common sign the two outputs
are \((\epsilon,2)\bmod4\). If two inputs agree modulo \(2^j\),
the first outputs agree modulo \(2^{j+2}\) and the second modulo
\(2^{j+1}\), by subtraction. Thus **the final \(\gamma\) common
signs determine both ratios modulo \(r=2^{\gamma+1}\)**.

In fact all these sign strings have distinct directions. At the
last differing sign the first ratios differ by exactly two times
a unit, and the second ratios agree modulo four. At the next common
sign the second difference has valuation two, the first at least
four. Thereafter whenever the second difference has strictly lower
valuation, that valuation increases by exactly one and stays
strictly lower. With at most \(\gamma-1\) common signs left, the
difference survives modulo r.

## Joining a block

Put \(W=k-1\) and split
\[
  \alpha=\lfloor W/3\rfloor,\quad
  \beta=\lfloor(W+1)/3\rfloor,\quad
  \gamma=\lfloor(W+2)/3\rfloor .
\]
Use \(\alpha\) moves on the point side, leaving \(2^\alpha\)
points. On the dual side use the two initial readouts and
\(\beta-1\) moves to make \(2^\beta\) seeds. For each of the
\(2^\gamma\) common blocks apply its dual matrix to every seed.
Within the block file the resulting integer vectors by
\(w^{-1}\bmod r\).

For each point look up just one bin, keyed by
\[
                         xU+yV+3z\bmod r .
\]
The equality of the keys is equivalent to \(\xi=1\bmod r\),
since w is invertible. Check \(xu+yv+3zw=1\) over the integers
for every retrieved vector. Then discard the block's bins.
The vectors and lookups respectively number \(2^{\beta+\gamma}\)
and \(2^{\alpha+\gamma}\). Sorting by key and binary search suffice
for deterministic polynomial overhead. The replay uses integer
bins. Only the partial points, seeds and one block need storage.
All matrix entries and coordinates have \(O(p)\) bits by the norm
scalings and the constant-size move coefficients.

## Bounding all retrieved pairs

A single bin can be crowded. Bound the total using the sphere
bijection. With \(X=2^{W-\gamma+2}\), there are at most X integers
\(\xi=1\bmod r\) in \((-\sqrt{2^p},\sqrt{2^p})\), and
\(X^3\ge 2^p\). At each such coordinate put \(n=2^p-\xi^2\).
The number of pairs mapping there is at most \(\tau(n)/2\).
Each positive representation by \(t^2+6v^2\) gives two distinct
conjugate ideals of norm n in \(\mathbf Z[\sqrt{-6}]\), whose units
are just the signs. Prime ideal decomposition gives at most
\(\tau(n)\) ideals.

For every \(1\le n<X^3\),
\[
                  \tau(n)\le4\sum_{d\mid n,\ d\le X}\tau(d)^5.
\]
Remove the at most two prime factors above X, counted with
multiplicity. Start the remaining factors as individual groups.
Merge any two whose product is at most X until no merge is possible.
There are at most five groups, since six could be paired to give
three products above X. By submultiplicativity, four times the
fifth power of the largest group divisor count bounds \(\tau(n)\),
using \(d=1\) for an empty set.

Only odd d occur. Writing \(\xi=1+rj\), each prime power in d
admits at most two roots of \(n=0\) modulo that prime power, by
the nonzero derivative at a root. Thus at most
\(2^{\omega(d)}(X/d+1)\) indices j contribute. Summing gives
\[
   \#\text{retrieved pairs}
     \le 4X\sum_{d\le X}\frac{\tau(d)^6}{d}
     \le 4X(1+\log X)^{64}.
\]
For the last step, \(\tau(d)^6\) is at most the number of ordered
64-factor decompositions of d into positive integers. On a prime
power this follows by induction from
\((1+1/(e+1))^6\le1+63/(e+1)\).
Summing over 64 independent factors up to X gives the harmonic
bound. This proves the claimed runtime without a distribution
assumption on the two walks.

## Cost comparison and checks

At \(p=332{,}192{,}831\), \((\alpha,\beta,\gamma)\) is
\((55{,}365{,}471,55{,}365{,}471,55{,}365{,}472)\).
The full walk has \(2^{166096414}\) outputs. Directly trying
positive odd v through \(\sqrt{M/6}\) takes between
\(2^{166096413}\) and \(2^{166096414}\) square tests.
Here \(\log_2 X=110{,}730{,}944\) and the retrieved-pair bound
is below \(2^{110732674}\).

The earlier [Eisenstein coefficient calculation](principal_eta_seven.md)
has a smaller bound of \(2^{88335604}\) lattice cases for its
37,801-exponent window. It uses the different equation
\(4a^2+3b^2=M\) with the same parity. The
[two-quadratic sweep](grid_parallel_pelldiskmiddensejump.md)
uses \(2^{103810269}\) rows for \(5x^2+12y^2=1+2^q(1+30j)\)
on a separate grid. These are different work units and the
three-block improvement is relative to explicit sphere enumeration.

The replay compared all 262,080 walk outputs at odd exponents 15
through 37 against the modular and exact counts, checking every
projective block. Direct integer square loops also checked the
exact counts at those exponents and at 41, 43 and 47.

| p | Walk outputs | Integer dot products | Exact count |
|---:|---:|---:|---:|
| 37 | 131,072 | 4,098 | 2 |
| 41 | 524,288 | 8,110 | 0 |
| 43 | 1,048,576 | 16,229 | 0 |
| 47 | 4,194,304 | 32,816 | 0 |
| 53 | 33,554,432 | 131,273 | 0 |
| 59 | 268,435,456 | 523,137 | 0 |
| 61 | 536,870,912 | 1,048,343 | 1 |

At 53 and 59 the primes 69,431 and 179,951 respectively divide
M exactly once and \(-6\) is a nonsquare there. A representation
would force both coordinates divisible by that prime. At 61 an
independent Lucas–Lehmer test proves primality, forcing odd count
and hence exactly one by the ideal bound. The replay including
controls took 1.14 CPU seconds on a single low-priority thread.

~~~sh
rtk proxy nice -n 19 python3 -I -B -u grid_inspector_mersenne_orbit.py
~~~
