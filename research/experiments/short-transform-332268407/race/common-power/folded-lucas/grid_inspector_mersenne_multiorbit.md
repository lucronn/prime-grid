# One dual walk for a group of exact Mersenne prime bits

The 2,328,329 exponents in the [group search](grid_inspector_mersenne_packet.md)
can all use **the same dual vectors**, with a different prefix length
at each exponent. The arithmetic below also strengthens the original
[three-block walk](grid_inspector_mersenne_orbit.md) by three binary
digits and a modulo-three test, folds the last two sign choices into
one vector generation, and computes primitivity at the split.

For the eleven odd exponents 41 through 61, a shared pass took
**0.412 CPU seconds**, versus 1.236 for eleven separate runs of the
same improved calculation. All 2,048 subset answers agreed with
independent primality tests. At the full group size the method would
still generate \(2^{149999980}\) vectors. This remains exponentially
expensive. [Replay](grid_inspector_mersenne_multiorbit.py)

## Sharing the suffix

Let \(P\) be the largest odd exponent, \(W=(P-3)/2\), \(n=W+4\).
Choose
\[
 \alpha=\lfloor n/3\rfloor-1,\quad
 \beta=\lfloor(n+1)/3\rfloor,\quad
 \gamma=\lfloor(n+2)/3\rfloor-3 .
\]
They sum to W. Assume \(\beta\ge2,\gamma\ge1\).
For each requested \(p=P-2d\) with \(0\le d\le\alpha\),
take \(\alpha-d\) forward signs from \((2,-3,1)\). Use the
same \(\beta\)-bit dual seeds and \(\gamma\)-sign blocks for all p.
The pairing of a prefix \((x,y,z)\) and a dual vector \((u,v,w)\) is
\[
                       \xi=xu+yv+3zw .
\]
The [sphere bijection](grid_inspector_mersenne_sphere.md) at that
height counts all positive solutions of \(t^2+6v_0^2=2^p-1\)
precisely at \(\xi=1\).

A dual move sends \((u,v,w)\) to \((\epsilon(v+3w),2u,v-w)\).
In each final pair of blocks generate only the positive case.
The other changes the sign of u alone. The number of vectors
generated is \(2^{\beta+\gamma-1}\) over the whole group. The two
signed index entries per vector are still needed. The number of
prefix probes is
\[
             2^{\alpha+\gamma}\sum_{p}2^{-(P-p)/2}
                         < 2^{\alpha+\gamma+1}.
\]
The shortest prefix at \(P=449999947\) and \(p=332237683\)
has 16,118,859 signs. The common lengths are
\((74{,}999{,}991,74{,}999{,}992,74{,}999{,}989)\).
All the group outputs fit in a bit vector after the exact hits
are processed. Every adaptive subset XOR then uses that vector.
The displayed counts describe an algorithm, with the prize-size
vector still unevaluated.

## Three more bits from one probe

Use \(r=2^{\gamma+4}\). For one signed block let \(U=u/w,V=v/w\)
modulo r, and \(U_0,V_0\) the ratios at a reference seed in
that block. The common-direction argument gives
\[
              2^{\gamma+2}\mid U-U_0,\qquad
              2^{\gamma+1}\mid V-V_0 .
\]
Indeed the ratio update is
\((\epsilon(V+3)/(V-1),\,2U/(V-1))\).
The input has V equal to two modulo four and U odd. After the
first common sign, the first differences have valuation at least
four and the second at least two. Every additional move raises
the common minimum by one, gaining an extra bit for the first ratio.

The query at a prefix uses
\[
           K=(x-2)U_0+(y-1)V_0+3z\bmod r .
\]
For a signed vector first form \(B=w^{-1}-2U-V\bmod r\).
The condition \(\xi=1\bmod r\) is equivalent to
\[
       B=K+(y-1)(V-V_0)\bmod r,
\]
because \(x=2\bmod8\). Write \(y=1+4b,\ z=1+4c\). The prefix
norm is divisible by 16, forcing \(b+c=1\bmod2\).
As V is even, \(K=3z\bmod8\). Hence whenever the desired equality
holds, \(B=3\bmod8\) exactly when b is odd. File the vector at
\[
                   B-4[B=3\bmod8](V-V_0)\bmod r .
\]
Equality of this key and K is sufficient as well, since the
correction preserves B modulo eight. The terms omitted from
\(y-1\) are divisible by eight and multiply \(V-V_0\).

Independently, exactly one of x,y is nonzero modulo three,
since \(x^2+y^2+3z^2\) is one modulo three. When x is nonzero
require \(u=x\bmod3\), otherwise require \(v=y\bmod3\).
Use two indexes with these respective secondary keys, selecting
one per prefix. Thus the retrieved pairs are exactly those with
\(\xi=1\bmod 3r\). The original test required only
\(\xi=1\bmod 2^{\gamma+1}\). Among the admissible positions
\(3\nmid\xi\), the new congruence keeps one of sixteen classes
over the old one. Actual walk multiplicities vary by position.

## Primitivity without replaying a hit

On an exact hit, retain it precisely when
\[
      \gcd(yw-zv,\ zu-xw,\ xv-yu)=1.
\]
To see this, let A be the forward matrix of the dual suffix
of length j and \(Q_0=(\delta,-1,0)\) its terminal readout.
The signed dual vector is \(4^j A^{-1}Q_0\), since the forward
moves multiply the quadratic norm by four. Each move has
determinant of absolute value eight. At every odd prime, linear
dependence of the prefix and the dual vector is equivalent to
linear dependence of the final point \((X,Y,Z)\) and \(Q_0\).
Their cross product is \((Z,\delta Z,-X-\delta Y)\), giving
the common primes of \(v_0=|Z|\) and \(t=|\delta X+Y|\).
The first component at the split is odd. This proves the test.

For these Mersenne norms the parity of the **primitive** count
equals the exact prime indicator. In \(\mathbf Z[\sqrt{-6}]\)
every ideal class has square one. The imaginary quadratic
Minkowski bound \(2\sqrt{24}/\pi<4\) gives a representative of
norm one, two or three, and two and three ramify. Neither divides
\(M=2^p-1\) for odd p. A primitive element of norm M must allocate
each prime power entirely to one of two split conjugate ideals.
An inert factor or the use of both sides at a split factor would
force a common coordinate divisor.

If one such allocation is principal, reversing any choice leaves
its class unchanged, since the two conjugate classes are inverses.
The units are just the signs. Conjugation pairs the allocations,
so the positive primitive count is either zero or
\(2^{\omega(M)-1}\). When M is prime there is exactly one
representation by the sphere parity identity and the ideal bound
\(\tau(M)/2\), and it is primitive. Higher prime powers are
impossible. An even power cannot be seven modulo eight, and for
odd \(e>1\) the odd integer \((a^e+1)/(a+1)>1\) would divide
\(2^p\) if \(M=a^e\). Hence the primitive parity suffices.

## Checks and limits

Ten overlapping groups with largest exponents 19 through 37
covered 517,024 unfiltered walk outputs. The original congruence
at the same block lengths kept 74,544 and the new one kept 4,898.
Of 112 exact hits, 100 were primitive. The replay compared the
filtered count, full count and primitive count separately to
a forward walk at every height.

| Odd exponents 41–61 | Generated vectors | Prefix probes | Exact dot products | CPU seconds |
|---|---:|---:|---:|---:|
| Eleven individual runs | 868,352 | 694,272 | 608,127 | 1.236 |
| One shared pass | 262,144 | 524,032 | 524,038 | 0.412 |

Individual runs optimize the split at each exponent. The shared
pass uses the maximum exponent to choose all splits. The numbers
of exact and primitive hits agreed separately at every exponent.
The shared pass found 32 primitive hits at 45, two at 49, sixteen
at 51, eight at 57, one at 61 and zero elsewhere. Primality checks
used trial division of the exponents followed by Lucas–Lehmer.

The [original upper bound](grid_inspector_mersenne_orbit.md#bounding-all-retrieved-pairs)
on the retrieved pairs applies at every height with the common
upper size \(X=2^{W-\gamma+2}\), since the refined filter is a
subset of the original one. There are at most P heights. Thus
the whole calculation still takes
\(2^{P/3}\operatorname{poly}(P)\) bit operations and
\(2^{P/6}\operatorname{poly}(P)\) space. For sparse groups the
separate costs already grow geometrically toward the largest
exponent. The savings at consecutive small heights do not predict
a comparable speedup on the actual packet.

~~~sh
rtk proxy nice -n 19 python3 -B -u grid_inspector_mersenne_multiorbit.py
~~~
