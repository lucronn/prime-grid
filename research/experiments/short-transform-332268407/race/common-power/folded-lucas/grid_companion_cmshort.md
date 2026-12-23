# One residue per edge for all positive companions

The [positive companion proof](grid_proth_companions.md) can use the
same quadratic recurrence for all 16 offsets. The odd exponents now use
one base-ring residue per edge. A direct path checks each further step
with one square and one product. A second version removes every other
edge. A third sends the first edge and regenerates the rest.

| Proof data for one candidate | Even \(a\) | Odd \(a\) | Work after initialization |
|---|---:|---:|---|
| Original CM vertices | 3.45 PB | 6.90 PB | Level-two modular equations |
| Explicit square roots | 3.45 PB | 3.45 PB | Two modular products per step |
| Alternate edges | 1.72 PB | 1.72 PB | One eliminated equation and a unit check per two steps |
| Initial edge | 41.5 MB plus a nonresidue | 41.5 MB | One long modular power per step |

These are fixed-width storage estimates, with decimal units.
Regeneration uses about \(2.76\cdot10^{16}\) modular squarings by
ordinary binary powering. Supplying the explicit path keeps proof
checking much cheaper than generating the path. Fast generation at
the prize size remains unresolved.

[Verification and scaled replay](grid_companion_cmshort.py)

## Initial edge

For \(N=50331647\) let \(L\) be the lcm of positive integers through
\(N\) coprime to six. For each offset label \(A=d r^2\le N\)
with \(A\equiv5\bmod6\) and \(d\) squarefree, put
\(T=2^{93482100}L/(dr)\). The hypotheses are
\(q=DT^2+3^a\) with \(1\le a\le16\), \(D=2d\ge10\) squarefree,
\(d\equiv5\bmod6\), \(3\nmid T\), \(2^k\mid T\), and \(D4^k>\sqrt q\).
Here \(k=83048209\) works for every label. Set
\[
 (C,b,G)=
 \begin{cases}
 (16,0,D)&a\text{ even},\\
 (4,54,3D)&a\text{ odd}.
 \end{cases}
 \qquad F(u)=\frac{(u+C)^3}{u}-b,\qquad u^*=C^3/u .
\]
An edge \(u\) goes from \(F(u)\) to \(F(u^*)=(u+C^2)^3/u^2-b\).
The vertex polynomial \(A_z(X)\) is \(X-z\) for even exponents.
For odd exponents it describes the unordered horizontal 3-isogeny
from the preceding proof,
\[
 A_z(X)=X^2-(z^3+36z^2-1916z-50976)X+(z+54)(z+246)^3.
\]
Require the initial edge \(r_1\) to be a unit, and check
\(A_{F(r_1)}\mid H_0\) and \(A_{F(r_1^*)}\mid H_1\) modulo \(q\),
where \(H_i\) has discriminant \(-4G4^i\). For odd exponents check
that the two quadratic discriminants are units. The replay uses
polynomial remainders for these checks.

## The two-product recurrence

For successive edge parameters \(r,s\), require
\[
                  r(s^2+3Cs-r)+C^3s=0.                         \tag{1}
\]
Indeed \(F(s)=F(r^*)\) factors into the reverse edge \(s=r^*\)
and (1). At any prime divisor of \(q\), a nonzero \(r\) forces
\(s\ne0\). Equivalently set \(h=C/2\) and use
\[
             v^2=r+h^2,\qquad s=(v-h)^2/(v+h).                 \tag{2}
\]
The two signs give the two forward edges, as the discriminant of
(1) as a quadratic in \(s\) factors as
\((r+C^2)^2(4r+C^2)\). For explicit proof data
supply \(r_1,v_1,\ldots,v_{k-1}\). Check the first square and then
\[
          (v_i+h)(v_{i+1}^2-h^2)=v_i^2-Cv_i+h^2 .
\]
All \(v_i\pm h\) are units by induction from \(r_1\). Reusing the
preceding square gives one new square and one product per check.
The final edge is implicit in (2).

### Why each step goes down one level

The exact polynomial identity behind the recurrence is
\[
 \prod_{u:\ F(u)=z} A_{F(u^*)}(Y)
   =\prod_{j:\ A_z(j)=0}\Phi_2(j,Y).
\]
The replay verifies both identities symbolically over the integers by
resultants. Multiply each left factor by \(u^2\) for even exponents
or \(u^8\) for odd exponents to remove denominators. Their products
give \(C^6\) and \(C^{24}\) respectively. Both constants are units at
every prime divisor under consideration.

Reduce at a prime divisor \(p\). The ordinary reduction and class group
hypotheses in the [original proof](grid_proth_companions.md) apply.
In particular \(p>3\), \(p\) splits, and the orders at the starting
vertices have exact conductors 1 and 2. For the odd case both roots
of every new quadratic are 2-neighbors by the identity. Their
3-isogeny preserves the conductor at 2, and both orders are maximal
at 3. They therefore form a horizontal pair with distinct endpoints.

At positive level there is one ascending edge and two descending
edges from each invariant. The two children are distinct since
each has a unique ascending kernel and the ordinary curves have
only the automorphisms \(\pm1\). In the odd case the horizontal
3-isogeny pairs children of the first invariant with children of
its partner. This follows by transporting each order-two kernel
across the 3-isogeny. Each child has one parent, so the paired
children give two distinct vertices. The ascending neighbors form
the third vertex. Thus all three choices of \(u\) above the current
vertex have distinct targets. The reversed edge is the unique ascent,
so (1) always descends.

At depth \(k\) the even endpoint is rational and the odd pair is
Frobenius-stable. The original norm argument gives \(p>D4^k\) in
either case and proves primality. Conversely, for prime \(q\) the
class of Frobenius fixes each vertex through level \(k\), pairing
the two invariants by the ramified 3-ideal in the odd case. At level
zero, the two descending targets are distinct by the same unique-parent
argument. Each downward edge therefore has a unique parameter over
its rational source and target, making the parameter rational as well.
Every forward choice continues until depth \(k\).

## Keeping alternate edges

Given three consecutive edges \(r,s,t\), eliminate the middle one
by adding the first equation (1) to \(r\) times the second. Set
\[
 U=r(r-C^3t),\qquad V=3Cr+C^3+r(t^2+3Ct).
\]
Check that \(V\) is a unit and
\[
 U^2-(t^2+3Ct)UV-C^3tV^2=0.
\]
Then \(s=U/V\) satisfies both equations. In a valid prime path,
\(V=0\) would force \(U=0\), making both choices of \(s\) lead to
the same \(t\). This contradicts unique ascent. For odd \(k\) this
leaves \((k+1)/2=41524105\) residues. The odd-exponent storage is
one quarter of the original two-coordinate path.

## Regenerating all edges from the first

Write \(q-1=2^e m\) with \(m\) odd. The common \(T\) is divisible by
\(2^{93482100}\), hence \(e=v_2(3^a-1)\). Odd \(a\) gives \(e=1\),
and even \(a\) gives \(e=2+v_2(a)\le6\). For even \(a\) provide a
quadratic nonresidue \(b_0\) and put \(w=b_0^m\bmod q\). For odd
\(a\) put \(w=-1\). Check \(w^{2^{e-1}}=-1\). The construction forces
every positive integer through \(N\) to be a quadratic residue in
the even prime case by reciprocity. A search for the hint can start
above \(N\). It occupies at most one additional full-width residue.

To extract a square root of \(P/Q\), compute
\(u=(PQ)^{(m-1)/2}\). Find \(0\le i<2^{e-1}\) with
\(PQu^2=w^{-2i}\) from a table of at most 32 entries. Then
\(v=Puw^i\) satisfies \(Qv^2=P\), checked explicitly. For a prime
every required radicand is a nonzero square, so the table always
contains the entry. Start with \(P=r_1+h^2,\ Q=1\). For the next
step take \(Q=v+h\) and \(P=(v-h)^2+h^2Q\). This removes inversions
from the loop. A failed check rejects the witness.

## Scaled checks

The controls used \(D=10\) at depths 2 through 6 and \(D=58\) at
depth 4, with \(T=2^k b\) for \(b=1,5,7,11\), retaining
\(q<(D4^k)^2\). All 16 exponents occurred. FLINT independently
checked primality. Every generated endpoint was checked against
its full class polynomial at the corresponding depth. For a
composite the replay enumerated every possible initial edge and
forward branch modulo its smallest prime divisor.

| Parity | Prime paths | Composite rejections | Composites with initial edges | Vertices checked | Two-step checks |
|---|---:|---:|---:|---:|---:|
| Even | 46 | 113 | 7 | 194 | 102 |
| Odd | 48 | 118 | 13 | 193 | 97 |

For 643 and 16,729 the replay also tried every possible two-step
target. The eliminated equation accepted exactly the four targets
of explicit branching in each case. The single-thread run took
0.41 internal CPU seconds and 0.51 seconds elapsed, with 60,260,352
bytes peak resident memory.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_companion_cmshort.py
~~~
