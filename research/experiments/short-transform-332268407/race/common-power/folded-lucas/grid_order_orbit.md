# Isolating the full-order traces

At \(D=332192839\) the [class-order restriction](grid_sphere_order.md)
lets us calculate a new parity table without visiting the full sphere.
Modulo 8,192 there are **1,027 classes containing an odd number of
hits with order exactly \(D\)**. They include \(z=1\) and \(4097\)
modulo 8,192. Each supplies a distinct prime \(p>2^{53}\) for which
the ideal class of a prime over two has order \(D\) in
\(\mathbf Q(\sqrt{-p})\).

On the [actual target progression](grid_translate_family.md),
consider shifts of the center from 1 to \(1+8192s\). At least
**1,024** shifts give unequal answers to the two initial queries,
including all orders. Neither reflection nor any global affine or
odd-power symmetry exchanging the two original positions can preserve
their parity table. The unshifted answer pair remains unknown.

[Replay](grid_order_orbit.py)

## Norm lifts and inversion

For positive odd \(d\mid D\), call \(x\) a hit when
\[
 x=1\bmod4,\qquad 2^{d+2}-x^2=p y^2>0,\qquad
             p=7\bmod24\ \text{prime},\quad v_p(y)\ \text{even}.
\]
This is the [divisor parity](grid_translate_family.md) counted by
the [sphere tree](grid_sphere_tree.md). Write \(H_d\) for all hits
and \(P_d\) for those whose prime over two has order exactly \(d\).
View sets as binary indicator sums, so coincident terms add modulo two.
Take \(V_0=2,\ V_1=x,\ V_{i+1}=xV_i-2^d V_{i-1}\).
For \(d\mid n\mid D\) define \(L_{d,n}(x)\) to be \(V_{n/d}\)
with sign chosen to give 1 modulo four. This is the trace of the
corresponding power of \(\beta=(x+y\sqrt{-p})/2\), up to sign.

Each hit lies above a unique prime and each prime occurs at most
once per degree. Indeed \(\beta\) has norm \(2^d\), and the odd
coordinates exclude divisibility by two. Its ideal is the \(d\)-th
power of one of the two primes over two. Conjugation and the units
\(\pm1\) account for the only choices of generator of these powers.
The primitive exponent is the order of this ideal class. Conversely,
at the primitive exponent \(a\), a generator of that prime power
has odd coordinates by the [same norm argument](grid_sphere_order.md).
Taking its \(d/a\)-th power recovers the hit up to conjugation and sign.

To check that parity is preserved in both directions, write \(k=n/d\)
and \(y'\) for the new second coordinate before changing signs.
The binomial theorem gives
\[
       2^{k-1} y'/y\equiv k x^{k-1}\pmod p.
\]
Here \(p\nmid x\) and none of the prime factors \(11,2389,12641\)
of \(D\) is 7 modulo 24. Thus \(v_p(y')=v_p(y)\).
Signs are immaterial because the lift is always reoriented.
The maps compose by powering, and therefore
\[
 H_n=\bigoplus_{d\mid n} L_{d,n} P_d,\qquad
 P_D=\bigoplus_{d\mid D} L_{d,D} H_d .
\]
The second formula uses Möbius inversion and squarefreeness of \(D\).
Both formulas survive projection modulo \(2^h\), \(h\ge2\), because
each lift is a polynomial followed by a sign choice determined modulo four.

## The computation at \(D\)

For \(m=(d-1)/2\) the [sphere moment theorem](grid_sphere_sections.md)
states that the series
\[
           S_m(X)=\sum_{x\in H_d}(1+X)^{(x-1)/4}
\]
starts at degree \(m\). The projected parity table of \(H_d\)
modulo \(2^h\) thus vanishes if \(m\ge 2^{h-2}\). Every lift of that
zero table still vanishes. For \(h=13\), the only remaining divisors
of \(D\) are \(1,11,2389\).

* At degree 1 the single hit is \(x=1,\ p=7\).
* At degree 11 direct factorization gives 14 hits, including
  \(x=1,\ p=8191\).
* At degree 2,389 the tree depth is 1,194. A transfer on residues
  of \((x-1)/4\bmod2048\) gives 1,024 odd bins. Their two halves
  coincide, as expected from vanishing at precision \(h=12\).

Lifting and combining the three tables gives the following counts of
odd classes at precision 13.

| \(v_2(z-1)\) | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 | \(\ge13\) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Classes | 525 | 256 | 120 | 56 | 29 | 24 | 8 | 4 | 2 | 1 | 1 | 1 |

Distinct classes require distinct primes by the uniqueness above.
The [class-number estimate](grid_sphere_order.md) gives \(p>2^{53}\)
whenever the order is \(D\). The SHA-256 of the 2,048 binary entries,
in increasing order of \((z-1)/4\) and packed low bit first, is

~~~text
9780ebf78bdc1a717ddaee263201be25170d02f212964555651d62c2f64bda5d
~~~

### No global symmetry of the full-order table

Project \(P_D\) modulo 64. Its support in two different coordinates
modulo 16 is
\[
 \begin{aligned}
  C=(z-1)/4 &: \{5,10,13,14,15\},\\
  v=\log_5 z &: \{3,5,10,13,14\}.
 \end{aligned}
\]
The second coordinate uses that 5 generates \(1+4\mathbf Z\)
modulo \(2^h\), by \(v_2(5^{2^j}-1)=j+2\).
The replay checks all 128 odd affine maps modulo 16 in each coordinate.
Only the identity preserves either set.

For \(h>6\), an affine symmetry on either coordinate must therefore
reduce to the identity modulo 16. At the first precision \(2^{k+1}\)
where it differs, its action is \(u\mapsto u+2^k(Au+B)\) with
\(A,B\) not both even. This swaps the two lifts of every residue
of at least one parity. Projection modulo \(2^k\) would give zero
throughout that parity, contradicting the displayed supports.
Hence the stabilizer stays trivial at every finer precision, both for
affine coordinate changes and for \(z\mapsto a z^j\) with odd \(j\)
and \(a=1\bmod4\).

## The slice containing both target cells

Set \(r=166096393,\ h=r+2,\ M=2^{h-13}=2^{166096382}\).
Take \(z=1+8192t\) with \(t\) reduced modulo \(M\).
Let \(F(T)=\sum_t f_t T^t\) collect all hit parities from \(H_D\)
on this slice, and \(G\) the corresponding table for \(P_D\).
Work modulo \(T^M-1=(1+T)^M\).
The two original probes are at \(t=M/4,3M/4\).
Their entries agree in \(F,G\) by the [full-order proof](grid_sphere_order.md).
Elsewhere the tables can differ.

The computed class \(z=1\bmod8192\) gives \(G(1)=1\).
Thus \(G\) is a unit, so its \(M\) translations form a binary basis.
For the complete table the exact order at \(T=1\) is
\[
                          \operatorname{ord}_{X=0} F(1+X)=81101.
\]
Indeed, with \(m=(D-1)/2=166096419\),
\[
 [X^i]F(1+X)=\sum_{j=0}^{2047}[X^{2048i+j}]S_m(X).
\]
Summing over all low eleven bits tests that these bits of
\(C=(z-1)/4\) are zero. Each set low bit would double the number
of contributing submasks. The remaining high-bit test is exactly
the binomial moment in \(t=C/2048\).
As \(m=2048\cdot81101+1571\), only the first 477 coefficients of
\(S_m/X^m\) are needed for the first possible nonzero block.
The [period theorem](grid_sphere_sections.md) at precision 512
reduces the depth to 547. Exactly 223 of those 477 coefficients are
one. Consequently the translations of \(F\) have rank \(M-81101\):
they span the ideal generated by \((1+T)^{81101}\).

### Opposite positions and reflections

Changing the center to \(1+8192s\) gives the two parities
\(f_{s+M/4}, f_{s+3M/4}\). Their XOR, indexed by \(s\bmod M/2\),
comes from reducing \(F\) modulo \(T^{M/2}-1\) and shifting.
Both operations preserve its leading order \(k=81101<M/2\).
The set bits of \(k\) are
\[
               0,2,3,6,7,10,11,12,13,16 .
\]
For every assignment of these ten bits of \(s\), the number of
unequal pairs is odd. The indicator of that assignment is the
product of the specified bit or its complement for each position.
In its expansion the full monomial has moment one and every proper
submask has moment zero. This yields the 1,024 distinct shifts.
This count concerns representation parity of shifted families.
The Lucas proof for the original center relies on its specific offset.

For a putative symmetry \(t\mapsto at+b\) with \(a\) odd and \(b\)
even, the transformed polynomial is \(T^b F(T^a)\). A nonzero
translation changes \(F\) first at degree \(k+2^{v_2(b)}\) in \(X=T+1\).
For \(a\ne1\bmod M\), put \(u=2^{v_2(a-1)}\). Then
\((1+X)^a+1=X+X^u+\cdots\), so \(F(T^a)+F(T)\) starts at
\(k+u-1\) since \(k\) is odd. The increments are respectively
even and odd, and both orders are below \(M\). Thus the changes
cannot cancel. In particular reflection about zero first differs
at degree 81,102.

The same conclusion holds in \(v=\log_{1+8192} z\bmod M\).
This coordinate change preserves 2-adic distances, hence each
new bit equals the old bit plus a Boolean function of lower bits.
A bit monomial of index \(i\) becomes itself plus terms of indices
less than \(i\), by considering the highest replaced bit.
The first nonzero moment is preserved. Both target positions are
even in either coordinate, so every affine exchange of them has
even translation. This rules out a global exchange by affine
translations or odd powers on the slice. It leaves open accidental
equality of a particular pair.

## Checks

The [single-thread replay](grid_order_orbit.py) tested norm lifting
on 35 smaller pairs, identified 3,259 primitive hits by first
occurrence, and verified 84 projected inversion tables. It also
checked 125 smaller raw reflection and opposite-pair calculations.
One residue transfer supplied both required depths. The replay
took 4.49 seconds elapsed.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_order_orbit.py
~~~
