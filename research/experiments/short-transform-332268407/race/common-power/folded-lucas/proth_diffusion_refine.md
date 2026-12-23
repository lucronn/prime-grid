# What a finer dyadic split can distinguish

At the prize exponent, the finest dyadic split compatible with
\(29\cdot2^k<M/2^k\) rules out the pure diagonal descendants of
all six diagonals in the ordinary and dual masks. A different pair
of descendants reproduces each missing response. Both alternative
bands have actual digit paths at the prize exponent. Their complete
parities remain open. [Replay](proth_diffusion_refine.py)

## A formal obstruction

Write \(M=2^{m-4}\), \(Q=2^k\), \(R=M/Q\). The raw label
\(a^2+29\cdot2^m\) appears at height \(29Q\) for the new exponent
\(m-k\). The [two response polynomials](proth_diffusion_lowgap.md)
for a pair \(d,e\) are \(T^e V^{d-e}\), where \(V=L,1+L\) and
\(V^2+V=T\). Substituting \(T=\Delta\) commutes with squaring.

At a single halving, disjointness at the old highest low bit gives
\[
 B^M_{d,e}=B^{M/2}_{2d,2e}+B^{M/2}_{2d-1,2e}
                       +B^{M/2}_{2d,2e-1}.
\]
Invalid indices denote zero. The omitted odd-odd child fails
disjointness in that bit. The pure child \(2d,2e\) gives the
square of either response. Iterated pure children are invisible
to every height outside the multiples of \(Q\).

Every pair left open by the [prefix rule](proth_diffusion_prefix.md)
has a pure child left open by that rule. Gaps zero and one go to
zero and two, with \(2d\ge4\) for the latter. An open interior
range \(c,r\) scales to \(2c,2r\). Terminal gap \(2c\) scales
to terminal gap \(4c\). For terminal gap \(2c-1\) with \(c\ge2\),
the new range \(2c,1\) works since \(2e\ge 2c+4\).
Thus any perturbation on formal open columns of the two rows
can be lifted to finer columns while leaving every additional
raw height unchanged. This argument uses the prefix rule alone.

## The actual upper digits exclude the pure diagonals

Now \(m=332192807\), \(k=166096399\),
\(R=2^{166096404}\), \(R^2=32M\). For a diagonal \(d=e\) put
\(D=Qd\) and consider a descendant \((D,D-j)\) with \(j=0,1,2\).
The low residues force
\[
 x<(j+1)R/2,\qquad
 (dM-R)/4<A<(dM+3R/2)/4 .
\]
Split the [upper digits](proth_diffusion_bands.md) at
\(2^i=F=R/16\). Let the digits at positions \(i,i+1,\ldots\)
have binary weight \(b\) and radix-four weight \(a\) after
reindexing. They satisfy the same subset tests and \(a\le2d\),
since \(dM/4=2dF^2\). Each lower digit contributes at most
\(F/2\) times its binary weight to \(A\). Hence
\[
 x/F\ \ge b+2(A/F^2-a)> b+2(2d-a)-128/R .
\]
The replay enumerates every allowed upper block through \(a=58\).
The minima of \(b+2(2d-a)\) are as follows.

| \(d\) | 5 | 21 | 23 | 25 | 27 | 29 |
|---|---:|---:|---:|---:|---:|---:|
| Minimum | 9 | 21 | 25 | 15 | 17 | 21 |

All exceed eight, ruling out the pure children. At \(d=23\)
even \(j=2\) fails since \(x/F<24\).

## A mixed replacement that survives the path test

For either choice of \(V\), \(V^4+V^8=T^4\). The two columns
\((D,D-4)\) and \((D+4,D-4)\) therefore give \(T^D\) in total.
At the first two coarsenings the shift four reduces to two and
then one. At the third, the odd-odd term disappears, and the
first term projects to the pure diagonal.

Let \(S=\sqrt R\). Use one block starting at binary place \(R/128\)
with weights \((u,128d)\), and a second starting at \(S/16\)
with weights \((v,a)\). The replay lists the two triples
\((u,v,a)\) per diagonal in its BLOCKS table. Each block separately
has odd multiplicity in its upper polynomial. The blocks occupy
disjoint digit and bit positions, since all local weights are below
4096 and the separation is over 83 million positions. The lower
subset tests cannot see any changed bit from the upper block,
and the intervening zero digits satisfy their own tests.
Consequently these choices produce legal paths with
\[
 x=uR/128+vS/16,\qquad A=dR^2/128+aR/256.
\]
For side \(i=0,1\), the high coefficients of the residues in
units \(R/128\) are \(512i+u-2a,-512+3u-2a\).
The lower coefficients in units \(S/16\) are
\(v-\operatorname{lowbit}(v),3v-\operatorname{lowbit}(v)\).
The replay checks both disjointness conditions, the power-of-four
test and the bounds for all twelve paths. Other decompositions at
these same weights can affect the parities.

The independent response check passed 504 scaled columns.
The M4 replay used 0.0542 internal CPU seconds, 0.34 elapsed seconds
and 34,865,152 bytes peak resident memory, with no GPU or Colab use.
Exploratory enumeration was separate.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_refine.py
~~~
