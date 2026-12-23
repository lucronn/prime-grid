# Removing the square orientation at every slope by a midpoint shear

Take \(h\ge7,\ P=2^{h+1}\). For the positive solutions of
\[
                 i^2+mv=4^h,\qquad v>4m
\]
record the XOR of the eight absolute-residue bits of \(v-4m\bmod32\)
at each folded slope \(a\equiv\pm2i/v\bmod P\), using odd \(v\).
Bit zero is the [strict square count](proth_diffusion_fareyshort.md).
Every nonhorizontal slope belongs to a pair for which the
[nonlocal modular symbol](proth_diffusion_fareysymbol.md) cancels
on **all eight bits**. Each pair takes one midpoint lattice
reduction, at most two trace tests per endpoint and residue lookups.
This includes both parities of the shortest column and absorbs
the moving interval at second coefficient zero.
[Replay](proth_diffusion_fareyshear.py)

At the target there are \(P/8-\sqrt P/4=
2^{83\,048\,199}-2^{41\,524\,099}\) such pairs. Summing them
collectively remains open.

## The involution and the exceptional slopes

Put \(g=\gcd(a,P)\), \(W=P/g\). For \(W\ge4\) represent the
folded slope by \(z\equiv\pm(a/g)^{-1}\bmod W\) with
\(z\equiv1\bmod4\). Its lattice has columns of the form
\[
                     (b,gw),\qquad b\equiv zw\bmod W .
\]
The shear \((b,gw)\mapsto(b+2w,gw)\) gives \(z+2\), whose
chosen sign is \(-z-2\bmod W\). This is an involution. Since
\(\nu_2(2(z+1))=2\), there are no fixed points for \(W\ge8\).
The three fixed folded slopes at \(W=1,2,4\) are \(0,P/2,P/4\).

All \(g^2\ge P\), including these fixed cases, contribute zero.
Indeed \(i<2^h\) and odd \(v\) imply \(g=2^{1+\nu_2(i)}\)
for a solution and \(m\ge g^2/4\). Then \(4m^2<4^h\) forces
\(g^2<P\). These excluded lattices have horizontal shortest
vector \((W,0)\) since every other direction has length at least
\(g\ge W\). For \(g^2<P\), the shortest squared norm is at most
\(2P/\sqrt3\) by [two-dimensional reduction](proth_diffusion_fareyouter.md),
whereas \(W^2\ge2P\). Thus the complementary cases are exactly
the nonhorizontal ones. They have \(W\ge32\) and \(g\ge2\).

## One short column for both endpoints

Reduce the midpoint lattice
\[
            (b,gw),\qquad b\equiv(z+1)w\bmod W .
\]
Its index is \(P\). Choose a shortest vector and complete to a
basis with columns \(\beta=(b,gw),\ \gamma=(c,gf)\), ordered
so that \(w\) is odd and \(f\) is even. In fact
\(|bf-cw|=W\) and \(\gcd(w,f)=1\) since the vertical projection
is \(g\mathbb Z\). If the shortest column has odd vertical index,
make it \(\beta\) and adjust the complement by one copy if needed.
Otherwise make it \(\gamma\).

For signs \(\epsilon=\pm1\) replace \(b,c\) by
\(b+\epsilon w,c+\epsilon f\), giving the two endpoint lattices.
The first coordinates of the endpoint columns are now odd and even
respectively. The squared operator norm of the transformation is
\[
 1+\frac1{2g^2}+\frac1g\sqrt{1+\frac1{4g^2}}
       \ \le\ \frac{9+\sqrt{17}}8 .
\]
Thus the image of the chosen shortest column at **each** endpoint
has squared length at most
\((9+\sqrt{17})P/(4\sqrt3)<2P\). This bound only needs the
midpoint vector to be shortest.

At an endpoint write \(D=\|\beta\|^2,\ T=\beta\cdot\gamma,\
E=\|\gamma\|^2\) for the transported columns. If the short column
was \(\beta\), subtract an even multiple \(n\) of \(\beta\)
from \(\gamma\) so that \(|T|\le D\). Use the updated \(E,T\)
and \(f'=f-nw\); otherwise take \(n=0\). The two endpoints
can choose different multiples. In each case set
\[
            q=T/D\bmod32=f'/w\bmod32.
\]
Indeed \(wT-f'D\) is \(\pm W\) times the first coordinate of
\(\beta\). In particular \(q\) is even.

## The pair formula

Write \(b(r)\) for the one-hot mask of the absolute odd residue
of \(r\bmod32\), and \(R_D\) for multiplication of the labels
by \(D\) up to sign. Set \(\chi(w)=[w\equiv\pm3\bmod8]\).
For each endpoint first compute \(B\) as follows.

* If the short column is \(\beta\), take
  \[
  B=[D<E]\,b(D-E)\ \oplus\
         [2|T|>D]\,b(D-2|T|).
  \]
* If the short column is \(\gamma\), try just
  \(s=\lfloor-T/E\rfloor,\lfloor-T/E\rfloor+1\).
  For each negative \(\rho=D+2sT+(s^2-1)E\), XOR \(b(\rho)\)
  into \(B\), starting at zero.

Let \(O(q)\) be given by the following hexadecimal masks.

| \(q\bmod16\) | 0 | 2 | 4 | 6 | 8 | 10 | 12 | 14 |
|---|---|---|---|---|---|---|---|---|
| \(O(q)\) | 00 | 00 | 8e | 3c | ff | 3c | 8e | 00 |

The combined square mask of the two slopes is
\[
 \boxed{\displaystyle
     \bigoplus_{\epsilon=\pm1}
     \big(B_\epsilon\ \oplus\
       R_{D_\epsilon}(O(q_\epsilon)\oplus\chi(w)\mathtt{3c})\big).}
\]

To verify the trace tests, use the
[ambient matrix correspondence](proth_diffusion_fareydual.md) at
\(k=0,\ p=1\). In the initial orientation count integral rows
\(A>0\) odd, \(AC=s^2-1\), with negative trace
\(\rho=AD+2sT+CE\). The two identities
\[
 CD\rho=(CT+sD)^2+C^2P^2-D^2,\qquad
 AE\rho=(AT+sE)^2+A^2P^2-E^2
\]
follow from \(DE-T^2=P^2\).

For \(\beta\) short, \(D<2P\). A positive \(C\) would have
to be one and satisfy \(|T+sD|<D\). Since \(A=s^2-1\) is
positive odd, \(s\) is even with \(|s|\ge2\), impossible by
\(|T|\le D\). Negative \(C\) forces \(A=1,C=-1,s=0\).
Zero \(C\) gives \(s=\pm1\) and \(AD<2|T|\le2D\), so only
\(A=1\) with the opposing sign of \(s\) can contribute.
For \(\gamma\) short, \(E<2P\) forces \(A=1\) by the second
identity. The requirement \(|T+sE|<E\) leaves the two stated
integers. This proves the two formulas for \(B\).

To switch to the strict orientation, normalize by the Gram shear
of parameter \(q\). The initial column becomes \((1,-q)\), whose
square orientation mask is \(O(q)\) by the original Farey rule.
The primitive second row becomes \((w,f'-qw)\). Its second entry
is divisible by 32, and is congruent modulo \(32w\) to \(f-q_0w\)
at both endpoints, where \(q_0=f/w\bmod32\) uses the original
midpoint indices. This follows from \(q=q_0-n\bmod32\).
The period in the second entry is \(16|w|\). Hence the two
normalized target masks coincide. By equation (3) of the
[level 16 calculation](proth_diffusion_fareysymbol.md) they equal
\[
                 \chi(w)\mathtt{3c}\ \oplus\ \lambda\mathtt{ff}
\]
with a common bit \(\lambda\). Multiplication of the labels by
either odd \(D\) preserves the all-ones mask. The two unknown
terms therefore cancel exactly after rescaling, as claimed.

## Smaller lattices indexing the same pairs

Put \(m=(z+1)/2\), an odd unit modulo \(W/2\) up to sign.
Dividing the midpoint by two gives columns
\[
             (x',y')=(m v+(W/2)n,\ (g/2)v)
\]
at index \(P/4\). For \(g\ge4\) these give exactly the folded
nonhorizontal even slopes \((g/2)m^{-1}\bmod P/4\), since
\((g/2)^2<P/4\). Each pair occurs once.

For \(g=2\) choose the unique sign with \(m\equiv1\bmod4\).
Send \((x',y')\) to \(((x'+y')/2,(x'-y')/2)\), giving an
integral lattice of index \(P/8\). Its slope is
\[
              \frac{(m-1)/2}{(m+1)/2}\pmod{P/8}.
\]
This ranges over every **oriented** even slope exactly once.
The inverse at slope \(r\) is \(m=(1+r)/(1-r)\bmod P/4\),
unchanged when \(r\) increases by \(P/8\).

## Checks

Direct divisor enumeration at \(7\le h\le12\) tested 4,038
folded slopes over all eight offsets. It checked 1,325 midpoint
pairs with odd short index, 635 with even short index, 50 horizontal
pairs and 18 fixed slopes. The independent Euclidean path recovered
the omitted all-ones term in 506 pairs. Both smaller-lattice lists
were checked for completeness and uniqueness.

| \(h\) | Odd short | Even short | Horizontal pairs | Common ff | Pairs with bit zero set |
|---:|---:|---:|---:|---:|---:|
| 7 | 21 | 7 | 3 | 4 | 15 |
| 8 | 42 | 18 | 3 | 8 | 32 |
| 9 | 83 | 37 | 7 | 24 | 60 |
| 10 | 166 | 82 | 7 | 56 | 128 |
| 11 | 338 | 158 | 15 | 126 | 290 |
| 12 | 675 | 333 | 15 | 288 | 552 |

The low-priority single-thread replay took 0.3347 internal CPU
seconds, 0.74 seconds elapsed and 41,549,824 bytes peak resident
memory. Earlier checks were additional. GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_fareyshear.py
~~~
