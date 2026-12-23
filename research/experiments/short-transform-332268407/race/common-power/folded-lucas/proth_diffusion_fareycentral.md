# Collisions of coarse slope classes reduce to one integer

For the [coarse slope grouping](proth_diffusion_fareycoset.md), set
\(N=2^{u-1}\), \(s=3073+6i,\ 0\le i<2^{26}\), and write a signed
point as
\[
       X^2+232j^2=n_s=1+232N^2s^2,\qquad X\equiv1\bmod4.
\]
Its signed class is \(j/X\bmod N\). Exclude the starts
\((1,\pm Ns)\). The following results hold for these classes.

* At **\(u=166\,096\,403\)** no two distinct signed points among
  labels **1, 2, 7 and 16** share a class, including two points of
  one label. These are the first four original trial survivors.
  All four still pass every prime through \(2^{20}\) and the
  earlier [thin-prime test](proth_diffusion_fareysample.md).
* Across the entire fixed label range, for **all sufficiently
  large \(u\)** a shared class requires the same smaller divisor
  row up to sign. The proof uses Siegel's theorem and gives no
  numerical threshold for the whole pool at the prize exponent.
* Actual distinct-row collisions occur at smaller scales. At
  \(u=19\) two labels in the same progression pass the \(2^{17}\)
  sieve and collide in class 72,958.

The finite check covers only pairs internal to the four stated
labels. Collisions with other labels and the individual primality
decisions remain open. [Standalone arithmetic replay](proth_diffusion_fareycentral.py)

## The difference of two signed points

Suppose \((X,j)\) at \(s\) and \((Y,k)\) at \(t\) share a class.
The two slopes have squares equal modulo \(2N\). The norm equations
then give \(X^2\equiv Y^2\bmod16N\), by dividing the norms by one
plus 232 times the squared slope. Here \(u\ge2\), so both norms
are one modulo \(16N\). Since \(X+Y\equiv2\bmod4\), write
\[
               Y-X=8NH,\qquad k-j=NB
\]
for integers \(H,B\). For distinct points define
\[
 \begin{gathered}
 Q=8H^2+29B^2>0,\quad E=BX-8Hj,\quad L=HX+29Bj,\\
 C=29(s-t)^2,\qquad A=29(s+t)^2 .
 \end{gathered}
\]
Subtracting the norms and completing the square gives
\[
 2L=N(29(t^2-s^2)-Q),\qquad 8L^2+29E^2=Qn_s .
\]
Eliminating \(L\) yields a single necessary condition
\[
             \boxed{29 E^2=Q+2N^2(A-Q)(Q-C).}                  \tag{1}
\]
For \(u\ge64\) we have \(A<2^{65}<2N^2-1\), so \(C\le Q\le A\).
Indeed \(0<Q<C\) makes the right side negative. For \(Q>A\)
use \(Q/(Q-A)\le A+1<2N^2\) to get the same contradiction.

### Collinearity and an effective spacing restriction

Within one class take differences from any fixed point. Every
difference satisfies \(HX+29Bj=0\bmod N/2\). Since \(X\) is odd,
any two differences have \(H_1B_2-H_2B_1=0\bmod N/2\).
But \(|H|<2^{31},\ |B|\le s+t<2^{30}\), so the determinant has
absolute value below \(2^{62}\). For \(u\ge64\) it is zero.
All points in a signed class are therefore collinear in the ordinary
integer plane, with at most two points per label.

For any interior collision put \(D=(A-Q)(Q-C)>0\). We have
\[
 D\le(58st)^2<2^{127},\qquad |E|<2^{62}N,\qquad
 \nu_2(E)=\nu_2(Q)/2\le32 .
\]
The last two follow from (1) and the size of the label range.
For a fixed \(Q\) at exponents \(96\le u\le u'\le2u-96\)
the corresponding \(E,E'\) must agree up to sign, even across
different label pairs. In fact \(2^{2u-1}\mid E^2-E'^2\).
If neither factor vanishes, the smaller valuation of \(E-E'\)
and \(E+E'\) is at most 33. The other is at least \(2u-34\),
impossible since both absolute values are below \(2^{u'+62}\).
Consequently at one exponent each \(Q\) determines **just one**
\(D\), and at the two exponents \(D=4^{u'-u}D'\) requires
\(u'-u\le63\). In particular any fixed interior triple \(s,t,Q\)
can occur at most once in this exponent interval. Comparing to
\(E'=w\) with \(29w^2=Q\) in the same argument also rules out
interior solutions when \(Q/29\) is a rational square.

## Endpoints force the same small divisor

At \(Q=C\) or \(Q=A\), equation (1) gives \(Q=29E^2\) and
\(0<|E|\le s+t\). Then \(H=29h\) and \(E^2=B^2+232h^2\).
Also \(L=\delta\,29NEs\) for a sign \(\delta\). Solving for
the coordinates gives
\[
   X=(B+\delta\,232hNs)/E,\qquad
   j=(\delta BNs-h)/E,\qquad
   NsX-\delta j=\delta h n_s/E .
\]
At the second point \(E\) is unchanged, and the same formulas
hold at \(t\) with its own sign. Thus
\[
              d=|E|/\gcd(E,h)=|E|/\gcd(B,h)
\]
divides both norms. The gcd equality follows from
\(E=BX-8Hj\) and \(E^2=B^2+232h^2\). More precisely,
\(\gcd(n_s,NsX-\delta j)=n_s/d\). The
[divisor reconstruction](proth_diffusion_fareywhole.md)
shows that the complementary gcd is \(d\), and likewise at \(t\).
The case \(d=1\) gives the excluded start. For \(u\ge64\),
\(d\le s+t<2^{30}\) is the smaller divisor in each pair.
It divides \(s-t\) or \(s+t\), so the two roots \(2Ns,2Nt\)
modulo \(d\) agree up to sign. The
[uniqueness of the oriented row](proth_diffusion_fareypool.md)
therefore makes the rows identical up to sign.

## Only finitely many exponents can give a different row

There are finitely many triples \(s,t,Q\) with \(C<Q<A\) in
the fixed label range. For each, let \(u-1=2m+\epsilon\) with
\(\epsilon=0,1\). Equation (1) requires the integral point
\((Z,W)=(2^m,29E)\) on
\[
             W^2=29Q+58\cdot4^\epsilon D Z^4 .
\]
The constant and leading coefficients are nonzero. This quartic
has four distinct complex roots, so its smooth projective completion
has genus one. Siegel's theorem on integral points gives only finitely
many integer solutions for each curve. Taking the finite union
proves eventual separation. This argument leaves the exceptional
exponents unspecified. The following sieve is effective at a
chosen exponent and pair.

## Exact removal of 129,130,670 possibilities at the target

For each label pair require \(C<Q<A\). Equation (1) implies
\[
 Q=4^v(8m+5),\quad v,m\ge0,\qquad
 Q\equiv0\ \text{or}\ (2N^2)^{-1}\pmod{29}.
\]
The first follows from \(Q\equiv29E^2\bmod2N^2\) and
\(Q<2^{65}\). For the second reduce (1) modulo 29 using
\(A=C=0\bmod29\). The two tests give progressions of stride
\(232\cdot4^v\). On each progression and for each odd prime
\(p\le251,\ p\ne29\), keep the residues for which
\[
        29\big(Q+2N^2(A-Q)(Q-C)\big)
\]
is a square modulo \(p\), including zero. The replay repeats
a period of \(p\) bits on each progression and intersects the
masks. It skips primes passing all residues and stops when
nothing remains.

| \(s\) | \(t\) | Initial progression entries | Nontrivial prime tests until empty |
|---:|---:|---:|---:|
| 3,079 | 3,079 | 12,640,325 | 29 |
| 3,079 | 3,085 | 12,664,955 | 26 |
| 3,079 | 3,115 | 12,788,117 | 27 |
| 3,079 | 3,169 | 13,009,805 | 27 |
| 3,085 | 3,085 | 12,689,638 | 29 |
| 3,085 | 3,115 | 12,813,039 | 25 |
| 3,085 | 3,169 | 13,035,155 | 24 |
| 3,115 | 3,115 | 12,937,636 | 30 |
| 3,115 | 3,169 | 13,161,916 | 30 |
| 3,169 | 3,169 | 13,390,084 | 33 |

Each of the four passed 82,024 odd trial primes below \(2^{20}\).
Every earlier intervening label has a divisor below \(2^{17}\).
The four also passed all 99,370 rows of
\(g b^2+(58/g)c^2<2^{30}\) with \(g=1,29\), odd \(b>0\)
and \(c\) a positive multiple of \(2^{10}\), including composite
rows. Endpoint collisions are impossible since \(d\le6338\).
For larger label pairs the unfiltered interior has length
\(116st-1\), so repeating the full sieve over the pool is costly.

## Positive and negative controls

A collision at \(u=19,\ N=262144\) uses the two signed points

| \(s\) | \(X\) | \(j\) | Smaller divisor |
|---:|---:|---:|---:|
| 16,657 | −40,905,469,007 | −3,443,006,050 | 460,981 |
| 13,219 | −52,339,141,711 | −447,748,706 | 15,358,333,957 |

Both belong to class 72,958 and \(Q=4\,023\,845\,236\)
survives the full sieve. Each passes all primes through \(2^{17}\).
A smaller control at \(u=13,\ s=127,97\) has class 3,558 and
\(Q=360\,797\). The replay independently compares 68,668 small
\(Q\)'s against direct residue enumeration. Direct signed norm
enumeration also checks four interior and two endpoint collisions.

The one-thread low-priority M4 replay used 1.7140 internal CPU
seconds, 1.76 seconds elapsed, 1.72 user seconds, 0.01 system
seconds and 113,098,752 peak resident bytes. The earlier replay
used 0.8121 internal seconds. The search for the second scale
of positive controls used 1.8964 CPU seconds, with additional
short pilots. GPU and Colab usage was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B proth_diffusion_fareycentral.py
~~~
