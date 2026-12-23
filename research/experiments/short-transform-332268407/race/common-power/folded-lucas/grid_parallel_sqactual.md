# A four-label component on the integer sphere

The [exchange family](grid_parallel_sqfamily.md) has a distinguished
mark at \(p=29\) for \(e=209592651\). Starting there and using the
actual integer solutions gives **exactly four labels** under exchanges,
signs and rational rotations whose denominators have prime factors
through 120,096. The fourth label has 100,001,109 digits, a primitive
two-square representation and no prime factor through four million.
The first new branch occurs at 120,097.

A canonical path from the same mark has a further guarantee. If it
ends after rotations whose denominator product is at most \(2^{1839}\),
then dividing out a specified square gives a prime of more than 100
million digits. The path so far has denominator product 10,302,889.
The next decision needs either a new rotation or a proof of primality.
[Replay](grid_parallel_sqactual.py)

## The four labels

Write \(T=2\cdot3^e\). Use signed integer triples
\((z,x,y)\) on \(z^2+x^2+y^2=T\) with z and x odd and y even.
Identify signs and call \(n_z=T-z^2\) the label. An incidence records
the full triple. One move exchanges z and x, and another rotates
\((x,y)\) on its circle. Rotations keep the first spatial coordinate
odd. Define
\[
 A+B\sqrt{-29}=(5+\sqrt{-29})(-2+5\sqrt{-29})^{34932108}.
\]
Thus \(A^2+29B^2=T\). A and B are coprime because both are odd,
and the norm and the nonzero reductions at three exclude every other
common prime. The starting incidence is \((A,5B,2B)\). Cross to
\((5B,A,2B)\). For each row below rotate the last two coordinates by
\[
             (x',y')=((c x-d y)/q,(d x+c y)/q)
\]
and cross to \((x',z,y')\).

| q | c | d |
|---:|---:|---:|
| 22,349 | 8,901 | 20,500 |
| 461 | 261 | 380 |

The exact last incidence, with \(H=10302889\), is
\[
 H\begin{pmatrix}z\\x\\y\end{pmatrix}
 =
 \begin{pmatrix}
 -7790000 & 22400685\\
 4103361 & -18901000\\
 5350500 & 47109422
 \end{pmatrix}
 \begin{pmatrix}A\\B\end{pmatrix}.
\]
The replay verified the integral divisions, the distinct label
signatures and every prime through four million. The primes listed
in the last column all occur to exponent one.

| Position | \(z^2\bmod(2^{61}-1)\) | Trial prime divisors |
|---|---:|---|
| Starting mark | 1178309125731763334 | 29 |
| First exchange | 1765486715099991787 | 22,349 and 120,097 |
| Second exchange | 1327560817110958291 | 461 |
| Third exchange | 2181380278290367117 | None |

To see completeness, take a rational rotation with numerator entries
c,d and positive denominator q in lowest terms. From
\(c^2+d^2=q^2\) we have \(\gcd(c,q)=1\). If it maps an integer point
to another, \(cx=dy\bmod q\) implies \(q\mid x^2+y^2\). At each of
these four labels the eligible denominator can therefore only be
one or one specific prime, even allowing **all primes through four
million except 120,097**.

For \(q=a^2+b^2\) prime with a odd and b even, Gaussian unique
factorization gives \((c,d)=(a^2-b^2,\pm2ab)\) up to an overall sign.
The units that interchange parities are excluded. At valuation one
exactly one orientation gives an integer point, since precisely one
of the two primes above q divides \(x+iy\). The inverse returns to
the original representation. At the initial incidence the rotation
at 29 returns the same pair up to signs. At the next two labels
the two rows in the table give all alternatives. The last label
has no further eligible rotation. Thus the reachable incidences
project to precisely the four displayed labels. This argument
uses a move on an actual incidence, with no free choice to jump
to an unknown representation of the same label.

At the first exchange the extra rotation
\((q,c,d)=(120097,26785,117072)\) applies both before and after
the rotation at 22,349. The new labels have distinct squared-coordinate
signatures 1718266713426611132 and 807616946687803544. Their respective
small divisors include \(5,269,62981\) and \(5,54049\).

## Matching repeated prime powers

This extends a [path construction on a different sphere](grid_sphere_path.md)
to arbitrary multiplicities and establishes which incidences remain
unpaired when all primes are available.

At one label write \(q^r\parallel x^2+y^2\) for a split prime q.
Choose \(\pi=a+ib\) above q as before with a,b positive. Let k be the
exponent of \(\pi\) in \(x+iy\), so its conjugate occurs \(r-k\) times.
Use the least split q for which r is odd or \(2k\ne r\). Such a q
always exists because \(n_z=5\bmod24\) is nonsquare and inert prime
valuations are even. Change k to
\[
 k'=\begin{cases}
       k+1 & r\text{ odd and }k\text{ even},\\
       k-1 & r\text{ odd and }k\text{ odd},\\
       r-k & r\text{ even}.
     \end{cases}
\]
Multiplication by \((\pi/\bar\pi)^{k'-k}\) does exactly this and has
denominator \(q^{|k'-k|}\). These changes are involutions commuting
with conjugation. The chosen prime remains the same under reversal.
Independent signs therefore give a well-defined matching of the
positive incidences whenever the change moves the point.

A rotation is fixed up to signs only when it agrees with conjugation
up to an overall sign. All other split primes must then be balanced.
An even r would force the label to be square. At odd r the adjacent
pair must be the two central integers, with the lower one even, so
\(r=1\bmod4\). Conversely these conditions give exactly one fixed
incidence of \(n_z=q s^2\), represented by \((a s,b s)\), with
\(v_q(s)\) even. In particular a full matching endpoint supplies
the prime explicitly as
\[
                         q=\frac{n_z}{\gcd(x,y)^2}.
\]

Exchange of z and x is the other involution. The two matchings on
the finite incidence set give paths and cycles, with a fixed incidence
serving as an open end. The initial mark at 29 is a fixed incidence
because \(29\nmid B\), checked by the valuation above. Its squared
coordinate is 9 modulo 32. Every exchange and rotation stays in
that group by the [orbit calculation](grid_parallel_sqfamily.md).
The only exchange-fixed incidence has squared coordinate 25 modulo
32. Thus the actual full path has a distinct rotation-fixed end.
The small marks at 5 and 53 also lie in other groups.

## Size guarantee for the full path

At any position after the initial exchange let H be the product of
the rotation denominators along the path, including multiplicities.
Write \(H(x,y)^\mathsf T=U(A,B)^\mathsf T\) with U an integer two-row,
two-column matrix. With \(g=\gcd(x,y)\) the adjugate identity gives
\(Hg\mid\det U\), since A and B are coprime.

For clarity, embed the normalized column \((A,\sqrt{29}B)\) by
\((A,\sqrt{29}B)\mapsto(5B,A,2B)\). The two columns of this map are
orthonormal. The rotations and exchanges remain orthogonal. Projecting
onto the last two coordinates gives
\(U\operatorname{diag}(1,1/\sqrt{29})/H\). Its larger singular value
is one because a two-plane intersects the projection plane in at
least a line. Its smaller singular value is therefore
\(|\det U|/(\sqrt{29}H^2)\). For \(\det U\ne0\) we get
\[
                  \frac{n_z}{g^2}\ge\frac{T}{29H^2}.
\]

The determinant cannot vanish at the other full endpoint. Otherwise
the transformed normal vector, initially \((2,0,-5)\), lies entirely
in the last two coordinates and still has squared length 29. It is
rational and perpendicular to \((x,y)\), so \(n_z/g^2\) is 29 times
a rational square. Being prime at an endpoint, it must equal 29.
But [uniqueness of the positive pair](grid_parallel_sqfamily.md)
in \(z^2+29s^2=T\) with \(3\nmid z\) would return the same fixed
incidence, impossible on a path with two distinct ends.

Interval arithmetic gives
\[
      \tfrac12\log_2(T/(29\cdot10^{100000000}))
              \in (1839.45750,1839.45752).
\]
The stated bound follows. It is conditional on path length as measured
by H. No upper bound for the final H was obtained.

## Five screened endpoints

Apply the same matching in increasing prime order, stopping when trial
division through four million finds no divisor. For the other deleted
marks start from the [explicit norm powers](grid_parallel_sqfamily.md)
\(A+B\sqrt{-p}\) with \(p=5,53\) and first exchange to
\((\sqrt{p-4}\,B,A,2B)\). For the earlier exchange-fixed point, start
directly at \((A,A,2B)\) where \(A+B\sqrt{-2}=(1+\sqrt{-2})^e\).

| e | Start | Rotations | \(n_z/T\), rounded | Digits | \(n_z\bmod(2^{61}-1)\) |
|---:|---|---:|---:|---:|---:|
| 209592651 | 29 | 2 | 0.96924568 | 100,001,109 | 1229360877694482206 |
| 209592651 | 5 | 7 | 0.71673405 | 100,001,109 | 1155960071174268005 |
| 209592651 | 53 | 17 | 0.40583563 | 100,001,109 | 983014897701276597 |
| 209590379 | 5 | 19 | 0.94420954 | 100,000,025 | 2230206493123327163 |
| 209590379 | Exchange-fixed | 13 | 0.47650954 | 100,000,025 | 810779457298344216 |

These are five distinct candidates in addition to the earlier fixed
candidate. Each has a **primitive** representation. For the first
endpoint \(\det U=2\cdot3^2\cdot89\cdot461\cdot17839\cdot22349\),
so trial division already excludes every possible common prime.
For each endpoint the replay also reduced x and y modulo the odd part
of \(|\det U|/H\) and verified the joint gcd is one. The representations
make a full rotation-fixed endpoint equivalent to a prime here.
The screen by itself leaves that property unresolved.

For discovery, work with the prime product through 65,536 and retain
extra prime powers to check valuations and exact divisions. All chosen
pivots occurred to exponent one or two. Unused precision at a pivot
permits dividing both integer numerators while lowering the modulus
by the denominator. In parallel track the integer coefficient rows
and H. Recompute the starting pair by direct powering and division by
a power of two modulo the odd trial product through four million times
H and the verification factors. Applying the rows once and dividing by
H recovers the final test residues. The size checks use 192-bit complex
ball powers normalized to the unit circle.

## Complete reduced calculations

On the odd exponents through 15 there were 3,280 incidences, including
632 at labels with repeated factors. The replay verified the involution
at every incidence. The 660 fixed incidences had 548 prime labels and
112 square-multiplied labels. Full factorizations of small inputs were
available for the following complete paths from the mark at 29.

| e | Visits after the initial exchange | Terminal coordinate | Extracted prime | H bits |
|---:|---:|---:|---:|---:|
| 9 | 1 | 115 | 26141 | 1 |
| 15 | 1 | 4105 | 11846789 | 1 |
| 21 | 1 | 67415 | 16375924181 | 1 |
| 27 | 1 | 3262205 | 4609213507949 | 1 |
| 33 | 7 | 99963205 | 1125478779239021 | 46 |
| 39 | 32 | 2015608921 | 4042430983623168293 | 315 |
| 45 | 39 | 34832024417 | 4695355488115183207397 | 214 |

All seven extracted primes had \(g=1\). The actual prime divisor
information used to finish these small paths is unavailable at the
five large endpoints.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_sqactual.py
~~~
