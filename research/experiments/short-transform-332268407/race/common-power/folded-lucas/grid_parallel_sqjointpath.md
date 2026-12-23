# Two angular products from the first and last branches

On a single marked sphere label, the first and last branches give
two representations of the **same prime**. The paired products recover
the prime from roughly half as many ternary digits at each end as
[reading one end](grid_parallel_sqjointword.md). All 828 eligible
reduced examples decoded correctly.

There is a cancellation in the actual [large grid](grid_parallel_sqjointmarks.md).
At \(E=3^{201326595}\) the signed row \(t=1\bmod36\) has odd count.
Its final angular product has slope **exactly one** modulo \(3^k\)
for every \(1\le k\le\lfloor(E+3)/6\rfloor\).
No individual mark with core prime below \(10^{200000000}\) can
explain this product alone. Other labels must contribute if such a
mark is present. Even unmarked labels can contribute.

One extra binary digit breaks the cancellation. The two subrows at
\(t=1,37\bmod72\) have residual slopes **3 and 6 modulo nine**,
respectively. The second subrow has even count, yet cancels the first.
The unresolved step is isolating a label from these aggregate readings.

[Single-thread replay](grid_parallel_sqjointpath.py) ·
[Gaussian product](grid_parallel_sqjointmoment.md) ·
[Sphere walk](grid_parallel_sqfold.md)

## Aligning the two prime directions

Use the signed triple \(w_m=(t,x,y)\), all components one modulo
three, with
\[
    t^2+x^2+y^2=6\cdot9^m,\quad n=x^2+y^2,\quad
    g=\gcd(x,y),\quad (a,b)=(x/g,y/g).
\]
The [normal construction](grid_parallel_sqjointword.md) applies to
each incidence, including composite primitive norm \(D=a^2+b^2\).
Transport \(v_m=(0,b,-a)\) back by the transposed branch matrices
divided by three. These are integral on the normals by orthogonality.
The initial normal is \(v_0=(z+d,z-d,z)\), with \(D=3z^2+2d^2\).
Only factors of three could change primitivity, and \(D=2\bmod3\).

The first k branches give \(u=z/d\bmod 3^k\) by the prefix formula.
The last **k−1** give \(v=b/a\bmod3^k\). For their matrix product B,
\(B^\top v_m=3^{k-1}v_{m-k+1}\). The normal on the right has component
sum zero modulo three. Thus \(B(1,1,1)^\top\) dotted with \(v_m\)
vanishes modulo \(3^k\). Its last two entries are units, and their
ratio gives v.

The two decompositions satisfy
\[
                  3^{m+1}z/d=-t b/a\bmod D.
\]
Indeed the cross product \(w_0\times v_0\) equals
\((3z-2d,-3z-2d,-2d)\), proportional to \(v_0\) modulo D with
multiplier \(3z/d\). Under each branch \(w\) is rotated and scaled
by three while the normal undergoes the same rotation. Thus the
multiplier triples. At the end \(w_m\times v_m=(-gD,ta,tb)\)
has multiplier \(-tb/a\). All denominators are units modulo D
by primitivity and coprimality to six.

Put \(G=a+bi,\ F=2d+z\sqrt{-6}\), of norms D and \(2D\).
For each prime \(q\mid D\), the prime factors of G and F select
the roots \(i=b/a\) and \(\sqrt{-6}=3z/d\bmod q\), respectively.
The root correspondence is
\[
                \sqrt{-6}\longmapsto -(t/3^m)i\bmod q .
\]
It is fixed across the entire label. The local factors of each
primitive direction all go to one side of the conjugate pair,
since splitting them would violate primitivity. A common factor g
has already removed equal exponents from the two sides.
Consequently the differences of prime-ideal valuations in
\(F/\bar F\) match those in \(G/\bar G\) under this correspondence.
The ramified factor over two cancels in \(F/\bar F\).

## A shared exponent

On the signed sphere the [orientation character](grid_parallel_sqjointmoment.md)
satisfies
\[
 \epsilon(x+iy)=(-1)^{m+1+(t-1)/2}=-(-1)^{\#\text{ flips of }t}.
\]
The first equality follows by checking all 16 reachable states of
the triple modulo eight and depth parity under the three branches.
For the second, each step negates t modulo four except when it
flips t, since the signed component sum is even. Thus all incidences
in a fixed row modulo four have the same orientation. We can use
ordinary products, with at most one overall inversion.

At a mark, n has the form \(p s^2\) with \(p=5\bmod24\) prime
and \(v_p(s)\) even. Write C for the number of incidences of this
single label. The Gaussian product calculation leaves just the
direction of the incidence of primitive norm p, to the signed power
\[
           H=\pm h,\qquad
           h=\frac{v_p(n)+1}{2}\prod_{\substack{q\mid n\\q=1\bmod8}}
                             (v_q(n)+1),\qquad h\mid C .
\]
By the root correspondence the same signed power remains in the
product of the F directions. Indeed the ratios to the conjugates have
the same prime-ideal valuations as the indicated H-th power. A unit
in \(\mathbf Q(\sqrt{-6})\) is a sign. Each ratio is one modulo the
ramified prime over three, since d is a unit there, forcing sign +1.
Equal ratios to the conjugates give equal projective directions.

At precision \(M=3^k\) multiply prefix slopes by
\[
          u\circ u'=\frac{2(u+u')}{2-3uu'} .
\]
This group has M elements. For Gaussian directions remove the phase
\(1+i\) from each point. Its projective order is four, and the
remaining slope \(r=(v-1)/(1+v)\) is divisible by three.
These slopes use \(r\star r'=(r+r')/(1-rr')\) and have order
\(M/3\) as a group. The phase determines \(H=C\bmod4\), fixing
the sign of h since C and h are odd. Raising a slope to its third
power increases by one the ternary valuation of any nonzero input,
as seen from the two expressions
\[
       \frac{3u(2-u^2)}{2-9u^2},\qquad
       \frac{r(3-r^2)}{1-3r^2}.
\]
Thus 1 and 3 generate the respective groups. Dividing out H recovers
the two directions modulo \(3^{k-\nu_3(h)}\), restoring the single
phase \(1+i\) at the end. The replay uses small lookup tables for
these cyclic groups. If h is unknown, its possible values must be
resolved, for instance using the exact count and square-quotient
test for an isolated label.

## A four-dimensional reconstruction

Write M now for the modulus **after** division by H. The recovered
slopes give \((z,d,a,b)\) up to scale modulo M and the relative sign
of the pairs. Indeed
\[
    (a/d)^2=(2+3u^2)/(1+v^2), \qquad
    Q(z,d,a,b)=3z^2+2d^2-a^2-b^2=0.
\]
The right side of the first equation is one modulo three. Lift a
root A modulo \(M^2\) using any integer representatives of u and v.
Choose the overall sign of \((a,b)\) to match A modulo M.
Let \(V=(u,1,A,Av)\) and let B be the diagonal bilinear form of Q.
Use all integer vectors W satisfying
\[
       W=dV\bmod M,\qquad B(W,V)=0\bmod M^2 ,
\]
where d is the second coordinate of W. The true vector lies in
this lattice. In fact \(Q(W)=Q(V)=0\bmod M^2\) and
\(Q(W-dV)=0\bmod M^2\) imply the second congruence since d is a unit.
Conversely every lattice vector satisfies \(Q(W)=0\bmod M^2\).

Use positive squared length \(3z^2+2d^2+a^2+b^2\).
If \(2p<M^2\), all vectors no longer than the true one have
\(Q=0\) exactly. The pairing of two such vectors is divisible by
\(M^2\) by polarization, and its magnitude is smaller, so it vanishes.
Independent isotropic orthogonal vectors over the rationals would
extend to a basis giving a Gram matrix with a zero two-by-two
upper-left block. Its determinant would be a square, impossible as
the original determinant is six. This proves uniqueness of the
shortest vector up to sign by primitivity. At the illustrative
\(p<10^{200000000}\) cap, **209,590,328 usable trits** suffice.

The replay tries the first LLL vector and checks its exact identity,
size, primitivity and slopes. The theorem concerns the shortest
vector. An implementation can use exact shortest-vector enumeration
if the first LLL vector fails the checks.

For example, at \(e=27,\ t=205849\) the multiplier is
\(71717=29\cdot2473\). The nine circle representations come from
\(29-46i\) times independent choices of the square, conjugate square,
or norm of each of \(5+2i,\ 13+48i\). Choose signs one modulo three.
Using the first five and last four symbols of each walk gave aggregate
slopes 165 and 154 modulo 243. Here \(C=9,\ h=3,\ H=-3\). Removing
that signed power leaves slopes 76 and 4 modulo 81. They give
\((z,d,a,b)=(-13,35,29,-46)\) up to signs and the prime **2,957**,
with \(2\cdot2957<81^2\).

## Why the final angle collapses

Work on the nine ternary states \(w=1\bmod3\) componentwise,
\(w^\top w=0\bmod9\), reached after the first branch. Use row
vectors of counts. Let \(A_+\) be the sum of the three transition
matrices and \(A_-\) the same sum with a minus sign on the t flip.
Let \(b_\pm\) be the corresponding signed sums of the first three
children and S the permutation exchanging x and y. A direct integer
matrix check gives, for either sign,
\[
              AS=SA,\qquad b(I-S)A^2=-3b(I-S).
\]
A row at fixed \(t\bmod4\) is obtained by taking half the sum or
difference of the signed and unsigned counts, by the flip formula.

Leave the last \(k-1\) branches free. At depth \(m-k+1\) the
difference under exchange is \(b(I-S)A^{m-k}\). This is zero
modulo \(3^{k-1}\) when \(m\ge3k-2\). Pair each possible suffix
with the suffix exchanging x and y throughout. Their initial
distributions agree to that precision. They give the same final t
modulo nine and the same flip sign. The two final slopes are v
and \(1/v\), since the suffix alone determines the slope. Their
phase-removed slopes are negatives. It follows that on every
\(t\bmod36\) row the product after phase removal is the identity
modulo \(3^k\). Equivalently the original product is \((1+i)^C\)
projectively for row count C.

This excludes even very large h as an explanation by one small
core at the giant E. Any \(q=1\bmod8\) dividing n satisfies
\((6/q)=1\), hence \(q=1\bmod24\) and \(q\ge73\). Since
\(\nu_3(j+1)\le j/2\) and \(73^2>3^7\),
\[
            \nu_3(h)\le\log_3(2m+2)+(2m+2)/7 .
\]
Here \(n<3^{2m+2}\) and the first term bounds the contribution of p.
At \(k=\lfloor m/3\rfloor\) the remaining trits exceed 209,590,328.
An isolated mark producing the identity after phase removal would
force \(b/a=1\bmod3^{k-\nu_3(h)}\) in its canonical signed
representation. But \(0<|b-a|\le\sqrt{2p}\) because b is even
and a odd. This contradicts the modulus bound for the stated cap.

## Actual row values and the first broken symmetry

For the endpoint logs the replay also checks
\(A_+^3=0,\ A_-^6=A_-^3\bmod3\). For either matrix, once the
free middle length reaches \(3k\), its powers modulo \(3^k\)
have period dividing \(3^k\). To see this put \(D=A^3\).
Since \(D(D-I)=0\bmod3\), expand
\(D^k(D^{3^{k-1}}-I)\) in \(D-I\). The term of order j has
valuation at least \(\min(j,k)+k-1-\nu_3(j)\) for \(j<k\)
by the binomial coefficient, and at least k for \(j\ge k\).
This proves the return. It applies separately to each prefix
of length k and each suffix of length \(k-1\) after the first
branch. Use the large depth modulo \(3^k\) and its parity to
evaluate the two rows.

| k | Prefix slope at \(t=1\bmod36\) | Final slope |
|---:|---:|---:|
| 3 | 1 | 1 |
| 4 | 28 | 1 |
| 5 | 190 | 1 |
| 6 | 676 | 1 |
| 7 | 676 | 1 |

At \(t=19\bmod36\) the prefix slope is the negative of the
first row because the unsigned counts vanish modulo \(3^k\).
This computation enumerates short endpoint words, with cost growing
as \(3^k\). The cancellation proof itself uses only nine states.

To split by one more bit, retain the ternary cone together with
\(t\bmod8,\ x\bmod4,\ y=2\bmod4\). These 72 states are closed
under the branch maps. The vector of counts modulo three returns
after six steps from depth seven. Modulo four it returns after 24
steps from depth one. Applying both identities at the giant depth,
the residual slope modulo nine is the sum of the residual slopes
since each is a multiple of three.

| t modulo 72 | Count modulo four | Phase-removed final slope modulo nine |
|---:|---:|---:|
| 1 | 1 | 3 |
| 37 | 0 | 6 |
| 19 | 0 | 3 |
| 55 | 0 | 6 |

The reduced replay used 29,523 incidences at odd exponents 3 through
19, checked the common signed exponent at 4,487 marks including
574 with multiple representations, and reconstructed all 828 cores
within the sufficient bound, including all 11 cases with \(3\mid h\).
It also verified 14 endpoint row readings against complete walks.
A single low-priority thread took about 0.65 CPU seconds.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B -u grid_parallel_sqjointpath.py
~~~
