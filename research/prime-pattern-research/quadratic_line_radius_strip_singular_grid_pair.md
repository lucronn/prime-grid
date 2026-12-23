# An elementary split of the primitive 31-row modulo 32

## Protocol · 2026-12-19

Independently refine the [ray formula](quadratic_line_radius_strip_singular_grid_ray.md)
by a fifth dyadic bit. Use the complete ternary
representation, grouping the mixed pairs of square
classes by their half-sum and half-difference.
Predict that the parity of each full class modulo
32 is unchanged when the center is multiplied by
\(31^2\), for squarefree admissible \(b\) with
at least two prime factors. Thus each primitive
class should equal the correction count modulo 32.
Track the correction using 12 ideal and residue
states. Check the single-factor exception and try
the analogous prediction one bit deeper.

* Compare both mixed counts with their reductions
  for all odd \(B\equiv1\bmod3\) through 2,047,
  including squares. Check directly that omitting
  the mixed counts can change the full answer.
  Generate the earlier form primes through 251.
  Check all products of two through four primes
  below 50,000 with \(b=1\bmod3\). Compare the
  12-state result with a direct positive count.
* Use the two smallest products in each odd class
  modulo eight at heights zero and one. At fresh
  height two use the two smallest products overall.
  Check all four full and primitive square classes
  by divisor parity. Compare the diagonal and mixed
  parities separately. Check every marked prime
  part by its odd exponent and all required residue
  symbols. Include \(b=7\) as a negative control.
* Test whether cubing one suitable factor can switch
  both fine pairs without changing the center modulo
  32. Use all products of four small primes below
  500,000 with \(b=1\bmod3\) and factor 7. Test the
  correction count before and after cubing, including
  the smallest changed row at height one.
* Check the finite population cost of requiring
  2,010,000 distinct mandatory anchors below \(2^{80}\).
  Predict that the probability any prime part through
  \(2^{2000000}\) survives is below \(2^{-3000}\) under
  the stated number-field GRH. Include the wheel and
  sign solution, the possible cubed anchor and the
  digit-height margin. Reject on a failed identity.
  One local thread, miniature labels and symbolic
  size bounds only.

## All four children

Let \(b=1\bmod3\) be a product of at least two
distinct primes \(q>3,\ q\ne31\), each represented by
\(2u_q^2+u_qv_q+4v_q^2\). Allow one factor to occur
to exponent three in place of one. Write
\(B_j=b31^{2j}\) and \(f(N)=\tau(N)/2\bmod2\).
For **every** \(s\in\{1,9,17,25\}\) and \(j\ge1\),
\[
 \boxed{\displaystyle
 \bigoplus_{\substack{0<w<\sqrt{8B_j},\ (w,186)=1\\w^2=s\bmod32}}
          f(8B_j-w^2)
 =
 \#\{x,y>0:x^2+31y^2=8b,\ x^2=s\bmod32\}\bmod2 .}
\]
In particular the child giving \(N=-1\bmod32\)
uses \(s=8b+1\bmod32\). The proof below uses only
the old ternary representation, integral binary
forms and pairing. The correction on the right can
be evaluated in twelve finite states from the
factor list. It is independent of the lift height.

### The extra contribution from unequal squares

First allow \(31\mid w\). At \(B=B_j\) denote this
full answer by \(Q_s(B)\). By the
[pentagonal identity](quadratic_line_radius_strip_singular_grid_telescope.md)
it counts modulo two
\[
             w^2+x^2+6y^2=8B,\qquad w,x,y>0
             \text{ odd},\quad w^2=s\bmod32 .
\]
Reduction modulo three forces \(w,x\) to be units.
The two unit squares agree modulo 16. If they also
agree modulo 32, swapping them leaves just
\[
 D_s(B)=\#\{x,y>0\text{ odd}:x^2+3y^2=4B,\ x^2=s\bmod32\}.
\]
Otherwise exactly one ordering of the positive pair
belongs to this child. Put \(e=s\bmod16\). The unordered
half-sum and absolute half-difference of \(w,x\)
are one odd integer \(r\) and one even integer \(4t\)
with \(t\) odd, because \(v_2(w^2-x^2)=4\).
The inverse unordered pair is \(r+4t,|r-4t|\).
The requested residue becomes
\(r^2=e-8\bmod16\). Thus
\[
 Q_s(B)=D_s(B)+M_e(B)\pmod2,\qquad
 M_e(B)=\#\{r,t,y>0\text{ odd}:
 r^2+16t^2+3y^2=4B,\ r^2=e-8\bmod16\}.
\]
Both fine children of a coarse class receive the
**same mixed count**. Its parity can be nonzero.

### Reducing the mixed count to binary forms

Use \(T(d,h)\) for the parity of positive odd
solutions \(B=dv^2+hz^2\). Put \(e'=e-8\bmod16\).
The following reductions hold modulo two.

| \(B\bmod8\) | \(M_e(B)\) |
| ---: | --- |
| 1 | \(T(1,16)+T(1,48)\) |
| 3 | \(T(3,8)\) |
| 5 | \([B-4=e'\bmod16]\,T(1,4)\) |
| 7 | \([3(B-4)=e'\bmod16]\,T(3,4)\) |

For fixed \(t\), put \(c=B-4t^2>0\). On positive
odd pairs \(r^2+3y^2=4c\) use the
[Eisenstein involution](quadratic_line_radius_strip_singular_grid_telescope.md).
Give \(y\) the sign with \(r+y=0\bmod4\), replace
the pair by \(((r+3y)/2,(r-y)/2)\), and take absolute
values. The new first entry before signs satisfies
\(rr'=2-3c\bmod8\). Consequently the two square
classes modulo 16 are preserved when \(c=1,3\bmod8\)
and exchanged when \(c=5,7\bmod8\).

In the preserved case the only fixed pairs have
\(r=|y|\) or \(r=3|y|\). These give respectively
\(c=y^2\) or \(c=3y^2\) and \(r^2=c\) or \(3c\).
Since \(4t^2=4\bmod16\), these are the last two
rows of the table, including the class indicators.

In the exchanged case each class contains exactly
half the positive odd solutions. This half equals
the count of **positive integral** \(x,z\) with
\(x^2+3z^2=c\). Indeed an Eisenstein ideal of odd
norm \(c\) has six generator choices. Reduction
modulo two gives four with odd half-coordinates
and two with integral coordinates. Divide each
count by four for the two signs. Integral axes are
impossible for \(c=5,7\bmod8\). This works also
when \(3\mid c\).

For \(B=3\bmod8\), one has \(c=7\bmod8\), forcing
\(x=2v\) with \(v,z\) odd. Now
\(B=4v^2+3z^2+4t^2\). Swap \(v,t\) to obtain
\(T(3,8)\). For \(B=1\bmod8\), \(c=5\bmod8\)
gives \(z=2v\) with \(x,v\) odd, so
\(B=x^2+12v^2+4t^2\). At fixed \(x\) apply the
same involution without a class restriction to
\(t^2+3v^2=4((B-x^2)/16)\). The fixed pairs
\(t=v,3v\) give \(T(1,16)+T(1,48)\). In both
terms \(v\) stays odd.

### Why the mixed parity survives every lift

Multiplication by 31 on both coordinates identifies
the solutions at the preceding height with those
divisible by 31. It preserves the odd restrictions.
For \(T(1,4)\) and \(T(1,16)\), all solutions are
of this type because \(-1\) is nonsquare at 31.

For the other binary counts use the following
conjugate pairs. For norms \(x^2+3y^2\), take
\(\pi=2+3\sqrt{-3}\), and for \(x^2+6y^2\) take
\(\pi=5+\sqrt{-6}\). Both have norm 31. At positive
height, each solution primitive at 31 arises by
multiplying a base solution by \(\pi^{2j}\) or
\(\bar\pi^{2j}\). Indeed modulo 31 the two roots
are distinct. Only one factor divides a primitive
vector, so it accounts for the entire norm valuation
at 31. Repeated division stays integral by the
conjugate formula with denominator 31. The two lifts
of each base pair modulo signs give distinct positive
pairs because the base coordinates are nonzero.
Here \(b\) is neither a square nor three times a
square. The same absence of axes holds at each height.

* For \(T(3,4)\) represent \(B=x^2+3y^2\) with
  \(x=2z,\ z,y\) odd. For \(T(1,48)\) use \(y=4z\),
  \(z,x\) odd. In \(\pi^2=-23+12\sqrt{-3}\) the
  imaginary coefficient is divisible by four.
  Thus opposite lifts agree modulo four in the
  first coordinate and modulo eight in the second.
  Both pass or both fail the specified restrictions.
* For \(T(3,8)\) represent
  \(3B=(3v)^2+6(2z)^2\) with \(v,z\) odd.
  Multiplication and division preserve the factor
  three in the real coordinate. In
  \(\pi^2=19+10\sqrt{-6}\) the imaginary coefficient
  is even. The two lifts agree in the real parity
  and the imaginary coordinate modulo four.

Pair the lifts on **all** base solutions before
testing those restrictions. A restriction such as
\(y=4\bmod8\) may change on both lifts at once.
Every new pair contributes zero modulo two.
Since \(31^2=1\bmod16\), the class indicators
also persist. Hence \(M_e(B_j)=M_e(B_{j-1})\bmod2\).

### The full diagonal and the removed slice

For \(D_s\) use
\((2+3\sqrt{-3})^{2j}=a_j+d_j\sqrt{-3}\).
Here \(a_j\) is odd, \(4\mid d_j\), and
\(d_j=4j\bmod8\) by expanding \((-23+12\sqrt{-3})^j\).
The newly primitive positive solutions come from
the two lifts of each positive odd base pair
\(x^2+3y^2=4b\), with first coordinates up to
sign \(a_j x\pm3d_j y\). For even \(j\) their
squares coincide modulo 32. For odd \(j\) the
difference \(12a_jd_jxy\) has valuation four.
Both squares are \(x^2+8\bmod16\), since
\(a_j^2=1\bmod16\). Thus for odd \(j\) the new
parity in either fine child equals the base
diagonal count in the opposite coarse class.

Each coarse diagonal is even here. For
\(b=1,3\bmod8\) the involution preserves the
class and has no fixed pair. For \(b=5,7\bmod8\)
the half-count is
\(\tfrac12\sum_{d\mid b}\chi_{-3}(d)\). This is
zero if any prime factor is inert, and otherwise
even because at least two distinct primes have
odd exponent. This proves
\(D_s(B_j)=D_s(B_{j-1})\bmod2\) and hence equality
of the full fine rows.

Finally remove \(w=31t\). On these labels
\[
 f(31^2N)=f(N)\oplus[N=31z^2\text{ for some }z>0].
\]
The two full answers cancel. The remaining equation
is \(t^2+31z^2=8b31^{2(j-1)}\). Until the base
height both coordinates are divisible by 31.
Scaling preserves the square residue modulo 32.
At the base the variables are odd and prime to
three, exactly as in the [ray proof](quadratic_line_radius_strip_singular_grid_ray.md).
This gives the boxed formula. The two-factor
hypothesis matters for the full diagonal.

## Twelve states and a deterministic bit switch

Use the [class group of discriminant minus 31](quadratic_line_radius_strip_singular_grid_ray.md),
with \(r=(1+\sqrt{-31})/2\), \(r(1-r)=8\) and
\(\mathfrak a=(2,r)\). Track the class modulo
three and an odd residue modulo 16 up to sign.
For an ideal \(I\) prime to \(\bar{\mathfrak a}\)
take \(I^3=(\beta)\). In the component at
\(\bar{\mathfrak a}\), take \(t(I)=\beta^3\bmod16\)
up to sign. This is multiplicative and recovers
the generator on principal ideals because cubing
is its own inverse on the units modulo 16.
In this component \(r=9\bmod16\).

Initialize the state at \((1,9)\). For a factor
\(q=2u^2+uv+4v^2\) put
\[
          t_+=9(u+4v)\bmod16,\qquad t_-=q/t_+\bmod16 .
\]
In fact \(\lambda=2u+v(1-r)\) gives the cube
generator \(r(\lambda/2)^3\), and
\(\lambda/2=u+4v/r=u+4v\bmod16\).
For exponent \(e\) XOR the transitions
\[
   (c,t)\longmapsto(c+e-2k\bmod3,\ t\,t_+^{e-k}t_-^k),
              \qquad 0\le k\le e .
\]
At class zero read out the parity at
\[
       s=(t+2b/t)^2\bmod32,
\]
using the trace of a generator of norm \(2b\).
This uses the sign-free residue modulo 16,
since adding 16 to an odd integer preserves
its square modulo 32.

Suppose there are at least four distinct primes
and one designated anchor has \((2/q)=(2/u)=1\).
Changing its exponent from one to three swaps
the two children of **each** coarse class.
Indeed \(t_+^2=t_-^2=9\bmod16\).
In the binary group algebra of \(C_3\times C_4\),
write \(X\) for the class shift and \(Z\) for a
generator of the odd residues up to sign. At
\(X=1\) each exponent-one factor belongs to
\((1+Z)\), so the product \(F\) vanishes there
because \((1+Z)^4=0\). Thus
\((1+X+X^2)F=0\). Cubing the anchor factor
includes each of its four choices once. It
multiplies the previous product by
\([9](X^2+X)\), giving \([9]F\), where
\([9]\) denotes multiplication by residue nine.
Since \(q^2=1\bmod16\), the trace is multiplied
by nine modulo 16. Its square changes by 16
modulo 32. All wheel symbols stay fixed.

An explicit eligible anchor above \(2^{25}\)
is **33,719,113**, with \((u,v)=(4097,35)\).
Thus after a positive coarse ray sign, the
desired \(N=-1\bmod32\) child can always be
made odd. Choose the lift height after the switch.

## Excluding small prime parts

On the primitive row every marked label is
\(N=pz^2\) with prime \(p=7\bmod24\) and
\(v_p(z)\) even. Since \(31\nmid w\), we have
\((N/31)=-1\). Each form prime \(q\) satisfies
\((q/31)=(-31/q)=1\). If such a prime occurs
only once in \(b\) and divides \(w\), its
valuation in \(N\) is one. This would force
\(p=q\), impossible by the symbol at 31. Thus
every mark is already primitive at all the
exponent-one factors, including every mandatory
random anchor below. For any such \(q\) and also
for 31 we have
\[
        (-p/q)=1,\qquad (q/p)=1,
\]
first reducing \(N=-w^2\bmod q\) and then using
reciprocity with \(p=3\bmod4\).

For a conditional size bound, sample 2,010,000
distinct mandatory form primes uniformly from
\((2^{25},2^{80})\), excluding the fixed switch
anchor. Solve the [existing wheel and ray system](quadratic_line_radius_strip_singular_grid_ray.md)
on a fresh pool of 2,100,000 uniform eligible
primes excluding all anchors, using only independent
columns in the product. Include all anchors in
the residual right-hand side. The following estimate
assumes GRH for the same type of degree-twelve
fields, now also for the character \((q/p)\)
for each possible prime part \(p\le2^{2000000}\).
The cases \(p=2,3,31\) are already impossible.
The character is nontrivial by norm surjectivity
at \(p\) as in the ray argument. Its conductor
bound is smaller than the full wheel's.

With \(x=2^{80}\), the [explicit Chebotarev calculation](quadratic_line_radius_strip_singular_grid_ray.md)
gives a relative error below .0023 for each sign
against a common main term, even after deleting
the full anchor list. The replay gives .002203
as a rounded upper bound, including these deletions.
Thus a prescribed prime part survives the mandatory
anchors with probability at most
\(((1+.0023)/2)^{2010000}\). Sampling without
replacement can only reduce the chance of all
draws landing in the same designated subset.
No independence across tested prime parts is
needed. Taking a union bound gives
\[
 \Pr(\text{some such prime part survives})
 \le 2^{2000000-2010000+2010000(.0023)/.693}
 <2^{-3329}.
\]
The separate deficient-span probability is below
\(2^{-29342}\). Outside these two failures the
constructed odd row has **every marked prime part
larger than \(2^{2000000}\)**. This bound concerns
the random construction. A specific symbolic row
with known parity does not itself certify the
prime-part bound. The upper limit on \(z\) becomes
\(\sqrt{8B_j/2^{2000000}}\), which still permits
very many square cofactors.

Including a possible cube, \(\log_2 b\) is below
325,895,280. There is room for the [height selection](quadratic_line_radius_strip_singular_grid_ray.md)
giving \(2X<8B_j<2^{12}X,\ X=2^{332192807}\).
The modeled sampling cost is at most 346,035,883
expected odd trials, plus the fixed anchor. Direct
anchor sign accumulation takes 4,148,012,933,687
residue symbols in addition to the earlier matrix.
The correction takes at most 97,768,560 state
transitions for the final exponent list. One
can apply the switch to the computed state by a
permutation. The [panel model](quadratic_line_radius_strip_singular_grid_ray.md)
still charges 10.11 and 4.24 ideal transfer days
for the device and external storage. Sampling,
factor certification, signs, elimination arithmetic,
product formation, localization and the eventual
prime proof and independent replay need their own
prices. This fifth bit supplies no measured yield
gain on a proof-sized class.

## Falsification and replay

All 684 small mixed counts matched the binary
reductions. Omitting the mixed term changed 177.
The 18 form primes gave 124 ordinary corrections
and 39 cubed-anchor pairs. Every ray table and
all predicted toggles passed. The first eight
bases were 505, 721, 355, 763, 133, 205, 295 and
535. The fresh second height used 133 and 205.
The cubed row used \(b=1335985=5\cdot7^3\cdot19\cdot41\).
All full, diagonal and primitive parity checks and
all prime-part symbols passed.

| Height | Full visits | Primitive visits | Prime visits | Extra marks | Modulo-64 failures |
| --- | ---: | ---: | ---: | ---: | ---: |
| 0 | 152 | | | | |
| 1 | 4,734 | 4,582 | 897 | 87 | 5 |
| 2 | 23,422 | 22,666 | 2,688 | 346 | 1 |
| 1 with cube | 33,782 | 32,692 | 4,698 | 999 | 0 |

At \(b=7,\ j=1\) the primitive odd classes are
\(\{1,9,17\}\), while the correction gives
\(\{25\}\). The direct use of the correction one
bit deeper also failed on six of the ten ordinary
positive-height rows. These are exact comparisons
at common labels, with no extrapolated success
probability. The next unknown is the mixed term
for paired classes modulo 64, where patterns
inside the old mixed count now affect the answer.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_grid_pair.py
~~~

One low-priority M4 [replay](quadratic_line_radius_strip_singular_grid_pair.py)
used .35 CPU seconds, .37 wall seconds and
45,350,912 bytes peak RSS. No production powers,
large wheel, training, accelerator or cloud use.
