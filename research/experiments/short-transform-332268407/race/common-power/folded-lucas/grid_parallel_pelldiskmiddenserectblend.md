# Combining three norm series before the shared square test

I tested whether one could combine labels and cancel most terms
before checking any square. Across **262,144 mixtures per screen**
on a 3 by 3 panel, the best cancellation saved 90 of 34,398 terms.
With eight small residue screens it saved two of 294. At prize size,
even with a separate coprime modulus of up to 300 million bits for
each form at each label, **more than \(2^{150900000}\) distinct terms
per selected form** remain after all equal indices cancel.

This rules out expanding the combined remainder list. A direct
coefficient algorithm could avoid building that list.

[One-thread replay](grid_parallel_pelldiskmiddenserectblend.py) ·
[Grid](grid_parallel_pelldiskmiddenserectangle.md) ·
[Earlier Bézout test](grid_parallel_pelldiskmiddenserectbezout.md)

## A single coefficient for several labels

Let \(X(q)=\sum_{x>0,\;x\text{ odd}} q^{x^2}\) and
\(Y_b(q)=\sum_{y>0}q^{by^2}\) for \(b=16,8,48\). At
\(n=1+2^a3^c=1+3t^2\) on this grid set \(C_b(n)=[q^n]XY_b\).
Then
\[
 C_{16}\equiv C_8\equiv C_{48}\equiv\tau(n)/2\pmod2,
 \qquad C_{16}+C_8+C_{48}=3\iff n\text{ is prime}.
\]

Indeed \(n=1\bmod24,\ n=3\bmod5\), so n is a nonsquare.
The [first two ideal counts](grid_circle_sections.md#reading-the-three-norms)
and the [Eisenstein count](grid_parallel_pelldiskmiddenserecttrit.md#common-setup)
give half the number of ideals of norm n for discriminants
\(-4,-8,-3\) respectively. In each case modulo eight forces the
displayed divisibility of the second coordinate. The half-count
can be odd only for one prime at an odd exponent, that exponent
being one modulo four. Conversely that prime must then be one
modulo 24, as all remaining factors form a square, so it splits in
all three fields. This proves the parity statement. Every prime
dividing n splits for discriminant \(-3\), since \(t^{-1}\) is a
square root of \(-3\). Thus \(C_{48}=\tau(n)/2\) exactly. If the sum
is three, all three counts are odd and positive, hence \(C_{48}=1\).
Conversely a prime contributes one to each. In an individual
integer computation \(C_{48}=1\) alone suffices.

For one binary query, choose any odd subset \(J_n\) of these three
forms independently at each selected n. With \(K=\max n\), set
\[
 H(q)=\sum_n\sum_{b\in J_n}q^{K-n}
       \sum_{1\le y\le\lfloor\sqrt{(n-1)/b}\rfloor} q^{b y^2}.
\]
Then \([q^K]XH\) is the XOR of the ordinary parities. A prime times
a square can also contribute to that parity. The
[primitive correction](grid_parallel_pelldiskmiddenserectprimitive.md)
or a final proof is needed for a prime decision. Two terms in H
cancel when their positive remainders \(r=n-by^2\) agree. We can
first discard terms where r fails to be a square modulo any chosen
positive integer coprime to n.

## Optimizing the combination before testing squares

For each distinct r record its incidence vector across the three
forms of each label. The legal selection at one label is
\((s,t,1+s+t)\) over the binary field. The weight of r is therefore
an affine bit \(c_r+v_r\cdot w\) of the vector w of selection bits.
Accumulate \((-1)^{c_r}\) at each \(v_r\). The Walsh transform of
these totals at w gives the number of distinct remainders minus
twice the size of the surviving support. The optimal selection is
available before finding any \(x^2+3y^2\) pair. This optimization
uses \(4^k\) slots for k labels.

The panel uses \(a=6+4i,\ c=5+4j,\ 0\le i,j<3\).
The first three screening primes are 5, 11, 17 and the other five
are 19, 23, 29, 37, 41. The separate optimum chooses the shortest
screened list at each label, independently.

| Screening primes | Separate 48 | Best separate | Combined 48 | Best combined |
|---:|---:|---:|---:|---:|
| 0 | 34,398 | 34,398 | 34,308 | 34,308 |
| 3 | 8,900 | 7,666 | 8,874 | 7,650 |
| 8 | 347 | 294 | 339 | 292 |

For eight primes the optimum was 8 at \((1,0)\) and 16 at the other
eight positions. The replay checks the minima by explicit symmetric
difference, samples other assignments independently and verifies
all aggregate parities against divisor counts. The integer criterion
agreed with FLINT on 205 additional cases including 47 primes.
One low-priority run including all checks took 0.29 CPU seconds.

## Why almost every remainder is unique

Write \(by^2=dY^2\), with \(d=1,2,3\) and \(Y=4y,2y,4y\),
respectively. A collision between lists for n and m gives
\[
                 dY^2-eZ^2=n-m.
\]
There are none for different forms at one label, since \(d/e\)
is then nonsquare. For distinct labels and \(d=e\), factoring the
difference of squares bounds the count by \(\tau(|n-m|)\).

When \(d\ne e\) set \(U=dY,\ V=Z,\ D=de,\ C=d(n-m)\), so
\(U^2-DV^2=C\) with \(D=2,3,6\). Divide by the common divisor g
to get a primitive pair \(u,v\) and signed norm \(h=C/g^2\).
Then v is a unit modulo \(|h|\), so \(uv^{-1}\) is a square root
of D there. There are at most \(2^{\omega(|h|)}\) such roots.
An odd prime away from D gives at most two, primes dividing D
give at most one since D is squarefree, and when \(D=3\) it has no
root modulo four. Use one class when \(|h|=1\).

For a fixed g and root, two positive solutions give a ratio of
\(u+v\sqrt D\) values in \(\mathbb Z[\sqrt D]\) of norm one.
Multiplying by the conjugate shows both numerator coefficients
are divisible by h. A ratio greater than one exceeds two, since
its integral real coefficient is at least two. All these values
lie between one and \(2^{166138756}\) because
\(n,m<2^{332277508}\). Thus fewer than \(2^{28}\) occur per class.
Multiplication over prime powers gives
\(\sum_{g^2\mid C}2^{\omega(|C|/g^2)}=\tau(|C|)\).

For \(n=1+2^A3^B u,\ m=1+2^A3^B v\), the distinct grid
multipliers satisfy \(|u-v|<6^{4\cdot8191}<2^{84694}\).
Consequently
\[
 \tau(|C|)\le 2(A+1)(B+1)\tau(|u-v|)<2^{84750}.
\]
Every pair of lists intersects in fewer than \(2^{84778}\) places.
Even using all three forms at all labels gives fewer than \(2^{28}\)
lists. Each loses fewer than \(2^{84806}\) terms to every other
list combined. The same bound holds after arbitrary deletions.

## How many terms pass local square tests?

Write \(Y_0=\lfloor\sqrt{(n-1)/b}\rfloor\ge2^{166096403}\).
Fix any integer \(1\le M\le2^{300000000}\) coprime to n for this
list. Write R for the product of its distinct odd prime divisors.
Count y for which \(n-by^2\) is a **nonzero** square at every prime
of R. Such squares lift to all powers. The remainder is already
one modulo eight, so it also passes every power of two.

Let \(f_p(y)\) be this local indicator with mean \(\rho_p\).
When \(p=3\), the class zero works since \(n=1\bmod3\).
At \(p\ge5\) the quadratic character sum of \(n-by^2\) has absolute
value one and there are at most two zeros. Thus
\(\rho_p\ge(1-3/p)/2\) and always \(\rho_p\ge1/5\).

At a nonzero frequency the normalized Fourier coefficient is at
most \((\sqrt p+1)/p\). If \(p\mid b\) the function is constant.
Otherwise write the indicator as half of one plus the quadratic
character minus the zero indicator. Inserting the quadratic Gauss
sum for the character and completing the square in y turns its
unnormalized transform at a into a unit sign times
\[
       \sum_{z\bmod p}^{*} e_p(nz+a^2/(4bz)).
\]
Here \(e_p(x)=\exp(2\pi i x/p)\). The
[Weil bound for Kloosterman sums](adjacent_mirror.md)
is \(2\sqrt p\). The two possible zeros cost at most two more before
halving. The replay also checks the inequalities by numerical
Fourier transforms on 3,099 reduced inputs.

The main term for the count is \(Y_0\prod\rho_p\).
Group nonzero frequencies by reduced denominator \(s\mid R\).
The additive phases summed over the interval have total absolute
value at most \(s(1+\log s)\) over frequencies at that denominator,
by the geometric sum estimate \(s/(2\min(a,s-a))\).
Using the nonzero Fourier bound for primes dividing s and the
mean for the rest, then summing over s, bounds the error by
\[
 (1+\log R)\prod_{p\mid R}(\rho_p+\sqrt p+1)
 \le (1+\log R)\sqrt R\prod_{p\mid R}(1+2/\sqrt p).
\]
The replay counts 82,025 primes through \(2^{20}\), and at most
15,000,000 larger primes can fit. Using \(1/5,3\) for the small
primes' density lower bound and error factor, then
\((1-3/2^{20})/2,1+2/1024\) above the cutoff, gives
\[
 \log_2(\text{main term})>150905884,\qquad
 \log_2(\text{error bound})<150172260.
\]
Even subtracting the error and all possible overlaps leaves more
than \(2^{150900000}\) terms unique to this list. This estimate
allows different moduli at every label and form. It addresses
whole lists filtered by quadratic residuosity. It leaves open
evaluation through a different representation of the coefficient.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddenserectblend.py
~~~

