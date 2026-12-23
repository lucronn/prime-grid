# What level 13 can read from the shifted Prime Grid

Use \(p=110564921,\ P=2^p-1,\ s=111062969,\ H=2^s\) and
\(N=H(aP)^2-1\) for the [shifted midpoints](grid_record_neighbor.md).
Every midpoint here is three modulo six, so \(N=23\bmod24\).
Work with series modulo two and put
\[
 \Delta=\eta(\tau)^{24},\qquad \Delta_{13}=\eta(13\tau)^{24},
 \qquad B=\eta(\tau)^{12}\eta(13\tau)^{12}.
\]
The seed \(d=3\) in the trace test needs \((N\mid13)=-1\).
For those labels the individual coefficient satisfies
\[
              b(N)=[q^N]B=\tau(N)/2\bmod2,                    \tag{1}
\]
where \(\tau(N)\) counts positive divisors. Every prime has bit one.
A composite with bit one has form \(\ell m^2\) with \(\ell\) prime
and \(v_\ell(m)\) even.

The desired bit is \([q^{H(aP)^2}]qB\). Replacing the factor \(q\)
by \(\Delta\) counts all odd square shifts at once. This **entire
strip has parity zero** for every label. More generally, for every
polynomial \(R(\Delta,\Delta_{13},B)\) with zero constant term
and total degree at most \(H/6\),
\[
     [q^{H(aP)^2}]R=c_R\,f(a^2)f(P^2)\bmod2.                 \tag{2}
\]
The coefficient \(c_R\) is computable in time linear in the bit
length of each monomial's degree by the binary recurrence below.
The single common bit \(f(P^2)\) is unknown. The [replay](grid_record_eta23.py)
evaluates \(f(a^2)\) on every one of the 316,736 labels left by
the [extended viewer screen](grid_record_extension.md).

| Midpoints | All probes forced zero | Depend on common bit | Total |
|---|---:|---:|---:|
| \((N\mid13)=-1\) | 157,278 | 15,901 | 173,179 |
| Other labels | 130,259 | 13,298 | 143,557 |
| Total | 287,537 | 29,199 | 316,736 |

Thus these polynomials give at most one independent answer across
the grid. The table supplies **no primality rejections**.
The individual bits in (1) remain open. A matched example below
shows why the distinction matters.

## The individual bit

The discriminant \(-52\) has two reduced primitive forms
\([1,0,13]\) and \([2,2,7]\). For odd \(n=3\bmod4\) prime to 13,
the principal form cannot represent \(n\) by reduction modulo four.
Every ideal of norm \(n\) in \(\mathbf Z[\sqrt{-13}]\) therefore
corresponds to a representation by the second form up to simultaneous
sign, by the form–ideal correspondence. The only units are \(\pm1\).

The equation \(2x^2+2xy+7y^2=n\) is equivalent to
\(X^2+13Y^2=2n\) via \(X=2x+y,\ Y=y\). Both coordinates are odd
and nonzero. Thus the number of positive pairs is
\(\tfrac12\sum_{d\mid n}(\frac{-52}{d})\).
For \((n\mid13)=-1\) the character at \(n\) is one, so
complementary divisors have the same sign. Dividing by two and
reducing modulo two gives the divisor-pair parity.
Finally \(B^2=\Delta\Delta_{13}\) and
\(\Delta=\sum_{x>0\ {\rm odd}}q^{x^2}\bmod2\) by Jacobi's identity.
Frobenius gives exactly the positive-pair count at \(n\).
This proves (1). The same character condition fails for
\(n=3\bmod4\) prime to 13 with \((n\mid13)=1\), when the count
is always zero.

## A short recurrence for complete strips

Set \(t=(\eta(13\tau)/\eta(\tau))^2\). In characteristic two,
\(t=q\prod_{13\nmid j}(1+q^{2j})^{-1}\) has only odd powers. Use
\[
              \Delta=\frac{t}{(1+t)^6(1+t+t^2)^4},\qquad
              B=t^6\Delta,\qquad \Delta_{13}=t^{12}\Delta .
\]
For a finite check of the first identity multiply it through by
\(\Delta(1+t)^6(1+t+t^2)^4\). All \(\Delta^2 t^i\), \(0\le i\le14\),
are holomorphic eta products of weight 24 and level 13 with trivial
character. The right side \(t\Delta\) has weight 12, so multiply
by \(E_4^3=1\bmod2\). The level index is 14 and the Sturm bound
is 28. The replay verifies the cleared identity through that degree.

Let \(U_m\) keep multiples of \(m\) and divide the exponents by
\(m\). For powers of two it acts identically on series expanded in
\(t\) or \(q\), since \(U_2(t^{2j})=t^j,\ U_2(t^{2j+1})=0\).
For a monomial \(R=\Delta^i\Delta_{13}^j B^k\) put
\(w=i+j+k>0,\ \alpha=i+13j+7k\). Take
\(r=\lceil\log_2(6w)\rceil,\ h=2^r\), so \(r\le s\). Then
\[
 R=\frac{A(t)}{(1+t^3)^h},\qquad
 A(t)=t^\alpha(1+t)^{h-6w}(1+t+t^2)^{h-4w}.
\]
The numerator has zero constant term and degree at most \(3h-w\).
Writing \(G=t/(1+t^3),\ F=t^2/(1+t^3)\), this gives
\[
          U_h R=([t^h]A)G+([t^{2h}]A)F,\qquad
          U_2G=F,\quad U_2F=G .                               \tag{3}
\]
Swap the two coefficients if \(s-r\) is odd. The resulting
coefficient of \(G\) is \(c_R\). Extend linearly to polynomials.

To compute \([t^n](1+t)^u(1+t+t^2)^v\), remove the low bits of
\(u,v\). Each term \(t^b\) in the product of the two low-bit
factors sends the target to \((n-b)/2\) if it is a nonnegative
integer. XOR repeated targets. Since \(0\le b\le3\), only a
bounded number of successive indices occur in any layer. This
evaluates (3) without forming the high-degree polynomial.
For \(R=B\Delta\), \(U_{16}R=G\), so \(U_H R=F\) since \(s\)
is odd. For \(B\Delta_{13}\) the final result is \(G\).

## What remains at square indices

Write \(\theta_{a,b,c}=\sum_{x,y\in\mathbf Z}q^{ax^2+bxy+cy^2}\).
Taking the integer differences and halves before reduction gives
\[
 G=\frac{\theta_{1,0,26}-\theta_{3,2,9}}{2},\qquad
 F=\frac{\theta_{2,0,13}-\theta_{5,4,6}}{2}\pmod2 .              \tag{4}
\]
The forms on the right have weight one, level 104 and character
\((\frac{-104}{\cdot})\). Multiply by
\(\theta_{1,0,26}^{23}=1\bmod2\) to reach weight 24 and trivial
character. On the left use \(U_{16}(B\Delta),U_{32}(B\Delta)\).
Each \(U_2\) step at this weight agrees modulo two with the ordinary
Hecke operator \(T_2\) at level 13, since its second term has factor
\(2^{23}\). Thus these are reductions of weight-24 forms at level
13. The level-104 index is 168, giving Sturm bound 336. The replay
checks (4) through degree 1,024.

Both forms in \(F\) take only nonsquare residues or zero modulo
13. For the second use
\(5(5x^2+4xy+6y^2)=(5x+2y)^2+26y^2\).
If a value is divisible by \(13^2\), both coordinates are divisible
by 13. Removing all such powers proves \([q^{t_0^2}]F=0\) for
every positive \(t_0\).

For the other component let \(f(n)=[q^n](G+F)\bmod2\).
The six reduced primitive forms of discriminant \(-104\) are
\([1,0,26],[2,0,13],[3,\pm2,9],[5,\pm4,6]\).
Their class group is cyclic of order six. A character of order
three is trivial on the first two classes. Its values on each
conjugate pair of the others add to \(-1\). Thus the sum of (4)
is the reduction of the ideal theta series weighted by that
character. In particular \(f\) is multiplicative.

At inert primes an even power gives one ideal. At the two ramified
primes the ideal class has order dividing two and also gives one.
For a split prime \(\ell\) the Euler factor is
\(((1-\xi X)(1-\xi^{-1}X))^{-1}\), with \(\xi\) the character
of a prime ideal above \(\ell\). At even powers the coefficients
are odd if \(\xi=1\). Otherwise they follow the sequence
\(1,-1,0\) repeating before parity reduction. Consequently
\(f(t_0^2)=0\) precisely when some split prime in a class with
leading reduced coefficient three or five has
\(v_\ell(t_0)=1\bmod3\). The replay determines the class by
reducing \([\ell,2b,(b^2+26)/\ell]\) for \(b^2=-26\bmod\ell\).

Every prime divisor of \(P\) is one modulo \(2p\) since \(p\)
is prime and odd. All present labels are multiples of three
with \(a/3<2p+1\), so \(\gcd(a,P)=1\).
At \(t_0=aP\) the \(F\) term vanishes and the \(G\) term is
\(f(a^2)f(P^2)\), proving (2). This computation requires only
small factorizations of \(a\). The SHA-256 of the 29,199 labels
with \(f(a^2)=1\) in increasing little-endian uint32 order is
**7c5a424dd5a75a166b38391de1394319b8a069af527fa137ddecef58d3711a74**.

## A prime and a composite with identical complete probes

For a smaller case take \(p=29,\ s=57\). Both labels have
\(v_3(a)=1\), \((N\mid13)=-1\), and pass trial division through
1,073,676,289. The prime three is represented by \([3,2,9]\),
so both have \(f(a^2)=0\).

| \(a\) | \(N\) | Every complete probe in (2) | Individual bit |
|---:|---:|---:|---:|
| 141 | 825824427679811527398591778647202332671 | 0 | 1 |
| 363 | 5473470097627940503686184803609637552127 | 0 | 0 |

The first is prime and gives the pair
\(X=313904764693309225,\ Y=11271305702665869297\).
The second is the product of primes
\(2182897953936952177\) and \(2507432877362085194351\).
The replay also checks 3,781 individual parities against divisor
counts and 83 complete probes against literal polynomial products.
It used about 0.44 CPU seconds on one low-priority thread.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_record_eta23.py
~~~
