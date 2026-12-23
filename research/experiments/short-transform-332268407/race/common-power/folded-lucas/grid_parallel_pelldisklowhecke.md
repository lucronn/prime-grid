# Compressing the low scales by a norm dilation

The [direct computation](grid_parallel_pelldiskprune.md) has an exact
shortcut in the number of products. For a nonsquare \(n=1\bmod8\)
coprime to three, define
\[
 F_j(n)=\#\{(a,b)>0\text{ odd}:n=a^2+8\cdot4^j b^2\}\bmod2 .
\]
Then
\[
 \boxed{\ \bigoplus_{j=0}^{J}F_j(n)=F_J(9^{2^J-1}n).\ }             \tag{1}
\]
In particular \(F_0(n)\oplus F_1(n)=F_1(9n)\). The larger argument
outweighs the gain from removing a product. The first two scales cost
1.25 units of dense prefix length, and their replacement costs 2.25
units, taking the original scale zero as one unit.

| Top scale \(J\) | Dilation | Original prefix sum | One dilated prefix |
|---:|---:|---:|---:|
| 0 | 1 | 1 | 1 |
| 1 | 9 | 1.25 | 2.25 |
| 2 | 729 | 1.3125 | 45.5625 |
| 3 | 4,782,969 | 1.328125 | 74,733.890625 |

These comparisons use the leading width \(n/(64\cdot4^j)\) before
odd-modulus dissections. The same obstruction applies to other
multipliers, with the precise scope below.
[Replay and reduced controls](grid_parallel_pelldisklowhecke.py)

## Proof of the compression

Write \(w=\sqrt{-2}\) and \(\pi=1+w\), so \(3=\pi\bar\pi\).
The ring \(\mathbf Z[w]\) is norm Euclidean since rounding both
coordinates leaves norm at most \(3/4\). Its only units are \(1,-1\).
Representations of n by \(x^2+2y^2\) have x odd and y even. They have
both coordinates nonzero under the hypotheses. Take one representative
\(\alpha=x+yw\) modulo sign and conjugation.

By unique factorization, the representatives of \(9^k n\) lying
above this one are
\[
 \alpha\pi^{k+t}\bar\pi^{k-t},\qquad -k\le t\le k .
\]
There are no identifications between these choices, since
\(3\nmid n\) and \(\alpha\ne\pm\bar\alpha\).

Modulo \(2^{J+2}\), track the even slope \(s=y/x\).
Multiplication of representatives gives the operation
\[
 s\oplus u=(s+u)/(1-2su).
\]
The slope of \(\pi/\bar\pi=(-1+2w)/3\) is \(-2\). Doubling
a nonzero slope raises its 2-adic valuation by exactly one until
it vanishes, so this element generates all \(2^{J+1}\) even slopes.
Use its exponent \(a\bmod 2^{J+1}\) as the slope index of \(\alpha\).
The representative at shift t has index \(a+t\).
Scale J selects \(v_2(y)=J+1\), the unique order-two slope,
with index \(2^J\).

At \(k=2^J-1\), the shifts visit every index except \(2^J\)
exactly once. There is one hit precisely when \(a\ne0\), equivalently
\(v_2(y)\le J+1\). Summing over representatives modulo two proves (1).

## Which inputs force the cost

Consider a **fixed finite recipe** of tests \(F_J(hn)\) at positive
integer multipliers h and levels \(J\ge1\), with the requirement that
every scale-zero prime is detected by some test. This includes XOR
identities for the low-scale sum. The following argument applies to
termwise identities on representations and to recipes valid over the
whole infinite progression \(K+B(1+15t)\). Special coincidences on
the [finite grid](grid_parallel_pelldisk.md), adaptive rules, and
algorithms computing only selected coefficients are outside this claim.

Take a prime represented with slope \(-2\bmod 2^{J_{\max}+2}\),
where \(J_{\max}\) is the largest level in the recipe. Choose it
coprime to every h. That prime has slope index 1 and hits scale zero.
In the family of multipliers supported on three and five, an odd
exponent of five excludes all representations because five is inert.
An even exponent simply scales both coordinates. An odd exponent of
three gives a norm equal to three modulo eight. Thus the only effective
multipliers are \(9^k\). Hitting index \(2^J\) from 1 requires
\(k\ge2^J-1\). At least one term therefore costs
\(9^{2^J-1}/4^J\ge9/4\) units, exceeding the entire geometric
sum \(4/3\).

For arbitrary h, a hit at \(hn\) comes from multiplying the norm-n
representative by an element \(\beta\) of norm h, allowing conjugation.
Replace the norm-n representative by \(-1+2w\), of the same slope
at this precision. The product retains its slope and the exact
valuation \(J+1\) of the second coordinate. Consequently
\[
 9h=A^2+8\cdot4^J C^2,\qquad A,C\text{ odd},\qquad
 \frac{h}{4^J}>\frac89.                                          \tag{2}
\]
This limits the leading dense-prefix saving to less than
\((4/3)/(8/9)=1.5\) before odd-modulus dissection.

### Existence of prime witnesses

Here \(B=2^m,\ m\ge4,\ K+B\equiv1\bmod8\) and
\(K+B\equiv2\bmod15\). Put \(\ell=\max(m,J_{\max}+2)\).
At every even slope s modulo \(2^\ell\), the norm condition
\[
 x^2(1+2s^2)=K+B\bmod 2^m
\]
has four odd roots modulo \(2^m\) because the quotient is one
modulo eight. Each root lifts to \(2^{\ell-m}\) residue choices
for x at the larger precision, with \(y=sx\bmod2^\ell\).
The conditions modulo 15 are independent and soluble, for example
\(x=0,\ y=1\bmod15\). These are invertible residue classes of
\(x+yw\) modulo \(15\cdot2^\ell\).

By the prime ideal theorem in ray classes, the prime ideals in these
classes have equal asymptotic density. Indeed the ring is principal,
so each ray class specifies the generator residues up to the two units.
Prime ideals of residue degree two contribute only \(O(\sqrt X)\)
up to norm X. Hence each slope occurs infinitely often for prime
norms, even excluding the finitely many primes dividing the multipliers.
Conjugate ideals of a rational prime have opposite slopes and agree
on \(v_2(y)=1\). Exactly half of the even slopes have that valuation,
so scale zero captures asymptotically half the primes for fixed
progression parameters. This gives no numerical frequency estimate
on the actual finite grid.

## Counting a square-residue dissection

One may strip common square divisors of a multiplier before computing.
For n coprime to h, a common divisor d of the two coordinates of
a representation of \(hn\) has \(d^2\mid h\) if d divides h.
Grouping by the exact common part supported on h reduces the sum
to primitive tests at \(h/d^2\). In each primitive test the coordinates
are never both divisible by any prime dividing its multiplier.
Inert factors then exclude the test entirely. Only \(h=1\bmod8\)
can contribute.

For a primitive term write \(F=8\cdot4^J\). Dissect the square lists
by residue modulo \(15h\), taking \(n=17\bmod240\). The number of
pairs of **square values** satisfying
\(a^2+F b^2=hn\bmod 15h\) is \(2c(h)\), where
\[
 c(h)=3^{v_3(h)}
 \prod_{\substack{p^e\parallel h\\p>3}}\frac{\varphi(p^e)}2.       \tag{3}
\]
Here every prime in h splits. To check (3), modulo five there are
two pairs for each nonzero target as the squares are \(0,1,4\).
Modulo three there is one pair for each nonzero target. If \(3^e\parallel h\)
with \(e>0\), take the \(3^e\) unit squares for \(b^2\bmod3^{e+1}\).
The required \(a^2\) is one modulo three, hence a square. For every
other \(p^e\parallel h\), the primitive condition requires a unit
\(b^2\), and \(-F\) is a square modulo \(p^e\) since p splits.
All \(\varphi(p^e)/2\) unit square choices work. The Chinese
remainder theorem multiplies the counts.

For example, the primitive part of \(F_J(9^k n)\), \(k\ge1\), is
\(F_J(9^k n)\oplus F_J(9^{k-1}n)\). Exactly \(9^k\) pairs remain
at the three-part modulus \(3^{2k+1}\). Even allowing cancellation
of nested terms, the detecting primitive product family costs at
least \(9/4\) relative to the equally dissected scale zero.

For the general calculation, \(b^2=1\bmod8\) fixes \(a^2\bmod8F\).
Thus for each pair the product indices can be spaced by \(8F\cdot15h\)
on the norm axis. Use a dense array padded to the same nominal length
for each pair, with N the largest label in the batch. Total slots are
\[
  2c(h)\left\lceil\frac{N}{960\cdot4^J}\right\rceil .             \tag{4}
\]
The original scale zero needs \(2\lceil N/960\rceil\) slots.
Equation (4) assumes the dyadic residue is fixed, even granting that
precision for free if the progression step is shorter. It counts
separate padded products, excluding possible savings by skipping empty
arrays, exploiting sparse supports, or sharing arithmetic across pairs.

For \(h\le71,582,789\), at most five distinct split primes above three
divide h. The six smallest are \(11,17,19,41,43,59\), whose product
is 369,572,401. Therefore \(c(h)/h\ge151200/6263939\), from the
first five. By (2) any universal recipe of such primitive terms can save
at most **62.15 times** in leading widths against the entire original
series after identical dissection. This is a ceiling, with no recipe
shown to attain it.

For arbitrary h, the split primes above three are at least eleven,
so \(\varphi(p^e)/2\ge p^{2e/3}\), and \(c(h)\ge h^{2/3}\).
By (2), the number of slots for a detecting term is greater than or
equal to
\[
 2h^{2/3}\max(1,N/(1080h))\ \ge\ 2(N/1080)^{2/3}.
\]
At the actual largest label \(N>2^{332192808+29}\), this exceeds
\(2^{221461885}\). This bound concerns the equal-width product
model, independent of machine timings.

## Checks

The replay compared packed undilated products to literal dilated
counts at 208 reduced labels through \(J=3\). All 832 cumulative
comparisons agreed. It checked the primitive subtraction for each
positive level as well.

The reduced prime \(23,958,017=2475^2+2\cdot2986^2\) belongs to
the grid \(1+256(1+15t)\) at \(t=6239\). Its slope is \(-2\bmod256\).
At all 198 combinations of \(h=1,9,\ldots,257\) and \(1\le J\le6\),
the literal primitive parity agreed with multiplication of the
primitive norm-h representatives by \(-1+2w\). The square-class
counts matched (3) throughout, including zero for inert factors.
There were 31 hits, with first detecting multipliers \(9,17,57,233\)
at the first four levels.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldisklowhecke.py
~~~
