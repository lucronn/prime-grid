# Square-root boundaries in the high-valuation tail

Take the [unfolded strict divisor count](proth_diffusion_unfold.md)
\[
 i^2+mv=c4^h,\qquad i,m,v>0,\qquad v>4m,\qquad
 v-4m\equiv\pm1\bmod32,\qquad c=1,3,5,7.
\]
At \(h=83048201\), the two highest possible values of \(\nu_2(i)\)
give the following exact parity bits by reusing the
[earlier square roots](proth_diffusion_triangularpair.md).

| \(\nu_2(i)\) | \(c=1\) | 3 | 5 | 7 | mask |
|---:|---:|---:|---:|---:|---:|
| 41,524,099 | 0 | 1 | 1 | 0 | 28 |
| 41,524,100 | 0 | 1 | 0 | 1 | 88 |

Both masks have even weight. The full tail \(\nu_2(i)\ge r\)
admits a polynomial-time calculation in \(h\) whenever
\(h-2r-1\le A\log_2 h\) for fixed \(A\). This covers a growing
number of valuation levels. The replay checks the method at small
sizes and reuses only the two displayed levels at prize size.
[Replay](proth_diffusion_squarerange.py)

The range of this method is constrained by distinct irrational
boundaries. Write \(k=h-2r-1\). At fixed \(c\) and \(k\ge2\)
every possible odd-index boundary has a distinct squarefree part.
When \(h\) is odd, only \(O(2^{k/3})\) of these can recur anywhere
else in the entire tail, even across different \(c\). The exponent
\(1/3\) is sharp. At \(k=16\) all 23,269 admissible boundaries
for \(c=3,5,7\) were unique across the four heights and all levels.

## Residue calculation

Assume \(h\ge4\). Oddness of \(v\) implies
\(\nu_2(m)=2\nu_2(i)\) when \(\nu_2(i)<h\). Larger valuations
would force \(4^h\mid m\), contradicting \(4m^2<c4^h\).
The same inequality gives \(2\nu_2(i)\le h\).
For an exact valuation \(r\ge2\), write
\(i=2^r w,\ m=4^r n\), with both \(w,n\) odd. Then
\[
 w^2+nv=c4^{h-r},\qquad v\equiv\pm1\bmod32,\qquad v>4^{r+1}n.
\]
Thus \(n<2^k\sqrt c\) and \(w>0\) satisfies
\[
 w^2\equiv c4^{h-r}\pm n\bmod32n,\qquad
 w\le B=\left\lfloor 2^r\sqrt{c4^{k+1}-4n^2}\right\rfloor .
\]
Equality in the original strict square bound would give even \(v\),
so the floor is safe. This form also covers \(k=-1\).

Reduction modulo eight requires \(n\equiv\pm1\bmod8\).
For each such \(n\) exactly one sign yields a square modulo 32
and the permitted \(w\) are \(\pm e\bmod16\) for one
\(e\in\{1,3,5,7\}\). Retain \(c4^{h-r}\) in this test, since
it can be 16 modulo 32 at \(h=4\). The first small control exposed
that exception. For every root \(x^2\equiv c\bmod n\) choose
\(a\in(0,16n)\) by
\[
             a\equiv e\bmod16,\qquad a\equiv 2^{h-r}x\bmod n .
\]
The solutions are precisely the disjoint pairs \(a,16n-a\) modulo
\(16n\). Each complete period contributes even parity. Put
\(b=B\bmod16n\). The contribution of a pair equals
\([a\le b]+[16n-a\le b]\) in characteristic two.

For the target table take \(r=41524099+j\), \(j=0,1\),
and \(t=4^j n\). The earlier square-root table gives
\(\lfloor 2^{41524100}\sqrt{16c-t^2}\rfloor\bmod64t\).
Shifting that residue right by \(j\) bits suffices to recover
\(b\). Exactly the nine listed residue tests are used.

## Cost of a complete tail

Increase \(r\) by one per level, reducing \(k\) by two. The total
number of odd \(n\) to consider is \(O(R)\) for \(R=1+2^k\)
at the initial level. A sieve supplies prime divisors. Modulo
each odd prime power dividing \(n\), \(c\) has at most two
roots. For \(p=c\) there is one root modulo \(p\) and none
modulo \(p^2\). All other roots lift uniquely. The total number
of Chinese remainder pairs is \(O(R\log(2R))\) by the sum of the
divisor function. The method uses \(O(R)\) integer square roots
on \(O(h)\)-bit inputs. Even finding the prime residue roots
by trial gives polynomial bit cost when \(R\le 1+h^A\).
The replay uses FLINT modular square roots and explicit lifting.
This bound leaves the work exponential in \(k\) for the lower
valuation levels.

## Distinct radicals within a level

For \(k\ge2\), factor \(c4^k-n^2=u y^2\) with \(u\) squarefree.
Then \(u\equiv7\bmod8\), and \(y\) is odd. Suppose
\[
 n^2+u y^2=c4^k,\qquad n'^2+u y'^2=c'4^{k'},\qquad k,k'\ge2
\]
with \(n,n',y,y'\) odd. Put \(l=\min(k,k')\). One can choose
the sign of \(y'\) so that
\[
 2^{2l-1}\mid n y'-n'y,\qquad
 2^{2l-1}\mid nn'+u yy'.
\]
Indeed the product of the two choices of the first difference
is divisible by \(4^l\), and one choice has valuation one.
The second divisibility then follows by multiplying by \(y\)
and using the first. The norm identity gives integers \(a,b\)
with
\[
       a^2+u b^2=4cc'4^{|k-k'|},\qquad
       b=(n y'-n'y)/2^{2l-1}.                         \tag{1}
\]
For distinct positive pairs \(b\ne0\). Equal ratios would imply
\(n/n'=2^{k-k'}\sqrt{c/c'}\), forcing \(c=c'\), \(k=k'\)
and \(n=n'\).

At \(c=c'\) and \(k=k'\), both \(a,b\) must be even since two
odd entries would give zero modulo eight. Divide by four to get
\(A^2+u B^2=c^2\). Modulo eight this requires \(4\mid B\).
Then \(u B^2\ge112>c^2\), a contradiction. This proof uses
only oddness of \(n\), before the congruence filters.

## Cross-level collisions for odd \(h\)

Let \(k\ge2\) be the initial level. Any repeated \(u\) must
also occur for a height \(c'\) at some even \(k'\le k\).
The case \(k'=0\) contributes only a bounded number of possibilities.
Equation (1) bounds the number of possible \(u\) at a given \(k'\ge2\)
by \(O(2^{k-k'})\), since \(a\) determines \(u\) as the squarefree
part of the positive difference \(4cc'4^{k-k'}-a^2\).
The available \(n'\) also give a bound of \(O(2^{k'})\).

Squaring \(n'+y'\sqrt{-u}\) and dividing by two gives the
odd coefficients \(n''=n'^2-c'2^{2k'-1}\), \(y''=n'y'\),
of norm \(c'^2 4^{2k'-1}\). Apply (1) again with this second
representation, taking absolute values first. The two levels
\(k\) and \(2k'-1\) have opposite parity. Equal ratios are
impossible by the oddness of \(n,n''\) and the two norm equations.
Hence the number of repeated \(u\) at this \(k'\) is at most
\[
 O\left(\min\{2^{k'},2^{k-k'},2^{|k-2k'+1|}\}\right).
\]
Sum the first bound up to \(k/3\), the third between \(k/3\)
and \(2k/3\), and the second thereafter. The geometric sums
give \(O(2^{k/3})\). Each \(u\) occurs at most once per height
in the initial level.

For sharpness choose \(c=c'=1\), even \(k'\ge4\) and \(k=3k'-2\).
Every \(n'<2^{k'}\) with \(n'\equiv\pm1\bmod8\) passes the residue
filter. Cubing \(n'+y'\sqrt{-u}\) and dividing by four gives
a representation at level \(k\) with
\[
                n=|n'^3-3n'4^{k'-1}|\equiv\pm1\bmod8 .
\]
It has the same squarefree part. The lower-level uniqueness result
makes these \(\Omega(2^{k/3})\) distinct examples.

For each \(c=3,5,7\), the primes \(n\equiv1\bmod8c\) below
\(2^k\) pass the filter by quadratic reciprocity. The prime number
theorem for this fixed progression gives \(\Omega(2^k/k)\)
admissible indices. Even after removing every repeated radical,
that order of distinct square roots remains. This limits reuse by
matching rational multiples of square roots. An algorithm for the
combined parity could use different identities.

## Controls

The replay checks 512 congruence systems against direct enumeration,
12 exact valuation masks against the original \(i,m,v\) inequalities
at \(4\le h\le9\), and the cubing construction at \(k=10,16\).
For each entry below, the first number is the admissible count and
the second is the number unique across the entire tail.

| \(k\) | \(c=1\) | \(c=3\) | \(c=5\) | \(c=7\) |
|---:|---:|---:|---:|---:|
| 4 | 4 / 2 | 2 / 2 | 2 / 2 | 4 / 4 |
| 8 | 64 / 62 | 33 / 33 | 35 / 34 | 54 / 54 |
| 10 | 256 / 251 | 115 / 115 | 128 / 127 | 202 / 202 |
| 12 | 1024 / 1022 | 432 / 432 | 477 / 477 | 746 / 745 |
| 14 | 4096 / 4095 | 1607 / 1607 | 1779 / 1779 | 2792 / 2791 |
| 16 | 16384 / 16364 | 6041 / 6041 | 6722 / 6722 | 10506 / 10506 |

The low-priority replay used 0.649 internal CPU seconds, 0.88 elapsed
seconds and 55,246,848 bytes peak resident memory. Exploratory runs
were additional. GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_squarerange.py
~~~
