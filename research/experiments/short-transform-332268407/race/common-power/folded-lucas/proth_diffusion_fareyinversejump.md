# Inverse jumps from the built-in quadratic root

A single search over continued-fraction denominators can test many final
translations across a whole interval of labels. Two congruences select
a label and a translation class. An ordinary square-root bound then
leaves at most one translation in each class.

On 96 reduced labels this cut the time for the same search from
0.1611 to 0.0086 CPU seconds, including row generation and matching
the baseline's separate gcd information. The 794,082 shifts gave
one entry with positive score in the prescribed band and **zero**
mixed hits. Two deliberately selected positive controls worked.
At prize size a uniform eligible denominator row hits a mixed state
with probability below \(2^{-58\,642\,614}\), even granting every
allowed translation and every screened label for free.
[Replay](proth_diffusion_fareyinversejump.py)

## Starting outside the band

For the [quadratic pool](proth_diffusion_fareypool.md) write
\[
 S_i=2^u s_i,\quad s_i=F+6i,\quad n_i=1+58S_i^2,\quad
 \omega_i=58 S_i,\quad \omega_i^2=58(n_i-1).
\]
Drop the index in single-label formulas. For \(w=2x-1\bmod n\)
put \(r\) equal to the centered residue of \(x(x-1)\) and
\(D=1+4r\equiv w^2\bmod n\). Let \(X=1+4R\). A mixed hit has
\(D=j^2\le X\) and \(w\ne\pm j\bmod n\). The
[direct test](proth_diffusion_fareycold.md) then gives a proper
factor by \(\gcd(w-j,n)\). Only \(0\le r\le R\) can supply such
a square.

Start at \(w=\omega\). Its centered score is \(r=-(n+59)/4\)
for the inputs here. Allow an unrestricted excursion, applying
translations and modular inversions with no intermediate band
condition. Their composite is fractional linear with determinant
\(\pm1\). Evaluate the composite directly when its denominator is
a unit. Intermediate inversions with a nonunit denominator could
separately disclose a factor. Negating the top row to normalize
the determinant preserves the score and the mixed test.

For \(ad-bc=1\) write
\[
 w=\frac{a\omega+b}{c\omega+d}\pmod n,\qquad
 C=58ac+bd,\qquad L=58c^2+d^2.
\]
Multiplying by \(d-c\omega\) gives \(Lw=C+\omega\bmod n\). Thus
\[
        DL^2=C^2-58+2C\omega+k n                                  \tag{1}
\]
for an integer \(k\). It cannot be zero. Modulo four this would
require \(L^2=C^2-2\bmod4\), impossible. In particular no point
anywhere in the band can be reached if
\[
 C^2+58+2|C|\omega+XL^2<n .
\]
For coefficients bounded by \(H\), both \(|C|\) and \(L\) are
at most \(59H^2\). The exclusion holds for \(n>232\) and
\(H\le(n/X)^{1/4}/64\), since \(\omega<8\sqrt n\). At
\(M=2u+1=332\,192\,807\), \(F=3073\), \(n>2^{M+28}\), and
\(R=2^{166\,096\,380}\), this excludes all heights through
\(2^{41\,524\,107}\). For an exact root it excludes heights
through \(2^{83\,048\,202}\). These are coefficient bounds.
One large partial quotient can already exceed them.

## A search across all final translations in a bounded range

Take positive coprime \(c,d\), any particular solution
\(a_0d-b_0c=1\), and \(C_0=58a_0c+b_0d\). The possible top
rows are \((a_0+zc,b_0+zd)\), giving
\(C=C_0+zL\) and adding \(z\) to the output. The search covers
\[
   |C|\le\sqrt n,\qquad L^2 X\le 16n,\qquad
   1\le D\le X<\sqrt n/5,\qquad \gcd(L,n)=1.
\]
An excluded nonunit \(L\) already yields a factor when \(1<L<n\).
The direct baseline keeps these factors separately. For each
label, \(X\) and the row limit may depend on \(n\).

By (1), \(-16\le k\le32\) since
\(-16n<C^2-58+2C\omega<(1+2\sqrt{58})n\).
Also \(k\equiv L^2-C^2+2\bmod4\). If \(L\) is even, \(d\)
and \(C\) are both even. Thus \(k\equiv2,3\bmod4\), leaving
24 possible values. Define
\[
              g=\gcd(L,58),\qquad m=L/g.
\]
At each prime dividing \(g\), \(d\) is divisible by the prime
and \(c\) is a unit, so that prime occurs in \(L\) exactly once.
The form \(58c^2+d^2\) is nonzero modulo three for primitive
rows. Hence \(m\) is coprime to \(6\cdot58\), and \(m>1\)
since \(L\ge59\). The determinant identity
\[
        C^2+58=(58a^2+b^2)L
\]
makes \(C\) a unit modulo \(m\).

**First congruence, choosing the label.** Modulo \(m\),
\(58n=(\omega+C)(\omega-C)\), so both factors are units.
Multiplying the right side of (1) by 58 gives
\[
           0\equiv(\omega+C)(k\omega+(116-k)C)\pmod m.
\]
This forces both \(k\) and \(58-k\) to be units modulo \(m\).
Otherwise at a prime dividing \(m\) one gets either \(116C=0\)
or \(\omega+C=0\). Therefore
\[
       58\cdot 2^u(F+6i)=\omega
         \equiv C_0(k-116)k^{-1}\pmod m .
\]
There is only one progression of labels for the whole family of
translations. Conversely, on this progression \(\omega+C\)
and \(\omega-C\) are units modulo \(m\), so \(n\) is a unit
modulo \(L\).

**Second congruence, choosing the shift.** Put
\(E=C_0^2-58+2C_0\omega+k n\). Equation (1) requires
\(E+2zL(C_0+\omega)\equiv0\bmod L^2\). Since
\(\gcd(2(C_0+\omega),L)=g\), require \(gL\mid E\) and take
\[
         z\equiv-\frac{E}{gL}
                \left(\frac{2(C_0+\omega)}g\right)^{-1}\pmod m .
\]
Both congruences work with \(n,\omega\) reduced modulo \(L^2\).
They use no factorization of \(L\).

**Endpoint calculation.** Intersect \(|C|\le\sqrt n\) with
\[
  \sqrt{(58-k)n+L^2}\le C+\omega\le
          \sqrt{(58-k)n+XL^2}.
\]
In the intersection \(2(C+\omega)>12\sqrt n\). The width
is less than \(XL^2/(12\sqrt n)<L^2/60\). The step between
possible \(C\)'s is \(Lm=L^2/g\), strictly larger. At most one
choice remains. Evaluate (1) and require \(D=1\bmod4\),
then check whether it is a square giving a mixed state.

## Why uniform rows have negligible coverage

Each mixed hit gives a positive factor pair
\[
    (\omega+C-jL)(\omega+C+jL)=(58-k)n=q n,\qquad 26\le q\le74.
\]
Both factors are below \(13\sqrt n\) since \(jL\le4\sqrt n\).
Their gcds with \(n\) are proper because \(L\) is a unit and
the state is mixed. The product of these gcds is at least
\(n\) by prime valuations. In particular \(n\) has a divisor
between \(\sqrt n/13\) and \(\sqrt n\), by taking a complementary
divisor if necessary.

For a fixed label there are at most
\(\sum_{q=26}^{74}\tau(qn)\le245\tau(n)\) choices of factor pair.
Each pair determines \(C\) and \(P=jL>0\). For each \(L\mid P\)
there is at most one positive primitive bottom row. Indeed,
\(Cc+d=aL\). Two rows with the same \(C,L\) would have
\(L\mid c_1d_2-c_2d_1\). Its magnitude is at most \(L/\sqrt{58}\)
by the determinant bound applied to \((\sqrt{58}c_i,d_i)\),
so it vanishes. Primitivity and positivity give identical rows.

For every [24-bit survivor](proth_diffusion_fareydouble.md),
\(\tau(n)\le2^{13\,841\,369}\) by counting prime factors with
multiplicity and using \(n<2^{332\,192\,870}\).
Also \(P\le4\sqrt n<2^{166\,096\,437}\). Each of the 6,542
primes through \(2^{16}\) gives fewer than \(2^{28}\) exponent
choices for a divisor of \(P\). The larger primes contribute at
most \(\lfloor166\,096\,436/16\rfloor\) factors counted with
multiplicity. Hence \(\tau(P)<2^{10\,564\,203}\).
Even a union bound over all \(2^{26}\) labels with those
survivor bounds gives fewer than \(2^{24\,405\,606}\)
successful rows.

Draw uniformly among positive primitive rows through the length
limit for the largest label at the stated target radius, allowing
each row all eligible labels and translations. The square
\(1\le c,d\le Z=2^{41\,524\,111}\) lies under even the smallest
label's length limit since \(L\le59Z^2\). More than \(Z^2/4\)
pairs are primitive by subtracting at most
\(Z^2\sum_{a\ge2}a^{-2}<3Z^2/4\). This gives over
\(2^{83\,048\,220}\) eligible rows and the probability bound
\(2^{-58\,642\,614}\). Even \(2^{100}\) uniform draws leave an
exponent of \(58\,642\,514\). A sampler with a conditional
point-mass cap \(2^b\) times the uniform mass loses another
\(b\) bits by the same union bound.

This counts mixed hits only. It allows every final shift in
the displayed range, and leaves open predictors concentrating
on successful rows, larger ranges, other starting residues and
algorithms summing over rows. A nonunit denominator is a direct
gcd opportunity with a different incidence.

## Replay and costs

The direct implementation constructs the modular inverse for
each admissible row and label and tests every allowed shift by
centering \(x(x-1)\) on the nonnegative side. The transposed
implementation generates rows independently, solves for labels
and shifts, and uses ordinary integer endpoints. Both produced
identical sets of \((c,d,i,z,r,w)\) with \(0\le r\le R\).
Each reduced run used sixteen labels and the largest integer
radius with \(n>(5(1+4R)+1)^2\).

* For \(F=7,\ u=2,\ldots,7\) the direct run saw 5,724
  row-label pairs and tested 794,082 shifts. Transposition needed
  507 rows across the six runs, 831 initial congruence visits,
  467 surviving shift classes and nine final checks. The only
  band entry had nonsquare \(D\). The row gcd alone found
  factors on 37 of 96 labels. The direct pass took 0.161134 CPU
  seconds. The transposed pass took 0.006917 plus 0.001697
  for a separate sweep matching all row gcd exclusions, about
  18.7 times faster for this particular search.
* Exploratory testing at \(u=1,\ldots,6\) over single labels
  \(s=1,7,\ldots,2995\) with \(n\ge2000\) checked 663,118
  unit denominator rows in 1.028 CPU seconds. It gave 114
  nonnegative band entries and two mixed examples. The two
  positive controls below were selected from that scan.
* For \(u=1,\ F=61\) and \(1807\) the two control intervals
  gave 231,793 direct shifts and two mixed hits. The direct
  search took 0.041410 CPU seconds. The transposed search
  took 0.001172 plus 0.000406 for the separate gcd pass.
  Each mixed hit occurred on a label missed by that gcd pass.
  These low exponents illustrate the quadratic identity outside
  the target Proth size regime.

| \(n\) | Bottom row | \(z\) | \(w\) | \(j\) | \(\gcd(w-j,n)\) |
|---:|---|---:|---:|---:|---:|
| 863,273 | (1, 8) | 3 | 56,669 | 1 | 457 |
| 757,537,769 | (2, 1) | −15 | 751,036,184 | 45 | 6,991 |

For \(u=166\,096\,403\) the two modular stages ran on all raw
labels for the 4,096 rows \(c=1,\ 65536\le d<69632\).
Here \(m>2^{26}\). The first congruence gave 4,215 visits
and the second left 1,347 distinct labels. Direct substitution
modulo \(L^2\) verified each surviving congruence. These are
preliminary candidates from the raw pool. The modular stages
used 0.093021 CPU seconds. The subsequent [full-size interval
check](proth_diffusion_fareyjumpclip.md) ruled out all 1,347
matches. The separate [denominator gcd sweep](proth_diffusion_fareyjumprows.md)
found 385 additional verified composites.

The final low-priority single-thread M4 replay used 0.363972
internal CPU seconds, 0.59 elapsed, 0.51 user, 0.03 system
and 41,025,536 peak resident bytes. Development and exploratory
work were additional. GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_fareyinversejump.py
~~~
