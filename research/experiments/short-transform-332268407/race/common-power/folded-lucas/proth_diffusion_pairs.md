# The exact two-copy term at the full prize exponent

At \(m=332192807\) the second contribution to the three requested
bits is **\((0,1,0)\)**. This took 0.0095 CPU seconds. Its XOR
cancels the [first contribution](proth_diffusion_alias.md)
\((1,0,0)\). Both \(1+29\cdot2^{27}\) and \(1+29\cdot2^{93}\)
are prime and have zero total through the same cutoff. The
higher contributions matter even for distinguishing these primes.
More strongly, a verified 356-digit prime and a 360-digit composite
match all 18 individual bits of the prize candidate through this
cutoff, after passing the same sieve through 65,536.
[Replay](proth_diffusion_pairs.py) ·
[Independent evaluation](proth_diffusion_pair_check.md)

Let \(m\ge15\) be odd, \(b=m-3\), \(u\in\{5,21,29\}\),
\(F=u-1\) and \(w(d)\) denote the binary weight. We compute
\[
 [T^2x^{u2^b}]
 \left(\sum_{s>0\ {\rm odd}}x^{2^s}\right)
 \prod_{d>0\ {\rm odd}}\mathcal E(Tx^{e_d})^{-H(d)},\quad
 e_d=2^{3(w(d)-1)}d,\quad H(d)=L(d)/d .
\]
All computations of parity are over the binary field. Each
factor has first coefficient one in its own argument. Two
distinct factors therefore contribute an unordered pair with
\[
                    e_d+e_{d'}+2^s=u2^b .                    \tag{1}
\]
The repeated case uses the second coefficient of a single factor.
All active shifts \(3(w(d)-1)\) are strictly below \(b\), since
a larger or equal shift requires \(d\le29\), forcing \(w(d)\le4\).
A binomial coefficient is zero if the upper index is negative or
the lower index is outside the usual range.

## Unequal weights

Write \(a=w(d)<w(d')=a+j\). Comparing valuations gives
\(s=3(a-1)<b\), so \(a\) is even. Put \(t=m-3(a+j)>0\) and
\(d'=v2^t+r\) with \(0\le v\le F\) and \(r\) odd in \([1,2^t)\).
Then
\[
 d=2^{3j}((u-v)2^t-r)-1,\qquad
 a=3j+t-w(r)+w(F-v).
\]
The low \(3j\) ones are followed by the \(t\)-bit complement
of \(r\). Using \(w(r)=a+j-w(v)\) gives
\[
 g=w(v)+w(F-v),\qquad j=m+g-5a,\qquad
 \text{count}=\binom{t-1}{a+j-w(v)-1}.
\]
Sum over even \(a\) subject to \(j\ge1\). The binomial enforces
\(t\ge1\).

## Equal weights below the cut

Now \(w(d)=w(d')=a\), \(t=m-3a\). For \(s<b\) put
\(c=s-3(a-1)\). Oddness of both indices forces \(1\le c<t\),
\(c\equiv a\bmod2\). We need
\[
                        d+d'=u2^t-2^c .
\]
Let the high parts of \(d,d'\) above the low \(t\) positions
be \(v\le y\), and put \(g=w(v)+w(y)\). The lowest bit of
both numbers is one. A carry then continues through the following
\(c-1\) zero output positions, each requiring a complementary
pair. In the next \(t-c\) positions the desired output bits are
ones. Let \(h\) count the initial positions where both inputs are
one and the carry continues.

**Carry stops below the cut.** Here \(v+y=F\). The stop uses
two zeros, then every remaining position is complementary.
The number of low input ones is \(t+h\), so \(h=5a-m-g\ge0\).
There are \(t-h-2\) complementary positions. If \(v=y\), force
one designated complementary bit of the first index to zero to
choose a unique ordering. With no such bit the two indices are
equal and the pair contributes only under the repeated rule.
Thus the count is
\[
 \binom{t-h-2-[v=y]}{a-w(v)-1-h}
 \left\lfloor\frac{t-h-1+(a\bmod2)}2\right\rfloor .
\]
The last factor counts \(1\le c\le t-h-1\) of the specified
parity. Its parity depends only on \(m,g,a\bmod2\), since
\(t-h=2m-8a+g\).

**Carry continues across the cut.** Now \(v+y=F-1\), so the
high parts differ. The number of low input ones is \(t+h+1\),
giving \(h=5a-m-g-1\ge0\). We have \(c=t-h\), and
\(s=b-h\) must be odd. Thus \(a\equiv m+g\bmod2\).
The count is
\[
                        \binom{t-h-1}{a-w(v)-1-h}.
\]

## Shifts above the cut and the repeated index

For \(s=b+i>b\), \(i\) is odd with \(2^i<u\). Equal weights
are necessary. The low \(t\) output zeros consist of an initial
carry and \(t-1\) complementary positions, so
\[
 v+y=u-2^i-1,\quad 5a=m+g+1,\qquad
 \text{count}=\binom{t-1-[v=y]}{a-w(v)-1}.
\]
Only integral \(a\) enter.

Finally, \(\mathcal E(z)=1+z+z^2+O(z^3)\), giving
\([z^2]\mathcal E(z)^{-H}=H(H-1)/2\bmod2\). For the same
index used twice in (1), \(3(a-1)+1<b\) since equality or
greater would require \(d\le29\). Hence \(s=3a-2\), \(a\) odd,
\(4a=m-1+w(F)\) and \(d=u2^{m-3a-1}-1\). By the
[local rule](proth_diffusion_digit_check.md),
\(H(d)\equiv L(\lfloor d/2\rfloor)\bmod4\) and
\(L(2n+1)\equiv(2n+1)L(n)\bmod4\). The result is the parity of
the adjacent pairs of ones in \(\lfloor d/2\rfloor\).
At the actual exponent only \(u=21\) gives integral \(a\),
and it is even.

## Summing over all weights

Each variable part now asks for an XOR over \(a\) with fixed
parity of
\[
          \binom{Aa+B}{Ca+D}\quad\text{subject to } Ea+F'\ge0.
\]
The constants are explicit in the three cases. Use
\(\operatorname{bitlength}(m)\) binary digits of \(a\), sufficient
since any contributing \(a\) satisfies \(0<a<m\). Start the
three carries at \((B,D,F')\). At digit \(\epsilon\), add
\(\epsilon(A,C,E)\), discard if the second result is odd and
the first even, then floor-divide all three by two. Equal states
cancel in pairs. After all digits, require three nonnegative
carries with the second a bitwise subset of the first. This
implements Lucas' theorem including the high bits. The possible
carries at each position lie in intervals of bounded length
because the slopes are fixed. Cost is \(O(\log m)\) steps
on integers of \(O(\log m)\) bits for these three labels.

At \(m=332192807\) the five parities are

| \(u\) | Unequal | Carry stops | Carry crosses | \(s>b\) | Repeated | XOR |
|---:|---:|---:|---:|---:|---:|---:|
| 5 | 0 | 0 | 0 | 0 | 0 | 0 |
| 21 | 1 | 1 | 1 | 0 | 0 | 1 |
| 29 | 0 | 0 | 0 | 0 | 0 | 0 |

All 195 component checks agreed with direct enumeration and
integer complement searches at the 13 odd exponents 15 through
39. For \(m=27\) the first two triples are both zero. For
\(m=93\) both are \((0,0,1)\). Each control satisfies
\(3^{(n-1)/2}\equiv-1\bmod n\) at \(n=1+29\cdot2^m\),
which proves primality by Proth's theorem.

Searching odd exponents congruent to seven modulo eight for exact
matches to the prize calculation gave a matched pair of controls.
The three single-copy bits and all 15 entries before the XOR in
the table agree at \(m=1175,1191,332192807\). Both smaller numbers
are coprime to the primorial through 65,536. At \(m=1175\) the
same base-three congruence proves primality. At \(m=1191\) the
number is divisible by 82,889 and fails Fermat's test to base three.
This is a counterexample to deciding from these bits alone.
The matched pair was selected to test exactness.

The [period-15 calculation](proth_diffusion_pair_check.md)
and the carry recurrence agreed on 1,500 component values across
the odd exponents from 15 through 199 and the seven additional
exponents 303, 831, 1055, 1175, 1191, 4247 and 332192807.
The comparison took 0.169 CPU seconds.

The unrestricted parity also needs the
[primitive condition](proth_diffusion_sphere.md) to certify
primality in general.

## Extension to any fixed number of copies

There is a finite-state existence argument for each fixed
multiplicity \(k\) and fixed \(u\). It gives a possible way to
avoid an explicit table of target degrees. Its dependence on
\(k\) still needs to be reduced.

Partition a contribution by its number of distinct factors and
the positive multiplicities \(j_i\) in order of increasing
\(e_{d_i}\), with \(\sum j_i=k\). Read the binary columns of all
\(e_{d_i}\) from low to high. Check their ordering by retaining
the latest differing bit of each adjacent pair. A bounded carry
checks \(\sum j_i e_{d_i}+2^s=u2^b\) while a flag chooses exactly
one odd column for \(s\). For each factor, count its initial
zeros with Laurent weight \(Y_i\) per bit. Give each set bit
after its first the weight \(Y_i^{-3}\). Taking the joint constant
term enforces the shift \(3(w(d_i)-1)\) exactly. After the initial
zeros, the [digit matrices](proth_diffusion_digits.md) read
\(d_i\) from its low end by right-multiplying the output row.
Their precision need only be \(\operatorname{bitlength}(j_i)\).
Leading zeros on the high end leave the evaluated value unchanged
because \(M_0 F(0)=F(0)\). The final row value determines the
single-factor coefficient at degree \(j_i\).

Thus the \(b\) columns with target bit zero use a fixed finite
matrix over Laurent polynomials. The final columns of \(u\)
give a fixed terminal vector, requiring zero outgoing carry.
Summing the matrix powers with weight \(X^b\) gives a rational
function \(P(X,Y)/Q(X,Y)\) with \(Q(0,Y)=1\). The required
sequence is its joint constant term in the \(Y_i\). In characteristic
two one binary section is obtained by taking the matching parity
of the \(X\) powers and even \(Y_i\) powers of \(PQ\), halving
the exponents after removing the parity, and retaining denominator
\(Q\). This follows from \(Q(X,Y)^2=Q(X^2,Y^2)\). The numerator
degrees in each variable, including negative degrees, remain
bounded by the largest initial absolute degree in \(P,Q\).
Only finitely many sections exist, so the sequence in \(b\)
is 2-automatic at fixed \(k,u\). This argument gives no small
bound uniform in \(k\). Only the first two positive multiplicities
have been evaluated here at prize scale.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_pairs.py
~~~

The replay used one low-priority local thread, 3.2378 CPU seconds
inside Python, 8.46 seconds elapsed and 79,282,176 bytes peak
resident memory. GPU and Colab use was zero.
