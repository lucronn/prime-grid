# A fixed three-square equation for the primitive bit

For \(n=1+h2^m\equiv17\bmod24\) with \(0<h<2^m\), put
\(S=(n+1)/2\). The following count is odd exactly when \(n\) is prime.
\[
 \boxed{\quad x^2+y^2+z^2=S^2,\quad x,y,z>0,\quad
           x\ {\rm odd},\quad y,z\ {\rm even},\quad \gcd(x,y)=1 .\quad} \tag{1}
\]
The same conclusion holds on restricting \(z\) to multiples of any
even divisor of \(S-1\). Every noncentral slice has even cardinality
individually. The argument uses the power of two in \(n-1\).
It needs neither a factorization of \(S\) nor a separate prime
divisor for each shifted argument.

At the first eligible multiplier \(29\), relaxing the pair gcd to
the ordinary three-coordinate gcd makes the full count even.
Dropping both gcd conditions and retaining the mod-three filter
makes it odd. Evaluating (1) with its specific coprimality condition
remains open at prize size.
[Replay](proth_diffusion_sphere.py) ·
[Earlier shifted arguments](proth_diffusion_auxiliary.md)

## Why the off-center contributions cancel

Here \(S\) is odd and divisible by three. A primitive pair rules
out \(3\mid z\), since \(x^2+y^2=0\bmod3\) would force
\(3\mid x,y\). Write
\[
 A=S-z,\qquad B=S+z,\qquad N_z=AB=x^2+y^2.
\]
For surviving \(z\), \(N_z\equiv2\bmod3\) is nonsquare.
The [Gaussian factorization count](proth_diffusion_cycles.md) for
positive coprime \(x,y\) with \(x\) odd is zero if any prime
\(3\bmod4\) divides \(N_z\), and \(2^{\omega(N_z)-1}\) otherwise.
Each split prime power must be placed entirely on one of the two
orientations. Conjugation pairs the assignments, and the choice of
positive odd first coordinate removes the unit ambiguity.

The center \(z=S-1\) gives \(N_z=n\). At every other slice
\(1<A<B<n\). Odd cardinality would force
\[
 A=p^a,\qquad B=p^b,\qquad 1\le a<b,\quad a+b\ {\rm odd}.
\]
Consequently
\[
 n-1=A+B-2=(p-1)\left(
             \frac{p^a-1}{p-1}+\frac{p^b-1}{p-1}\right).
\]
The parenthesis is odd, so \(p\ge 1+2^m\).
But \(B\ge p^2>n\), a contradiction. At the center a proper
prime power \(n=p^b\) would have odd exponent by \(n\bmod3\)
and likewise \(2^m\mid p-1\), again impossible. Every prime
in this progression splits in the Gaussian integers. This proves (1).

The same argument covers \(n=1+2^{2k}b^2\) for \(k\ge2\),
\(3\nmid b,\ 0<b<2^k\), by taking \(m=2k,\ h=b^2\).
For the actual progression, \(m=332192807,\ h=2+3a\),
\(0\le a<2^{26}\). Its 6,689 square cases have \(h=2b^2\)
and \(k=166096404\). They each have the obvious point
\((1,2^k b,S-1)\), including the [verified composites](proth_diffusion_seed.md).
Every additional primitive representation counts in (1).

## A separate identity for the raw bit at a half-sized exponent

Write \(M=2^j\mid S-1,\ j\ge2,\ H=(S-1)/M\), and use \(z=M\ell\)
with \(1\le\ell\le H\). Replace the pair gcd in (1) by the
ordinary condition \(\gcd(x,y,z)=1\). This equals
\(\gcd(x,y,\ell)=1\) since \(x\) is odd. Under the condition
\[
                            (M/2-1)^2>n                           \tag{2}
\]
the parity of this count equals the **raw** number of positive
odd-first pairs \(x^2+y^2=n\) modulo two, including imprimitive
pairs. Indeed \(\gcd(S,S-1)=1\) makes the three-coordinate gcd
automatic at the center.

To prove cancellation at other slices, discard \(3\mid z\) as before.
Write \(g=\gcd(S,z)=\gcd(A,B)\), using oddness of \(S\) and evenness
of \(z\). If a prime \(3\bmod4\) divides \(g\), it divides all
three coordinates. An odd valuation at any inert prime also
precludes a representation. In the remaining cases the shell count is
\[
 \frac12\,2^{\omega(g)}
      \prod_{\substack{p\equiv1\bmod4\\p\mid N_z,\ p\nmid g}}
                                      (v_p(N_z)+1).                \tag{3}
\]
At a split prime dividing \(g\) all the exponent must go on one
Gaussian orientation, since using both would give a common divisor
of the three coordinates. The other split exponents distribute
freely. Conjugation has no fixed assignment since \(N_z\) is nonsquare.

For \(g=1\), oddness of (3) requires just one prime of odd exponent.
For \(g>1\), oddness forces \(g\) to be a power of one prime \(p\)
and every other exponent to be even. Then the total exponent of
\(p\) is odd. In both cases all other primes divide at most one
of \(A,B\) and do so with even exponent. Exactly one of \(A,B\)
must therefore be a square.

Both numbers are 1 modulo \(M\). A positive square root of 1
modulo \(M\) is \(\pm1\bmod M/2\), by factoring the difference
of squares. Thus a square above 1 must be at least \((M/2-1)^2\).
Condition (2) excludes all such off-center values.

At prize size \(2^{2j-2}-2^j>h2^m\) suffices. The following
levels meet this inequality, and lowering each by one fails it for
the largest multiplier in the row.

| Multipliers | \(j\) | Last index \(H\) |
|---|---:|---:|
| \(h=29\) | 166,096,407 | \(29\cdot2^{166096399}\) |
| \(h\le201326591\) | 166,096,419 | \(h\cdot2^{166096387}\) |

These are still exponentially many possible slices. Neither (2)
nor the proof of (1) supplies the parity of the center in advance.

### Removing the shell gcd

Let \(W=\sum_{b>0,3\nmid b}q^{b^2},\ F=(W+W^4)W^4\) in characteristic
two. The [filtered two-square series](proth_eta_window.md) counts
positive odd-first pairs with both coordinates prime to three.
The coefficient \([q^{S^2}]F W^{M^2}\) counts the same triples with
\(3\nmid xyz\) and no gcd restriction. Weighting each \(\ell\)
by the Jacobi symbol \((\ell/S)\) modulo two keeps exactly
\(\gcd(S,\ell)=1\). It recovers the raw bit under (2) by the \(g=1\)
case. The symbol can be evaluated at a specified integer without
factoring \(S\).

At \(h=29,\ M=2^{m-1}\) all \(1\le\ell\le29\) prime to three
are already coprime to \(S\), as verified by small modular powers.
Thus the unweighted coefficient itself gives the raw bit there.
At shorter levels the extra condition can matter even when (2)
holds. Take \(n=44033=11\cdot4003,\ S=22017,\ M=512,\ H=43\).
At \(\ell=41\) the two factors are \(25\cdot41\) and
\(41\cdot1049\). This slice has nine filtered pairs, four with
\(\gcd(x,y)=1\), and six with \(\gcd(x,y,z)=1\). It is the only
odd unweighted slice across all 43, including the center.

## Symmetry at the smallest levels

For \(M=2\), interchanging \(y,z\) is an involution on the filtered
triples and on the triples with \(\gcd(x,y,z)=1\). For \(M=4\)
it still acts, since \(4\mid z\) implies \(4\mid y\) by reduction
modulo eight. Only the diagonal \(y=z\) contributes to either parity.
The pair condition in (1) can change under this interchange.

Put \(v=v_3(S)>0\). On the diagonal write
\[
       x^2+2y^2=S^2,\quad r=\gcd(x,y),\quad d=S/r .
\]
The filter \(3\nmid xyz\) is equivalent to \(3\nmid r\), or
\(3^v\mid d\). Indeed \(x^2+2y^2=0\bmod3\) implies that one
coordinate vanishes modulo three exactly when both do.
For the three-coordinate gcd condition \(r=1\).

The ring \(\mathbb Z[\sqrt{-2}]\) is norm Euclidean by rounding
both coordinates, with remainder norm at most \(3/4\) of the divisor
norm. Its units are \(\pm1\). For each allowed \(d\), the primitive
representations of \(d^2\) have all prime power exponents on a
single orientation at each split prime, and an inert divisor of
\(d\) excludes them. Thus if all primes split there are
\(2^{\omega(d)-1}\) positive pairs. Each primitive pair has
\[
        x/r=|a^2-2b^2|,\qquad y/r=2|ab|,\qquad a^2+2b^2=d.
\]
Here \(a,r\) are odd. All pairs satisfy \(2\mid y\), and \(4\mid y\)
holds exactly when \(d=1\bmod8\), independently of the orientations.
Since \(3=(1+\sqrt{-2})(1-\sqrt{-2})\), the sole odd contribution
among \(d\) divisible by \(3^v\) comes from \(d=3^v\), subject to
the extra mod-eight test at level four.

| Restriction | \(M=2\) parity | \(M=4\) parity |
|---|---:|---:|
| \(3\nmid xyz\) | 1 | \([v\ {\rm even}]\) |
| \(\gcd(x,y,z)=1\) | \([S=3^v]\) | \([S=3^v][v\ {\rm even}]\) |
| \(\gcd(x,y)=1\), by (1) | \([n\ {\rm prime}]\) | \([n\ {\rm prime}]\) |

At \(m=332192807,\ h=29\), \(S=6\bmod9\) gives \(v=1,\ S>3\).
This fixes both simpler counts without deciding primality.

## Checks

The replay considered every qualifying \(17\bmod24\) input through
2,049 with \(n-1<2^{2v_2(n-1)}\), plus \(3713=1+29\cdot2^7\).
It checked 4,518 individual layers against independent factor counts,
102 power-of-two progressions, eight instances meeting (2), and
2,494 off-center primitive points cancelling in pairs. FLINT
primality matched the primitive parity on all 21 inputs.

| \(n\) | Raw center | Primitive center | Off-center primitive points at \(M=2\) |
|---:|---:|---:|---:|
| 17 | 1 | 1 | 2 |
| 41 | 1 | 1 | 6 |
| 65 | 2 | 2 | 8 |
| 833 | 1 | 0 | 120 |
| 929 | 1 | 1 | 110 |
| 1,025 | 3 | 2 | 148 |
| 3,713 | 0 | 0 | 518 |

The two different center parities at \(833=7^2\cdot17\) and
\(1025=5^2\cdot41\) illustrate the distinction between the two
identities. The separate 43-slice counterexample used direct
enumeration and factor counts at every slice.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_sphere.py
~~~

One low-priority thread used 0.1305 CPU seconds inside the script,
0.28 seconds elapsed and 32,817,152 bytes peak resident size.
GPU and Colab time was zero.
