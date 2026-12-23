# An empty interval around the product cutoff

A new choice of the constant term in the Proth grid leaves **7,159,297**
positions after its built-in sieve. Every product in the interval where
a two-leading-bit comparison could be ambiguous has a known small divisor.
A second grid leaves **6,628,369** positions and uses a sum of two bit
lengths for the cutoff. The [replay](grid_parallel_pellgap.py) computes
the primary selection at full size without constructing the large
constant. It constructs six reduced constants and checks both gates.
The remaining sum over pairs still requires a fast evaluation.

## A shifted progression with the same addresses

Set \(m=332192807,\ Q=2^m,\ T=2^{26},\ P=2^{31}-1\).
For \(0\le t<T\) use \(h=2+3t\) and
\[
   N_t=K+hQ,\qquad K=1+2^q z,\quad 0<K<Q.
\]
The parameters are

| Grid | q | Center R | Radius B | Sieve survivors |
|---|---:|---:|---:|---:|
| Primary | 180,000,000 | \(4T\) | \(T\) | 7,159,297 |
| Alternative | 170,000,000 | \(9T/2\) | \(3T/2\) | 6,628,369 |

Take \(z=0\bmod 3P\). Then \(N_t=17\bmod24\), and \(31\mid m\)
gives \(N_t=3(t+1)\bmod P\). These labels are nonzero and distinct even
up to sign because \(3T<P/2\). All candidates lie between \(2Q\) and
\(3TQ\), with 100,000,000 through 100,000,008 digits.

For each prime \(5\le p\le B\) require \(K=-RQ\bmod p\).
For each signed power of two d with
\[
       -B\le d\le R-2,\qquad R-d=2\bmod 3 ,
\]
assign a separate prime \(s_d\), using successive primes above \(R+B\)
in increasing order of \(|d|\). Require \(K=-(R-d)Q\bmod s_d\).
There are 28 such assignments on either grid. The primary uses
\(d=(-1)^{i+1}2^i,\ 0\le i\le27\), ending at \(d=2T\) with
\(s_d=335544809\). The alternative uses \(d=(-1)^i2^i\) for
\(0\le i\le26\), then \(d=4T\) with \(s_d=402653729\).
The final positive power on each grid lies inside the target range.

Take the least nonnegative z solving these congruences by the Chinese
remainder theorem. Every modulus is coprime to \(2^q\) and they are
pairwise coprime. The 3,957,807 and 5,797,404 primes from 5 through B
cost at most 26 and 27 bits apiece respectively. Add 33 bits for
\(3P\) and \(28\cdot29\) for the auxiliary primes. The full CRT
moduli are below \(2^{102903827}\) and \(2^{156530753}\)
respectively. Thus \(K<Q\) on both grids.

The test \(3^{(N_t-1)/2}=-1\bmod N_t\) proves primality. For each
prime divisor of a passing label the order of three contains the
entire power of two dividing \(N_t-1\). This power is at least
\(2^q>\sqrt{N_t}\). Conversely 3 is a quadratic nonresidue at every
prime label. There are no proper powers. Squares fail modulo three,
and for an odd exponent \(a\ge3\), \(N_t=u^a\) would imply
\(2^q\mid u-1\) since \(1+\cdots+u^{a-1}\) is odd.

## Exact count and mask

Let W be the product of the primes from 5 through B and all the
\(s_d\). For \(2\le h\le R+B,\ h=2\bmod3\), write \(d=R-h\).
Then \(3\nmid d\) and \(K+hQ=-dQ\bmod p\) for every prime from
5 through B. An auxiliary prime divides the product only at its
assigned d since \(s_d>R+B\). Every \(|d|\le B\) is therefore
excluded. In particular the interval \(3T\le h\le R+B\) is empty
after imposing coprimality to W.

In the target range a survivor has \(B<d<R\). As \(R\le4B<B^2\),
the only possibilities are \(d=p\) or \(d=2p\) for a prime \(p>B\).
The converse follows from the same congruences. In both rows require
\(d=R-2\bmod 3\).

| Grid | p in \((B,R)\) | p in \((B,R/2)\) with \(d=2p\) |
|---|---:|---:|
| Primary | 5,336,384 | 1,822,913 |
| Alternative | 5,278,527 | 1,349,842 |

The replay sieves the distinct floor quotients of \(2R\), keeping
both nonzero residues modulo three. It checks endpoint counts against
the [ordinary prime-count routine](sieve.py). A separate progression
sieve computes all bits on the primary grid. The function
**primary_mask()** returns 8 MiB with position t at bit \(t\bmod8\)
of byte \(\lfloor t/8\rfloor\), low bit first. Its SHA-256 is
077fa5ff926f72549ee25b278f5919ebb0295a2a94cba00f625cb6902de3c852.

## The two product gates

Take positive x and y with
\[
    xy=K\bmod Q,\qquad x=1\bmod3,\quad y=2\bmod3,
    \qquad (x,W)=(y,W)=1.
\]
Then \(xy=K+hQ\) for a nonnegative h congruent to 2 modulo three.
Both operands are odd, so \(y\ge5\). On this support each gate
below is equivalent to \(h<3T\) on its respective grid.

**Primary.** Write \(i=\lfloor\log_2x\rfloor,\ j=\lfloor\log_2 y\rfloor\).
Use the [two-digit code](grid_parallel_pellpositivesquare.md#why-two-leading-bits-suffice)
\(c(x)=2i+[2x\ge3\cdot2^i]\). Accept when
\[
                       c(x)+c(y)\le2(m+27).
\]
This accepts \(i+j\le m+26\), plus \(i+j=m+27\) when both second
digits are zero. Each accepted product is below \(4.5TQ\).
Each rejected product is at least \(3TQ\). The wheel excludes the entire
ambiguous interval since \(R+B=5T\).

**Alternative.** Accept when
\[
   \lfloor\log_2 x\rfloor+\lfloor\log_2\lfloor y/3\rfloor\rfloor
      \le m+25 .
\]
The second term equals \(\lfloor\log_2(y/3)\rfloor\).
An accepted product is below \(3\cdot2^{m+27}=6TQ\), while a rejected
one is at least \(3\cdot2^{m+26}=3TQ\). Here \(R+B=6T\).
The gate is the sum over \(0\le i\le m+25\) of the separated terms
\[
  [2^i\le x<2^{i+1}]\,[y<3\cdot2^{m+26-i}].
\]
It uses one term per octave of x. The inverse relation \(xy=K\bmod Q\)
still couples the operands.

## Check against primality

For a fixed label coprime to W sum \(\mu^2(x)\) modulo two over the
accepted pairs with that product, including \(x=1\). There are exactly
\(2^{\omega(N_t)-1}\) squarefree divisors congruent to one modulo three.
Indeed at least one prime divisor is 2 modulo three, so toggling it
pairs the squarefree divisors in opposite residue classes. The sum
is one exactly at a prime, by the proper-power exclusion. When W
excludes a label there are no allowed pairs and the label is composite.
This argument includes all positive lifts of the inverse relation,
including the endpoint \(x=1,y=N_t\).

The replay built six reduced CRT instances at \(T=4,16,64\). It
checked 141 positions in the empty intervals, all 168 candidate
decisions against FLINT with two primes, and all 68 wheel survivors.
On ten separate smaller grids with the same empty-interval condition,
it enumerated the oriented pairs through twice the larger upper bound.
Both gates agreed on 66 pairs, accepting 24. The squarefree sums matched
all 40 labels including 12 primes. The full-size bit mask certifies
sieve membership only. The cost of producing a prime address still
depends on evaluating the weighted sum and verifying the output.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pellgap.py
~~~
