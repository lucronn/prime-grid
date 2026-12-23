# Recovering the prime positions at a singular point

One finite part at \(x=1\), with a polynomial marker retaining the
8,388,608 positions, gives a **96 MiB array**. Its zero entries include
every prime. The probability of any extra zero on the fixed input is
below \(7.334\cdot10^{-14}\) for a fresh random characteristic.
A deterministic limitation also holds with the actual retained residue
\(r=Y\). At any prime label, small fixed modular probes can repeat their
terminal answers over millions of consecutive steps elsewhere along
the same ternary trajectory.

The test still needs the terminal finite part. Computing it directly
requires a modular power per label. The array size measures the output
of this step. [Replay](proth_interval_singular.py) · [Input and Proth proof](proth_binary_interval.md)

## Which part of the singularity matters?

Keep \(A_j=6j+5,\ d_j=Y+A_j=A_j n_j,\ E=Y/2\) and
\(Z=Y(3^E+1)\). For \(Y<3^k,\ k\le E\), set
\[
 b_j(k)=[-Y3^{-k}]_{d_j},\quad
 u_j(k)=(Y+3^k b_j(k))/d_j.
\]
These are the shifts in the [actual sections](proth_interval_alias.md).
Write \(\mathcal C_k\) for retaining the coefficients with exponents
\(Y+3^k v\), relabeled by \(v\). Put
\[
 F(v,x)=\sum_{j<K}v^j d_j/(1-x^{d_j}),\qquad
 R_k(v,x)=\mathcal C_k F(v,x)-x^Y F(v,x).
\]
The marker \(v\) is independent of \(x\). The two terms have equal
principal parts at one, and
\[
 R_k(v,1)=\sum_{j<K} v^j
     \left.d_j\frac{x^{b_j(k)}-x^Y}{1-x^{d_j}}\right|_{x=1}
        =\sum_{j<K}(Y-b_j(k))v^j.
\]
At \(k=E\), a coefficient vanishes over the integers exactly at a prime.

For an exact version at the origin, continue with a binary radix
\(D=2^{332192843}\). The index \(Z\) lies below \(D3^E\). Selecting
the subsequent residue \(Y\bmod D\) gives each stream a shift
\([(b_j(E)-Y)D^{-1}]_{d_j}\). This is zero exactly at a hit,
so evaluation at zero selects the true primes. Both versions still
require a jump over the long ternary section.

Every root \(\zeta\) of order at most \(N=50331647\) that is a pole of
the \(j\)-th stream has order dividing \(A_j\), since \(n_j\) passes
all primes through \(N\). As \(A_j\mid b_j(k),Y\), both monomials
evaluate to one at that pole. Even replacing each geometric coefficient
by a polynomial in its multiple index cannot expose the shift in the
principal part. In characteristic zero a polynomial \(P\) applies
the differential operator \(P((Y+3^k x\partial_x)/d_j)\) after
sectioning. Applied to the difference with the comparison stream it
preserves regularity. At a prime \(n_j\) this argument holds at every
pole of order less than \(n_j\), referring to the multiplicative order
of the root. The removable value at one retains the desired difference.

## Randomizing the observation after fixing the target

Choose a uniform prime \(q\) in \([2^{95},2^{96})\). Work with the
coefficients of \(R_E(v,1)\) modulo \(q\). For a nonzero integer
difference, \(|Y-b_j(E)|\le Y<2^{332192842}\). It has at most
\(\lfloor332192842/95\rfloor=3496766\) distinct divisors in this
prime interval. The [prime population bound](proth_binary_compact.md)
is above \(4\cdot10^{26}\). Thus a union bound gives
\[
 \Pr(\text{any extra zero})\ \le\
 2^{23}\cdot3496766/(4\cdot10^{26})=7.333249810432\cdot10^{-14}.
\]
The same shared \(q\) suffices at all positions. This uses no
distributional assumption about the candidates or their residues.
Reduce the integer finite part modulo \(q\), or drop positions where
\(q\mid d_j\) before evaluating in the field. Those have \(q\mid n_j\)
and \(n_j>q\). For all other positions evaluation at \(x=1+q\)
modulo \(q^2\) recovers the normalized quotient by dividing numerator
and denominator separately by \(q\) before division modulo \(q\).
The packed array needs \(12K\) bytes. A streaming implementation can
report just the zero positions. Verify those with a separate Proth test.

There is also an ordinary point version whenever a field element
\(\xi\) of order \(q\) is available. Replace each difference by
\(c_j=\xi^{b_j(E)}-\xi^Y\), giving exactly the same zeros.
For the sample \(q=175\cdot2^{88}+1=54159876718735387026836684801\)
the replay certified \(p=30q+1\) prime and \(\xi=2^{30}\bmod p\)
of order \(q\). At full size,
\(Y\bmod q=13877541526469901606593194742\) and
\(\xi^Y=601781938592223535678348243620\).
These fixed numbers illustrate the reference calculation. Conditioning
on availability of a particular field would require a new sampling bound.

Either version can retain the six coefficients through total degree two of
\[
                   \prod_j(c_j+s+j t).
\]
For one or two zero entries the lowest homogeneous part is a nonzero
multiple of \(\prod_{j:c_j=0}(s+jt)\), giving the index or the ordinary
sum and product of both indices since \(K^2<q,p\). A nonzero constant
means zero hits. Six zeros mean three or more hits. The full array or
repeating on subintervals handles that case.

## Fixed observations can recur on the actual trajectory

Unlike the [changed-residue controls](proth_interval_alias.md), here
the retained index is always \(Y\) and the powers are always \(3^k\).
Fix a single prime label \(p=n_j\), suppress its subscript, and fix a
common eventual exponent period \(T<2^t\) for the observation matrices.
Use the following windows, with period bounds from the matrix lemma
in the changed-residue controls. The last row uses Euler's theorem on
units and vanishing of nonunit powers from exponent two.

| Observation ring | Maximum matrix dimension | \(t\) | Preceding steps \(w\) |
|---|---:|---:|---:|
| \(\mathbb Z/Q^{300},\ Q=50331707\) | 600 | 2,809,233 | 9,500,000 |
| same | 1,150 | 10,294,432 | 160,000 |
| \(\mathbb Z/q^2\), any one 96-bit prime \(q\) | 1 | 192 | 13,000,000 |

There exists \(k<2^m,\ m=186964201\), such that \(b(k)\ne Y\),
but all the observations of the stream at \(k-l\) equal those at
\(E-l\) for \(0\le l\le w\). The observations are the two evaluated
polynomials \(t_0^{u}x^b\) and \(1-t_0^{3^{k-l}}x^d\) for every commuting
pair \(x,t_0\) within the indicated dimensions. A separate \(k\) can
be needed for each prime label or choice of observation ring. This
limits recognition of a hit from a fixed window of point values alone.
An algorithm using the specified length \(E\), a fresh random probe
after that length is fixed, or correlations between labels can use
additional information.

### Finding an earlier length by exponential sums

Remove the 3-part of \(T\), giving \(T_0\), and put
\(R=\operatorname{ord}_{T_0}(3)\) with \(R=1\) at \(T_0=1\).
Use \(M=2^{m-t-1}\) consecutive choices
\(k=k_0+R i\), starting at the least
\(k_0\ge332192842+w\) congruent to \(E\bmod R\). All \(k<2^m<E\)
since \(R\le T<2^t\). Then \(3^{k-l}=3^{E-l}\bmod T\) throughout
the window, including the saturated 3-part.

The values \(c=[-3^{-k}]_p\) form a geometric sequence in a coset
of the subgroup generated by \(3^{-R}\). It has size
\(L\ge 2^m/R>M\) because \(\operatorname{ord}_p(3)\) has 2-part \(2^m\).
Seek a value in
\[
                J=\{1+aT:\ a\ge1,\ 1+aT\le p/(2\cdot3^w)\}.
\]
This progression has at least \(p/(4T3^w)\) terms by
\(p>2^{332192815}\). The number of successes differs from
\(M|J|/p\) by at most \(\sqrt p(2+\log p)^2\).

For the bound, complete the length-\(M\) exponential sum at any
nonzero additive frequency to the subgroup's full period \(L\).
Each complete sum twisted by a character of the subgroup has magnitude
at most \(\sqrt p\). Extend that character to the multiplicative group
of the field and average its extensions, leaving precisely the
subgroup, then use the ordinary Gauss sum bound. For a nontrivial
multiplicative character the squared magnitude is \(p\) by substituting
the ratio of the two summation variables. For the trivial character
the magnitude is one. The normalized Fourier absolute sum of an
interval modulo \(L\) is at most \(2+\log L\) by pairing frequencies
and bounding each nonzero geometric sum by \(L/(2|h|)\) with
\(|h|\le L/2\). Applying the same estimate modulo \(p\) to the
progression \(J\), whose stride is a unit, gives the stated error.

The main term exceeds \(2^{m-2t-3-\lceil8w/5\rceil}\) since \(3^5<2^8\).
The three exponents are 166,145,732, 166,119,334 and 166,163,814.
All exceed 166,096,477, an upper exponent for the error by
\(2+\log p<2^{28}\) and \(p<2^{332192842}\).

For any successful choice, the shifts at \(k-l,E-l\) respectively are
\(A(p-3^l c)\) and \(A(p-3^l)\), since \(3^E=-1\bmod p\).
They are at least \(d/2\), congruent modulo \(T\), and different.
The corresponding \(u\)'s are congruent too, by
\(u=(p-1+3^{k-l}(p-3^l c))/p\) and \(p>T\). All exponents exceed
the transient bounds in the matrix lemma. Hence the evaluations agree.

## Replays and remaining cost

At \(Y=18865\cdot 2^{97}\) both labels \(A=5,11\) are prime candidates
verified prime by FLINT. At \(k=135636\) neither shift equals \(Y\).
Both shifts equal it at \(E\). The stream polynomials agree under all
commuting two-by-two matrices modulo nine at these two lengths and at
their respective predecessors. The replay checked the three exponents
modulo 72, the period identity on all 6,561 matrices, and direct
integer division at the earlier length.

The finite-part and ordinary point methods agreed with FLINT on
1,008 positions in 96 scaled batches, including six pairs and three
triples. Four deliberately small characteristics 3, 5, 7 and 11
gave 1,158 extra zeros in total.

Successive finite parts retain more information than an isolated probe.
Write \(f_k=Y-b(k)\bmod q\) with \(q\nmid d\). The exact carry
\(c_k\in\{0,1,2\}\) in \(3b(k+1)=b(k)+d c_k\) satisfies
\(c_k=(2Y+f_k-3f_{k+1})/d\bmod q\).
Consequently \(\lceil\log_3 d\rceil+1\) successive observations recover
the entire starting shift by reducing \(-d\sum_{i=0}^{w-1}3^i c_{k+i}\)
modulo \(3^w\), where \(w=\lceil\log_3 d\rceil\).
The replay reconstructed 111 full shifts from 2,619 carry steps.
A useful fast method would need to reach the specified terminal
observation directly. Its full-size value remains unknown.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B -u proth_interval_singular.py
~~~
