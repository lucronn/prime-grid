# The spin of a mirrored candidate in 13,057 bits

A Jacobi symbol of the chosen representation can be evaluated
directly from a shift \(v\), using a denominator of at most
**13,057 bits**. The calculation took **0.79 CPU seconds** for
the 4,986 candidates in the [2,493 current mirror pairs](grid_record_height.md).
Every sign was nonzero, proving each representation is primitive.
In a scaled holdout the prime rates were **19.89%** for negative
spin and **19.66%** for positive spin. The small difference did
not support prioritizing either group. [Replay](grid_record_spin.py)

## The fixed representation

For the [viewer overlay](grid_record_overlay.md) use
\[
 p=110564921,\quad s=111062969,\quad t=(s-1)/2,\quad
 a=26442399,\quad P=2^p-1,\quad B=2^taP,\quad z=1+2^{p+t}v .
\]
The candidate is
\[
 N=2B^2-z^2=U^2-2V^2,\qquad U=2B-z,\quad V=B-z.
\]
This is the generator \((1+\sqrt2)(-z+B\sqrt2)\) of positive
norm. Since \(N>0\), \(U>0\). Define the spin of this particular
generator by \(S(v)=(V\mid U)\), using Jacobi symbols throughout.

As \(U=7\bmod8\) and \(2V=U-z\), one gets
\[
     S(v)=-(z\mid U)=-(B\mid |z|)
          =-(z\mid a)(z\mid P).                               \tag{1}
\]
Indeed signed \(z=1\bmod8\) gives \((z\mid m)=(m\mid |z|)\)
for positive odd \(m\), with the sign from negation cancelling
the reciprocity sign when \(z<0\). Use \(U=2B\bmod |z|\) and
\((2\mid |z|)=1\). Also \(\gcd(U,V)=\gcd(B,z)\). A zero gives a
common divisor whose square divides \(N\).

## Reducing the second symbol

For \(v=0\) the answer is \(S(0)=-1\). Otherwise put
\[
 e=2t-p=498047,\qquad r=t-111e=248267,\qquad f=e-2r=1513.
\]
The identity used in the replay is
\[
 \boxed{\displaystyle
 (z\mid P)=
 \left(2^{248267}+v^{221}\ \middle|\ 2^{1513}v^{444}-1\right).}
                                                                    \tag{2}
\]
Compute the first power of two by modular powering against the
displayed denominator. The first symbol in (1) only requires
\(z\bmod a\).

To prove (2), define
\[
 u=1+2^t v,\quad T=2^e v^2-1,\quad
 L=2^r+v^{221},\quad K=2^f v^{444}-1.
\]
First \(z=u\bmod P\) and \(u=1\bmod8\). Since
\(2^e v^2P+T=(u-2)u\), multiplication by \(2^e v^2\), of symbol
one modulo \(|u|\), yields
\[
                  (z\mid P)=(P\mid |u|)=(-T\mid |u|)
                           =(|u|\mid T).
\]
The last step uses \(T=7\bmod8\).
Now \(v^{222}u=vL\bmod T\) and \(v\) is coprime to \(T\).
For the positive odd part \(h\) of \(|v|\), reciprocity gives
\((h\mid T)=1\) since \(T=-1\bmod h\) and \(T=3\bmod4\).
Consequently \((v\mid T)=\operatorname{sgn}(v)\).
The signs from \(u\) and \(v\) cancel, giving
\[
                   (|u|\mid T)=(L\mid T).
\]
Finally \(T=K\bmod L\) by substituting \(2^r=-v^{221}\bmod L\).
Both \(T\) and \(K\) are seven modulo eight. Reciprocity on the
odd part of \(L\) therefore gives \((L\mid T)=(L\mid K)\),
including even \(L\). The same reductions preserve the gcd,
\[
           \gcd(z,P)=\gcd(u,T)=\gcd(L,T)=\gcd(L,K).
\]
Since \(0<|v|\le37395199<2^{26}\), \(0<K<2^{1513+444\cdot26}\).

## Current mirror counts

The replay applies the verified updated strip mask through
1,076,446,807 to the original coordinate CSV. The first shift
is \(v\), the other \(w=-752368-v\), with \(v<w\).

| \(S(v)\) | \(S(w)\) | Pairs |
|---|---|---:|
| +1 | −1 | 636 |
| +1 | +1 | 626 |
| −1 | −1 | 625 |
| −1 | +1 | 606 |

The [six-pixel repeat](grid_record_overlay.md) has spins
\((+1,-1)\) at \(v=-19050657\) and \((+1,+1)\) at \(v=-19050654\).
The calculation covers the primitivity condition in the
[ray-class argument](grid_record_ray.md) for every retained shift.
It leaves the primality of the candidates open.

For reproducibility the SHA-256 of the ordered spin rows is
**4626307fcbbf1d030866feb3ab1d20f4cb0cd55f8aa38a05ef7b82be96eeb2cc**.
Sort by \(v\), encode \(v\) as four signed little-endian bytes,
then append the two sign bits as one byte each, positive equal to one.

## Scaled selection experiment

The exponent reduction was checked separately against 60 direct
Jacobi and gcd calculations using smaller exponents, including
22 zero spins. For the selection experiment the replay uses the
original \(a\) and the literal symbol \((B-z\mid 2B-z)\).
It keeps primitive inputs passing trial division through 2,048.
FLINT then tests each surviving candidate for primality.

The initial three strips use \(-25000\le v<25000\).
All three favored negative spin. The held-out strips change both
exponents and use \(75000\le v<125000\).

| Sample | \(p,s\) | Negative primes / tested | Positive primes / tested |
|---|---|---:|---:|
| Initial | 13, 15 | 1,002 / 4,546 | 949 / 4,460 |
| Initial | 17, 21 | 868 / 4,532 | 825 / 4,510 |
| Initial | 19, 23 | 819 / 4,547 | 787 / 4,502 |
| Holdout | 11, 13 | 1,124 / 4,806 | 1,140 / 4,768 |
| Holdout | 15, 19 | 1,115 / 5,642 | 1,127 / 5,669 |
| Holdout | 23, 27 | 762 / 4,642 | 692 / 4,613 |

The initial gap was 0.73 percentage points. On the holdout the
negative group had 3,001 primes among 15,090 inputs and the
positive group had 2,959 among 15,050. The gap was 0.23 percentage
points and two of the three strips favored positive spin.
For scale, treating the counts as independent binomial samples
gives a nominal standard error of 0.46 percentage points. The
experiment measures the scaled families, with no independence
assumption needed for the counts.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_record_spin.py
~~~
