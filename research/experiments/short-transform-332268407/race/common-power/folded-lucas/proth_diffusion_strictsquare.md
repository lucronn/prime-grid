# The square height when the smaller divisor is a power of four

In the [strict cutoff](proth_diffusion_unfold.md) take \(c=1\) and
\(h=83048201\). The contribution of **all** powers of four \(m\)
is zero. Equivalently,
\[
 \#\{(i,m,v)>0:\ i^2+mv=4^h,\ v>4m,\ v-4m\equiv\pm1\bmod32,
                  \ m=4^t\}\equiv0\pmod2 .
\]
Exactly 3,990 of the 41,524,100 possible \(t\) give odd counts.
The two largest \(t\) also cancel after removing the power-of-four
terms. The remaining odd parts of \(m\) at smaller \(t\) still
enter the square height. [Replay](proth_diffusion_strictsquare.py)

## Pairing the residues

The residue restriction forces \(v\) odd. Write \(i=2^t j\) with
\(j\) odd. Since \(0<i<2^h\), necessarily \(m=4^t n\) with \(n\)
odd. Put
\[
 u=h-t,\qquad b=h-2t-1,\qquad
 M=2^u\sqrt{1-n^2/4^b}=2^{t+1}\sqrt{4^b-n^2}.
\]
The strict inequality gives \(n<2^b,\ 1\le j<M\).
The radius is nonintegral because \(4^b-n^2\equiv3\bmod4\).
The congruence and divisibility conditions together say
\[
 j^2\equiv4^u-4^{t+1}n^2\pm n\pmod{32n}.
\]
Modulo eight this requires \(n\equiv\pm3\bmod8\) at \(t=0\),
and \(n\equiv\pm1\bmod8\) for \(t\ge1\).

Solutions are periodic modulo \(16n\) and come in opposite pairs
\(r,16n-r\) with \(0<r<8n\). Each whole period contributes twice
per pair. For \(z=\lfloor M\rfloor\bmod16n\), count one per pair
exactly when \(r\le z<16n-r\). At \(n=1,\ t\ge2\) the sole
pair is \(1,15\). Its contribution is one for \(1\le z\le14\).

## Removing almost all square-root evaluations for small odd parts

Fix \(n\le2^d\). The exact deficit from the integer radius is
\[
 \Delta=2^u-M=\sum_{r\ge1} C_{r-1}n^{2r}2^{u+1-2(b+1)r},
 \qquad C_a=\frac1{a+1}\binom{2a}{a}.
\]
This is the binomial series for \(1-\sqrt{1-x}\) at \(x=n^2/4^b\).
For \(b>d\), the positive tail after \(R\) terms is strictly below
\(2^{u-2(b-d)(R+1)}\), since \(C_{r-1}\le4^{r-1}\) and \(x\le1/4\).

Let \(a=\lfloor(u-3)/(2b+2)\rfloor\). Terms through \(a\)
are integer multiples of \(16n\). There are two cheap cases.

* If \(u\le2(b-d)(a+1)\), the remaining positive deficit is
  below one. Thus \(z=(2^u-1)\bmod16n\), exactly the endpoint
  obtained by removing the strict divisor cutoff while retaining
  \(j<2^u\).
* Otherwise, for \(b\ge(a+2)(d+1)\), put \(p=2(b+1)(a+1)-u-1\).
  The first omitted term \(Y=C_a n^{2a+2}2^{-p}\) is a multiple
  of \(2^{-\max(p,0)}\). The tail after it is strictly smaller
  than that spacing. Indeed \(p\ge-3\) by the definition of
  \(a\), and \(2(b-d)\ge2(a+1)(d+1)+2\). Hence
  \(u-2(b-d)(a+2)+\max(p,0)\le0\). This gives
  \(z=(2^u-1-\lfloor Y\rfloor)\bmod16n\).

One can partition the exponents without visiting all of them.
At a fixed \(a\) the last possible \(t\) is
\(\lfloor((2a+1)h+2)/(4a+3)\rfloor\), capped at
\(\lfloor(h-2)/2\rfloor\). The first test ends at
\(\lfloor((2a+1)h-2(a+1)(d+1))/(4a+3)\rfloor\).
The second range ends at
\(\lfloor(h-1-(a+2)(d+1))/2\rfloor\).
The replay conservatively sends all later layers to the remaining
calculation once this latter bound is exhausted.

| Odd part | Unshifted endpoint | One Catalan term | Remaining layers |
|---|---:|---:|---:|
| \(n=1\) | 41,519,534 | 2,288 | 2,278 |
| All \(n\le2^{20}\) | 41,503,200 | 10,453 | 10,447 |

The second row describes a uniform radius calculation for each
eligible \(n\). Pairing its residues is a separate task. In the
one-term range there \(a\le993\), so \(C_a n^{2a+2}\) has at most
41,747 bits. For \(n=1\) the unshifted endpoint gives \(z=15\)
and zero contribution throughout, including \(t=0,1\).

## Certifying every remaining layer at \(n=1\)

For \(b\ge8\), take \(R=\lceil u/(2b)\rceil+1\),
\(s=2b+2\), \(p=sR-u-1\), and form
\[
 Z=\sum_{r=a+1}^{R} C_{r-1} 2^{s(R-r)} .
\]
After ignoring multiples of 16, the deficit is \(Z/2^p\)
plus a strictly positive tail below \(2^{u-2b(R+1)}\).
Put \(E=2^{\max(0,p+u-2b(R+1))}\).
The replay checks the integer interval
\[
             \left\lfloor Z/2^p\right\rfloor
          =  \left\lfloor (Z+E-1)/2^p\right\rfloor
\]
at every required layer. The common value determines the radius
residue as 15 minus its residue modulo 16.

Binary splitting uses \(C_r/C_{r-1}=(4r-2)/(r+1)\).
For an interval \([l,r)\) store the products \(P,Q\) of the
numerators and denominators, and
\(S=Q\sum_{i=l}^{r-1}(C_{i-1}/C_{l-1})2^{s(r-1-i)}\).
At a leaf \(S=Q\). Joining halves at \(m\) gives
\(S=S_L Q_R 2^{s(r-m)}+P_L S_R\).
The final division \(Z=C_a S/Q\) is checked exact.

The last three layers use the following radius values. For
\(b=2\) reuse the [certified square root of the scaled 15](proth_diffusion_triangularpair.md)
with residue 15 modulo 64. For all other entries the replay
checks the integer square root by bounding its squared remainder.

| \(b\) | \(t\) | \(n\) | \(z\) | Parity |
|---:|---:|---:|---:|---:|
| 6 | 41,524,097 | 1 | 15 | 0 |
| 4 | 41,524,098 | 1 | 1 | 1 |
| 4 | 41,524,098 | 7 | 17 | 1 |
| 4 | 41,524,098 | 9 | 56 | 1 |
| 4 | 41,524,098 | 15 | 204 | 0 |
| 2 | 41,524,099 | 1 | 15 | 0 |

At \(n=1\) the odd layers number 1,974 in the one-term range,
2,015 by binary splitting, and one in the last three layers.
For \(b=4,2\) the displayed rows exhaust all admissible odd
parts. The remaining three \(n>1\) rows have even total parity.

## Controls and resources

Direct checks on small inputs matched all 570 residue counts.
Exact integer square roots matched 26,679 sparse endpoints and
29 additional binary-splitting endpoints. The low-priority
single-thread M4 replay took 4.2404 internal CPU seconds,
4.59 elapsed seconds and 187,973,632 bytes peak resident memory.
Exploratory and repeated runs cost extra. GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_strictsquare.py
~~~
