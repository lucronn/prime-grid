# Checking the short Jacobi formula by integer division

The [resultant period](proth_diffusion_fareyboxperiod.md)
uses arithmetic in a sextic field. An independent algorithm
uses only ordinary integer reciprocity and substitutions with
determinant \(1\) or \(-1\). It agrees on 256 random inputs
at the prize exponent and three known zeros. Its own modulus
can be considerably larger. [Replay](proth_diffusion_fareyboxeuclid.py)

## Pair transformations

For odd \(s\) in the pool set \(F(t)=1+928s^2t^6\).
Let \(G(t)\ne0\) be integral of degree at most five.
At \(Y=2^{55\,365\,467}\) the desired symbol is \((G(Y)/F(Y))\).
For integers \(a,b\) with at least one odd, use
\[
 J(a,b)=
 \begin{cases}
  (a/|b|) & b\ \text{odd},\\
  (b/|a|) & b\ \text{even}.
 \end{cases}
\]
Thus start at \(J(F(Y),G(Y))\) and swap to read the desired
orientation if necessary. Every swap and shear changes the
symbol by a sign computable from the signs and residues modulo
eight before and after the step. A vanishing symbol stays zero.

For a swap this is reciprocity on odd absolute values plus
the signs of the numerators, or identity for opposite parities.
For \(a'=a+kb\) with \(b\) odd or zero the value is unchanged.
For even nonzero \(b=2^v c\) with \(c\) signed odd, write
\(\epsilon(x)=(x-1)/2,\ \delta(x)=(x^2-1)/8\) on odd integers.
The change is \((-1)^h\) with
\[
 h=v(\delta(a)+\delta(a'))
   +[b<0](\epsilon(|a|)+\epsilon(|a'|))
   +\epsilon(|c|)(\epsilon(a)+\epsilon(a')).
\]
Indeed pull out the sign and power of two in \(b\), then
swap \(|c|\) past \(|a|\) and \(|a'|\). The residues of \(a,a'\)
agree modulo \(|c|\). The signs introduced when taking their
absolute values give the last expression in signed arguments.
For \(v=1\) the required \(|c|\bmod4\) is known. For \(v\ge2\)
the last term is even, and the first is even by \(v=2\) or
\(a\equiv a'\bmod8\). A separate enumeration checked all
12,416 swaps and 161,408 shears with \(|a|,|b|\le64\),
at least one odd, and \(|k|\le6\).

## Reducing both degrees

Represent the current pair by \(A(Y)/T,B(Y)/T\) with
\(T>0\), initially \(F,G,1\). Put the higher degree first.
Write \(m=\deg A,\ n=\deg B,\ f,g\) for their leading
coefficients. Stop as soon as one polynomial is constant.

* At equal degrees use the ordinary Euclidean algorithm on
  \(|f|,|g|\), acting on the entire polynomial rows. Normalize
  signs first. Row negations have signs determined by ordinary
  reciprocity supplements. One leading coefficient vanishes.
* For \(m>n\) put \(l=|g|,\ h=f\,\mathrm{sgn}(g)\) and
  \(q=hY^{m-n}\bmod l\). Replace the triple by
  \[
    lA-(ht^{m-n}-q)B,\qquad lB,\qquad lT .
  \]
  This is an integer shear at \(Y\) and lowers the first degree.

Neither polynomial can vanish identically. The original pair is
coprime over the rationals by
[irreducibility](proth_diffusion_fareywindowbox.md) and each
transformation has a polynomial inverse there. The degree sum
starts at most eleven and falls strictly, so at most ten stages
suffice. If \(H\) bounds the coefficient magnitudes and \(T\)
at the start of a stage, \(3H^2\) bounds them at the end.
The intermediate rows of the normalized Euclidean algorithm
have coefficients bounded by \(2H^2\), because their multipliers
are bounded by the two original leading magnitudes. In fact
the absolute coefficients in each Euclidean column grow to
at most those of the last zero-remainder row, or one initially.

Let \(C\) be the terminal constant numerator. Its denominator
divides \(C\) by integrality and is a multiple of all earlier
denominators. Thus for \(z\equiv Y\bmod8|C|\), each shear
uses the same \(q\), and each integer row value agrees modulo
eight at \(z\) and \(Y\). If both arguments exceed the maximum
coefficient magnitude plus one, each polynomial evaluation
has the sign of its leading coefficient. This includes all
intermediate rows. At the last step the other integer argument
agrees modulo \(8|C/T|\), enough to evaluate either orientation
of the Jacobi symbol by reciprocity, including an even constant.
All the signs in reverse now agree. In particular
\[
                 (G(Y)/F(Y))=(G(z)/F(z)).
\]

The implementation chooses the smallest congruent argument
above a sufficient floor, or keeps \(Y\) if the floor is
larger. The replay bounds the intermediate Euclidean rows
without listing them. This gives an elementary check even
when the two methods select different small arguments.

## Measurements

For all nonzero tuples in \(\{-1,0,1\}^6\) at each of
\(s=1,3073,402656251\), direct evaluation at exponents 11
and 1,703 agreed in all 4,368 cases, including six zeros.
The elementary substitution shortened the radix in 1,772.

At the actual exponent each row uses 64 independently generated
coefficient tuples and labels with Python Random seed 2026121824.
Each of the two methods gives the indicated sign counts.
Timings are milliseconds per 64, using different arithmetic
backends for the two reductions.

| Coefficient bits | Maximum elementary radix bits | Maximum modulus bits | Negative / positive | Elementary ms | Resultant ms |
|---:|---:|---:|---:|---:|---:|
| 3 | 2,948 | 1,611 | 25 / 39 | 19.54 | 0.65 |
| 32 | 6,557 | 3,441 | 26 / 38 | 63.43 | 0.92 |
| 93 | 14,137 | 7,298 | 39 / 25 | 237.10 | 1.80 |
| 256 | 34,327 | 17,554 | 38 / 26 | 1,104.86 | 4.60 |

Both returned zero on the [known signed factors](proth_diffusion_fareyjumprows.md)
at indices 22,909, 6,681,758 and 66,997,237.
The complete low-priority one-thread M4 replay used 1.75387
internal CPU seconds, 1.91 elapsed and 42,237,952 peak resident
bytes. Development checks were additional. GPU and Colab use
was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_fareyboxeuclid.py
~~~
