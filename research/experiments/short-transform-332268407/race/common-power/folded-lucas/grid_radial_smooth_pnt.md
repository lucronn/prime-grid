# Prime counts for larger common multiples

Set \(X=2^{332192810},\ B=2^{3524}\) and \(F=25878772920\).
For \(x\ge X/2,\ 1\le m\le B,\ \gcd(c,m)=1\), write
\[
 E(x;m,c)=\left|\frac{\varphi(m)}x\,
    \sum_{\substack{p\le x\\p=c\bmod m}}\log p-1\right|
\]
with the sum over primes. There is at most **one** primitive quadratic
conductor \(f>F\) whose multiples need to be omitted to get
\[
                         E(x;m,c)<2^{-143}
\]
simultaneously for all remaining m, all x and all reduced c.
Here f denotes the possible exception to this guarantee, independent
of the sampled rows. Its existence and value need not be decided.

In particular, if several families use moduli dividing respective
integers \(M_i\le B\), it suffices that
\[
   8\prod_{\substack{p\mid\gcd(M_i,M_j)\\p\ {\rm odd\ prime}}}p\le F
   \qquad (i\ne j).
\]
At most one family can then lose the guarantee. This allows the
families to share arbitrary powers of all primes through 29 if their
larger primes are disjoint. The estimate concerns the small modulus
before adjoining the independently sampled step q.
[Interval replay](grid_radial_smooth_pnt.py)

## The modulus and zero bounds

Put \(R=9.645908801,\ L=\log(X/2),\ t=\sqrt{\log x/R}\).
For \(10^5\le m\le B\), the estimates of Bennett, Martin, O'Bryant
and Rechnitzer (BMOR) give
\[
 E(x;m,c)\le 1.012\,x^{\beta-1}
      + 1.4579\,\varphi(m)t e^{-t}
      + 1.001\,\varphi(m)x^{-1/2}.
\]
The first term occurs only for an exceptional real zero \(\beta\)
of a quadratic Dirichlet L-function modulo m. The second term is
the ordinary error in the prime-power sum and the third pays for
the higher powers. The hypotheses hold because
\(L>500\log 10\) and \(L>4R\log^2 B\). Indeed
\(\sqrt{L/R}/(2\log 2)=3524.3644474\ldots\).
Using \(\varphi(m)\le B\) and decreasing \(t e^{-t}\) for \(t>1\),
the last two terms are below \(2^{-3509}\) and
\(2^{-100000000}\), respectively.
[BMOR Lemma 6.10](https://arxiv.org/pdf/1802.00085v3#page=73) ·
[Lemma 6.11](https://arxiv.org/pdf/1802.00085v3#page=74)

The fixed-modulus uniqueness theorem applies for any modulus
\(D\ge10^5\). Across all its characters, at most one zero can have
\(\beta>1-1/(R\log D)\) and imaginary part zero. That zero must
belong to a quadratic character. Use the stricter threshold
\[
                  \beta>1-\frac1{2R\log B}.
\]
All zeros below or at this threshold that contribute the first term
cost at most \(1.012\exp(-L/(2R\log B))<2^{-7049}\).
[BMOR Definition 3.1](https://arxiv.org/pdf/1802.00085v3#page=24) ·
[Definition 6.1 and McCurley's theorem](https://arxiv.org/pdf/1802.00085v3#page=62)

If the stricter threshold were exceeded for two different primitive
conductors \(f_1,f_2>F\) with \(f_i\le B\), induce both characters
to \(D=\operatorname{lcm}(f_1,f_2)\). This is at most \(B^2\) and
above \(10^5\). The characters are distinct since their primitive
conductors differ. Induction changes only Euler factors having no
zeros at positive real arguments. Both zeros would exceed the
fixed-modulus threshold at D, contradicting uniqueness. This argument
covers **all** \(m\le B\) even when their joint lcm is larger than B.
The use of D here needs the zero-free theorem alone.

## Small conductors and prime support

At any exceptional real zero, pass to the inducing primitive quadratic
character of conductor f. Applying BMOR to f gives
\[
 1-\beta\ge\frac{40}{\sqrt f\,\log^2 f},\qquad
 1.012\,x^{\beta-1}\le
       1.012\exp\left(-\frac{40L}{\sqrt f\,\log^2 f}\right).
\]
This upper bound increases with f. At F its base-two logarithm
is below \(-143.6639\), leaving room for the two ordinary errors.
[BMOR Proposition 1.11](https://arxiv.org/pdf/1802.00085v3#page=9)

A quadratic character modulo m factors through the odd radical
of m times \(\gcd(m,8)\). At an odd prime power the kernel of
reduction to the prime has odd order, so every quadratic character
is trivial on it. At powers of two, all units congruent to 1 modulo
8 are squares. Thus \(f\mid8\prod_{p\mid m,\ p\ {\rm odd}}p\)
with p prime. In particular a common exceptional conductor must
divide this product for a common divisor of the two moduli. This
proves the family statement and the individual support bounds below.

| Largest allowed prime in m | Bound on f | Upper bound on E |
|---:|---:|---:|
| 23 | 892,371,480 | \(2^{-1047}\) |
| 29 | 25,878,772,920 | \(2^{-143}\) |
| 31 | 802,241,960,520 | \(2^{-19}\) |

For \(m<10^5\), lift the progression to the least multiple
\(2^j m\ge10^5\), which is below \(2\cdot10^5\). Its quadratic
conductors are below 800,000, so the real-zero term is below
\(2^{-80000}\). Average the normalized counts over all reduced
lifts of c. The only possible omitted prime is 2, costing at most
\(10^5\log(2)/x<2^{-100000000}\). This includes m equal to 1 and 2.

The replay uses 160-bit Arb intervals. It also verifies the stronger
error \(2^{-3500}\) whenever no real zero for the modulus exceeds
the stricter threshold.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B -u grid_radial_smooth_pnt.py
~~~
