# A six-label obstruction with the original 77 prime witnesses

Take the [recoding equations](proth_diffusion_recode.md) with the
77 primes frozen as `FIXED` in the [replay](proth_diffusion_limit4.py).
Keep the \(x<R\) prefix constraints and require every uncertified
short label at split \(j=3\) to have coefficient zero. For any band
and raw height caps through 64, selecting \(J_1(29)\) forces an odd
number of these six \(j=4\) coefficients to be one.

\[
 (1,3),\quad (1,21),\quad (1,56),\quad (1,80),\quad
 (1,255),\quad (15,105).
\]

Here \((a,c)\) indexes the two-square parity at
\(a^2+ac\,2^{166096403}\). The claim concerns formal coefficients
under this specific witness list. Any further arithmetic certificate
can release the corresponding zero-coefficient constraint.

## Linear system

Use all ordinary \((d,e)\) with \(1\le e\le d\le D,\ d\le3e\).
For \(a=1,3,5,7\) and \(1\le h\le D\), allow \(J_a(h)\) if it
is the target or has a certificate from the fixed list. Use the
same prime tests, cube identity, open first-digit profile equations
and 31 prefix conditions as in the 96-band calculation. Let \(t\)
denote the target coefficient and \(b\) the additive constant, both
linear forms on these variables. Leave \(b\) free.

At [split](proth_diffusion_windows.md) \(j=4\), the upper scale
is \(F=R/16\) and \(64vF^2/M=v/8\). After the ten-step projection
onto the eight constant terms, the last three steps therefore start
with \(v\) added to the first carry coordinate \(D'\). The first
terminal band index is at least \(\lceil v/8\rceil\) because
\(D'\ge0\) and both digit costs are nonnegative. Hence \(v\le8D\)
suffices. Evaluate the terminal response as a linear form in
the band variables. As at the first split, combine these forms
over all \([z^v]D_u(z)\) and the shifts \(c=u-2r>0\) for
\(r\subseteq u\). Denote a resulting coefficient by \(w_{a,c}\).

The raw labels, band variables and all permitted corrections
at a smaller cap embed by zero extension at a larger cap.
The extra upper costs contribute zero on the embedded variables
by the first-index bound above and its \(j=3\) version \(v\le2D\).
The cap-64 obstruction therefore applies also at all lower caps
that contain the target.

## Verification

Reduce every coefficient against the initial equations, including
suppression of the uncertified \(j=3\) labels. The following
counts concern nonzero formal \(j=4\) coefficients before reduction.
The final rank includes all equations forcing those uncertified
coefficients to vanish.

| Cap | Band variables | Raw variables | Initial rank | Uncertified coefficients | Final rank |
|---|---:|---:|---:|---:|---:|
| 42 | 630 | 158 | 454 | 101 | 456 |
| 64 | 1,429 | 226 | 784 | 155 | 816 |

At cap 42 the reduced forms \(t,b\) are independent. Among the
101 coefficients, 27 reduce to zero, 29 to \(t\), 20 to \(b\)
and 25 to \(t+b\). Thus \(t=1\) leaves 54 active for \(b=0\)
and 49 for \(b=1\). For the 96-band solution the replay checks
all 337 upper codes against a separate bit-matrix calculation.

At cap 64 the replay verifies that the six displayed \(w_{a,c}\)
sum to \(t\), whose reduced form is nonzero. This witness has
minimum length in the stated system. The 155 coefficients give
123 distinct nonzero reduced forms. Adjoin zero for padding,
forming a set \(S\), and let \(P=S+S\) over the binary field.
The replay checks \(t\notin S+P+P\), covering every choice of
at most five coefficients.

The single low-priority replay used 0.7681 internal CPU seconds,
1.09 elapsed seconds and 58,867,712 bytes peak resident memory.
GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_limit4.py
~~~
