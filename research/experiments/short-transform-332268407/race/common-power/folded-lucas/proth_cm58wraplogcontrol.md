# Local logarithms on one known composite

For \(B=2^{17}\), take
\[
 n=29B^3+1=65\,302\,194\,596\,872\,193
   =63\,839\cdot1\,022\,920\,073\,887.
\]
Every nonzero word \(2^e(a+bB+cB^2)\) with coefficients in
\([-3,3]\) and \(0\le e\le50\) is a unit. On these words a table
\(\ell\) modulo \(2^{51}\) satisfies all the following conditions.

* \(\ell(3)=1,\ \ell(-1)=2^{50}\) and \((-1)^{\ell(x)}=(x/n)\).
* \(\ell(2^ex)=e\ell(2)+\ell(x)\) for each allowed shift of an
  unshifted word. Here \(\ell(2)=383708132682150\) and
  \(\ell(B)=17\ell(2)=2019438628226054\bmod 2^{51}\).
* \(xy=uv\bmod n\) if and only if
  \(\ell(x)+\ell(y)=\ell(u)+\ell(v)\bmod 2^{51}\).

The [replay](proth_cm58wraplogcontrol.py) uses primes
\(p=k2^{51}+1\) with \(k=5\bmod6\). Each has a unique root of
\(29X^3=-1\), and \(3^k\) has order \(2^{51}\). At that root take
the log of each word's \(k\)-th power to base \(3^k\). Binary
elimination on the first 82 Legendre sign vectors selects 39 whose
XOR matches the 171 positive words' Jacobi bits. Average the logs
modulo \(2^{51}\), then subtract
\(\deg(P)(\ell(B)-17\ell(2))\) from each raw log of \(P(B)\).
The replay checks the resulting table directly.

The 342 signed words give 27,518 distinct unshifted products.
Canceling the smaller total shift leaves differences from 0 to 100.
Checking both lookup directions for 2,751,800 comparisons at positive
shifts gave 15,174 matches. The SHA-256 of the unshifted table, sorted by
residue and encoded as pairs of little-endian unsigned 64-bit integers,
is `966f5ee3032128e153091aa135b472432e1ef72b68fadd946ccacc1d54b00c97`.

## A wider alphabet forces a contradiction

Take \(U=-59+114B-71B^2\) and \(V=2^{12}(-57+149B+86B^2)\).
Both squares reduce to \(11626199806404622\) modulo \(n\).
The Jacobi signs are \(+1,-1\), respectively. Their log difference
would be odd, yet twice the difference must vanish modulo \(2^{51}\).

The search used both known factors to construct a square root \(R\)
of 1 with opposite signs at the factors. For each shift it inspected
the six LLL basis rows for \(U=R V\bmod n\). An absolute coefficient
bound of 149 suffices for a contradiction. The search
requires the factors and leaves the minimum height open. The saved
pair can be verified independently by squaring and taking Jacobi signs.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B proth_cm58wraplogcontrol.py
~~~
