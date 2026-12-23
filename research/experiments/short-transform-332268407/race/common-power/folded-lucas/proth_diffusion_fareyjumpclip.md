# Completing the inverse-jump pilot on the 100-million-digit inputs

**None of the 1,347 preliminary matches can enter the requested
nonnegative band.** We checked all 4,096 pilot rows against the
whole raw pool. The final stage needed 15 shared integer square
roots, one per remaining carry. This rejects those proposed
moves. Each input keeps its earlier primality status.
[Full-precision replay](proth_diffusion_fareyjumpclip.py)

## Exact reduction before taking the roots

Use the [inverse-jump congruences](proth_diffusion_fareyinversejump.md)
at \(U=166\,096\,403,\ S=2^U s,\ s=3073+6i,\ 0\le i<2^{26}\),
\(n=1+58S^2,\ \omega=58S\). For \(c=1,\ 65536\le d<69632\)
write \(L=58+d^2,\ g=\gcd(L,58),\ W=L^2/g\).
For each surviving triple of row, carry \(k\) and label the
congruences give the required residue \(V_0\) of \(V=C+\omega\)
modulo \(W\), with \(C=-d+zL\). It remains to find an integer
\[
 V\equiv V_0\bmod W,\qquad
 V^2=q n+D L^2,\qquad q=58-k,
 \quad 1\le D\le X=1+2^{166\,096\,382},\quad |C|\le\sqrt n .
\]
Even this relaxed test, allowing nonsquare \(D\), has no solutions.

The congruences leave 1,347 distinct labels from 4,215 initial
visits. Because \(\omega/\sqrt n>7.61\) and \(XL^2/n<1/10\),
we have \(V>6.61\sqrt n\), hence \(q>43\). That removes 470
matches, leaving 877 in 15 groups.

For each remaining \(q\) compute just once
\[
             T_q=\left\lfloor 2^{U+32}\sqrt{58q}\right\rfloor.
\]
The integer \(B_s=\lfloor sT_q/2^{32}\rfloor\) lies within
two units below \(P_s=2^U s\sqrt{58q}\) since \(s<2^{32}\).
Also \(0<V-P_s=(q+D L^2)/(V+P_s)\). Using \(X<2^{U-20}\)
and \(q<2^U\), we get the necessary interval
\[
  0\le V-B_s\le 3+\left\lfloor\frac{L^2}{s2^{21}}\right\rfloor .
\]
The large root is needed only modulo \(2^{32}\) times the lcm
of the group's \(W\)'s. One reduction therefore suffices for
all the labels at that carry. Test the least nonnegative residue
of \(V_0-B_s\) modulo \(W\) against the upper bound. The code
uses integer square root with remainder and checks its remainder
range. It compares the enclosing intervals with direct integer
endpoints on 1,860 smaller cases.

## Full-size results

The margin is the minimum distance from the enclosing interval
to the nearest integer of the required congruence class, over
all labels in the row of the table. A positive margin rules out
the entire group.

| \(q\) | Labels | Minimum margin |
|---:|---:|---:|
| 44 | 105 | 10,769,856,970,106,444 |
| 47 | 32 | 266,415,102,415,007,705 |
| 48 | 82 | 217,818,533,001,682,032 |
| 51 | 24 | 89,241,059,129,298,327 |
| 52 | 73 | 156,276,951,140,095,839 |
| 55 | 26 | 52,408,269,753,195,569 |
| 56 | 81 | 20,220,746,864,960,306 |
| 59 | 28 | 9,934,391,492,629,384 |
| 60 | 86 | 11,166,393,949,203,456 |
| 63 | 25 | 537,571,455,856,405,578 |
| 64 | 103 | 70,357,515,280,219,699 |
| 67 | 25 | 1,003,455,098,588,031,445 |
| 68 | 74 | 97,221,471,224,653,778 |
| 71 | 21 | 180,418,053,129,950,595 |
| 72 | 92 | 188,304,922,145,618,547 |

The low-priority one-thread M4 replay took 32.259499 internal CPU
seconds, 32.93 elapsed and 378,732,544 peak resident bytes. A smaller
precision pilot and development checks cost additional CPU. GPU
and Colab use was zero. This covers the unit-denominator part
of the stated search. Direct gcds of nonunit denominators remain
ordinary trial-factor opportunities.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_fareyjumpclip.py
~~~
