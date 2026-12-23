# A 65,520-step diagonal across Prime Grid

The [marked grid](<../../../../../figures/Five prime pairs in Prime Grid.png>) shows two runs six pixels apart. To see the longer run in the [viewer](<../../../../../../Explore Prime Grid.html>), start at pixel **(24,688, 8,480)** in the upper half, counting from zero. Its value is **258,949,297**. The pixel six columns left is also prime. Move both points **14 columns right and two rows up** four times. All ten points are prime.

Applying the diagonal across the viewer's entire range ruled out an additional **2,730,629** members of the [100-million-digit family](grid_octic.md). This leaves **6,072,399** candidates. Every exclusion has a verified divisor. Primality of the remaining large numbers is open.

[Viewer replay and direct checks](grid_octic_strips.py) · [Eight offsets per prime](grid_octic_strips.cpp) · [Picture replay](grid_octic_strips_view.py)

## Why these two lines work

The upper half maps a pixel to \(n=536838145-32767y-x\). Its central reflection represents the same number. The step adds
\[
 S=2\cdot32767-14=65520=2^4\cdot3^2\cdot5\cdot7\cdot13=48\cdot1365=14\cdot4680.
\]
Hence a line preserves the input-label class \(v=11\bmod14\) and the possible divisor classes \(p=1,7\bmod48\). A left shift of six connects the two divisor classes. For each class there are 1,365 starts modulo \(S\). Removing starts divisible by 5, 7 or 13 leaves 864 per class. The small primes dividing \(S\) supply no divisor in this search.

The replay runs the viewer's own **primeProgression** on these 1,728 lines and checks **numberAt** on both halves. Progressions continue numerically across row boundaries for the sieve. All displayed runs require physical continuity. The 14,130,713 wheel positions above the previous cutoff supply 3,513,264 additional primes. Including the original range gives 1,761,278 primes in class 1 and 1,762,199 in class 7, with \(7<p\le 536838145\). An independent segmented Eratosthenes sieve agreed on the SHA-256 of the sorted little-endian uint32 list.

~~~text
c0d0a8197a9c368b3dc46a6b699e1b62ff2cac7a23f16ce89d232610c7602441
~~~

## Which matches helped

Using \(p>1048575\), there are 244,264 numerical pairs \(p,p+6\) in the desired classes. Of these, 244,224 fit horizontally on one physical row. The counts below allow overlapping windows. Each exclusion is credited to its smallest divisor. The last column counts the best single run at each length.

| Pairs in a run | Physical starts | Best start | New exclusions |
|---:|---:|---:|---:|
| 3 | 676 | 1,104,241 | 383 |
| 4 | 26 | 14,001,601 | 32 |
| 5 | 2 | 258,949,297 and 388,046,881 | 2 each |
| 6 | 0 | — | — |

The three-pair run begins at **(26,221, 16,349)**. Its successive pairs remove 65 + 68, 56 + 72 and 62 + 60 candidates. Small divisors repeat more often. Each of eight offsets lies in a progression spaced by \(p\) among the 28,758,602 input indices. For \(p\) above that population size each progression hits at most once. All numerical pairs combined account for 438,224 first exclusions. The full screen uses every eligible prime, including singletons.

## Does the pattern also pick better inputs?

Take the labels \(v=134217731+14j\) whose large candidates passed the original screen through 1,048,575. Split the index range in half. For either orientation require a full five-pair window to fit physically and within the same half. The viewer supplies prime flags for \(v\), \(v+6\) and \(v-6\) and their four translations by \(S\). The outcome is survival to the new divisor cutoff. This measures resistance to further trial division. The final prime status of those candidates is unknown.

| Condition on starting label | First half survived / eligible | Second half survived / eligible | Second half rate |
|---|---:|---:|---:|
| All windows | 3,029,573 / 4,390,006 | 3,026,687 / 4,389,754 | 68.949% |
| Prime pixel | 365,905 / 530,343 | 354,414 / 513,573 | 69.009% |
| Prime pair at \(v,v+6\) | 61,090 / 88,638 | 56,964 / 82,614 | 68.952% |
| Prime pair at \(v,v-6\) | 60,123 / 87,291 | 56,557 / 81,987 | 68.983% |
| Two successive pairs using \(+6\) | 3,396 / 4,905 | 2,898 / 4,154 | 69.764% |
| Two successive pairs using \(-6\) | 3,331 / 4,787 | 2,872 / 4,211 | 68.202% |

Only 195 and 176 second-half starts respectively have three successive pairs. Each orientation has a single eligible five-pair start there. These overlapping samples give little evidence for ranking unsolved candidates by long runs. The exact divisor test uses the pattern directly.

## Direct construction of the eight offsets

Use \(D=2^{41524074}\), \(v=v_0+14j\) and \(N_v=F(Dv)\) from the [octic construction](grid_octic.md). For a divisor pixel \(p=48k+1\) or \(48k+7\), construct
\[
 s^2=2,\qquad c^2=s-2,\qquad \omega^2+\omega+1=0\pmod p.
\]
For class 1 take \(z=b^k\), testing bases until \(u=z^3\) has \(u^8=-1\). Put \(s=u^6-u^2,\ c=u^3+u^5,\ \omega=z^{16}\). If \(\omega=1\), find a nontrivial cube root by raising successive bases to \((p-1)/3\).

For class 7 set \(z=16^k,\ s=4z^3,\ c=(s-2)^{(p+1)/4},\ \omega=sz\). The last expression equals \(2^{(p-1)/3}\). If it equals one, take \(\omega=((-3)^{(p+1)/4}-1)/2\).

Choose \((a,h)=(s,c)\) or \((-s,(1+s)c)\), then \(w=\omega\) or \(-1-\omega\). With \(r=-aw,\ y=h(-1-w)\), the identities
\[
 y^2=r^2-r+2,\qquad (r-2)(a-r-2)(3+a)=14
\]
give the two roots of \((r-2)t^2-2rt+1=0\). Thus for \(I=14^{-1}\bmod p\), the starting positions are
\[
 j=-v_0 I+D^{-1}I^2(a-r-2)(3+a)(r\pm y)\pmod p.
\]
The code uses \(D^{-1}=((p+1)/2)^{41524074}\) and \(I=(1+kp)/14\) with a small lookup of \(k\) by \(p\bmod14\). It verifies all three radical equations and distinctness of the eight offsets. The verifier separately computes \(t=v2^{41524074}\bmod p\) from each newly removed index and checks \((A^2+B^2)^2+3A^4=0\bmod p\) with \(A=t(2-t), B=1-2t^2\).

## Cost and reproduction

| Divisor cutoff | New exclusions since 1,048,575 | Candidates left | Modeled tests for 50% |
|---:|---:|---:|---:|
| 1,048,575 | 0 | 8,803,028 | 6,463,000 |
| 4,194,303 | 800,053 | 8,002,975 | 5,876,000 |
| 16,777,215 | 1,467,156 | 7,335,872 | 5,387,000 |
| 28,758,602 | 1,697,117 | 7,105,911 | 5,217,000 |
| 67,108,863 | 2,030,754 | 6,772,274 | 4,972,000 |
| 268,435,455 | 2,514,285 | 6,288,743 | 4,617,000 |
| 536,838,145 | 2,730,629 | 6,072,399 | 4,458,000 |

The conditional local model multiplies the [previous per-test estimate](grid_octic.md#why-the-pattern-gives-little-gain-after-the-sieve) by \(1/\prod_p(1-8/p)\) over the newly screened eligible primes. Predicted retention is 68.9768%, observed retention is 68.9808%. Assuming independent surviving labels, this implies about **31% fewer full tests** for the median discovery in this family. Even the cost of writing one full residue for each binary squaring at 320 GB/s is about 6,089 device-years for that median. This model concerns a particular powering schedule. The one-year goal remains open.

The C++ screen took about 2.2 CPU seconds on one low-priority thread, excluding the viewer, compilation and independent checks. Calling the Python replay's **screen()** returns the original and final masks, with one byte per input in increasing index order and 1 indicating survival. The final mask SHA-256 is

~~~text
782e30918aa12f9bd6053fa93774de100826f7f9f8d34c547599ea8022c22014
~~~

An independent replay used a segmented sieve of odd numbers, modular square roots by Tonelli–Shanks or exponentiation, direct inversion of each denominator and evaluation of the expanded polynomial by Horner's rule. It checked all 28,187,816 offsets, reproduced both mask hashes and used 5.84 CPU seconds.

The replay uses Python 3.12, python-flint 0.9.0, NumPy 2.5.5, Node, RTK and clang++ with C++17. The picture also uses Matplotlib 3.11.2.

~~~sh
python -B grid_octic_strips.py
python -B grid_octic_strips_view.py
~~~
