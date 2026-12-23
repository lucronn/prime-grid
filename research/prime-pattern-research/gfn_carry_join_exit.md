# Ordinary exit after the centered square

Both [candidate transforms](gfn_carry_mid_ptx.py) passed the ordinary
paired exit at shifts 1 and 4 and multipliers 1 and 3. Both center the
middle passes and use the biased full-pitch inverse. The `both` arm also
centers the ordinary forward columns. The `ordinary` arm keeps their bias.

The [driver](gfn_carry_join_exit.py) stages each seven-file candidate
through the [connected replay](gfn_skip_scale_native.py). After a
full-pitch square, the [host harness](gfn_skip_scale_native.cpp) runs the
generated carry body through both barriers in 8,257 blocks of 256 lanes.
Each block reads two preceding positions. Block zero covers negative wrap
and the last block emits 128 of 254 possible outputs.

Across eight checks the [GMP oracle](gfn_skip_scale_oracle.md) verified
184,549,376 saved inverse words, as many output words and 16,777,216
parities. Each multiplier pair used the same inverse. The affine fixture
used zero adjacent floors. All 864 single-bit controls triggered rejection
at the start, the first block boundary or the final two input positions.
These results cover one host square per arm and shift. Device timing and
chained checkpoint recovery require separate measurements.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_carry_join_exit.py
~~~

The pinned offline run on one Apple M4 thread with UBSan took 23.75 CPU
seconds and 25.36 elapsed seconds including compilation. Peak RSS was
212,582,400 bytes. The staged source manifest digests follow.

~~~text
both     one  4f1105235d1363878208306165675ef1ba93f984f1c6da4021eea0897b8c5464
both     four 618f604ced4d8948901c00f0f0f33769161a86651d42601faf11027b0dba92f9
ordinary one  2d9b750db1fe44561a00b5cf708f8e09f042274357454abe51d5ba7ab14f9d31
ordinary four b57b70d75cf0e9e486a0f3dcdb819b4fd547868cba6acf8dff056091f5e35284
~~~
