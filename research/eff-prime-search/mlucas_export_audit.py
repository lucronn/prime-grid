"""Replay full CPU checkpoint conversions on the five archived historical LL states."""

import argparse
import hashlib
import json
from pathlib import Path
import struct
import subprocess
import sys
import tempfile
import zlib


P = 344700023
WIDTH = (P + 7) // 8
RECORDS = {
    121: ('fb97f16299371fe445c136eff19784bbb5b1881c91af0f5e878749fc2caa5cf5', 'BFD10C9684AC3938'),
    549: ('d564f5af5f4ce42e0446b69a7688eb141443b228c67af667ef8db091afeb4c57', 'C7ACC5F193FB8235'),
    1477: ('b33e40ed1de6b5ea9c301f292f5eadbfa7c07b2bd52a1f0091dfe0572da7bb27', '6B858586A333ABCE'),
    4610: ('21774175bc1dbed1059e08a194cf3c18ad9e7fc78362d19ab2c6abe91512bfad', '502389CE8BE1AF2F'),
    5000: ('02f731e349056d1be89c664fb03af7ec09980c3db476708e45cd2a014b94abf2', 'F3868ED60867DF20'),
}


def run(*args, success=True):
    proc = subprocess.run(list(args), capture_output=True, text=True)
    if (proc.returncode == 0) != success:
        raise RuntimeError(f'{args}: {proc.stdout}\n{proc.stderr}')
    return proc.stdout


def test_small(exe, parent):
    # An independent direct modular weight formula also exercises deferred cyclic carries.
    p, n, q = 127, 8, 2**64 - 2**32 + 1
    root = pow(554, (q-1)//192//n, q)
    bits = [(p*k+n-1)//n for k in range(n+1)]
    weights = [pow(root, (-p*k) % n, q) for k in range(n)]
    values = [4]
    for _ in range(12):
        values.append((values[-1]**2-2) % (2**p-1))
    seed = parent / 'small-payload.bin'
    seed.write_bytes(values[10].to_bytes(16, 'big'))
    run(exe, 'create', str(p), '10', seed, parent / 'small')
    ckpt = parent / 'small' / 'llunsafe_m_127.ckpt'
    raw = ckpt.read_bytes()
    assert struct.unpack_from('<IIIIId', raw) == (2, p, 2, 1, 10, 0.0)
    words = list(struct.unpack_from(f'<{8*n}Q', raw, 28))
    digits = [(values[10] >> a) % (1 << (b-a)) for a,b in zip(bits, bits[1:])]
    assert words[:n] == [d*w % q for d,w in zip(digits, weights)]
    assert words[n:] == [1] + [0]*(7*n-1)
    # Build a fresh CPU reference for step 11. The last unreduced digit carries a whole 2^p.
    # Encoding (s_11 - 1) + 2^p represents exactly s_11 modulo 2^p-1.
    x = values[11] - 1
    ds = [(x >> a) % (1 << (b-a)) for a,b in zip(bits,bits[1:])]
    ds[-1] += 1 << (bits[-1]-bits[-2]); words[:n] = [d*w % q for d,w in zip(ds, weights)]
    words[-1] = 215  # Stock saves scratch registers with their actual contents.
    h = struct.pack('<IIIIId', 2,p,2,1,11,1.5)
    body = h + struct.pack(f'<{8*n}Q', *words)
    f = parent / 'synthetic-emitted.ckpt'
    f.write_bytes(body + struct.pack('<I', (~zlib.crc32(body) ^ 0xa23777ac)&0xffffffff))
    run(exe, 'extract', str(p), f, parent / 'small-out')
    assert (parent / 'small-out' / 'expected-11.bin').read_bytes() == values[11].to_bytes(16,'big')
    bad = bytearray(f.read_bytes()); bad[-1] ^= 1; f.write_bytes(bad)
    run(exe, 'extract', str(p), f, parent / 'broken', success=False)
    assert not (parent / 'broken' / 'expected-11.bin').exists()


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('tool', type=Path)
    ap.add_argument('archives', type=Path)
    ap.add_argument('scratch', type=Path)
    ap.add_argument('--references', type=Path, help='compare available previously exported expected-STEP.bin files')
    args = ap.parse_args()
    exe = args.tool.resolve()
    importer = Path(__file__).with_name('prmers-target-import.py')
    with tempfile.TemporaryDirectory(dir=args.scratch) as temp:
        test_small(exe, Path(temp))
    print('small native read/write, cyclic carry, full step-11 reference and corrupt CRC checks passed', flush=True)
    for step, (digest, low) in RECORDS.items():
        with tempfile.TemporaryDirectory(dir=args.scratch) as temp:
            directory = Path(temp)
            archive = args.archives / f'p{P}.iter-{step}'
            reported = json.loads(run(sys.executable, '-B', importer, archive, directory, digest))
            assert (reported['step'], reported['low64']) == (step, low)
            canonical = directory / f'expected-{step}.bin'
            previous = args.references / canonical.name if args.references else None
            if previous and previous.exists():
                with previous.open('rb') as older:
                    assert hashlib.file_digest(older, 'sha256').hexdigest() == reported['canonical_sha256']
            run(exe, 'create', str(P), str(step), canonical, directory)
            run(exe, 'extract', str(P), directory / f'llunsafe_m_{P}.ckpt', directory)
            # Read the canonical stream backwards in chunks and compare every byte with the original archive.
            with canonical.open('rb') as src, archive.open('rb') as native:
                assert struct.unpack('<BBQ', native.read(10)) == (1,1,step)
                remaining = WIDTH
                while remaining:
                    size = min(1 << 20, remaining)
                    remaining -= size
                    src.seek(remaining)
                    assert src.read(size)[::-1] == native.read(size)
            print(json.dumps(reported, sort_keys=True), flush=True)


if __name__ == '__main__':
    main()
