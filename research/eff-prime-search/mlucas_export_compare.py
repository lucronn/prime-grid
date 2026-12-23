"""Verify extracted Marin checkpoints by independently advancing a CPU Mlucas checkpoint with GMP."""

import argparse
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import time

import gmpy2


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('archive', type=Path)
    parser.add_argument('native_sha256')
    parser.add_argument('targets', type=Path, nargs='+', help='files named expected-STEP.bin from the stock extractor')
    args = parser.parse_args()
    p = 344700023
    width = (p + 7) // 8
    targets = {}
    for path in args.targets:
        name = re.fullmatch(r'expected-(\d+)\.bin', path.name)
        if not name or path.stat().st_size != width:
            parser.error(f'unexpected name or length for {path}')
        targets[int(name[1])] = path
    with tempfile.TemporaryDirectory() as temp:
        importer = Path(__file__).with_name('prmers-target-import.py')
        src = json.loads(subprocess.check_output([sys.executable, '-B', importer, args.archive, temp, args.native_sha256], text=True))
        initial = src['step']
        value = gmpy2.mpz.from_bytes((Path(temp) / f'expected-{initial}.bin').read_bytes(), 'big')
    if min(targets) < initial or max(targets) > p - 2:
        parser.error('target is outside this continuation')
    modulus = (gmpy2.mpz(1) << p) - 1
    clock = time.monotonic()
    for step in range(initial, max(targets) + 1):
        if step != initial:
            square = gmpy2.square(value)
            value = (square >> p) + (square & modulus)
            if value >= modulus:
                value -= modulus
            value -= 2
            if value < 0:
                value += modulus
            if step in targets:
                assert value == (square - 2) % modulus
        if step in targets:
            actual = value.to_bytes(width, 'big')
            expected = targets[step].read_bytes()
            if actual != expected:
                raise ArithmeticError(f'full GMP residue disagrees with GPU at {step}: GMP={hashlib.sha256(actual).hexdigest()}, GPU={hashlib.sha256(expected).hexdigest()}')
            print(json.dumps({'exponent': p, 'cpu_start': initial, 'gpu_step': step, 'full_bytes_matched': width,
                              'canonical_sha256': hashlib.sha256(actual).hexdigest(), 'low64': actual[-8:].hex().upper(),
                              'elapsed_seconds': time.monotonic() - clock}), flush=True)


if __name__ == '__main__':
    main()
