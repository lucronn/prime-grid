"""Create a stock Marin classic LL checkpoint from a SHA-identified M344700023 archive."""

import argparse
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('archive', type=Path)
    parser.add_argument('native_sha256')
    parser.add_argument('marin_tool', type=Path)
    parser.add_argument('destination', type=Path, help='a directory for the initial stock checkpoint')
    args = parser.parse_args()
    tool = args.marin_tool.resolve()
    importer = Path(__file__).with_name('prmers-target-import.py')
    p = 344700023
    name = f'llunsafe_m_{p}.ckpt'
    args.destination.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=args.destination) as scratch:
        stage = Path(scratch)
        native = subprocess.check_output([sys.executable, '-B', importer, args.archive, stage, args.native_sha256], text=True)
        record = json.loads(native)
        step = str(record['step'])
        canonical = stage / f'expected-{step}.bin'
        subprocess.run([tool, 'create', str(p), step, canonical, stage], check=True, stdout=subprocess.DEVNULL)
        subprocess.run([tool, 'extract', str(p), stage / name, stage], check=True, stdout=subprocess.DEVNULL)
        target = args.destination / name
        os.link(stage / name, target)  # Never supersede an active or older worker's checkpoint.
    print(json.dumps({**record, 'exponent': p, 'stock_checkpoint': str(target), 'mode': 'llunsafe', 'backend': 'Marin'}))


if __name__ == '__main__':
    main()
