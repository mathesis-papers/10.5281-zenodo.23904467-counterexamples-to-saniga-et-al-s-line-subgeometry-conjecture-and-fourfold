import json
from pathlib import Path
import subprocess
import sys


def main():
    root = Path(__file__).resolve().parent
    results = {}
    for name in ('perp', 'affine', 'pencil'):
        output = subprocess.check_output(
            [sys.executable, str(root / ('verify-' + name + '.py'))],
            cwd=root,
        )
        results[name] = json.loads(output)
    print(json.dumps(results, indent=2, sort_keys=True))


if __name__ == '__main__':
    main()
