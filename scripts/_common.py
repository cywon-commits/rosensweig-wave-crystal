"""Shared paths for the scripts: import the package from src/ and write to data/ and figures/."""
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'src'))
DATA = ROOT / 'data'
FIG = ROOT / 'figures'
DATA.mkdir(exist_ok=True)
FIG.mkdir(exist_ok=True)


def write_csv(path, header, rows, fmt='%.10g'):
    with open(path, 'w') as f:
        f.write(','.join(header) + '\n')
        for r in rows:
            f.write(','.join(fmt % v if isinstance(v, float) else str(v) for v in r) + '\n')
