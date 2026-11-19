import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
for directory in (HERE, HERE.parents[1] / "bin"):
    if str(directory) not in sys.path:
        sys.path.insert(0, str(directory))
