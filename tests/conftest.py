import sys
from pathlib import Path

# allow `pytest` to run against the source tree without an editable install
SRC = Path(__file__).resolve().parents[1] / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))
