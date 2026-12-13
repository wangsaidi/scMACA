"""Input root supplied by the table entry point."""
import os
from pathlib import Path

INPUT_ROOT = Path(os.environ["SCMACA_TABLE_INPUTS"]).resolve()
