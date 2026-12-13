"""Run one Source Data reconstruction in a fresh process."""
from pathlib import Path
import sys


if __name__ == "__main__":
    number, output = int(sys.argv[1]), Path(sys.argv[2])
    if number == 2:
        from figure2 import source_data as make
    elif number in (3, 4):
        from figure34 import figure3, figure4
        make = {3: figure3, 4: figure4}[number]
    elif number in (5, 6):
        from figure56 import figure5, figure6
        make = {5: figure5, 6: figure6}[number]
    else:
        raise ValueError("Choose a figure between 2 and 6.")
    make(output)
    print(f"Figure {number} Source Data verified and written.", flush=True)
