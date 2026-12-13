"""Compare rendered main results against the publication reference environment."""
import argparse
import hashlib
from pathlib import Path

import pymupdf as pdf

DIGESTS = {
    2: "a0af7d710f7feb7c58be77f19fe02b88fc14e62c2d426cae94fcc0670f628253",
    3: "63d3b34ca8ee148f183c6aa7d8651c84fba02cb3df4be84fb08e1b85e3badea3",
    4: "60898ab8ae79bf1f98df88a4daeea09e59af435646c57397ca6266ad7fb04e6a",
    5: "b4e7bc299c1761c0005932aeb1cf4b487ebb1de86fc766a4a65965f1e1abada3",
    6: "b22b7d40db6cb09fbf9cd943548042a2ef13838cd1b8e93f9b570008c3be565a",
}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", required=True, type=Path, help="Directory with rebuilt PDF plates")
    args = parser.parse_args()
    failed = []
    for number, expected in DIGESTS.items():
        path = args.out / f"Figure_{number}_art.pdf"
        with pdf.open(path) as doc:
            page = doc[0]
            if len(doc) != 1 or abs(page.rect.width * 25.4 / 72 - 180) > .02 or page.get_images(full=True):
                raise ValueError(f"{path.name}: expected one 180-mm vector page")
            actual = hashlib.sha256(page.get_pixmap(dpi=144, alpha=False).samples).hexdigest()
        same = actual == expected
        print(f"{path.name}: {'exact' if same else 'different rendering'} at 144 dpi")
        if not same:
            failed.append(number)
    if failed:
        parser.exit(1, f"Pixel comparison differs for {failed}. See README for fonts and environment.\n")


if __name__ == "__main__":
    main()

