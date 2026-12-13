"""Verify the SHA-256 manifest of this source release using the standard library."""
import hashlib
import json
from pathlib import Path


def main():
    root = Path(__file__).resolve().parent
    manifest = json.loads((root / "SHA256.json").read_text(encoding="utf-8"))
    for name, expected in manifest["repository"].items():
        with (root / name).open("rb") as stream:
            if hashlib.file_digest(stream, "sha256").hexdigest() != expected:
                raise SystemExit(f"Checksum mismatch: {name}")
    for name, expected in manifest["release_assets"].items():
        asset = root / name
        if not asset.is_file():
            print(f"Optional release asset is absent: {name}")
            continue
        with asset.open("rb") as stream:
            if hashlib.file_digest(stream, "sha256").hexdigest() != expected:
                raise SystemExit(f"Checksum mismatch: {name}")
    print(f"Verified {len(manifest['repository'])} repository files and all present release assets.")


if __name__ == "__main__":
    main()
