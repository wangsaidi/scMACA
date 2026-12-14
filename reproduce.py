"""Build manuscript Figures 2–6, Supplementary Figures 1–7 and Tables S1–S8."""
import argparse
import os
from pathlib import Path
import subprocess
import sys


ROOT = Path(__file__).resolve().parent


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out", type=Path, default=Path("results/paper"))
    cli.add_argument("--only", nargs="+", choices=("main", "supplement", "tables", "final-layout"),
                     default=["main", "supplement", "tables"])
    cli.add_argument("--word", action="store_true", help="Also assemble the selected figure sets in Word")
    cli.add_argument("--source-inputs", type=Path,
                     help="Checked input ZIP for the five figure Source Data workbooks")
    args = cli.parse_args()
    if "final-layout" in args.only:
        if len(args.only) != 1 or args.source_inputs or args.word:
            cli.error("Run --only final-layout as a separate step with its pinned environment.")
        subprocess.run([sys.executable, "-B", str(ROOT / "paper/final_layout/build.py"),
                        "--out", str(args.out.resolve())], check=True)
        return
    source_inputs = args.source_inputs
    bundled = ROOT / "release_assets/scMACA_table_inputs.zip"
    if source_inputs is None and bundled.is_file():
        source_inputs = bundled
    if args.source_inputs and not source_inputs.is_file():
        cli.error(f"Source Data input ZIP does not exist: {source_inputs}")
    folders = {"main": "main_figures", "supplement": "supplementary_figures", "tables": "tables"}
    env = os.environ.copy()
    env.setdefault("MPLBACKEND", "Agg")
    env["PYTHONUTF8"] = "1"
    for key in dict.fromkeys(args.only):
        folder = folders[key]
        out = args.out.resolve() / folder
        command = [sys.executable, "-B", str(ROOT / "paper" / folder / "build.py"), "--out", str(out)]
        if key == "supplement" and args.word:
            command.append("--word")
        if key == "tables":
            if source_inputs:
                command.extend(["--source-inputs", str(source_inputs.resolve())])
            else:
                print("Building S1–S8. Add --source-inputs to also build Figure 2–6 Source Data.", flush=True)
        print(f"Building {folder} in {out}", flush=True)
        subprocess.run(command, check=True, env=env)
        if key == "main" and args.word:
            subprocess.run([sys.executable, "-B", str(ROOT / "paper/main_figures_word.py"),
                            "--artwork", str(out)], check=True, env=env)


if __name__ == "__main__":
    main()
