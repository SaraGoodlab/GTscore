"""Check that all flags displayed by the CLI entry points are in the manual."""
import re
import subprocess
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
OPTION = re.compile(r"(?<![\w-])(?:--[A-Za-z][\w-]*|-[A-Za-z])(?![\w-])")
COMMANDS = (
    ("Rscript", "GTscore_pipeline.R"),
    ("perl", "AmpliconReadCounter.pl"),
    ("perl", "DemultiplexGTseq.pl"),
    ("perl", "matchReads.pl"),
    ("perl", "seqMismatchPositions.pl"),
)


def main():
    documented = set(OPTION.findall((ROOT / "MANUAL.md").read_text(encoding="utf-8")))
    missing = []
    for interpreter, script in COMMANDS:
        help_text = subprocess.check_output([interpreter, ROOT / script, "--help"], text=True)
        options = set(OPTION.findall(help_text)) | {"--help"}
        missing.extend(f"{script}: {option}" for option in sorted(options - documented))
    if missing:
        raise SystemExit("Options missing from MANUAL.md:\n" + "\n".join(missing))


if __name__ == "__main__":
    main()
