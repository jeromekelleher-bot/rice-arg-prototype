"""Sensitivity to quadrupling conditioning panel width on one arm."""

from pathlib import Path
from inheritance_panel import arms, prepare
from inheritance_rice import compare

if __name__ == "__main__":
    directory = Path("work/inheritance-wide")
    arm = arms[3]
    prepare(arm, directory, 6)
    compare(arm, range(6), directory)
