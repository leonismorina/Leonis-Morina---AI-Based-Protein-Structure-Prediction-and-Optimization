"""Project commands (Windows, macOS, Linux).

    python tasks.py setup      install the dependencies (matplotlib, pytest)
    python tasks.py test       run the tests
    python tasks.py demo       guided tour on one small protein: model, search space, B&B, moves, SA
    python tasks.py fold ...   fold ONE protein you give it (see src/fold.py or README) -> structure + metrics
    python tasks.py run        run every algorithm on n = 12..50 with 5 seeds -> results/*.csv (about 3 min)
    python tasks.py plots      charts from results/ -> docs/figures/, full results table -> docs/REPORT.md
    python tasks.py check      requirements checklist (docs/REQUIREMENTS.md)
"""

from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
sys.path[:0] = [str(ROOT / "src"), str(ROOT / "assets")]   # assets/vsi: measuring + chart helpers
os.chdir(ROOT)
for stream in (sys.stdout, sys.stderr):
    try:
        stream.reconfigure(encoding="utf-8")
    except (AttributeError, ValueError):
        pass


def setup(_):
    sys.exit(subprocess.call([sys.executable, "-m", "pip", "install", "-r", "requirements.txt"]))


def test(args):
    sys.exit(subprocess.call([sys.executable, "-m", "pytest", "-q", *(args or ["tests"])]))


def demo(args):
    from demo import main
    main(args)


def fold(args):
    from fold import main
    main(args)


def run(args):
    from run import main
    main(args)


def plots(_):
    from vsi import plots as p, report
    p.main()
    print(report.update(ROOT))


def check(_):
    from vsi.check import check as run_check
    run_check("docs/REQUIREMENTS.md")


COMMANDS = {f.__name__: f for f in (setup, test, demo, fold, run, plots, check)}

if __name__ == "__main__":
    if len(sys.argv) < 2 or sys.argv[1] not in COMMANDS:
        print(__doc__)
        sys.exit(1)
    COMMANDS[sys.argv[1]](sys.argv[2:])
