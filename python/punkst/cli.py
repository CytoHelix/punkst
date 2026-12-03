"""Run the file-based punkst workflows from Python."""

import os
from pathlib import Path
import subprocess

from . import _lda


def run(command, *args, executable=None, capture_output=False, **options):
    """Run a punkst command and return a subprocess.CompletedProcess.

    Keyword names use underscores for dashes. True adds a flag, False and
    None omit it, and lists or tuples supply multiple values. Positional
    arguments are passed verbatim. Logs stream by default. A nonzero exit
    raises subprocess.CalledProcessError.
    """
    if executable is None:
        binary_name = "punkst.exe" if os.name == "nt" else "punkst"
        executable = os.environ.get("PUNKST_BIN") or Path(_lda.__file__).with_name("bin") / binary_name
    argv = [executable, command, *map(str, args)]
    for name, value in options.items():
        if value is None or value is False:
            continue
        flag = "--" + name.rstrip("_").replace("_", "-")
        argv.append(flag)
        if value is True:
            continue
        if isinstance(value, (tuple, list)):
            if not value:
                raise ValueError(f"{flag} requires at least one value")
            argv.extend(map(str, value))
        else:
            argv.append(str(value))
    return subprocess.run(argv, check=True, text=True, capture_output=capture_output)
