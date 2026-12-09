"""Entry point for the standalone (PyInstaller) build.

Double-clicking the executable starts the browser app; any command-line
arguments are passed through to the normal prettymolecule CLI.
"""
import sys

from prettymolecule.core import main

if __name__ == "__main__":
    if len(sys.argv) == 1:
        sys.argv.append("--interactive")
    main()
