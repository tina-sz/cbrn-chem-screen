"""Module execution entrypoint (`python -m cbrn_chem_screen`)."""

import sys

from cbrn_chem_screen.cli import main

if __name__ == "__main__":
    sys.exit(main())
