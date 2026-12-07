#!/usr/bin/env python3
"""Launch pyBioSAXSmat without installing the package.

Puts ``src/`` on the import path first, so this works straight out of a
checked-out folder.
"""

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "src"))

if __name__ == "__main__":
    from pybiosaxsmat.app import main

    raise SystemExit(main())
