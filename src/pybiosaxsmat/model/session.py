"""The state the tabs share.

In pySAXSproc the session also holds the loaded image, geometry, mask and
conversion settings; the 1-D tabs only ever use the home folder, so this is
that part alone.  Grow it here when SEC-SAXS / TR-SAXS need shared state.
"""

from __future__ import annotations

import os
from dataclasses import dataclass


@dataclass
class Session:
    #: Where file dialogs open; set with File > Set home folder, remembered.
    home_directory: str = ""

    def start_directory(self) -> str:
        """The home folder if it exists, else the user's home -- never the
        folder Python was started from."""
        if self.home_directory and os.path.isdir(self.home_directory):
            return self.home_directory
        return os.path.expanduser("~")
