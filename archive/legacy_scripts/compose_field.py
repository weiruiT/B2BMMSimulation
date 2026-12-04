#!/usr/bin/env python3
"""Compose ANSYS basis fields without third-party Python dependencies."""
import sys
from scripts.fieldmap_tools import main

if __name__ == '__main__':
    try:
        sys.exit(main())
    except (ValueError, OSError) as exc:
        print(f'ERROR: {exc}', file=sys.stderr)
        sys.exit(1)
