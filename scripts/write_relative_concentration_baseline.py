#!/usr/bin/env python3
"""Compatibility wrapper; prefer ``python -m mrs_megapress_lcmodel.release.write_relative_concentration_baseline``."""
from mrs_megapress_lcmodel.release.write_relative_concentration_baseline import main

if __name__ == "__main__":
    raise SystemExit(main())
