#!/usr/bin/env python3
"""Compatibility wrapper; prefer ``python -m mrs_megapress_lcmodel.release.publish_quant_results``."""
from mrs_megapress_lcmodel.release.publish_quant_results import main

if __name__ == "__main__":
    raise SystemExit(main())
