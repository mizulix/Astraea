#!/usr/bin/env python3
"""Compatibility launcher for the refactored Gaia Sky pipeline."""
import sys
from gaia_pipeline import main

if __name__ == "__main__":
    raise SystemExit(main())
