#!/usr/bin/env python3
"""Compatibility entry point for the local publication figure builder."""
import runpy
from pathlib import Path
runpy.run_path(str(Path(__file__).with_name("make_publication_figures.py")),run_name="__main__")
runpy.run_path(str(Path(__file__).with_name("make_supplementary_figures.py")),run_name="__main__")
