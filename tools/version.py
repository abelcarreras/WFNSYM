#!/usr/bin/env python3
"""Print the package version, defined in python/wfnsympy/__init__.py"""
import re
from pathlib import Path

init_file = Path(__file__).resolve().parents[1] / 'python' / 'wfnsympy' / '__init__.py'
print(re.search(r"^__version__ = '(.+)'", init_file.read_text(encoding='utf-8'), re.M).group(1))
