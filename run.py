#!/usr/bin/env python3
"""Run the Python checks. Use --full for the independent C++ check as well."""
from pathlib import Path
import tempfile
import subprocess
import sys
import os

here = Path(__file__).resolve().parent
scripts = ('volume', 'encode', 'growth', 'eliminate', 'ranks', 'trees',
           'category', 'single', 'short_checks', 'thresholds', 'folds')
if __name__ == '__main__':
    for script in scripts:
        print(f'--- {script}.py ---', flush=True)
        subprocess.run([sys.executable, '-B', script + '.py'], cwd=here, check=True)
    print(f'All {len(scripts)} Python checks passed.',flush=True)
    if '--full' in sys.argv:
        with tempfile.TemporaryDirectory() as work:
            exe=Path(work)/'returns'
            subprocess.run([os.environ.get('CXX','c++'),'-O3','-std=c++17',
                            'returns.cpp','-o',str(exe)],cwd=here,check=True)
            subprocess.run([str(exe),'18'],cwd=here,check=True)
