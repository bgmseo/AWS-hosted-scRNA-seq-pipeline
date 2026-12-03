"""
Run every step in order. Each step stays in its own script, and the run stops at the
first step that fails.
"""
import os
import subprocess
import sys

STEPS = [
    '00_download_convert.py',
    '02_qc_integration.py',
    '03_clustering.py',
    '03-1_visualization.py',
    '03-2_pseudotime.py',
    '04-2_network_analysis.py',
    '05_marker_visualization.py',
]

if __name__ == '__main__':
    here = os.path.dirname(os.path.abspath(__file__))
    for step in STEPS:
        print(f'[RUN] {step}', flush=True)
        subprocess.run([sys.executable, os.path.join(here, step)], check=True)
