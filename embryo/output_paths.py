"""Storage destination for newly registered studies; historical paths stay immutable."""
import os
from pathlib import Path
DEFAULT_SIMULATION_OUTPUT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output')

def simulation_output_root():
    return Path(os.environ.get('EMBRYO_SIMULATION_OUTPUT',str(DEFAULT_SIMULATION_OUTPUT))).expanduser().resolve()

def study_output(name):
    if not name or name in ('.','..') or Path(name).name!=name or '/' in name or '\\' in name:
        raise ValueError('Expected a single study directory name')
    return simulation_output_root()/'studies'/name
