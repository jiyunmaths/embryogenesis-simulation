from flow import run
from wedge import forcing
from pathlib import Path
import sys
run(Path(sys.argv[1]),sys.argv[2],extra_load=forcing)
