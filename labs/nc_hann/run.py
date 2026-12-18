from pathlib import Path
import os
import subprocess
import sys

root = Path(__file__).resolve().parent
out = root / "output"
out.mkdir(exist_ok=True)
env = dict(os.environ, MPLBACKEND="Agg", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
for study in ("response", "windows_nc", "spectrogram", "low_frequency", "log_nc", "cutoff", "hybrid"):
    print(study, flush=True)
    with (out / (study + ".txt")).open("w", encoding="utf-8") as log:
        subprocess.run([sys.executable, str(root / (study + ".py"))],
                       cwd=out,
                       stdout=log,
                       env=env,
                       check=True)
