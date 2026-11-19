"""Regenerate every ThermoFlow result, figure and document from scratch (runs are cached by case.in + executable hash).

  .venv/bin/python tools/reproduce_thermoflow.py
Order: verification -> design study/optimization -> transient -> extensions -> figures -> animation -> report + poster.
About 4 minutes on one laptop core the first time; seconds when cached.
"""
import pathlib, subprocess, sys, time

TOOLS = pathlib.Path(__file__).resolve().parent
STEPS = ["cht_verify.py", "cht_design.py", "cht_transient.py", "cht_extras.py",
         "thermoflow_figures.py", "thermoflow_media.py", "build_docs.py"]

if __name__ == "__main__":
    for s in STEPS:
        t = time.time()
        print(f"== {s}", flush=True)
        subprocess.run([sys.executable, str(TOOLS / s)], check=True)
        print(f"   done in {time.time() - t:.0f} s", flush=True)
