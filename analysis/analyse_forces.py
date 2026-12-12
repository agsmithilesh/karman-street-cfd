"""
Reads the drag and lift history that Fluent writes during a run (the report
file, *.out) and works out:

  * mean drag coefficient Cd
  * lift coefficient amplitude Cl'
  * shedding frequency f, and from it the Strouhal number St = f D / U

Usage (from the repo folder):

    # one report file with both cd and cl in it
    python analysis/analyse_forces.py fluent/report_files/re100_medium.out

    # or two files, if you made separate Drag and Lift report files
    python analysis/analyse_forces.py fluent/report_files/cd-rfile.out fluent/report_files/cl-rfile.out --name re100_medium

    python analysis/analyse_forces.py ... --skip 100

--skip: ignore the first part of the run (in seconds of flow time). At the
start the wake hasn't begun shedding yet, so those numbers aren't the answer.
Default: ignore the first half.

Because we set D = 1 m and U = 1 m/s in Fluent, St is simply equal to f.
If you used other values, pass --diameter and --velocity.

The plot goes to results/<name>.png (name = --name, or the first file's name).
"""

import argparse
import re
from pathlib import Path

import matplotlib

matplotlib.use("Agg")  # save plots to files, no window needed
import matplotlib.pyplot as plt
import numpy as np


def read_fluent_report(path):
    """Fluent report files look roughly like this:

        "cd-cl-rfile"
        "Time Step" "cd" "cl" "flow-time"
        ("Time Step" "cd" "cl" "flow-time")
        1 1.9541 0.0012 0.02
        2 1.8210 0.0011 0.04
        ...

    The column names are the names you gave your report definitions, so we
    take them from the last line in quotes before the numbers start.
    Returns a dict {column name: numpy array}.
    """
    names = None
    rows = []
    for line in open(path):
        line = line.strip()
        if not line:
            continue
        if '"' in line:
            found = re.findall(r'"([^"]*)"', line)
            if len(found) > 1:
                names = found
            continue
        try:
            rows.append([float(x) for x in line.split()])
        except ValueError:
            continue  # skip anything else that isn't a row of numbers
    if names is None or not rows:
        raise ValueError(f"couldn't find a header and data in {path}")
    data = np.array(rows)
    return {name: data[:, i] for i, name in enumerate(names[: data.shape[1]])}


def read_report_files(paths):
    """Read one or more report files and line them up by time step.

    If you made separate Drag and Lift report files, Fluent writes e.g.
    cd-rfile.out and cl-rfile.out, each with its own time column. We match
    rows by the first column (the time step or iteration number), keeping only
    steps that appear in every file.
    """
    tables = [read_fluent_report(p) for p in paths]
    if len(tables) == 1:
        return tables[0]
    step_name = [list(t)[0] for t in tables]
    common = tables[0][step_name[0]]
    for t, sn in zip(tables[1:], step_name[1:]):
        common = np.intersect1d(common, t[sn])
    merged = {}
    for t, sn in zip(tables, step_name):
        _, idx, _ = np.intersect1d(t[sn], common, return_indices=True)
        for col, values in t.items():
            if col not in merged:
                merged[col] = values[idx]
    return merged


def find_column(columns, *keywords):
    """Pick the column whose name contains one of the keywords (any case)."""
    for name in columns:
        if any(k in name.lower() for k in keywords):
            return name
    raise KeyError(f"no column matching {keywords} in {list(columns)}")


def shedding_frequency(t, signal):
    """Frequency of the strongest oscillation in the signal, using the FFT.

    1. Interpolate onto evenly spaced times (the FFT needs equal spacing).
    2. Remove the mean and multiply by a Hann window (reduces "leakage").
    3. FFT, zero-padded so the frequency grid is fine.
    4. The biggest peak is the shedding frequency.
    """
    dt = np.median(np.diff(t))
    t_even = np.arange(t[0], t[-1], dt)
    s = np.interp(t_even, t, signal)
    s = (s - s.mean()) * np.hanning(len(s))

    n_fft = 8 * len(s)
    spectrum = np.abs(np.fft.rfft(s, n_fft))
    freqs = np.fft.rfftfreq(n_fft, dt)
    spectrum[0] = 0  # ignore the zero-frequency (mean) part
    return freqs[np.argmax(spectrum)], freqs, spectrum


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("report_files", nargs="+", help="Fluent report file(s) (.out), one or several")
    ap.add_argument("--name", help="name for the plot and printout, e.g. re100_medium")
    ap.add_argument("--skip", type=float, help="ignore flow time before this [s]")
    ap.add_argument("--diameter", type=float, default=1.0, help="cylinder diameter D [m]")
    ap.add_argument("--velocity", type=float, default=1.0, help="inlet velocity U [m/s]")
    args = ap.parse_args()

    cols = read_report_files(args.report_files)
    try:
        t = cols[find_column(cols, "flow-time", "flow time")]
    except KeyError:
        # a steady run (Re 20, 40) has iterations instead of time
        t = cols[find_column(cols, "iteration", "time step")]
        print("(steady run: no flow time in the file, using iterations instead)")
    cd = cols[find_column(cols, "cd", "drag")]
    cl = cols[find_column(cols, "cl", "lift")]

    t_skip = args.skip if args.skip is not None else t[-1] / 2
    keep = t >= t_skip
    if keep.sum() < 50:
        raise SystemExit("not enough data after --skip; run longer or lower --skip")

    cd_mean = cd[keep].mean()
    cl_amp = (cl[keep].max() - cl[keep].min()) / 2

    name = args.name or Path(args.report_files[0]).stem
    print(f"{name}: using flow time {t_skip:.1f} to {t[-1]:.1f} s")
    print(f"  mean Cd          = {cd_mean:.3f}")
    print(f"  Cl amplitude     = {cl_amp:.3f}")

    shedding = cl_amp > 0.01  # below this the wake is steady
    if shedding:
        f, freqs, spectrum = shedding_frequency(t[keep], cl[keep])
        st = f * args.diameter / args.velocity
        cycles = f * (t[-1] - t_skip)
        print(f"  shedding freq. f = {f:.4f} Hz")
        print(f"  Strouhal St      = {st:.4f}")
        if cycles < 8:
            print(f"  (only {cycles:.0f} shedding cycles were used - run longer for a more reliable St)")
    else:
        print("  no shedding: the wake is steady (expected below Re ~ 47)")

    # ---- plot ----
    fig, axes = plt.subplots(1, 2, figsize=(12, 4), gridspec_kw={"width_ratios": [2, 1]})
    axes[0].plot(t, cd, label="Cd (drag)")
    axes[0].plot(t, cl, label="Cl (lift)")
    axes[0].axvspan(t_skip, t[-1], color="0.92", label="part used")
    axes[0].set_xlabel("flow time [s]")
    axes[0].set_ylabel("coefficient")
    axes[0].set_title(name)
    axes[0].legend()
    if shedding:
        axes[1].plot(freqs, spectrum / spectrum.max())
        axes[1].axvline(f, color="k", ls="--")
        axes[1].set_xlim(0, 4 * f)
        axes[1].set_title(f"lift spectrum: St = {st:.3f}")
    else:
        axes[1].text(0.5, 0.5, "steady wake", ha="center", transform=axes[1].transAxes)
    axes[1].set_xlabel("frequency [Hz]")
    for ax in axes:
        ax.grid(alpha=0.3)
    fig.tight_layout()

    out = Path(__file__).resolve().parents[1] / "results" / f"{name}.png"
    out.parent.mkdir(exist_ok=True)
    fig.savefig(out, dpi=150)
    print(f"  plot saved to {out}")


if __name__ == "__main__":
    main()
