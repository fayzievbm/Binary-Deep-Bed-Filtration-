"""Regenerate Figures 2, 7, 8 and 10 from archived and revised solver outputs.

Run with Python and the NumPy and Matplotlib versions in requirements.txt.
The paths are relative to this file and the original repository is read only.
"""
from pathlib import Path
from hashlib import sha256
import json
import csv
from collections import defaultdict

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker as mt
from matplotlib.lines import Line2D

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
ROBUST = ROOT / "strengthening" / "robustness" / "results"
IDENT = ROOT / "strengthening" / "identifiability"
INPUTS = {}
BLUE, ORANGE, BLACK = "#2267A0", "#BC531B", "#1B2630"
CASES = {"LL": (BLUE, "-"), "HL": ("#D16A24", "--"),
         "LH": ("#22885B", "-."), "HH": ("#844794", ":")}
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 11, "mathtext.fontset": "dejavusans",
    "axes.spines.top": False, "axes.spines.right": False, "axes.labelsize": 11.5,
    "axes.titlesize": 12, "axes.titlepad": 8, "axes.titlelocation": "left",
    "lines.linewidth": 1.9, "text.color": BLACK, "axes.labelcolor": BLACK,
    "axes.edgecolor": "#39464F", "xtick.color": BLACK, "ytick.color": BLACK,
    "grid.color": "#D9DEE3", "grid.linewidth": .6, "axes.axisbelow": True,
    "legend.frameon": False, "legend.fontsize": 10, "pdf.fonttype": 42,
    "savefig.dpi": 300, "savefig.facecolor": "white", "path.simplify": False,
})


def source(path):
    INPUTS[path.relative_to(ROOT).as_posix()] = sha256(path.read_bytes()).hexdigest()
    return path


def rows(path):
    with source(path).open(newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def read_json(path):
    return json.loads(source(path).read_text(encoding="utf-8"))


def save(fig, number):
    path = HERE / f"Figure_{number:02d}"
    fig.savefig(path.with_suffix(".png"))
    fig.savefig(path.with_suffix(".pdf"), metadata={"CreationDate": None,
                                                    "ModDate": None})
    plt.close(fig)


def comparison():
    # The two prescribed feeds are the same in both constant-drop runs.
    fig, axes = plt.subplots(2, 2, figsize=(9, 6))
    fig.subplots_adjust(left=.105, bottom=.114, top=.92, right=.983,
                        wspace=.30, hspace=.45)
    handles = []
    for stem, color, style, label in [
        ("linear", "#62676B", "--", "Original linear kinetics"),
        ("multistage", "#0072B2", "-", "Multistage kinetics")
    ]:
        series = np.genfromtxt(source(ROOT / "numerics" / f"{stem}.csv"),
                               delimiter=",", names=True)
        t = series["t_star"]
        assert np.isclose(t[-1], .8) and np.allclose(series["delta_p_star"], 10.)
        values = [series["c1_out"] / .05, series["c2_out"] / .01,
                  series["u_star"], series["B1_integral"] + series["B2_integral"]]
        for ax, v in zip(axes.flat, values):
            curve, = ax.plot(t, v, color=color, ls=style, label=label)
        handles.append(curve)
    labels = [r"$c_{1,\mathrm{out}}/c_{1,\mathrm{in}}$",
              r"$c_{2,\mathrm{out}}/c_{2,\mathrm{in}}$", r"Darcy flux $U^*$",
              "Retained solid inventory"]
    for ax, tag, label in zip(axes.flat, "abcd", labels):
        ax.set(xlabel=r"Time $t^*=U_0 t/L$", ylabel=label, xlim=(-.01, .81),
               xticks=np.linspace(0, .8, 5))
        ax.grid()
        x, y = (.90, .17) if tag in "ab" else ((.90, .96) if tag == "c" else (.033, .96))
        ax.text(x, y, f"({tag})", transform=ax.transAxes, va="top", fontsize=12)
    fig.legend(handles=handles, ncol=2, loc="upper center", bbox_to_anchor=(.53,1.01),
               fontsize=11, handlelength=2.9)
    save(fig, 2)


def smoothing():
    record = read_json(ROBUST / "smoothing_results.json")
    solutions = rows(ROBUST / "local_root_map.csv")
    widths = record["widths"]
    paths = {}
    for f in widths:
        for case in CASES:
            path = ROBUST / f"smooth_f{f:g}_n160_{case}_fields.npz"
            with np.load(source(path), allow_pickle=False) as data:
                assert np.isclose(data["time"][-1], 10.)
                paths[f, case] = (data["time"], data["u"], data["final"][1].mean(axis=1))

    fig, axes = plt.subplots(2, 2, figsize=(9.2, 6.5))
    fig.subplots_adjust(left=.093, right=.981, top=.936, bottom=.095,
                        hspace=.79, wspace=.255)
    for i, ax in enumerate(axes[0]):
        species = i + 1
        threshold = record["parameters_at_sharp_limit"]["B2"][i]
        node = record["local_saddle_nodes"][i]
        fc, bc = node["relative_halfwidth"], node["B"]
        assert node["species"] == species
        stable = defaultdict(list)
        unstable, separators = [], []
        for row in solutions:
            if int(row["species"]) != species:
                continue
            f = float(row["relative_halfwidth"])
            b = float(row["B"])
            if row["classification"] == "stable":
                stable[f].append(b)
            elif row["classification"] == "unstable":
                assert 0. < f < fc
                unstable.append((f, b))
            else:
                assert row["classification"] == "repelling_interface" and f == 0.
                separators.append((f, b))
        assert separators == [(0., threshold)]
        # The upper stable branch persists. The lower branch and unstable branch
        # meet at the separately computed local saddle-node point (fc, bc).
        upper, lower = [], []
        for f, roots in sorted(stable.items()):
            upper.append((f, max(roots)))
            if f < fc:
                assert len(roots) == 2
                lower.append((f, min(roots)))
            else:
                assert len(roots) == 1
        for branch, color, style in [(upper, BLUE, "-"),
                                     (lower + [(fc, bc)], BLUE, "-"),
                                     (unstable + [(fc, bc)], ORANGE, "--")]:
            xx, yy = np.asarray(branch).T
            ax.plot(xx, yy * 1e3, color=color, ls=style, zorder=2)
        # The local map already distinguishes the repelling sharp interface.
        # No point at f = 0 is included in the unstable smooth root series.
        ax.scatter(0., 1e3 * threshold, marker="D", s=48, edgecolors=ORANGE,
                   facecolors="white", linewidths=1.7, zorder=7)
        for f in widths:
            for case in CASES:
                b = paths[f, case][2][i]
                ax.scatter(f, 1e3 * b, marker="o", s=25, edgecolors=BLACK,
                           linewidths=1., facecolors="none", zorder=4)
        ax.axvline(fc, color="#6C757E", lw=1.2, ls=":", zorder=1)
        ax.scatter(fc, bc * 1e3, color=BLACK, s=34, zorder=6)
        ax.text(fc+.015, .50, rf"$f_{{c{species}}}$" + "\n" + f"{fc:.5f}",
                transform=ax.get_xaxis_transform(), va="center", fontsize=10.5)
        ax.set(xlabel=r"Relative halfwidth $f=\delta_i/T_i$",
               ylabel=rf"Deposit $10^3 B_{species}$", xlim=(-.036, .755),
               xticks=np.arange(0., .75, .1),
               title=f"({'ab'[i]}) Type {species} local roots and final deposits")
        ax.margins(y=.115)
        ax.grid(axis="y")
    keys = [
        Line2D([], [], color=BLUE, label="Stable root"),
        Line2D([], [], color=ORANGE, ls="--", label="Unstable root"),
        Line2D([], [], color=ORANGE, marker="D", markerfacecolor="white", mew=1.6,
               ms=6.5, ls="none", label="Sharp separator"),
        Line2D([], [], color=BLACK, marker="o", ms=5.5, ls="none", label="Merger"),
        Line2D([], [], color=BLACK, marker="o", ms=5.5, markerfacecolor="none",
               ls="none", label="Final mean")
    ]
    fig.legend(handles=keys, ncol=5, bbox_to_anchor=(.518, .503), loc="center",
               columnspacing=1.2, handletextpad=.45, handlelength=1.95)
    for j, ax in enumerate(axes[1]):
        f = (.4, .6)[j]
        for case, (color, style) in CASES.items():
            t, u, _ = paths[f, case]
            ax.plot(t, u, color=color, ls=style, lw=1.8, label=case)
        ax.axvline(2., color="#777777", ls=":", lw=1)
        ax.axvspan(0., 2., color="#E6EBEF", alpha=.65, lw=0, zorder=-1)
        ax.set(title=f"({'cd'[j]}) Flux histories at " + rf"$f={f:g}$",
               xlabel=r"Time $t^*$", ylabel=r"Darcy flux $U^*$", xlim=(0,10),
               ylim=(5.62,10.15))
        ax.grid(axis="y")
        ax.legend(loc="upper right", ncol=2, columnspacing=1.4, handlelength=2.6)
    save(fig, 7)


def gitis():
    data = ROOT / "validation" / "gitis"
    curves = rows(HERE.parent / "statistics" / "results" / "figure8_curves.csv")
    original = rows(data / "figure6_plot_curves.csv")
    points = rows(data / "figure6_experimental_points.csv")
    assert len(points) == 27 and len(curves) == len(original) == 900
    for old, new in zip(original, curves):
        for key in ("published_time_h", "depth_m"):
            assert old[key] == new[key]
    assert any(r["multistage_ratio"] != o["multistage_ratio"] for r, o in zip(curves, original))
    assert any(r["linear_ratio"] != o["linear_ratio"] for r, o in zip(curves, original))
    fig, axes = plt.subplots(1, 3, figsize=(9, 3.6), sharey=True)
    fig.subplots_adjust(left=.088, right=.985, top=.81, bottom=.285, wspace=.17)
    for i, (ax, depth) in enumerate(zip(axes, [.82, 1.02, 1.62])):
        c = [r for r in curves if float(r["depth_m"]) == depth]
        d = [r for r in points if float(r["depth_m"]) == depth]
        assert len(c) == 300 and len(d) == 9
        t = [float(r["published_time_h"]) for r in c]
        assert np.all(np.diff(t) > 0.)
        for key, color, style, name in [("linear_ratio", BLUE, "--", "Linear refit"),
                                         ("multistage_ratio", ORANGE, "-", "Multistage refit")]:
            ax.plot(t, [float(r[key]) for r in c], color=color, ls=style, label=name)
        ax.errorbar([float(r["time_h"]) for r in d],
                    [float(r["concentration_ratio"]) for r in d],
                    xerr=[float(r["time_digitization_envelope_h"]) for r in d],
                    yerr=[float(r["ratio_digitization_envelope"]) for r in d],
                    fmt="o", color=BLACK, ms=4, capsize=2, elinewidth=.8,
                    capthick=.8, zorder=5, label="Digitized symbols")
        role = "Calibration" if i == 0 else "Spatial holdout"
        ax.set(title=f"({'abc'[i]}) {depth:.2f} m\n{role}", xlabel="Published time (h)",
               xlim=(-.25, 7.), xticks=np.arange(0, 7, 2), ylim=(0, .215),
               yticks=np.arange(0, .21, .05))
        ax.grid(axis="y")
    axes[0].set_ylabel("Normalized response")
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, ncol=3, loc="lower center", bbox_to_anchor=(.525, .012),
               fontsize=11, handlelength=2.9)
    save(fig, 8)


def sensitivity():
    profile_dir = HERE.parent / "profiles"
    spectrum = {data: rows(profile_dir / (data + "_singular_values.csv")) for data in ("Gitis", "Alem")}
    fig, axes = plt.subplots(2, 2, figsize=(9, 6.7))
    fig.subplots_adjust(left=.109, right=.977, top=.924, bottom=.097,
                        hspace=.52, wspace=.37)
    ax = axes[0, 0]
    # Each category is a distinct singular-value index within its dataset.
    # Offsets prevent equal normalized values from hiding one another.
    for step, marker, color, offset in [
        (.02, "o", BLUE, -.20), (.01, "s", ORANGE, 0.), (.005, "^", "#357052", .20)
    ]:
        vals = []
        for dataset, n, count in [("Gitis", 160, 3), ("Alem", 120, 2)]:
            row, = [r for r in spectrum[dataset] if int(r["n"]) == n and float(r["cfl"]) == .8
                    and r["coordinates"] == "natural_log" and float(r["step"]) == step]
            y = [float(row[f"sigma{k+1}"]) / float(row["sigma1"]) for k in range(count)]
            np.testing.assert_allclose(y[-1], float(row["smallest_over_largest"]))
            vals.extend(y)
        ax.scatter(np.arange(5)+offset, vals, color=color, marker=marker, s=30,
                   zorder=3, label=str(step))
    ax.set(yscale="log", title="(a) Preliminary finite-step sensitivities",
           xlabel="Singular-value index", ylabel="Singular value / largest",
           xlim=(-.54,4.54), ylim=(.002,4.6))
    ax.set_xticks(range(5), ["1","2","3","1","2"])
    ax.axvline(2.5, color="#818B93", lw=.9, ls=":")
    ax.text(1, 2.45, "Gitis", ha="center", va="center", fontsize=10.5)
    ax.text(3.5, 2.45, "Alem", ha="center", va="center", fontsize=10.5)
    ax.grid(axis="y", which="major")
    ax.yaxis.set_minor_locator(mt.NullLocator())
    ax.legend(loc="lower left", ncol=1, handletextpad=.45, handlelength=.95,
              title="Step", title_fontsize=10, fontsize=10, labelspacing=.25,
              borderaxespad=.3)
    for ax, file, key, color, marker in [
        (axes[0,1], "Gitis_B1_profile.csv", "B1_over_c0", BLUE, "o"),
        (axes[1,0], "alem_capacity_profile.csv", "capacity", ORANGE, "s"),
        (axes[1,1], "alem_beta_profile.csv", "beta_s", "#567737", "o")
    ]:
        data = rows((profile_dir if file.startswith("Gitis") else IDENT) / file)
        if file.startswith("Gitis"):
            anchor, = [float(r[key]) for r in data if float(r["B1_over_c0_factor"]) == 1]
            assert len(data) == 7
        ax.plot([float(r[key]) for r in data], [float(r["RMSE"]) for r in data],
                marker=marker, color=color)
        ax.set_ylabel("Calibration RMSE")
        ax.grid(axis="y")
        ax.margins(y=.10, x=.07)
    ax = axes[0,1]
    ax.axvline(anchor, color=".45", ls=":", lw=1.25, zorder=1)
    ax.set(title="(b) Gitis threshold profile", xlabel=r"Fixed charging threshold $B_1/c_0$")
    ax = axes[1,0]
    ax.set(xscale="log", xlabel=r"Fixed capacity $B_{\mathrm{cap}}$",
           title="(c) Alem capacity profile")
    ax.xaxis.set_minor_locator(mt.NullLocator())
    ax.set_xticks([.01,.015,.02,.03,.04], ["0.01","0.015","0.02","0.03","0.04"])
    ax = axes[1,1]
    ax.set_xscale("symlog", linthresh=1e-7)
    ax.set(title="(d) Alem detachment profile", xlabel=r"Fixed detachment $\beta_s^*$")
    ax.set_xticks([0,1e-7,1e-6,1e-5,1e-4,1e-3,1e-2])
    save(fig, 10)


if __name__ == "__main__":
    comparison()
    smoothing()
    gitis()
    sensitivity()
    (HERE / "plot_inputs.json").write_text(
        json.dumps(INPUTS, indent=2, sort_keys=True) + "\n", encoding="utf-8")
