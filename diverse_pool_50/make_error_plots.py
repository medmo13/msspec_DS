"""Pointwise error of domain sweep order 3 against LU, theta by theta, for three samples.

Top row: LU and domain sweep order 3 cross sections. Bottom row: pointwise error in % (no gate: the 10% gate is on relative L2).
The error is the same definition as platform_common.compare(): |test - ref| / max(|ref|, 1e-3 * max|ref|) * 100.
Reads runs/<id>/{LU,dom3}/data/**/*theta*.txt (column 3 is the cross section). Writes plots/error/.
"""
import pathlib
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = pathlib.Path(__file__).resolve().parent
RUNS, OUT = HERE / "runs", HERE / "plots" / "error"
OUT.mkdir(parents=True, exist_ok=True)
SAMPLES = ["Nb", "Ni_E5.0_p6", "r_0293_s_0085_ke_806.27_Si_diamond_o_10m2_phi_176.3"]

plt.rcParams.update({"font.size": 8})


def scan(run, method):
    files = sorted((RUNS / run / method / "data").rglob("*theta*.txt"))
    d = np.atleast_2d(np.loadtxt(files[0], comments="#"))
    return d[:, 0], d[:, 3]


def pointwise_pct(ref, test):
    floor = 1e-3 * np.max(np.abs(ref))
    return 100 * np.abs(test - ref) / np.maximum(np.abs(ref), floor)


def find_run(name):
    if name == "Nb":
        return next(p.name for p in RUNS.iterdir() if "_Nb_" in p.name)
    return name


fig, axs = plt.subplots(2, len(SAMPLES), figsize=(4.6 * len(SAMPLES), 6.2), sharex=True)
for col, sample in enumerate(SAMPLES):
    run = find_run(sample)
    th, lu = scan(run, "LU")
    _, dom = scan(run, "dom3")
    err = pointwise_pct(lu, dom)
    print(f"{run}: max pointwise error {err.max():.2f}% at theta {th[err.argmax()]:g} deg")

    top, bot = axs[0, col], axs[1, col]
    ok_lu, ok_dom = lu > 0, dom > 0
    top.plot(th[ok_lu], lu[ok_lu], "-", color="black", lw=1.8, label="LU (inversion)")
    top.plot(th[ok_dom], dom[ok_dom], "--", color="tab:red", lw=1.3, label="domain sweep 3")
    top.set_yscale("log")
    top.set_title(run.split("_ke_")[-1] if "_ke_" in run else run, fontsize=8)
    top.set_ylabel("cross section")
    top.legend(fontsize=7, loc="lower center")
    top.grid(alpha=0.3)

    bot.plot(th, err, "-", color="tab:red", lw=1.0)
    bot.set_yscale("log")
    bot.set_xlabel(r"$\theta$ (deg)")
    bot.set_ylabel("pointwise error (%)")
    bot.set_title(f"max {err.max():.1f}% at {th[err.argmax()]:g} deg", fontsize=8)
    bot.grid(alpha=0.3)
    bot.set_xlim(-90, 90)

fig.tight_layout()
out = OUT / "domain3_pointwise_error.png"
fig.savefig(out, dpi=200)
plt.close(fig)
print("wrote", out)
