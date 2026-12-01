"""Theta scans of TlIn (LU, series expansion orders 1-3, domain sweep orders 1-3), -90 to 90 deg in 1 deg steps.

Reads runs/<TlIn id>/<method>/data/scan/*/theta_scan_*.txt, column 4 is the cross section. Writes plots/tlin/.
Two panels share a linear y-axis: left = LU and series orders, right = LU and domain sweep orders.
"""
import pathlib
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = pathlib.Path(__file__).resolve().parent
RUN = HERE / "runs" / "r_0792_s_0221_ke_835.76_TlIn_cesiumchloride_o_m21m1_phi_294.4"
OUT = HERE / "plots" / "tlin"
OUT.mkdir(parents=True, exist_ok=True)

STYLE = {  # method: (label, color, linestyle)
    "LU": ("LU (inversion)", "black", "-"),
    "exp1": ("series order 1", "tab:cyan", ":"),
    "exp2": ("series order 2", "tab:green", ":"),
    "exp3": ("series order 3", "tab:blue", ":"),
    "dom1": ("domain sweep 1", "tab:red", "--"),
    "dom2": ("domain sweep 2", "tab:orange", "--"),
    "dom3": ("domain sweep 3", "tab:purple", "--"),
}


def scan(method):
    files = sorted((RUN / method / "data").rglob("theta_scan_*.txt"))
    d = np.atleast_2d(np.loadtxt(files[0], comments="#"))
    return d[:, 0], d[:, 3]


def plot_group(ax, methods):
    for m in methods:
        th, cs = scan(m)
        ok = np.isfinite(cs)
        label, color, ls = STYLE[m]
        ax.plot(th[ok], cs[ok], ls, color=color, lw=2 if m == "LU" else 1.5, label=label)
    ax.set_xlabel("theta (deg)")
    ax.grid(alpha=0.3)
    ax.legend(fontsize=8, loc="best")


fig, (a1, a2) = plt.subplots(1, 2, figsize=(12, 5), sharey=True)
plot_group(a1, ["LU", "exp1", "exp2", "exp3"])
plot_group(a2, ["LU", "dom1", "dom2", "dom3"])
a1.set_ylabel("cross section, column 4")
a1.set_title("LU and series expansion, orders 1-3", fontsize=10)
a2.set_title("LU and domain sweep, orders 1-3", fontsize=10)
fig.suptitle("Theta scan, TlIn, 835.76 eV, 128 atoms", fontsize=11)
fig.tight_layout()
out = OUT / "theta_scan_TlIn.png"
fig.savefig(out, dpi=150)
plt.close(fig)
print("wrote", out)
