"""Export EIG kernel matrices for materials with rho(K) > 1 (opt-in env hook).

Reuses the helpers of msspec_algo/test_materials_lowKE (which builds against
msspec_algo/msspec_standard) and writes only under divergent_kernels/ here.
Usage: python export_divergent_kernels.py [Material ...]   (default Au Pt AlN Ir)
"""
from __future__ import annotations

import json
import os
import pathlib
import sys

LOWKE = pathlib.Path("external/msspec_algo/test_materials_lowKE")
sys.path.insert(0, str(LOWKE))
from run_order_sweep import cases, make_eig_script, run_measured  # noqa: E402

OUT = pathlib.Path(__file__).resolve().parent / "divergent_kernels"


def main(materials):
    """Each item is NAME, or NAME@ENERGY@SOURCE_SCRIPT for a custom cluster."""
    sources = dict(cases())
    energies = json.loads((LOWKE / "KE_MAP.json").read_text())
    for item in materials:
        material, *extra = item.split("@")
        if extra:
            energies[material] = float(extra[0])
        if len(extra) > 1:
            sources[material] = pathlib.Path(extra[1])
        matrix_path = OUT / "matrices" / f"{material}_kernel.bin"
        matrix_path.parent.mkdir(parents=True, exist_ok=True)
        os.environ["MSSPEC_KERNEL_MATRIX_FILE"] = str(matrix_path)
        script = make_eig_script(sources[material], material,
                                 OUT / "runs" / material,
                                 energies[material], save_eigs=False)
        clu_path = OUT / "matrices" / f"{material}_cluster.clu"
        script = script.replace(
            "calc.shutdown()",
            "import shutil as _sh\n_sh.copy2(__import__('pathlib').Path(calc.tmp_folder)"
            f" / 'output' / 'cluster.clu', {str(clu_path)!r})\ncalc.shutdown()")
        measured = run_measured(material, "eig_matrix_export", script, OUT)
        print(f"{material}: {measured['child_seconds']:.1f}s "
              f"{measured['peak_rss_mib']:.0f} MiB "
              f"{matrix_path.stat().st_size} bytes", flush=True)
    os.environ.pop("MSSPEC_KERNEL_MATRIX_FILE", None)


if __name__ == "__main__":
    main(sys.argv[1:] or ["Au", "Pt", "AlN", "Ir"])
