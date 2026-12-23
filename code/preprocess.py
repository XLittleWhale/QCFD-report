"""Extract the two published cases from a local QCFluid checkout."""
from pathlib import Path
import argparse
import shutil

import numpy as np
from openpyxl import load_workbook

ROOT = Path(__file__).resolve().parent
TIMES = ("0", "pi_over_4", "pi_over_2")
CASES = (
    ("case_01_diverging_flow", "Fig2", ("diverging_flow",)),
    ("case_02_decaying_vortex", "Fig3", ("vortex_phi_p", "vortex_phi_m")),
)


def read_workbook(path):
    """Drop workbook row and column labels, preserving [y, x] and all repeats."""
    book = load_workbook(path, read_only=True, data_only=True)
    try:
        fields = {key: np.asarray(list(book[key].values)[1:], dtype=float)[:, 1:]
                  for key in book.sheetnames if key not in ("x", "y")}
        if not fields or any(f.shape != (32, 32) for f in fields.values()):
            raise ValueError(f"Unexpected grid in {path}")
        return fields
    finally:
        book.close()


def prepare(source):
    data = source / "data_availability"
    for name, figure, components in CASES:
        dest = ROOT / name
        for directory in ("qasm", "inputs"):
            (dest / directory).mkdir(parents=True, exist_ok=True)
        for t in TIMES:
            for component in components:
                src = data / "Exp_circuit" / f"{component}_t={t}.qasm"
                shutil.copyfile(src, dest / "qasm" / f"{component}_t_{t}.qasm")
            for kind, label in (("Ideal", "ideal"), ("Exp", "chip")):
                fields = read_workbook(data / figure / f"{kind}_t={t}.xlsx")
                np.savez_compressed(dest / "inputs" / f"{label}_t_{t}.npz", **fields)
        print(f"{name}: {len(components) * len(TIMES)} circuits, 6 reference arrays")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", nargs="?", type=Path,
                        default=ROOT.parent / "temp" / "references" / "qcfluid",
                        help="Path to a QCFluid checkout (only needed to refresh inputs)")
    prepare(parser.parse_args().source)
