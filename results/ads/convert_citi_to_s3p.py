"""Convert the ADS CITI export to a standard Touchstone v1 .s3p file.

ADS writes ``array3.citi`` with the nine S-parameters in row-major order
(``DATA S[1,1]``, ``S[1,2]``, ``S[1,3]``, ``S[2,1]``, ...).  Touchstone v1
also stores 3-port files row-major, one matrix row per line.  The Windows
helper wrote the .s3p column-major on a single line, which is only harmless
because this particular matrix is reciprocal.  This script regenerates the
.s3p from the canonical CITI export in the standard order.

Run from the project root:

    python results/ads/convert_citi_to_s3p.py
"""
from __future__ import annotations

from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
RUN = ROOT / "results" / "ads" / "array3_3p7GHz_wrk"
CITI = RUN / "array3.citi"
OUT = ROOT / "results" / "ads" / "array_3p7GHz.s3p"


def read_citi(path: Path):
    lines = path.read_text(encoding="ascii", errors="replace").splitlines()
    i0 = lines.index("VAR_LIST_BEGIN")
    i1 = lines.index("VAR_LIST_END")
    freqs = np.array([float(x) for x in lines[i0 + 1 : i1] if x.strip()])

    blocks = []
    i = i1 + 1
    while i < len(lines):
        if lines[i].strip() == "BEGIN":
            data = []
            i += 1
            while i < len(lines) and lines[i].strip() != "END":
                s = lines[i].strip()
                if s:
                    re, im = s.split(",")
                    data.append(complex(float(re), float(im)))
                i += 1
            blocks.append(np.array(data))
        i += 1
    return freqs, blocks


def main() -> None:
    freqs, blocks = read_citi(CITI)
    s = np.zeros((len(freqs), 3, 3), dtype=complex)
    for k in range(9):
        row, col = divmod(k, 3)
        s[:, row, col] = blocks[k]

    with OUT.open("w", encoding="ascii", newline="\n") as fh:
        fh.write("! ADS 2017 Momentum array export, standard Touchstone v1\n")
        fh.write("! Regenerated from the canonical CITI export array3.citi\n")
        fh.write("! Ports: P1 left, P2 centre, P3 right; reference 50 ohm\n")
        fh.write("! Data order: row-major, one matrix row per line\n")
        fh.write("!   S11 S12 S13 / S21 S22 S23 / S31 S32 S33\n")
        fh.write("# GHz S RI R 50.0\n")
        for freq, matrix in zip(freqs / 1e9, s):
            for row in range(3):
                tokens = [f"{freq:.10f}"] if row == 0 else []
                for col in range(3):
                    tokens.append(f"{matrix[row, col].real:.10e}")
                    tokens.append(f"{matrix[row, col].imag:.10e}")
                fh.write(" ".join(tokens) + "\n")
    print(f"wrote {OUT} ({len(freqs)} points, row-major)")


if __name__ == "__main__":
    main()
