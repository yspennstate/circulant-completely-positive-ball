# How far the all-ones circulant is from the boundary of the completely positive cone

[Paper (PDF)](paper/main.pdf)

Paper and certificates for the question in Remark V.15 of Gulati, Nechita and Singh
(J. Math. Phys. 66 (2025) 122202, arXiv:2501.04786): the radius of the largest ball, in the full first-row norm, around the
all-ones vector inside the completely positive circulant slice of order d.

Paper: https://doi.org/10.5281/zenodo.24774886

- `paper/` the paper (`main.tex`, `main.pdf`).
- `certs_8_12/` certificates for 8 <= d <= 12 (`certificates.json`, `partial_dimension_12.json`)
  with `check_certificates.py`, the parity witnesses at d = 12 (`check_twelve.py`), and the
  vertex enumeration of the face {1,6} at d = 16 (`check_sixteen.py`).
- `certs_13_16/` certificates for 13 <= d <= 16 (`certificates.json`) with `check_faces.py`,
  the supporting segment at d = 16 (`check_16.py`) and the interval arithmetic they share
  (`interval.py`).

The programs use only the Python standard library (3.8 or later) and exact rational
interval arithmetic. Run each from its own directory:

    cd certs_8_12  && python check_certificates.py && python check_twelve.py && python check_sixteen.py
    cd certs_13_16 && python check_faces.py && python check_16.py

`checks_output.txt` is the output of these five commands on a fresh clone.
