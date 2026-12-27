"""Apply a registered proper rigid transform without regenerating the ligand graph."""

import math
from .common import require


def check_transform(transform):
    require(
        len(transform) == 4
        and all(len(row) == 3 for row in transform)
        and all(math.isfinite(x) for row in transform for x in row),
        "Invalid frame",
    )
    a, b, c, t = transform
    for i, x in enumerate((a, b, c)):
        for j, y in enumerate((a, b, c)):
            require(abs(sum(u * v for u, v in zip(x, y)) - int(i == j)) < 1.0e-7, "Nonrigid frame")
    triple = sum(
        c[i] * (a[(i + 1) % 3] * b[(i + 2) % 3] - a[(i + 2) % 3] * b[(i + 1) % 3]) for i in range(3)
    )
    require(abs(1.0 - triple) < 1.0e-7, "Reflection")


def project(native, transform):
    """V2000 coordinates are rounded once, to 0.0001 Å, on every platform."""
    check_transform(transform)
    a, b, c, t = transform
    lines = native.decode("ascii").splitlines(keepends=True)
    require(len(lines) > 5 and "V2000" in lines[3] and native.count(b"$$$$") == 1, "Expected one V2000 SDF")
    count = int(lines[3][:3])
    require(0 < count < len(lines) - 4, "Invalid atom count")
    for i in range(4, 4 + count):
        x, y, z = (float(lines[i][j : j + 10]) for j in (0, 10, 20))
        xyz = [x * a[j] + y * b[j] + z * c[j] + t[j] for j in range(3)]
        fields = "".join(f"{v:10.4f}" for v in xyz)
        require(len(fields) == 30 and all(map(math.isfinite, xyz)), "Invalid output coordinates")
        lines[i] = fields + lines[i][30:]
    return "".join(lines).encode("ascii")
