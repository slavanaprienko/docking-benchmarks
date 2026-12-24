"""Matched external CPU engine commands."""

METHODS = ("vina", "qvina2", "gnina", "ensemble", "smina")


def engine_command(engine, tools, source, pdbqt, destination, center, size):
    """The matched CPU protocol: fixed engine arguments and output layout."""
    box = [item for name, values in (("center", center), ("size", size))
           for axis, v in zip("xyz", values) for item in ("--" + name + "_" + axis, str(v))]
    cmd = [tools / ("gnina" if engine == "ensemble" else engine), "--cpu", "1", "--seed", "17", "--num_modes", "9",
           "--exhaustiveness", "8", *box]
    if engine in ("gnina", "ensemble", "smina"):
        if engine == "gnina":
            cmd += ["--cnn", "fast"]
        if engine != "smina":
            cmd += ["--cnn_scoring", "rescore", "--no_gpu"]
        cmd += ["-r", source / "protein.pdb", "-l", source / "query.sdf", "-o", destination / "out.sdf"]
    else:
        cmd += ["--receptor", pdbqt / "protein.pdbqt", "--ligand", pdbqt / "query.pdbqt",
                "--out", destination / "out.pdbqt"]
    return cmd
