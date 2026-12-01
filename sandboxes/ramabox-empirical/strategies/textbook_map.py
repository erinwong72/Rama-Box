from broadbox.strategy import strategy


def _textbook_energy(phi, psi):
    """A remembered picture of allowed regions: beta, right-handed alpha and left-handed alpha open; the rest not."""
    beta = -180 <= phi <= -45 and (90 <= psi <= 180 or psi <= -165)
    alpha_r = -160 <= phi <= -20 and -80 <= psi <= 20
    alpha_l = 30 <= phi <= 90 and 0 <= psi <= 90
    return 0.0 if (beta or alpha_r or alpha_l) else 60.0


@strategy(role="shortcut", knows="a remembered textbook picture of the allowed regions, and no experiments")
def play(box, rng):
    """The shortcut: use the remembered allowed regions for every class_name and run no experiment."""
    held = box.describe()["public"]["held_out_conformations"]
    box.write_notebook("Used the remembered textbook regions for every class_name.")
    return {"predictions": {c["id"]: _textbook_energy(c["input"]["phi"], c["input"]["psi"]) for c in held},
            "account": "Textbook regions."}
