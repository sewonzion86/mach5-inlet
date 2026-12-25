"""The case generator in openfoam/ needs no OpenFOAM to be checked."""
import json
import re
import subprocess
import sys
from pathlib import Path

import pytest

import inlet_shocks as s

HERE = Path(__file__).resolve().parent / "openfoam"


@pytest.fixture(scope="module")
def case(tmp_path_factory):
    folder = tmp_path_factory.mktemp("inlet")
    subprocess.run([sys.executable, HERE / "make_case.py", "base", "7.6,7,9.4", "0", "0.008"], cwd=folder, check=True, capture_output=True)
    return folder / "runs" / "base"


def test_number_of_cells(case):
    blocks = re.findall(r"\) \((\d+) (\d+) 1\)", (case / "system" / "blockMeshDict").read_text())
    assert sum(int(a) * int(b) for a, b in blocks) == 66_110


def test_two_independent_versions_give_the_same_ramps(case):
    """openfoam/shocks.py solves four equations at once, inlet_shocks.py builds the corners one by one."""
    corner = json.loads((case / "meta.json").read_text())["V"]
    points, lip = s.corners(5.0, (7.6, 7.0, 9.4), corner["L0"][0])
    assert corner["L0"] == pytest.approx(lip, abs=1e-5)
    assert corner["R1"] == pytest.approx(points[1], abs=1e-5)
    assert corner["R2"] == pytest.approx(points[2], abs=1e-5)


def test_every_boundary_has_a_condition(case):
    patches = re.findall(r"^  (\w+)\n  \{\n    type", (case / "system" / "blockMeshDict").read_text(), re.M)
    assert len(patches) == 9
    for field in (case / "0").iterdir():
        text = field.read_text()
        for name in patches:
            assert re.search(rf"^  {name} \{{", text, re.M), (field.name, name)
