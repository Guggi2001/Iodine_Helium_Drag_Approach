"""One definition of the I+He_21 shell mass (E7).

The Tier-0 extraction mass (G11.2) and the B2 production start mass are the
same quantity, m(21) = MASS_I_ION_AMU + 21*MASS_HE_AMU [amu]. Both must come
from ``physics.shell_schedule.complex_mass_amu``; the comparison is exact
(tolerance 0), because it is the same float expression.
"""

import ast
from pathlib import Path

from i2_helium_md.physics.shell_schedule import ANCHOR_N_START, complex_mass_amu
from i2_helium_md.presets import drag_production_B2
from scripts.extraction.method_b_g412_ridge import G11_M_EFF_AMU, G11_N_HE

ROOT = Path(__file__).resolve().parents[1]


def test_extraction_mass_is_the_shell_mass():
    assert G11_N_HE == ANCHOR_N_START
    assert G11_M_EFF_AMU == complex_mass_amu(21)


def test_b2_start_mass_is_the_shell_mass():
    assert drag_production_B2().mass_initial_amu == complex_mass_amu(21)


def _binop_mass_expressions(path: Path) -> list[int]:
    """Lines of ``MASS_I_ION_AMU + ... * MASS_HE_AMU`` written out by hand."""
    hits = []
    for node in ast.walk(ast.parse(path.read_text(encoding="utf-8"))):
        if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Add):
            names = {n.id for n in ast.walk(node) if isinstance(n, ast.Name)}
            if {"MASS_I_ION_AMU", "MASS_HE_AMU"} <= names:
                hits.append(node.lineno)
    return hits


def test_no_hand_written_shell_mass_outside_shell_schedule():
    """m(n) is written out only in ``complex_mass_amu`` (Principle 1)."""
    allowed = ROOT / "i2_helium_md" / "physics" / "shell_schedule.py"
    offenders = {}
    for path in [*(ROOT / "i2_helium_md").rglob("*.py"), *(ROOT / "scripts").rglob("*.py")]:
        if path == allowed:
            continue
        lines = _binop_mass_expressions(path)
        if lines:
            offenders[str(path.relative_to(ROOT))] = lines
    assert offenders == {}
