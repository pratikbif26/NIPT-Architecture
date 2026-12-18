import pathlib
import sys

import pytest

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "bin"))


@pytest.fixture
def tmp(tmp_path):
    return tmp_path
