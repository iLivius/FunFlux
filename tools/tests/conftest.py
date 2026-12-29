# bioflux-agent-template 0.2.1: copied from the BioFlux repository (templates/workflow-agent); change it there, not here.
import sys
from pathlib import Path

import pytest

TOOLS = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(TOOLS), str(TOOLS.parent / ".claude" / "hooks")]


@pytest.fixture
def config_dir(tmp_path, monkeypatch):
    folder = tmp_path / "bioflux-config"
    monkeypatch.setenv("BIOFLUX_CONFIG_DIR", str(folder))
    return folder
