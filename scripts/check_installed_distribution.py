"""Exercise the installed CLI, Web frontend, and the YAML resources in the wheel."""

from importlib.metadata import version
from importlib.resources import files
import json
import os
from pathlib import Path
import subprocess
import sysconfig
from tempfile import TemporaryDirectory

import alloymodelforge
from fastapi.testclient import TestClient


def main():
    assert alloymodelforge.__version__ == version("alloy-model-forge")
    assert files("alloyforge_web").joinpath("presets", "fcc_rectangular_cell.yaml").is_file()

    with TemporaryDirectory() as directory:
        root = Path(directory)
        os.environ["ALLOYMODELFORGE_DATA_DIR"] = str(root / "jobs")
        from alloyforge_web.app import app

        assert app.version == alloymodelforge.__version__
        with TestClient(app) as client:
            for path in ("/", "/api/health", "/3Dmol-min.js"):
                client.get(path).raise_for_status()
            presets = client.get("/api/presets").raise_for_status().json()
            assert len(presets) == 8, presets
            for preset in presets:
                path = "/api/presets/" + preset["id"]
                response = client.get(path)
                assert response.is_success, (path, response.text)
                assert response.json()["phases"], path
            specification = client.get("/api/presets/rectangular_fcc").raise_for_status().json()

        specification["analysis"]["ovito_enabled"] = False
        sample = root / "rectangular.json"
        sample.write_text(json.dumps(specification), encoding="utf-8")
        executable = "alloy-model-forge.exe" if os.name == "nt" else "alloy-model-forge"
        cli = Path(sysconfig.get_path("scripts")) / executable
        output = root / "model"
        subprocess.run(
            [str(cli), "build", str(sample), "--output", str(output)],
            cwd=root,
            check=True,
            timeout=90,
        )
        validation = json.loads((output / "validation.json").read_text(encoding="utf-8"))
        assert validation["status"] == "PASS", validation
        assert validation["atom_count"] == 480, validation
        for name in ("model.extxyz", "model.data", "POSCAR", "model.cif"):
            assert (output / name).stat().st_size > 0, name
        print(f"AlloyModelForge {app.version}: 8 Web presets and the 480-atom CLI build passed.")


if __name__ == "__main__":
    main()
