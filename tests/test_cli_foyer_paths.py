from argparse import Namespace
from pathlib import Path

from crosspargen import cli


def test_cu_state_typing_resolves_foyer_paths_before_subprocess_cwd_change(
    tmp_path: Path, monkeypatch
) -> None:
    package = tmp_path / "package"
    package.mkdir()
    python_path = tmp_path / "env" / "bin" / "python"
    xml_path = tmp_path / "env" / "oplsaa.xml"
    python_path.parent.mkdir(parents=True)
    python_path.write_text("#!/bin/sh\n", encoding="utf-8")
    python_path.chmod(0o755)
    captured = {}

    def fake_write(package_dir: Path, **kwargs: object) -> dict[str, object]:
        captured["package_dir"] = package_dir
        captured.update(kwargs)
        return {"accepted": True, "foyer_run": True}

    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(cli, "write_cu_state_typing_contexts", fake_write)
    args = Namespace(
        package_dir="package",
        run_foyer=True,
        foyer_python="env/bin/python",
        foyer_xml="env/oplsaa.xml",
        reference_rtp_dir=None,
    )

    assert cli.cmd_copolymer_cu_state_typing(args) == 2
    assert captured["package_dir"] == package.resolve()
    assert captured["foyer_python"] == str(python_path.resolve())
    assert captured["foyer_xml"] == str(xml_path.resolve())
