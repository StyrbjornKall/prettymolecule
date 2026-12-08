import pytest

import prettymolecule.core as core

from conftest import PHENOL_INCHI, SMILES


def run(args, monkeypatch, tmp_path):
    monkeypatch.chdir(tmp_path)
    core.main(args)


def test_default_output_goes_to_current_directory(monkeypatch, tmp_path, capsys):
    run(["CCO", "--confs", "2"], monkeypatch, tmp_path)
    assert (tmp_path / "molecule_1.svg").exists()
    assert str(tmp_path / "molecule_1.svg") in capsys.readouterr().out    # absolute path is printed


def test_inchi_on_command_line(monkeypatch, tmp_path):
    run([PHENOL_INCHI, "--confs", "2", "-o", "phenol.svg"], monkeypatch, tmp_path)
    assert (tmp_path / "phenol.svg").read_text().startswith("<svg")


def test_interactive_with_structure_writes_static_page(monkeypatch, tmp_path):
    run(["CCO", "--confs", "2", "--interactive", "--background", "white"], monkeypatch, tmp_path)
    page = (tmp_path / "prettymolecule.html").read_text()
    assert "createViewer" in page and "V2000" in page


def test_interactive_custom_path(monkeypatch, tmp_path):
    run(["CCO", "--confs", "2", "--interactive", "view.html"], monkeypatch, tmp_path)
    assert (tmp_path / "view.html").exists()


def test_gallery_and_outdir(monkeypatch, tmp_path):
    f = tmp_path / "mols.txt"
    f.write_text("CCO ethanol\nc1ccccc1 benzene\n# comment\n")
    run(["--file", str(f), "--confs", "2", "--outdir", "figs", "--html", "g.html"], monkeypatch, tmp_path)
    assert (tmp_path / "figs" / "ethanol.svg").exists() and (tmp_path / "figs" / "benzene.svg").exists()
    assert "ethanol" in (tmp_path / "g.html").read_text()


@pytest.mark.parametrize("args", [[], ["--interactive", "out.html"]])
def test_missing_structure_is_an_error(args, monkeypatch, tmp_path):
    with pytest.raises(SystemExit) as e:
        run(args, monkeypatch, tmp_path)
    assert e.value.code == 2


def test_interactive_alone_starts_the_app(monkeypatch, tmp_path):
    seen = {}
    import prettymolecule.app as app
    monkeypatch.setattr(app, "serve", lambda **kw: seen.update(kw))
    run(["--interactive", "--background", "white", "--hydrogens", "all", "--port", "1234", "--no-browser"],
        monkeypatch, tmp_path)
    assert seen["port"] == 1234 and seen["open_browser"] is False
    assert seen["defaults"]["background"] == "white" and seen["defaults"]["hydrogens"] == "all"
