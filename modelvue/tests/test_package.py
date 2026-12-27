import importlib
import base64
import json
import re
import zlib

import pytest

import modelvue
from modelvue import cli, describe
from modelvue import detect

STDLIB_TOOLS = ["dfmvue", "dfmvue23", "epanetvue", "swmmvue", "xbvue"]


@pytest.mark.parametrize("tool", STDLIB_TOOLS)
def test_tool_imports_and_api(tool):
    mod = importlib.import_module(f"modelvue.{tool}")
    for name in ("build_config", "show", "render_html", "write_html", "main"):
        assert callable(getattr(mod, name)), name


def test_flovue_import():
    pytest.importorskip("flopy")
    importlib.import_module("modelvue.flovue")


def test_detect(epanet_inp, swmm_inp, xbeach_case, mdu_2d, mdu_1d, tmp_path):
    assert detect(epanet_inp) == "epanetvue"
    assert detect(swmm_inp) == "swmmvue"
    assert detect(xbeach_case) == "xbvue"
    assert detect(xbeach_case / "params.txt") == "xbvue"
    assert detect(mdu_2d) == "dfmvue23"
    assert detect(mdu_1d) == "dfmvue"
    (tmp_path / "mfsim.nam").write_text("BEGIN models\nEND models\n")
    assert detect(tmp_path / "mfsim.nam") == "flovue"
    with pytest.raises(ValueError, match="more than one kind"):
        detect(tmp_path)
    with pytest.raises(ValueError, match="no supported model"):
        detect(tmp_path / "case1" / "x.grd")


def test_epanet_load_and_report(epanet_inp, tmp_path):
    cfg = modelvue.load(epanet_inp)
    assert cfg["_tool"] == "epanetvue"
    out = modelvue.report(cfg, tmp_path / "net1.html")
    html = out.read_text(encoding="utf-8")
    assert html.startswith("<!DOCTYPE html>") and "Net1" in html
    json.dumps(cfg, default=str)


def test_swmm_load(swmm_inp, capsys):
    cfg = modelvue.load(swmm_inp)
    modelvue.show(cfg, full=True)
    out = capsys.readouterr().out
    assert "C1" in out and "J2" in out


def test_xbeach_load(xbeach_case, tmp_path):
    cfg = modelvue.load(xbeach_case)
    modelvue.report(cfg, tmp_path / "xb.html")
    assert (tmp_path / "xb.html").stat().st_size > 1000


@pytest.mark.parametrize("tool", ["dfmvue", "dfmvue23"])
def test_dfm_without_net_file(tool, mdu_2d, tmp_path):
    # the net file is missing: the reader should warn, not crash
    cfg = modelvue.load(mdu_2d, tool=tool)
    modelvue.report(cfg, tmp_path / f"{tool}.html")


def test_cli_auto_and_explicit(epanet_inp, tmp_path, capsys):
    assert cli.main([str(epanet_inp)]) == 0
    assert "EPANET" in capsys.readouterr().out.upper()
    js = tmp_path / "c.json"
    html = tmp_path / "c.html"
    assert cli.main(["epanetvue", str(epanet_inp), "--json", str(js), "--html", str(html), "--no-browser"]) == 0
    assert json.loads(js.read_text())["models"]
    assert html.exists()


def test_cli_detect_and_errors(epanet_inp, tmp_path, capsys):
    assert cli.main(["detect", str(epanet_inp)]) == 0
    assert capsys.readouterr().out.startswith("epanetvue")
    assert cli.main([str(tmp_path / "nothing_here")]) == 2
    assert cli.main(["--version"]) == 0
    assert modelvue.__version__ in capsys.readouterr().out


def test_cli_help_and_tool_info(capsys):
    assert cli.main([]) == 0
    out = capsys.readouterr().out
    assert all(t in out for t in describe.TOOL_DESCRIPTIONS)
    assert cli.main(["swmmvue"]) == 0
    assert "--- swmmvue ---" in capsys.readouterr().out


def test_tool_main_direct(swmm_inp, tmp_path):
    # the console scripts call <tool>.main() directly, as in ncftools
    from modelvue import swmmvue
    swmmvue.main([str(swmm_inp), "--html", str(tmp_path / "s.html"), "--no-browser"])
    assert (tmp_path / "s.html").exists()


# --------------------------------------------------------------------------- HEC-RAS / HEC-HMS
def test_rasvue(ras_project, tmp_path, capsys):
    from modelvue import rasvue
    assert detect(ras_project) == "rasvue"
    assert detect(ras_project.parent) == "rasvue"          # the ESRI gis.prj is ignored
    cfg = modelvue.load(ras_project)
    p = cfg["projects"][0]
    assert p["units"] == "SI" and p["description"] == "A test project."
    gm = p["geometries"][0]
    assert gm["counts"] == {"River reaches": 1, "Cross sections": 3}
    xs = [n for n in gm["nodes"] if n["type"] == 1]
    assert xs[0]["min_elev"] == 95 and (xs[0]["n_lob"], xs[0]["n_ch"], xs[0]["n_rob"]) == (0.06, 0.035, 0.06)
    assert gm["reaches"][0]["length_xy"] == 190
    u = p["unsteady"][0]
    assert [b["type"] for b in u["boundaries"]] == ["Flow Hydrograph", "Normal depth"]
    assert u["boundaries"][0]["max"] == 40
    pl = p["plans"][0]
    assert pl["kind"] == "unsteady" and pl["duration_h"] == 5 and pl["computed"]
    assert pl["messages"]["finished"]
    modelvue.show(cfg, full=True)
    assert "Tiny plan" in capsys.readouterr().out
    html = modelvue.report(cfg, tmp_path / "ras.html").read_text(encoding="utf-8")
    assert "HEC-RAS" in html and "<svg" in html
    json.dumps(rasvue.strip_private(cfg), default=str)


def test_hmsvue(hms_project, tmp_path, capsys):
    from modelvue import hmsvue
    assert detect(hms_project) == "hmsvue"
    cfg = modelvue.load(hms_project)
    p = cfg["projects"][0]
    b = p["basins"][0]
    assert b["counts"] == {"Subbasin": 2, "Reach": 1, "Junction": 1} and b["total_area"] == 4
    assert any("unknown element 'Nowhere'" in w for w in p["warnings"])
    c = p["controls"][0]
    assert c["duration_h"] == 24 and c["steps"] == 96
    r = p["runs"][0]
    assert r["results"]["elements"][0]["stats"]["Outflow Maximum"] == ("12.5", "M3/S")
    assert r["log_summary"]["counts"] == {"NOTE": 2, "WARNING": 1, "ERROR": 0}
    modelvue.show(cfg)
    assert "12.5 M3/S" in capsys.readouterr().out
    html = modelvue.report(cfg, tmp_path / "hms.html").read_text(encoding="utf-8")
    assert "HEC-HMS" in html
    json.dumps(hmsvue.strip_private(cfg), default=str)


def test_hms_parser_subblocks():
    from modelvue.hmsvue import parse_blocks
    b = parse_blocks("Reservoir: R\n     Route: Controlled Outflow\n     Conduit: Culvert\n     Rise: 4\n     End Conduit:\n"
                     "     Start Date: 1 Jan\n     End Date: 2 Jan\nEnd:\n")[0]
    assert dict(b["items"]) == {"Route": "Controlled Outflow", "Start Date": "1 Jan", "End Date": "2 Jan"}
    assert b["sub"] == [{"type": "Conduit", "name": "Culvert", "items": [("Rise", "4")]}]


def test_ras_pure_2d_geometry(tmp_path):
    # a geometry with no river reach starts directly with a storage area (2D flow area) and BC lines
    from modelvue.rasvue import read_geometry
    g = tmp_path / "X.g01"
    g.write_text("Geom Title=2D only\n\nStorage Area=Area 1          ,,\nStorage Area Surface Line= 4 \n"
                 "              0.              0.\n             10.              0.\n             10.             10.\n"
                 "              0.             10.\nStorage Area Is2D=-1\nStorage Area Point Generation Data=,,2,2\n"
                 "Storage Area 2D Points= 25 \nStorage Area Mannings=0.03\n\nBC Line Name=Inflow\nBC Line Storage Area=Area 1\n"
                 "BC Line Arc= 2 \n              0.              0.              0.             10.\n")
    G = read_geometry(g, [])
    assert G["counts"] == {"2D flow areas": 1, "BC lines": 1}
    sa = G["storage"][0]
    assert sa["is2d"] and sa["cells_text"] == 25 and sa["polygon_area"] == 100 and sa["spacing"] == "2 x 2"
    assert G["bclines"][0]["_line"] == [(0.0, 0.0), (0.0, 10.0)]


@pytest.mark.parametrize("tool", ["dfmvue", "dfmvue23", "epanetvue", "swmmvue", "flovue", "xbvue", "_report"])
def test_theme_switch_in_every_template(tool):
    # every HTML report carries the light / dark switch; the dark colours no longer depend on the system alone
    if tool == "flovue":
        pytest.importorskip("flopy")
    tpl = importlib.import_module(f"modelvue.{tool}").HTML_TEMPLATE
    assert 'class="theme"' in tpl and "modelvue-theme" in tpl and ":root[data-theme=dark]" in tpl
    assert "prefers-color-scheme" not in tpl          # light by default, whatever the system setting


# --------------------------------------------------------------------------- FLOW-3D
def test_f3dvue(f3d_sim, tmp_path, capsys):
    from modelvue import f3dvue
    assert detect(f3d_sim) == "f3dvue"
    assert detect(f3d_sim.parent) == "f3dvue"
    cfg = modelvue.load(f3d_sim.parent)
    assert len(cfg["sims"]) == 1                          # prepin.tmp is skipped
    s = cfg["sims"][0]
    assert s["title"] == "TINY WEIR" and s["notes"] == "A test simulation."
    m = s["meshes"][0]
    assert (m["nx"], m["ny"], m["nz"], m["cells"]) == (20, 1, 6, 120)
    bc = {d["face"]: d for d in s["boundaries"]}
    assert bc["Xmin"]["code"] == 5 and bc["Xmin"]["values"]["flhtbct"] == 2.0
    assert bc["Xmin"]["report_type"] == "pressure" and bc["Xmin"]["report_details"] == {"pressure distribution": "hydrostatic"}
    assert bc["Zmin"]["type"] == "symmetry"
    subs = s["components"][0]["subs"]
    assert subs[0]["kind"] == "STL" and subs[0]["stl"]["triangles"] == 2 and subs[0]["stl"]["bbox"][1] == 6
    assert subs[1]["kind"] == "box" and subs[1]["box"][5] == 0.2
    r = s["fluid_init"]["regions"][0]
    assert r["name"] == "Upstream" and r["bounds"] == {"fxh": 4, "fzh": 2} and r["box_only"]
    assert s["physics"]["Turbulence model"] == "RNG k-epsilon"
    assert s["tables"][0]["points"] == 2
    run = s["run"]
    assert run["status"] == "finished" and run["end_cycle"] == 1000 and run["elapsed_s"] == 48
    assert [x["volume"] for x in run["progress"]["rows"]] == [12.0, 12.5, 12.4]
    assert run["max_volume_error_pct"] == 0.0312
    modelvue.show(cfg, full=True)
    assert "Tiny_Weir" in capsys.readouterr().out
    html = modelvue.report(cfg, tmp_path / "f3d.html").read_text(encoding="utf-8")
    assert "FLOW-3D" in html and 'class="sol"' in html and "Upstream" in html
    json.dumps(f3dvue.strip_private(cfg), default=str)


def test_f3d_namelist_parser():
    from modelvue.f3dvue import parse_namelists
    head, groups, tail = parse_namelists("T\n &a\n  x=1, s='a=b, c', v(2, 3)=1.5d0,\n  r=3*0.5, flag=.true.,\n /\n#rest\n")
    a = groups[0]
    assert head == "T" and tail == "#rest"
    assert a.get("x") == 1 and a.get("s") == "a=b, c" and a.at("v", 2, 3) == 1.5
    assert a.get("r") == [0.5, 0.5, 0.5] and a.get("flag") is True


# --------------------------------------------------------------------------- OpenFOAM
def test_ofvue_org(of_org_case, tmp_path, capsys):
    from modelvue import ofvue
    assert detect(of_org_case) == "ofvue"
    assert detect(of_org_case / "cavity.foam") == "ofvue"
    cfg = modelvue.load(of_org_case / "cavity.foam")
    c = cfg["cases"][0]
    fl = c["flavour"]
    assert fl["flavour"] == ofvue.ORG and fl["version"] == "13" and fl["confidence"] == "certain"
    assert any("momentumTransport" in e["source"] for e in fl["evidence"])
    assert c["summary"]["Solver"] == "incompressibleFluid"
    assert c["physics"]["Turbulence"] == "RAS - kEpsilon"
    m = c["mesh"]
    assert m["nCells"] == 12 and m["format"] == "binary" and m["bbox"][1] == 1
    assert [p["type"] for p in m["patches"]] == ["wall", "wall", "empty"]
    assert {f["name"] for f in c["initial"]["field_info"]} == {"U", "p"}
    assert c["warnings"] == []                                     # the ".*Wall.*" pattern covers both walls
    latest = {f["name"]: f for f in c["latest"]["field_info"]}
    assert latest["U"]["stats"]["max"] == 2 and latest["p"]["stats"]["min"] == -10
    assert [r[3] for r in c["history"]["U"]] == [1, 2]
    lg = c["logs"][0]
    assert lg["steps"] == 2 and lg["finished"] and lg["_residuals"]["Ux"] == [(0.01, 1.0), (0.02, 0.01)]
    assert c["postprocessing"][0]["columns"] == ["Time", "p", "Ux"]
    geo = ofvue._cells2d(c)
    assert len(geo["polys"]) == 12                                 # one polygon per cell from the binary mesh
    assert any(f["name"].startswith("residuals") for f in c["functions"])
    modelvue.show(cfg, full=True)
    assert "OpenFOAM.org" in capsys.readouterr().out
    html = modelvue.report(cfg, tmp_path / "of.html").read_text(encoding="utf-8")
    assert "OpenFOAM.org" in html and 'class="cell"' in html
    json.dumps(ofvue.strip_private(cfg), default=str)


def test_ofvue_com(of_com_case, tmp_path):
    from modelvue import ofvue
    cfg = modelvue.load(of_com_case)
    c = cfg["cases"][0]
    fl = c["flavour"]
    assert fl["flavour"] == ofvue.COM and fl["version"] == "v2206"
    assert any("PDRblockMeshDict" in e["source"] for e in fl["evidence"])
    assert c["blockmesh"]["cells"] == 400 and [p["faces"] for p in c["blockmesh"]["patches"]] == [1, 3, 2]
    assert c["pdrblockmesh"]["cells"] == 400
    assert c["logs"][0]["mesh_info"]["nCells"] == 400
    assert any("polyMesh is missing" in w for w in c["warnings"])
    html = modelvue.report(cfg, tmp_path / "com.html").read_text(encoding="utf-8")
    assert "OpenFOAM.com" in html and "blockMeshDict" in html


def test_of_dict_parser():
    from modelvue.ofvue import Dim, Entry, parse_dict
    d = parse_dict('a 1; // c\nb "x y"; /* c */ v uniform (1 0 0);\nnu 1e-5 [m^2/s];\nsub { $p; k 2; }\n#include "other"\nl (1 (2 3));\n')
    assert d["a"] == 1 and d["b"] == "x y" and d["v"] == Entry(["uniform", [1, 0, 0]])
    assert d["nu"] == Entry([1e-5, Dim(["m^2/s"])]) and d["sub"] == {"$p": None, "k": 2}
    assert d["#directives"] == ['#include other'] and d["l"] == [1, [2, 3]]


def test_of_flavour_versions():
    from modelvue.ofvue import COM, ORG, _version_side
    assert _version_side("v2412")[0] == COM and _version_side("2206")[0] == COM
    assert _version_side("13")[0] == ORG and _version_side("dev")[0] == ORG and _version_side("2.3.1")[0] is None


# --------------------------------------------------------------------------- SFINCS
def test_sfvue(sf_model, tmp_path, capsys):
    from modelvue import sfvue
    assert detect(sf_model) == "sfvue"
    assert detect(sf_model / "sfincs.inp") == "sfvue"
    cfg = modelvue.load(sf_model)
    s = cfg["sims"][0]
    assert s["grid"]["mmax"] == 6 and s["grid"]["bbox"] == [1000.0, 1060.0, 2000.0, 2040.0]
    c = s["cells"]
    assert c["active"] == 23 and c["mask"] == {"active": 16, "water level boundary": 4, "outflow boundary": 3, "inactive": 1}
    assert c["stats"]["depfile"]["min"] == 0 and c["stats"]["depfile"]["max"] == 5
    assert any("missing.man" in w for w in s["warnings"])
    fo = s["forcing"]
    assert fo["bzsfile"]["rows"] == 3 and fo["bzsfile"]["columns"] == 2 and len(fo["src"]) == 1
    st = s["structures"]
    assert [o["name"] for o in st["obs"]] == ["gauge A", "gauge B"]
    assert len(st["thd"][0]["points"]) == 3 and st["weir"][0]["points"][1][2] == 1.7
    mp = s["outputs"]["map"]
    assert mp["read"] and mp["status"] == 0 and mp["map_stats"]["zsmax"]["max"] == 5
    assert mp["map_stats"]["zsmax - zb"]["count"] == 8 and mp["map_stats"]["zsmax - zb"]["max"] == 2
    hs = s["outputs"]["his"]
    rows = sfvue._his_rows(hs)
    assert [r[0] for r in rows] == ["gauge A", "gauge B"] and rows[0][1] == 2.5 and rows[1][1] == pytest.approx(4.2)
    assert hs["groups"]["crosssections"]["series"]["crosssection_discharge"]["min"] == [-3.0]
    assert len(s["logs"]) == 1 and s["logs"][0]["same_as"]                    # sfincs.log = sfincs_log.txt
    lg = s["logs"][0]
    assert lg["version"] == "v2.1.1 Dollerup Release" and lg["finished"] and lg["total_s"] == 1.5 and lg["threads"] == "2 of 8"
    assert s["processes"]["Advection"] == "yes" and s["summary"]["State"] == "finished"
    assert s["times"]["duration_s"] == 6 * 3600
    modelvue.show(cfg, full=True)
    out = capsys.readouterr().out
    assert "SFINCS MODEL: event01" in out and "gauge A" in out
    html = modelvue.report(cfg, tmp_path / "sf.html").read_text(encoding="utf-8")
    assert "data:image/png;base64," in html and "Maximum water depth" in html and "gauge B" in html
    json.dumps(sfvue.strip_private(cfg), default=str)


def test_sfvue_ascii_rotated(sf_asc_model, sf_model, tmp_path):
    from modelvue import sfvue
    s = sfvue.build_config(str(sf_asc_model))["sims"][0]
    assert s["cells"]["active"] == 23 and s["cells"]["stats"]["depfile"]["max"] == 8
    assert s["grid"]["rotation"] == 30 and abs(s["grid"]["corners"][1][1] - (2000 + 60 * 0.5)) < 1e-9
    assert s["summary"]["State"] == "not run" and s["outputs"]["map"] is None
    assert 'rotate(-30)' in sfvue.render_html({"root": str(sf_asc_model), "name": "x", "sims": [s]})
    both = sfvue.build_config(str(tmp_path))
    assert sorted(x["name"] for x in both["sims"]) == ["asc_model", "event01"]
    assert [x["name"] for x in sfvue.build_config(str(tmp_path), only="asc_model")["sims"]] == ["asc_model"]
    sfvue.main([str(sf_asc_model), "--html", str(tmp_path / "a.html"), "--no-browser", "--json", str(tmp_path / "a.json")])
    assert json.loads((tmp_path / "a.json").read_text(encoding="utf-8"))["sims"][0]["grid"]["mmax"] == 6


def test_sfincs_inp_not_swmm(sf_model, swmm_inp, epanet_inp):
    from modelvue.sfvue import looks_sfincs
    assert looks_sfincs(sf_model / "sfincs.inp")
    assert not looks_sfincs(swmm_inp) and not looks_sfincs(epanet_inp)
    assert detect(swmm_inp) == "swmmvue" and detect(epanet_inp) == "epanetvue"


# --------------------------------------------------------------------------- ANSYS meshes
def test_ansmsh_fluent(fluent_msh, tmp_path, capsys):
    pytest.importorskip("numpy")
    from modelvue import ansmsh
    assert detect(fluent_msh) == "ansmsh"
    cfg = modelvue.load(fluent_msh)
    c = cfg["meshes"][0]
    assert (c["program"], c["dimension"], c["nodes"], c["elements"], c["faces"]) == ("Fluent", 2, 6, 2, 7)
    assert c["shapes"] == {"quadrilateral": 2} and c["size"] == [2, 1] and c["warnings"] == []
    assert [(z["name"], z["type"], z["faces"]) for z in c["face_zones"]] == [
        ("default-interior", "interior", 1), ("inlet", "velocity-inlet", 1), ("walls", "wall", 5)]
    q = {x["name"]: x for x in c["quality"]}
    assert q["Orthogonal quality"]["min"] == pytest.approx(1) and q["Orthogonal quality"]["histogram"][-1] == 2
    assert q["Equiangle skewness"]["max"] == pytest.approx(0) and q["Cell volume"]["mean"] == pytest.approx(1)
    modelvue.show(cfg, full=True)
    assert "velocity-inlet" in capsys.readouterr().out
    html = modelvue.report(cfg, tmp_path / "f.html").read_text(encoding="utf-8")
    assert html.count("data:image/png;base64,") == 1 and "inlet" in html
    json.dumps(ansmsh.strip_private(cfg))               # plain numbers only, no numpy types


def test_ansmsh_fluent_gz(fluent_msh):
    pytest.importorskip("numpy")
    import gzip
    gz = fluent_msh.with_name("FFF-1-00010.msh.gz")
    gz.write_bytes(gzip.compress(fluent_msh.read_bytes()))
    fluent_msh.with_name("FFF-1-00005.msh.gz").write_bytes(b"\x1f\x8b broken older save")
    meshes = modelvue.load(fluent_msh.parent)["meshes"]
    assert [m["name"] for m in meshes] == ["FFF-1-00010.msh.gz  (latest of 2)", "FFF.msh"]
    assert meshes[0]["elements"] == 2 and len(meshes[0]["older_saves"]) == 1


def test_ansmsh_workbench(wb_project, tmp_path, capsys):
    pytest.importorskip("numpy")
    from modelvue import ansmsh
    dat = wb_project.parent / "beam_files" / "dp0" / "SYS" / "MECH" / "ds.dat"
    assert detect(wb_project) == detect(wb_project.parent) == detect(dat) == "ansmsh"
    cfg = modelvue.load(wb_project)
    c = cfg["meshes"][0]
    assert (c["program"], c["nodes"], c["elements"], c["shapes"]) == ("Mechanical", 12, 2, {"hexahedron": 2})
    assert c["unit"] == "mm" and c["size"] == [2, 1, 1]                 # the file is in metres
    assert c["bodies"] == [{"name": "Beam", "type": "SOLID185", "material": 1, "elements": 2}]
    assert [(r["name"], r["group"], r["faces"], r["nodes"]) for r in c["regions"]] == [
        ("Pressure: 500 Pa", "Supports and loads", 1, 4), ("Fixed Supports", "Supports and loads", 1, 4)]
    q = {x["name"]: x for x in c["quality"]}
    assert q["Element quality"]["min"] == pytest.approx(1) and q["Volume (mm³)"]["mean"] == pytest.approx(1)
    html = modelvue.report(cfg, tmp_path / "w.html").read_text(encoding="utf-8")
    assert html.count("data:image/png;base64,") == 2                    # outside and cut
    # reports are never put inside the project
    assert ansmsh.default_html(dat) == ansmsh.default_html(wb_project) == wb_project.with_name("beam_config.html")
    both = modelvue.load(wb_project.parent)
    assert len(both["meshes"]) == 1 and len(both["notes"]) == 1 and "empty" in both["notes"][0]
    modelvue.show(both)
    assert "Pressure: 500 Pa" in capsys.readouterr().out
    with pytest.raises(SystemExit, match="No mesh matches"):
        ansmsh.build_config(str(wb_project), only="nothing")


def test_ansmsh_picture(wb_project):
    np = pytest.importorskip("numpy")
    from modelvue.ansmsh import open_scene
    from modelvue.ansmsh.picture import draw
    scene = open_scene(wb_project.parent / "beam_files" / "dp0" / "SYS" / "MECH" / "ds.dat")
    raw, w, h, keys = draw(scene, 300, 300)
    img = np.frombuffer(raw, np.uint8).reshape(h, 1 + 4 * w)[:, 1:].reshape(h, w, 4)
    assert ("body", 0) in keys and ("region", 0) in keys
    # an isometric box is a hexagon: its middle is solid, the corners of the picture are empty
    assert img[h // 2, w // 2, 3] == 255 and img[0, 0, 3] == 0 and img[-1, -1, 3] == 0
    # area of the projected 2 x 1 x 1 box: (ab + bc + ca) / sqrt(3), at the scale that spans the width
    zoom = (img[:, :, 3].max(0) > 0).sum() / (3 / 2 ** 0.5)
    assert (img[:, :, 3] / 255).sum() == pytest.approx(5 / 3 ** 0.5 * zoom ** 2, rel=0.03)


def test_ansmsh_not_confused(fluent_msh, of_org_case, tmp_path):
    # Gmsh also writes .msh and SOBEK .cas; a Fluent mesh in an OpenFOAM case is an input of that case
    other = tmp_path / "other"
    other.mkdir()
    (other / "gmsh.msh").write_text("$MeshFormat\n4.1 0 8\n$EndMeshFormat\n")
    (other / "STATUS.CAS").write_text("SOBEK\n")
    with pytest.raises(ValueError, match="no supported model"):
        detect(other)
    (of_org_case / "elbow.msh").write_bytes(fluent_msh.read_bytes())
    assert detect(of_org_case) == "ofvue"


def test_ansmsh_cli(fluent_msh, tmp_path, capsys):
    pytest.importorskip("numpy")
    js, html = tmp_path / "c.json", tmp_path / "c.html"
    assert cli.main([str(fluent_msh), "--json", str(js), "--html", str(html), "--no-browser"]) == 0
    assert json.loads(js.read_text(encoding="utf-8"))["meshes"][0]["elements"] == 2 and html.exists()
    from modelvue import ansmsh
    bad = tmp_path / "bad.msh"
    bad.write_text("(0 \"nothing\")\n")
    with pytest.raises(SystemExit, match="could not be read"):
        ansmsh.main([str(bad), "--info"])


def test_ansmsh_opens_window_by_default(fluent_msh, monkeypatch, capsys):
    pytest.importorskip("numpy")
    from modelvue import ansmsh
    opened = []
    monkeypatch.setattr(ansmsh, "view", opened.append)
    ansmsh.main([])
    ansmsh.main([str(fluent_msh)])
    assert opened == [".", str(fluent_msh)]
    for option in (["--info"], ["--all"], ["--mesh", "FFF"]):
        ansmsh.main([str(fluent_msh), *option])
        assert "ANSYS MESH: FFF.msh" in capsys.readouterr().out
    assert len(opened) == 2
    with pytest.raises(SystemExit):
        ansmsh.main(["no_such_file.msh"])


# --------------------------------------------------------------------------- Delft3D grids
GRID_TOOLS = ["d3d4msh", "dfm12msh", "dfm23msh", "sfmsh"]


def _parts(c):
    return {p["name"]: (p["group"], p["type"], p["count"]) for p in c["parts"]}


def _feature(mesh, name):
    return next(f for f in mesh.features if f.name == name)


def test_d3d4msh(d3d4_model, tmp_path, capsys):
    np = pytest.importorskip("numpy")
    from modelvue import d3d4msh
    assert detect(d3d4_model) == detect(d3d4_model.parent) == detect(d3d4_model.parent / "a.grd") == "d3d4msh"
    cfg = modelvue.load(d3d4_model)
    c = cfg["meshes"][0]
    assert (c["elements"], c["nodes"], c["shapes"]) == (11, 19, {"quadrilateral": 11})     # 4 x 3 cells, one without a corner
    assert c["facts"]["Grid points"] == "5 x 4 (M x N)" and c["facts"]["MNKmax"] == "6 x 5 x 3"
    assert c["layers"] == {"Layers": "3 sigma layers", "Thickness, surface to bed (%)": "20, 30, 50"}
    parts = _parts(c)
    assert parts["Dry points"] == ("Cells", "dry", 2) and parts["Grid cells"][2] == 9
    assert parts["West"] == ("Open boundaries", "water level, time series", 2)
    assert parts["East side"] == ("Open boundaries", "velocity, harmonic", 3)
    assert parts["Thin dams"][2] == 3 and parts["Cross sections"][2] == 1 and parts["Observation points"][2] == 1
    assert len(c["warnings"]) == 2 and "'Lost'" in c["warnings"][0] and "outside" in c["warnings"][1]

    m = d3d4msh.read_mesh(d3d4_model)
    first = int(m.number[2, 2])
    assert m.cell_name(first) == "cell (2,2)" and m.bed[first] == -3                        # mean of 2, 3, 3, 4
    assert np.allclose(m.centroids[first], [10, 5])
    assert _feature(m, "West").segments.tolist() == [[[0, 0], [10, 10]], [[10, 10], [20, 20]]]
    assert _feature(m, "East side").segments[0].tolist() == [[50, 0], [60, 10]]
    assert _feature(m, "Thin dams").segments[2].tolist() == [[20, 10], [30, 10]]             # V: the north side of cell (3,2)
    assert _feature(m, "Thin dams").label(2) == "(3,2) V"
    assert np.allclose(m.metric("Orthogonality"), 2 ** -0.5)
    assert np.allclose(m.metric("Cell area"), np.where(m.cell_m == 5, 200, 100))
    assert np.allclose(m.metric("M-smoothness"), np.where(m.cell_m >= 4, 2, 1)) and np.allclose(m.metric("N-smoothness"), 1)
    q = {x["name"]: x for x in c["quality"]}
    assert q["Orthogonality"]["above"] == 11 and q["Orthogonality"]["advised"] == 0.02

    modelvue.show(cfg, full=True)
    assert "East side" in capsys.readouterr().out
    html = modelvue.report(cfg, tmp_path / "g.html").read_text(encoding="utf-8")
    assert html.count("data:image/png;base64,") == 2                    # grid and bed level; all angles are alike
    assert "zoom" not in html                                           # only sfmsh has zoomable pictures
    json.dumps(d3d4msh.viewer and {k: v for k, v in c.items() if not k.startswith("_")})      # plain numbers only
    alone = modelvue.load(d3d4_model.parent / "a.grd")["meshes"][0]
    assert alone["elements"] == 11 and "Bed level (m)" not in {x["name"] for x in alone["quality"]}


def test_dfm12msh(dfm_1d2d, tmp_path, capsys):
    np = pytest.importorskip("numpy")
    from modelvue import dfm12msh
    cfg = modelvue.load(dfm_1d2d, tool="dfm12msh")
    c = cfg["meshes"][0]
    assert (c["elements"], c["nodes"], c["edges"]) == (5, 9, 13) and c["shapes"] == {"triangle": 2, "quadrilateral": 3}
    parts = _parts(c)
    assert parts["Branches"][2] == 1 and parts["1D mesh nodes"][2] == 3
    assert parts["left"][1] == "water level, salinitybnd" and parts["1D nodes, discharge"][2] == 1
    assert {"Laterals", "Weirs on branches", "Cross section locations", "Observation points"} <= parts.keys()
    assert sum(p["count"] for p in c["parts"] if p["group"] == "1D2D links") == 2
    assert any("1 cross section locations name a branch" in w for w in c["warnings"])

    m = dfm12msh.read_mesh(dfm_1d2d)
    # chainages count along a branch that is given as 80 m but drawn as 40 m
    assert _feature(m, "1D mesh nodes").points.tolist() == [[-10, 0], [-10, 20], [10, 20]]
    assert _feature(m, "Weirs on branches").points.tolist() == [[0, 20]] and _feature(m, "Laterals").points.tolist() == [[-10, 10]]
    assert np.allclose(_feature(m, "Embedded / internal").segments, [[[-10, 0], [5, 5]]])
    assert np.allclose(_feature(m, "Lateral").segments, [[[10, 20], [5, 15]]])
    assert m.bed[0] == -4.5                                             # edges have -1.5, -3.5, -4.5, -2.5: the lowest counts

    modelvue.show(cfg)
    assert "1D2D links" in capsys.readouterr().out
    html = modelvue.report(cfg, tmp_path / "g.html", ).read_text(encoding="utf-8")
    assert "Bed level (m)" in html and "1D2D links" in html
    folder = dfm12msh.build_config(str(tmp_path / "p12"))
    assert [x["name"] for x in folder["meshes"]] == ["P.dsproj / FlowFM / FlowFM.mdu"]       # the net is part of the model


def test_dfm23msh(dfm_2d3d, dfm_1d2d, capsys):
    pytest.importorskip("numpy")
    from modelvue import dfm23msh
    c = dfm23msh.build_config(str(dfm_2d3d))["meshes"][0]
    assert c["elements"] == 5 and c["layers"]["Layers"] == "3D, 4 layers" and c["warnings"] == []
    dfm23msh.main([str(dfm_2d3d), "--info"])
    assert "DELFT3D FM 2D/3D GRID" in capsys.readouterr().out
    c = dfm23msh.build_config(str(dfm_1d2d))["meshes"][0]               # a 1D network is mentioned, not drawn
    assert "Branches" not in _parts(c) and "dfm12msh" in c["warnings"][0]


def test_net_without_faces(tmp_path):
    np = pytest.importorskip("numpy")
    from modelvue.tests.conftest import _nc3, _ugrid
    from modelvue import dfm23msh
    a, b, old = (tmp_path / f"{k}_net.nc" for k in "abc")
    _ugrid(a)
    _ugrid(b, faces=False)                                              # cells are found from the edges
    full, found = dfm23msh.read_mesh(a), dfm23msh.read_mesh(b)
    assert found.shape_counts() == full.shape_counts()
    assert sorted(map(tuple, found.centroids.round(6))) == sorted(map(tuple, full.centroids.round(6)))
    ends, _, _ = full.edges
    _nc3(old, [("n", 9), ("l", len(ends)), ("two", 2)],                 # before UGRID
         [("NetNode_x", ["n"], "f", full.xy[:, 0].tolist(), {}), ("NetNode_y", ["n"], "f", full.xy[:, 1].tolist(), {}),
          ("NetNode_z", ["n"], "f", [-2.0] * 9, {}), ("NetLink", ["l", "two"], "i", (ends + 1).ravel().tolist(), {})])
    m = dfm23msh.read_mesh(old)
    assert m.n_cells == 5 and np.allclose(m.bed, -2)
    assert detect(old) == "dfm23msh"


def test_unstructured_quality():
    np = pytest.importorskip("numpy")
    from modelvue._gridmesh import GridMesh
    h = 3 ** 0.5 / 2
    # equilateral triangles: circumcentres are straight across every edge
    m = GridMesh("x", "x", "x", [(0, 0), (1, 0), (0.5, h), (1.5, h)], [0, 3, 6], [0, 1, 2, 1, 3, 2])
    assert np.allclose(m.circumcentres[0], [0.5, h / 3]) and np.allclose(m.metric("Orthogonality"), 0, atol=1e-12)
    assert np.allclose(m.metric("Smoothness"), 1) and np.allclose(m.metric("Cell area"), h / 2)
    # two parallelograms leaning 60 degrees: the shared edge and the line between the centres meet at 60 degrees
    m = GridMesh("x", "x", "x", [(0, 0), (1, 0), (2, 0), (0.5, h), (1.5, h), (2.5, h)], [0, 4, 8], [0, 1, 4, 3, 1, 2, 5, 4])
    assert np.allclose(m.metric("Orthogonality"), 0.5)
    # an obtuse triangle keeps its centre inside, on the long edge
    m = GridMesh("x", "x", "x", [(0, 0), (4, 0), (2, 0.5)], [0, 3], [0, 1, 2])
    assert np.allclose(m.circumcentres[0], [2, 0], atol=1e-12) and np.isnan(m.metric("Smoothness")).all()
    # one degree at 60 north is half as wide as at the equator
    m = GridMesh("x", "x", "x", [(0, 60), (0.001, 60), (0.001, 60.001), (0, 60.001)], [0, 4], [0, 1, 2, 3])
    m.spherical = True
    assert m.metric("Aspect ratio")[0] == pytest.approx(2, rel=1e-3) and m.metric("Cell size")[0] == pytest.approx(78.7, rel=1e-3)


def test_grid_scene(dfm_1d2d):
    np = pytest.importorskip("numpy")
    from modelvue import dfm12msh
    s = dfm12msh.open_scene(dfm_1d2d)
    layers = {y.key: y for y in s.layers()}
    assert len(layers[("cells", 0)].ids) == 5 and any(y.shape == "points" for y in layers.values())
    s.cut = (0, 10.0, False)
    kept = next(y for y in s.layers() if y.key == ("cells", 0))
    assert len(kept.ids) == 2                                           # whole cells, left of x = 10
    s.cut = None
    s.range = ("Cell area", 90, 110)
    assert s.kept().sum() == 3
    cell, text = s.describe(layers[("cells", 0)], 0, np.array([5.0, 5.0, 0]))
    assert cell == 0 and "cell 1" in text and "bed level (m) -4.5" in text
    obs = next(i for i, f in enumerate(s.mesh.features) if f.name == "Observation points")
    cell, text = s.describe(layers[("feature", obs)], 1, np.array([15.0, 5.0, 0]))
    assert cell is None and "gauge 2" in text

    from modelvue.ansmsh.picture import draw
    s.range = None
    raw, w, h, _ = draw(s, 300, 300)
    img = np.frombuffer(raw, np.uint8).reshape(h, 1 + 4 * w)[:, 1:].reshape(h, w, 4)
    k = next(i for i, f in enumerate(s.mesh.features) if f.name == "Weirs on branches")
    color = [int(s.parts[("feature", k)].color[j:j + 2], 16) for j in (1, 3, 5)]
    assert (np.abs(img[:, :, :3].astype(int) - color).max(2) < 6).any()     # a point on a branch is drawn over it


@pytest.mark.parametrize("tool", GRID_TOOLS)
def test_grid_tools_open_window_by_default(tool, tmp_path, monkeypatch):
    pytest.importorskip("numpy")
    mod = importlib.import_module(f"modelvue.{tool}")
    opened = []
    monkeypatch.setattr(mod.viewer, "view", opened.append)
    mod.main([])
    mod.main([str(tmp_path)])
    assert opened == [".", str(tmp_path)]
    with pytest.raises(SystemExit):
        mod.main(["no_such_file.mdu"])
    with pytest.raises(SystemExit, match="No .*grids found"):
        mod.main([str(tmp_path), "--info"])


def test_grid_files_are_inputs(dfm_1d2d, dfm_2d3d, xbeach_case, d3d4_model, tmp_path):
    # a model keeps its own tool; its grid files do not make the folder ambiguous
    assert detect(dfm_1d2d.parent) == "dfmvue" and detect(dfm_2d3d.parent) == "dfmvue23"
    assert detect(dfm_1d2d.with_name("FlowFM_net.nc")) == "dfm12msh"
    (xbeach_case / "delft.grd").write_bytes((d3d4_model.parent / "a.grd").read_bytes())
    assert detect(xbeach_case) == "xbvue"


def test_grid_errors(d3d4_model, tmp_path):
    pytest.importorskip("numpy")
    from modelvue import d3d4msh, dfm23msh
    (d3d4_model.parent / "a.grd").unlink()
    with pytest.raises(SystemExit, match="grid file 'a.grd' not found"):
        d3d4msh.main([str(d3d4_model), "--info"])
    bad = tmp_path / "bad_net.nc"
    bad.write_bytes(b"nothing")
    with pytest.raises(SystemExit, match="could not be read"):
        dfm23msh.main([str(bad), "--info"])


# --------------------------------------------------------------------------- SFINCS grids
def test_sfmsh_regular(sf_model, tmp_path, capsys):
    np = pytest.importorskip("numpy")
    from modelvue import sfmsh
    assert detect(sf_model) == "sfvue"                                  # the grid viewer is asked for by name
    cfg = modelvue.load(sf_model, tool="sfmsh")
    c = cfg["meshes"][0]
    assert (c["name"], c["elements"], c["nodes"], c["edges"]) == ("event01", 23, 34, 56)
    assert c["shapes"] == {"10 m cell": 23} and c["facts"]["Grid size"] == "6 x 4 (mmax x nmax)"
    parts = _parts(c)
    assert (parts["Active cells"][2], parts["Water level boundary cells"][2], parts["Outflow boundary cells"][2]) == (16, 4, 3)
    assert parts["Water level boundary points"][2] == 2 and parts["Discharge points"][2] == 1 and parts["Observation points"][2] == 2
    assert parts["Thin dams"][2] == parts["Weirs"][2] == parts["Cross-sections"][2] == 1
    assert c["warnings"] == ["discharge points outside the active cells: 1", "manningfile 'missing.man' not found"]
    assert [q["name"] for q in c["quality"]] == ["Bed level (m)", "Cell size (m)"]

    m = sfmsh.read_mesh(sf_model / "sfincs.inp")
    assert m.cell_name(5) == "cell (2,2)" and m.bed[5] == 1 and np.allclose(m.centroids[5], [1015, 2015])
    assert m.cells_at([(1015, 2015), (1055, 2035), (900, 2000)]).tolist() == [5, -1, -1]
    assert np.allclose(m.centroids[:, 0], 1005 + 10 * m.metric("Bed level"))    # the bed level is the column number
    assert (m.edges[1][:, 1] >= 0).sum() == 36
    assert _feature(m, "Thin dams").segments.shape == (2, 2, 2)

    modelvue.show(cfg, full=True)
    out = capsys.readouterr().out
    assert "Cell values" in out and "Advised" not in out
    html = modelvue.report(cfg, tmp_path / "g.html").read_text(encoding="utf-8")
    assert html.count("data:image/png;base64,") == 2                    # grid and bed level; all cells have one size
    assert html.count('<div class="zoom"') == 2 and 'data-z="full"' in html and ".zbar" in html    # pictures one can zoom and drag
    sent = json.loads(re.search(r'<script type="application/json" id="zg0">(.*?)</script>', html)[1])     # to draw again when zoomed
    ints = lambda b: np.frombuffer(zlib.decompress(base64.b64decode(b)), "<i4")
    cells = [y for y in sent["layers"] if y["s"] == "faces"]
    assert sum(len(ints(y["size"])) for y in cells) == 23 and {y["s"] for y in sent["layers"]} == {"faces", "lines", "points"}
    assert len(sent["pal"]) == 256 and re.findall(r'data-v="(-?\d+)"', html) == ["-1", "0"]
    level = np.frombuffer(zlib.decompress(base64.b64decode(sent["vals"][0])), np.uint8)
    assert len(level) == 23 and (np.argsort(level, kind="stable") == np.argsort(m.bed, kind="stable")).all()
    xy = np.cumsum(ints(sent["pts"][0]).reshape(-1, 2), axis=0) / 256
    w, h = map(int, re.search(r"aspect-ratio:(\d+)/(\d+)", html).groups())
    assert (xy >= 0).all() and (xy <= [w, h]).all() and np.allclose(np.ptp(xy[:, 0]) / np.ptp(xy[:, 1]), np.ptp(m.xy[:, 0]) / np.ptp(m.xy[:, 1]), atol=1e-3)


def test_sfmsh_openstreetmap(sf_model, tmp_path):
    np = pytest.importorskip("numpy")
    pyproj = pytest.importorskip("pyproj")
    from types import SimpleNamespace
    from modelvue._gridvue import osm_fit
    w, h, z, mid = 900, 640, 0.05, (181000.0, 2511000.0)                 # 18 x 13 km in Taiwan, TWD97
    fit, why = osm_fit(SimpleNamespace(epsg="3826"), mid, z, w, h)
    assert not why

    def poly(c, u, v):
        return c @ [u ** i * v ** j for i in range(4) for j in range(4 - i)]
    for px, py in ((0, 0), (900, 0), (450, 320), (30, 600), (-400, 900)):
        x, y = mid[0] + (px - w / 2) / z, mid[1] - (py - h / 2) / z
        lon, lat = pyproj.Transformer.from_crs(3826, 4326, always_xy=True).transform(x, y)
        X, Y = lon / 360 + 0.5, 0.5 - np.arcsinh(np.tan(np.radians(lat))) / (2 * np.pi)       # slippy map tile numbers / 2**zoom
        u, v = (X - fit["c"][0]) / fit["r"], (Y - fit["c"][1]) / fit["r"]
        a, b = poly(np.array(fit["from"]), u, v)
        assert np.allclose([(a + 0.5) * w, (b + 0.5) * h], [px, py], atol=0.01)
        assert np.allclose(poly(np.array(fit["to"]), px / w - 0.5, py / h - 0.5), [u, v], atol=1e-5)
    assert osm_fit(SimpleNamespace(epsg=None, spherical=True), (120.2, 23.0), 3000, w, h)[0]
    assert "EPSG" in osm_fit(SimpleNamespace(epsg=None), mid, z, w, h)[1]
    assert "EPSG:999999" in osm_fit(SimpleNamespace(epsg="999999"), mid, z, w, h)[1]


def test_raster_formats(tmp_path):
    np = pytest.importorskip("numpy")
    from modelvue._raster import RasterError, read_raster
    z = np.array([[1, 2, 3], [-4, -5, -9999]], float)                    # north row first; centres x 105..125, y 205..215
    (tmp_path / "a.asc").write_text("ncols 3\nnrows 2\nxllcorner 100\nyllcorner 200\ncellsize 10\nNODATA_value -9999\n"
                                    + "\n".join(" ".join(map(str, r)) for r in z))
    (tmp_path / "a.xyz").write_text("x,y,z\n" + "\n".join(f"{105 + 10 * j},{215 - 10 * i},{z[i, j]}" for i in range(2) for j in range(3)))
    files = ["a.asc", "a.xyz"]
    try:
        import tifffile
        tifffile.imwrite(tmp_path / "a.tif", z.astype("f4"), extratags=[
            (33550, "d", 3, (10., 10., 0.), True), (33922, "d", 6, (0., 0., 0., 100., 220., 0.), True), (42113, "s", 0, "-9999", True),
            (34735, "H", 12, (1, 1, 0, 2, 1025, 0, 1, 1, 3072, 0, 1, 3826), True)])
        files.append("a.tif")
        assert read_raster(tmp_path / "a.tif").crs == 3826
    except ImportError:
        pass
    try:
        import netCDF4
        with netCDF4.Dataset(tmp_path / "a.nc", "w") as d:
            for name, v in (("y", [205, 215]), ("x", [105, 115, 125])):
                d.createDimension(name, len(v))
                d.createVariable(name, "f8", (name,))[:] = v
            v = d.createVariable("depth", "f4", ("y", "x"), fill_value=-9999.)
            v.positive = "down"
            v[:] = np.where(z == -9999, -9999, -z)[::-1]
        files.append("a.nc")
    except ImportError:
        pass
    for f in files:
        r = read_raster(tmp_path / f)
        x, y = np.array([105, 125, 110, 125, 99]), np.array([215, 215, 205, 205, 215])
        assert np.allclose(r.sample(*r.pixels(x, y)), [1, 3, -4.5, np.nan, np.nan], equal_nan=True), f
        assert np.allclose(r.sample(np.array([0.5]), np.array([0.5]), 2), -1.5), f        # mean of 2 x 2 cells
    (tmp_path / "s.xyz").write_text("0 0 1\n3 1 2\n4 7 3\n9 8 4\n" + "\n".join(f"{i * 1.37} {i * i * .7} 1" for i in range(60)))
    for f, say in (("s.xyz", "regular grid"), ("no.tif", "does not exist")):
        with pytest.raises(RasterError, match=say):
            read_raster(tmp_path / f)


def test_sfmsh_bathymetry(sf_quadtree, tmp_path, monkeypatch, capsys):
    np = pytest.importorskip("numpy")
    pytest.importorskip("pyproj")
    import base64
    import gzip
    import json
    import re
    import zlib
    from modelvue import sfmsh
    m = sfmsh.read_mesh(sf_quadtree)
    (x0, y0), (x1, y1) = m.centroids.min(0), m.centroids.max(0)
    f, out = tmp_path / "bathy.asc", tmp_path / "g.html"
    n = 40                                              # west half of the grid under water; 1 m cells, wide around it
    size = 4 * max(x1 - x0, y1 - y0) / n
    left, low = (x0 + x1) / 2 - n / 2 * size, (y0 + y1) / 2 - n / 2 * size
    f.write_text(f"ncols {n}\nnrows {n}\nxllcorner {left}\nyllcorner {low}\ncellsize {size}\n"
                 + (" ".join(["-10"] * (n // 2) + ["5"] * (n // 2)) + "\n") * n)
    args = [str(sf_quadtree), "--html", str(out), "--no-browser", "--bathy", str(f)]
    sfmsh.main(args)
    page = out.read_text(encoding="utf-8")
    assert "base:'bathymetry'" in page and '<option value="bathymetry" selected>' in page and "bathy.asc: -10" in page and "@@" not in page
    q = json.loads(re.search(r'id="zg0">(.*?)</script>', page, re.S)[1])["deep"]

    def heights(q, unpack):
        d = np.frombuffer(unpack(base64.b64decode(q["data"])), "<u2").reshape(q["h"], q["w"])
        v = np.cumsum(d, axis=1, dtype="u2")
        return np.where(v == 65535, np.nan, q["base"] + v * q["step"])
    k = heights(q, zlib.decompress)
    assert np.isclose(q["cell"], size) and q["w"] <= n and set(np.unique(k[np.isfinite(k)]).round(6)) == {-10, 5}    # the cells of the file
    w = int(re.search(r'<img width="(\d+)"', page)[1])
    at = (np.arange(q["w"]) + 0.5) / q["w"] * (q["box"][2] - q["box"][0]) + q["box"][0]
    sea, land = k[:, (at > 0) & (at < w / 2 - 80)], k[:, (at > w / 2 + 80) & (at < w)]
    inside = slice(q["h"] // 4, 3 * q["h"] // 4)                 # no value only outside the file
    assert np.allclose(sea[inside], -10) and np.allclose(land[inside], 5)
    capsys.readouterr()
    sfmsh.main([*args, "--bathy-epsg", "4326"])
    assert "does not cover the grid" in capsys.readouterr().err and "bathy.asc is not shown" in out.read_text(encoding="utf-8")
    with pytest.raises(SystemExit):
        sfmsh.main([str(sf_quadtree), "--info", "--bathy", str(f)])
    assert "--bathy goes with the window" in capsys.readouterr().err
    opened = []
    monkeypatch.setattr(sfmsh.viewer, "view", lambda *a: opened.append(a))
    sfmsh.main([str(sf_quadtree), "--bathy", str(f)])
    assert opened[0][0] == str(sf_quadtree) and opened[0][1].name == "bathy.asc"
    # --map: relative to the origin of the grid
    sfmsh.main([str(sf_quadtree), "--map", str(out), "--no-browser", "--bathy", str(f)])
    page = out.read_text(encoding="utf-8")
    q = json.loads(re.search(r"const D=(.*);\n", page)[1])["deep"]
    assert q["low"] == -10 and q["high"] == 5 and q["box"][0] + m.x0 < x0 and q["box"][2] + m.x0 > x1
    k = heights(q, gzip.decompress)
    assert np.isclose(k[q["h"] // 2, q["w"] // 4], -10) and np.isclose(k[q["h"] // 2, 3 * q["w"] // 4], 5) and "function drawRelief" in page
    assert 'id="drelief" checked' in page
    from modelvue._relief import light
    assert (light(np.tile([3., 2, 1, 0], (4, 1)), 1, 1) < 0.8).all()        # falls to the east: in the shade
    assert (light(np.tile([0, .1, .2, .3], (4, 1)), 1, 1) > 1.1).all() and (light(np.zeros((3, 3)), 1, 1) == 1).all()
    sfmsh.main([str(sf_quadtree), "--map", str(out), "--no-browser", "--bathy", str(f), "--bathy-epsg", "4326"])
    assert "does not cover the grid" in capsys.readouterr().err and '"deep": {' not in out.read_text(encoding="utf-8")


def test_sfmsh_ascii_rotated(sf_model, sf_asc_model):
    np = pytest.importorskip("numpy")
    from modelvue import sfmsh
    m = sfmsh.read_mesh(sf_asc_model)
    assert m.n_cells == 23 and (m.cell_n[0], m.cell_m[0]) == (1, 2)     # cell (1,1) is inactive
    assert m.bed.tolist() == (m.cell_n + m.cell_m - 2).tolist()
    a = np.radians(30)
    assert np.allclose(m.centroids[0], [1000 + 15 * np.cos(a) - 5 * np.sin(a), 2000 + 15 * np.sin(a) + 5 * np.cos(a)])
    assert m.cells_at(m.centroids).tolist() == list(range(23))
    assert [x["name"] for x in sfmsh.build_config(str(sf_model.parent))["meshes"]] == ["asc_model / sfincs.inp", "event01 / sfincs.inp"]


def test_sfmsh_quadtree(sf_quadtree):
    np = pytest.importorskip("numpy")
    from modelvue import sfmsh
    c = sfmsh.build_config(str(sf_quadtree))["meshes"][0]
    assert c["shapes"] == {"20 m cell": 4, "10 m cell": 4} and c["facts"]["Grid"] == "quadtree, 2 levels" and c["facts"]["EPSG"] == "3826"
    assert c["warnings"] == ["observation points outside the active cells: inactive"]
    assert [q["name"] for q in c["quality"]] == ["Bed level (m)", "Mean bed level (m)", "Highest bed level (m)", "Bed level range (m)",
                                                 "Infiltration rate (mm/h)", "Cell size (m)"]
    assert c["facts"]["Subgrid tables"] == "sub.nc"
    m = sfmsh.read_mesh(sf_quadtree)
    assert m.bed.tolist() == [0, 1, 2, 3, 5, 6, 7, 8]                   # subgrid levels, without the inactive cell
    assert np.allclose(m.metric("Cell size"), [20] * 4 + [10] * 4) and np.allclose(m.metric("Bed level range"), 2)
    assert np.allclose(m.metric("Mean bed level"), m.bed + 0.5)          # 1.5 m of water over 400 or 100 m² cells filled to the top
    assert m.cell_name(4) == "cell (3,1) of level 2" and np.allclose(m.centroids[4], [95, 225])       # x goes north
    assert m.cells_at(m.centroids).tolist() == list(range(8)) and m.cells_at([(95, 225)]).tolist() == [4]
    # neighbours share whole edges also where the cell size changes: 2 between large, 4 between small, 2 + 2 + 2 between them
    cells = m.edges[1]
    inner = cells[cells[:, 1] >= 0]
    assert len(inner) == 12 and (m.level[inner].sum(1) == 1).sum() == 6
    alone = sfmsh.read_mesh(sf_quadtree / "sfincs.nc")
    assert alone.n_cells == 8 and set(alone.bed) == {-1} and alone.bed_source == "sfincs.nc"


def test_sfmsh_map(sf_quadtree, sf_model, tmp_path, capsys):
    np = pytest.importorskip("numpy")
    import base64
    import gzip
    from modelvue import sfmsh
    sfmsh.main([str(sf_quadtree), "--map", "--no-browser"])
    assert "SFINCS GRID" not in capsys.readouterr().out
    html = (sf_quadtree / "sfincs_mesh.html").read_text(encoding="utf-8")
    data = json.JSONDecoder().raw_decode(html, html.index("const D=") + 8)[0]
    assert data["name"] == "tree" and data["grid"]["levels"] == 2 and data["grid"]["uv"] == 12
    n = np.frombuffer(gzip.decompress(base64.b64decode(data["cells"][1])), "<i4")
    assert n.tolist() == [0, 1, 1, 0, 0, 1, 0, 1]
    assert [f["label"] for f in data["fields"]][0] == "Lowest bed level in cell" and data["layers"][0]["items"][0]["name"] == "in the small cell"
    with pytest.raises(SystemExit, match="Choose one with --mesh"):
        sfmsh.main([str(tmp_path), "--map", "--no-browser"])
    sfmsh.main([str(tmp_path), "--mesh", "event01", "--map", str(tmp_path / "one.html"), "--no-browser"])
    assert '"name": "event01"' in (tmp_path / "one.html").read_text(encoding="utf-8")


def test_sfmsh_errors(sf_model, sf_quadtree):
    pytest.importorskip("numpy")
    from modelvue import sfmsh
    (sf_model / "sfincs.dep").write_bytes(b"1234")
    m = sfmsh.read_mesh(sf_model)
    assert m.bed is None and "1 values for 23 cells" in m.warnings[0]
    (sf_model / "sfincs.msk").write_bytes(b"12")
    with pytest.raises(SystemExit, match="do not match"):
        sfmsh.main([str(sf_model), "--info"])
    with pytest.raises(SystemExit, match="not a SFINCS quadtree"):
        sfmsh.main([str(sf_quadtree / "sub.nc"), "--info"])
    (sf_quadtree / "sfincs.nc").rename(sf_quadtree / "gone.nc")
    with pytest.raises(SystemExit, match="qtrfile 'sfincs.nc' not found"):
        sfmsh.main([str(sf_quadtree), "--info"])
