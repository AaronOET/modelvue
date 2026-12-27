import importlib
import json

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
