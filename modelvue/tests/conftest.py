"""Small synthetic models written on the fly, so the tests need no external data."""
from pathlib import Path

import pytest

DATA = Path(__file__).parent / "data"

SWMM_INP = """[TITLE]
tiny test network

[OPTIONS]
FLOW_UNITS           CMS
INFILTRATION         HORTON
FLOW_ROUTING         DYNWAVE
START_DATE           01/01/2024
START_TIME           00:00:00
END_DATE             01/01/2024
END_TIME             06:00:00
REPORT_STEP          00:05:00
WET_STEP             00:05:00
DRY_STEP             01:00:00
ROUTING_STEP         0:00:10

[RAINGAGES]
RG1   INTENSITY 0:15   1.0   TIMESERIES  TS1

[SUBCATCHMENTS]
S1    RG1   J1    2.0   50   200   0.5   0

[SUBAREAS]
S1    0.01  0.1   1.0   5.0   25   OUTLET

[INFILTRATION]
S1    75    5     4     7     0

[JUNCTIONS]
J1    10.0  3.0   0     0     0
J2     9.0  3.0   0     0     0

[OUTFALLS]
O1     8.0  FREE  NO

[CONDUITS]
C1    J1    J2    100   0.013  0  0  0  0
C2    J2    O1    100   0.013  0  0  0  0

[XSECTIONS]
C1    CIRCULAR  1.0  0  0  0  1
C2    CIRCULAR  1.0  0  0  0  1

[TIMESERIES]
TS1   0:00   0
TS1   1:00   20
TS1   2:00   5
TS1   3:00   0

[COORDINATES]
J1    0     0
J2    100   0
O1    200   0
"""

MDU = """[General]
Program      = D-Flow FM
fileVersion  = 1.09
fileType     = modelDef

[geometry]
NetFile      = tiny_net.nc
BedlevType   = 3
Kmx          = 0

[numerics]
CFLMax       = 0.7

[physics]
UnifFrictCoef = 0.023

[time]
RefDate      = 20240101
Tunit        = S
TStart       = 0
TStop        = 3600

[output]
OutputDir    = output
"""


def _xbeach(folder: Path) -> Path:
    folder.mkdir(parents=True, exist_ok=True)
    nx = 40
    xs = [i * 10.0 for i in range(nx + 1)]
    (folder / "x.grd").write_text(" ".join(f"{x:.1f}" for x in xs) + "\n")
    (folder / "bed.dep").write_text(" ".join(f"{-8 + 10 * (x / 400) ** 1.5:.3f}" for x in xs) + "\n")
    (folder / "jonswap.txt").write_text("Hm0 = 1.5\nTp = 8\nmainang = 270\ngammajsp = 3.3\ns = 10\n")
    (folder / "params.txt").write_text(
        f"nx = {nx}\nny = 0\nxfile = x.grd\ndepfile = bed.dep\nposdwn = -1\nvardx = 1\n"
        "wbctype = jonswap\nbcfile = jonswap.txt\ntstop = 3600\nmorfac = 5\n")
    return folder


@pytest.fixture
def epanet_inp(tmp_path):
    p = tmp_path / "Net1.inp"
    p.write_bytes((DATA / "Net1.inp").read_bytes())
    return p


@pytest.fixture
def swmm_inp(tmp_path):
    p = tmp_path / "tiny.inp"
    p.write_text(SWMM_INP)
    return p


@pytest.fixture
def xbeach_case(tmp_path):
    return _xbeach(tmp_path / "case1")


@pytest.fixture
def mdu_2d(tmp_path):
    p = tmp_path / "tiny.mdu"
    p.write_text(MDU)
    return p


@pytest.fixture
def mdu_1d(tmp_path):
    p = tmp_path / "tiny1d.mdu"
    p.write_text(MDU.replace("Kmx          = 0", "Kmx          = 0\nCrossDefFile = crsdef.ini\nCrossLocFile = crsloc.ini"))
    return p


# --------------------------------------------------------------------------- HEC-RAS
def _fw(vals, width, per_line):
    out = []
    for k in range(0, len(vals), per_line):
        out.append("".join(f"{v:>{width}}" for v in vals[k:k + per_line]))
    return "\n".join(out)


def _ras_xs(rs, x0):
    se = [0, 105, 20, 100, 40, 95, 60, 100, 80, 106]
    cut = [x0, 0.0, x0, 80.0]
    return (f"Type RM Length L Ch R = 1 ,{rs},100,100,100\n"
            f"XS GIS Cut Line=2\n{_fw([f'{v:.1f}' for v in cut], 16, 4)}\n"
            f"#Sta/Elev= 5 \n{_fw(se, 8, 10)}\n"
            "#Mann= 3 , 0 , 0 \n" + _fw([0, .06, 0, 20, .035, 0, 60, .06, 0], 8, 9) + "\n"
            "Bank Sta=20,60\nExp/Cntr=0.3,0.1\n\n")


@pytest.fixture
def ras_project(tmp_path):
    d = tmp_path / "ras"
    d.mkdir()
    (d / "Tiny.prj").write_text("Proj Title=Tiny test\nCurrent Plan=p01\nSI Units\nGeom File=g01\nUnsteady File=u01\n"
                                "Plan File=p01\nBEGIN DESCRIPTION:\nA test project.\nEND DESCRIPTION:\n")
    reach_xy = _fw([f"{v:.1f}" for v in (10.0, 40.0, 200.0, 40.0)], 16, 4)
    (d / "Tiny.g01").write_text("Geom Title=Tiny geometry\nProgram Version=6.30\n\nRiver Reach=Creek           ,Main            \n"
                                f"Reach XY= 2 \n{reach_xy}\n\n" + _ras_xs("200", 10.0) + _ras_xs("100", 110.0) + _ras_xs("0", 200.0))
    flows = [10, 20, 40, 30, 20, 10]
    (d / "Tiny.u01").write_text("Flow Title=Tiny flow\nProgram Version=6.30\n"
                                "Boundary Location=Creek           ,Main            ,200     ,        ,                ,                \n"
                                f"Interval=1HOUR\nFlow Hydrograph= {len(flows)} \n{_fw(flows, 8, 10)}\nUse DSS=False\n"
                                "Boundary Location=Creek           ,Main            ,0       ,        ,                ,                \n"
                                "Friction Slope=0.001,0\nInitial Flow Loc=Creek           ,Main            ,200     ,10\n")
    (d / "Tiny.p01").write_text("Plan Title=Tiny plan\nProgram Version=6.30\nShort Identifier=tiny\n"
                                "Simulation Date=01JAN2024,0000,01JAN2024,0500\nGeom File=g01\nFlow File=u01\nSubcritical Flow\n"
                                "Computation Interval=1MIN\nOutput Interval=10MIN\nRun HTab= 1 \nRun UNet= 1 \n")
    (d / "Tiny.p01.comp_msgs.txt").write_text("Simulation started at: 01Jan2024 10:00\nFinished Unsteady Flow Simulation\n"
                                              "Complete Process  12.3 sec\n")
    (d / "gis.prj").write_text('PROJCS["not a ras project"]')
    return d / "Tiny.prj"


# --------------------------------------------------------------------------- HEC-HMS
@pytest.fixture
def hms_project(tmp_path):
    d = tmp_path / "hms"
    (d / "results").mkdir(parents=True)
    (d / "tiny.hms").write_text("Project: tiny\n     Description: Tiny HMS\n     Version: 4.11\nEnd:\n\n"
                                "Precipitation: Met 1\n     Filename: Met_1.met\nEnd:\n\n"
                                "Basin: Basin 1\n     Filename: Basin_1.basin\nEnd:\n\n"
                                "Control: Ctl\n     FileName: Ctl.control\nEnd:\n")
    (d / "Basin_1.basin").write_text(
        "Basin: Basin 1\n     Unit System: Metric\nEnd:\n\n"
        "Subbasin: S1\n     Canvas X: 0\n     Canvas Y: 100\n     Area: 2.5\n     Downstream: J1\n"
        "     LossRate: SCS\n     Transform: SCS\n     Baseflow: None\nEnd:\n\n"
        "Subbasin: S2\n     Canvas X: 100\n     Canvas Y: 100\n     Area: 1.5\n     Downstream: J1\n"
        "     LossRate: SCS\n     Transform: Clark\nEnd:\n\n"
        "Junction: J1\n     Canvas X: 50\n     Canvas Y: 0\nEnd:\n\n"
        "Reach: R-lost\n     Canvas X: 60\n     Canvas Y: 10\n     Downstream: Nowhere\n     Route: Lag\nEnd:\n")
    (d / "Met_1.met").write_text("Meteorology: Met 1\n     Precipitation Method: Specified Average\n     Use Basin Model: Basin 1\nEnd:\n\n"
                                 "Subbasin: S1\n     Gage: G1\nEnd:\n")
    (d / "Ctl.control").write_text("Control: Ctl\n     Start Date: 1 January 2024\n     Start Time: 00:00\n"
                                   "     End Date: 2 January 2024\n     End Time: 00:00\n     Time Interval: 15\nEnd:\n")
    (d / "tiny.run").write_text("Run: Run 1\n     Log File: Run_1.log\n     Basin: Basin 1\n     Precip: Met 1\n     Control: Ctl\nEnd:\n")
    (d / "Run_1.log").write_text("NOTE 10000: Began computing.\nWARNING 20000: Something odd.\nNOTE 10001: Finished computing simulation run.\n")
    (d / "results" / "RUN_Run_1.results").write_text(
        '<?xml version="1.0" encoding="UTF-8"?><RunResults><RunName>Run 1</RunName>'
        '<BasinElement name="J1" type="Junction"><Statistics>'
        '<StatisticMeasure type="Outflow Maximum" value="12.5" units="M3/S" />'
        '<StatisticMeasure type="Outflow Maximum Time" value="01Jan2024, 06:00" />'
        '</Statistics></BasinElement></RunResults>')
    return d / "tiny.hms"


# --------------------------------------------------------------------------- FLOW-3D
F3D_PREPIN = """TINY WEIR

A test simulation.

 &xput
    remark='!! Remarks beginning with "!! " are added by FLOW-3D.',
    twfin=10, itb=1, ifvisc=1, ifvis=4, gz=-9.81, pltfrc=0.1, pltafrc=0.01,
 /
 &props
    units='si', lunits='m', timunits='s', fluid1='Water at 20 C', rhof=998.2, mu1=0.001,
 /
 &BCDATA
    ibct(1)=5, flhtbct(1, 1)=2.0,
    ibct(2)=5, flhtbct(1, 2)=1.0,
    ibct(6)=5, fbct(1, 6)=0,
    timbct(1)=0,
 /
 &MESH
    MeshName='Mesh block 1', size=0.5,
    px(1)=0, px(2)=10, nycelt=1, py(1)=0, py(2)=1, pz(1)=0, pz(2)=3,
 /
 &obs
    nobs=1, obsid(1)='Weir',
    iob(1)=1, subcmpid(1)='crest', fstl(1)='weir.stl',
    iob(2)=1, subcmpid(2)='Box 1', xl(2)=0, xh(2)=10, yl(2)=0, yh(2)=1, zl(2)=-1, zh(2)=0.2,
    rough(1)=0.003,
 /
 &fl
    nfls=1, fluidRegionName(1)='Upstream', freg(1)=1.0, fxh(1)=4, fzh(1)=2, flht=1.0,
 /
 &bf
    nbafs=0,
 /
 &grafic
    anmtyp(1)='f', anmtyp(2)='vel',
 /
 &DETAILS
    f3d_product_name='FLOW-3D HYDRO', f3d_version_number='25.1.0',
 /
#start tables:
#rhof(1)
0	999.9
20	998.2
#end rhof(1)
"""

F3D_HD3MSG = """ header
   sim_time       cycle     delt   dt_stbl/code    iter  res/epsi     volume      %loss     frac      el_time  %PE   clk_time  est_rem_time
 0.00000E+00          0   6.00E-02  1.28E-01/fs       5  4.96E-04   1.2000E+01  +0.00E+00  0.400      00:00:02   07  19:54:44           ...
 5.00000E+00        500   6.81E-03  6.81E-03/cx       1  2.71E-01   1.2500E+01  +3.12E-02  0.420      00:00:26   33  19:55:08      00:00:10
 1.00010E+01       1000   6.52E-03  6.52E-03/cz       1  2.61E-01   1.2400E+01  -2.44E-02  0.410      00:00:48   32  19:59:30      00:00:00

           end of calculation at   t =    1.00010E+01,      cycle =       1000
            normal completion: finish time exceeded

           elapsed time =    4.80000E+01 seconds, or
               cpu time =    1.20000E+02 seconds
"""


def _stl(path: Path):
    import struct
    tris = [((0, 0, 0), (4, 0, 0), (4, 0, 1.5)), ((4, 0, 1.5), (6, 1, 0), (4, 1, 0))]
    data = b"binary stl".ljust(80, b" ") + struct.pack("<I", len(tris))
    for t in tris:
        data += struct.pack("<12fH", 0, 0, 0, *[c for v in t for c in v], 0)
    path.write_bytes(data)


@pytest.fixture
def f3d_sim(tmp_path):
    d = tmp_path / "Tiny_Weir"
    d.mkdir()
    (d / "prepin.Tiny_Weir").write_text(F3D_PREPIN, encoding="utf-8")
    (d / "prepin.tmp").write_text("not an input file")
    _stl(d / "weir.stl")
    (d / "hd3msg.Tiny_Weir").write_text(F3D_HD3MSG)
    (d / "report.Tiny_Weir").write_text(
        "     Simulated application : hydraulics\n   mesh block   1 summary:\n"
        "     x direction: # of real cells =  20\n       smallest cell      =  5.0000E-01\n       largest cell       =  5.0000E-01\n"
        "     y direction: # of real cells =    1\n       smallest cell      =  1.0000E+00\n       largest cell       =  1.0000E+00\n"
        "     z direction: # of real cells =    6\n       smallest cell      =  5.0000E-01\n       largest cell       =  5.0000E-01\n\n"
        "     ************************\n     cell summary:\n\n          total number of cells (active and passive)             =    300\n\n"
        " ***************************************************\n ** summary of mesh boundaries for mesh block   1 **\n"
        " ***************************************************\n\n              Xmin: type pressure       \n"
        "                        pressure distribution:  hydrostatic               \n              Ymin: symmetry plane      \n\n"
        "     number of open regions in mesh is =      1\n\n\n"
        "     end of calculation at   t =    1.00010E+01,     cycle =       1000\n      normal completion: finish time exceeded\n")
    return d / "prepin.Tiny_Weir"


# --------------------------------------------------------------------------- OpenFOAM
def _of_banner(org: bool) -> str:
    if org:
        return ("/*--------------------------------*- C++ -*----------------------------------*\\\n"
                "  =========                 |\n  \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox\n"
                "   \\\\    /   O peration     | Website:  https://openfoam.org\n    \\\\  /    A nd           | Version:  13\n"
                "     \\\\/     M anipulation  |\n\\*---------------------------------------------------------------------------*/\n")
    return ("/*--------------------------------*- C++ -*----------------------------------*\\\n"
            "| =========                 |                                                 |\n"
            "| \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |\n"
            "|  \\\\    /   O peration     | Version:  v2206                                 |\n"
            "|   \\\\  /    A nd           | Website:  www.openfoam.com                      |\n"
            "\\*---------------------------------------------------------------------------*/\n")


def _of_file(path: Path, org: bool, cls: str, obj: str, body: str, fmt="ascii", extra=""):
    path.parent.mkdir(parents=True, exist_ok=True)
    ver = "" if org else "    version     2.0;\n"
    head = f"{_of_banner(org)}FoamFile\n{{\n{ver}    format      {fmt};\n    class       {cls};\n{extra}    object      {obj};\n}}\n// * * //\n\n"
    path.write_bytes(head.encode() + (body if isinstance(body, bytes) else body.encode()))


def _of_mesh(case: Path, org: bool, nx=4, ny=3, binary=False):
    """An nx x ny x 1 unit-square mesh with walls and an empty front/back."""
    import struct
    pid = lambda i, j, k: k * (nx + 1) * (ny + 1) + j * (nx + 1) + i
    cid = lambda i, j: j * nx + i
    pts = [(i / nx, j / ny, k * 0.1) for k in range(2) for j in range(ny + 1) for i in range(nx + 1)]
    faces, owner, nb = [], [], []
    for j in range(ny):
        for i in range(nx):
            if i < nx - 1:
                faces.append([pid(i + 1, j, 0), pid(i + 1, j + 1, 0), pid(i + 1, j + 1, 1), pid(i + 1, j, 1)])
                owner.append(cid(i, j)); nb.append(cid(i + 1, j))
            if j < ny - 1:
                faces.append([pid(i, j + 1, 0), pid(i, j + 1, 1), pid(i + 1, j + 1, 1), pid(i + 1, j + 1, 0)])
                owner.append(cid(i, j)); nb.append(cid(i, j + 1))
    nint = len(faces)
    walls = []
    for i in range(nx):
        walls.append(([pid(i, ny, 0), pid(i, ny, 1), pid(i + 1, ny, 1), pid(i + 1, ny, 0)], cid(i, ny - 1)))
    lid = len(walls)
    for i in range(nx):
        walls.append(([pid(i, 0, 0), pid(i + 1, 0, 0), pid(i + 1, 0, 1), pid(i, 0, 1)], cid(i, 0)))
    for j in range(ny):
        walls.append(([pid(0, j, 0), pid(0, j, 1), pid(0, j + 1, 1), pid(0, j + 1, 0)], cid(0, j)))
        walls.append(([pid(nx, j, 0), pid(nx, j + 1, 0), pid(nx, j + 1, 1), pid(nx, j, 1)], cid(nx - 1, j)))
    for f, c in walls:
        faces.append(f); owner.append(c)
    for k in (0, 1):
        for j in range(ny):
            for i in range(nx):
                faces.append([pid(i, j, k), pid(i + 1, j, k), pid(i + 1, j + 1, k), pid(i, j + 1, k)]); owner.append(cid(i, j))
    pm = case / "constant" / "polyMesh"
    note = f'    note        "nPoints: {len(pts)} nCells: {nx * ny} nFaces: {len(faces)} nInternalFaces: {nint}";\n'
    if binary:
        arch = '    arch        "LSB;label=32;scalar=64";\n'
        _of_file(pm / "points", org, "vectorField", "points", f"{len(pts)}\n(".encode()
                 + struct.pack(f"<{3 * len(pts)}d", *[c for p in pts for c in p]) + b")\n", "binary", arch)
        _of_file(pm / "owner", org, "labelList", "owner", f"{len(owner)}\n(".encode() + struct.pack(f"<{len(owner)}i", *owner) + b")\n",
                 "binary", arch + note)
        offs = [0]
        for f in faces:
            offs.append(offs[-1] + len(f))
        flat = [v for f in faces for v in f]
        _of_file(pm / "faces", org, "faceCompactList", "faces", f"{len(offs)}\n(".encode() + struct.pack(f"<{len(offs)}i", *offs)
                 + f")\n\n{len(flat)}\n(".encode() + struct.pack(f"<{len(flat)}i", *flat) + b")\n", "binary", arch)
    else:
        _of_file(pm / "points", org, "vectorField", "points", f"{len(pts)}\n(\n" + "\n".join(f"({x:g} {y:g} {z:g})" for x, y, z in pts) + "\n)\n")
        _of_file(pm / "owner", org, "labelList", "owner", f"{len(owner)}\n(\n" + "\n".join(map(str, owner)) + "\n)\n", extra=note)
        _of_file(pm / "faces", org, "faceList", "faces", f"{len(faces)}\n(\n" + "\n".join(f"4({' '.join(map(str, f))})" for f in faces) + "\n)\n")
    nw = len(walls)
    _of_file(pm / "boundary", org, "polyBoundaryMesh", "boundary",
             f"3\n(\n    movingWall\n    {{\n        type wall;\n        inGroups List<word> 1(wall);\n        nFaces {lid};\n        startFace {nint};\n    }}\n"
             f"    fixedWalls\n    {{\n        type wall;\n        nFaces {nw - lid};\n        startFace {nint + lid};\n    }}\n"
             f"    frontAndBack\n    {{\n        type empty;\n        nFaces {2 * nx * ny};\n        startFace {nint + nw};\n    }}\n)\n")
    return nx * ny


_OF_BC = ("boundaryField\n{\n    movingWall\n    {\n        type fixedValue;\n        value uniform (1 0 0);\n    }\n"
          "    fixedWalls\n    {\n        type noSlip;\n    }\n    frontAndBack\n    {\n        type empty;\n    }\n}\n")


@pytest.fixture
def of_org_case(tmp_path):
    c = tmp_path / "cavity_org"
    _of_file(c / "system" / "controlDict", True, "dictionary", "controlDict",
             "solver incompressibleFluid;\nstartTime 0;\nendTime 1;\ndeltaT 0.01; // step\n/* block\ncomment */\nwriteControl timeStep;\nwriteInterval 50;\n"
             "functions\n{\n    #includeFunc residuals(p, U)\n}\n")
    _of_file(c / "system" / "fvSchemes", True, "dictionary", "fvSchemes", "ddtSchemes { default Euler; }\ndivSchemes { default none; div(phi,U) Gauss linear; }\n")
    _of_file(c / "system" / "fvSolution", True, "dictionary", "fvSolution",
             'solvers\n{\n    p { solver GAMG; tolerance 1e-06; relTol 0.1; smoother GaussSeidel; }\n    pFinal { $p; relTol 0; }\n'
             '    "(U|k).*" { solver smoothSolver; smoother GaussSeidel; tolerance 1e-05; relTol 0; }\n}\nPIMPLE\n{\n    nCorrectors 2;\n}\n')
    _of_file(c / "constant" / "momentumTransport", True, "dictionary", "momentumTransport", "simulationType RAS;\nRAS\n{\n    model kEpsilon;\n}\n")
    _of_file(c / "constant" / "physicalProperties", True, "dictionary", "physicalProperties", "viscosityModel constant;\nnu 1e-05 [m^2/s];\n")
    n = _of_mesh(c, True, binary=True)
    _of_file(c / "0" / "U", True, "volVectorField", "U", "dimensions [0 1 -1 0 0 0 0];\ninternalField uniform (0 0 0);\n" + _OF_BC)
    _of_file(c / "0" / "p", True, "volScalarField", "p", "dimensions [0 2 -2 0 0 0 0];\ninternalField uniform 0;\n"
             "boundaryField\n{\n    \".*Wall.*\"\n    {\n        type zeroGradient;\n    }\n    frontAndBack\n    {\n        type empty;\n    }\n}\n")
    for t, scale in (("0.5", 1.0), ("1", 2.0)):
        vals = "\n".join(f"({scale * (i + 1) / n:g} 0 0)" for i in range(n))
        _of_file(c / t / "U", True, "volVectorField", "U", f"dimensions [0 1 -1 0 0 0 0];\ninternalField nonuniform List<vector> {n}\n(\n{vals}\n)\n;\n" + _OF_BC)
        pv = "\n".join(f"{scale * (i - 5):g}" for i in range(n))
        _of_file(c / t / "p", True, "volScalarField", "p", f"dimensions [0 2 -2 0 0 0 0];\ninternalField nonuniform List<scalar> {n}\n(\n{pv}\n)\n;\n"
                 "boundaryField\n{\n    \".*\"\n    {\n        type zeroGradient;\n    }\n}\n")
    (c / "log.foamRun").write_text("Build  : 13-c7f8d3a9e1b2\nExec   : foamRun\n\nTime = 0.01s\n\nCourant Number mean: 0.1 max: 0.5\n"
                                   "smoothSolver:  Solving for Ux, Initial residual = 1, Final residual = 1e-06, No Iterations 3\n"
                                   "GAMG:  Solving for p, Initial residual = 0.5, Final residual = 1e-07, No Iterations 4\n"
                                   "ExecutionTime = 0.1 s  ClockTime = 0 s\n\nTime = 0.02s\n\nCourant Number mean: 0.2 max: 0.8\n"
                                   "smoothSolver:  Solving for Ux, Initial residual = 0.01, Final residual = 1e-08, No Iterations 3\n"
                                   "ExecutionTime = 0.2 s  ClockTime = 1 s\n\nEnd\n")
    (c / "cavity.foam").write_text("")
    pp = c / "postProcessing" / "residuals" / "0"
    pp.mkdir(parents=True)
    (pp / "residuals.dat").write_text("# Residuals\n# Time  p  Ux\n0.01 0.5 1\n0.02 0.1 0.01\n0.03 0.05 0.005\n")
    return c


@pytest.fixture
def of_com_case(tmp_path):
    c = tmp_path / "cavity_com"
    _of_file(c / "system" / "controlDict", False, "dictionary", "controlDict",
             "application icoFoam;\nstartTime 0;\nendTime 0.5;\ndeltaT 0.005;\nwriteControl timeStep;\nwriteInterval 20;\n")
    _of_file(c / "system" / "fvSolution", False, "dictionary", "fvSolution", "solvers { p { solver PCG; preconditioner DIC; tolerance 1e-06; relTol 0.05; } }\n"
                                                                             "PISO { nCorrectors 2; }\n")
    _of_file(c / "system" / "fvSchemes", False, "dictionary", "fvSchemes", "ddtSchemes { default Euler; }\n")
    _of_file(c / "system" / "blockMeshDict", False, "dictionary", "blockMeshDict",
             "scale 0.1;\nvertices\n(\n    (0 0 0) (1 0 0) (1 1 0) (0 1 0)\n    (0 0 0.1) (1 0 0.1) (1 1 0.1) (0 1 0.1)\n);\n"
             "blocks\n(\n    hex (0 1 2 3 4 5 6 7) (20 20 1) simpleGrading (1 1 1)\n);\n"
             "boundary\n(\n    movingWall { type wall; faces ((3 7 6 2)); }\n    fixedWalls { type wall; faces ((0 4 7 3) (2 6 5 1) (1 5 4 0)); }\n"
             "    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }\n);\n")
    _of_file(c / "system" / "PDRblockMeshDict", False, "dictionary", "PDRblockMeshDict",
             "scale 0.1;\nx { points (0 1); nCells (20); ratios (1); }\ny { points (0 1); nCells (20); ratios (1); }\n"
             "z { points (0 0.1); nCells (1); ratios (1); }\nboundary\n(\n    movingWall { type wall; faces (3); }\n);\n")
    _of_file(c / "constant" / "transportProperties", False, "dictionary", "transportProperties", "nu 0.01;\n")
    _of_file(c / "0" / "U", False, "volVectorField", "U", "dimensions [0 1 -1 0 0 0 0];\ninternalField uniform (0 0 0);\n" + _OF_BC)
    (c / "log.blockMesh").write_text("Build  : _76d719d1e6-20220624 OPENFOAM=2206 version=v2206\nExec   : blockMesh\n"
                                     "Mesh Information\n----------------\n  boundingBox: (0 0 0) (0.1 0.1 0.01)\n  nPoints: 882\n  nCells: 400\n"
                                     "  patch 0 (start: 760 size: 20) name: movingWall\nEnd\n")
    return c


def _nc3(path: Path, dims, variables, gatts=None):
    """Minimal classic NetCDF-3 writer: dims [(name, len)], variables [(name, [dims], 'f'|'i'|'c', values, attrs)]."""
    import struct

    def name(s):
        b = s.encode()
        return struct.pack(">i", len(b)) + b + b"\0" * (-len(b) % 4)

    def atts(d):
        if not d:
            return struct.pack(">ii", 0, 0)
        out = struct.pack(">ii", 12, len(d))
        for k, v in d.items():
            if isinstance(v, str):
                b = v.encode()
                out += name(k) + struct.pack(">ii", 2, len(b)) + b + b"\0" * (-len(b) % 4)
            else:
                out += name(k) + struct.pack(">iid", 6, 1, float(v))
        return out

    dimidx = {d: i for i, (d, _) in enumerate(dims)}
    head = (b"CDF\x01" + struct.pack(">i", 0) + struct.pack(">ii", 10, len(dims))
            + b"".join(name(d) + struct.pack(">i", n) for d, n in dims) + atts(gatts))
    data = []
    for nm, dd, t, vals, a in variables:
        raw = vals if t == "c" else struct.pack(f">{len(vals)}{t}", *vals)
        data.append((nm, dd, {"c": 2, "i": 4, "f": 5}[t], raw + b"\0" * (-len(raw) % 4), a))

    def varlist(begins):
        out = struct.pack(">ii", 11, len(data))
        for (nm, dd, code, raw, a), b in zip(data, begins):
            out += (name(nm) + struct.pack(">i", len(dd)) + b"".join(struct.pack(">i", dimidx[d]) for d in dd) + atts(a)
                    + struct.pack(">iii", code, len(raw), b))
        return out
    off = len(head) + len(varlist([0] * len(data)))
    begins = []
    for d in data:
        begins.append(off)
        off += len(d[3])
    path.write_bytes(head + varlist(begins) + b"".join(d[3] for d in data))


SF_INP = """mmax                 = 6
nmax                 = 4
dx                   = 10.0
dy                   = 10.0
x0                   = 1000.0
y0                   = 2000.0
rotation             = {rot}
epsg                 = 32651
tref                 = 20200101 000000
tstart               = 20200101 000000
tstop                = 20200101 060000
dtmapout             = 3600
dthisout             = 600
alpha                = 0.5
huthresh             = 0.01
advection            = 1
inputformat          = {fmt}
outputformat         = net
mskfile              = sfincs.msk
{ind}depfile              = sfincs.dep
bndfile              = sfincs.bnd
bzsfile              = sfincs.bzs
srcfile              = sfincs.src
disfile              = sfincs.dis
obsfile              = sfincs.obs
crsfile              = sfincs.crs
thdfile              = sfincs.thd
weirfile             = sfincs.weir
prcfile              = sfincs.prc
manningfile          = missing.man
"""


def _sf_text_inputs(m: Path):
    (m / "sfincs.bnd").write_text("1000.0 2005.0\n1000.0 2035.0\n")
    (m / "sfincs.bzs").write_text("0 0.0 0.1\n10800 1.0 1.2\n21600 0.5 0.4\n")
    (m / "sfincs.src").write_text("1055.0 2035.0\n")
    (m / "sfincs.dis").write_text("0 5.0\n21600 10.0\n")
    (m / "sfincs.obs").write_text('1015.0 2015.0 "gauge A"\n1045.0 2025.0 "gauge B"\n')
    (m / "sfincs.crs").write_text("crs01\n2 2\n1030.0 2000.0\n1030.0 2040.0\n")
    (m / "sfincs.thd").write_text("dam1\n3 2\n1010.0 2010.0\n1020.0 2010.0\n1020.0 2020.0\n")
    (m / "sfincs.weir").write_text("weir01\n2 4\n1040.0 2000.0 1.5 0.6\n1040.0 2040.0 1.7 0.6\n")
    (m / "sfincs.prc").write_text("0 0.0\n3600 20.0\n7200 5.0\n")


@pytest.fixture
def sf_model(tmp_path):
    """SFINCS model, binary inputs, with NetCDF-3 map / his output and a log."""
    import struct
    m = tmp_path / "event01"
    m.mkdir()
    (m / "sfincs.inp").write_text(SF_INP.format(rot=0, fmt="bin", ind="indexfile            = sfincs.ind\n"))
    mmax, nmax = 6, 4
    active = [(n, mm) for mm in range(mmax) for n in range(nmax) if not (n == 3 and mm == 5)]   # column-major, one corner inactive
    idx = [mm * nmax + n + 1 for n, mm in active]
    (m / "sfincs.ind").write_bytes(struct.pack(f"<{len(idx) + 1}i", len(idx), *idx))
    (m / "sfincs.msk").write_bytes(bytes(2 if mm == 0 else 3 if mm == mmax - 1 else 1 for n, mm in active))
    (m / "sfincs.dep").write_bytes(struct.pack(f"<{len(idx)}f", *[float(mm) for n, mm in active]))
    _sf_text_inputs(m)
    zb = [float(mm) if not (n == 3 and mm == 5) else -99999.0 for n in range(nmax) for mm in range(mmax)]
    zsmax = [max(z, 2.0) if z > -999 else -99999.0 for z in zb]
    _nc3(m / "sfincs_map.nc", [("n", nmax), ("m", mmax), ("timemax", 1), ("time", 2), ("runtime", 1)],
         [("time", ["time"], "f", [0.0, 3600.0], {"units": "seconds since 2020-01-01 00:00:00"}),
          ("zb", ["n", "m"], "f", zb, {"units": "m", "long_name": "bed level", "_FillValue": -99999.0}),
          ("zsmax", ["timemax", "n", "m"], "f", zsmax, {"units": "m", "long_name": "maximum water level", "_FillValue": -99999.0}),
          ("status", ["runtime"], "f", [0.0], {}), ("total_runtime", ["runtime"], "f", [1.5], {})])
    names = b"".join(s.ljust(8, b"\0") for s in (b"gauge A", b"gauge B"))
    _nc3(m / "sfincs_his.nc", [("time", 3), ("stations", 2), ("pointnamelength", 8), ("crosssections", 1)],
         [("time", ["time"], "f", [0.0, 600.0, 1200.0], {"units": "seconds since 2020-01-01 00:00:00"}),
          ("station_name", ["stations", "pointnamelength"], "c", names, {}),
          ("station_x", ["stations"], "f", [1015.0, 1045.0], {}), ("station_y", ["stations"], "f", [2015.0, 2025.0], {}),
          ("point_zb", ["stations"], "f", [1.0, 4.0], {}),
          ("point_zs", ["time", "stations"], "f", [1.0, 4.0, 1.5, 4.2, 2.5, 4.1], {"units": "m", "long_name": "water level"}),
          ("crosssection_discharge", ["time", "crosssections"], "f", [0.0, -3.0, 2.0], {"units": "m3 s-1"})])
    (m / "sfincs_log.txt").write_text(
        "------------ Welcome to SFINCS ------------\nBuild-Revision: $Rev: v2.1.1 Dollerup Release\nBuild-Date: $Date: 2024-10-01\n"
        "Info    : reading index file sfincs.ind\n------------------------------------------\nProcesses\n"
        "------------------------------------------\nSubgrid topography   : no\nAdvection            : yes\nPrecipitation        : yes\n"
        "------------------------------------------\nNumber of active z points      :    23\n---- Using 2 of 8 available threads ----\n"
        "   0% complete,       - s remaining ...\n 100% complete,     0.0 s remaining ...\n---------- Simulation finished -----------\n"
        " Total time                   :      1.500\n Time in momentum             :      0.900 ( 60.0%)\n Time in continuity           :      0.300 ( 20.0%)\n"
        " Average time step (s)  :      0.500\n")
    (m / "sfincs.log").write_text((m / "sfincs_log.txt").read_text())   # same content: shown once
    return m


@pytest.fixture
def sf_asc_model(tmp_path):
    """SFINCS model with ASCII mask / bed level, a rotated grid and no output."""
    m = tmp_path / "asc_model"
    m.mkdir()
    (m / "sfincs.inp").write_text(SF_INP.format(rot=30, fmt="asc", ind=""))
    (m / "sfincs.msk").write_text("\n".join(" ".join("0" if (n == 0 and mm == 0) else "1" for mm in range(6)) for n in range(4)) + "\n")
    (m / "sfincs.dep").write_text("\n".join(" ".join(str(n + mm) for mm in range(6)) for n in range(4)) + "\n")
    _sf_text_inputs(m)
    return m


@pytest.fixture
def sf_quadtree(tmp_path):
    """Quadtree model: 3 x 2 cells of 20 m, the middle one of the lower row split in four, one inactive; turned 90 degrees."""
    m = tmp_path / "tree"
    m.mkdir()
    (m / "sfincs.inp").write_text("qtrfile = sfincs.nc\nepsg = 3826\ntref = 20200101 000000\nobsfile = sfincs.obs\n"
                                  "inftype = c2d\ninffile = inf.nc\nsbgfile = sub.nc\n")
    #        level, n, m, mask
    cells = [(1, 1, 1, 2), (1, 2, 1, 1), (1, 2, 2, 1), (1, 1, 3, 1), (1, 2, 3, 0), (2, 1, 3, 1), (2, 2, 3, 1), (2, 1, 4, 1), (2, 2, 4, 1)]
    _nc3(m / "sfincs.nc", [("f", len(cells))],
         [(k, ["f"], "i", [c[i] for c in cells], {}) for i, k in enumerate(("level", "n", "m", "mask"))]
         + [("z", ["f"], "f", [-1.0] * len(cells), {})],
         {"x0": 100.0, "y0": 200.0, "dx": 20.0, "dy": 20.0, "rotation": 90.0, "nmax": 2, "mmax": 3, "nr_levels": 2})
    _nc3(m / "sub.nc", [("np", len(cells))], [("z_zmin", ["np"], "f", [float(k) for k in range(9)], {}),
                                              ("z_zmax", ["np"], "f", [k + 2.0 for k in range(9)], {}),
                                              ("z_volmax", ["np"], "f", [600.0] * 5 + [150.0] * 4, {})])
    _nc3(m / "inf.nc", [("f", len(cells))], [("qinf", ["f"], "f", [5.0] * len(cells), {})])
    (m / "sfincs.obs").write_text('95.0 225.0 "in the small cell"\n70.0 250.0 "inactive"\n')
    return m


# --------------------------------------------------------------------------- ANSYS meshes
FLUENT_2D = """(0 "two unit squares")
(2 2)
(10 (0 1 6 0 2))
(12 (0 1 2 0))
(13 (0 1 7 0))
(10 (1 1 6 1 2)(
0 0
1 0
2 0
0 1
1 1
2 1
))
(12 (2 1 2 1 3))
(13 (3 1 1 2 2)(
2 5 1 2
))
(13 (4 2 2 a 2)(
4 1 1 0
))
(13 (5 3 7 3 2)(
1 2 1 0
5 4 1 0
2 3 2 0
3 6 2 0
6 5 2 0
))
(45 (2 fluid water)())
(45 (3 interior default-interior)())
(45 (4 velocity-inlet inlet)())
(45 (5 wall walls)())
"""


@pytest.fixture
def fluent_msh(tmp_path):
    """Fluent text mesh: two quadrilateral cells side by side."""
    f = tmp_path / "fluent" / "FFF.msh"
    f.parent.mkdir()
    f.write_text(FLUENT_2D)
    return f


@pytest.fixture
def wb_project(tmp_path):
    """Workbench project: two brick elements in metres, a pressure, a fixed face; and a system that was not solved."""
    nodes = [(x, y, z) for x in (0, 1, 2) for y in (0, 1) for z in (0, 1)]
    num = {p: k + 1 for k, p in enumerate(nodes)}
    out = ["/title,Beam--Static Structural (A5)", "/units,MKS", "/com,*********** Nodes ***********", "nblock,3", "(1i9,3e20.9e3)"]
    out += [f"{k:9d}" + "".join(f"{v / 1000:20.9e}" for v in p) for p, k in num.items()]
    out += ["-1", '/com,*********** Elements for Body 1 "Beam" ***********', "et,1,185", "eblock,19,solid,,2", "(19i9)"]
    for e in (0, 1):
        c = [num[e + a, b, z] for z in (0, 1) for a, b in ((0, 0), (1, 0), (1, 1), (0, 1))]
        out.append("".join(f"{v:9d}" for v in [1, 1, 1, 1, 0, 0, 0, 0, 8, 0, e + 1, *c]))
    out += ["-1", '/com,*********** Create "Pressure" ***********', "et,2,154", "eblock,10,,,1", "(15i9)",
            "".join(f"{v:9d}" for v in [3, 2, 2, 2, 0, *(num[2, b, z] for b, z in ((0, 0), (1, 0), (1, 1), (0, 1)))]), "-1",
            "esel,s,type,,2", "sf,all,pres,500", '/com,*********** Fixed Supports ***********',
            "CMBLOCK,_FIXEDSU,NODE,        4", "(8i10)", "".join(f"{num[0, b, z]:10d}" for b in (0, 1) for z in (0, 1)), ""]
    p = tmp_path / "wb" / "beam.wbpj"
    mech = p.parent / "beam_files" / "dp0" / "SYS" / "MECH"
    mech.mkdir(parents=True)
    p.write_text("<Project/>")
    (mech / "ds.dat").write_text("\n".join(out))
    (p.parent / "empty.wbpj").write_text("<Project/>")
    return p


# --------------------------------------------------------------------------- Delft3D grids
@pytest.fixture
def d3d4_model(tmp_path):
    """Delft3D 4: 5 x 4 grid points, sheared 45 degrees in y, the last column twice as wide; one corner missing."""
    m = tmp_path / "d3d4"
    m.mkdir()
    xs, ys = [0, 10, 20, 30, 50], [0, 10, 20, 30]
    X = [[x + y for x in xs] for y in ys]
    Y = [[y for _ in xs] for y in ys]
    X[3][0] = Y[3][0] = -999
    body = ""
    for grid in (X, Y):
        body += "".join(f" ETA= {n + 1:4d} " + " ".join(f"{v:.17E}" for v in r[:3]) + "\n        " + " ".join(f"{v:.17E}" for v in r[3:]) + "\n"
                        for n, r in enumerate(grid))
    (m / "a.grd").write_text("* test\nCoordinate System = Cartesian\nMissing Value = -9.99E+02\n 5 4\n 0 0 0\n" + body)
    # depth = m + n at the corners
    (m / "a.dep").write_text("\n".join(" ".join(str(float(i + j)) if i <= 5 and j <= 4 else "-999.0" for i in range(1, 7)) for j in range(1, 6)))
    (m / "a.bnd").write_text(f"{'West':<20} Z T     1     2     1     3  0.0\n{'East side':<20} C H     6     2     6     4  0.0 Uniform\n"
                             f"{'Lost':<20} Z T    30     2    30     4  0.0\n")
    (m / "a.dry").write_text("     3     3     4     3\n")
    (m / "a.thd").write_text("     2     2     2     3 U\n     3     2     3     2 V\n")
    (m / "a.obs").write_text(f"{'P 1':<20}     2     2\n{'outside':<20}     2     4\n")
    (m / "a.crs").write_text(f"{'C1':<20}     3     2     3     4\n")
    (m / "001.mdf").write_text(
        "Ident  = #Delft3D-FLOW 3.59#\nCommnt =\nFilcco = #a.grd#\nMNKmax = 6 5 3\nThick  = 20.0\n         30.0\n         50.0\n"
        "Fildep = #A.dep#\nFildry = #a.dry#\nFiltd  = #a.thd#\nFilbnd = #a.bnd#\nFilsta = #a.obs#\nFilcrs = #a.crs#\nDpsopt = #MEAN#\n")
    return m / "001.mdf"


def _chars(names, n):
    return b"".join(s.encode().ljust(n) for s in names)


def _ugrid(path, oned=False, faces=True):
    """Four squares of 10 m, the last one split in two triangles: 5 cells. With ``oned`` a branch of two legs and two links."""
    xy = [(x, y) for y in (0, 10, 20) for x in (0, 10, 20)]
    f = [(1, 2, 5, 4), (2, 3, 6, 5), (4, 5, 8, 7), (5, 6, 9, -999), (5, 9, 8, -999)]
    e = sorted({tuple(sorted(p)) for c in f for p in zip([v for v in c if v > 0], [v for v in c[1:] if v > 0] + [c[0]])})
    dims = [("nn", 9), ("ne", len(e)), ("nf", 5), ("four", 4), ("two", 2)]
    topo = {"cf_role": "mesh_topology", "topology_dimension": 2.0, "node_coordinates": "Mesh2d_node_x Mesh2d_node_y",
            "edge_node_connectivity": "Mesh2d_edge_nodes"}
    if faces:
        topo["face_node_connectivity"] = "Mesh2d_face_nodes"
    var = [("Mesh2d", [], "i", [0], topo),
           ("Mesh2d_node_x", ["nn"], "f", [p[0] for p in xy], {}), ("Mesh2d_node_y", ["nn"], "f", [p[1] for p in xy], {}),
           ("Mesh2d_node_z", ["nn"], "f", [-float(k) for k in range(1, 10)], {"_FillValue": -999.0}),
           ("Mesh2d_edge_nodes", ["ne", "two"], "i", [v for p in e for v in p], {"start_index": 1.0})]
    if faces:
        var.append(("Mesh2d_face_nodes", ["nf", "four"], "i", [v for c in f for v in c], {"start_index": 1.0, "_FillValue": -999.0}))
    if oned:
        dims += [("n1", 2), ("b1", 1), ("g1", 3), ("m1", 3), ("m1e", 2), ("l1", 2), ("id", 8)]
        var += [("Network", [], "i", [0], {"cf_role": "mesh_topology", "topology_dimension": 1.0, "node_coordinates": "Network_node_x Network_node_y"}),
                ("Network_node_x", ["n1"], "f", [-10, 10], {}), ("Network_node_y", ["n1"], "f", [0, 20], {}),
                ("Network_node_id", ["n1", "id"], "c", _chars(["up", "down"], 8), {}),
                ("Network_branch_id", ["b1", "id"], "c", _chars(["Main"], 8), {}),
                ("Network_edge_nodes", ["b1", "two"], "i", [1, 2], {"start_index": 1.0}),
                ("Network_edge_length", ["b1"], "f", [80], {}),                     # twice the drawn length
                ("Network_geom_node_count", ["b1"], "i", [3], {}),
                ("Network_geom_x", ["g1"], "f", [-10, -10, 10], {}), ("Network_geom_y", ["g1"], "f", [0, 20, 20], {}),
                ("mesh1d", [], "i", [0], {"cf_role": "mesh_topology", "topology_dimension": 1.0, "node_coordinates": "mesh1d_node_branch mesh1d_node_offset"}),
                ("mesh1d_node_branch", ["m1"], "i", [1, 1, 1], {"start_index": 1.0}),
                ("mesh1d_node_offset", ["m1"], "f", [0, 40, 80], {}),
                ("mesh1d_node_id", ["m1", "id"], "c", _chars(["a", "b", "c"], 8), {}),
                ("mesh1d_edge_nodes", ["m1e", "two"], "i", [1, 2, 2, 3], {"start_index": 1.0}),
                ("link1d2d", ["l1", "two"], "i", [1, 1, 3, 3], {"cf_role": "mesh_topology_contact", "contact": "mesh1d: node Mesh2d: face", "start_index": 1.0}),
                ("link1d2d_contact_type", ["l1"], "i", [3, 4], {})]
    _nc3(path, dims, var, {"Conventions": "CF-1.8 UGRID-1.0"})


def _dfm(folder, oned):
    folder.mkdir(parents=True)
    _ugrid(folder / "FlowFM_net.nc", oned)
    (folder / "left.pli").write_text("left\n 2 2\n 0.0 0.0 left_0001\n 0.0 20.0 left_0002\n")
    ext = "[General]\nfileVersion = 2.01\n\n[Boundary]\nquantity = waterlevelbnd\nlocationFile = left.pli\nforcingFile = a.bc\n"
    ext += "\n[Boundary]\nquantity = salinitybnd\nlocationFile = left.pli\nforcingFile = a.bc\n"
    text = MDU + "\n[external forcing]\nExtForceFileNew = b.ext\n\n[output]\nObsFile = o.xyn\n"
    text = text.replace("NetFile      = tiny_net.nc", "NetFile = FlowFM_net.nc")
    assert "FlowFM_net.nc" in text
    (folder / "o.xyn").write_text("5.0 5.0 'gauge 1'\n15.0 5.0 'gauge 2'\n")
    if oned:
        ext += "\n[Boundary]\nquantity = dischargebnd\nnodeId = up\nforcingFile = a.bc\n\n[Lateral]\nid = lat1\nbranchId = Main\nchainage = 20\ndischarge = 1\n"
        text = text.replace("NetFile = FlowFM_net.nc", "NetFile = FlowFM_net.nc\nCrossLocFile = crsloc.ini\nStructureFile = structures.ini")
        (folder / "crsloc.ini").write_text("[CrossSection]\nid = cs1\nbranchId = Main\nchainage = 40\n\n[CrossSection]\nid = cs2\nbranchId = Nowhere\nchainage = 1\n")
        (folder / "structures.ini").write_text("[Structure]\nid = w1\ntype = weir\nbranchId = Main\nchainage = 60\n")
    else:
        text = text.replace("Kmx          = 0", "Kmx          = 4")
    (folder / "b.ext").write_text(ext)
    (folder / "FlowFM.mdu").write_text(text)
    return folder / "FlowFM.mdu"


@pytest.fixture
def dfm_1d2d(tmp_path):
    return _dfm(tmp_path / "p12" / "P.dsproj_data" / "FlowFM" / "input", True)


@pytest.fixture
def dfm_2d3d(tmp_path):
    return _dfm(tmp_path / "p23" / "FlowFM" / "input", False)
