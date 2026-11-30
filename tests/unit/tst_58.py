from __future__ import division
from __future__ import print_function
from __future__ import absolute_import

import os, glob, shutil
import iotbx.pdb
import mmtbx.model
from libtbx import easy_run
from libtbx.utils import Sorry, null_out
from qrefine import qr, api

def finalized(**kw):
  """
  Default qr.refine parameters with the given settings (engine sets
  quantum.engine_name and restraints=qm), finalized for X-ray data at 2 A.
  """
  p = qr.get_default_params()
  if("engine" in kw):
    p.quantum.engine_name = kw.pop("engine")
    p.restraints = "qm"
  for k, v in kw.items():
    if(k == "clustering"): p.cluster.clustering = v
    else: setattr(p, k, v)
  return api.finalize_params(p, n_conformers=1, d_min=2.0, has_data=True,
    log=null_out())

def assert_sorry(f, *args, **kw):
  """Call f, expect a Sorry whose text contains every string in kw["has"]."""
  has = kw.pop("has")
  if(not isinstance(has, (list, tuple))): has = [has]
  try: f(*args, **kw)
  except Sorry as e:
    for s in has: assert str(e).find(s) > -1, (s, str(e))
    return str(e)
  raise AssertionError("Expected Sorry containing %s" % str(has))

def get_model(file_name=None, lines=None):
  """mmtbx.model.manager processed with restraints."""
  if(file_name is not None):
    pdb_inp = iotbx.pdb.input(file_name=file_name)
  else:
    pdb_inp = iotbx.pdb.input(source_info=None, lines=lines)
  m = mmtbx.model.manager(model_input=pdb_inp, log=null_out())
  m.process(make_restraints=True)
  return m

def variant(extra, file_name):
  """
  capped.pdb with the HETATM lines extra appended, written to file_name with
  write_pdb_or_mmcif_file. Returns the file name.
  """
  lines = [l for l in open("capped.pdb").read().splitlines()
    if not l.startswith(("END", "TER"))] + extra
  ph = iotbx.pdb.input(source_info=None, lines=lines).construct_hierarchy()
  cs = iotbx.pdb.input(file_name="capped.pdb").crystal_symmetry()
  return ph.write_pdb_or_mmcif_file(target_filename=file_name,
    crystal_symmetry=cs)

def pdbtools(args, file_name):
  """phenix.pdbtools capped.pdb <args>, output written to file_name."""
  assert easy_run.call("phenix.pdbtools capped.pdb %s output.filename=%s "
    "overwrite=true > %s.log" % (args, file_name, file_name)) == 0
  return file_name

def test_check_engine():
  p = finalized(restraints="cctbx"); api.check_engine(p)
  p = finalized(engine="mopac"); api.check_engine(p)
  if(shutil.which("xtb") is None and "XTBHOME" not in os.environ):
    p = finalized(engine="xtb")
    assert_sorry(api.check_engine, p, has=["not available", "xtb"])
  try: import torchani
  except ImportError:
    p = finalized(engine="torchani")
    assert_sorry(api.check_engine, p,
      has="QM engine 'torchani' is not available: import of torchani.")
  p = finalized(engine="server"); p.quantum.server_url = "http://127.0.0.1:1"
  assert_sorry(api.check_engine, p, has="server")
  # every engine of the PHIL choice has an entry
  for name in ("mopac fairchem aimnet2 aimnet2-old torchani terachem "
               "turbomole pyscf orca gaussian xtb server").split():
    e = api.ENGINES[name]
    assert e.needs_files == (name in ("mopac", "xtb", "orca", "terachem",
      "turbomole", "gaussian", "pyscf", "torchani")), name
  # params need not be finalized
  p = qr.get_default_params(); p.restraints = "cctbx"
  assert api.check_engine(p) is None
  p = qr.get_default_params(); p.restraints = "qm"
  p.quantum.engine_name = "mopac"
  assert api.check_engine(p) is None

def test_check_model_capped_ok():
  api.check_model(get_model("capped.pdb"), finalized(engine="mopac"))

def test_check_model_uncapped():
  m = get_model(pdbtools("remove=capping_h", "uncapped.pdb"))
  assert_sorry(api.check_model, m, finalized(engine="mopac"),
    has=["A ARG 3", "without caps", "reduce2 qmready=true"])

def test_check_model_missing_h():
  m = get_model(pdbtools('remove="element H"', "no_h.pdb"))
  assert_sorry(api.check_model, m, finalized(engine="mopac"),
    has="reduce2 qmready=true")
  # H removed from SER 4 only: the cap of ARG 3 stays, missing H reported
  m = get_model(pdbtools('remove="element H and resseq 4"', "no_h_4.pdb"))
  e = assert_sorry(api.check_model, m, finalized(engine="mopac"),
    has=["A SER 4", "missing hydrogen", "reduce2 qmready=true"])
  assert e.find("without caps") < 0 and e.find("ARG") < 0, e

def test_water_no_h():
  f = variant([
    "HETATM   25  O   HOH S   1      35.000  35.000  35.000  1.00  8.00"
    "           O"], "water_no_h.pdb")
  assert_sorry(api.check_model, get_model(f), finalized(engine="mopac"),
    has=["S HOH 1", "reduce2 qmready=true"])

def test_water_one_h():
  f = variant([
    "HETATM   25  O   HOH S   1      35.000  35.000  35.000  1.00  8.00"
    "           O",
    "HETATM   26  H1  HOH S   1      35.957  35.000  35.000  1.00  8.00"
    "           H"], "water_one_h.pdb")
  assert_sorry(api.check_model, get_model(f), finalized(engine="mopac"),
    has=["S HOH 1", "reduce2 qmready=true"])

def water_atom(serial, name, altloc, x, element):
  """HETATM line of water S 1 (occupancy 0.5 with an altloc, else 1)."""
  occ = "0.50" if altloc.strip() else "1.00"
  return ("HETATM%5d %-4s%sHOH S   1    %8.3f  35.000  35.000  %s  8.00"
    "          %2s" % (serial, " "+name if len(name) < 4 else name, altloc,
    x, occ, element))

def test_water_altloc_h():
  """
  The water rule counts H/D per conformer (blank group plus the conformer's
  group): O blank with D1/D2 in A and in B passes; O blank with two H in A
  and one in B fails (three H in the residue group); O and one H in the
  blank group fails. (A B group without H cannot be built: a B group needs
  an atom and O in B next to a blank O is refused by processing.)
  """
  o = water_atom(25, "O", " ", 35.0, "O")
  f = variant([o,
    water_atom(26, "D1", "A", 35.957, "D"),
    water_atom(27, "D2", "A", 34.043, "D"),
    water_atom(28, "D1", "B", 35.900, "D"),
    water_atom(29, "D2", "B", 34.100, "D")], "water_altloc_d.pdb")
  api.check_model(get_model(f), finalized(engine="mopac"))
  f = variant([o,
    water_atom(26, "H1", "A", 35.957, "H"),
    water_atom(27, "H2", "A", 34.043, "H"),
    water_atom(28, "H1", "B", 35.900, "H")], "water_altloc_b_one_h.pdb")
  assert_sorry(api.check_model, get_model(f), finalized(engine="mopac"),
    has=["S HOH 1", "missing hydrogen"])
  f = variant([o, water_atom(26, "H1", " ", 35.957, "H")],
    "water_blank_one_h.pdb")
  assert_sorry(api.check_model, get_model(f), finalized(engine="mopac"),
    has=["S HOH 1", "missing hydrogen"])

def test_check_model_elements():
  # either AIMNet2 package (qrefine.plugin.ase.aimnet2_qr takes both)
  try:
    import aimnet
  except Exception:
    try:
      import aimnet2calc
    except Exception:
      print("test_check_model_elements: no aimnet or aimnet2calc, skipped")
      return
  f = variant([
    "HETATM   25 ZN    ZN Z   1      10.000  10.000  10.000  1.00  8.00"
    "          ZN"], "zn.pdb")
  p = finalized(engine="aimnet2")
  assert p.restraints == "qm"
  api.check_model(get_model("capped.pdb"), p)
  # the residues with the element and what the engine supports are named
  assert_sorry(api.check_model, get_model(f), p,
    has=["Zn", "Z ZN 1", "C, H, N, O, S, Se", "restraints=cctbx"])
  # blank element column (old PDB files; processing fills it in, so blank
  # it on the processed model): the element comes from the atom name, passes
  m = get_model("capped.pdb")
  og = [a for a in m.get_hierarchy().atoms() if a.name == " OG "]
  assert len(og) == 1
  og[0].element = "  "
  api.check_model(m, p)

def test_altloc_completion():
  from qrefine.tests.unit import tst_50, altloc_scenarios
  altloc_scenarios.write(tst_50.build(), "altloc_in.pdb")
  m = get_model("altloc_in.pdb")
  from qrefine import conformers
  assert conformers.n_conformers(m.get_hierarchy()) > 1
  p = finalized(restraints="cctbx")
  assert p.altlocs.handling == "conformers"
  assert_sorry(api.check_model, m, p, has="Altloc completion")

def test_check_model_cctbx_lenient():
  m = get_model(pdbtools("remove=capping_h", "uncapped.pdb"))
  api.check_model(m, finalized(restraints="cctbx"))

def test_crystal_neighbours():
  from mmtbx.hydrogens.tst_xh_mapper import pdb_str
  lines = pdb_str.splitlines()
  assert lines[0].startswith("CRYST1")
  lines[0] = "CRYST1   15.000   15.000   15.000  90.00  90.00  90.00 P 1"
  m = get_model(lines=lines)
  p = finalized(engine="mopac", expansion=False, clustering=False)
  assert_sorry(api.check_model, m, p, has="Symmetry-related")
  api.check_model(m, p, has_map=True)

# 5hqi chain B 26-30, conformer A, without H: TYR-THR-HZP-LYS-THR with LYS 29
# cut at CB and THR 30 reduced to its N; HZP is a modified amino acid inside
# the chain (its dictionary is the free molecule's, with OXT and H on N).
pdb_str_hzp = """\
CRYST1   60.000   60.000   60.000  90.00  90.00  90.00 P 1
ATOM      2  N   TYR B  26      -2.342 -21.479   3.484  1.00 10.37           N
ATOM      3  CA  TYR B  26      -3.010 -22.493   2.693  1.00 10.48           C
ATOM      4  C   TYR B  26      -2.813 -23.812   3.443  1.00 12.40           C
ATOM      5  O   TYR B  26      -1.728 -24.404   3.409  1.00 12.86           O
ATOM      6  CB  TYR B  26      -2.402 -22.546   1.289  1.00 11.29           C
ATOM      7  CG  TYR B  26      -3.029 -23.594   0.448  1.00 10.45           C
ATOM      8  CD1 TYR B  26      -4.357 -23.473   0.085  1.00 14.65           C
ATOM      9  CD2 TYR B  26      -2.309 -24.670  -0.003  1.00  9.30           C
ATOM     10  CE1 TYR B  26      -4.986 -24.423  -0.672  1.00 12.88           C
ATOM     11  CE2 TYR B  26      -2.928 -25.643  -0.781  1.00 11.71           C
ATOM     12  CZ  TYR B  26      -4.278 -25.498  -1.118  1.00 12.99           C
ATOM     13  OH  TYR B  26      -4.927 -26.426  -1.887  1.00 16.84           O
ATOM     14  N   THR B  27      -3.860 -24.230   4.154  1.00 13.66           N
ATOM     15  CA  THR B  27      -3.824 -25.410   4.993  1.00 17.40           C
ATOM     16  C   THR B  27      -4.923 -26.353   4.565  1.00 17.17           C
ATOM     17  O   THR B  27      -6.011 -26.364   5.137  1.00 20.26           O
ATOM     18  CB  THR B  27      -4.087 -25.038   6.468  1.00 25.10           C
ATOM     19  OG1 THR B  27      -5.309 -24.287   6.564  1.00 28.22           O
ATOM     20  CG2 THR B  27      -2.929 -24.197   7.034  1.00 26.78           C
HETATM   21  N   HZP B  28      -4.656 -27.158   3.562  1.00 16.88           N
HETATM   22  CA  HZP B  28      -5.732 -27.934   2.928  1.00 17.59           C
HETATM   23  C   HZP B  28      -6.174 -29.141   3.748  1.00 19.11           C
HETATM   24  O   HZP B  28      -7.253 -29.679   3.533  1.00 22.96           O
HETATM   25  CB  HZP B  28      -5.117 -28.376   1.605  1.00 17.79           C
HETATM   26  CG  HZP B  28      -3.617 -28.381   1.907  1.00 19.76           C
HETATM   27  CD  HZP B  28      -3.464 -27.105   2.712  1.00 18.26           C
HETATM   28  OD1 HZP B  28      -3.369 -29.542   2.678  1.00 23.23           O
ATOM     29  N   LYS B  29      -5.329 -29.573   4.669  1.00 26.77           N
ATOM     30  CA  LYS B  29      -5.629 -30.751   5.468  1.00 34.41           C
ATOM     31  C   LYS B  29      -6.449 -30.265   6.656  1.00 40.75           C
ATOM     32  O   LYS B  29      -6.426 -29.074   6.983  1.00 43.69           O
ATOM     33  CB  LYS B  29      -4.339 -31.457   5.924  1.00 32.96           C
ATOM     34  N   THR B  30      -7.184 -31.176   7.288  1.00 43.90           N
END
"""

def test_check_model_dictionary_named_caps():
  """
  reduce2 qmready=true caps THR 30 N with H2, a dictionary name (no
  capping_h in that residue), and HZP 28 misses the OXT and the H on N its
  dictionary has because it is peptide-linked on both sides: neither is a
  truncated residue without caps or a residue with missing H (both were
  refused, 5hqi).
  """
  open("hzp_in.pdb", "w").write(pdb_str_hzp)
  assert easy_run.call(
    "mmtbx.reduce2 qmready=true hzp_in.pdb > hzp_reduce2.log") == 0
  capped = glob.glob("hzp_inH_charge*.pdb")
  assert len(capped) == 1, capped
  m = get_model(capped[0])
  names = [a.name.strip() for a in m.get_hierarchy().atoms()
    if a.parent().parent().resseq_as_int() == 30]
  assert sorted(names) == ["H", "H2", "N"], names
  api.check_model(m, finalized(engine="mopac"))
  # the H of HZP CA removed: a missing H of that residue only
  h = m.get_hierarchy()
  for a in h.atoms():
    if(a.name.strip() == "HA" and a.parent().resname == "HZP"):
      a.parent().remove_atom(a)
  h.write_pdb_or_mmcif_file(target_filename="hzp_no_ha.pdb",
    crystal_symmetry=m.crystal_symmetry())
  e = assert_sorry(api.check_model, get_model("hzp_no_ha.pdb"),
    finalized(engine="mopac"), has=["B HZP 28", "missing hydrogen"])
  assert e.find("THR") < 0, e

def test_check_model_cannot_be_capped():
  """
  A sulfate without two of its O: reduce2 qmready=true does not cap the S
  (listed as Not capped), so pointing to reduce2 would not help (1g6x).
  """
  f = variant([
    "HETATM   25  S   SO4 Z   1      10.000  10.000  10.000  1.00  8.00"
    "           S",
    "HETATM   26  O1  SO4 Z   1      11.022   9.151  10.705  1.00  8.00"
    "           O",
    "HETATM   27  O3  SO4 Z   1      10.742  10.761   8.954  1.00  8.00"
    "           O"], "so4.pdb")
  e = assert_sorry(api.check_model, get_model(f), finalized(engine="mopac"),
    has=["cannot be capped", "SO4 Z 1 S", "Not capped"])
  assert e.find("run mmtbx.reduce2") < 0, e

def test_engine_result_not_finite():
  """
  restraints._check_engine_result: Sorry naming the closest pair of atoms
  when the engine returns NaN (two atoms in one place), nothing otherwise.
  """
  import numpy
  from libtbx import group_args
  from qrefine import restraints
  ph = iotbx.pdb.input(file_name="capped.pdb").construct_hierarchy()
  n = ph.atoms_size()
  ok = group_args(energy_free = -1.0, forces = numpy.zeros((n, 3)))
  restraints._check_engine_result(engine=ok, ph=ph, charge=0,
    engine_name="mopac")
  atoms = ph.atoms()
  atoms[1].set_xyz(atoms[0].xyz)
  forces = numpy.zeros((n, 3)); forces[0, 0] = numpy.nan
  for bad in [group_args(energy_free = numpy.nan, forces = forces),
              group_args(energy_free = -1.0,      forces = forces)]:
    assert_sorry(restraints._check_engine_result, engine=bad, ph=ph,
      charge=0, engine_name="mopac", has=["not finite", "Closest pair",
      atoms[0].id_str(), atoms[1].id_str(), "0.00 A"])

def run(prefix = "qrefine_"+os.path.basename(__file__).replace(".py","")):
  """
  api.check_engine (engine availability) and api.check_model (altloc
  completion; with restraints=qm: caps, missing H and water H, elements the
  engine supports, crystal neighbours) raise Sorry naming the offenders and
  the preparation command; restraints._check_engine_result (NaN from the
  engine).
  Fixture: the tst_173 ARG/SER fragment (ARG 3 truncated at CB) through
  mmtbx.reduce2 qmready=true capping=true (capped.pdb, one cap HCG).
  """
  os.makedirs(prefix, exist_ok=True)
  os.chdir(prefix)
  from qrefine.tests.unit.tst_53 import pdb_str
  open("in.pdb", "w").write(pdb_str)
  assert easy_run.call(
    "mmtbx.reduce2 qmready=true capping=true in.pdb > reduce2.log") == 0
  capped = glob.glob("inH_charge*.pdb")
  assert len(capped) == 1, capped
  shutil.copyfile(capped[0], "capped.pdb")
  test_check_engine()
  test_check_model_capped_ok()
  test_check_model_uncapped()
  test_check_model_missing_h()
  test_water_no_h()
  test_water_one_h()
  test_water_altloc_h()
  test_check_model_elements()
  test_altloc_completion()
  test_check_model_cctbx_lenient()
  test_crystal_neighbours()
  test_check_model_dictionary_named_caps()
  test_check_model_cannot_be_capped()
  test_engine_result_not_finite()

if(__name__ == "__main__"):
  run()
  print("OK")
