from __future__ import division
from __future__ import print_function
from __future__ import absolute_import

import os
import iotbx.pdb
from scitbx import matrix
from libtbx.test_utils import approx_equal
from mmtbx.hydrogens.tst_xh_mapper import pdb_str
from qrefine.tests.unit import run_qrefine_in, run_fmodel, fast_args

common_args = ["in.pdb", "data.mtz", "restraints=cctbx", "expansion=False",
  "clustering=False"] + fast_args

# The water H1 of the fixture is put at this distance from its O
d_shared = 1.25
selection = "'refine.xh_mapper_exclude=\"resname HOH and name H1\"'"
key = "X-H mapper: 1 H exempt (refine.xh_mapper_exclude)"

def water(hierarchy):
  """{atom name: xyz} of the water."""
  return dict((a.name.strip(), matrix.col(a.xyz))
    for a in hierarchy.atoms() if a.parent().resname == "HOH")

def write_input(file_name):
  """
  The tst_xh_mapper fixture in a 25 A box with the water H1 moved along its
  bond to d_shared from O.
  """
  cryst1 = "CRYST1   50.000   50.000   50.000  90.00  90.00  90.00 P 1"
  assert pdb_str.count(cryst1) == 1
  pdb_inp = iotbx.pdb.input(source_info=None, lines=pdb_str.replace(cryst1,
    "CRYST1   25.000   25.000   25.000  90.00  90.00  90.00 P 1"))
  h = pdb_inp.construct_hierarchy(sort_atoms=False)
  w = water(h)
  xyz = w["O"] + (w["H1"] - w["O"]).normalize() * d_shared
  for a in h.atoms():
    if(a.parent().resname == "HOH" and a.name.strip() == "H1"):
      a.set_xyz(tuple(xyz))
  with open(file_name, "w") as fo:
    fo.write(h.as_pdb_string(crystal_symmetry=pdb_inp.crystal_symmetry()))

def test_default_maps_all():
  """Without the selection every H is mapped: H1 is written at the X-ray
  O-H length, not where it was put."""
  r = run_qrefine_in(common_args, "in", folder="default")
  assert "X-H mapper: active" in r.std_out_text
  assert "H exempt" not in r.std_out_text
  w = water(r.model.get_hierarchy())
  assert abs(w["H1"] - w["O"]) < 0.9, abs(w["H1"] - w["O"])

def test_exempt():
  """
  With the selection H1 enters refinement at its input distance from O (the
  log line), all other H are mapped, and H1 is written as refined: the
  default output and the nuclear one (write_nuclear_h_positions=True) have
  the same H1 and different H2.
  """
  out = run_qrefine_in(common_args + [selection], "in", folder="exempt")
  nuc = run_qrefine_in(common_args + [selection,
    "write_nuclear_h_positions=True"], "in", folder="exempt_nuclear")
  for r in [out, nuc]:
    lines = r.std_out_text.splitlines()
    i = [k for k, l in enumerate(lines) if l.startswith(key)]
    assert len(i) == 1, r.std_out_text
    line = lines[i[0] + 1]
    assert line.count("HOH") == 2 and "H1" in line, line
    assert approx_equal(float(line.split(":")[-1].split()[0]), d_shared,
      2.e-3)
  n_h = [l for l in out.std_out_text.splitlines()
    if l.startswith("X-H mapper: active")]
  n_h_all = len([e for e in
    out.model.get_hierarchy().atoms().extract_element()
    if e.strip() in ["H", "D"]])
  assert len(n_h) == 1 and int(n_h[0].split()[3]) == n_h_all - 1, n_h
  w_out, w_nuc = water(out.model.get_hierarchy()), water(
    nuc.model.get_hierarchy())
  assert abs(w_out["H1"] - w_nuc["H1"]) < 1.e-6
  assert abs(w_out["H2"] - w_nuc["H2"]) > 0.05
  assert abs(w_out["O"] - w_nuc["O"]) < 1.e-6

def test_no_mapped_h_selected():
  """A selection without a mapped H stops with a Sorry."""
  r = run_qrefine_in(common_args + ["'refine.xh_mapper_exclude=\"name CA\"'"],
    "in", folder="sorry", sorry_expected=True)
  assert "selects no H that the X-H mapper maps" in r.std_out_text

def test_neutron():
  """Neutron table: nothing is mapped, the selection has no effect."""
  r = run_qrefine_in(common_args + [selection, "scattering_table=neutron"],
    "in", folder="neutron")
  assert "X-H mapper: identity (neutron scattering table)" in r.std_out_text
  assert "H exempt" not in r.std_out_text

def run(prefix = "qrefine_"+os.path.basename(__file__).replace(".py","")):
  """
  refine.xh_mapper_exclude: the selected H are exempt from the X-H mapper
  (not moved at the start, written as refined), the others are mapped.
  """
  os.makedirs(prefix, exist_ok=True)
  os.chdir(prefix)
  write_input("in.pdb")
  run_fmodel(args=["in.pdb", "high_res=1.5"], prefix="data")
  test_default_maps_all()
  test_exempt()
  test_no_mapped_h_selected()
  test_neutron()

if(__name__ == "__main__"):
  run()
  print("OK")
