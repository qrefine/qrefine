from __future__ import absolute_import, division, print_function
import os, re
from qrefine.tests.unit import run_qrefine_in
from qrefine.tests.unit import run_tests
from qrefine.tests.unit.run_tests import qr_unit_tests_data

# The refinement cycles stop when R-free no longer improves, and the model
# with the lowest R-free is the result (refine.stop_on_r_free).

def args(model="m00_poor.pdb"):
  """Helix example: data computed from the good model (written into the
  current folder), the poor model refined."""
  return [
    os.path.abspath("m00_good.mtz"),
    os.path.join(qr_unit_tests_data, model),
    "restraints=cctbx", "clustering=False",
    "number_of_weight_search_cycles=1", "max_iterations_weight=5",
    "max_iterations_refine=5", "number_of_refine_cycles=3"]

def parse(text):
  """(R-free at refinement start, [R-free of the cycles], final R-free)."""
  start, final, cycles, inside = None, None, [], False
  for l in text.splitlines():
    if(l.startswith("Best Rwork, Rfree (at refinement start):")):
      start = float(l.split()[-1])
    if(l.startswith("Best Rwork, Rfree (after refinement):")):
      final = float(l.split()[-1])
    if(l.startswith("Refinement:")): inside = True
    if(l.startswith("At refinement end:")): inside = False
    m = re.match(r"^\d+: Rw: [\d.]+ Rf: ([\d.]+)", l)
    if(inside and m is not None): cycles.append(float(m.group(1)))
  assert None not in [start, final]
  return start, cycles, final

def exercise_stop():
  """r_tolerance=1: no cycle can lower R-free by more than that, so the
  first cycle is the last and the result is the lower of the two R-free
  (refinement start, cycle 0)."""
  r = run_qrefine_in(folder="run_stop", prefix="s",
    args=args()+["r_tolerance=1"])
  start, cycles, final = parse(r.std_out_text)
  assert len(cycles) == 1, cycles
  assert "R-free did not improve" in r.std_out_text
  assert abs(final - min(start, cycles[0])) < 2.e-4, (start, cycles, final)

def exercise_earlier_model_kept():
  """A refinement cycle that spoils the model (here every atom is moved by
  0.3 A in place of the minimization): the cycles stop and the result is the
  model the cycle started from, with its R factors."""
  from scitbx.array_family import flex
  from libtbx import group_args
  from libtbx.utils import null_out
  from libtbx.test_utils import approx_equal
  from qrefine import api, driver
  from qrefine.tests.unit import tst_56 as t
  starts = []
  run_minimize = driver.run_minimize
  def spoil(calculator, params, mode=None):
    if(mode != "refine"): return run_minimize(calculator, params, mode)
    sites = calculator.sites_cart_nuclear.deep_copy()
    starts.append(sites)
    shifts = flex.vec3_double(
      [(0.3, 0, 0) if i%2 == 0 else (0, -0.3, 0) for i in range(len(sites))])
    calculator.set_sites(sites + shifts)
    return group_args(minimized = None, stop_reason = "cap")
  with t.in_folder("kept"):
    t.setup_fixture()
    o = t.objects_like_cli(t.inputs() + t.cctbx_args + [
      "number_of_weight_search_cycles=1", "max_iterations_weight=5",
      "number_of_refine_cycles=3", "max_bond_rmsd=10"])
    assert o.params.refine.stop_on_r_free
    driver.run_minimize = spoil
    try:
      r = api.refine(o.model, o.params, fmodel=o.fmodel, working_folder="ase",
        log=null_out())
    finally:
      driver.run_minimize = run_minimize
  assert r.n_cycles == 1 and len(starts) == 1, (r.n_cycles, len(starts))
  assert approx_equal(r.sites_cart_nuclear, starts[0], 1.e-6)
  q = r.fmodel
  assert approx_equal(q.xray_structure.sites_cart(), r.sites_cart, 1.e-6)
  assert approx_equal(q.r_free(), r.r_free, 1.e-9)

def exercise_no_stop():
  """stop_on_r_free=False: all cycles run, the last one is the result."""
  r = run_qrefine_in(folder="run_no_stop", prefix="n",
    args=args()+["r_tolerance=1", "stop_on_r_free=False"])
  start, cycles, final = parse(r.std_out_text)
  assert len(cycles) == 3, cycles
  assert "R-free did not improve" not in r.std_out_text
  assert abs(final - cycles[-1]) < 2.e-4, (cycles, final)

def run(prefix="qrefine_"+os.path.basename(__file__).replace(".py", "")):
  os.makedirs(prefix, exist_ok=True)
  os.chdir(prefix)
  run_tests.setup_helix_example()
  exercise_stop()
  exercise_earlier_model_kept()
  exercise_no_stop()
  print("OK")

if(__name__ == "__main__"):
  run()
