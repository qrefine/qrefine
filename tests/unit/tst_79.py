from __future__ import division
from __future__ import print_function
from __future__ import absolute_import

import os
from six.moves import cStringIO as StringIO
import mmtbx.f_model
from cctbx.xray import structure_factors
from mmtbx.hydrogens.tst_xh_mapper import pdb_str
from qrefine import api
from qrefine.tests.unit import run_fmodel, fast_args
from qrefine.tests.unit import tst_56 as t

def write_fixture():
  """
  in.pdb (the tst_xh_mapper fixture with its D replaced by H: DiSCaMB has no
  scatterer type D) and data.mtz in the current folder, which becomes the
  folder tst_56.inputs() reads them from.
  """
  lines = []
  for line in pdb_str.splitlines():
    if(line[76:78].strip() == "D"):
      line = line[:12] + line[12:16].replace("D","H") + line[16:76] + " H"
    lines.append(line)
  with open("in.pdb", "w") as fo:
    fo.write("\n".join(lines))
  run_fmodel(args=["in.pdb", "high_res=2.5", "r_free=0.05"], prefix="data")
  t._root[0] = os.getcwd()

def taam_fmodel(o, f_obs=None):
  """
  fmodel of the model o.model (nuclear H) with TAAM structure factors and
  the reflections of o.fmodel; f_obs: their amplitudes, o.fmodel's if None.
  """
  sfg_params = mmtbx.f_model.sf_and_grads_accuracy_master_params.extract()
  sfg_params.algorithm = "taam"
  if(f_obs is None): f_obs = o.fmodel.f_obs()
  return mmtbx.f_model.manager(
    f_obs                        = f_obs,
    r_free_flags                 = o.fmodel.r_free_flags(),
    xray_structure               = o.model.get_xray_structure(),
    sf_and_grads_accuracy_params = sfg_params)

def run(prefix = "qrefine_"+os.path.basename(__file__).replace(".py","")):
  """
  api.refine with an fmodel that calculates structure factors with TAAM
  (X-ray scattering table): TAAM takes nuclear positions of H, so the X-H
  mapper is not used (H are not moved to X-ray X-H lengths for fmodel), and
  the sites returned are the nuclear ones. The data are TAAM structure
  factors of the model with nuclear H: R-work is zero at the start only if
  fmodel gets the nuclear H.
  Skipped if DiSCaMB is not available.
  """
  if(not structure_factors.pydiscamb_is_installed):
    print("%s skipped: DiSCaMB is not available"%prefix)
    return
  os.makedirs(prefix, exist_ok=True)
  os.chdir(prefix)
  write_fixture()
  o = t.objects_like_cli(t.inputs() + fast_args + t.cctbx_args)
  assert o.model.get_scattering_table() == "n_gaussian"
  f_obs = abs(taam_fmodel(o = o).f_calc()).set_observation_type(
    o.fmodel.f_obs())
  fmodel = taam_fmodel(o = o, f_obs = f_obs)
  fmodel.set_target_name(
    target_name = api.resolve_target_name(o.params, fmodel))
  log = StringIO()
  r = api.refine(o.model, o.params, fmodel=fmodel, working_folder=None,
    log=log)
  log = log.getvalue()
  assert log.count("X-H mapper: not used (TAAM structure factors") == 1
  assert log.count("X-H mapper: active") == 0
  assert r.sites_cart.rms_difference(r.sites_cart_nuclear) == 0
  # the first statistics line: before anything moved
  lines = [l for l in log.splitlines() if l.strip().startswith("Rw:")]
  assert len(lines) > 0, log
  r_work_start = float(lines[0].split("Rw:")[1].split()[0])
  assert r_work_start < 1.e-4, lines[0]

if(__name__ == "__main__"):
  run()
  print("OK")
