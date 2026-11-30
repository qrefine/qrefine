from __future__ import division
from __future__ import absolute_import

import os
import ase.units as ase_units
from libtbx.utils import Sorry
from .charges import charges_class
from scitbx.array_family import flex
from .plugin.ase.mopac_qr import Mopac
from .plugin.ase.pyscf_qr import Pyscf
from .plugin.ase.terachem_qr import TeraChem
from .plugin.ase.turbomole_qr import Turbomole
from .plugin.ase.orca_qr import Orca
from .plugin.ase.gaussian_qr import Gaussian
from .plugin.ase.xtb_qr import GFNxTB
from .plugin.ase.server_qr import RestAPICalculator
from .plugin.tools import qr_tools
from libtbx import group_args
from qrefine.super_cell import expand
from qrefine import fragment_capping
from qrefine.utils.hierarchy_utils import model_from_hierarchy, \
  peptide_closures
from qrefine.utils.hierarchy_utils import write_hierarchy

def scratch_file_name(working_folder):
  """The scratch model file in working_folder; None without a folder."""
  if(working_folder is None): return None
  return os.path.join(working_folder, "tmp_ase.pdb")

class restraints(object):
  """
  Create CCTBX or QM restraints manager. working_folder None: the managers
  write no file.
  """
  def __init__(self, params, model, working_folder="ase"):
    self.params = params
    self.working_folder = working_folder
    # a copy for from_expansion, which moves its atoms
    self.model = None
    if(params.expansion): self.model = model.deep_copy()
    self.cif_objects      = model.get_restraint_objects()
    self.pdb_hierarchy    = model.get_hierarchy()
    self.crystal_symmetry = model.crystal_symmetry()
    self.restraints_manager = None
    self.update(
      pdb_hierarchy    = model.get_hierarchy(),
      crystal_symmetry = model.crystal_symmetry())

  def source_of_restraints_qm(self):
    return self.params.restraints == "qm"

  def update(self, pdb_hierarchy, crystal_symmetry, charge=None, bonds=None):
    # charge: the total charge of pdb_hierarchy when the caller knows it (a
    # capped expansion); quantum.charge set by the user wins. bonds: extra
    # bonds of the cctbx restraints (model_from_hierarchy), the peptide
    # closures between the chains of a super sphere.
    #
    if self.restraints_manager is not None:
      if(not self.source_of_restraints_qm()):
        size = self.restraints_manager.geometry_restraints_manager.geometry.\
          sites_cart_used_for_pair_proxies().size()
      else:
        size = self.restraints_manager.system_size
        assert self.restraints_manager.pdb_hierarchy.atoms().size() == size
    #
    # IMPORTANT! This assumes expansion remains constant in terms of atom
    #            content (not atoms added/removed during minimization).
    #            Therefore, we do not need to re-created restraints.
    #
    if(self.restraints_manager is None or pdb_hierarchy.atoms().size()!=size):
      # This is called in expansion
      if(not self.source_of_restraints_qm()):
        model = model_from_hierarchy(
          pdb_hierarchy    = pdb_hierarchy,
          crystal_symmetry = crystal_symmetry,
          cif_objects      = self.cif_objects,
          bonds            = bonds)
        self.restraints_manager = from_cctbx(
          restraints_manager = model.get_restraints_manager(),
          file_name          = scratch_file_name(self.working_folder))
      else:
        assert self.source_of_restraints_qm()
        self.restraints_manager = from_qm(
          cif_objects      = self.cif_objects,
          method           = self.params.quantum.method,
          basis            = self.params.quantum.basis,
          pdb_hierarchy    = pdb_hierarchy,
          charge           = self.params.quantum.charge if
            self.params.quantum.charge is not None else charge,
          qm_engine_name   = self.params.quantum.engine_name,
          qm_addon         = self.params.quantum.qm_addon,
          qm_addon_method  = self.params.quantum.qm_addon_method,
          memory           = self.params.quantum.memory,
          nproc            = self.params.quantum.nproc,
          url              = self.params.quantum.server_url,
          crystal_symmetry = crystal_symmetry,
          clustering       = self.params.cluster.clustering,
          file_name        = scratch_file_name(self.working_folder))
    return self.restraints_manager

class from_expansion(object):
  def __init__(self, params, restraints_source):
    self.model               = restraints_source.model
    self.restraints_manager  = restraints_source.restraints_manager
    self.restraints_source   = restraints_source
    self.params              = params
    self.size                = self.model.get_hierarchy().atoms().size()
    #
    self.model.get_hierarchy().atoms().reset_i_seq() # XXX May be unnecessary
    #
    self.expansion = expand(
      pdb_hierarchy        = self.model.get_hierarchy().deep_copy(),
      crystal_symmetry     = self.model.crystal_symmetry(),
      select_within_radius = self.params.cluster.select_within_radius)
    if restraints_source.source_of_restraints_qm():
      # Cap the super sphere (cut out of the super cell) as reduce2
      # capping=True would, one H per cut bond; the master is complete
      # (reduce2 qmready=True) and gets no caps. The capper re-places the
      # caps on every geometry update (_update).
      self.capper = fragment_capping.capper(
        parent_hierarchy = self.expansion.SCM.super_cell_hierarchy,
        selection        = self.expansion.SCM.keep_selection,
        crystal_symmetry = self.expansion.cs_box,
        cif_objects      = restraints_source.cif_objects)
      assert self.capper.fragment_hierarchy.is_similar_hierarchy(
        self.expansion.ph_super_sphere)
      r = self.capper.cap(
        sites_cart = self.expansion.ph_super_sphere.atoms().extract_xyz())
      self.pdb_hierarchy_super_completed = r.pdb_hierarchy
      # Selection of master copy: the first self.size fragment atoms
      self.selection = flex.bool(r.pdb_hierarchy.atoms().size(),
        r.fragment_selection.iselection()[:self.size])
      # ASSERT MASTER IS UNTOUCHED
      assert self.pdb_hierarchy_super_completed.select(
        self.selection).is_similar_hierarchy(self.model.get_hierarchy())
    else:
      self.capper = None
      self.pdb_hierarchy_super_completed = \
        self.expansion.ph_super_sphere.deep_copy()
      # Selection of master copy
      self.selection = flex.bool(
        self.pdb_hierarchy_super_completed.atoms().size(),
        flex.size_t(range(self.size)))
    #
    self.model.get_hierarchy().atoms().reset_i_seq()
    self.expansion.ph_super_sphere.atoms().reset_i_seq()
    self.pdb_hierarchy_super_completed.atoms().reset_i_seq()

    self.restraints_manager = self.restraints_source.update(
        pdb_hierarchy    = self.pdb_hierarchy_super_completed,
        crystal_symmetry = self.expansion.cs_box,
        charge           = self.capper.charge if self.capper else None,
        bonds            = peptide_closures(
          self.pdb_hierarchy_super_completed))

  def target_and_gradients(self, sites_cart):
    self._update(sites_cart = sites_cart)
    energy, gradients = self.restraints_manager.target_and_gradients(
        sites_cart = self.pdb_hierarchy_super_completed.atoms().extract_xyz())
    gradients = gradients.select(self.selection)
    # The energy of the master copy alone is undefined (the super sphere
    # energy includes the symmetry copies and caps).
    return 0, gradients

  def energies_sites(self, sites_cart, compute_gradients=True):
    tg = self.target_and_gradients(sites_cart=sites_cart)
    return group_args(
      target    = tg[0],
      gradients = tg[1])

  def _update(self, sites_cart):
    # Update coordinates in main hierarchy
    self.model.get_hierarchy().atoms().set_xyz(sites_cart)
    # Propagate the update into expanded hierarchy
    self.expansion.update(
      sites_cart = self.model.get_hierarchy().atoms().extract_xyz())
    xyz = self.expansion.ph_super_sphere.atoms().extract_xyz()
    if self.capper is not None:
      # re-place the caps on the new geometry (same atoms every time)
      xyz = self.capper.cap(sites_cart=xyz).pdb_hierarchy.atoms().extract_xyz()
    assert xyz.size() == self.pdb_hierarchy_super_completed.atoms().size()
    self.pdb_hierarchy_super_completed.atoms().set_xyz(xyz)

#-------------------------------------------------------------------------------

def get_cctbx_gradients(ph, cs):
  model = model_from_hierarchy(
    pdb_hierarchy    = ph,
    crystal_symmetry = cs,
    cif_objects      = None)
  rm = model.get_restraints_manager()
  gradients = rm.energies_sites(
    sites_cart=ph.atoms().extract_xyz(), compute_gradients=True).gradients
  return group_args(model = model, gradients = gradients)

#-------------------------------------------------------------------------------

class from_cctbx(object):
  """
  cctbx restraints. file_name: the scratch model name of the working folder
  (restraints.scratch_file_name); the cctbx route never writes it (the
  clustering writes expansion.pdb once, for inspection); None: no folder.
  """
  def __init__(self, restraints_manager, fragment_extracts=None,
              file_name=None):
    self.geometry_restraints_manager = restraints_manager
    self.file_name = file_name
    self.fragment_extracts = fragment_extracts
    self.total_time = 0
    self.number_of_target_and_gradients_calls = 0
    # Selected restraints of the fragments (clustering), by fragment index,
    # kept while the fragment selections are the list _grm_cache_selections
    # (a re-clustering makes new selection lists).
    self._grm_cache = {}
    self._grm_cache_selections = None

  def __call__(self, selection_and_sites_cart):
    return self.target_and_gradients(
      sites_cart = selection_and_sites_cart[1],
      selection  = selection_and_sites_cart[0],
      index      = selection_and_sites_cart[2])

  def select(self, selection):
    grm = self.geometry_restraints_manager.select(selection = selection)
    return from_cctbx(restraints_manager = grm, file_name = self.file_name)

  def energies_sites(self, sites_cart, compute_gradients=True):
    tg = self.target_and_gradients(sites_cart=sites_cart)
    return group_args(
      target    = tg[0],
      gradients = tg[1])

  def _fragment_grm(self, index):
    """
    The restraints manager of fragment index, selected once from the super
    sphere's (atoms do not change between evaluations; its pair proxies are
    kept and updated as in any refinement).
    """
    selections = self.fragment_extracts.fragment_super_selections
    if(selections is not self._grm_cache_selections):
      self._grm_cache = {}
      self._grm_cache_selections = selections
    grm = self._grm_cache.get(index)
    if(grm is None):
      grm = self.fragment_extracts.super_sphere_geometry_restraints_manager.\
        select(selections[index])
      self._grm_cache[index] = grm
    return grm

  def target_and_gradients(self, sites_cart, selection=None, index=None):

    if(selection is not None): ### clustering
      # Restraints of the fragment cut out of the super sphere (bonds to
      # atoms outside the fragment are dropped); the fragment's master atoms
      # come first (the super sphere starts with the master copy).
      super_selection = self.fragment_extracts.fragment_super_selections[index]
      es = self._fragment_grm(index).energies_sites(
        sites_cart=sites_cart.select(super_selection), compute_gradients=True)
      es.gradients = es.gradients[:selection.count(True)]
    else:
      es = self.geometry_restraints_manager.energies_sites(
        sites_cart=sites_cart, compute_gradients=True)
    return es.target, es.gradients

def _check_engine_result(engine, ph, charge, engine_name):
  """
  Sorry if the engine returned an energy or forces that are not finite
  numbers (NaN from a machine-learned potential on a geometry or charge far
  from what it was trained on, for example), naming the size and charge of
  the QM system and its closest pair of atoms; anything else downstream
  (weights, structure factors) would fail on them with an unrelated message.
  ph: the hierarchy of the QM system (caps included).
  """
  import numpy
  ok = (numpy.isfinite(engine.energy_free) and
        numpy.all(numpy.isfinite(numpy.asarray(engine.forces))))
  if(ok): return
  atoms = ph.atoms()
  sites = atoms.extract_xyz()
  closest = None
  if(sites.size() > 1):
    from scipy.spatial import cKDTree
    xyz = sites.as_numpy_array()
    d, j = cKDTree(xyz).query(xyz, k=2)
    i = int(numpy.argmin(d[:,1]))
    closest = (atoms[i].id_str(), atoms[int(j[i,1])].id_str(), d[i,1])
  n_bad = int(numpy.count_nonzero(~numpy.isfinite(numpy.asarray(
    engine.forces)).all(axis=1)))
  msg = ("QM engine '%s' returned an energy or forces that are not finite "
    "numbers (energy %s, %d of %d atoms without finite forces) for a QM "
    "system of %d atoms with total charge %s." % (engine_name,
    str(engine.energy_free), n_bad, atoms.size(), atoms.size(), str(charge)))
  if(closest is not None):
    msg += " Closest pair of atoms: %s - %s, %.2f A." % closest
  msg += (" Usual causes: overlapping or badly clashing atoms, a wrong total "
    "charge, or chemistry outside the engine's range.")
  raise Sorry(msg)

class from_qm(object):
  """
  QM restraints. file_name: the scratch model written before each
  evaluation without clustering (its name without extension is the
  engine's label); None: no file is written and the engine gets the label
  "qrefine" (only engines that run in this process may get None).
  """
  def __init__(self,
      fragment_extracts          = None,
      pdb_hierarchy              = None,
      charge                     = None,
      qm_engine_name             = None,
      qm_addon                   = None,
      qm_addon_method            = None,
      file_name                  = None,
      crystal_symmetry           = None,
      clustering                 = False,
      cif_objects                = None,
      # change to quantum phil scope !!!!
      method                     = 'rhf',
      basis                      = "sto-3g",
      memory                     = None,
      nproc                      = 1,
      url                        = None
  ):
    self.fragment_extracts  = fragment_extracts
    self.method = method
    self.basis = basis
    self.memory = memory
    self.nproc = nproc
    self.qm_addon = qm_addon
    self.qm_addon_method = qm_addon_method
    self.url = url

    self.crystal_symmetry = crystal_symmetry
    self.pdb_hierarchy = pdb_hierarchy
    self.qm_engine_name = qm_engine_name
    self.file_name = file_name
    self.working_folder = None
    if(self.file_name is not None):
      self.working_folder = os.path.split(self.file_name)[0]+ "/"
      os.makedirs(self.working_folder, exist_ok=True)
    if(charge is None and clustering is False):
      charge_service = charges_class(
        pdb_hierarchy = self.pdb_hierarchy.deep_copy(), # XXX Something bad happens otherwise!
        crystal_symmetry = crystal_symmetry,
        cif_objects = cif_objects)
      self.charge = charge_service.get_total_charge()
    else: self.charge = charge
    self.clustering = clustering
    self.qm_engine = self.create_qm_engine()
    self.system_size = self.pdb_hierarchy.atoms_size()

  def create_qm_engine(self):
    if(self.qm_engine_name == "turbomole"):
      calculator = Turbomole()
    elif(self.qm_engine_name == "terachem"):
      ### if TeraChem has problem reading pdb file, update TeraChem version.
      calculator = TeraChem(gpus="4",
                            basis=self.basis,
                            dftd="no",
                            watcheindiis="yes",
                            scf="diis+a")
    elif(self.qm_engine_name == "mopac"):
      calculator = Mopac()
    elif(self.qm_engine_name == "pyscf"):
      calculator = Pyscf()
    elif(self.qm_engine_name == "orca"):
      calculator = Orca()
    elif(self.qm_engine_name == "gaussian"):
      calculator = Gaussian()
    elif(self.qm_engine_name == "torchani"):
      from .plugin.ase.torchani_qr import TorchAni
      calculator = TorchAni()
    elif(self.qm_engine_name == "aimnet2-old"):
      from .plugin.ase.aimnet2_qr_old import AIMNet2CalculatorOLD
      calculator = AIMNet2CalculatorOLD()
    elif(self.qm_engine_name == "aimnet2"):
      from .plugin.ase.aimnet2_qr import AIMNet2Calculator
      model = 'aimnet2-qr' if self.method == 'rhf' else self.method  # replace class default method
      calculator = AIMNet2Calculator(model)
    elif(self.qm_engine_name == "xtb"):
      calculator = GFNxTB()
    elif(self.qm_engine_name == "server"):
      calculator = RestAPICalculator(url=self.url)
    elif(self.qm_engine_name == "fairchem"):
      from .plugin.ase.fairchem import FAIRChemCalculator2
      calculator = FAIRChemCalculator2()
    else:
      raise Sorry("qm_calculator needs to be specified.")
    #
    # set to appropriate values
    #
    # aimnet2-qr plugin doesnt use these, however set_charge exists in the AIMNET2
    #  base calculator but expects an Atom object (it tries to update tensors)
    # set_charge is done inside our AIMNet2Calculator
    # This is needed for the offical https://github.com/isayevlab/AIMNet2 not Romans version
    if not self.qm_engine_name == "aimnet2":
      for attr in ['charge',
                   'basis',
                   'method',
                   'memory',
                   'nproc',
                   ]:
        value = getattr(self, attr, None)
        func = getattr(calculator, 'set_%s' % attr, None)
        if func is not None and value is not None:
          func(value)
    return calculator

  def __call__(self,fragment_selection_and_sites_cart):
    return self.target_and_gradients(
      sites_cart = fragment_selection_and_sites_cart[1],
      selection  = fragment_selection_and_sites_cart[0],
      index      = fragment_selection_and_sites_cart[2])

  def energies_sites(self, sites_cart, compute_gradients=True):
    tg = self.target_and_gradients(sites_cart=sites_cart)
    return group_args(
      target    = tg[0],
      gradients = tg[1])

  def target_and_gradients(self,sites_cart, selection=None, index=None):
    if(self.clustering):
      from .fragment import get_qm_file_name_and_pdb_hierarchy
      from .fragment import charge
      from .fragment import write_mm_charge_file
      #
      qm_pdb_file, ph, fragment_selection = get_qm_file_name_and_pdb_hierarchy(
                          fragment_extracts=self.fragment_extracts,
                          index=index)
      #
      qm_charge = charge(fragment_extracts=self.fragment_extracts,
                                      index=index)
      charge_file =  write_mm_charge_file(fragment_extracts=self.fragment_extracts,
                                      index=index)
    else:
      self.pdb_hierarchy.atoms().set_xyz(sites_cart)
      qm_pdb_file = None
      if(self.file_name is not None):
        # .cif instead of .pdb when the identifiers do not fit PDB format
        qm_pdb_file = write_hierarchy(self.pdb_hierarchy, self.file_name)
      ph = self.pdb_hierarchy## return pdb_hierarchy
      qm_charge = self.charge
      charge_file = None
      selection = flex.bool(self.system_size, True)
      fragment_selection = selection
    atoms = ase_atoms_from_pdb_hierarchy(ph, self.crystal_symmetry, self.qm_engine_name)
    unit_convert = ase_units.mol/ase_units.kcal # ~ 23.06
    if(qm_pdb_file is None):
      label = "qrefine" # no folder: the in-process engines ignore it
    else:
      label = os.path.splitext(qm_pdb_file)[0]
    self.qm_engine.set_label(label)
    cwd = os.getcwd()
    self.qm_engine.run_qr(atoms,
                          charge       = qm_charge,
                          pointcharges = charge_file,
                          coordinates  = label+".xyz",
                          define_str   = '', # for Turbomole
      )
    os.chdir(cwd)
    _check_engine_result(engine = self.qm_engine, ph = ph, charge = qm_charge,
      engine_name = self.qm_engine_name)
    if self.qm_addon is not None:
      tool_e,tool_g= qr_tools.qm_toolbox(atoms,
                              charge=qm_charge,
                              pointcharges=charge_file,
                              label=label,
                              addon=self.qm_addon,addon_method=self.qm_addon_method)
      energy = (self.qm_engine.energy_free+tool_e)*unit_convert
      ase_gradients = (tool_g-self.qm_engine.forces)*unit_convert
    else:
      energy = self.qm_engine.energy_free*unit_convert
      ase_gradients = (-1.0) * self.qm_engine.forces*unit_convert
    # drop the capping H (fragment_selection), then the buffer atoms from
    # symmetry copies: the fragment's master atoms come first (the super
    # sphere starts with the master copy) and selection counts them
    gradients = flex.vec3_double(ase_gradients).select(fragment_selection)
    gradients = gradients[:selection.count(True)]
    return energy, gradients

from ase import Atoms
def ase_atoms_from_pdb_hierarchy(ph, crystal_symmetry, qm_engine_name):

  def read_pdb_hierarchy(pdb_hierarchy):
    positions = []
    symbols = []
    for chain in pdb_hierarchy.chains():
      for residue_group in chain.residue_groups():
        for atom in residue_group.atoms():
          element = atom.element.strip()
          if (len(element) == 2):
            element = element[0] + element[1].lower()
          symbols.append(element)
          positions.append(list(atom.xyz))
    return symbols, positions
  symbols, positions = read_pdb_hierarchy(ph)
  if(qm_engine_name == "torchani"):
    unit_cell = crystal_symmetry.unit_cell().parameters()
    return Atoms(symbols=symbols, positions=positions, pbc=True, cell=unit_cell)
  else:
    #
    # XXX Ugly work-around to by-pass inability of ASE to handle D atoms.
    #
    symbols = ["H" if symbol=="D" else symbol for symbol in symbols]
    return Atoms(symbols=symbols, positions=positions)
