from __future__ import absolute_import, division, print_function
# LIBTBX_SET_DISPATCHER_NAME qr.finalise
import sys
from iotbx.cli_parser import run_program
from mmtbx.programs import qmready

note = """\
qr.finalise now runs phenix.qmready. The former qr.finalise
options (action, calculate_charge, reduce, options.neutron,
hydrogen_atom_occupancies, append_to_end_of_model, skip_validation,
stop_if_poor_model) are gone: by default (approach=add) the total charge is
calculated and put into the output file name (<prefix>H_charge<q>.pdb). All
other arguments are
passed to phenix.qmready (for example capping=False, to stop on a truncated
residue instead of capping it); run phenix.qmready directly for its full
option list.
"""

def run(args):
  print(note)
  return run_program(program_class=qmready.Program,
                     args=list(args))

if __name__ == '__main__':
  run(sys.argv[1:])
