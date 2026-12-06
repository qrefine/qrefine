# phenix.qmready: design

Date: 2026-12-05

## Goal

Preparing a model for Q|R (qr.refine, aquaref) is done today with

    mmtbx.reduce2 qmready=True model.pdb

The qmready functionality is separated from reduce2 into its own program:

    phenix.qmready model.pdb

Agreed with the user:

1. reduce2 drops qmready completely and permanently: no parameter, no code
   path, no mention in help, comments or documentation. Capping, the total
   charge and the geometry regularization leave reduce2 with it.
2. What moves is what was added to reduce2 for qmready: the parameters
   `qmready`, `capping`, `capping_guess_for_unknowns` and the code behind
   them. Parameters added by others stay reduce2 parameters.
3. The separation is as seamless as possible for users and tests: an
   existing command converts by replacing `mmtbx.reduce2 qmready=True` with
   `phenix.qmready`. Same parameters, same output files and names, same
   results. reduce2 without qmready behaves as it does today.
4. Architecture: composition. `phenix.qmready` is a separate program that
   runs reduce2 in memory through reduce2's public interface.

## Present state

`qmready` is a boolean in `cctbx_project/mmtbx/programs/reduce2.py`. It does
three kinds of things inside `Program.run()` and `Program.validate()`:

- Steps before H placement: `add_terminal_oxt()`, `add_terminal_op3()`,
  `complete_altlocs()`, `label_water_alternates()`, the atom-completeness
  check.
- Presets for the reduce2 engine: neutron distances, water H (approach add),
  `n_terminal_charge=all_chain_starts`, nucleic-acid terminal H at all
  unlinked ends (`na_terminal_h=True` in `place_hydrogens`, `chain_ends`
  otherwise), and the `Auto` defaults of `keep_existing_H` (True),
  `reconcile_his_charges` (True), `his_conformers` (state), `capping` (True),
  `capping_guess_for_unknowns` (True), `ignore_missing_restraints` (True with
  capping).
- Steps after the optimization: `_RegularizeGeometry`, `_CheckQmreadyClashes`,
  `_HNotPlacedText`, `capping.cap_model` with `_ReorientWatersAtCaps` and
  `_CapDanglingAtoms`, `_CalculateTotalCharge`, `_ApplyTotalCharge` (the
  `_charge<N>` file names), `_WithHisChargesHint`, `_HisChargesHint`, and the
  description sections `_AltlocCompletionText`, `_WaterAltlocsText`.

Users of `mmtbx.reduce2 qmready=True`: about 35 test files in cctbx_project,
`qr.finalise` plus about 15 tests, Sorry messages and documentation in
qrefine, 5 tests in phenix_regression, one PHIL help string in phenix,
`AQuaRef.txt` in phenix_html.

## The new program

Files (cctbx_project):

- `mmtbx/programs/qmready.py`: `Program(ProgramTemplate)`.
- `mmtbx/command_line/qmready.py`: dispatcher, `phenix.qmready` (set with
  `LIBTBX_SET_DISPATCHER_NAME`) and `mmtbx.qmready`. The program lives in
  cctbx_project so that qrefine can use it without phenix.

### Parameters

- reduce2's master PHIL, included by reference (not copied), so a parameter
  added to reduce2 later is available in `phenix.qmready` without an edit.
- Its own: `capping` (bool, Auto: True, False with `approach=remove`, as today) and `capping_guess_for_unknowns`
  (bool, Auto: as capping), with the help texts they have today, reworded
  without "requires qmready=True".
- No `qmready` parameter.

Defaults that differ from reduce2's, applied by `phenix.qmready` unless the
user gave a value (the user's explicit value wins, as today):

| Parameter | reduce2 | phenix.qmready |
|---|---|---|
| `keep_existing_H` | False | True |
| `reconcile_his_charges` | False | True |
| `his_conformers` | charge | state |
| `use_neutron_distances` | False | True (always) |
| `n_terminal_charge` | residue_one | all_chain_starts (always) |
| nucleic-acid terminal H (new parameter, see below) | chain_ends | all unlinked ends (always) |
| water H with approach=add | add_h_to_water | on (always) |
| `ignore_missing_restraints` | False | True with capping |

"Always" marks what qmready forces today regardless of the parameter value;
that stays.

Validation, as today: `neutron_option` other than none is a Sorry;
`approach=place` is a Sorry; `capping=True` with `approach=remove` is a
Sorry; `capping_guess_for_unknowns=True` with `capping=False` is a Sorry;
the water_hydrogens checks keep their present outcome. Sorry texts name
`phenix.qmready` where they named `qmready=True`.

### run()

1. Before. On the input model: element X removal, shift back and the
   symmetry box are reduce2's own steps and stay there; qmready does its
   hierarchy changes (OXT, OP3, altloc completion, water alternates) and the
   atom-completeness listing (Sorry with `capping=False`), then hands reduce2
   a model in the state reduce2 expects from a file. Today these changes
   happen after reduce2's boxing (a hierarchy change without symmetry leaves
   an X-ray structure the boxing asserts against), so qmready builds a new
   model manager from the changed hierarchy (the input's crystal symmetry,
   restraint objects, info and format), which is what reduce2 would get
   from a file with those atoms. The reference comparison checks it.
2. reduce2 in memory: a `reduce2.Program` on a DataManager holding the
   prepared model, with the parameters above and `output.write_files=False`.
3. After, on the finished model reduce2 returns: the description sections
   for altloc completion and water alternates, then (not with
   `approach=remove`) rebuild with restraints, regularize, clash check, "H
   not placed" list, capping or the total charge without capping. The His
   hint is attached to the charge Sorry as today.
4. Write the model and the description file: default names
   `<input>H.pdb` / `<input>FH.pdb` with `_charge<N>` inserted for
   approach=add, description `.txt` alongside; explicit `output.filename`
   and `output.description_file_name` respected; existing files stop the run
   in `validate()` where the names are known, as today.
5. `get_results()`: `model` and `total_charge`, as today.

The code of the after-steps moves from reduce2's private methods into
`mmtbx/programs/qmready.py`. Library code stays where it is
(`mmtbx.hydrogens.capping`, `mmtbx.ligands.electrons`,
`mmtbx.model.manager.regularize_geometry`, `iotbx.pdb.altloc_completion`,
`iotbx.pdb.water_altlocs`).

## reduce2 after the separation

Removed: the parameters `qmready`, `capping`, `capping_guess_for_unknowns`;
the methods that serve only them (listed under Present state); the import of
`mmtbx.hydrogens.capping`; every mention of qmready, capping and total charge
in help texts, comments and the program description; `total_charge` from
`get_results()`.

Changed:

- `keep_existing_H`, `reconcile_his_charges`, `his_conformers` lose `Auto`
  and take the defaults `Auto` resolves to today without qmready (False,
  False, charge). No behaviour change for reduce2.
- The "H-H contacts between waters" title no longer has a qmready variant.
- Version number bumped.

Neutral additions (each meaningful to any caller, none names qmready):

- A parameter for the terminal hydroxyl H of nucleic acids, passed to
  `place_hydrogens(na_terminal_h=...)`: `chain_ends` (default, the present
  behaviour) or `all_unlinked_ends`.
- `get_results()` also returns the description text and the His-charges
  outcome of the optimizer.
- Public methods for what qmready reuses instead of copying: rebuild a model
  from a hierarchy with restraints (today `_RebuildModel`), water placement
  settings for placing water H again, and writing the model and description
  files (today inline in `run()`).

Comments in other cctbx files that refer to "reduce2 qmready"
(`capping.py`, `HisCharges.py`, `Optimizers.py`, `reduce_hydrogen.py`,
`electrons` tests) are reworded to `phenix.qmready`.

## Known differences

- Log line order: the before-steps print ahead of reduce2's "Loading Model".
- Flipkin and comparison files, if requested, describe the model before the
  geometry regularization (reduce2 writes them inside its run, before
  qmready's after-steps). Today they come after it.
- Message texts name `phenix.qmready` instead of `mmtbx.reduce2 qmready=true`.
- The description file's title "H-H contacts between waters, as placed:" is
  written without ", as placed" (it is reduce2's text, and reduce2 no longer
  knows that a regularization follows).

- With `comparison_file`, the comparison CSV is named after the output file
  name without `_charge<N>` (reduce2 writes it during its own run, before the
  charge is known).
- The flipkin files' header line names the model file without `_charge<N>`
  (`from file: <name>FH.pdb`), for the same reason.
- Flipkin and comparison files are written by reduce2 during its run, so they
  remain when a later qmready step stops with a Sorry (clash, charge).
- reduce2's own parameter checks (`model_id`, `protonation` entries,
  `water_hydrogens` values) are made when its in-memory run starts, after
  qmready's before-steps, so `--dry-run` does not reach them.
- A model with element X atoms: the "Removed ... element X" section is in
  qmready's part of the description (after reduce2's text), since qmready
  removes those atoms before its first step.

## Tests

cctbx_project:

- Before any edit, reference outputs (model and description files) of the
  present `mmtbx.reduce2 qmready=True` are saved for a set of models covering
  protein, nucleic acid, ligands, metals, altlocs, truncated residues, waters
  and His conformers. The new program must reproduce the model files
  identically and the description files up to the known differences.
- Tests purely about qmready or capping are renamed and call the new
  program: `tst_reduce2_qmready_*.py` to `tst_qmready_*.py`,
  `tst_reduce2_capping*.py` to `tst_qmready_capping*.py`; `run_tests.py`
  updated.
- Tests about reduce2 with qmready cases keep their name; the qmready cases
  call the new program.
- Assertions stay. One that has to change gets its cause found first.
- New tests, in the style of their folder: reduce2 rejects `qmready` and
  `capping`; the nucleic-acid terminal H parameter; `phenix.qmready`
  defaults, overrides and Sorrys.
- Each test runs in about a minute at most.

qrefine and phenix_regression: command strings and expected message texts
switch to `phenix.qmready`.

## Other trees

- qrefine: `qr.finalise` calls `qmready.Program`; its note, the Sorry
  messages in `api.py`, `conformers.py`, `fragment_capping.py`, comments in
  `qr.py`, `restraints.py`, the rst documentation and `CHANGES.md`.
- phenix: the `use_qrefine` help string in `refinement/__init__.params`.
- phenix_html: new reference page for `phenix.qmready`; `AQuaRef.txt`
  updated; the page index.

## Order of work and git

- cctbx_project: a new branch from master (the Mac tree is on
  `xh-mapper-exclude`, which is left alone), then a pull request.
- qrefine, phenix_regression, phenix, phenix_html: committed to master and
  held unpushed until the pull request is merged.
- Verification: affected tests on the Mac, then t96 on anaconda.
  `libtbx.clean_clutter` and unused-import removal on all new or edited
  files.
- Every commit, push and merge waits for the user's go-ahead.
