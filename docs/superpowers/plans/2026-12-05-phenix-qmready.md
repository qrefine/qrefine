# phenix.qmready Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Move the qmready functionality out of `mmtbx.reduce2` into a separate program, `phenix.qmready`, leaving no trace of it in reduce2.

**Architecture:** `mmtbx/programs/qmready.py` is a new program that does its own steps before H placement, runs `reduce2.Program` in memory through reduce2's public interface, then does its own steps after (regularization, clash check, capping, total charge, output). reduce2 gets a few neutral additions first, the new program is built and proven identical to the old path while both exist, the tests are moved over, and only then is qmready stripped from reduce2.

**Tech Stack:** Python, cctbx/mmtbx (`ProgramTemplate`, PHIL, `iotbx.cli_parser.run_program`), libtbx test style (plain `run()` scripts with asserts, registered in `run_tests.py`).

**Spec:** `qrefine/docs/superpowers/specs/2026-12-05-phenix-qmready-design.md`

Paths below are relative to `/Users/pafonine/Desktop/all/phenix/modules`.

## Global Constraints

- reduce2 ends with no `qmready`, `capping`, `capping_guess_for_unknowns` parameters and no mention of qmready, capping or total charge in code, help, comments or description.
- Parameters added to reduce2 by others stay reduce2 parameters; `phenix.qmready` takes reduce2's PHIL by reference, never a copy.
- A command converts by replacing `mmtbx.reduce2 qmready=True` with `phenix.qmready`: same parameters, same output file names (`<input>H_charge<N>.pdb`, `.txt` alongside), same model files byte for byte.
- reduce2 without qmready behaves as today.
- Test assertions are not loosened. An assertion that must change gets its cause found first and reported.
- Each test runs in about a minute at most (1.5 minutes absolute maximum). New tests follow the style of their folder.
- `libtbx.clean_clutter` and unused-import removal on every new or edited file.
- No commit, push or merge without the user's go-ahead. "Commit point" steps below mean: stop, show `git status` and `git diff --stat`, ask. No Co-Authored-By or tool-attribution lines.
- cctbx_project: branch `qmready-program` from master, pull request. qrefine, phenix_regression, phenix, phenix_html: master, held unpushed until the pull request is merged.
- Before the first commit in each repository read its `AGENTS.md` and `CONTRIBUTING.md` and follow them.
- No `rm -rf`; scratch work goes into a fresh `/Users/pafonine/Desktop/all/phenix/rt_qmready/run_$(date +%s)`.

## Review Focus

Inputs the spec implies and that are most likely to break at the seam between the two programs. Each has a test in the task named.

1. A model without CRYST1 (cryo-EM): qmready changes the hierarchy before reduce2 boxes the model; the run must finish and write no CRYST1 (Task 3, `test_no_symmetry`).
2. An explicit `output.filename` / `output.description_file_name`, and existing output files without `overwrite=True`: names respected, no `_charge` inserted, Sorry before the run (Task 3, `test_output_names`).
3. A user restraint CIF for a ligand: it must reach the rebuilt model used for regularization, capping and charge (Task 3, `test_user_restraints`).
4. Input with D atoms and the default `keep_existing_H=True`: reduce2 normalizes D to H; qmready's after-steps must see the normalized model (Task 3, `test_d_input`).
5. `approach=optimize` and `approach=remove`: optimize runs the after-steps without the charge in the file name; remove runs only the before-steps (Task 3, `test_approaches`).

---

### Task 1: Workspace, branch and reference outputs

**Files:**
- Create: `/Users/pafonine/Desktop/all/phenix/rt_qmready/reference.py` (not in any repository)

- [ ] **Step 1: Branch.** In `cctbx_project`: confirm `git status` is clean on `xh-mapper-exclude`, `git fetch origin`, `git checkout -b qmready-program origin/master`. Confirm qrefine, phenix_regression, phenix, phenix_html are on master and clean. Read `AGENTS.md` / `CONTRIBUTING.md` of all five trees.

- [ ] **Step 2: Baseline.** Run the affected cctbx tests on the untouched branch and record pass/fail and times in `rt_qmready/baseline.txt`: every `mmtbx/regression/tst_reduce2_*.py`, `mmtbx/hydrogens/tst_capping*.py`, `mmtbx/hydrogens/tst_xh_mapper.py`, `mmtbx/ligands/tst_electrons_*.py`. Failures here are pre-existing; list them for the user.

- [ ] **Step 3: Write `reference.py`.** `reference.py write <dir>` runs the present `mmtbx.reduce2 qmready=True overwrite=True` (in process, `run_program(reduce2.Program, ...)`) on each model below, each in its own sub-folder, and stores the output model file, the description file, the total charge and, for a Sorry, its text. Models: from `qrefine/tests/unit/data_files`: `1yjp.pdb`, `2lvr.pdb`, `2olx.pdb`, `altlocs.pdb`, `altlocs2.pdb`, `h_altconf.pdb`, `helix.pdb`, `p212121.pdb`, `tst_22.pdb`, `gly2.pdb`, `m00_poor.pdb`; from `phenix_regression/hydrogens`: `his.pdb`, `arg.pdb`; plus `1yjp.pdb` with CRYST1 removed, `1yjp.pdb` with `approach=optimize`, with `approach=remove`, with `keep_existing_H=False`, with `capping=False`, and `altlocs.pdb` with `reconcile_his_charges=False`. `reference.py compare <dir>` (Task 3) runs `qmready.Program` on the same inputs and arguments and requires: identical model file bytes, identical charge, identical Sorry class, and description files identical after dropping the first two lines (version, date, argv).

- [ ] **Step 4: Run `reference.py write rt_qmready/ref`.** Expected: one folder per case, each with a model file or a `sorry.txt`.

---

### Task 2: Neutral additions to reduce2

**Files:**
- Modify: `cctbx_project/mmtbx/programs/reduce2.py`
- Test: `cctbx_project/mmtbx/regression/tst_reduce2_na_terminal_h.py`, `cctbx_project/mmtbx/regression/tst_reduce2_returned_model.py`

**Interfaces (produced, used by Task 3):**
- PHIL: `na_terminal_h = *chain_ends all_unlinked_ends` (`.type = choice`), passed to `place_hydrogens(na_terminal_h=...)`. While `qmready` still exists in reduce2 it keeps forcing `all_unlinked_ends`.
- `Program.rebuild_model(hierarchy, make_restraints)` → `mmtbx.model.manager` (today `_RebuildModel`; the private name is replaced, callers updated).
- `Program.write_output(model, description)`: writes `params.output.filename` and `params.output.description_file_name` exactly as the inline block of `run()` does today (PDB or mmCIF by suffix, mmCIF fallback when the model does not fit PDB, `_output_cs`), returns nothing; `run()` calls it.
- `Program.get_results()` → `group_args(model, total_charge, description, his_charges, output_crystal_symmetry)`: `description` is the description-file text, `his_charges` the optimizer's `getHisCharges()` (or `None`), `output_crystal_symmetry` is `self._output_cs`.

- [ ] **Step 1: Failing tests.** In `tst_reduce2_na_terminal_h.py` add `test_all_unlinked_ends_parameter()`: on the file's existing model with a chain break, `na_terminal_h=all_unlinked_ends` (no qmready) gives the same terminal hydroxyl H names as the existing qmready case, and the default gives the existing `chain_ends` result. In `tst_reduce2_returned_model.py` add `test_results_fields()`: `r.description` equals the written description file text; `r.output_crystal_symmetry` is the input symmetry; `r.his_charges` is not None for a model with a His after `approach=add`; `p.rebuild_model(r.model.get_hierarchy().deep_copy(), make_restraints=True).get_restraints_manager()` is not None.
- [ ] **Step 2:** Run both files. Expected: the new functions fail (unknown parameter, missing attribute).
- [ ] **Step 3:** Implement the four additions.
- [ ] **Step 4:** Run both files and the Task 1 baseline list. Expected: all as in the baseline plus the new functions passing.
- [ ] **Step 5:** `reference.py`-style check that nothing moved: `mmtbx.reduce2 qmready=True` on the reference cases still gives the stored files (temporary `compare-old` mode, removed after this step).
- [ ] **Step 6: Commit point** (cctbx_project branch): "mmtbx.reduce2: na_terminal_h parameter, public rebuild_model/write_output, more in get_results".

---

### Task 3: The new program

**Files:**
- Create: `cctbx_project/mmtbx/programs/qmready.py`, `cctbx_project/mmtbx/command_line/qmready.py`, `cctbx_project/mmtbx/regression/tst_qmready.py`
- Modify: `cctbx_project/mmtbx/run_tests.py` (register `tst_qmready.py`)

**Interfaces:**
- Consumes: Task 2.
- Produces: `mmtbx.programs.qmready.Program(ProgramTemplate)`; `master_phil_str`; `get_results()` → `group_args(model, total_charge)`. Dispatcher file with `# LIBTBX_SET_DISPATCHER_NAME phenix.qmready` and `# LIBTBX_SET_DISPATCHER_NAME mmtbx.qmready`, body `run_program(qmready.Program)`.

Decisions the implementer needs:

- `master_phil_str` = `reduce2.master_phil_str` with the defaults of `keep_existing_H`, `reconcile_his_charges`, `his_conformers` replaced by `True`, `True`, `state` (string replacement on the default line, each asserted to have matched once, as reduce2 does for the probe weights), plus `capping = Auto` (`.type = bool`; Auto: True, False with `approach=remove`, as today) and `capping_guess_for_unknowns = Auto` (`.type = bool`) with today's help texts minus "Requires qmready=True". While reduce2 still defines `qmready`, `capping`, `capping_guess_for_unknowns` (until Task 5), those three definitions are cut out of the included string so the new program never shows `qmready`; Task 5 deletes the cutting code.
- `validate()`: Sorry for `neutron_option` other than none ("neutron_option=%s cannot be used with phenix.qmready."), for `approach=place`, for `capping=True` with `approach=remove`, for `capping_guess_for_unknowns=True` with `capping=False`; `capping` Auto resolves to `approach != 'remove'`; `capping_guess_for_unknowns` Auto resolves to `capping`. Output names: default base `<input>H` / `<input>FH` as reduce2; with default names and `approach=add` the existing-file check is done at write time (the charge is not known), otherwise in `validate()`.
- `run()`, in this order: (1) on the input model `add_terminal_oxt()`, `add_terminal_op3(log)`, `complete_altlocs()`, `label_water_alternates(log)`, the missing-atoms listing and its Sorry with `capping=False`, with today's log lines reworded from "qmready=True:" to "phenix.qmready:"; (2) new `mmtbx.model.manager` from the changed hierarchy with the input's crystal symmetry, restraint objects, info and original format, put in a new `DataManager`; (3) `reduce2.Program` on it with the user's parameters and forced `use_neutron_distances=True`, `n_terminal_charge=all_chain_starts`, `na_terminal_h=all_unlinked_ends`, `add_h_to_water=True` when `approach=add`, `ignore_missing_restraints=True` with capping, `output.write_files=False`; `validate()` then `run()`; (4) description = reduce2's `description` + altloc completion section + water alternates section; (5) unless `approach=remove`: `rebuild_model(deep copy, make_restraints=True)`, regularization (coordinates copied back to the output model when needed), clash check, "H not placed", then capping (`capping.cap_model` with the water re-orientation callback and the Capping section; output model = unprocessed manager on the capped hierarchy) or, without capping and with `approach=add`, the total charge by `electrons.run`; the charge Sorry gets the His hint built from `his_charges`; (6) `_charge<N>` into default names for `approach=add`; (7) `reduce2.Program.write_output(model, description)` on the reduce2 instance with the final names.
- The method bodies are moved from reduce2 (`_RegularizeGeometry`, `_CheckQmreadyClashes`, `_HNotPlacedText`, `_ReorientWatersAtCaps`, `_CapDanglingAtoms`, `_CalculateTotalCharge`, `_ApplyTotalCharge`, `_WithHisChargesHint`, `_HisChargesHint`, `_HisWithDifferentRingH`, `_AltlocCompletionText`, `_WaterAltlocsText`) by copying in this task; the originals are deleted in Task 5. Texts change only where they say "qmready=True" (to "phenix.qmready").
- Program description: the qmready paragraphs of reduce2's description, rewritten as the description of `phenix.qmready`, with usage `phenix.qmready model.pdb`.

- [ ] **Step 1: Failing test `tst_qmready.py`** (style of `tst_reduce2_qmready_keep_h.py`: model strings in the file, in-process `run_program`, one function per case, outputs prefixed `tst_qmready_`):
  - `test_defaults()`: 1yjp-like peptide with water; output `<prefix>H_charge0.pdb` and `.txt` exist; waters have two H; `r.total_charge == 0`; the parameters extracted show `keep_existing_H is True`, `reconcile_his_charges is True`, `his_conformers == 'state'`.
  - `test_no_qmready_parameter()`: `qmready=True` on the command line is a Sorry (unrecognized parameter).
  - `test_sorrys()`: `neutron_option=all_d`, `approach=place`, `capping=True approach=remove`, `capping_guess_for_unknowns=True capping=False` each raise Sorry with the parameter named.
  - `test_no_symmetry()`: the model without CRYST1 runs; the output has no CRYST1 record.
  - `test_output_names()`: explicit `output.filename=x.pdb output.description_file_name=x.txt` are written under those names; a second run without `overwrite=True` is a Sorry raised before any H placement (check the log has no "Adding Hydrogens").
  - `test_user_restraints()`: a ligand with a non-CCD residue name and its restraint CIF given on the command line: run finishes, the ligand has H, no "Capped by element valence" section for it.
  - `test_d_input()`: input with D on exchangeable sites: output has no D, the kept sites are H.
  - `test_approaches()`: `approach=optimize` on a model with H: output name has no `_charge`, `r.total_charge is None`; `approach=remove`: no H in the output, OXT present.
- [ ] **Step 2:** Run. Expected: import error for `mmtbx.programs.qmready`.
- [ ] **Step 3:** Implement the program and the dispatcher; run `libtbx.refresh` in the build folder so `phenix.qmready` exists.
- [ ] **Step 4:** Run `tst_qmready.py`. Expected: OK, under a minute.
- [ ] **Step 5:** `reference.py compare rt_qmready/ref`. Expected: every case identical (model bytes, charge, Sorry class, description after the header lines). A difference is investigated to its cause, not accepted, unless it is one of the spec's known differences.
- [ ] **Step 6:** `phenix.qmready` with no arguments prints its help; `phenix.qmready --show-defaults` lists no `qmready`.
- [ ] **Step 7: Commit point**: "phenix.qmready: model preparation for QM as a separate program".

---

### Task 4: Move the cctbx tests to the new program

**Files:**
- Rename (`git mv`): `mmtbx/regression/tst_reduce2_qmready_charge.py` → `tst_qmready_charge.py`, `..._qmready_clash.py` → `tst_qmready_clash.py`, `..._qmready_keep_h.py` → `tst_qmready_keep_h.py`, `..._qmready_regularize.py` → `tst_qmready_regularize.py`, `tst_reduce2_capping.py` → `tst_qmready_capping.py`, `tst_reduce2_capping_timing.py` → `tst_qmready_capping_timing.py`, `tst_reduce2_altloc_completion.py` → `tst_qmready_altloc_completion.py`, `tst_reduce2_altloc_charge.py` → `tst_qmready_altloc_charge.py`, `tst_reduce2_water_altlocs.py` → `tst_qmready_water_altlocs.py`
- Modify (qmready cases only; file names stay): `mmtbx/regression/tst_reduce2_chain_start_ligands.py`, `tst_reduce2_his_charges_optimizer.py`, `tst_reduce2_lone_parent_h.py`, `tst_reduce2_metal_amine.py`, `tst_reduce2_metal_thiol.py`, `tst_reduce2_microheterogeneity.py`, `tst_reduce2_na_terminal_h.py`, `tst_reduce2_neutron_d_input.py`, `tst_reduce2_neutron_distances.py`, `tst_reduce2_neutron_output.py`, `tst_reduce2_protonation.py`, `tst_reduce2_protonation_supplied.py`, `tst_reduce2_symmetry_link.py`, `tst_reduce2_symmetry_optimizer.py`, `tst_reduce2_water_h.py`, `tst_reduce2_water_h_settings.py`, `reduce2_neutron_utils.py`, `mmtbx/hydrogens/tst_add_hydrogen_20.py`, `tst_xh_mapper.py`, `tst_capping.py`, `mmtbx/ligands/tst_electrons_altlocs.py`, `tst_electrons_residues.py`, `mmtbx/run_tests.py`

Rules:

- A call `run_program(program_class=reduce2.Program, args=[..., 'qmready=True', ...])` becomes `run_program(program_class=qmready.Program, args=[...])` without the `qmready` argument; a command string `mmtbx.reduce2 qmready=true ...` becomes `phenix.qmready ...`.
- `qmready=False` cases and cases with `capping=...` but no qmready (they test reduce2's Sorry "capping=True requires qmready=True") are deleted: the parameter will not exist. `tst_qmready_keep_h.py::test_auto_without_qmready_discards_input_h` becomes a reduce2 default test in the same file's reduce2 call (`keep_existing_H` default is False).
- Explicit `keep_existing_H=Auto` and `his_conformers=Auto` arguments are dropped (the default is meant); `capping=Auto` stays valid.
- Expected message texts "qmready=True" become "phenix.qmready" to match Task 3; nothing else in assertions changes.
- Output-file prefixes inside renamed files follow the new file name.
- Docstrings and comments say `phenix.qmready`.

- [ ] **Step 1:** Rename and edit; update `run_tests.py` entries (same position, new names).
- [ ] **Step 2:** `grep -rn -i qmready mmtbx --include='tst_*.py' --include='reduce2_*utils.py'`: every remaining hit is a `qmready.Program` / `phenix.qmready` use or a `tst_qmready` name.
- [ ] **Step 3:** Run every renamed and modified file. Expected: all pass as in the baseline; times under a minute (`tst_qmready_capping_timing.py` as before).
- [ ] **Step 4: Commit point**: "mmtbx tests: qmready cases use phenix.qmready".

---

### Task 5: Strip qmready from reduce2

**Files:**
- Modify: `cctbx_project/mmtbx/programs/reduce2.py`, `mmtbx/programs/qmready.py` (delete the cutting of the three definitions), `mmtbx/hydrogens/capping.py`, `mmtbx/hydrogens/reduce_hydrogen.py`, `mmtbx/reduce/HisCharges.py`, `mmtbx/reduce/Optimizers.py`, `mmtbx/monomer_library/pdb_interpretation.py` (comments/help that say "mmtbx.reduce2 ... capping")
- Create: `cctbx_project/mmtbx/regression/tst_reduce2_no_qm.py`; register in `run_tests.py`

- [ ] **Step 1: Failing test `tst_reduce2_no_qm.py`:**
  - `test_parameters_gone()`: `qmready=True`, `capping=True`, `capping_guess_for_unknowns=True` each give a Sorry from the command-line parser.
  - `test_plain_defaults()`: the extracted defaults are `keep_existing_H is False`, `reconcile_his_charges is False`, `his_conformers == 'charge'`.
  - `test_no_traces()`: the text of `reduce2.py` (read from `reduce2.__file__`) and `reduce2.Program.description` contain none of `qmready`, `capping`, `total_charge`, `regulariz` (case-insensitive), except the PHIL path `pdb_interpretation.recognize_capping_h`, which the test names as the one allowed line.
  - `test_results()`: `get_results()` has no `total_charge`.
- [ ] **Step 2:** Run. Expected: all four fail.
- [ ] **Step 3:** In `reduce2.py` remove the three parameters, the `Auto` of the three others (defaults False, False, charge; help texts without the Auto sentences), every `if self.params.qmready` branch (keeping the non-qmready branch), the moved methods, the `capping` import, the `charge_pending` name logic, `total_charge`, the ", as placed" title variant, and the qmready paragraphs of the description and NOTES. `validate()` keeps every non-qmready check unchanged. Bump `version` to `3.26.0`.
- [ ] **Step 4:** Reword the comments in the other files to `phenix.qmready`.
- [ ] **Step 5:** Run `tst_reduce2_no_qm.py`, `tst_qmready.py`, `reference.py compare rt_qmready/ref`, then the whole Task 1 baseline list with the Task 4 names. Expected: all pass; reference still identical.
- [ ] **Step 6:** `libtbx.clean_clutter` on all new and edited cctbx files; remove unused imports in `reduce2.py` and `qmready.py` (`libtbx.find_unused_imports_crude`).
- [ ] **Step 7: Commit point**: "mmtbx.reduce2: qmready, capping and total charge removed (now phenix.qmready), 3.26.0".

---

### Task 6: qrefine

**Files:**
- Modify: `qrefine/command_line/finalise.py`, `api.py`, `conformers.py`, `fragment_capping.py`, `qr.py`, `restraints.py`, `CHANGES.md`, `rst_files/qr.txt`, `rst_files/qr/finalise.txt`, `rst_files/qr/tests.txt`, `tests/unit/tst_17.py`, `tst_20.py`, `tst_23.py`, `tst_31.py`, `tst_38.py`, `tst_50.py`, `tst_51.py`, `tst_53.py`, `tst_58.py`

- [ ] **Step 1:** `finalise.py`: `run_program(program_class=qmready.Program, args=list(args))`; the note says "qr.finalise runs phenix.qmready" and points to `phenix.qmready` for the option list.
- [ ] **Step 2:** Every Sorry, comment and doc line "mmtbx.reduce2 qmready=true" / "reduce2 qmready=True" becomes "phenix.qmready"; test command strings `mmtbx.reduce2 qmready=true [capping=true] X` become `phenix.qmready X`; expected-text assertions follow (`"mmtbx.reduce2 qmready=true"` → `"phenix.qmready"`, `"reduce2 qmready=true"` → `"phenix.qmready"`, tst_20's note text). The data file `6uf7_qmready.pdb` keeps its name. `CHANGES.md` gets a new entry.
- [ ] **Step 3:** `grep -rn -i "reduce2" qrefine --include='*.py' --include='*.txt' --include='*.md'` (outside `docs/superpowers`): no remaining hit refers to qmready, capping or charge.
- [ ] **Step 4:** Run the nine test files (`qr.test` style, each in its own `qrefine_tst_XX` folder), then the full `qr.test`. Expected: as before the change (76/76 on the Mac per the last full run; compare with a run on the untouched tree if any fails).
- [ ] **Step 5:** clean_clutter; **Commit point** (qrefine master, held unpushed).

---

### Task 7: phenix_regression and phenix

**Files:**
- Modify: `phenix_regression/refinement/tst_176.py`, `tst_180.py`, `phenix_regression/hydrogens/tst_capping_maps.py`, `tst_capping_programs.py`, `phenix_regression/real_space_refine/tst_073.py`, `phenix/phenix/refinement/__init__.params` (line 374 help)

- [ ] **Step 1:** Command strings and docstrings: `mmtbx.reduce2 qmready=true capping=true X` → `phenix.qmready X`; tst_180's assertion on the message text follows qrefine's new text.
- [ ] **Step 2:** `grep -rn -i qmready phenix phenix_regression`: only `phenix.qmready` remains.
- [ ] **Step 3:** Run the five tests. Expected: pass, each under a minute.
- [ ] **Step 4:** clean_clutter; **Commit points** (each tree's master, held unpushed).

---

### Task 8: Documentation (phenix_html)

**Files:**
- Create: `phenix_html/rst_files/reference/qmready.txt`
- Modify: `phenix_html/rst_files/reference/AQuaRef.txt` (lines 42, 104), the reference index that lists the hydrogens pages, `rst_files/reference/hydrogens.txt` if it describes qmready

- [ ] **Step 1:** `qmready.txt` in the format of `reference/hydrogens.txt`: purpose, usage (`phenix.qmready model.pdb`), what it does in order (the spec's before / reduce2 / after stages), output files and the charge in the name, the parameters that are its own (`capping`, `capping_guess_for_unknowns`), the defaults that differ from reduce2 (the spec's table), what stops the run (missing atoms with `capping=False`, clashes, unknown metal charges, conformers with different charges), examples, a pointer to reduce2 for the remaining parameters.
- [ ] **Step 2:** `AQuaRef.txt`: `mmtbx.reduce2 qmready=true` → `phenix.qmready`. Add the page to the index.
- [ ] **Step 3:** Build the docs page the way the tree's other pages are built and check it renders; **Commit point** (phenix_html master, held unpushed).

---

### Task 9: Full verification and delivery

- [ ] **Step 1:** On the Mac: all of `mmtbx/run_tests.py`'s reduce2, qmready, hydrogens and ligands entries; `qr.test`; the five phenix_regression tests. Record results against the Task 1 baseline.
- [ ] **Step 2:** Across all five trees: `grep -rn -i "reduce2.*qmready\|qmready *= *[Tt]rue"` (outside `docs/superpowers`) returns nothing.
- [ ] **Step 3:** Ask the user to push the `qmready-program` branch. On anaconda (`/net/anaconda/raid1/afonine/phenix_branch`, detached job with a done-marker, polled): check out the branch in cctbx_project, apply the held commits of the other four trees as patches (`git format-patch` from the Mac, `git am` there), `libtbx.refresh`, run t96. Fix anything this change broke at its cause; list failures that are also on master.
- [ ] **Step 4:** Report to the user: test results, the known differences, what is held. Ask for the pull request (template from `CONTRIBUTING.md`); after it merges, ask to push qrefine, phenix_regression, phenix, phenix_html.
