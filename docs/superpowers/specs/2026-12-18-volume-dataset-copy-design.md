# Copying datasets onto the clipped mesh (volume datasets first)

## Intent
During a simulation, the original mesh is replaced by the clipped mesh. The solution is already on the original mesh when `ClippedMesh` is called. We want it on the clipped mesh too, so the run can restart without interpolation.

Clipping only adds faces: each original volume cell becomes exactly one clipped cell with the same volume. Giving it its parent's value is therefore exact and conservative.

## Goals / non-goals
- **Goal**: every unstructured dataset of the original mesh that spans all cells of **volume-only** pools is recreated on the clipped mesh. It keeps the same name, variables and specs, and each cell gets its parent cell's row.
- **Goal**: a general entry point, `CopyDatasets`, that can later take the other dataset kinds (nodes first) without changing its structure.
- **Non-goals (for now)**: node datasets, surface-pool datasets and indexed datasets (`SpansAllCells() == false`). They are skipped with a log message. Later we will have to decide what to do where there is no local parent: new vertices, and Poly2D parents that live on another proc.
- **Anti-goals**: interpolating, altering values, touching the integer attributes already copied by `CopyCellAttributes`, or changing the clipping results (up to permutation).

## Constraints
- Volume cells always have a local parent (`FSTopologyData::cellParent` / `cellParentType`, filled for every type by `FSTopologySink::Finalize`). The copy needs no MPI exchange.
- Datasets exist on every proc. They are created in the same order everywhere, including on an empty partition (same lesson as for the pools, otherwise deadlock).
- FSDM requires a dataset to span **consecutive pools**, and pools are ordered by initialization. `Build` currently initializes inner types → Poly2D → Poly3D, so Poly2D breaks the run of volume pools.

## Approaches
- **A (chosen)**: the copy happens in `FSMeshReconstruction`, called from `FSClippingEngine::Reconstruct` next to `CopyAttributes`. It always runs (no new parameter).
- **B (rejected)**: store a `ParentCell` attribute on the clipped mesh and copy datasets in a separate operation. More decoupled, but adds an attribute that also ends up in the HDF5 export. It only helps if the solution arrives after `DoOp`, which is not the case.

## Decisions
1. **Step 1, separate and validated first**: in `Build`, initialize the **Poly3D pool before Poly2D**, so the volume pools (inner volume types, then Poly3D) are consecutive. This step gets its own commit, with no dataset copy. It is validated before going further:
   - the full ctest suite passes;
   - the output of `howToComputeClippedMesh.py` is identical to the previous one, up to permutation.
2. **General `CopyDatasets`**: loop over the original mesh's datasets (same names, same order on every proc) and classify each by the pools it spans:
   - volume (implemented);
   - nodes, surface, mixed or indexed: skipped with a log message; this is where the node copy will plug in.

   For each kind, one function builds the "source row of each new row" array and the list of spanned pools in the new mesh. A shared part then assembles the new values (new row ← source row) and calls `InitUnstructDataset` with the original `FSDatasetInfo`. The future node branch only has to provide its own mapping.
3. Our call: for volumes, a cell's source row is (parent's local number in its pool) + (offset of the parent's pool within the pools spanned by the original dataset).

## Tests
- **Python example, which drives the development**: a new script in `example/meshOp/` (proposed name: `howToCopyDatasets.py`), registered in ctest under the `PythonExamples` label. It reuses the two-cylinder case of `howToComputeClippedMesh.py`, on 6 procs. It:
  1. creates a two-variable volume dataset with `InitUnstructDataset` (e.g. the cell's global number and a function of it);
  2. runs `ClippedMesh`;
  3. reads the clipped mesh's dataset and compares it to the original in Python: same names and specs, same global row count, and the same sorted values once gathered over all procs.

  Since the cell ↔ parent mapping is one-to-one for volumes, this comparison is enough without exposing parents to Python.
- **Sequential (`MockMixedMesh`)**: each clipped cell carries its parent's row, and a surface-pool dataset is not copied.
- **Parallel**: the same property on an n≠m case with an empty partition (np6 `InterfaceAsym`), without deadlock.

## Left to the implementer
- How to get the new mesh's pool ids (`GetCellPoolIndex` or by type).
- The format of the log message for a skipped dataset.
