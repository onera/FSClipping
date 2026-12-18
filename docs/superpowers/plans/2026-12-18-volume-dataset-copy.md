# Volume Dataset Copy Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** `ClippedMesh` recreates every volume dataset of the original mesh on the clipped mesh, each cell taking its parent cell's row.

**Architecture:** First, `FSMeshReconstruction::Build` creates the Poly3D pool before the Poly2D pool, so the volume pools are consecutive; this is validated on its own. Then a general `FSMeshReconstruction::CopyDatasets` classifies each original dataset, asks a per-kind mapper (volume only, for now) for the "source row of each new row" and the new spanned types, and a shared routine builds and registers the new dataset. It is called from `Build`, right after `CopyCellAttributes`.

**Tech Stack:** C++20, FSDM 25.08 (`FSUnstructMeshData`, `FSUnstructDataset`, `FSDatasetInfo`), MPI, gtest, SWIG Python module, ctest.

**Spec:** `docs/superpowers/specs/2026-12-18-volume-dataset-copy-design.md`

## Global Constraints

- Every new class is prefixed `FS`; one class = one `.h` + one `.cpp`. A new source file goes in `src/CMakeLists.txt` (sources + `HEADERS`), a new test file in `test/CMakeLists.txt`.
- Comments: a bit more than before, one sentence by default, no decorative headers.
- Commit messages: a clear title, then one one-line bullet per change, at most 4. **Never** a `Co-Authored-By` line.
- Prefer FSDM structures (`FSIntArrayT`, `FSFloatArrayT`, `FS_intT`, `FS_floatT`, `FSClac`) over raw MPI / STL where an FSDM one fits.
- Datasets are created in the same order on every proc, including procs with no local cell of a type (otherwise deadlock).
- Clipping results must not change, up to permutation.
- Environment for every command: `source .vscode/source.sh` first.

## Review Focus

1. **A proc with no Poly3D cell** (far from the interface): the dataset must still be created there, with 0 Poly3D rows, and no deadlock. Pinned by Task 3's np6 test (the cube partitions do not all touch the interface).
2. **A volume dataset whose types are not consecutive in the original mesh** (e.g. original Hexa8, Poly2D, Poly3D pools): FSDM cannot even hold such a dataset, so it never reaches us; but a dataset covering only part of the volume types must be skipped, not half-copied. Pinned by Task 2's `PartialVolumeDatasetIsSkipped`.
3. **A proc whose new mesh has 0 volume rows**: FSDM may reject an empty values array (it does for attributes). Use the zero-fill `InitDataset(name, info)` overload then, like `InitIntCellAttribute`. Pinned by Task 2's `EmptyVolumeTargetStillGetsDataset`.
4. **The pairing, not just the counts**: a copy that permutes rows inside a proc would pass a multiset check. Pinned by Task 3's bounding-box-center check (a clipped cell keeps its parent's bounding box, since new vertices lie on the parent's faces).
5. **The cylinder meshes' volume pools in the Python example**: if they are not consecutive in the imported mesh, the script's own `InitUnstructDataset` fails. Task 4 Step 2 checks this first.

---

### Task 1: Create the Poly3D pool before the Poly2D pool (separate, validated first)

**Files:**
- Modify: `src/FSMeshReconstruction.cpp` (`Build`, lines 95–97)
- Test: `test/FSClipping/FSClippingTestInterface.cpp`

**Interfaces:**
- Produces: in every clipped mesh, the volume pools (inner volume types in enum order, then Poly3D) have consecutive pool indices, and Poly2D comes after Poly3D. Tasks 2–4 rely on this.

- [ ] **Step 1: Capture the reference output before any change**

```sh
source .vscode/source.sh && cmake --build build -j4
ctest --test-dir build -R howToComputeClippedMesh -V > /private/tmp/claude-501/s/665441549940/scratchpad/ref_before.log 2>&1
```
Expected: the test passes and the log contains the `PrintInfo` cell counts of both clipped meshes.

- [ ] **Step 2: Write the failing test** (in `FSClippingTestInterface.cpp`, after `ReconstructClippedMeshHexaTetra`)

```cpp
// Datasets must span consecutive pools: inner volume pools then Poly3D, with Poly2D after them
TEST(FSClippingTestInterface, VolumePoolsAreConsecutive)
{
  FSClac clac1, clac2;
  auto mesh1 = LoadMeshTau(clac1, MeshPath("input/cube_hexa_coarse.grid"));
  auto mesh2 = LoadMeshTau(clac2, MeshPath("input/cube_tetra_fine.grid"));
  auto clipped = ClipSerial(clac1, clac2, mesh1, mesh2, 2, 1, 1e-8);

  const auto& um = clipped.GetMeshData()->GetUnstructCells();
  const FS_intT hexa = um.GetCellPoolIndex(FSMeshEnums::CT_Hexa8);
  const FS_intT poly3D = um.GetCellPoolIndex(FSMeshEnums::CT_Poly3D);
  const FS_intT poly2D = um.GetCellPoolIndex(FSMeshEnums::CT_Poly2D);
  EXPECT_EQ(poly3D, hexa + 1);
  EXPECT_GT(poly2D, poly3D);
}
```

- [ ] **Step 3: Run it and check it fails**

Run: `ctest --test-dir build -R 'VolumePoolsAreConsecutive'` (after `cmake --build build -j4`)
Expected: FAIL, `poly3D` is `hexa + 2` (Poly2D sits in between).

- [ ] **Step 4: In `Build`, initialize Poly3D (cells, then cell faces) before Poly2D**

Swap the order only; add a one-line comment: Poly3D right after the inner pools so the volume pools stay consecutive for the datasets.

- [ ] **Step 5: Run the new test, then the whole suite**

Run: `ctest --test-dir build -R 'VolumePoolsAreConsecutive'`, then `ctest --test-dir build -j4`
Expected: all PASS.

- [ ] **Step 6: Check the reference output is unchanged up to permutation**

```sh
S=/private/tmp/claude-501/s/665441549940/scratchpad
ctest --test-dir build -R howToComputeClippedMesh -V > $S/ref_after.log 2>&1
diff <(grep -v -iE 'time|seconds|sec\b|^[0-9]+: Test' $S/ref_before.log | sort) \
     <(grep -v -iE 'time|seconds|sec\b|^[0-9]+: Test' $S/ref_after.log | sort)
```
Expected: no difference other than timing lines. If anything else differs, stop and report it to the user before going on: this step is the gate for the rest of the plan.

- [ ] **Step 7: Commit**

```bash
git add src/FSMeshReconstruction.cpp test/FSClipping/FSClippingTestInterface.cpp
git commit -m "Create the Poly3D pool before the Poly2D pool in the clipped mesh

- Volume pools are now consecutive, as an FSDM dataset requires
- Test VolumePoolsAreConsecutive"
```

---

### Task 2: `CopyDatasets` with the volume mapper

**Files:**
- Modify: `include/FSClipping/FSMeshReconstruction.h`, `src/FSMeshReconstruction.cpp`
- Create: `test/FSClipping/FSClippingTestDatasets.cpp`
- Modify: `test/CMakeLists.txt` (add the new file to `FSClippingTest`)

**Interfaces:**
- Consumes: Task 1's consecutive volume pools.
- Produces, in `FSMeshReconstruction.h`:

```cpp
// How a dataset of the original mesh maps onto the clipped mesh: types spanned there, and source row of each new row
struct FSDatasetRowMap {
  FSIntArrayT cellTypes;            // in the clipped mesh's pool order
  std::vector<FS_intT> sourceRows;  // one per new row, index into the original dataset's values
};

class FSMeshReconstruction {
public:
  // Recreate on meshDataNew every dataset of meshDataOriginal that a mapper handles; others are logged and skipped
  void CopyDatasets(const FSUnstructMeshData& meshDataOriginal, const FSTopologyData& topo,
                    FSUnstructMeshData& meshDataNew);
private:
  // Volume datasets spanning all cells of all original volume pools; false for any other dataset
  static bool MapVolumeDataset(const FSUnstructMeshData& meshDataOriginal, const FSUnstructDataset& dataset,
                               const FSTopologyData& topo, const FSUnstructMeshData& meshDataNew,
                               FSDatasetRowMap& rowMap);
  // Build the new values (row r <- original row sourceRows[r]) and register them under the same name, names and specs
  static void InitMappedDataset(const FSString& name, const FSUnstructDataset& dataset,
                                const FSDatasetRowMap& rowMap, FSUnstructMeshData& meshDataNew);
};
```

Rules the implementer cannot guess:
- **Classification (same answer on every proc)**: a dataset is "volume" iff `dataset.SpansAllCells()` and its `GetCellTypes()` set equals the set of volume types (`IsUnstructVolumeCellType`, Poly3D included) among `meshDataOriginal.GetCellTypes()`. Anything else returns `false` and `CopyDatasets` logs one line with `FSLog` naming the dataset and saying it is skipped (not a volume dataset).
- **New types**: the volume types among `meshDataNew.GetCellTypes()`, in pool order.
- **Source row** of new cell `i` of type `t`: with `p = topo.cellParent[t][i]` and `pt` its parent type (`ParentTypeOf` in the same file): `p - meshDataOriginal.GetCellPool(pt)->GetOffset() + meshDataOriginal.DetermineCellOffsetForDataset(pt, dataset)`. Check in FSDM's `FSUnstructMeshData.cpp` that `DetermineCellOffsetForDataset` returns the offset of type `pt`'s first row inside the dataset; if not, compute that offset from the pool sizes of the dataset's types.
- **Values**: `FSFloatArrayT(nRows, nVars)`; new info is `FSDatasetInfo(dataset.GetNames(), dataset.GetSpecs(), rowMap.cellTypes)`. When `nRows == 0`, call `InitDataset(name, info)` (zero-fill overload) instead of passing an empty array.
- **Order**: iterate `meshDataOriginal.GetDatasetNames()` as returned (identical on every proc).
- Call `CopyDatasets(meshDataOriginal, topologyData, unstructMeshData)` in `Build`, right after `CopyCellAttributes`.

- [ ] **Step 1: Write the failing tests** in `FSClippingTestDatasets.cpp`

Use `MockMixedMesh.hpp` as source and the same target-building approach as `FSClippingTestCellAttributes.cpp` (move or copy its `BuildTarget` into the new file; a target with a Hexa8 pool is needed for the volume case: extend it with an `nHexa` argument). Add a helper `AddDataset(FSMesh&, name, types, nVars, values)` that calls `InitDataset` on the source.

```cpp
// Surface datasets are not copied yet
TEST_F(FSCopyDatasetsTest, SurfaceDatasetIsSkipped)
{ /* dataset "Wall" on CT_Quad4; CopyDatasets; */ EXPECT_FALSE(targetMd.HasDataset("Wall")); }

// Covering Hexa8 + Tetra4 but not the source's Poly3D pool: skipped, never half-copied
TEST_F(FSCopyDatasetsTest, PartialVolumeDatasetIsSkipped)
{ /* dataset "Part" on {CT_Hexa8, CT_Tetra4} */ EXPECT_FALSE(targetMd.HasDataset("Part")); }

// Each Poly3D row is its parent's row, whatever the parent type
TEST_F(FSCopyDatasetsTest, VolumeDatasetCopiesParentRows)
{
  // Source built WITHOUT the Poly2D pool (add a flag to the mock builder or build a volume-only source
  // in the test) so Hexa8, Tetra4, Poly3D are consecutive; dataset "Sol", 2 vars:
  // Hexa8 -> {1, 10}, Tetra4 -> {2, 20}, Poly3D -> {3, 30}
  // Target: 2 Poly3D with parents {Hexa8, Tetra4}
  const auto& d = targetMd.GetDataset("Sol");
  EXPECT_EQ(d.GetNames(), source dataset names);
  EXPECT_DOUBLE_EQ(d.GetValues()(0, 0), 1);  EXPECT_DOUBLE_EQ(d.GetValues()(0, 1), 10);
  EXPECT_DOUBLE_EQ(d.GetValues()(1, 0), 2);  EXPECT_DOUBLE_EQ(d.GetValues()(1, 1), 20);
}

// A target with no volume row still gets the dataset (same datasets on every proc)
TEST_F(FSCopyDatasetsTest, EmptyVolumeTargetStillGetsDataset)
{ /* target with 0 Poly3D and no inner volume pool */ EXPECT_TRUE(targetMd.HasDataset("Sol"));
  EXPECT_EQ(targetMd.GetDataset("Sol").GetNCells(), 0); }
```

- [ ] **Step 2: Add the file to `FSClippingTest` in `test/CMakeLists.txt`, build, run, check they fail**

Run: `cmake --build build -j4 && ctest --test-dir build -R 'FSCopyDatasetsTest'`
Expected: compile error (`CopyDatasets` not declared).

- [ ] **Step 3: Implement `FSDatasetRowMap`, `CopyDatasets`, `MapVolumeDataset`, `InitMappedDataset`** as specified above, and the call in `Build`.

- [ ] **Step 4: Run the new tests, then the whole suite**

Run: `ctest --test-dir build -R 'FSCopyDatasetsTest'`, then `ctest --test-dir build -j4`
Expected: all PASS.

- [ ] **Step 5: Commit**

```bash
git add include/FSClipping/FSMeshReconstruction.h src/FSMeshReconstruction.cpp test/FSClipping/FSClippingTestDatasets.cpp test/CMakeLists.txt
git commit -m "Copy volume datasets onto the clipped mesh

- CopyDatasets classifies each dataset and maps volume ones by cell parent
- Other datasets are logged and skipped
- Tests on the mock mesh"
```

---

### Task 3: Pairing check on real meshes, sequential and np6

**Files:**
- Create: `test/FSClipping/DatasetTestUtils.hpp`
- Modify: `test/FSClipping/FSClippingTestInterface.cpp`, `test/FSClipping/Parallel/FSClippingTestInterfaceAsym.cpp`

**Interfaces:**
- Consumes: Task 2 (`CopyDatasets` runs inside `Build`).
- Produces, in `DatasetTestUtils.hpp`:
  - `void AddBBoxCenterDataset(FSMesh& mesh, const FSString& name)`: 3-variable dataset over all volume types of `mesh`; row = center of the cell's node bounding box.
  - `void ExpectBBoxCenterDataset(const FSMesh& clipped, const FSString& name, FS_floatT tol)`: for every volume row of `clipped`, the stored values equal the center of the clipped cell's own node bounding box within `tol`; also checks the dataset spans exactly the clipped mesh's volume types.
  Both read connectivity in local numbering (fixed-size `FSIntArrayT` for standard types, `FSIntRegisterT` for Poly3D) and coordinates from the mesh; call `CreateLocalNumbering` first if the mesh has none.

  A clipped cell keeps its parent's bounding box (original nodes kept, new vertices on the parent's faces, no snap here), so this checks each row went to the right cell.

- [ ] **Step 1: Write the failing tests**

```cpp
// FSClippingTestInterface.cpp
TEST(FSClippingTestInterface, ClipSerialCopiesVolumeDataset)
{
  // cube_hexa_coarse clipped by cube_tetra_fine, markers 2 / 1, tol 1e-8
  AddBBoxCenterDataset(mesh1, "BBoxCenter");
  auto clipped = ClipSerial(...);
  ExpectBBoxCenterDataset(clipped, "BBoxCenter", 1e-12);
}
// FSClippingTestInterfaceAsym.cpp: same setup as Cube, AddBBoxCenterDataset on each original mesh before DoOp,
// ExpectBBoxCenterDataset on each clipped mesh after it.
TEST(FSClippingTestInterfaceParAsym, CubeCopiesVolumeDataset) { ... }
```

- [ ] **Step 2: Build and run against Task 2's code; they must pass. To prove they can fail, temporarily reverse `sourceRows` in `InitMappedDataset`, check both FAIL, then restore**

Run: `ctest --test-dir build -R 'ClipSerialCopiesVolumeDataset|^np6\.'`
Expected: PASS; FAIL with the reversal.

- [ ] **Step 3: Commit**

```bash
git add test/FSClipping/DatasetTestUtils.hpp test/FSClipping/FSClippingTestInterface.cpp test/FSClipping/Parallel/FSClippingTestInterfaceAsym.cpp
git commit -m "Check that each clipped cell carries its parent's dataset row

- Bounding-box-center dataset helper for the tests
- Sequential ClipSerial test and np6 asymmetric cube test"
```

---

### Task 4: Python example `howToCopyDatasets.py`

**Files:**
- Create: `example/meshOp/howToCopyDatasets.py`
- Modify: `test/CMakeLists.txt` (new ctest `example.howToCopyDatasets`, 6 procs, label `PythonExamples`, same `ENVIRONMENT_MODIFICATION`, `FAIL_REGULAR_EXPRESSION` and `DISABLED` rule as `example.howToComputeClippedMesh`)

**Interfaces:**
- Consumes: Task 2, through `ClippedMesh`.

The script starts from `howToComputeClippedMesh.py` (same groups 1 + 3 + 2, same cylinders, same `ClippedMesh` parameters). On each mesh proc, before `ClippedMesh`:
- volume types = the volume types among the mesh's cell types (`FSMeshEnums.IsUnstructVolumeCellType`);
- `nRows` = sum of their local cell counts;
- `values = FSFloatArray(nRows, 2)`: column 0 = `procID * 10**7 + row`, column 1 = `0.5 * column 0`;
- `mesh.InitUnstructDataset("Solution", FSDatasetInfo(names, specs, typesArray), values)` with names `"Rho"`, `"RhoE"` and default specs (syntax as in FSDM's `example/Advanced/testFSMeshInterpolationFIVolumeElems.py`).

After `ClippedMesh`, on each mesh proc, compare to the original and call `FSError.PrintAndExit(...)` on any mismatch:
- the clipped mesh `HasUnstructDataset("Solution")`, with the same variable names and specs;
- the global volume cell count is unchanged;
- the sorted local values (both columns) are equal. Cells stay on their proc, so no gather is needed.

Finish with `FSLog(clac, 0, "Datasets copied : OK")`.

- [ ] **Step 1: Register the ctest entry and write the script; run it before Task 2 exists to see it fail** (on a stash of Task 2, or by reading the expected error)

Run: `cmake --build build -j4 && ctest --test-dir build -R howToCopyDatasets -V`
Expected (without Task 2): FAIL, the clipped mesh has no `Solution` dataset.

- [ ] **Step 2: If the script's own `InitUnstructDataset` fails because the cylinders' volume pools are not consecutive, stop and report it to the user** (Review Focus 5); do not work around it silently.

- [ ] **Step 3: Run with Task 2 in place**

Run: `ctest --test-dir build -R howToCopyDatasets -V`
Expected: PASS, log contains `Datasets copied : OK`.

- [ ] **Step 4: Run the whole suite**

Run: `ctest --test-dir build -j4`
Expected: all PASS.

- [ ] **Step 5: Commit**

```bash
git add example/meshOp/howToCopyDatasets.py test/CMakeLists.txt
git commit -m "Add a Python example that clips a mesh carrying a solution dataset

- Compares the clipped dataset to the original in Python
- Registered in ctest under PythonExamples, 6 procs"
```

---

### Task 5: Project documentation

**Files:**
- Modify: `.claude/CLAUDE.md` (pipeline step 4 and the Python examples list)

- [ ] **Step 1:** In "Pipeline", step 4 becomes `FSMeshReconstruction::Build` (+ `CopyCellAttributes`, `CopyDatasets` for volume datasets; Poly3D pool before Poly2D so volume pools are consecutive) (+ `CopyAttributes`). Add `example.howToCopyDatasets` to the Python examples line.
- [ ] **Step 2:** No commit: `.claude/` is untracked in this repository; leave the edit in the working tree.
