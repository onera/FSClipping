// Asymmetric parallel interface tests, run at exactly 6 MPI procs :
// rank 0 = clipper
// ranks 1..2 = mesh 1
// ranks 3..5 = mesh 2

#include "FSClipping/FSClippedMesh.h"
#include "FSClipping/FSClippedMeshParams.h"
#include "../DatasetTestUtils.hpp"
#include "TestUtilsParallel.hpp"
#include "gtest/gtest.h"
#include <FSDataManagerData.h>
#include <FSDataManagerOp.h>

_FS_BEGIN_NAMESPACE

static constexpr FS_intT kNMesh1 = 2; // mesh 1 gets 2 procs, mesh 2 gets 3

TEST(FSClippingTestInterfaceParAsym, Cube)
{
  FSClac globalClac(MPI_COMM_WORLD);
  FS_intT procId = globalClac.GetProcID();

  FS_intT meshID = AsymMeshID(procId, kNMesh1);

  FSClac clac;
  globalClac.DivideIntoGroups(meshID, clac);

  FSMesh mesh(&clac);
  FSDataManagerData* data = new FSDataManagerData(&globalClac);

  FSClippedMeshParams clippedParams;
  clippedParams.mMeshKeyOriginal1 = "original1";
  clippedParams.mMeshKeyOriginal2 = "original2";
  clippedParams.mMeshKeyClipped1 = "clippedMesh1";
  clippedParams.mMeshKeyClipped2 = "clippedMesh2";
  clippedParams.mMarker1 = 6;
  clippedParams.mMarker2 = 5;
  clippedParams.mTol = 1e-8;

  if(meshID == 1) {
    FSMesh* meshPtr = data->GetMesh("original1", &clac);
    FSString meshFile = MeshPath("input/cube_hexa_coarse_par.grid");
    LoadMeshWithClac(meshPtr, meshFile);

    polyMeshRepartition(&clac, meshPtr->GetMeshData());
    meshPtr->GetMeshData()->GetUnstructCells().CreateLocalNumbering();
    CheckMesh(clac, meshPtr->GetMeshData());
    mesh = *meshPtr;
  }

  if(meshID == 2) {
    FSMesh* meshPtr = data->GetMesh("original2", &clac);
    FSString meshFilename = MeshPath("input/cube_hexa_fine_par.grid");
    LoadMeshWithClac(meshPtr, meshFilename);

    polyMeshRepartition(&clac, meshPtr->GetMeshData());
    meshPtr->GetMeshData()->GetUnstructCells().CreateLocalNumbering();
    CheckMesh(clac, meshPtr->GetMeshData());
    mesh = *meshPtr;
  }

  // Call the clipping operation
  FSClippedMesh clippedMesh(&globalClac);
  bool success = clippedMesh.DoOp(data, &clippedParams);
  if(!(success)) {
    FSError.Print();
  }
  ASSERT_TRUE(success);

  if(meshID == 1 || meshID == 2) {
    const FSString clippedKey = meshID == 1 ? "clippedMesh1" : "clippedMesh2";
    FSMesh* meshClippedPtr = data->GetMesh(clippedKey, false);
    FSMeshData* ptr = meshClippedPtr->GetMeshData();
    if(!ptr->GetUnstructCells().HasLocalNumbering())
      ptr->GetUnstructCells().CreateLocalNumbering();
    polyMeshExtractFaces(ptr->GetUnstructCells());
    polyMeshExportImport(&clac, ptr,
                         MeshPath(meshID == 1 ? "output/cube_clipped_coarse_asym" : "output/cube_clipped_fine_asym"),
                         1, true);
  }
}

// Each clipped cell carries its parent's dataset row, on procs touching the interface or not
TEST(FSClippingTestInterfaceParAsym, CubeCopiesVolumeDataset)
{
  FSClac globalClac(MPI_COMM_WORLD);
  const FS_intT meshID = AsymMeshID(globalClac.GetProcID(), kNMesh1);
  FSClac clac;
  globalClac.DivideIntoGroups(meshID, clac);
  FSDataManagerData* data = new FSDataManagerData(&globalClac);

  FSClippedMeshParams clippedParams;
  clippedParams.mMeshKeyOriginal1 = "original1";
  clippedParams.mMeshKeyOriginal2 = "original2";
  clippedParams.mMeshKeyClipped1 = "clippedMesh1";
  clippedParams.mMeshKeyClipped2 = "clippedMesh2";
  clippedParams.mMarker1 = 6;
  clippedParams.mMarker2 = 5;
  clippedParams.mTol = 1e-8;

  if(meshID == 1 || meshID == 2) {
    FSMesh* meshPtr = data->GetMesh(meshID == 1 ? "original1" : "original2", &clac);
    LoadMeshWithClac(meshPtr, MeshPath(meshID == 1 ? "input/cube_hexa_coarse_par.grid" : "input/cube_hexa_fine_par.grid"));
    polyMeshRepartition(&clac, meshPtr->GetMeshData());
    meshPtr->GetMeshData()->GetUnstructCells().CreateLocalNumbering();
    datasettest::AddBBoxCenterDataset(*meshPtr, "BBoxCenter");
  }

  FSClippedMesh clippedMesh(&globalClac);
  const bool success = clippedMesh.DoOp(data, &clippedParams);
  if(!success)
    FSError.Print();
  ASSERT_TRUE(success);

  if(meshID == 1 || meshID == 2) {
    FSMesh* meshClippedPtr = data->GetMesh(meshID == 1 ? "clippedMesh1" : "clippedMesh2", false);
    datasettest::ExpectBBoxCenterDataset(*meshClippedPtr, "BBoxCenter", 1e-6);
  }
}

TEST(FSClippingTestInterfaceParAsym, TwoCylinders)
{
  FSClac globalClac(MPI_COMM_WORLD);
  FS_intT procId = globalClac.GetProcID();

  FS_intT meshID = AsymMeshID(procId, kNMesh1);

  FSClac clac;
  globalClac.DivideIntoGroups(meshID, clac);

  FSMesh mesh(&clac);
  FSDataManagerData* data = new FSDataManagerData(&globalClac);

  FSClippedMeshParams clippedParams;
  clippedParams.mMeshKeyOriginal1 = "original1";
  clippedParams.mMeshKeyOriginal2 = "original2";
  clippedParams.mMeshKeyClipped1 = "clippedMesh1";
  clippedParams.mMeshKeyClipped2 = "clippedMesh2";
  clippedParams.mMarker1 = 1;
  clippedParams.mMarker2 = 1;
  clippedParams.mTol = 1e-6;

  if(meshID == 1) {
    FSMesh* meshPtr = data->GetMesh("original1", &clac);
    FSString meshFile = MeshPath("input/mesh_cylinder_1.grid");
    LoadMeshWithClac(meshPtr, meshFile);

    polyMeshRepartition(&clac, meshPtr->GetMeshData());
    meshPtr->GetMeshData()->GetUnstructCells().CreateLocalNumbering();
    CheckMesh(clac, meshPtr->GetMeshData());
    mesh = *meshPtr;
  }

  if(meshID == 2) {
    FSMesh* meshPtr = data->GetMesh("original2", &clac);
    FSString meshFilename = MeshPath("input/mesh_cylinder_2.grid");
    LoadMeshWithClac(meshPtr, meshFilename);

    polyMeshRepartition(&clac, meshPtr->GetMeshData());
    meshPtr->GetMeshData()->GetUnstructCells().CreateLocalNumbering();
    CheckMesh(clac, meshPtr->GetMeshData());
    mesh = *meshPtr;
  }

  // Call the clipping operation
  FSClippedMesh clippedMesh(&globalClac);
  bool success = clippedMesh.DoOp(data, &clippedParams);
  if(!(success)) {
    FSError.Print();
  }
  ASSERT_TRUE(success);

  if(meshID == 1 || meshID == 2) {
    const FSString clippedKey = meshID == 1 ? "clippedMesh1" : "clippedMesh2";
    FSMesh* meshClippedPtr = data->GetMesh(clippedKey, false);
    FSMeshData* ptr = meshClippedPtr->GetMeshData();
    if(!ptr->GetUnstructCells().HasLocalNumbering())
      ptr->GetUnstructCells().CreateLocalNumbering();
    polyMeshExtractFaces(ptr->GetUnstructCells());
    polyMeshExportImport(
      &clac, ptr, MeshPath(meshID == 1 ? "output/cyl1_clipped_asym" : "output/cyl2_clipped_asym"), 1, true);
  }

  // VTK part if you want export
  // if(meshID == 1 || meshID == 2) {
  //   const FSString clippedKey = meshID == 1 ? "clippedMesh1" : "clippedMesh2";
  //   FSMesh* meshClippedPtr = data->GetMesh(clippedKey, false);
  //   if(meshClippedPtr && meshClippedPtr->IsInitialized()) {
  //     FSMeshData* ptr = meshClippedPtr->GetMeshData();

  //     if(!ptr->GetUnstructCells().HasLocalNumbering())
  //       ptr->GetUnstructCells().CreateLocalNumbering();

  //     exportMeshVTK(&clac, ptr,
  //                   MeshPath(meshID == 1 ? "output/cyl1_clipped_view" : "output/cyl2_clipped_view"));
  //   }
  // }
}

_FS_END_NAMESPACE
