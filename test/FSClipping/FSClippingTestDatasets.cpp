// CopyDatasets: volume datasets follow their cell parents, other datasets are skipped

#include "gtest/gtest.h"
#include <vector>

#include "FSClipping/FSMeshReconstruction.h"
#include "MockMixedMesh.hpp"

_FS_BEGIN_NAMESPACE

namespace {

// Volume-only mesh: Hexa8, Tetra4 then Poly3D pools, consecutive as a volume dataset requires
FSMesh BuildVolumeMesh(FSClac& clac, FS_intT nHexa, FS_intT nTetra, FS_intT nPoly3D)
{
  FSMesh mesh(&clac);
  mesh.BeginInitialization();
  FSMeshData& md = *mesh.GetMeshData();

  const FS_intT nNodes = FS_intT(mock::kCoords.size());
  FSIntArrayT node2Proc(FSCLAC_NPROCS(&clac) + 1);
  node2Proc.Fill(nNodes);
  node2Proc(0) = 0;
  md.InitUnstructNodes(node2Proc);

  FSIntArrayT hexa = mock::FixedRows(mock::Rows(nHexa, mock::kHexa), 8);
  FSIntArrayT tetra = mock::FixedRows(mock::Rows(nTetra, mock::kTetra), 4);
  md.InitUnstructCells(FSMeshEnums::CT_Hexa8, hexa);
  md.InitUnstructCells(FSMeshEnums::CT_Tetra4, tetra);

  FSIntRegisterT poly3D = mock::RaggedRows(mock::Rows(nPoly3D, mock::kPyramid));
  FSMeshPolyFaceStorage polyFaces;
  polyFaces.Init(nPoly3D);
  const FS_intT nFaces = FS_intT(mock::kPyramidFaces.size());
  for(FS_intT c = 0; c < nPoly3D; c++)
    polyFaces.SetNumFacesForPoly(c, nFaces);
  polyFaces.EndNumFacesSetup();
  for(FS_intT c = 0; c < nPoly3D; c++)
    for(FS_intT f = 0; f < nFaces; f++)
      polyFaces.SetNumNodesForFace(c, f, FS_intT(mock::kPyramidFaces[f].size()));
  polyFaces.EndNumNodesSetup();
  for(FS_intT c = 0; c < nPoly3D; c++)
    for(FS_intT f = 0; f < nFaces; f++)
      for(FS_intT n : mock::kPyramidFaces[f])
        polyFaces.AddFaceNode(c, f, n);
  md.InitUnstructCells(FSMeshEnums::CT_Poly3D, poly3D);
  md.InitUnstructCellFaces(FSMeshEnums::CT_Poly3D, polyFaces);

  mesh.EndInitialization();
  return mesh;
}

FSIntArrayT ToArray(const std::vector<FS_intT>& v)
{
  FSIntArrayT a(FS_intT(v.size()));
  for(FS_intT i = 0; i < FS_intT(v.size()); i++)
    a[i] = v[i];
  return a;
}

// Dataset "name" over `types`, row r = rows[r]
void AddDataset(FSMesh& mesh, const FSString& name, const std::vector<FS_intT>& types,
                const std::vector<std::vector<FS_floatT>>& rows)
{
  const FS_intT nVars = FS_intT(rows.empty() ? 2 : rows[0].size());
  FSStringArrayT names(nVars);
  FSDataSpecArrayT specs(nVars);
  for(FS_intT v = 0; v < nVars; v++) {
    names[v] = "Var";
    names[v].Add(v);
  }
  FSFloatArrayT values(FS_intT(rows.size()), nVars);
  for(FS_intT r = 0; r < FS_intT(rows.size()); r++)
    for(FS_intT v = 0; v < nVars; v++)
      values(r, v) = rows[r][v];
  mesh.GetMeshData()->GetUnstructCells().InitDataset(name, FSDatasetInfo(names, specs, ToArray(types)), values);
}

const FS_intT kHexa = FSMeshEnums::CT_Hexa8;
const FS_intT kTetra = FSMeshEnums::CT_Tetra4;
const FS_intT kPoly3D = FSMeshEnums::CT_Poly3D;

class FSCopyDatasetsTest : public ::testing::Test
{
protected:
  void Copy(const FSMesh& source, const FSTopologyData& topo, FSMesh& target)
  {
    FSMeshReconstruction(clac).CopyDatasets(source.GetMeshData()->GetUnstructCells(), topo,
                                            target.GetMeshData()->GetUnstructCells());
  }

  FSClac clac;
};

} // namespace

// Surface datasets are not copied yet
TEST_F(FSCopyDatasetsTest, SurfaceDatasetIsSkipped)
{
  FSMesh source = mock::BuildMixedMesh(clac);
  AddDataset(source, "Wall", {FSMeshEnums::CT_Quad4}, {{1, 2}});
  FSMesh target = BuildVolumeMesh(clac, 0, 0, 0);
  Copy(source, FSTopologyData(), target);

  EXPECT_FALSE(target.GetMeshData()->GetUnstructCells().HasDataset("Wall"));
}

// Covering Hexa8 + Tetra4 but not the source's Poly3D pool: skipped, never half-copied
TEST_F(FSCopyDatasetsTest, PartialVolumeDatasetIsSkipped)
{
  FSMesh source = mock::BuildMixedMesh(clac);
  AddDataset(source, "Part", {kHexa, kTetra}, {{1, 10}, {2, 20}});
  FSMesh target = BuildVolumeMesh(clac, 0, 0, 0);
  Copy(source, FSTopologyData(), target);

  EXPECT_FALSE(target.GetMeshData()->GetUnstructCells().HasDataset("Part"));
}

// Each row is its parent's row, whatever the parent type
TEST_F(FSCopyDatasetsTest, VolumeDatasetCopiesParentRows)
{
  FSMesh source = BuildVolumeMesh(clac, 1, 1, 1);
  AddDataset(source, "Sol", {kHexa, kTetra, kPoly3D}, {{1, 10}, {2, 20}, {3, 30}});

  // Target: one unclipped hexa, then two Poly3D clipped from the tetra and the hexa
  FSMesh target = BuildVolumeMesh(clac, 1, 0, 2);
  FSTopologyData topo;
  topo.cellParent[FSMeshEnums::CT_Hexa8] = ToArray({mock::Offset(source, FSMeshEnums::CT_Hexa8)});
  topo.cellParentType[FSMeshEnums::CT_Hexa8] = ToArray({kHexa});
  topo.cellParent[FSMeshEnums::CT_Poly3D] =
    ToArray({mock::Offset(source, FSMeshEnums::CT_Tetra4), mock::Offset(source, FSMeshEnums::CT_Hexa8)});
  topo.cellParentType[FSMeshEnums::CT_Poly3D] = ToArray({kTetra, kHexa});
  Copy(source, topo, target);

  const auto& md = target.GetMeshData()->GetUnstructCells();
  ASSERT_TRUE(md.HasDataset("Sol"));
  const FSUnstructDataset& d = md.GetDataset("Sol");
  const FSUnstructDataset& s = source.GetMeshData()->GetUnstructCells().GetDataset("Sol");
  ASSERT_EQ(d.GetNVars(), 2);
  EXPECT_EQ(d.GetNames()[0], s.GetNames()[0]);
  EXPECT_EQ(d.GetNames()[1], s.GetNames()[1]);
  // Every volume pool, even one empty here
  const FSIntArrayT& types = d.GetCellTypes();
  std::vector<FS_intT> typeList;
  for(FS_intT i = 0; i < types.Size(); i++)
    typeList.push_back(types[i]);
  EXPECT_EQ(typeList, (std::vector<FS_intT>{kHexa, kTetra, kPoly3D}));
  ASSERT_EQ(d.GetNCells(), 3);
  const FSFloatArrayT& v = d.GetValues();
  const std::vector<std::vector<FS_floatT>> expected = {{1, 10}, {2, 20}, {1, 10}};
  for(FS_intT r = 0; r < 3; r++)
    for(FS_intT k = 0; k < 2; k++)
      EXPECT_DOUBLE_EQ(v(r, k), expected[r][k]) << "row " << r << " var " << k;
}

// A target with no volume row still gets the dataset (same datasets on every proc)
TEST_F(FSCopyDatasetsTest, EmptyVolumeTargetStillGetsDataset)
{
  FSMesh source = BuildVolumeMesh(clac, 1, 1, 1);
  AddDataset(source, "Sol", {kHexa, kTetra, kPoly3D}, {{1, 10}, {2, 20}, {3, 30}});
  FSMesh target = BuildVolumeMesh(clac, 0, 0, 0);
  Copy(source, FSTopologyData(), target);

  const auto& md = target.GetMeshData()->GetUnstructCells();
  ASSERT_TRUE(md.HasDataset("Sol"));
  EXPECT_EQ(md.GetDataset("Sol").GetNCells(), 0);
}

_FS_END_NAMESPACE
