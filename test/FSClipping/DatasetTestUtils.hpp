// test/FSClipping/DatasetTestUtils.hpp

#ifndef DATASETTESTUTILS_HPP
#define DATASETTESTUTILS_HPP

#include <FSCellInfo.h>
#include <FSMesh.h>
#include <FSMeshData.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <vector>

#include "gtest/gtest.h"

_FS_BEGIN_NAMESPACE

// A clipped cell keeps its parent's node bounding box (original nodes kept, new vertices on the parent's faces),
// so a dataset holding that box's center checks that each row went to the right cell.
namespace datasettest {

// Volume pools of the mesh, even empty ones, in pool order
inline std::vector<FSMeshEnums::CellType> VolumePools(const FSUnstructMeshData& um)
{
  std::map<FS_intT, FSMeshEnums::CellType> byIndex;
  for(FS_intT i = 0; i < FSMESH_NUNSTRUCTVOLUMECELLTYPES; ++i) {
    const FSMeshEnums::CellType t = FSMeshEnums::cUnstructVolumeCellTypes[i];
    if(um.HasCellPool(t))
      byIndex[um.GetCellPoolIndex(t)] = t;
  }
  std::vector<FSMeshEnums::CellType> types;
  for(const auto& [index, t] : byIndex)
    types.push_back(t);
  return types;
}

// Node bounding-box center of every volume cell, in pool order; needs a local node numbering
inline std::vector<std::array<FS_floatT, 3>> BBoxCenters(FSMesh& mesh)
{
  FSUnstructMeshData& um = mesh.GetMeshData()->GetUnstructCells();
  if(!um.HasLocalNumbering())
    um.CreateLocalNumbering();
  FSQuantityDescArrayT desc;
  FSFloatArrayT coords;
  FS_intT nodeOffset = 0;
  EXPECT_TRUE(um.GetCoordinates3D(desc, coords, nodeOffset));

  std::vector<std::array<FS_floatT, 3>> centers;
  for(const FSMeshEnums::CellType t : VolumePools(um)) {
    const FSCellPool& pool = *um.GetCellPool(t);
    for(FS_intT i = 0; i < pool.GetNCells(); ++i) {
      // Pool arrays are indexed by the cell number in the mesh (pool offset + rank), not by the rank
      const FS_intT c = pool.GetOffset() + i;
      std::array<FS_floatT, 3> lo{1e300, 1e300, 1e300}, hi{-1e300, -1e300, -1e300};
      for(FS_intT n = 0; n < FSCellInfo::NNodes(t, pool, c); ++n) {
        const FS_intT node = FSCellInfo::GetCellNode(t, pool, c, n) - nodeOffset;
        EXPECT_TRUE(node >= 0 && node < coords.Size(0)) << "node " << node << " of cell " << c;
        if(node < 0 || node >= coords.Size(0))
          return {};
        for(FS_intT d = 0; d < 3; ++d) {
          lo[d] = std::min(lo[d], coords(node, d));
          hi[d] = std::max(hi[d], coords(node, d));
        }
      }
      centers.push_back({0.5 * (lo[0] + hi[0]), 0.5 * (lo[1] + hi[1]), 0.5 * (lo[2] + hi[2])});
    }
  }
  return centers;
}

// 3-variable dataset over all volume pools: row = center of the cell's node bounding box
inline void AddBBoxCenterDataset(FSMesh& mesh, const FSString& name)
{
  const auto centers = BBoxCenters(mesh);
  FSUnstructMeshData& um = mesh.GetMeshData()->GetUnstructCells();
  const auto types = VolumePools(um);
  FSIntArrayT typeArray(FS_intT(types.size()));
  for(FS_intT i = 0; i < FS_intT(types.size()); ++i)
    typeArray[i] = types[i];
  FSStringArrayT names(3);
  names[0] = "CenterX";
  names[1] = "CenterY";
  names[2] = "CenterZ";
  FSDataSpecArrayT specs(3);
  FSFloatArrayT values(FS_intT(centers.size()), 3);
  for(FS_intT r = 0; r < FS_intT(centers.size()); ++r)
    for(FS_intT d = 0; d < 3; ++d)
      values(r, d) = centers[r][d];
  um.InitDataset(name, FSDatasetInfo(names, specs, typeArray), values);
}

// Every volume row of the clipped mesh holds the center of the clipped cell's own bounding box
inline void ExpectBBoxCenterDataset(FSMesh& clipped, const FSString& name, FS_floatT tol)
{
  const auto centers = BBoxCenters(clipped);
  const FSUnstructMeshData& um = clipped.GetMeshData()->GetUnstructCells();
  ASSERT_TRUE(um.HasDataset(name));
  const FSUnstructDataset& dataset = um.GetDataset(name);

  const auto types = VolumePools(um);
  const FSIntArrayT& spanned = dataset.GetCellTypes();
  ASSERT_EQ(spanned.Size(), FS_intT(types.size()));
  for(FS_intT i = 0; i < spanned.Size(); ++i)
    EXPECT_EQ(spanned[i], FS_intT(types[i]));

  ASSERT_EQ(dataset.GetNCells(), FS_intT(centers.size()));
  const FSFloatArrayT& values = dataset.GetValues();
  FS_intT nWrong = 0;
  for(FS_intT r = 0; r < FS_intT(centers.size()); ++r)
    for(FS_intT d = 0; d < 3; ++d)
      if(std::abs(values(r, d) - centers[r][d]) > tol)
        ++nWrong;
  EXPECT_EQ(nWrong, 0) << "values not matching their cell's bounding-box center";
}

} // namespace datasettest

_FS_END_NAMESPACE

#endif
