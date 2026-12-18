#ifndef FSMESHRECONSTRUCTION_H
#define FSMESHRECONSTRUCTION_H

#include "FSClipping/FSTopologyData.h"
#include <FSMesh.h>
#include <FSUnstructMeshData.h>
#include <map>
#include <set>
#include <vector>


_FS_BEGIN_NAMESPACE

// Shape of the clipped mesh: key = cell pool to create, value = its attribute names
using FSPoolLayout = std::map<FSMeshEnums::CellType, std::set<FSString>>;

// How a dataset of the original mesh maps onto the clipped mesh: types spanned there, and source row of each new row
struct FSDatasetRowMap {
  FSIntArrayT cellTypes;           // in the clipped mesh's pool order
  std::vector<FS_intT> sourceRows; // one per new row, index into the original dataset's values
};

class FSMeshReconstruction
{
public:
  explicit FSMeshReconstruction(FSClac& clac) : clac_(clac){};

  FSMesh Build(const FSUnstructMeshData& meshDataOriginal, FSTopologyData& topologyData);

  // Same attribute names on every proc, from the layout of the original mesh
  void CopyCellAttributes(const FSUnstructMeshData& meshData, const FSTopologyData& topo,
                          FSUnstructMeshData& meshDataNew);

  void CopyAttributes(const FSMesh& meshOriginal, FSMesh& meshClipped);

  // Recreate on meshDataNew every dataset of meshDataOriginal that a mapper handles; others are logged and skipped
  void CopyDatasets(const FSUnstructMeshData& meshDataOriginal, const FSTopologyData& topo,
                    FSUnstructMeshData& meshDataNew);

private:
  // Volume datasets spanning all cells of all original volume pools; false for any other dataset
  static bool MapVolumeDataset(const FSUnstructMeshData& meshDataOriginal, const FSUnstructDataset& dataset,
                               const FSTopologyData& topo, const FSUnstructMeshData& meshDataNew,
                               FSDatasetRowMap& rowMap);

  // Build the new values (row r <- original row sourceRows[r]) and register them under the same name, names and specs
  static void InitMappedDataset(const FSString& name, const FSUnstructDataset& dataset, const FSDatasetRowMap& rowMap,
                                FSUnstructMeshData& meshDataNew);

  /*
    Parallel assembly of the distributed node numbering :
      1 - Decide ownership of nodes shared across procs, keyed by their exact identity (nodeGlobalNumbers)
      2 - Compute the contiguous distributed numbering
      3 - Remap cell2NodePoly2D/Poly3D/cell2NodeInner in place.
    We do the remapping because each node is owned by exactly one proc (contiguous ranges per proc) and cell2node
    references those global numbers.
  */
  void RemapToDistributedNumbering(FSTopologyData& topo, std::vector<FS_intT>& ownedLocalRows,
                                   FSIntArrayT& ownedGlobalNumbers);

  // Read from the original mesh, whose pools and attributes are the same on every proc: no communication needed
  static FSPoolLayout PoolLayout(const FSUnstructMeshData& meshData);

  FSClac& clac_;
};


_FS_END_NAMESPACE

#endif