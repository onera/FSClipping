import FSDM
import os
from FSDataManager import FSClac, FSLog, FSError, FSMeshEnums, FSFloatArray, FSStringArray, FSIntArray
from FSDataManager import FSDataSpecArray, FSDatasetInfo
from FSDataManager import FSDataManager

import FSClipping

# Clip two cylinders carrying a volume "Solution" dataset, then check that the clipped meshes carry the same values.
# Run on 6 procs: 1 clipper + 3 (cylinder 1) + 2 (cylinder 2).

VOLUME_TYPES = (FSMeshEnums.CT_Tetra4, FSMeshEnums.CT_Pyra5, FSMeshEnums.CT_Prism6, FSMeshEnums.CT_Hexa8,
                FSMeshEnums.CT_Poly3D)
DATASET = "Solution"


def MeshID(procID, nMesh1):
    if procID == 0:
        return 0
    elif procID <= nMesh1:
        return 1
    return 2


def VolumeTypes(mesh):
    # Volume types of the mesh, in the order of VOLUME_TYPES
    return [t for t in VOLUME_TYPES if mesh.HasCellType(t)]


def AddSolution(mesh, procID):
    # Two variables per volume cell: a value unique to (proc, row) and half of it
    types = VolumeTypes(mesh)
    nRows = sum(mesh.GetNCells(t) for t in types)
    values = FSFloatArray(nRows, 2)
    for r in range(nRows):
        v = float(procID * 10**7 + r)
        values[values.MapIndex(r, 0)] = v
        values[values.MapIndex(r, 1)] = 0.5 * v
    names = FSStringArray(2)
    names[0] = "Rho"
    names[1] = "RhoE"
    typeArray = FSIntArray(len(types))
    for i, t in enumerate(types):
        typeArray[i] = int(t)
    mesh.InitUnstructDataset(DATASET, FSDatasetInfo(names, FSDataSpecArray(2), typeArray), values) or \
        FSError.SetAndExit("cannot create the dataset")


def SortedRows(mesh):
    # Owned local rows of the dataset as sorted tuples: cells stay on their proc, so no gather is needed
    values = mesh.GetUnstructDataset(DATASET).GetValues()
    rows = []
    first = 0
    for t in VolumeTypes(mesh):
        # Owned cells come first in each pool; the clipped mesh carries no ghost cells
        rows += [(values[values.MapIndex(r, 0)], values[values.MapIndex(r, 1)])
                 for r in range(first, first + mesh.GetNOwnedCells(t))]
        first += mesh.GetNCells(t)
    return sorted(rows)


def CheckCopy(clac, original, clipped):
    if not clipped.HasUnstructDataset(DATASET):
        FSError.SetAndExit("the clipped mesh has no '%s' dataset" % DATASET)
    dsOrig = original.GetUnstructDataset(DATASET)
    dsClip = clipped.GetUnstructDataset(DATASET)
    for i in range(dsOrig.GetNVars()):
        if str(dsOrig.GetNames()[i]) != str(dsClip.GetNames()[i]):
            FSError.SetAndExit("variable names differ")
        if str(dsOrig.GetSpecs()[i].ToString()) != str(dsClip.GetSpecs()[i].ToString()):
            FSError.SetAndExit("variable specs differ")
    nOrig = sum(original.GetNGlobalCells(t) for t in VolumeTypes(original))
    nClip = sum(clipped.GetNGlobalCells(t) for t in VolumeTypes(clipped))
    if nOrig != nClip:
        FSError.SetAndExit("global volume cell count differs: %d != %d" % (nOrig, nClip))
    if SortedRows(original) != SortedRows(clipped):
        FSError.SetAndExit("dataset values differ")
    FSLog(clac, 0, "Datasets copied : OK")


inputDir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "test", "Mesh", "input")

# --- parallel setup
globalClac = FSClac()
nProcMesh1 = 3
nProcMesh2 = 2
if nProcMesh1 + nProcMesh2 != globalClac.NWorldProcs() - 1:
    FSError.SetAndExit("Wrong number of mpi process were chosen.")

procID = globalClac.WorldProcID()
meshID = MeshID(procID, nProcMesh1)
clac = FSClac()
globalClac.DivideIntoGroups(meshID, clac)
dm = FSDataManager(globalClac)

# --- load each cylinder on its procs and attach the solution
original = None
if meshID in (1, 2):
    original = dm.GetMesh("original%d" % meshID, clac)
    meshOps = (("ImportMeshTAU", {"MeshFilename": os.path.join(inputDir, "mesh_cylinder_%d.grid" % meshID)}),
               "RepartitionMeshRCB",
               "CreateLocalNumbering",
              )
    original.DoOps(meshOps) or FSError.PrintAndExit()
    AddSolution(original, procID)

# --- clip
dataManagerOps = (("ClippedMesh", {"MeshKeyOrig1"   : "original1",
                                   "MeshKeyOrig2"   : "original2",
                                   "MeshKeyClipped1": "clippedMesh1",
                                   "MeshKeyClipped2": "clippedMesh2",
                                   "ClippedMarker1" : 1,
                                   "ClippedMarker2" : 1,
                                   "Tolerance"      : 1e-8,
                                  }),)
dm.DoOps(dataManagerOps) or FSError.PrintAndExit()

# --- compare the clipped dataset with the original one
if meshID in (1, 2):
    clippedKey = "clippedMesh%d" % meshID
    if not dm.HasMesh(clippedKey):
        FSError.SetAndExit("missing clipped mesh")
    CheckCopy(clac, original, dm.GetMesh(clippedKey, False))
