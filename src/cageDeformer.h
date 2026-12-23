/**
 * @file cageDeformer.h
 * @brief Cage Deformer plugin for Maya
 * @section LICENSE The MIT License
 * @section requirements: Eigen 3, Maya SDK, AffineLib
 * @version 0.30
 * @date 2026
 * @author Shizuo KAJI
 */

#pragma once

#include <maya/MFnPlugin.h>

#include <cstdint>
#include <map>
#include <memory>
#include <numeric>
#include <vector>
#include <unsupported/Eigen/MatrixFunctions>
#include <Eigen/Geometry>

#include "affinelib.h"
#include "tetrise.h"
#include "MeshMaya.h"
#include "laplacian.h"
#include "blendAff.h"
#include "distance.h"
#include "deformerConst.h"

using namespace Eigen;

class CageDeformerNode : public MPxDeformerNode {
public:
    EIGEN_MAKE_ALIGNED_OPERATOR_NEW

    CageDeformerNode()
        : initCageNumPolygons(-1),
          lastRebindVal(0),
          cageBindGen(1),
          reconstructGen(1) {}
    virtual MStatus deform(MDataBlock& data, MItGeometry& itGeo, const MMatrix& localToWorldMatrix, unsigned int mIndex);
    static void* creator();
    static MStatus initialize();

    static MTypeId id;
    static MString nodeName;
    static MObject aCageMesh;
    static MObject aCageMode;
    static MObject aBlendMode;
    static MObject aSymmetricFace;
    static MObject aRotationConsistency;
    static MObject aFrechetSum;
    static MObject aNormExponent;
    static MObject aNormaliseTet;
    static MObject aWeightMode;
    static MObject aEffectRadius;
    static MObject aReconstructCage;
    static MObject aRebindCage;
    static MObject aNormaliseWeight;
    static MObject aAreaWeighted;
    static MObject aNeighbourWeighting;
    static MObject aPositiveWeight;
    static MObject aWeightSmoothness;
    static MObject aAlgorithmVersion;
    static MObject aRestCagePoints;
    static MObject aRestGeomMatrix;

private:
    // Shared rest cage topology (avoids dangling MObject references across evaluations)
    bool lastUsedPersistedRest = false;
    std::vector<Vector3d> initCagePts;
    std::vector<int> initCageFaceListSym, initCageFaceCountSym;
    std::vector<int> initCageFaceListNoSym, initCageFaceCountNoSym;
    std::vector<vertex> initCageVertexList;
    int initCageNumPolygons;
    int lastRebindVal;
    uint64_t cageBindGen;
    uint64_t reconstructGen;

    struct GeomState {
        EIGEN_MAKE_ALIGNED_OPERATOR_NEW
        uint64_t appliedReconstructGen = 0;
        uint64_t appliedCageBindGen = 0;
        int initNumPts = -1;
        MMatrix prevLocalToWorld;
        bool hasPrevTransform = false;

        BlendAff B;
        Distance D;
        int numCageTet = 0;
        std::vector<Matrix4d> cageMatrixI;
        std::vector<std::vector<double>> w;
        std::vector<double> mlsCoverage;
        std::vector<int> cageFaceList;
        std::vector<Vector3d> cageTetCenter;
        std::vector<int> cageTetList;
        std::vector<edge> cageEdgeList;
        std::vector<vertex> cageVertexList;
        std::vector<double> cageTetWeight;
        std::vector<Matrix4d> cageMatrix;
    };
    std::map<unsigned int, std::unique_ptr<GeomState>> geomStates;
};
