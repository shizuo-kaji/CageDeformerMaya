/**
 * @file cageDeformerARAP.h
 * @brief Cage Deformer with ARAP regularization plugin for Maya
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
#include <Eigen/Sparse>

#include "affinelib.h"
#include "tetrise.h"
#include "deformerConst.h"
#include "MeshMaya.h"
#include "laplacian.h"
#include "blendAff.h"
#include "distance.h"

typedef Eigen::SparseMatrix<double> SpMat;
typedef Eigen::Triplet<double> T;

using namespace Eigen;

class CageDeformerARAPNode : public MPxDeformerNode {
public:
    EIGEN_MAKE_ALIGNED_OPERATOR_NEW

    CageDeformerARAPNode()
        : initCageNumPolygons(-1),
          lastRebindVal(0),
          cageBindGen(1),
          arapGen(1) {}
    virtual MStatus deform(MDataBlock& data, MItGeometry& itGeo, const MMatrix& localToWorldMatrix, unsigned int mIndex);
    static void* creator();
    static MStatus initialize();

    static MTypeId id;
    static MString nodeName;
    static MObject aARAP;
    static MObject aRebindCage;
    static MObject aCageMesh;
    static MObject aTetMode;
    static MObject aCageMode;
    static MObject aBlendMode;
    static MObject aRotationConsistency;
    static MObject aFrechetSum;
    static MObject aConstraintMode;
    static MObject aConstraintWeight;
    static MObject aNormExponent;
    static MObject aNormaliseTet;
    static MObject aTransWeight;
    static MObject aSymmetricFace;
    static MObject aWeightMode;
    static MObject aEffectRadius;
    static MObject aConstraintRadius;
    static MObject aIteration;
    static MObject aNormaliseWeight;
    static MObject aAreaWeighted;
    static MObject aNeighbourWeighting;
    static MObject aPositiveWeight;
    static MObject aWeightSmoothness;
    static MObject aAlgorithmVersion;
    static MObject aRestCagePoints;
    static MObject aRestGeomMatrix;

private:
    bool lastUsedPersistedRest = false;
    std::vector<Vector3d> initCagePts;
    std::vector<int> initCageFaceListSym, initCageFaceCountSym;
    std::vector<int> initCageFaceListNoSym, initCageFaceCountNoSym;
    std::vector<vertex> initCageVertexList;
    int initCageNumPolygons;
    int lastRebindVal;
    uint64_t cageBindGen;
    uint64_t arapGen;

    struct GeomState {
        EIGEN_MAKE_ALIGNED_OPERATOR_NEW
        uint64_t appliedArapGen = 0;
        uint64_t appliedCageBindGen = 0;
        int initNumPts = -1;
        MMatrix prevLocalToWorld;
        bool hasPrevTransform = false;

        BlendAff B;
        Laplacian mesh;
        Distance D;
        int numCageTet = 0;
        short isError = 0;
        std::vector<std::vector<double>> w;
        std::vector<double> mlsCoverage;
        std::vector<Vector3d> tetCenter;
        std::vector<Matrix4d> cageMatrixI;
        std::vector<int> cageFaceList;
        std::vector<Vector3d> cageTetCenter;
        std::vector<int> cageTetList;
        std::vector<edge> cageEdgeList;
        std::vector<vertex> cageVertexList;
        std::vector<double> cageTetWeight;
        std::vector<edge> edgeList;
        std::vector<vertex> vertexList;
        std::vector<int> faceList;
        std::vector<Vector3d> pts;
        std::vector<T> constraint;
        std::vector<Matrix4d> cageMatrix;
        std::vector<Matrix4d> A, blendedSE;
        std::vector<Matrix3d> blendedR, blendedS;
        std::vector<Vector3d> new_pts;
        std::vector<Matrix4d> Q;
        std::vector<double> dummy_weight;
    };
    std::map<unsigned int, std::unique_ptr<GeomState>> geomStates;
};
