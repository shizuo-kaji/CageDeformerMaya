/**
 * @file cageDeformer.cpp
 * @brief Cage Deformer plugin for Maya
 * @section LICENSE The MIT License
 * @section requirements: Eigen 3, Maya SDK, AffineLib
 * @version 0.30
 * @date 2026
 * @author Shizuo KAJI
 */

#include "mayaHeaders.h"
#include "cageDeformer.h"

#include <algorithm>
#include <cmath>

using namespace Eigen;
using namespace AffineLib;
using namespace Tetrise;

MTypeId CageDeformerNode::id(0x00000200);
MString CageDeformerNode::nodeName("cageDeformer");
MObject CageDeformerNode::aCageMesh;
MObject CageDeformerNode::aCageMode;
MObject CageDeformerNode::aSymmetricFace;
MObject CageDeformerNode::aBlendMode;
MObject CageDeformerNode::aRotationConsistency;
MObject CageDeformerNode::aFrechetSum;
MObject CageDeformerNode::aNormExponent;
MObject CageDeformerNode::aWeightMode;
MObject CageDeformerNode::aNormaliseTet;
MObject CageDeformerNode::aReconstructCage;
MObject CageDeformerNode::aRebindCage;
MObject CageDeformerNode::aEffectRadius;
MObject CageDeformerNode::aNormaliseWeight;
MObject CageDeformerNode::aAreaWeighted;
MObject CageDeformerNode::aNeighbourWeighting;
MObject CageDeformerNode::aPositiveWeight;

void* CageDeformerNode::creator() { return new CageDeformerNode; }

MStatus CageDeformerNode::deform(MDataBlock& data, MItGeometry& itGeo, const MMatrix& localToWorldMatrix, unsigned int mIndex) {
    MStatus status;
    syncMayaOpenMPThreads();

    float env = data.inputValue(envelope).asFloat();
    if (env <= 0.0f) {
        return MS::kSuccess;
    }

    MObject oCageMesh = data.inputValue(aCageMesh).asMesh();
    short blendMode = data.inputValue(aBlendMode).asShort();
    if (oCageMesh.isNull() || blendMode == BM_OFF) {
        return MS::kSuccess;
    }

    short weightMode = data.inputValue(aWeightMode).asShort();
    short cageMode = data.inputValue(aCageMode).asShort();
    bool rotationConsistencyVal = data.inputValue(aRotationConsistency).asBool();
    bool frechetSum = data.inputValue(aFrechetSum).asBool();
    bool symmetricFace = data.inputValue(aSymmetricFace).asBool();
    bool normaliseTet = data.inputValue(aNormaliseTet).asBool();
    bool areaWeighted = data.inputValue(aAreaWeighted).asBool();
    double effectRadius = std::max(data.inputValue(aEffectRadius).asDouble(), 1e-8);
    double normExponent = data.inputValue(aNormExponent).asDouble();
    int rebindVal = data.inputValue(aRebindCage).asInt();

    if (!data.isClean(aReconstructCage)) {
        ++reconstructGen;
        data.setClean(aReconstructCage);
    }

    MFnMesh fnCageMesh(oCageMesh, &status);
    CHECK_MSTATUS_AND_RETURN_IT(status);
    MPointArray cagePoints;
    fnCageMesh.getPoints(cagePoints, MSpace::kWorld);
    int numCagePts = static_cast<int>(cagePoints.length());
    int numCagePolys = fnCageMesh.numPolygons();
    if (numCagePts == 0 || numCagePolys == 0) {
        return MS::kSuccess;
    }

    std::vector<Vector3d> cagePts(numCagePts);
    for (int i = 0; i < numCagePts; i++) {
        cagePts[i] << cagePoints[i].x, cagePoints[i].y, cagePoints[i].z;
    }

    bool rebindTriggered = (rebindVal != lastRebindVal);
    bool cageChanged = rebindTriggered ||
                       (static_cast<int>(initCagePts.size()) != numCagePts) ||
                       (initCageNumPolygons != numCagePolys);
    if (cageChanged) {
        initCagePts = cagePts;
        initCageNumPolygons = numCagePolys;
        lastRebindVal = rebindVal;
        ++cageBindGen;
        makeFaceList(oCageMesh, initCageFaceListSym, initCageFaceCountSym, true);
        makeFaceList(oCageMesh, initCageFaceListNoSym, initCageFaceCountNoSym, false);
        makeVertexList(oCageMesh, initCageVertexList);
    }

    // Load target mesh pts (keep local rest copy for envelope & painted weight blending)
    MPointArray Mpts;
    itGeo.allPositions(Mpts);
    MPointArray origLocalPts = Mpts;
    int numPts = static_cast<int>(Mpts.length());
    if (numPts == 0) {
        return MS::kSuccess;
    }

    auto& gsPtr = geomStates[mIndex];
    if (!gsPtr) {
        gsPtr.reset(new GeomState());
    }
    GeomState& gs = *gsPtr;
    BlendAff& B = gs.B;
    B.rotationConsistency = rotationConsistencyVal;
    Distance& D = gs.D;
    int& numCageTet = gs.numCageTet;
    auto& cageMatrixI = gs.cageMatrixI;
    auto& w = gs.w;
    auto& cageFaceList = gs.cageFaceList;
    auto& cageTetCenter = gs.cageTetCenter;
    auto& cageTetList = gs.cageTetList;
    auto& cageEdgeList = gs.cageEdgeList;
    auto& cageVertexList = gs.cageVertexList;
    auto& cageTetWeight = gs.cageTetWeight;
    auto& cageMatrix = gs.cageMatrix;

    const bool targetCountChanged = (numPts != gs.initNumPts);
    const bool transformChanged = !gs.hasPrevTransform || !(gs.prevLocalToWorld == localToWorldMatrix);
    const MMatrix worldToLocal = localToWorldMatrix.inverse();
    std::vector<Vector3d> pts(numPts);
    for (int j = 0; j < numPts; j++) {
        MPoint wp = Mpts[j] * localToWorldMatrix;
        pts[j] << wp.x, wp.y, wp.z;
    }

    // Read per-vertex painted weights multiplied by envelope
    std::vector<double> vWeights(numPts, static_cast<double>(env));
    for (int i = 0; !itGeo.isDone(); itGeo.next()) {
        vWeights[i++] = static_cast<double>(env) * static_cast<double>(weightValue(data, mIndex, itGeo.index()));
    }

    // Recompute cage data & weights when parameters, cage, or geometry change
    if (gs.appliedReconstructGen != reconstructGen || gs.appliedCageBindGen != cageBindGen ||
        targetCountChanged || transformChanged) {
        gs.initNumPts = numPts;
        gs.prevLocalToWorld = localToWorldMatrix;
        gs.hasPrevTransform = true;
        gs.appliedReconstructGen = reconstructGen;
        gs.appliedCageBindGen = cageBindGen;
        std::vector<int> cageFaceCount;
        cageVertexList = initCageVertexList;

        if (cageMode == TM_FACE || cageMode == TM_EDGE || cageMode == TM_VERTEX || cageMode == TM_VFACE) {
            if (symmetricFace) {
                cageFaceList = initCageFaceListSym;
                cageFaceCount = initCageFaceCountSym;
            } else {
                cageFaceList = initCageFaceListNoSym;
                cageFaceCount = initCageFaceCountNoSym;
            }
            std::vector<Matrix4d> initCageMatrix;
            makeEdgeList(cageFaceList, cageEdgeList);
            makeTetList(cageMode, numCagePts, cageFaceList, cageEdgeList, cageVertexList, cageTetList);
            makeTetMatrix(cageMode, initCagePts, cageTetList, cageFaceList, cageEdgeList, cageVertexList, initCageMatrix, cageTetWeight, normaliseTet);
            makeTetCenterList(cageMode, initCagePts, cageTetList, cageTetCenter);
            numCageTet = static_cast<int>(cageTetList.size() / 4);
            cageMatrixI.resize(numCageTet);
            for (int i = 0; i < numCageTet; i++) {
                FullPivLU<Matrix4d> lu(initCageMatrix[i]);
                if (lu.isInvertible() && std::abs(initCageMatrix[i].determinant()) > 1e-15) {
                    cageMatrixI[i] = lu.inverse();
                } else {
                    Matrix4d MtM = initCageMatrix[i].transpose() * initCageMatrix[i] + 1e-10 * Matrix4d::Identity();
                    cageMatrixI[i] = MtM.ldlt().solve(initCageMatrix[i].transpose());
                }
            }
        } else {
            cageFaceList = initCageFaceListNoSym;
            cageFaceCount = initCageFaceCountNoSym;
            numCageTet = numCagePts;
        }

        if (numCageTet == 0) {
            return MS::kSuccess;
        }

        if (!areaWeighted) {
            cageTetWeight.assign(numCageTet, 1.0);
        }

        D.setNum(numCageTet, numPts, 0);
        if (cageMode != CM_MVC) {
            D.computeCageDistPts(cageMode, pts, initCagePts, cageTetList);
        }

        w.resize(numPts);
        for (int j = 0; j < numPts; j++) {
            w[j].assign(numCageTet, 0.0);
        }

        switch (cageMode) {
            case TM_FACE:
                for (int i = 0; i < numCageTet; i++) {
                    if (i < static_cast<int>(cageFaceCount.size()) && cageFaceCount[i] > 0) {
                        cageTetWeight[i] /= cageFaceCount[i];
                    }
                }
                break;
            case TM_EDGE:
                for (size_t i = 0; i < cageEdgeList.size(); i++) {
                    for (int k = 0; k < 2; k++) {
                        int fi = cageEdgeList[i].faces[k];
                        if (fi >= 0 && fi < static_cast<int>(cageFaceCount.size()) && cageFaceCount[fi] > 0) {
                            cageTetWeight[2 * i + k] /= cageFaceCount[fi];
                        }
                    }
                }
                break;
            case TM_VERTEX:
            case TM_VFACE: {
                int cur = 0;
                for (int i = 0; i < numCagePts; i++) {
                    int nTri = static_cast<int>(cageVertexList[i].connectedTriangles.size() / 2);
                    for (int k = 0; k < nTri; k++) {
                        if (nTri > 0 && cur < numCageTet) {
                            cageTetWeight[cur] /= nTri;
                        }
                        cur++;
                    }
                }
                break;
            }
            default:
                cageTetWeight.assign(numCageTet, 1.0);
                break;
        }

        if (cageMode == CM_MVC) {
            D.MVC(pts, initCagePts, initCageFaceListNoSym, w);
        } else if (weightMode == WM_INV_DISTANCE) {
            for (int j = 0; j < numPts; j++) {
                for (int i = 0; i < numCageTet; i++) {
                    double d = std::max(D.distPts[i][j], 1e-8);
                    w[j][i] = cageTetWeight[i] / std::pow(d, normExponent);
                }
            }
        } else if (weightMode == WM_CUTOFF_DISTANCE) {
            double delta = (cageMode & CM_MLS) ? 1e-12 : 0.0;
            for (int j = 0; j < numPts; j++) {
                for (int i = 0; i < numCageTet; i++) {
                    w[j][i] = (D.distPts[i][j] > effectRadius)
                        ? delta
                        : cageTetWeight[i] * std::pow((effectRadius - D.distPts[i][j]) / effectRadius, normExponent);
                }
            }
        } else if (weightMode & WM_HARMONIC) {
            Laplacian harmonicWeighting;
            int dim = makeFaceTet(data, input, inputGeom, mIndex, pts, harmonicWeighting.tetList, harmonicWeighting.tetMatrix, harmonicWeighting.tetWeight);
            if (dim <= 0) return MS::kFailure;
            harmonicWeighting.numTet = static_cast<int>(harmonicWeighting.tetList.size() / 4);
            std::vector<T> weightConstraint(numCageTet);
            D.findClosestPts();
            for (int i = 0; i < numCageTet; i++) {
                weightConstraint[i] = T(i, D.closestPts[i], cageTetWeight[i]);
            }
            if (data.inputValue(aNeighbourWeighting).asBool()) {
                for (int i = 0; i < numCageTet; i++) {
                    for (int j = 0; j < numPts; j++) {
                        if (D.distPts[i][j] < effectRadius) {
                            weightConstraint.push_back(T(i, j, cageTetWeight[i]));
                        }
                    }
                }
            }
            int numConstraint = static_cast<int>(weightConstraint.size());
            harmonicWeighting.constraintWeight.resize(numConstraint);
            harmonicWeighting.constraintVal.resize(numConstraint, numCageTet);
            harmonicWeighting.constraintVal.setZero();
            for (int i = 0; i < numConstraint; i++) {
                harmonicWeighting.constraintVal(i, weightConstraint[i].row()) = weightConstraint[i].value();
                harmonicWeighting.constraintWeight[i] = std::make_pair(weightConstraint[i].col(), weightConstraint[i].value());
            }
            if (!areaWeighted) {
                harmonicWeighting.tetWeight.assign(harmonicWeighting.numTet, 1.0);
            }
            int isError = 0;
            if (weightMode == WM_HARMONIC_ARAP) {
                harmonicWeighting.computeTetMatrixInverse();
                harmonicWeighting.dim = numPts + harmonicWeighting.numTet;
                isError = harmonicWeighting.ARAPprecompute();
            } else {
                harmonicWeighting.dim = numPts;
                isError = harmonicWeighting.cotanPrecompute();
            }
            if (isError > 0) return MS::kFailure;
            harmonicWeighting.harmonicSolve();
            for (int i = 0; i < numCageTet; i++) {
                for (int j = 0; j < numPts; j++) {
                    w[j][i] = harmonicWeighting.Sol(j, i);
                }
            }
        }

        if (cageMode != CM_MVC) {
            if (data.inputValue(aPositiveWeight).asBool()) {
                for (int j = 0; j < numPts; j++) {
                    for (int i = 0; i < numCageTet; i++) {
                        w[j][i] = std::max(w[j][i], 0.0);
                    }
                }
            }
            bool normaliseWeight = data.inputValue(aNormaliseWeight).asBool();
            for (int j = 0; j < numPts; j++) {
                double sum = std::accumulate(w[j].begin(), w[j].end(), 0.0);
                if ((sum > 1.0 || normaliseWeight || (cageMode & CM_MLS)) && std::abs(sum) > 1e-15) {
                    for (int i = 0; i < numCageTet; i++) {
                        w[j][i] /= sum;
                    }
                }
            }
        }
    }

    // Deform target vertices
    if (numCageTet == 0 || static_cast<int>(w.size()) != numPts) {
        return MS::kSuccess;
    }
    if (cageMode == TM_FACE || cageMode == TM_EDGE || cageMode == TM_VERTEX || cageMode == TM_VFACE) {
        B.setNum(numCageTet);
        std::vector<double> dummy_weight;
        makeTetMatrix(cageMode, cagePts, cageTetList, cageFaceList, cageEdgeList,
                      cageVertexList, cageMatrix, dummy_weight, normaliseTet);
        for (int i = 0; i < numCageTet; i++) {
            B.Aff[i] = cageMatrixI[i] * cageMatrix[i];
        }
        B.parametrise(blendMode);

#pragma omp parallel for
        for (int j = 0; j < numPts; j++) {
            Matrix4d mat = Matrix4d::Identity();
            if (blendMode == BM_SRL) {
                Matrix3d SS = expSym(blendMat(B.logS, w[j]));
                Vector3d l = blendMat(B.L, w[j]);
                Matrix3d RR = frechetSum ? frechetSO(B.R, w[j]) : expSO(blendMat(B.logR, w[j]));
                mat = pad(SS * RR, l);
            } else if (blendMode == BM_SSE) {
                Matrix3d SS = expSym(blendMat(B.logS, w[j]));
                Matrix4d RR = expSE(blendMat(B.logSE, w[j]));
                mat = pad(SS, Vector3d::Zero()) * RR;
            } else if (blendMode == BM_LOG3) {
                Matrix3d RR = blendMat(B.logGL, w[j]).exp();
                Vector3d l = blendMat(B.L, w[j]);
                mat = pad(RR, l);
            } else if (blendMode == BM_LOG4) {
                mat = blendMat(B.logAff, w[j]).exp();
            } else if (blendMode == BM_SQL) {
                Vector4d q = blendQuat(B.quat, w[j]);
                Vector3d l = blendMat(B.L, w[j]);
                Matrix3d SS = blendMatLin(B.S, w[j]);
                Quaternion<double> Q(q[3], q[0], q[1], q[2]);
                Q.normalize();
                Matrix3d RR = Q.toRotationMatrix().transpose();
                mat = pad(SS * RR, l);
            } else if (blendMode == BM_AFF) {
                mat = blendMatLin(B.Aff, w[j]);
            }
            RowVector4d p = pad(pts[j]) * mat;
            MPoint dp(p[0], p[1], p[2]);
            dp *= worldToLocal;
            double wv = vWeights[j];
            Mpts[j] = origLocalPts[j] + (dp - origLocalPts[j]) * wv;
        }
    } else if (cageMode == CM_MVC) {
#pragma omp parallel for
        for (int j = 0; j < numPts; j++) {
            Vector3d wp = Vector3d::Zero();
            for (int i = 0; i < numCagePts; i++) {
                wp += cagePts[i] * w[j][i];
            }
            MPoint dp(wp[0], wp[1], wp[2]);
            dp *= worldToLocal;
            double wv = vWeights[j];
            Mpts[j] = origLocalPts[j] + (dp - origLocalPts[j]) * wv;
        }
    } else if (cageMode & CM_MLS) {
#pragma omp parallel for
        for (int j = 0; j < numPts; j++) {
            Vector3d icenter = Vector3d::Zero();
            Vector3d center = Vector3d::Zero();
            for (int i = 0; i < numCagePts; i++) {
                icenter += w[j][i] * initCagePts[i];
                center += w[j][i] * cagePts[i];
            }
            MatrixXd p(3, numCagePts), q(3, numCagePts);
            for (int i = 0; i < numCagePts; i++) {
                p.col(i) = w[j][i] * (initCagePts[i] - icenter);
                q.col(i) = w[j][i] * (cagePts[i] - center);
            }
            Matrix3d PP = p * p.transpose();
            Matrix3d PQ = p * q.transpose();
            double trPP = PP.trace();
            Matrix3d M = Matrix3d::Identity();
            if (trPP > 1e-15 && PQ.squaredNorm() > 1e-24) {
                if (cageMode == CM_MLS_AFF) {
                    double reg = std::max(1e-10 * trPP, 1e-12);
                    M = Matrix3d::Identity() + (PP + reg * Matrix3d::Identity()).ldlt().solve(p * (q - p).transpose());
                } else {
                    JacobiSVD<Matrix3d> svd(PQ, ComputeFullU | ComputeFullV);
                    if (svd.singularValues()[1] < 1e-7 * svd.singularValues()[0]) {
                        M = rotationFromRank1SVD(svd.matrixU().col(0), svd.matrixV().col(0));
                        if (cageMode == CM_MLS_SIM) {
                            M *= svd.singularValues()[0] / trPP;
                        }
                    } else {
                        Matrix3d sgn = Matrix3d::Identity();
                        if ((svd.matrixU() * svd.matrixV().transpose()).determinant() < 0.0) {
                            sgn(2, 2) = -1.0;
                        }
                        M = svd.matrixU() * sgn * svd.matrixV().transpose();
                        if (cageMode == CM_MLS_SIM) {
                            M *= svd.singularValues().dot(sgn.diagonal()) / trPP;
                        }
                    }
                }
            }
            RowVector4d v = pad(pts[j] - icenter) * pad(M, center);
            MPoint dp(v[0], v[1], v[2]);
            dp *= worldToLocal;
            double wv = vWeights[j];
            Mpts[j] = origLocalPts[j] + (dp - origLocalPts[j]) * wv;
        }
    }

    itGeo.setAllPositions(Mpts);
    return MS::kSuccess;
}

MStatus CageDeformerNode::initialize() {
    MFnTypedAttribute tAttr;
    MFnNumericAttribute nAttr;
    MFnEnumAttribute eAttr;

    aReconstructCage = nAttr.create("reconstructCage", "reconstructCage", MFnNumericData::kBoolean, true);
    nAttr.setHidden(true);
    nAttr.setStorable(false);
    nAttr.setKeyable(false);
    addAttribute(aReconstructCage);

    aRebindCage = nAttr.create("rebindCage", "rbc", MFnNumericData::kInt, 0);
    nAttr.setStorable(false);
    nAttr.setKeyable(false);
    addAttribute(aRebindCage);
    attributeAffects(aRebindCage, outputGeom);

    aCageMesh = tAttr.create("cageMesh", "cm", MFnData::kMesh);
    addAttribute(aCageMesh);
    attributeAffects(aCageMesh, outputGeom);

    aCageMode = eAttr.create("cageMode", "cgm", TM_VERTEX);
    eAttr.addField("face", TM_FACE);
    eAttr.addField("edge", TM_EDGE);
    eAttr.addField("vertex", TM_VERTEX);
    eAttr.addField("vface", TM_VFACE);
    eAttr.addField("MVC", CM_MVC);
    eAttr.addField("MLS-AFF", CM_MLS_AFF);
    eAttr.addField("MLS-SIM", CM_MLS_SIM);
    eAttr.addField("MLS-RIGID", CM_MLS_RIGID);
    eAttr.setStorable(true);
    addAttribute(aCageMode);
    attributeAffects(aCageMode, outputGeom);
    attributeAffects(aCageMode, aReconstructCage);

    aSymmetricFace = nAttr.create("symmetricFace", "sf", MFnNumericData::kBoolean, true);
    nAttr.setStorable(true);
    addAttribute(aSymmetricFace);
    attributeAffects(aSymmetricFace, outputGeom);
    attributeAffects(aSymmetricFace, aReconstructCage);

    aBlendMode = eAttr.create("blendMode", "bm", BM_SRL);
    eAttr.addField("expSO+expSym", BM_SRL);
    eAttr.addField("expSE+expSym", BM_SSE);
    eAttr.addField("logmatrix3", BM_LOG3);
    eAttr.addField("logmatrix4", BM_LOG4);
    eAttr.addField("quat+linear", BM_SQL);
    eAttr.addField("linear", BM_AFF);
    eAttr.addField("off", BM_OFF);
    eAttr.setStorable(true);
    addAttribute(aBlendMode);
    attributeAffects(aBlendMode, outputGeom);

    aRotationConsistency = nAttr.create("rotationConsistency", "rc", MFnNumericData::kBoolean, false);
    nAttr.setStorable(true);
    addAttribute(aRotationConsistency);
    attributeAffects(aRotationConsistency, outputGeom);

    aNormaliseTet = nAttr.create("normaliseTet", "nr", MFnNumericData::kBoolean, false);
    nAttr.setStorable(true);
    addAttribute(aNormaliseTet);
    attributeAffects(aNormaliseTet, outputGeom);
    attributeAffects(aNormaliseTet, aReconstructCage);

    aFrechetSum = nAttr.create("frechetSum", "fs", MFnNumericData::kBoolean, false);
    nAttr.setStorable(true);
    addAttribute(aFrechetSum);
    attributeAffects(aFrechetSum, outputGeom);

    aNormaliseWeight = nAttr.create("normaliseWeight", "nw", MFnNumericData::kBoolean, true);
    nAttr.setStorable(true);
    addAttribute(aNormaliseWeight);
    attributeAffects(aNormaliseWeight, outputGeom);
    attributeAffects(aNormaliseWeight, aReconstructCage);

    aAreaWeighted = nAttr.create("areaWeighted", "aw", MFnNumericData::kBoolean, false);
    nAttr.setStorable(true);
    addAttribute(aAreaWeighted);
    attributeAffects(aAreaWeighted, outputGeom);
    attributeAffects(aAreaWeighted, aReconstructCage);

    aPositiveWeight = nAttr.create("positiveWeight", "posw", MFnNumericData::kBoolean, false);
    nAttr.setStorable(true);
    addAttribute(aPositiveWeight);
    attributeAffects(aPositiveWeight, outputGeom);
    attributeAffects(aPositiveWeight, aReconstructCage);

    aWeightMode = eAttr.create("weightMode", "wtm", WM_INV_DISTANCE);
    eAttr.addField("inverse", WM_INV_DISTANCE);
    eAttr.addField("cut-off", WM_CUTOFF_DISTANCE);
    eAttr.addField("harmonic-cotan", WM_HARMONIC_COTAN);
    eAttr.setStorable(true);
    addAttribute(aWeightMode);
    attributeAffects(aWeightMode, outputGeom);
    attributeAffects(aWeightMode, aReconstructCage);

    aEffectRadius = nAttr.create("effectRadius", "er", MFnNumericData::kDouble, 8.0);
    nAttr.setMin(1e-6);
    nAttr.setStorable(true);
    addAttribute(aEffectRadius);
    attributeAffects(aEffectRadius, outputGeom);
    attributeAffects(aEffectRadius, aReconstructCage);

    aNormExponent = nAttr.create("normExponent", "ne", MFnNumericData::kDouble, 2.0);
    nAttr.setStorable(true);
    addAttribute(aNormExponent);
    attributeAffects(aNormExponent, outputGeom);
    attributeAffects(aNormExponent, aReconstructCage);

    aNeighbourWeighting = nAttr.create("neighbourWeighting", "nghbrw", MFnNumericData::kBoolean, false);
    nAttr.setStorable(true);
    addAttribute(aNeighbourWeighting);
    attributeAffects(aNeighbourWeighting, outputGeom);
    attributeAffects(aNeighbourWeighting, aReconstructCage);

    MGlobal::executeCommand("makePaintable -attrType multiFloat -sm deformer cageDeformer weights;");
    return MS::kSuccess;
}

MStatus initializePlugin(MObject obj) {
    MStatus status;
    MFnPlugin plugin(obj, "Shizuo KAJI", "0.3", "Any");
    status = plugin.registerNode(CageDeformerNode::nodeName, CageDeformerNode::id,
                                 CageDeformerNode::creator, CageDeformerNode::initialize,
                                 MPxNode::kDeformerNode);
    CHECK_MSTATUS_AND_RETURN_IT(status);
    return status;
}

MStatus uninitializePlugin(MObject obj) {
    MStatus status;
    MFnPlugin plugin(obj);
    status = plugin.deregisterNode(CageDeformerNode::id);
    CHECK_MSTATUS_AND_RETURN_IT(status);
    return status;
}
