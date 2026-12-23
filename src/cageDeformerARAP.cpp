/**
 * @file cageDeformerARAP.cpp
 * @brief Cage Deformer with ARAP regularization plugin for Maya
 * @section LICENSE The MIT License
 * @section requirements: Eigen 3, Maya SDK, AffineLib
 * @version 0.30
 * @date 2026
 * @author Shizuo KAJI
 */

#include "mayaHeaders.h"
#include "cageDeformerARAP.h"

#include <algorithm>
#include <cmath>

using namespace Eigen;
using namespace AffineLib;
using namespace Tetrise;

MTypeId CageDeformerARAPNode::id(0x00000202);
MString CageDeformerARAPNode::nodeName("cageDeformerARAP");
MObject CageDeformerARAPNode::aARAP;
MObject CageDeformerARAPNode::aRebindCage;
MObject CageDeformerARAPNode::aCageMesh;
MObject CageDeformerARAPNode::aCageMode;
MObject CageDeformerARAPNode::aBlendMode;
MObject CageDeformerARAPNode::aTetMode;
MObject CageDeformerARAPNode::aRotationConsistency;
MObject CageDeformerARAPNode::aFrechetSum;
MObject CageDeformerARAPNode::aConstraintMode;
MObject CageDeformerARAPNode::aConstraintWeight;
MObject CageDeformerARAPNode::aTransWeight;
MObject CageDeformerARAPNode::aNormaliseTet;
MObject CageDeformerARAPNode::aSymmetricFace;
MObject CageDeformerARAPNode::aNormExponent;
MObject CageDeformerARAPNode::aIteration;
MObject CageDeformerARAPNode::aWeightMode;
MObject CageDeformerARAPNode::aEffectRadius;
MObject CageDeformerARAPNode::aConstraintRadius;
MObject CageDeformerARAPNode::aNormaliseWeight;
MObject CageDeformerARAPNode::aAreaWeighted;
MObject CageDeformerARAPNode::aNeighbourWeighting;
MObject CageDeformerARAPNode::aPositiveWeight;
MObject CageDeformerARAPNode::aWeightSmoothness;
MObject CageDeformerARAPNode::aAlgorithmVersion;
MObject CageDeformerARAPNode::aRestCagePoints;
MObject CageDeformerARAPNode::aRestGeomMatrix;

void* CageDeformerARAPNode::creator() { return new CageDeformerARAPNode; }

MStatus CageDeformerARAPNode::deform(MDataBlock& data, MItGeometry& itGeo, const MMatrix& localToWorldMatrix, unsigned int mIndex) {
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

    bool rotationConsistencyVal = data.inputValue(aRotationConsistency).asBool();
    bool frechetSum = data.inputValue(aFrechetSum).asBool();
    short tetMode = data.inputValue(aTetMode).asShort();
    short constraintMode = data.inputValue(aConstraintMode).asShort();
    short numIter = std::max<short>(1, data.inputValue(aIteration).asShort());
    double constraintWeight = data.inputValue(aConstraintWeight).asDouble();
    double constraintRadius = std::max(data.inputValue(aConstraintRadius).asDouble(), 1e-8);
    double transWeightVal = data.inputValue(aTransWeight).asDouble();
    short weightMode = data.inputValue(aWeightMode).asShort();
    double effectRadius = std::max(data.inputValue(aEffectRadius).asDouble(), 1e-8);
    bool symmetricFace = data.inputValue(aSymmetricFace).asBool();
    bool normaliseTet = data.inputValue(aNormaliseTet).asBool();
    double normExponent = data.inputValue(aNormExponent).asDouble();
    double weightSmoothness = std::max(0.0, data.inputValue(aWeightSmoothness).asDouble());
    short algorithmVersion = data.inputValue(aAlgorithmVersion).asShort();
    const bool modern = (algorithmVersion >= 1);
    bool areaWeighted = data.inputValue(aAreaWeighted).asBool();
    short cageMode = data.inputValue(aCageMode).asShort();
    int rebindVal = data.inputValue(aRebindCage).asInt();

    if (!data.isClean(aARAP)) {
        ++arapGen;
        data.setClean(aARAP);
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

    // Check optional persisted restCagePoints (enables undoable Rebind & saved-posed-scene reopen)
    bool hasPersistedRest = false;
    std::vector<Vector3d> restPtsFromAttr;
    MObject oRestPts = data.inputValue(aRestCagePoints).data();
    if (!oRestPts.isNull()) {
        MFnPointArrayData fnRest(oRestPts, &status);
        if (status && static_cast<int>(fnRest.length()) == numCagePts) {
            hasPersistedRest = true;
            MPointArray rArr = fnRest.array();
            restPtsFromAttr.resize(numCagePts);
            for (int i = 0; i < numCagePts; ++i) {
                restPtsFromAttr[i] << rArr[i].x, rArr[i].y, rArr[i].z;
            }
        }
    }
    bool persistedContentChanged = (hasPersistedRest != lastUsedPersistedRest);
    if (hasPersistedRest && !persistedContentChanged) {
        if (static_cast<int>(initCagePts.size()) != numCagePts) {
            persistedContentChanged = true;
        } else {
            for (int i = 0; i < numCagePts; ++i) {
                if ((initCagePts[i] - restPtsFromAttr[i]).squaredNorm() > 1e-20) {
                    persistedContentChanged = true;
                    break;
                }
            }
        }
    }

    bool rebindTriggered = (rebindVal != lastRebindVal);
    bool arap_flag = rebindTriggered || persistedContentChanged ||
                     (static_cast<int>(initCagePts.size()) != numCagePts) ||
                     (initCageNumPolygons != numCagePolys);
    if (arap_flag) {
        initCagePts = hasPersistedRest ? restPtsFromAttr : cagePts;
        lastUsedPersistedRest = hasPersistedRest;
        initCageNumPolygons = numCagePolys;
        lastRebindVal = rebindVal;
        ++cageBindGen;
        makeFaceList(oCageMesh, initCageFaceListSym, initCageFaceCountSym, true);
        makeFaceList(oCageMesh, initCageFaceListNoSym, initCageFaceCountNoSym, false);
        makeVertexList(oCageMesh, initCageVertexList);
    }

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
    Laplacian& mesh = gs.mesh;
    B.rotationConsistency = rotationConsistencyVal;
    B.modernMode = modern;
    mesh.transWeight = transWeightVal;
    Distance& D = gs.D;
    int& numCageTet = gs.numCageTet;
    short& isError = gs.isError;
    auto& w = gs.w;
    auto& mlsCoverage = gs.mlsCoverage;
    auto& tetCenter = gs.tetCenter;
    auto& cageMatrixI = gs.cageMatrixI;
    auto& cageFaceList = gs.cageFaceList;
    auto& cageTetCenter = gs.cageTetCenter;
    auto& cageTetList = gs.cageTetList;
    auto& cageEdgeList = gs.cageEdgeList;
    auto& cageVertexList = gs.cageVertexList;
    auto& cageTetWeight = gs.cageTetWeight;
    auto& edgeList = gs.edgeList;
    auto& vertexList = gs.vertexList;
    auto& faceList = gs.faceList;
    auto& pts = gs.pts;
    auto& constraint = gs.constraint;
    auto& cageMatrix = gs.cageMatrix;
    auto& A = gs.A;
    auto& blendedSE = gs.blendedSE;
    auto& blendedR = gs.blendedR;
    auto& blendedS = gs.blendedS;
    auto& new_pts = gs.new_pts;
    auto& Q = gs.Q;
    auto& dummy_weight = gs.dummy_weight;

    MMatrix bindLocalToWorld = localToWorldMatrix;
    if (hasPersistedRest) {
        MArrayDataHandle hRestMat = data.inputArrayValue(aRestGeomMatrix);
        if (hRestMat.jumpToElement(mIndex) == MS::kSuccess) {
            bindLocalToWorld = hRestMat.inputValue().asMatrix();
        } else {
            bindLocalToWorld = MMatrix::identity;
        }
    }

    const bool targetCountChanged = (numPts != gs.initNumPts);
    const bool transformChanged = !gs.hasPrevTransform || !(gs.prevLocalToWorld == bindLocalToWorld);
    const MMatrix worldToLocal = localToWorldMatrix.inverse();

    std::vector<double> vWeights(numPts, static_cast<double>(env));
    for (int i = 0; !itGeo.isDone(); itGeo.next()) {
        vWeights[i++] = static_cast<double>(env) * static_cast<double>(weightValue(data, mIndex, itGeo.index()));
    }

    if (gs.appliedArapGen != arapGen || gs.appliedCageBindGen != cageBindGen ||
        targetCountChanged || transformChanged) {
        isError = 0;
        pts.resize(numPts);
        for (int j = 0; j < numPts; j++) {
            MPoint wp = Mpts[j] * bindLocalToWorld;
            pts[j] << wp.x, wp.y, wp.z;
        }
        int dim = getMeshData(data, input, inputGeom, mIndex, tetMode, pts, mesh.tetList, faceList, edgeList, vertexList, mesh.tetMatrix, mesh.tetWeight);
        if (dim <= 0) {
            isError = ERROR_ARAP_PRECOMPUTE;
            return MS::kFailure;
        }
        mesh.dim = removeDegenerate(tetMode, numPts, mesh.tetList, faceList, edgeList, vertexList, mesh.tetMatrix);
        makeTetMatrix(tetMode, pts, mesh.tetList, faceList, edgeList, vertexList, mesh.tetMatrix, mesh.tetWeight);
        makeTetCenterList(tetMode, pts, mesh.tetList, tetCenter);
        mesh.numTet = static_cast<int>(mesh.tetList.size() / 4);
        mesh.computeTetMatrixInverse();

        if (mesh.numTet == 0) {
            isError = ERROR_ARAP_PRECOMPUTE;
            return MS::kFailure;
        }

        // Prepare cage tetrahedra (without overwriting symmetricFace!)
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
            makeTetMatrix(cageMode, initCagePts, cageTetList, cageFaceList, cageEdgeList,
                          cageVertexList, initCageMatrix, cageTetWeight, normaliseTet);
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
            cageTetCenter = initCagePts;
            numCageTet = numCagePts;
        }

        if (numCageTet == 0) {
            isError = ERROR_ARAP_PRECOMPUTE;
            return MS::kFailure;
        }

        if (!areaWeighted) {
            mesh.tetWeight.assign(mesh.numTet, 1.0);
        }

        D.setNum(numCageTet, numPts, mesh.numTet);
        D.computeCageDistPts(cageMode, pts, initCagePts, cageTetList, modern);
        D.computeCageDistTet(cageMode, tetCenter, initCagePts, cageTetList, modern);
        D.findClosestPts();
        D.findClosestTet();

        std::vector<double> tetAlpha(numCageTet, 1.0);
        if (cageMode == TM_FACE) {
            for (int i = 0; i < numCageTet; i++) {
                if (i < static_cast<int>(cageFaceCount.size()) && cageFaceCount[i] > 0) {
                    cageTetWeight[i] /= cageFaceCount[i];
                    tetAlpha[i] = 1.0 / static_cast<double>(cageFaceCount[i]);
                }
            }
        } else if (cageMode == TM_EDGE) {
            for (size_t i = 0; i < cageEdgeList.size(); i++) {
                for (int k = 0; k < 2; k++) {
                    int fi = cageEdgeList[i].faces[k];
                    if (fi >= 0 && fi < static_cast<int>(cageFaceCount.size()) && cageFaceCount[fi] > 0) {
                        cageTetWeight[2 * i + k] /= cageFaceCount[fi];
                        tetAlpha[2 * i + k] = 0.5 / static_cast<double>(cageFaceCount[fi]);
                    }
                }
            }
        } else if (cageMode == TM_VERTEX || cageMode == TM_VFACE) {
            int cur = 0;
            for (int i = 0; i < numCagePts; i++) {
                int nTri = static_cast<int>(cageVertexList[i].connectedTriangles.size() / 2);
                for (int k = 0; k < nTri; k++) {
                    if (nTri > 0 && cur < numCageTet) {
                        cageTetWeight[cur] /= nTri;
                        tetAlpha[cur] = 1.0 / static_cast<double>(nTri);
                    }
                    cur++;
                }
            }
        } else {
            cageTetWeight.assign(numCageTet, 1.0);
        }
        if (modern && areaWeighted) {
            double sumA = 0.0;
            int countA = 0;
            for (int i = 0; i < numCageTet; ++i) {
                if (cageTetWeight[i] > 0.0 && std::isfinite(cageTetWeight[i])) {
                    sumA += cageTetWeight[i];
                    ++countA;
                }
            }
            if (countA > 0 && sumA > 1e-300) {
                const double invMean = static_cast<double>(countA) / sumA;
                for (int i = 0; i < numCageTet; ++i) {
                    cageTetWeight[i] *= invMean;
                }
            }
        }

        constraint.clear();
        std::vector<double> strength(numCageTet);
        for (int i = 0; i < numCageTet; i++) {
            strength[i] = constraintWeight * cageTetWeight[i];
        }
        if (constraintMode == CONSTRAINT_NEIGHBOUR) {
            for (int i = 0; i < numCageTet; i++) {
                const int cp = D.closestPts[i];
                const int ct = D.closestTet[i];
                if (cp < 0 && ct < 0) continue;
                if (!modern) {
                    bool any = false;
                    for (int j = 0; j < numPts; j++) {
                        if (constraintRadius > 1e-12 && D.distPts[i][j] <= constraintRadius) {
                            double wv = strength[i] * std::pow(1.0 - D.distPts[i][j] / constraintRadius, normExponent);
                            constraint.push_back(T(i, j, wv));
                            any = true;
                        }
                    }
                    if (!any && ct >= 0) {
                        constraint.push_back(T(i, mesh.tetList[4 * ct], strength[i]));
                        constraint.push_back(T(i, mesh.tetList[4 * ct + 1], strength[i]));
                        constraint.push_back(T(i, mesh.tetList[4 * ct + 2], strength[i]));
                    }
                    continue;
                }
                double d_min = (cp >= 0) ? D.distPts[i][cp] : HUGE_VAL;
                std::vector<std::pair<int, double>> patch;
                double patchSum = 0.0;
                if (std::isfinite(d_min) && constraintRadius > 1e-12) {
                    double r_sq = constraintRadius * constraintRadius;
                    for (int j = 0; j < numPts; j++) {
                        double d = D.distPts[i][j];
                        double d2_ex = std::max(0.0, d * d - d_min * d_min);
                        if (d2_ex <= r_sq) {
                            double q = 1.0 - d2_ex / r_sq;
                            double phi = q * q;
                            if (phi > 1e-12) {
                                patch.push_back(std::make_pair(j, phi));
                                patchSum += phi;
                            }
                        }
                    }
                }
                if (patch.empty() || patchSum <= 1e-12) {
                    if (ct >= 0) {
                        constraint.push_back(T(i, mesh.tetList[4 * ct], strength[i] / 3.0));
                        constraint.push_back(T(i, mesh.tetList[4 * ct + 1], strength[i] / 3.0));
                        constraint.push_back(T(i, mesh.tetList[4 * ct + 2], strength[i] / 3.0));
                    }
                } else {
                    for (size_t k = 0; k < patch.size(); ++k) {
                        constraint.push_back(T(i, patch[k].first, strength[i] * (patch[k].second / patchSum)));
                    }
                }
            }
        } else {
            for (int i = 0; i < numCageTet; i++) {
                int ct = D.closestTet[i];
                if (ct < 0) continue;
                const double sFace = modern ? (strength[i] / 3.0) : strength[i];
                constraint.push_back(T(i, mesh.tetList[4 * ct], sFace));
                constraint.push_back(T(i, mesh.tetList[4 * ct + 1], sFace));
                constraint.push_back(T(i, mesh.tetList[4 * ct + 2], sFace));
            }
        }
        int numConstraint = static_cast<int>(constraint.size());
        mesh.constraintWeight.resize(numConstraint);
        mesh.constraintVal.resize(numConstraint, numCageTet);
        for (int cur = 0; cur < numConstraint; cur++) {
            mesh.constraintWeight[cur] = std::make_pair(constraint[cur].col(), constraint[cur].value());
        }

        std::vector<double> sigmaTet, sigmaPts;
        Distance::computeSofteningRadii(tetCenter, cageTetCenter, weightSmoothness, sigmaTet);
        Distance::computeSofteningRadii(pts, cageTetCenter, weightSmoothness, sigmaPts);

        w.resize(mesh.numTet);
        mlsCoverage.assign(mesh.numTet, 1.0);
        for (int j = 0; j < mesh.numTet; j++) {
            w[j].assign(numCageTet, 0.0);
        }
        if (weightMode == WM_INV_DISTANCE) {
            for (int j = 0; j < mesh.numTet; j++) {
                for (int i = 0; i < numCageTet; i++) {
                    double d = std::sqrt(D.distTet[i][j] * D.distTet[i][j] + sigmaTet[i] * sigmaTet[i]);
                    d = std::max(d, 1e-8);
                    w[j][i] = cageTetWeight[i] / std::pow(d, normExponent);
                }
            }
        } else if (weightMode == WM_CUTOFF_DISTANCE) {
            double delta = (cageMode & CM_MLS) ? 1e-12 : 0.0;
            const double p_exp = std::max(normExponent, 0.1);
            std::vector<double> phiRow(numCageTet, 0.0);
            bool normaliseWeight = data.inputValue(aNormaliseWeight).asBool();
            for (int j = 0; j < mesh.numTet; j++) {
                for (int i = 0; i < numCageTet; i++) {
                    if (D.distTet[i][j] >= effectRadius) {
                        phiRow[i] = 0.0;
                        w[j][i] = delta;
                    } else {
                        double u = D.distTet[i][j] / effectRadius;
                        double phi = modern ? std::pow(1.0 - u * u, p_exp) : std::pow(1.0 - u, p_exp);
                        phiRow[i] = phi;
                        w[j][i] = delta + cageTetWeight[i] * phi;
                    }
                }
                if (modern) {
                    if (cageMode & CM_MLS) {
                        std::vector<double> tmpW;
                        mlsCoverage[j] = Distance::normaliseCoverage(NM_LINEAR, phiRow, cageTetWeight, tetAlpha, tmpW);
                    } else {
                        Distance::normaliseCoverage(normaliseWeight ? NM_LINEAR : NM_NONE, phiRow, cageTetWeight, tetAlpha, w[j]);
                    }
                }
            }
        } else if (weightMode == WM_GAUSSIAN) {
            double delta = (cageMode & CM_MLS) ? 1e-12 : 0.0;
            const double g_exp = 2.0 * std::max(normExponent * 0.5, 0.1);
            std::vector<double> phiRow(numCageTet, 0.0);
            bool normaliseWeight = data.inputValue(aNormaliseWeight).asBool();
            for (int j = 0; j < mesh.numTet; j++) {
                for (int i = 0; i < numCageTet; i++) {
                    double u = D.distTet[i][j] / effectRadius;
                    double phi = std::exp(-g_exp * u * u);
                    phiRow[i] = phi;
                    w[j][i] = delta + cageTetWeight[i] * phi;
                }
                if (modern && !(cageMode & CM_MLS)) {
                    Distance::normaliseCoverage(normaliseWeight ? NM_LINEAR : NM_NONE, phiRow, cageTetWeight, tetAlpha, w[j]);
                }
            }
        } else if (weightMode & WM_HARMONIC) {
            Laplacian harmonicWeighting;
            int hdim = makeFaceTet(data, input, inputGeom, mIndex, pts, harmonicWeighting.tetList, harmonicWeighting.tetMatrix, harmonicWeighting.tetWeight);
            if (hdim <= 0) {
                isError = ERROR_ARAP_PRECOMPUTE;
                return MS::kFailure;
            }
            harmonicWeighting.numTet = static_cast<int>(harmonicWeighting.tetList.size() / 4);
            std::vector<T> weightConstraint;
            bool useNbrBand = data.inputValue(aNeighbourWeighting).asBool();
            for (int i = 0; i < numCageTet; i++) {
                const int cp = D.closestPts[i];
                if (cp < 0) continue;
                double d_min = D.distPts[i][cp];
                if (!modern) {
                    if (useNbrBand && effectRadius > 1e-12) {
                        for (int j = 0; j < numPts; j++) {
                            if (D.distPts[i][j] <= effectRadius) {
                                weightConstraint.push_back(T(i, j, cageTetWeight[i]));
                            }
                        }
                    } else {
                        weightConstraint.push_back(T(i, cp, cageTetWeight[i]));
                    }
                    continue;
                }
                double r_band = useNbrBand ? std::max(effectRadius, 1e-8) : std::max(sigmaPts[i], 1e-8);
                double r_sq = r_band * r_band;
                std::vector<std::pair<int, double>> patch;
                double patchSum = 0.0;
                if (std::isfinite(d_min)) {
                    for (int j = 0; j < numPts; j++) {
                        double d = D.distPts[i][j];
                        double d2_ex = std::max(0.0, d * d - d_min * d_min);
                        if (d2_ex <= r_sq) {
                            double q = 1.0 - d2_ex / r_sq;
                            double w_pin = q * q;
                            if (w_pin > 1e-12) {
                                patch.push_back(std::make_pair(j, w_pin));
                                patchSum += w_pin;
                            }
                        }
                    }
                }
                if (patch.empty() || patchSum <= 1e-12) {
                    weightConstraint.push_back(T(i, cp, cageTetWeight[i]));
                } else {
                    for (size_t k = 0; k < patch.size(); ++k) {
                        weightConstraint.push_back(T(i, patch[k].first, cageTetWeight[i] * (patch[k].second / patchSum)));
                    }
                }
            }
            int numWC = static_cast<int>(weightConstraint.size());
            harmonicWeighting.constraintWeight.resize(numWC);
            harmonicWeighting.constraintVal.resize(numWC, numCageTet);
            harmonicWeighting.constraintVal.setZero();
            for (int i = 0; i < numWC; i++) {
                harmonicWeighting.constraintVal(i, weightConstraint[i].row()) = 1.0;
                harmonicWeighting.constraintWeight[i] = std::make_pair(weightConstraint[i].col(), weightConstraint[i].value());
            }
            if (!areaWeighted) {
                harmonicWeighting.tetWeight.assign(harmonicWeighting.numTet, 1.0);
            }
            int wErr = 0;
            if (weightMode == WM_HARMONIC_ARAP) {
                harmonicWeighting.computeTetMatrixInverse();
                harmonicWeighting.dim = numPts + harmonicWeighting.numTet;
                wErr = harmonicWeighting.ARAPprecompute();
            } else {
                harmonicWeighting.dim = numPts;
                wErr = harmonicWeighting.cotanPrecompute(areaWeighted);
            }
            if (wErr > 0) return MS::kFailure;
            std::vector<std::vector<double>> w_tet(numCageTet);
            harmonicWeighting.harmonicSolve();
            for (int i = 0; i < numCageTet; i++) {
                makeTetWeightList(tetMode, mesh.tetList, faceList, edgeList, vertexList, harmonicWeighting.Sol.col(i), w_tet[i]);
                for (int j = 0; j < mesh.numTet; j++) {
                    w[j][i] = w_tet[i][j];
                }
            }
        }

        if (data.inputValue(aPositiveWeight).asBool()) {
            for (int j = 0; j < mesh.numTet; j++) {
                for (int i = 0; i < numCageTet; i++) {
                    w[j][i] = std::max(w[j][i], 0.0);
                }
            }
        }
        bool alreadyNormalizedCoverage = modern && (weightMode == WM_CUTOFF_DISTANCE || weightMode == WM_GAUSSIAN) && !(cageMode & CM_MLS);
        bool normaliseWeight = data.inputValue(aNormaliseWeight).asBool();
        if (!alreadyNormalizedCoverage) {
            for (int j = 0; j < mesh.numTet; j++) {
                double sum = std::accumulate(w[j].begin(), w[j].end(), 0.0);
                if ((sum > 1.0 || normaliseWeight || (cageMode & CM_MLS)) && std::abs(sum) > 1e-15) {
                    for (int i = 0; i < numCageTet; i++) {
                        w[j][i] /= sum;
                    }
                }
            }
        }

        isError = static_cast<short>(mesh.ARAPprecompute());
        if (isError == 0) {
            gs.initNumPts = numPts;
            gs.prevLocalToWorld = bindLocalToWorld;
            gs.hasPrevTransform = true;
            gs.appliedArapGen = arapGen;
            gs.appliedCageBindGen = cageBindGen;
        }
    }

    if (isError > 0) {
        return MS::kFailure;
    }

    B.setNum(numCageTet);
    cageMatrix.resize(numCageTet);
    A.resize(mesh.numTet);
    blendedSE.resize(mesh.numTet);
    blendedR.resize(mesh.numTet);
    blendedS.resize(mesh.numTet);

    if (cageMode & CM_MLS) {
#pragma omp parallel for
        for (int j = 0; j < mesh.numTet; j++) {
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
            RowVector3d trans = center.transpose() - icenter.transpose() * M;
            Matrix4d Aj = pad(M, trans.transpose());
            const double cov = (modern && j < static_cast<int>(mlsCoverage.size())) ? mlsCoverage[j] : 1.0;
            if (cov < 1.0) {
                Aj = (1.0 - cov) * Matrix4d::Identity() + cov * Aj;
            }
            A[j] = Aj;
        }
        for (int i = 0; i < numCageTet; i++) {
            B.Aff[i] = pad(Matrix3d::Identity(), cagePts[i] - initCagePts[i]);
        }
    } else {
        makeTetMatrix(cageMode, cagePts, cageTetList, cageFaceList, cageEdgeList,
                      cageVertexList, cageMatrix, dummy_weight, normaliseTet);
        for (int i = 0; i < numCageTet; i++) {
            B.Aff[i] = cageMatrixI[i] * cageMatrix[i];
            if (modern && i < static_cast<int>(cageTetCenter.size())) {
                B.centre[i] = cageTetCenter[i];
            } else {
                B.centre[i] = Vector3d::Zero();
            }
        }
        B.parametrise(blendMode);

#pragma omp parallel for
        for (int j = 0; j < mesh.numTet; j++) {
            A[j] = B.blend(blendMode, w[j], frechetSum, 1.0, &blendedS[j]);
        }
    }

    int numConstraints = static_cast<int>(constraint.size());
    mesh.constraintVal.resize(numConstraints, 3);
    for (int cur = 0; cur < numConstraints; cur++) {
        RowVector4d cv = pad(pts[constraint[cur].col()]) * B.Aff[constraint[cur].row()];
        mesh.constraintVal(cur, 0) = cv[0];
        mesh.constraintVal(cur, 1) = cv[1];
        mesh.constraintVal(cur, 2) = cv[2];
    }

    for (int k = 0; k < numIter; k++) {
        mesh.ARAPSolve(A);
        new_pts.resize(numPts);
        for (int i = 0; i < numPts; i++) {
            new_pts[i] << mesh.Sol(i, 0), mesh.Sol(i, 1), mesh.Sol(i, 2);
        }
        if (k + 1 < numIter) {
            makeTetMatrix(tetMode, new_pts, mesh.tetList, faceList, edgeList, vertexList, Q, dummy_weight);
            if (blendMode == BM_AFF || blendMode == BM_LOG4 || blendMode == BM_LOG3 || (cageMode & CM_MLS)) {
#pragma omp parallel for
                for (int i = 0; i < mesh.numTet; i++) {
                    polarHigham(A[i].block<3, 3>(0, 0), blendedS[i], blendedR[i]);
                }
            }
#pragma omp parallel for
            for (int i = 0; i < mesh.numTet; i++) {
                Matrix3d newS, newR;
                polarHigham((mesh.tetMatrixInverse[i] * Q[i]).block<3, 3>(0, 0), newS, newR);
                const Matrix3d Mold = A[i].block<3, 3>(0, 0);
                const Matrix3d Mnew = blendedS[i] * newR;
                if (modern && i < static_cast<int>(tetCenter.size())) {
                    A[i].block<1, 3>(3, 0) += tetCenter[i].transpose() * (Mold - Mnew);
                }
                A[i].block<3, 3>(0, 0) = Mnew;
            }
        }
    }

    for (int i = 0; i < numPts; i++) {
        MPoint dp(mesh.Sol(i, 0), mesh.Sol(i, 1), mesh.Sol(i, 2));
        dp *= worldToLocal;
        double wv = vWeights[i];
        Mpts[i] = origLocalPts[i] + (dp - origLocalPts[i]) * wv;
    }
    itGeo.setAllPositions(Mpts);
    return MS::kSuccess;
}

MStatus CageDeformerARAPNode::initialize() {
    MFnTypedAttribute tAttr;
    MFnNumericAttribute nAttr;
    MFnEnumAttribute eAttr;

    aARAP = nAttr.create("arap", "arap", MFnNumericData::kBoolean, true);
    nAttr.setStorable(false);
    nAttr.setKeyable(false);
    nAttr.setHidden(true);
    addAttribute(aARAP);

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
    eAttr.addField("MLS-AFF", CM_MLS_AFF);
    eAttr.addField("MLS-SIM", CM_MLS_SIM);
    eAttr.addField("MLS-RIGID", CM_MLS_RIGID);
    eAttr.setStorable(true);
    addAttribute(aCageMode);
    attributeAffects(aCageMode, outputGeom);
    attributeAffects(aCageMode, aARAP);

    aConstraintMode = eAttr.create("constraintMode", "ctm", CONSTRAINT_NEIGHBOUR);
    eAttr.addField("neighbour", CONSTRAINT_NEIGHBOUR);
    eAttr.addField("closestPt", CONSTRAINT_CLOSEST);
    eAttr.setStorable(true);
    addAttribute(aConstraintMode);
    attributeAffects(aConstraintMode, outputGeom);
    attributeAffects(aConstraintMode, aARAP);

    aConstraintWeight = nAttr.create("constraintWeight", "cw", MFnNumericData::kDouble, 0.02);
    nAttr.setStorable(true);
    addAttribute(aConstraintWeight);
    attributeAffects(aConstraintWeight, outputGeom);
    attributeAffects(aConstraintWeight, aARAP);

    aConstraintRadius = nAttr.create("constraintRadius", "cr", MFnNumericData::kDouble, 2.0);
    nAttr.setMin(1e-6);
    nAttr.setStorable(true);
    addAttribute(aConstraintRadius);
    attributeAffects(aConstraintRadius, outputGeom);
    attributeAffects(aConstraintRadius, aARAP);

    aTransWeight = nAttr.create("translationWeight", "tw", MFnNumericData::kDouble, 0.0);
    nAttr.setStorable(true);
    addAttribute(aTransWeight);
    attributeAffects(aTransWeight, outputGeom);
    attributeAffects(aTransWeight, aARAP);

    aBlendMode = eAttr.create("blendMode", "bm", BM_SSE);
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

    aNormaliseWeight = nAttr.create("normaliseWeight", "nw", MFnNumericData::kBoolean, true);
    nAttr.setStorable(true);
    addAttribute(aNormaliseWeight);
    attributeAffects(aNormaliseWeight, outputGeom);
    attributeAffects(aNormaliseWeight, aARAP);

    aPositiveWeight = nAttr.create("positiveWeight", "posw", MFnNumericData::kBoolean, true);
    nAttr.setStorable(true);
    addAttribute(aPositiveWeight);
    attributeAffects(aPositiveWeight, outputGeom);
    attributeAffects(aPositiveWeight, aARAP);

    aWeightMode = eAttr.create("weightMode", "wtm", WM_INV_DISTANCE);
    eAttr.addField("inverse", WM_INV_DISTANCE);
    eAttr.addField("cut-off", WM_CUTOFF_DISTANCE);
    eAttr.addField("gaussian", WM_GAUSSIAN);
    eAttr.addField("harmonic-cotan", WM_HARMONIC_COTAN);
    eAttr.setStorable(true);
    addAttribute(aWeightMode);
    attributeAffects(aWeightMode, outputGeom);
    attributeAffects(aWeightMode, aARAP);

    aTetMode = eAttr.create("tetMode", "tm", TM_FACE);
    eAttr.addField("face", TM_FACE);
    eAttr.addField("edge", TM_EDGE);
    eAttr.addField("vertex", TM_VERTEX);
    eAttr.addField("vface", TM_VFACE);
    eAttr.setStorable(true);
    addAttribute(aTetMode);
    attributeAffects(aTetMode, outputGeom);
    attributeAffects(aTetMode, aARAP);

    aNormaliseTet = nAttr.create("normaliseTet", "nr", MFnNumericData::kBoolean, false);
    nAttr.setStorable(true);
    addAttribute(aNormaliseTet);
    attributeAffects(aNormaliseTet, outputGeom);
    attributeAffects(aNormaliseTet, aARAP);

    aSymmetricFace = nAttr.create("symmetricFace", "sf", MFnNumericData::kBoolean, true);
    nAttr.setStorable(true);
    addAttribute(aSymmetricFace);
    attributeAffects(aSymmetricFace, outputGeom);
    attributeAffects(aSymmetricFace, aARAP);

    aAreaWeighted = nAttr.create("areaWeighted", "aw", MFnNumericData::kBoolean, true);
    nAttr.setStorable(true);
    addAttribute(aAreaWeighted);
    attributeAffects(aAreaWeighted, outputGeom);
    attributeAffects(aAreaWeighted, aARAP);

    aRotationConsistency = nAttr.create("rotationConsistency", "rc", MFnNumericData::kBoolean, false);
    nAttr.setStorable(true);
    addAttribute(aRotationConsistency);
    attributeAffects(aRotationConsistency, outputGeom);

    aIteration = nAttr.create("iteration", "it", MFnNumericData::kShort, 3);
    nAttr.setMin(1);
    nAttr.setStorable(true);
    addAttribute(aIteration);
    attributeAffects(aIteration, outputGeom);

    aFrechetSum = nAttr.create("frechetSum", "fs", MFnNumericData::kBoolean, false);
    nAttr.setStorable(true);
    addAttribute(aFrechetSum);
    attributeAffects(aFrechetSum, outputGeom);

    aNormExponent = nAttr.create("normExponent", "ne", MFnNumericData::kDouble, 2.0);
    nAttr.setStorable(true);
    addAttribute(aNormExponent);
    attributeAffects(aNormExponent, outputGeom);
    attributeAffects(aNormExponent, aARAP);

    aWeightSmoothness = nAttr.create("weightSmoothness", "wsm", MFnNumericData::kDouble, 0.50);
    nAttr.setMin(0.0);
    nAttr.setMax(5.0);
    nAttr.setKeyable(true);
    nAttr.setStorable(true);
    addAttribute(aWeightSmoothness);
    attributeAffects(aWeightSmoothness, outputGeom);
    attributeAffects(aWeightSmoothness, aARAP);

    aAlgorithmVersion = nAttr.create("algorithmVersion", "algv", MFnNumericData::kShort, 1);
    nAttr.setMin(0);
    nAttr.setMax(1);
    nAttr.setStorable(true);
    nAttr.setKeyable(false);
    addAttribute(aAlgorithmVersion);
    attributeAffects(aAlgorithmVersion, outputGeom);
    attributeAffects(aAlgorithmVersion, aARAP);

    aRestCagePoints = tAttr.create("restCagePoints", "rcp", MFnData::kPointArray);
    tAttr.setStorable(true);
    tAttr.setHidden(true);
    addAttribute(aRestCagePoints);
    attributeAffects(aRestCagePoints, outputGeom);
    attributeAffects(aRestCagePoints, aARAP);

    {
        MFnMatrixAttribute mAttr;
        aRestGeomMatrix = mAttr.create("restGeomMatrix", "rgm");
        mAttr.setArray(true);
        mAttr.setStorable(true);
        mAttr.setHidden(true);
        mAttr.setUsesArrayDataBuilder(true);
        addAttribute(aRestGeomMatrix);
        attributeAffects(aRestGeomMatrix, outputGeom);
        attributeAffects(aRestGeomMatrix, aARAP);
    }

    aEffectRadius = nAttr.create("effectRadius", "er", MFnNumericData::kDouble, 8.0);
    nAttr.setMin(1e-6);
    nAttr.setStorable(true);
    addAttribute(aEffectRadius);
    attributeAffects(aEffectRadius, outputGeom);
    attributeAffects(aEffectRadius, aARAP);

    aNeighbourWeighting = nAttr.create("neighbourWeighting", "nghbrw", MFnNumericData::kBoolean, false);
    nAttr.setStorable(true);
    addAttribute(aNeighbourWeighting);
    attributeAffects(aNeighbourWeighting, outputGeom);
    attributeAffects(aNeighbourWeighting, aARAP);

    return MS::kSuccess;
}

MStatus initializePlugin(MObject obj) {
    MStatus status;
    MFnPlugin plugin(obj, "Shizuo KAJI", "0.3", "Any");
    status = plugin.registerNode(CageDeformerARAPNode::nodeName, CageDeformerARAPNode::id,
                                 CageDeformerARAPNode::creator, CageDeformerARAPNode::initialize,
                                 MPxNode::kDeformerNode);
    CHECK_MSTATUS_AND_RETURN_IT(status);
    MGlobal::executeCommand("makePaintable -attrType multiFloat -sm deformer cageDeformerARAP weights;");
    return status;
}

MStatus uninitializePlugin(MObject obj) {
    MStatus status;
    MFnPlugin plugin(obj);
    status = plugin.deregisterNode(CageDeformerARAPNode::id);
    CHECK_MSTATUS_AND_RETURN_IT(status);
    return status;
}
