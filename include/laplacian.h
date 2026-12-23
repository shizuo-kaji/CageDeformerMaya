/**
 * @file laplacian.h
 * @brief ARAP and cotan-Laplacian sparse linear solver helpers
 * @section LICENSE The MIT License
 * @section requirements: Eigen library
 * @version 0.20
 * @date 2026
 * @author Shizuo KAJI
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <utility>
#include <vector>
#include <Eigen/Dense>
#include <Eigen/Sparse>

#include "deformerConst.h"

using namespace Eigen;

typedef SparseMatrix<double> SpMat;
typedef Triplet<double> T;

#ifdef _SuiteSparse
#include <Eigen/CholmodSupport>
typedef CholmodDecomposition<SpMat> SpSolver;
#else
typedef SimplicialLDLT<SpMat> SpSolver;
#endif

class Laplacian {
public:
    EIGEN_MAKE_ALIGNED_OPERATOR_NEW

    int numTet;
    int dim;
    double transWeight;
    double arapRegEps;
    SpSolver solver;
    SpMat constraintMat;
    SpMat laplacian;
    std::vector<int> tetList;
    std::vector<Matrix4d> tetMatrix, tetMatrixInverse;
    std::vector<double> tetWeight;
    std::vector<std::pair<int, double>> constraintWeight;
    MatrixXd constraintVal;
    MatrixXd arapRestPos;
    MatrixXd Sol;

    Laplacian() : numTet(0), dim(0), transWeight(0.0), arapRegEps(0.0) {}

    inline int ARAPprecompute();
    inline void ARAPSolve(const std::vector<Matrix4d>& targetMat);
    inline void harmonicSolve();
    inline int cotanPrecompute(bool areaWeightedMass = false);
    inline void computeTetMatrixInverse();
};

inline int Laplacian::ARAPprecompute() {
    if (dim <= 0 || numTet <= 0) {
        MGlobal::displayWarning("Mesh has no valid tetrahedra for ARAP.");
        return ERROR_ARAP_PRECOMPUTE;
    }
    std::vector<T> tripletListMat;
    tripletListMat.reserve(static_cast<size_t>(numTet) * 16);
    Matrix4d diag = Matrix4d::Identity();
    diag(3, 3) = transWeight;
    for (int i = 0; i < numTet; i++) {
        Matrix4d Hlist = tetWeight[i] * tetMatrixInverse[i].transpose() * diag * tetMatrixInverse[i];
        for (int j = 0; j < 4; j++) {
            for (int k = 0; k < 4; k++) {
                tripletListMat.push_back(T(tetList[4 * i + j], tetList[4 * i + k], Hlist(j, k)));
            }
        }
    }
    SpMat mat(dim, dim);
    mat.setFromTriplets(tripletListMat.begin(), tripletListMat.end());

    const int numConstraints = static_cast<int>(constraintWeight.size());
    std::vector<T> tripletListF, tripletListC;
    tripletListF.reserve(numConstraints);
    tripletListC.reserve(numConstraints);
    for (int i = 0; i < numConstraints; i++) {
        tripletListC.push_back(T(constraintWeight[i].first, i, constraintWeight[i].second));
        tripletListF.push_back(T(i, constraintWeight[i].first, 1.0));
    }
    constraintMat.resize(dim, numConstraints);
    constraintMat.setZero();
    constraintMat.setFromTriplets(tripletListC.begin(), tripletListC.end());
    if (numConstraints > 0) {
        SpMat F(numConstraints, dim);
        F.setFromTriplets(tripletListF.begin(), tripletListF.end());
        mat += static_cast<double>(numTet) * (constraintMat * F);
    }
    double diagSumA = 0.0;
    for (int i = 0; i < dim; i++) {
        diagSumA += std::abs(mat.coeff(i, i));
    }
    const double regEpsA = 1e-14 * std::max(1e-12, diagSumA / static_cast<double>(std::max(1, dim)));
    arapRegEps = regEpsA;
    arapRestPos = MatrixXd::Zero(dim, 3);
    for (int i = 0; i < numTet; i++) {
        for (int j = 0; j < 4; j++) {
            const int idx = tetList[4 * i + j];
            if (idx >= 0 && idx < dim) {
                arapRestPos.row(idx) = tetMatrix[i].block<1, 3>(j, 0);
            }
        }
    }
    for (int i = 0; i < dim; i++) {
        mat.coeffRef(i, i) += regEpsA;
    }
    solver.compute(mat);
    if (solver.info() != Success) {
        MGlobal::displayWarning("Cleanup the mesh first: Mesh menu => Cleanup => Remove zero edges, faces");
        return ERROR_ARAP_PRECOMPUTE;
    }
    return 0;
}

inline void Laplacian::ARAPSolve(const std::vector<Matrix4d>& targetMat) {
    Matrix4d diag = Matrix4d::Identity();
    diag(3, 3) = transWeight;
    MatrixXd G = MatrixXd::Zero(dim, 3);
    for (int i = 0; i < numTet; i++) {
        Matrix4d Glist = tetWeight[i] * tetMatrixInverse[i].transpose() * diag * targetMat[i];
        for (int k = 0; k < 3; k++) {
            for (int j = 0; j < 4; j++) {
                G(tetList[4 * i + j], k) += Glist(j, k);
            }
        }
    }
    if (constraintMat.cols() > 0 && constraintVal.rows() == constraintMat.cols()) {
        G += static_cast<double>(numTet) * (constraintMat * constraintVal);
    }
    if (arapRegEps > 0.0 && arapRestPos.rows() == dim && arapRestPos.cols() == 3) {
        G += arapRegEps * arapRestPos;
    }
    Sol = solver.solve(G);
}

inline void Laplacian::harmonicSolve() {
    MatrixXd G = static_cast<double>(numTet) * (constraintMat * constraintVal);
    Sol = solver.solve(G);
}

inline int Laplacian::cotanPrecompute(bool areaWeightedMass) {
    if (dim <= 0 || numTet <= 0) {
        MGlobal::displayWarning("Mesh has no valid triangles for cotan Laplacian.");
        return ERROR_ARAP_PRECOMPUTE;
    }
    std::vector<T> tripletListMat;
    tripletListMat.reserve(static_cast<size_t>(numTet) * 9);
    std::vector<double> vertexArea(dim, 0.0);
    for (int i = 0; i < numTet; i++) {
        Vector3d l[3];
        l[0] << tetMatrix[i](2, 0) - tetMatrix[i](1, 0),
                tetMatrix[i](2, 1) - tetMatrix[i](1, 1),
                tetMatrix[i](2, 2) - tetMatrix[i](1, 2);
        l[1] << tetMatrix[i](0, 0) - tetMatrix[i](2, 0),
                tetMatrix[i](0, 1) - tetMatrix[i](2, 1),
                tetMatrix[i](0, 2) - tetMatrix[i](2, 2);
        l[2] << tetMatrix[i](1, 0) - tetMatrix[i](0, 0),
                tetMatrix[i](1, 1) - tetMatrix[i](0, 1),
                tetMatrix[i](1, 2) - tetMatrix[i](0, 2);
        const double area2 = l[1].cross(l[2]).norm();
        if (area2 < 1e-15) continue;
        // Cotangent stiffness entries are always scale-invariant (1 / area2).
        const double w = 1.0 / area2;
        const double triBaryArea = (area2 * 0.5) / 3.0;
        for (int j = 0; j < 3; j++) {
            int j1 = (j + 1) % 3;
            int j2 = (j + 2) % 3;
            vertexArea[tetList[4 * i + j]] += triBaryArea;
            tripletListMat.push_back(T(tetList[4 * i + j], tetList[4 * i + j],   w * l[j].dot(l[j1] + l[j2])));
            tripletListMat.push_back(T(tetList[4 * i + j], tetList[4 * i + j1], -w * l[j].dot(l[j1])));
            tripletListMat.push_back(T(tetList[4 * i + j], tetList[4 * i + j2], -w * l[j].dot(l[j2])));
        }
    }
    laplacian.resize(dim, dim);
    laplacian.setZero();
    laplacian.setFromTriplets(tripletListMat.begin(), tripletListMat.end());

    const int numConstraints = static_cast<int>(constraintWeight.size());
    std::vector<T> tripletListF, tripletListC;
    tripletListF.reserve(numConstraints);
    tripletListC.reserve(numConstraints);
    for (int i = 0; i < numConstraints; i++) {
        tripletListC.push_back(T(constraintWeight[i].first, i, constraintWeight[i].second));
        tripletListF.push_back(T(i, constraintWeight[i].first, 1.0));
    }
    constraintMat.resize(dim, numConstraints);
    constraintMat.setZero();
    constraintMat.setFromTriplets(tripletListC.begin(), tripletListC.end());
    SpMat mat;
    if (areaWeightedMass) {
        double sumArea = 0.0;
        for (int i = 0; i < dim; i++) sumArea += vertexArea[i];
        const double meanArea = sumArea / static_cast<double>(std::max(1, dim));
        if (meanArea > 1e-18) {
            std::vector<T> mInvTrips;
            mInvTrips.reserve(dim);
            const double floorArea = 1e-4 * meanArea;
            for (int i = 0; i < dim; i++) {
                mInvTrips.push_back(T(i, i, meanArea / std::max(vertexArea[i], floorArea)));
            }
            SpMat mInv(dim, dim);
            mInv.setFromTriplets(mInvTrips.begin(), mInvTrips.end());
            mat = laplacian.transpose() * mInv * laplacian;
        } else {
            mat = laplacian.transpose() * laplacian;
        }
    } else {
        mat = laplacian.transpose() * laplacian;
    }
    if (numConstraints > 0) {
        SpMat F(numConstraints, dim);
        F.setFromTriplets(tripletListF.begin(), tripletListF.end());
        mat += static_cast<double>(numTet) * (constraintMat * F);
    }
    double diagSumC = 0.0;
    for (int i = 0; i < dim; i++) {
        diagSumC += std::abs(mat.coeff(i, i));
    }
    const double regEpsC = 1e-14 * std::max(1e-12, diagSumC / static_cast<double>(std::max(1, dim)));
    for (int i = 0; i < dim; i++) {
        mat.coeffRef(i, i) += regEpsC;
    }
    solver.compute(mat);
    if (solver.info() != Success) {
        MGlobal::displayWarning("Cleanup the mesh first: Mesh menu => Cleanup => Remove zero edges, faces");
        return ERROR_ARAP_PRECOMPUTE;
    }
    return 0;
}

inline void Laplacian::computeTetMatrixInverse() {
    tetMatrixInverse.resize(numTet);
    for (int i = 0; i < numTet; i++) {
        FullPivLU<Matrix4d> lu(tetMatrix[i]);
        if (lu.isInvertible() && std::abs(tetMatrix[i].determinant()) > 1e-15) {
            tetMatrixInverse[i] = lu.inverse();
        } else {
            Matrix4d MtM = tetMatrix[i].transpose() * tetMatrix[i] + 1e-10 * Matrix4d::Identity();
            tetMatrixInverse[i] = MtM.ldlt().solve(tetMatrix[i].transpose());
        }
    }
}
