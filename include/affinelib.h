/**
 * @file affinelib.h
 * @brief Header-only library for 3D affine transformation
 * @brief An implementation of the paper "A concise parametrisation of affine transformation"
 *        by S. Kaji and H. Ochiai (SIAM J. Imaging Sciences, 2016)
 * @section LICENSE
 *          The MIT License
 * @section Requirements
 *          Eigen 3 library, (optional) MKL
 * @section CAUTION
 *          The convention used here is different from the one in the paper;
 *          matrices act on row vectors by right multiplication (transposed vs. paper).
 * @version 0.30-maya (non-throwing Maya edition)
 * @date 2026
 * @author Shizuo KAJI
 */

#pragma once

// uncomment if you use MKL
// #define EIGEN_USE_MKL_ALL

#ifndef _USE_MATH_DEFINES
#define _USE_MATH_DEFINES
#endif

#include <Eigen/Dense>
#include <Eigen/SVD>
#include <Eigen/StdVector>
#include <Eigen/Geometry>
#include <unsupported/Eigen/MatrixFunctions>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <vector>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#ifndef M_PI_2
#define M_PI_2 1.57079632679489661923
#endif

/// threshold for small values to be regarded zero
#ifndef EPSILON
#define EPSILON 1e-12
#endif
/// tolerance for numerical checks
#ifndef TOLERANCE
#define TOLERANCE 1e-5
#endif

/// 3x3 identity matrix
#ifndef Id3
#define Id3 Eigen::Matrix3d::Identity()
#endif
/// macro to print an Eigen object
#ifndef PRINT_MAT
#define PRINT_MAT(X) std::cout << #X << ":\n" << (X) << std::endl << std::endl
#endif

/// For vectorization of Eigen objects (no-op on C++17+, safe on C++11/14)
EIGEN_DEFINE_STL_VECTOR_SPECIALIZATION(Eigen::Matrix4d)
EIGEN_DEFINE_STL_VECTOR_SPECIALIZATION(Eigen::Vector4d)

namespace AffineLib {
    using Eigen::AngleAxisd;
    using Eigen::ComputeFullU;
    using Eigen::ComputeFullV;
    using Eigen::EigenvaluesOnly;
    using Eigen::JacobiSVD;
    using Eigen::Matrix3d;
    using Eigen::Matrix4d;
    using Eigen::MatrixXf;
    using Eigen::RowVector4d;
    using Eigen::SelfAdjointEigenSolver;
    using Eigen::Vector3d;
    using Eigen::Vector4d;
    using Eigen::VectorXf;

    inline Matrix4d pad(const Matrix3d& m, const Vector3d& l, const double br = 1.0)
    /** compose an affine matrix from linear matrix and translation vector
     * @param m 3x3-matrix
     * @param l 3-dim translation vector
     * @param br value of bottom right corner; set to 0.0 for log matrix
     * @return 4x4-affine transformation matrix
     */
    {
        Matrix4d aff;
        aff << m(0,0), m(0,1), m(0,2), 0.0,
               m(1,0), m(1,1), m(1,2), 0.0,
               m(2,0), m(2,1), m(2,2), 0.0,
               l[0],   l[1],   l[2],   br;
        return aff;
    }

    inline RowVector4d pad(const Vector3d& v)
    /** compose a 4-vector by concatenating 1 at the 4th coordinate
     * @param v 3-vector
     * @return 4-vector
     */
    {
        return RowVector4d(v[0], v[1], v[2], 1.0);
    }

    inline Vector3d transPart(const Matrix4d& m)
    /** extract the translation vector from an affine matrix
     * @param m affine matrix
     * @return 3D translation vector
     */
    {
        return Vector3d(m(3,0), m(3,1), m(3,2));
    }

    inline Matrix3d logSO(const Matrix3d& m)
    /** Log for a rotational matrix using Axis-Angle
     * @param m rotational matrix (in SO(3))
     * @return primary value of log(m)
     */
    {
        if (!m.allFinite()) {
            return Matrix3d::Zero();
        }
        Matrix3d R = m;
        // Project mildly drifted matrices back onto SO(3)
        if ((R * R.transpose() - Matrix3d::Identity()).squaredNorm() > TOLERANCE) {
            JacobiSVD<Matrix3d> svd(R, ComputeFullU | ComputeFullV);
            Matrix3d U = svd.matrixU();
            Matrix3d V = svd.matrixV();
            Matrix3d sgn = Matrix3d::Identity();
            if ((U * V.transpose()).determinant() < 0.0) {
                sgn(2,2) = -1.0;
            }
            R = U * sgn * V.transpose();
        }
        AngleAxisd X(R);
        const Vector3d axis = X.axis();
        if (!axis.allFinite() || !std::isfinite(X.angle())) {
            return Matrix3d::Zero();
        }
        Matrix3d A;
        A <<  0.0,     -axis[2],  axis[1],
              axis[2],  0.0,     -axis[0],
             -axis[1],  axis[0],  0.0;
        return X.angle() * A;
    }

    inline Matrix3d logSOc(const Matrix3d& m, const Matrix3d& P = Matrix3d::Zero())
    /** "Continuous" log for a rotational matrix
     * @param m rotational matrix
     * @param P previous anti-symmetric log matrix
     * @return the branch of log(m) closest to P
     */
    {
        if (!m.allFinite()) {
            return P.allFinite() ? P : Matrix3d::Zero();
        }
        Matrix3d R = m;
        if ((R * R.transpose() - Matrix3d::Identity()).squaredNorm() > TOLERANCE) {
            JacobiSVD<Matrix3d> svd(R, ComputeFullU | ComputeFullV);
            Matrix3d U = svd.matrixU();
            Matrix3d V = svd.matrixV();
            Matrix3d sgn = Matrix3d::Identity();
            if ((U * V.transpose()).determinant() < 0.0) {
                sgn(2,2) = -1.0;
            }
            R = U * sgn * V.transpose();
        }
        AngleAxisd X(R);
        double theta = X.angle();
        Vector3d n = X.axis();
        Vector3d prevN(-P(1,2), P(0,2), -P(0,1));
        double prevTheta = prevN.norm();
        if (std::abs(std::sin(theta)) < 1e-12 && theta < M_PI_2) {
            if (prevTheta > 1e-12) {
                n = prevN / prevTheta;
            } else if (!n.allFinite() || n.norm() < 1e-12) {
                n = Vector3d(1.0, 0.0, 0.0);
            }
        }
        if (n.norm() > 1e-12) {
            n.normalize();
        }
        Matrix3d A;
        A <<  0.0,  -n[2],  n[1],
              n[2],  0.0,  -n[0],
             -n[1],  n[0],  0.0;
        if (n.dot(prevN) < 0.0) {
            A = -A;
            theta = -theta;
        }
        while (theta - prevTheta > M_PI) {
            theta -= 2.0 * M_PI;
        }
        while (prevTheta - theta > M_PI) {
            theta += 2.0 * M_PI;
        }
        return theta * A;
    }

    inline Matrix3d expTaylor(const Matrix3d& m, const int deg = 50)
    /** exp by Taylor expansion
     * @param m 3x3 matrix
     * @param deg degree of Taylor expansion
     * @return exp(m)
     */
    {
        Matrix3d A = Matrix3d::Identity();
        Matrix3d mPow = Matrix3d::Identity();
        for (int i = 1; i <= deg; i++) {
            mPow = (m * mPow) / static_cast<double>(i);
            A += mPow;
        }
        return A;
    }

    inline Matrix3d logTaylor(const Matrix3d& m, const int deg = 50)
    /** log by Taylor expansion
     * @param m 3x3 matrix
     * @param deg degree of Taylor expansion
     * @return log(m)
     */
    {
        Matrix3d A = Matrix3d::Zero();
        Matrix3d mPow = -Matrix3d::Identity();
        const Matrix3d I = Matrix3d::Identity();
        for (int i = 1; i <= deg; i++) {
            mPow = (I - m) * mPow;
            A += mPow / static_cast<double>(i);
        }
        return A;
    }

    inline Matrix3d expSO(const Matrix3d& m)
    /** exp for an anti-symmetric matrix using Rodrigues' formula
     * @param m anti-symmetric matrix
     * @return exp(m)
     */
    {
        if (!m.allFinite()) {
            return Matrix3d::Identity();
        }
        // Enforce skew-symmetry numerically
        Matrix3d W = 0.5 * (m - m.transpose());
        double norm2 = W(0,1) * W(0,1) + W(0,2) * W(0,2) + W(1,2) * W(1,2);
        const Matrix3d I = Matrix3d::Identity();
        if (norm2 < EPSILON) {
            return I + W + 0.5 * W * W;
        }
        double norm = std::sqrt(norm2);
        return I + (std::sin(norm) / norm) * W + ((1.0 - std::cos(norm)) / norm2) * W * W;
    }

    inline Matrix4d expSE(const Matrix4d& mm)
    /** exp for the log of a rigid transformation (screw) matrix
     * @param mm the log of a rigid transformation matrix
     * @return exp(mm)
     */
    {
        if (!mm.allFinite()) {
            return Matrix4d::Identity();
        }
        Matrix3d m = 0.5 * (mm.block<3,3>(0,0) - mm.block<3,3>(0,0).transpose());
        Vector3d v(mm(3,0), mm(3,1), mm(3,2));
        double norm2 = m(0,1) * m(0,1) + m(0,2) * m(0,2) + m(1,2) * m(1,2);
        const Matrix3d I = Matrix3d::Identity();
        if (norm2 < EPSILON) {
            Matrix3d R = I + m + 0.5 * m * m;
            Matrix3d A = I + 0.5 * m + (1.0 / 6.0) * m * m;
            return pad(R, A.transpose() * v);
        }
        double norm = std::sqrt(norm2);
        Matrix3d R = I + (std::sin(norm) / norm) * m + ((1.0 - std::cos(norm)) / norm2) * m * m;
        Matrix3d A = I + ((1.0 - std::cos(norm)) / norm2) * m + ((norm - std::sin(norm)) / (norm * norm2)) * m * m;
        return pad(R, A.transpose() * v);
    }

    inline Matrix4d logSEc(const Matrix4d& mm, const Matrix4d& P = Matrix4d::Zero())
    /** "Continuous" log for a rigid transformation (screw) matrix
     * @param mm rigid transformation matrix
     * @param P previous log matrix
     * @return branch of log(mm) closest to P
     */
    {
        if (!mm.allFinite()) {
            return P.allFinite() ? P : Matrix4d::Zero();
        }
        Matrix3d m = mm.block<3,3>(0,0);
        Vector3d v = transPart(mm);
        Matrix3d X = logSOc(m, P.block<3,3>(0,0));
        double theta = std::sqrt(X(1,2) * X(1,2) + X(0,2) * X(0,2) + X(0,1) * X(0,1));
        const Matrix3d I = Matrix3d::Identity();
        Matrix3d A;
        Vector3d l;
        if (std::abs(1.0 - std::cos(theta)) < 1e-10) {
            if (theta < 1e-10) {
                l = v;
            } else {
                double prevTheta = std::sqrt(P(1,2) * P(1,2) + P(0,2) * P(0,2) + P(0,1) * P(0,1));
                if (prevTheta < 1e-10) {
                    l = v;
                } else {
                    l = (theta / prevTheta) * transPart(P);
                }
            }
        } else if (std::abs(1.0 + std::cos(theta)) < 1e-10) {
            A = I - 0.5 * X + (1.0 / (theta * theta)) * X * X;
            l = A.transpose() * v;
        } else {
            A = I - 0.5 * X + (1.0 / (theta * theta) - 0.5 * (1.0 + std::cos(theta)) / (std::sin(theta) * theta)) * X * X;
            l = A.transpose() * v;
        }
        return pad(X, l, 0.0);
    }

    inline Matrix3d logDiag(const Matrix3d& U, const Vector3d& s)
    /** log for a diagonalised matrix m = U diag(s) U^t with positive eigenvalues
     * @param U rotational diagonalising matrix
     * @param s eigenvalues (clamped to > 1e-12)
     * @return log(m)
     */
    {
        Vector3d safe_s = s.cwiseMax(1e-12);
        Vector3d d = safe_s.array().log();
        return U * d.asDiagonal() * U.transpose();
    }

    inline Matrix3d expDiag(const Matrix3d& U, const Vector3d& s)
    /** exp for a diagonalised matrix m = U diag(s) U^{-1}
     * @param U diagonalising matrix
     * @param s eigenvalues
     * @return exp(m)
     */
    {
        Vector3d d = s.array().exp();
        return U * d.asDiagonal() * U.inverse();
    }

    inline Matrix3d expSymDiag(const Matrix3d& m)
    /** exp for a symmetric matrix by diagonalization
     * @param m symmetric matrix
     * @return exp(m)
     */
    {
        Matrix3d sym = 0.5 * (m + m.transpose());
        const Matrix3d I = Matrix3d::Identity();
        if (sym.squaredNorm() < EPSILON) {
            return I + sym + 0.5 * sym * sym;
        }
        SelfAdjointEigenSolver<Matrix3d> eigensolver;
        eigensolver.compute(sym);
        Vector3d s(eigensolver.eigenvalues());
        Matrix3d U(eigensolver.eigenvectors());
        s = s.array().exp();
        return U * s.asDiagonal() * U.transpose();
    }

    inline Matrix3d logSymDiag(const Matrix3d& m)
    /** log for a positive definite symmetric matrix by diagonalization
     * @param m symmetric matrix
     * @return log(m)
     */
    {
        Matrix3d sym = 0.5 * (m + m.transpose());
        const Matrix3d I = Matrix3d::Identity();
        if ((sym - I).squaredNorm() < EPSILON) {
            Matrix3d B = sym - I;
            return B - 0.5 * B * B;
        }
        SelfAdjointEigenSolver<Matrix3d> eigensolver;
        eigensolver.compute(sym);
        Vector3d s = eigensolver.eigenvalues().cwiseMax(1e-12);
        Matrix3d U(eigensolver.eigenvectors());
        s = s.array().log();
        return U * s.asDiagonal() * U.transpose();
    }

    inline Matrix3d expSym(const Matrix3d& m, Vector3d e = Vector3d::Zero())
    /** exp for a symmetric matrix by spectral decomposition
     * @param m symmetric matrix
     * @param e if eigenvalues of m are provided, we use them
     * @return exp(m)
     */
    {
        if (!m.allFinite()) {
            return Matrix3d::Identity();
        }
        Matrix3d sym = 0.5 * (m + m.transpose());
        const Matrix3d I = Matrix3d::Identity();
        if (e == Vector3d::Zero()) {
            SelfAdjointEigenSolver<Matrix3d> eigensolver;
            eigensolver.computeDirect(sym, EigenvaluesOnly);
            e = eigensolver.eigenvalues();
            if (!e.allFinite() || std::abs(e[0]) < TOLERANCE) {
                eigensolver.compute(sym, EigenvaluesOnly);
                e = eigensolver.eigenvalues();
            }
        }
        Matrix3d A = sym - e[1] * I;
        double x = e[0] - e[1];
        double y = e[2] - e[1];
        // Since e[0] <= e[1] <= e[2], |x - y| small implies |x| and |y| are both small.
        if (A.squaredNorm() < EPSILON || std::abs(x - y) <= 1e-7) {
            return std::exp(e[1]) * (I + A + 0.5 * A * A);
        }
        double t2ex = (std::abs(x) > 1e-5) ? (std::exp(x) - 1.0 - x) / (x * x) : (0.5 + x / 6.0 + x * x / 24.0);
        double t2ey = (std::abs(y) > 1e-5) ? (std::exp(y) - 1.0 - y) / (y * y) : (0.5 + y / 6.0 + y * y / 24.0);

        double b = 1.0 - x * y * (t2ex - t2ey) / (x - y);
        double c = (x * t2ex - y * t2ey) / (x - y);
        Matrix3d ans = std::exp(e[1]) * (I + b * A + c * A * A);
        return 0.5 * (ans + ans.transpose());
    }

    inline Matrix3d logSym(const Matrix3d& m, Vector3d& lambda)
    /** log for a positive definite symmetric matrix by spectral decomposition
     * @param m symmetric matrix
     * @param lambda returns eigenvalues for log(m)
     * @return log(m)
     */
    {
        if (!m.allFinite()) {
            lambda = Vector3d::Zero();
            return Matrix3d::Zero();
        }
        Matrix3d sym = 0.5 * (m + m.transpose());
        const Matrix3d I = Matrix3d::Identity();
        SelfAdjointEigenSolver<Matrix3d> eigensolver;
        eigensolver.computeDirect(sym, EigenvaluesOnly);
        Vector3d e = eigensolver.eigenvalues();
        if (!e.allFinite() || e[0] <= TOLERANCE) {
            eigensolver.compute(sym, EigenvaluesOnly);
            e = eigensolver.eigenvalues();
        }
        // Clamp eigenvalues so degenerate / near-singular matrices never yield NaN.
        e = e.cwiseMax(1e-12);
        lambda = e.array().log();
        double x = e[0] / e[1];
        double y = e[2] / e[1];
        if ((sym - e[1] * I).squaredNorm() < EPSILON || (std::abs(x - 1.0) < 1e-6 && std::abs(y - 1.0) < 1e-6)) {
            Matrix3d B = sym / e[1] - I;
            Matrix3d ans = std::log(e[1]) * I + B - 0.5 * B * B;
            return 0.5 * (ans + ans.transpose());
        }
        if (std::abs(x - y) < 1e-6) {
            // Two or more eigenvalues nearly equal: use safe eigendecomposition
            return logSymDiag(sym);
        }
        double t2lx = (std::abs(x - 1.0) > 1e-5) ? (std::log(x) - x + 1.0) / (x - 1.0)
                                                 : (-(x - 1.0) / 2.0 + (x - 1.0) * (x - 1.0) / 3.0);
        double t2ly = (std::abs(y - 1.0) > 1e-5) ? (std::log(y) - y + 1.0) / (y - 1.0)
                                                 : (-(y - 1.0) / 2.0 + (y - 1.0) * (y - 1.0) / 3.0);
        double a = -1.0 + (y * t2lx - x * t2ly) / (x - y);
        double c = (t2lx - t2ly) / (x - y);
        Matrix3d ans = (a + std::log(e[1])) * I - ((a + c) / e[1]) * sym + (c / (e[1] * e[1])) * sym * sym;
        return 0.5 * (ans + ans.transpose());
    }

    inline Matrix3d frechetSO(const std::vector<Matrix3d>& m, const std::vector<double>& w, const int max_step = 10)
    /** the Frechet mean for rotations
     * @param m array of rotation matrices to be averaged
     * @param w array of weights
     * @param max_step max steps for iteration
     * @return weighted Frechet mean
     */
    {
        if (m.empty() || m.size() != w.size()) {
            return Matrix3d::Identity();
        }
        Matrix3d Z = m[0];
        for (int i = 0; i < max_step; i++) {
            Matrix3d W = Matrix3d::Zero();
            Matrix3d ZI = Z.transpose();
            for (size_t j = 0; j < m.size(); j++) {
                W += w[j] * logSO(ZI * m[j]);
            }
            W = 0.5 * (W - W.transpose());
            if (W.squaredNorm() < EPSILON) break;
            Z = Z * expSO(W);
        }
        return Z;
    }

    inline Matrix3d frechetSym(const std::vector<Matrix3d>& m, const std::vector<double>& w, const int max_step = 10)
    /** the Frechet mean for symmetric positive definite matrices
     * @param m array of positive definite symmetric matrices to be averaged
     * @param w array of weights
     * @param max_step max steps for iteration
     * @return weighted Frechet mean
     */
    {
        if (m.empty() || m.size() != w.size()) {
            return Matrix3d::Identity();
        }
        Vector3d e;
        Matrix3d Z = 0.5 * (m[0] + m[0].transpose());
        for (int i = 0; i < max_step; i++) {
            // Congruence (log-Euclidean / affine-invariant SPD mean step)
            SelfAdjointEigenSolver<Matrix3d> es(Z);
            Vector3d ev = es.eigenvalues().cwiseMax(1e-12);
            Matrix3d U = es.eigenvectors();
            Vector3d ev_sqrt = ev.array().sqrt();
            Vector3d ev_isqrt = ev_sqrt.array().inverse();
            Matrix3d Z_sqrt = U * ev_sqrt.asDiagonal() * U.transpose();
            Matrix3d Z_isqrt = U * ev_isqrt.asDiagonal() * U.transpose();
            Matrix3d W = Matrix3d::Zero();
            for (size_t j = 0; j < m.size(); j++) {
                Matrix3d M_j = 0.5 * (m[j] + m[j].transpose());
                W += w[j] * logSym(Z_isqrt * M_j * Z_isqrt, e);
            }
            W = 0.5 * (W + W.transpose());
            if (W.squaredNorm() < EPSILON) break;
            Z = Z_sqrt * expSym(W) * Z_sqrt;
            Z = 0.5 * (Z + Z.transpose());
        }
        return Z;
    }

    inline void polarDiag(const Matrix3d& m, Matrix3d& U, Vector3d& s, Matrix3d& R)
    /** Polar decomposition m = U diag(s) U^T R by diagonalisation
     * @param m matrix to be decomposed
     * @param U diagonaliser of symmetric part
     * @param s singular values
     * @param R rotation part
     */
    {
        Matrix3d A = m * m.transpose();
        SelfAdjointEigenSolver<Matrix3d> eigensolver;
        eigensolver.compute(0.5 * (A + A.transpose()));
        s = eigensolver.eigenvalues().cwiseMax(1e-12);
        U = eigensolver.eigenvectors();
        s = s.array().sqrt();
        Vector3d si = s.array().inverse();
        R = U * si.asDiagonal() * U.transpose() * m;
    }

    inline void polarN(const MatrixXf& m, MatrixXf& S, MatrixXf& R)
    /** Polar decomposition m = S R for square matrix of any size
     * @param m matrix to be decomposed
     * @param S symmetric part
     * @param R rotation part
     */
    {
        MatrixXf A = m * m.transpose();
        long N = A.rows();
        SelfAdjointEigenSolver<MatrixXf> eigensolver;
        eigensolver.compute(A, EigenvaluesOnly);
        VectorXf s = eigensolver.eigenvalues().cwiseMax(1e-6f);
        MatrixXf VM = MatrixXf::Zero(N, N);
        float ss;
        for (int i = 0; i < N; i++) {
            ss = 1.0f;
            for (int j = 0; j < N; j++) {
                VM(i, j) = ss;
                ss *= s[i];
            }
        }
        // compute logS
        VectorXf logs = s.array().log();
        VectorXf a = VM.colPivHouseholderQr().solve(logs);
        MatrixXf logS = MatrixXf::Zero(N, N);
        MatrixXf AA = MatrixXf::Identity(N, N);
        for (int i = 0; i < N; i++) {
            logS += a[i] * AA;
            AA *= A;
        }
        logS /= 2.0f;
        // compute S
        s = logs / 2.0f;
        for (int i = 0; i < N; i++) {
            ss = 1.0f;
            for (int j = 0; j < N; j++) {
                VM(i, j) = ss;
                ss *= s[i];
            }
        }
        VectorXf exps = s.array().exp();
        VectorXf b = VM.colPivHouseholderQr().solve(exps);
        S = MatrixXf::Zero(N, N);
        AA = MatrixXf::Identity(N, N);
        for (int i = 0; i < N; i++) {
            S += b[i] * AA;
            AA *= logS;
        }
        // compute R
        s = -s;
        for (int i = 0; i < N; i++) {
            ss = 1.0f;
            for (int j = 0; j < N; j++) {
                VM(i, j) = ss;
                ss *= s[i];
            }
        }
        VectorXf expsinv = exps.array().inverse();
        VectorXf c = VM.colPivHouseholderQr().solve(expsinv);
        MatrixXf SINV = MatrixXf::Zero(N, N);
        AA = MatrixXf::Identity(N, N);
        for (int i = 0; i < N; i++) {
            SINV += c[i] * AA;
            AA *= -logS;
        }
        R = SINV * m;
    }

    inline void polarBySVD(const Matrix3d& m, Matrix3d& U, Vector3d& s, Matrix3d& R)
    /** Polar decomposition m = U diag(s) U^T R by SVD
     * @param m matrix to be decomposed
     * @param U diagonaliser of symmetric part
     * @param s singular values
     * @param R rotation part
     */
    {
        JacobiSVD<Matrix3d> svd(m, ComputeFullU | ComputeFullV);
        U = svd.matrixU();
        s = svd.singularValues();
        R = svd.matrixU() * svd.matrixV().transpose();
    }

    inline void polarByParam(const Matrix3d& m, Matrix3d& S, Matrix3d& R)
    /** Polar decomposition m = S R by parametrisation map
     * @param m matrix to be decomposed
     * @param S shear part
     * @param R rotation part
     */
    {
        Vector3d lambda = Vector3d::Zero();
        Matrix3d logS = logSym(m * m.transpose(), lambda) / 2.0;
        S = expSym(logS, lambda / 2.0);
        R = expSym(-logS, -lambda / 2.0) * m;
    }

    inline int polarHigham(const Matrix3d& m, Matrix3d& S, Matrix3d& R, const int max_iter = 50)
    /** Polar decomposition m = S R by Higham's iterative method with SVD fallback
     * @param m matrix to be decomposed
     * @param S symmetric part
     * @param R rotation part (proper rotation in SO(3) when falling back)
     * @param max_iter maximum iterations before SVD fallback
     * @return number of iterations
     */
    {
        const double scale = m.norm() / std::sqrt(3.0);
        if (!m.allFinite() || scale < 1e-15) {
            S = Matrix3d::Identity();
            R = Matrix3d::Identity();
            return 0;
        }
        Matrix3d Curr = m;
        Matrix3d Prev;
        int iter = 0;
        bool fallback = (m.determinant() <= 1e-12 * scale * scale * scale);
        if (!fallback) {
            do {
                double det = Curr.determinant();
                if (!Curr.allFinite() || std::abs(det) < 1e-12 * scale * scale * scale) {
                    fallback = true;
                    break;
                }
                Matrix3d Ad = Curr.inverse().transpose();
                double nad = Ad.array().abs().colwise().sum().maxCoeff() * Ad.array().abs().rowwise().sum().maxCoeff();
                double na = Curr.array().abs().colwise().sum().maxCoeff() * Curr.array().abs().rowwise().sum().maxCoeff();
                if (!std::isfinite(nad) || !std::isfinite(na) || na < 1e-24 || nad < 1e-24) {
                    fallback = true;
                    break;
                }
                double gamma = std::sqrt(std::sqrt(nad / na));
                Prev = Curr;
                Curr = (0.5 * gamma) * Curr + (0.5 / gamma) * Ad;
                iter++;
                if (!Curr.allFinite()) {
                    fallback = true;
                    break;
                }
            } while (iter < max_iter && (Prev - Curr).lpNorm<1>() > EPSILON * Prev.lpNorm<1>());
        }

        if (fallback || iter >= max_iter || !Curr.allFinite() || Curr.determinant() < 0.0) {
            JacobiSVD<Matrix3d> svd(m, ComputeFullU | ComputeFullV);
            Matrix3d U = svd.matrixU();
            Matrix3d V = svd.matrixV();
            Matrix3d sgn = Matrix3d::Identity();
            if ((U * V.transpose()).determinant() < 0.0) {
                sgn(2,2) = -1.0;
            }
            R = U * sgn * V.transpose();
            S = m * R.transpose();
            S = 0.5 * (S + S.transpose());
            return iter;
        }
        R = Curr;
        S = m * Curr.transpose();
        S = 0.5 * (S + S.transpose());
        return iter;
    }

    /** Minimal proper rotation for row-vector action: u1^T * M = v1^T (zero roll ambiguity). */
    inline Matrix3d rotationFromRank1SVD(const Vector3d& u1, const Vector3d& v1) {
        if (!u1.allFinite() || !v1.allFinite() || u1.squaredNorm() < 1e-24 || v1.squaredNorm() < 1e-24) {
            return Matrix3d::Identity();
        }
        return Eigen::Quaterniond::FromTwoVectors(u1.normalized(), v1.normalized()).toRotationMatrix().transpose();
    }

    inline void parametriseGL(const Matrix3d& m, Matrix3d& logS, Matrix3d& R)
    /** Parametrisation map for GL(3)
     * @param m linear matrix to be decomposed (falls back safely if singular or det < 0)
     * @param logS log of shear part
     * @param R rotation part in SO(3)
     */
    {
        if (!m.allFinite()) {
            logS = Matrix3d::Zero();
            R = Matrix3d::Identity();
            return;
        }
        if (m.determinant() <= 1e-12) {
            JacobiSVD<Matrix3d> svd(m, ComputeFullU | ComputeFullV);
            Matrix3d U = svd.matrixU();
            Matrix3d V = svd.matrixV();
            Matrix3d sgn = Matrix3d::Identity();
            if ((U * V.transpose()).determinant() < 0.0) {
                sgn(2,2) = -1.0;
            }
            R = U * sgn * V.transpose();
            Vector3d safe_s = svd.singularValues().cwiseMax(1e-12);
            Vector3d ls = safe_s.array().log();
            logS = U * ls.asDiagonal() * U.transpose();
            logS = 0.5 * (logS + logS.transpose());
            return;
        }
        Vector3d lambda = Vector3d::Zero();
        logS = logSym(m * m.transpose(), lambda) / 2.0;
        R = expSym(-logS, -lambda / 2.0) * m;
    }

    template<typename T>
    inline T blendMat(const std::vector<T>& A, const std::vector<double>& weight)
    /** blend matrices
     * @param A array of matrices
     * @param weight array of weights
     * @return blended matrix
     */
    {
        T X = T::Zero();
        const size_t n = std::min(A.size(), weight.size());
        for (size_t i = 0; i < n; i++) {
            X += weight[i] * A[i];
        }
        return X;
    }

    template<typename T>
    inline T blendMatLin(const std::vector<T>& A, const std::vector<double>& weight)
    /** blend matrices; if weight doesn't sum up to one, the result will be complemented by identity
     * @param A list of matrices
     * @param weight list of weights
     * @return blended matrix
     */
    {
        T X = T::Zero();
        double sum = 0.0;
        const size_t n = std::min(A.size(), weight.size());
        for (size_t i = 0; i < n; i++) {
            X += weight[i] * A[i];
            sum += weight[i];
        }
        X += (1.0 - sum) * T::Identity();
        return X;
    }

    inline Vector4d blendQuat(const std::vector<Vector4d>& A, const std::vector<double>& weight)
    /** blend 4-vectors (quaternions) with hemisphere alignment; if weights don't sum to 1, complement with identity (0,0,0,1)
     * @param A list of 4-vectors (x, y, z, w)
     * @param weight list of weights
     * @return unit blended 4-vector
     */
    {
        const size_t n = std::min(A.size(), weight.size());
        Vector4d ref(0.0, 0.0, 0.0, 1.0);
        for (size_t i = 0; i < n; i++) {
            if (std::abs(weight[i]) > 1e-12 && A[i].squaredNorm() > 1e-24) {
                ref = A[i];
                break;
            }
        }
        Vector4d X = Vector4d::Zero();
        double sum = 0.0;
        for (size_t i = 0; i < n; i++) {
            Vector4d qi = A[i];
            if (qi.dot(ref) < 0.0) {
                qi = -qi;
            }
            X += weight[i] * qi;
            sum += weight[i];
        }
        Vector4d id_q(0.0, 0.0, 0.0, 1.0);
        if (id_q.dot(ref) < 0.0) {
            id_q = -id_q;
        }
        X += (1.0 - sum) * id_q;
        if (!X.allFinite() || X.squaredNorm() < 1e-24) {
            return Vector4d(0.0, 0.0, 0.0, 1.0);
        }
        return X.normalized();
    }
}
