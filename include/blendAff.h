/**
 * @file blendAff.h
 * @brief Blending affine transformations
 * @section LICENSE The MIT License
 * @section requirements: Eigen library
 * @version 0.20
 * @date 2026
 * @author Shizuo KAJI
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <map>
#include <numeric>
#include <vector>
#include <Eigen/Geometry>
#include <Eigen/Sparse>
#include "affinelib.h"
#include "deformerConst.h"

using namespace Eigen;
using namespace AffineLib;

class BlendAff {
public:
    EIGEN_MAKE_ALIGNED_OPERATOR_NEW

    std::vector<Matrix3d> logR, R, logS, S, logGL;
    std::vector<Matrix4d> logSE, SE, logAff, Aff;
    std::vector<Vector3d> L;
    std::vector<Vector4d> quat;
    std::vector<Vector3d> centre;
    std::vector<Vector3d> deltaCentre;

    int num;
    bool rotationConsistency;
    bool modernMode;

    BlendAff(int n = 0) : num(n), rotationConsistency(false), modernMode(true) {
        setNum(n);
    }

    inline void setNum(int n) {
        num = n;
        Aff.resize(num, Matrix4d::Identity());
        centre.resize(num, Vector3d::Zero());
        deltaCentre.resize(num, Vector3d::Zero());
        L.resize(num, Vector3d::Zero());
    }

    inline void parametrise(int mode);
    inline Vector3d weightedCentre(const std::vector<double>& w) const;
    inline Matrix3d frechetPartial(const std::vector<double>& wr, double weightScale = 1.0, int maxStep = 10) const;
    inline Matrix4d blend(short mode,
                          const std::vector<double>& wr,
                          const std::vector<double>& ws,
                          const std::vector<double>& wl,
                          bool frechetSum = false,
                          double weightScale = 1.0,
                          Matrix3d* outS = nullptr) const;
    inline Matrix4d blend(short mode,
                          const std::vector<double>& w,
                          bool frechetSum = false,
                          double weightScale = 1.0,
                          Matrix3d* outS = nullptr) const {
        return blend(mode, w, w, w, frechetSum, weightScale, outS);
    }
    inline void clearRotation() {
        logR.clear();
        logSE.clear();
    }
};

inline Vector3d BlendAff::weightedCentre(const std::vector<double>& w) const {
    if (w.empty() || centre.empty()) return Vector3d::Zero();
    const size_t n = std::min(w.size(), centre.size());
    double sum = 0.0;
    Vector3d c = Vector3d::Zero();
    for (size_t i = 0; i < n; ++i) {
        const double a = std::abs(w[i]);
        sum += a;
        c += a * centre[i];
    }
    return (sum > 1e-12) ? Vector3d(c / sum) : Vector3d::Zero();
}

inline Matrix3d BlendAff::frechetPartial(const std::vector<double>& wr, double weightScale, int maxStep) const {
    if (R.empty() || wr.empty()) return Matrix3d::Identity();
    const size_t n = std::min(R.size(), wr.size());
    double sumW = 0.0;
    double absSum = 0.0;
    for (size_t i = 0; i < n; ++i) {
        const double wi = weightScale * wr[i];
        sumW += wi;
        absSum += std::abs(wi);
    }
    if (absSum <= 1e-12) return Matrix3d::Identity();
    const double slack = std::max(0.0, 1.0 - sumW);
    Matrix3d Z = (logR.size() >= n) ? expSO(weightScale * blendMat(logR, wr)) : Matrix3d::Identity();
    for (int k = 0; k < maxStep; ++k) {
        const Matrix3d Zt = Z.transpose();
        Matrix3d W = slack * logSO(Zt);
        for (size_t i = 0; i < n; ++i) {
            const double wi = weightScale * wr[i];
            if (std::abs(wi) > 1e-15) {
                W += wi * logSO(Zt * R[i]);
            }
        }
        if (!W.allFinite()) break;
        if (W.squaredNorm() < 1e-12) break;
        Z = Z * expSO(W);
    }
    return Z;
}

inline void BlendAff::parametrise(int mode) {
    centre.resize(num, Vector3d::Zero());
    deltaCentre.resize(num, Vector3d::Zero());
    L.resize(num, Vector3d::Zero());
    for (int i = 0; i < num; i++) {
        const Vector3d c_prime = (centre[i].transpose() * Aff[i].block<3, 3>(0, 0)).transpose() + transPart(Aff[i]);
        deltaCentre[i] = c_prime - centre[i];
        L[i] = transPart(Aff[i]);
    }
    if (mode == BM_SRL || mode == BM_SSE || mode == BM_SQL) {
        R.resize(num);
        logS.resize(num);
        S.resize(num);
        for (int i = 0; i < num; i++) {
            parametriseGL(Aff[i].block<3, 3>(0, 0), logS[i], R[i]);
        }
        switch (mode) {
            case BM_SRL:
                if (rotationConsistency) {
                    logR.resize(num, Matrix3d::Zero());
                } else {
                    logR.assign(num, Matrix3d::Zero());
                }
                for (int i = 0; i < num; i++) {
                    logR[i] = logSOc(R[i], logR[i]);
                    S[i] = expSym(logS[i]);
                }
                break;
            case BM_SSE:
                if (rotationConsistency) {
                    logSE.resize(num, Matrix4d::Zero());
                } else {
                    logSE.assign(num, Matrix4d::Zero());
                }
                SE.resize(num);
                for (int i = 0; i < num; i++) {
                    const Vector3d c_prime = centre[i] + deltaCentre[i];
                    const Vector3d l_rigid = c_prime - (centre[i].transpose() * R[i]).transpose();
                    SE[i] = pad(R[i], l_rigid);
                    logSE[i] = logSEc(SE[i], logSE[i]);
                }
                break;
            case BM_SQL:
                quat.resize(num);
                for (int i = 0; i < num; i++) {
                    Quaternion<double> Q(R[i].transpose());
                    Q.normalize();
                    quat[i] << Q.x(), Q.y(), Q.z(), Q.w();
                    S[i] = expSym(logS[i]);
                }
                break;
            default:
                break;
        }
    } else if (mode == BM_LOG3) {
        logGL.resize(num);
        for (int i = 0; i < num; i++) {
            Matrix3d lin = Aff[i].block<3, 3>(0, 0);
            if (lin.determinant() > 1e-12) {
                logGL[i] = lin.log();
            } else {
                Matrix3d ls, rr;
                parametriseGL(lin, ls, rr);
                logGL[i] = ls + logSO(rr);
            }
            if (!logGL[i].allFinite()) logGL[i].setZero();
        }
    } else if (mode == BM_LOG4) {
        logAff.resize(num);
        for (int i = 0; i < num; i++) {
            if (std::abs(Aff[i].determinant()) > 1e-12) {
                logAff[i] = Aff[i].log();
            } else {
                logAff[i].setZero();
            }
            if (!logAff[i].allFinite()) logAff[i].setZero();
        }
    }
}

inline Matrix4d BlendAff::blend(short mode,
                                const std::vector<double>& wr,
                                const std::vector<double>& ws,
                                const std::vector<double>& wl,
                                bool frechetSum,
                                double weightScale,
                                Matrix3d* outS) const {
    if (std::abs(weightScale) <= 1e-15) {
        if (outS) *outS = Matrix3d::Identity();
        return Matrix4d::Identity();
    }
    if (mode == BM_SRL) {
        const Vector3d cs = weightedCentre(ws);
        const Vector3d cr = weightedCentre(wr);
        const Matrix3d SS = expSym(weightScale * blendMat(logS, ws));
        if (outS) *outS = SS;
        Matrix3d RR;
        if (frechetSum) {
            if (modernMode) {
                RR = frechetPartial(wr, weightScale);
            } else if (std::abs(weightScale - 1.0) <= 1e-15) {
                RR = frechetSO(R, wr);
            } else {
                std::vector<double> wrScaled(wr.size());
                for (size_t i = 0; i < wr.size(); ++i) wrScaled[i] = weightScale * wr[i];
                RR = frechetSO(R, wrScaled);
            }
        } else {
            RR = expSO(weightScale * blendMat(logR, wr));
        }
        const Vector3d t = weightScale * blendMat(deltaCentre, wl);
        const Matrix4d Mscale = pad(SS, cs - (cs.transpose() * SS).transpose());
        const Matrix4d Mrot = pad(RR, cr - (cr.transpose() * RR).transpose() + t);
        return Mscale * Mrot;
    } else if (mode == BM_SSE) {
        const Vector3d cs = weightedCentre(ws);
        const Matrix3d SS = expSym(weightScale * blendMat(logS, ws));
        if (outS) *outS = SS;
        const Matrix4d Mscale = pad(SS, cs - (cs.transpose() * SS).transpose());
        Matrix4d Mrig = expSE(weightScale * blendMat(logSE, wr));
        if (&wl != &wr) {
            Vector3d extra_t = Vector3d::Zero();
            const size_t n = std::min(std::min(wl.size(), wr.size()), deltaCentre.size());
            for (size_t i = 0; i < n; ++i) {
                extra_t += weightScale * (wl[i] - wr[i]) * deltaCentre[i];
            }
            Mrig.block<1, 3>(3, 0) += extra_t.transpose();
        }
        return Mscale * Mrig;
    } else if (mode == BM_LOG3) {
        const Vector3d cr = weightedCentre(wr);
        const Matrix3d GL = (weightScale * blendMat(logGL, wr)).exp();
        const Vector3d t = weightScale * blendMat(deltaCentre, wl);
        return pad(GL, cr - (cr.transpose() * GL).transpose() + t);
    } else if (mode == BM_LOG4) {
        return (weightScale * blendMat(logAff, wr)).exp();
    } else if (mode == BM_SQL) {
        const Vector3d cs = weightedCentre(ws);
        const Vector3d cr = weightedCentre(wr);
        Matrix3d SS;
        Vector4d q;
        if (std::abs(weightScale - 1.0) <= 1e-15) {
            SS = blendMatLin(S, ws);
            q = blendQuat(quat, wr);
        } else {
            std::vector<double> wsS(ws.size()), wrS(wr.size());
            for (size_t i = 0; i < ws.size(); ++i) wsS[i] = weightScale * ws[i];
            for (size_t i = 0; i < wr.size(); ++i) wrS[i] = weightScale * wr[i];
            SS = blendMatLin(S, wsS);
            q = blendQuat(quat, wrS);
        }
        if (outS) *outS = SS;
        Quaternion<double> Qrot(q[3], q[0], q[1], q[2]);
        Qrot.normalize();
        const Matrix3d RR = Qrot.toRotationMatrix().transpose();
        const Vector3d t = weightScale * blendMat(deltaCentre, wl);
        return pad(SS, cs - (cs.transpose() * SS).transpose()) * pad(RR, cr - (cr.transpose() * RR).transpose() + t);
    } else if (mode == BM_AFF) {
        if (std::abs(weightScale - 1.0) <= 1e-15) {
            return blendMatLin(Aff, wr);
        }
        std::vector<double> wrS(wr.size());
        for (size_t i = 0; i < wr.size(); ++i) wrS[i] = weightScale * wr[i];
        return blendMatLin(Aff, wrS);
    }
    if (outS) *outS = Matrix3d::Identity();
    return Matrix4d::Identity();
}
