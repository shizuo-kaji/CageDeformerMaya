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

#include <map>
#include <vector>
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

    int num;
    bool rotationConsistency;

    BlendAff(int n = 0) : num(n), rotationConsistency(false) {
        setNum(n);
    }

    inline void setNum(int n) {
        num = n;
        Aff.resize(num, Matrix4d::Identity());
        centre.resize(num, Vector3d::Zero());
        L.resize(num, Vector3d::Zero());
    }

    inline void parametrise(int mode);
    inline void clearRotation() {
        logR.clear();
        logSE.clear();
    }
};

inline void BlendAff::parametrise(int mode) {
    if (mode == BM_SRL || mode == BM_SSE || mode == BM_SQL) {
        R.resize(num);
        logS.resize(num);
        S.resize(num);
        for (int i = 0; i < num; i++) {
            parametriseGL(Aff[i].block<3, 3>(0, 0), logS[i], R[i]);
            L[i] = transPart(Aff[i]);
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
                    SE[i] = pad(R[i], L[i]);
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
            L[i] = transPart(Aff[i]);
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
