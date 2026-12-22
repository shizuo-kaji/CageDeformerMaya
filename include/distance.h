/**
 * @file distance.h
 * @brief Distance, Ju-Schaefer-Warren 3D Mean Value Coordinates, and weight normalization helpers
 * @section LICENSE The MIT License
 * @version 0.20
 * @date 2026
 * @author Shizuo KAJI
 */

#pragma once

#ifndef _USE_MATH_DEFINES
#define _USE_MATH_DEFINES
#endif

#include <algorithm>
#include <cmath>
#include <numeric>
#include <utility>
#include <vector>
#include <Eigen/Core>
#include <Eigen/Geometry>

#include "deformerConst.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

using namespace Eigen;

class Distance {
public:
    std::vector<std::vector<double>> distPts, distTet;
    std::vector<int> closestPts, closestTet;
    int nHdl, nPts, nTet;

    Distance() : nHdl(0), nPts(0), nTet(0) {}
    Distance(int _nHandle, int _nPts, int _nTet) {
        setNum(_nHandle, _nPts, _nTet);
    }

    inline void setNum(int _nHandle, int _nPts, int _nTet);
    inline void findClosestPts();
    inline void findClosestTet();
    inline void computeCageDistPts(short cageMode, const std::vector<Vector3d>& pts,
                                   const std::vector<Vector3d>& cagePts, const std::vector<int>& cageTetList);
    inline void computeCageDistTet(short cageMode, const std::vector<Vector3d>& tetCenter,
                                   const std::vector<Vector3d>& cagePts, const std::vector<int>& cageTetList);
    inline void computeDistPts(const std::vector<Vector3d>& pts, const std::vector<Vector3d>& hdlPts);
    inline void computeDistTet(const std::vector<Vector3d>& tetCenter, const std::vector<Vector3d>& hdlPts);
    inline double distPtLin(const Vector3d& p, const Vector3d& a, const Vector3d& b);
    inline double distPtTri(const Vector3d& p, const Vector3d& a, const Vector3d& b, const Vector3d& c);
    inline void MVC(const std::vector<Vector3d>& pts, const std::vector<Vector3d>& cagePts,
                    const std::vector<int>& cageFaceList, std::vector<std::vector<double>>& w);
    inline void normaliseWeight(short mode, std::vector<double>& w);
};

inline void Distance::setNum(int _nHandle, int _nPts, int _nTet) {
    nHdl = _nHandle;
    nPts = _nPts;
    nTet = _nTet;
    distPts.resize(nHdl);
    distTet.resize(nHdl);
    closestPts.assign(nHdl, 0);
    closestTet.assign(nHdl, 0);
    for (int i = 0; i < nHdl; i++) {
        distPts[i].assign(nPts, 0.0);
        distTet[i].assign(nTet, 0.0);
    }
}

inline void Distance::computeDistPts(const std::vector<Vector3d>& pts, const std::vector<Vector3d>& hdlPts) {
    for (int i = 0; i < nHdl; i++) {
        for (int j = 0; j < nPts; j++) {
            distPts[i][j] = (pts[j] - hdlPts[i]).norm();
        }
    }
}

inline void Distance::computeDistTet(const std::vector<Vector3d>& tetCenter, const std::vector<Vector3d>& hdlPts) {
    for (int i = 0; i < nHdl; i++) {
        for (int j = 0; j < nTet; j++) {
            distTet[i][j] = (tetCenter[j] - hdlPts[i]).norm();
        }
    }
}

inline void Distance::computeCageDistPts(short cageMode, const std::vector<Vector3d>& pts,
                                         const std::vector<Vector3d>& cagePts, const std::vector<int>& cageTetList) {
    switch (cageMode) {
        case TM_FACE:
            for (int j = 0; j < nPts; j++) {
                for (int i = 0; i < nHdl; i++) {
                    distPts[i][j] = distPtTri(pts[j],
                        cagePts[cageTetList[4 * i]],
                        cagePts[cageTetList[4 * i + 1]],
                        cagePts[cageTetList[4 * i + 2]]);
                }
            }
            break;
        case TM_EDGE:
            for (int j = 0; j < nPts; j++) {
                for (int i = 0; i < nHdl; i++) {
                    distPts[i][j] = distPtLin(pts[j],
                        cagePts[cageTetList[4 * i]],
                        cagePts[cageTetList[4 * i + 1]]);
                }
            }
            break;
        case TM_VERTEX:
        case TM_VFACE:
            for (int j = 0; j < nPts; j++) {
                for (int i = 0; i < nHdl; i++) {
                    distPts[i][j] = (pts[j] - cagePts[cageTetList[4 * i]]).norm();
                }
            }
            break;
        case CM_MLS_AFF:
        case CM_MLS_SIM:
        case CM_MLS_RIGID:
            for (int j = 0; j < nPts; j++) {
                for (int i = 0; i < nHdl; i++) {
                    distPts[i][j] = (pts[j] - cagePts[i]).norm();
                }
            }
            break;
        default:
            break;
    }
}

inline void Distance::computeCageDistTet(short cageMode, const std::vector<Vector3d>& tetCenter,
                                         const std::vector<Vector3d>& cagePts, const std::vector<int>& cageTetList) {
    switch (cageMode) {
        case TM_FACE:
            for (int j = 0; j < nTet; j++) {
                for (int i = 0; i < nHdl; i++) {
                    distTet[i][j] = distPtTri(tetCenter[j],
                        cagePts[cageTetList[4 * i]],
                        cagePts[cageTetList[4 * i + 1]],
                        cagePts[cageTetList[4 * i + 2]]);
                }
            }
            break;
        case TM_EDGE:
            for (int j = 0; j < nTet; j++) {
                for (int i = 0; i < nHdl; i++) {
                    distTet[i][j] = distPtLin(tetCenter[j],
                        cagePts[cageTetList[4 * i]],
                        cagePts[cageTetList[4 * i + 1]]);
                }
            }
            break;
        case TM_VERTEX:
        case TM_VFACE:
            for (int j = 0; j < nTet; j++) {
                for (int i = 0; i < nHdl; i++) {
                    distTet[i][j] = (tetCenter[j] - cagePts[cageTetList[4 * i]]).norm();
                }
            }
            break;
        case CM_MLS_AFF:
        case CM_MLS_SIM:
        case CM_MLS_RIGID:
            for (int j = 0; j < nTet; j++) {
                for (int i = 0; i < nHdl; i++) {
                    distTet[i][j] = (tetCenter[j] - cagePts[i]).norm();
                }
            }
            break;
        default:
            break;
    }
}

inline void Distance::findClosestPts() {
    for (int i = 0; i < nHdl; i++) {
        closestPts[i] = 0;
        double min_d = HUGE_VAL;
        for (int j = 0; j < nPts; j++) {
            if (distPts[i][j] < min_d) {
                min_d = distPts[i][j];
                closestPts[i] = j;
            }
        }
    }
}

inline void Distance::findClosestTet() {
    for (int i = 0; i < nHdl; i++) {
        closestTet[i] = 0;
        double min_d = HUGE_VAL;
        for (int j = 0; j < nTet; j++) {
            if (distTet[i][j] < min_d) {
                min_d = distTet[i][j];
                closestTet[i] = j;
            }
        }
    }
}

inline double Distance::distPtLin(const Vector3d& p, const Vector3d& a, const Vector3d& b) {
    const Vector3d ab = a - b;
    const double len2 = ab.squaredNorm();
    if (len2 < 1e-24) {
        return (p - a).norm();
    }
    const double t = ab.dot(p - b) / len2;
    if (t > 1.0) {
        return (a - p).norm();
    } else if (t < 0.0) {
        return (b - p).norm();
    }
    return (t * ab - (p - b)).norm();
}

inline double Distance::distPtTri(const Vector3d& p, const Vector3d& a, const Vector3d& b, const Vector3d& c) {
    // Returns HUGE_VAL if p lies strictly in the outer half-space of triangle (a, b, c)
    const Vector3d ab = b - a;
    const Vector3d ac = c - a;
    const Vector3d n = ab.cross(ac);
    const double n_norm = n.norm();
    if (n_norm < 1e-12) {
        return (p - a).norm();
    }
    const Vector3d unit_n = n / n_norm;
    const double signed_dist = unit_n.dot(a - p);
    if (signed_dist < 0.0) {
        return HUGE_VAL;
    }
    const Vector3d ap = p - a;
    const double d00 = ab.dot(ab);
    const double d01 = ab.dot(ac);
    const double d11 = ac.dot(ac);
    const double d20 = ap.dot(ab);
    const double d21 = ap.dot(ac);
    const double denom = d00 * d11 - d01 * d01;
    double s3 = HUGE_VAL;
    if (std::abs(denom) > 1e-24) {
        const double u = (d11 * d20 - d01 * d21) / denom;
        const double v = (d00 * d21 - d01 * d20) / denom;
        if (u >= 0.0 && v >= 0.0 && (u + v) <= 1.0) {
            s3 = signed_dist;
        }
    }
    const double e0 = distPtLin(p, a, b);
    const double e1 = distPtLin(p, b, c);
    const double e2 = distPtLin(p, c, a);
    return std::min(std::min(e0, e1), std::min(e2, s3));
}

// Singularity-free 3D Mean Value Coordinates (Ju, Schaefer, Warren - SIGGRAPH 2005)
inline void Distance::MVC(const std::vector<Vector3d>& pts, const std::vector<Vector3d>& cagePts,
                          const std::vector<int>& cageFaceList, std::vector<std::vector<double>>& w) {
    const int numPts = static_cast<int>(pts.size());
    const int numCagePts = static_cast<int>(cagePts.size());
    const int numFaces = static_cast<int>(cageFaceList.size() / 3);
    w.resize(numPts);
    if (numCagePts == 0 || numFaces == 0) {
        for (int j = 0; j < numPts; j++) w[j].assign(numCagePts, 0.0);
        return;
    }

    const double eps = 1e-8;
#pragma omp parallel for
    for (int j = 0; j < numPts; j++) {
        w[j].assign(numCagePts, 0.0);
        std::vector<double> d(numCagePts);
        std::vector<Vector3d> u(numCagePts);
        int coincident = -1;
        for (int i = 0; i < numCagePts; i++) {
            Vector3d diff = cagePts[i] - pts[j];
            double dist = diff.norm();
            if (dist < eps) {
                coincident = i;
                break;
            }
            d[i] = dist;
            u[i] = diff / dist;
        }
        if (coincident >= 0) {
            w[j][coincident] = 1.0;
            continue;
        }

        std::vector<double> mu(numCagePts, 0.0);
        bool on_face = false;
        for (int f = 0; f < numFaces; f++) {
            const int idx[3] = {
                cageFaceList[3 * f],
                cageFaceList[3 * f + 1],
                cageFaceList[3 * f + 2]
            };
            const Vector3d& u0 = u[idx[0]];
            const Vector3d& u1 = u[idx[1]];
            const Vector3d& u2 = u[idx[2]];

            const double l[3] = {
                (u1 - u2).norm(),
                (u2 - u0).norm(),
                (u0 - u1).norm()
            };
            double theta[3];
            for (int k = 0; k < 3; k++) {
                theta[k] = 2.0 * std::asin(std::max(0.0, std::min(1.0, 0.5 * l[k])));
            }
            const double h = 0.5 * (theta[0] + theta[1] + theta[2]);
            if (M_PI - h < eps) {
                double wl[3];
                double wsum = 0.0;
                for (int k = 0; k < 3; k++) {
                    wl[k] = std::sin(theta[k]) * d[idx[(k + 1) % 3]] * d[idx[(k + 2) % 3]];
                    wsum += wl[k];
                }
                w[j].assign(numCagePts, 0.0);
                if (std::abs(wsum) > 1e-15) {
                    for (int k = 0; k < 3; k++) {
                        w[j][idx[k]] = wl[k] / wsum;
                    }
                }
                on_face = true;
                break;
            }

            const double sin_h = std::sin(h);
            const double sin_t[3] = { std::sin(theta[0]), std::sin(theta[1]), std::sin(theta[2]) };
            double c[3];
            double s[3];
            const double det = u0.cross(u1).dot(u2);
            const double det_sign = (det >= 0.0) ? 1.0 : -1.0;
            bool skip = false;
            for (int k = 0; k < 3; k++) {
                const double denom = sin_t[(k + 1) % 3] * sin_t[(k + 2) % 3];
                if (std::abs(denom) < 1e-15) {
                    skip = true;
                    break;
                }
                c[k] = (2.0 * sin_h * std::sin(h - theta[k])) / denom - 1.0;
                const double s_sq = 1.0 - c[k] * c[k];
                if (s_sq <= 1e-16) {
                    skip = true;
                    break;
                }
                s[k] = det_sign * std::sqrt(s_sq);
            }
            if (skip) continue;

            for (int k = 0; k < 3; k++) {
                const int k1 = (k + 1) % 3;
                const int k2 = (k + 2) % 3;
                const double denom = d[idx[k]] * sin_t[k1] * s[k2];
                if (std::abs(denom) > 1e-15) {
                    mu[idx[k]] += (theta[k] - c[k1] * theta[k2] - c[k2] * theta[k1]) / denom;
                }
            }
        }

        if (!on_face) {
            double smu = 0.0;
            for (int i = 0; i < numCagePts; i++) {
                smu += mu[i];
            }
            if (std::abs(smu) > 1e-15) {
                for (int i = 0; i < numCagePts; i++) {
                    w[j][i] = mu[i] / smu;
                }
            }
        }
    }
}

inline void Distance::normaliseWeight(short mode, std::vector<double>& w) {
    if (w.empty()) return;
    if (mode == NM_NONE || mode == NM_LINEAR) {
        double sum = std::accumulate(w.begin(), w.end(), 0.0);
        if ((sum > 1.0 || mode == NM_LINEAR) && std::abs(sum) > 1e-15) {
            for (size_t i = 0; i < w.size(); i++) {
                w[i] /= sum;
            }
        }
    } else if (mode == NM_SOFTMAX) {
        double max_w = *std::max_element(w.begin(), w.end());
        double sum = 0.0;
        for (size_t i = 0; i < w.size(); i++) {
            w[i] = std::exp(w[i] - max_w);
            sum += w[i];
        }
        if (sum > 1e-15) {
            for (size_t i = 0; i < w.size(); i++) {
                w[i] /= sum;
            }
        }
    }
}
