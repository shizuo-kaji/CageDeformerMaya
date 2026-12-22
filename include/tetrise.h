/**
 * @file tetrise.h
 * @brief Surface mesh tetrahedralization (tet-rise) helpers
 * @section LICENSE The MIT License
 * @section requirements: Eigen library
 * @version 0.20
 * @date 2026
 * @author Shizuo KAJI
 */

#pragma once

#include <Eigen/Dense>
#include <Eigen/StdVector>
#include <Eigen/Geometry>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <map>
#include <vector>

#include "deformerConst.h"

using namespace Eigen;

// class for a pair of numerics
template<class T>
class couple {
public:
    T left, right;
    couple() : left(), right() {}
    couple(T l, T r) : left(l), right(r) {}
    bool operator==(const couple<T>& pa) const {
        return (left == pa.left && right == pa.right);
    }
    bool operator<(const couple<T>& pa) const {
        return (left < pa.left || (left == pa.left && right < pa.right));
    }
};

// edge data
class edge {
public:
    std::vector<int> vertices;
    std::vector<int> faces;
    edge() : vertices(2, 0), faces(2, 0) {}
    edge(int s, int t, int f, int g) : vertices(2), faces(2) {
        vertices[0] = s;
        vertices[1] = t;
        faces[0] = f;
        faces[1] = g;
    }
    edge(const edge& e) : vertices(e.vertices), faces(e.faces) {}
    edge& operator=(const edge& e) {
        if (this != &e) {
            vertices = e.vertices;
            faces = e.faces;
        }
        return *this;
    }
};

// vertex data
class vertex {
public:
    int index;
    std::vector<int> connectedTriangles;
    vertex() : index(0), connectedTriangles() {}
    vertex(int idx, const std::vector<int>& list) : index(idx), connectedTriangles(list) {}
    vertex(const vertex& v) : index(v.index), connectedTriangles(v.connectedTriangles) {}
    vertex& operator=(const vertex& v) {
        if (this != &v) {
            index = v.index;
            connectedTriangles = v.connectedTriangles;
        }
        return *this;
    }
};

namespace Tetrise {
    inline Matrix4d mat(const Vector3d& p0, const Vector3d& p1, const Vector3d& p2, const Vector3d& c) {
        Matrix4d m;
        m << p0[0], p0[1], p0[2], 1.0,
             p1[0], p1[1], p1[2], 1.0,
             p2[0], p2[1], p2[2], 1.0,
             c[0],  c[1],  c[2],  1.0;
        return m;
    }

    inline Vector3d safeNormalized(const Vector3d& v) {
        const double n = v.norm();
        if (n < 1e-15 || !std::isfinite(n)) {
            return Vector3d(0.0, 0.0, 1.0);
        }
        return v / n;
    }

    inline int makeEdgeList(const std::vector<int>& faceList, std::vector<edge>& edgeList) {
        edgeList.clear();
        edgeList.reserve(faceList.size());
        std::map<couple<int>, int> edges;
        const size_t numFaces = faceList.size() / 3;
        for (size_t i = 0; i < numFaces; i++) {
            for (int j = 0; j < 3; j++) {
                int s = faceList[3 * i + j];
                int t = faceList[3 * i + ((j + 1) % 3)];
                if (s > t) std::swap(s, t);
                couple<int> pa(s, t);
                auto it = edges.find(pa);
                if (it == edges.end()) {
                    edges[pa] = static_cast<int>(i);
                } else {
                    edgeList.push_back(edge(s, t, it->second, static_cast<int>(i)));
                }
            }
        }
        return static_cast<int>(edgeList.size());
    }

    inline int makeTetList(short tetMode, int numPts, const std::vector<int>& faceList,
                           const std::vector<edge>& edgeList, const std::vector<vertex>& vertexList,
                           std::vector<int>& tetList) {
        tetList.clear();
        int dim = 0;
        if (tetMode == TM_FACE) {
            int numTet = static_cast<int>(faceList.size() / 3);
            dim = numTet + numPts;
            tetList.resize(4 * numTet);
            for (int i = 0; i < numTet; i++) {
                tetList[4 * i]     = faceList[3 * i];
                tetList[4 * i + 1] = faceList[3 * i + 1];
                tetList[4 * i + 2] = faceList[3 * i + 2];
                tetList[4 * i + 3] = i + numPts;
            }
        } else if (tetMode == TM_EDGE) {
            int numEdges = static_cast<int>(edgeList.size());
            int numTet = 2 * numEdges;
            dim = numPts + numEdges;
            tetList.resize(4 * numTet);
            for (int i = 0; i < numEdges; i++) {
                for (int j = 0; j < 2; j++) {
                    int f = edgeList[i].faces[j];
                    int k = 0;
                    while (k < 2 && (faceList[3 * f + k] == edgeList[i].vertices[0] ||
                                     faceList[3 * f + k] == edgeList[i].vertices[1])) {
                        k++;
                    }
                    tetList[8 * i + 4 * j]     = faceList[3 * f + ((k + 1) % 3)];
                    tetList[8 * i + 4 * j + 1] = faceList[3 * f + ((k + 2) % 3)];
                    tetList[8 * i + 4 * j + 2] = faceList[3 * f + k];
                    tetList[8 * i + 4 * j + 3] = i + numPts;
                }
            }
        } else if (tetMode == TM_VERTEX) {
            tetList.reserve(faceList.size());
            dim = numPts + static_cast<int>(vertexList.size());
            for (size_t i = 0; i < vertexList.size(); i++) {
                const size_t nTri = vertexList[i].connectedTriangles.size() / 2;
                for (size_t j = 0; j < nTri; j++) {
                    tetList.push_back(vertexList[i].index);
                    tetList.push_back(vertexList[i].connectedTriangles[2 * j]);
                    tetList.push_back(vertexList[i].connectedTriangles[2 * j + 1]);
                    tetList.push_back(numPts + static_cast<int>(i));
                }
            }
        } else if (tetMode == TM_VFACE) {
            tetList.reserve(faceList.size());
            int cur = 0;
            for (size_t i = 0; i < vertexList.size(); i++) {
                const size_t nTri = vertexList[i].connectedTriangles.size() / 2;
                for (size_t j = 0; j < nTri; j++) {
                    tetList.push_back(vertexList[i].index);
                    tetList.push_back(vertexList[i].connectedTriangles[2 * j]);
                    tetList.push_back(vertexList[i].connectedTriangles[2 * j + 1]);
                    tetList.push_back(numPts + cur);
                    cur++;
                }
            }
            dim = numPts + static_cast<int>(tetList.size() / 4);
        }
        return dim;
    }

    inline void makeTetWeightList(short tetMode, const std::vector<int>& tetList,
                                  const std::vector<int>& /*faceList*/, const std::vector<edge>& edgeList,
                                  const std::vector<vertex>& /*vertexList*/, const VectorXd& ptsWeight,
                                  std::vector<double>& tetWeight) {
        int numTet = static_cast<int>(tetList.size() / 4);
        tetWeight.resize(numTet);
        if (tetMode == TM_FACE) {
            for (int i = 0; i < numTet; i++) {
                tetWeight[i] = (ptsWeight[tetList[4 * i]] + ptsWeight[tetList[4 * i + 1]] +
                                ptsWeight[tetList[4 * i + 2]]) / 3.0;
            }
        } else if (tetMode == TM_EDGE) {
            for (size_t i = 0; i < edgeList.size(); i++) {
                double w = 0.5 * (ptsWeight[edgeList[i].vertices[0]] + ptsWeight[edgeList[i].vertices[1]]);
                tetWeight[2 * i] = w;
                tetWeight[2 * i + 1] = w;
            }
        } else if (tetMode == TM_VERTEX || tetMode == TM_VFACE) {
            for (int i = 0; i < numTet; i++) {
                tetWeight[i] = ptsWeight[tetList[4 * i]];
            }
        }
    }

    inline void makePtsWeightList(short tetMode, int numPts, const std::vector<int>& tetList,
                                  const std::vector<int>& /*faceList*/, const std::vector<edge>& edgeList,
                                  const std::vector<vertex>& /*vertexList*/, const std::vector<double>& tetWeight,
                                  std::vector<double>& ptsWeight) {
        int numTet = static_cast<int>(tetList.size() / 4);
        ptsWeight.assign(numPts, 0.0);
        std::vector<int> ptsCount(numPts, 0);
        if (tetMode == TM_FACE) {
            for (int i = 0; i < numTet; i++) {
                for (int j = 0; j < 3; j++) {
                    int idx = tetList[4 * i + j];
                    if (idx >= 0 && idx < numPts) {
                        ptsCount[idx]++;
                        ptsWeight[idx] += tetWeight[i];
                    }
                }
            }
        } else if (tetMode == TM_EDGE) {
            for (size_t i = 0; i < edgeList.size(); i++) {
                double w = tetWeight[2 * i] + tetWeight[2 * i + 1];
                int v0 = edgeList[i].vertices[0];
                int v1 = edgeList[i].vertices[1];
                if (v0 >= 0 && v0 < numPts) { ptsWeight[v0] += w; ptsCount[v0]++; }
                if (v1 >= 0 && v1 < numPts) { ptsWeight[v1] += w; ptsCount[v1]++; }
            }
        } else if (tetMode == TM_VERTEX || tetMode == TM_VFACE) {
            for (int i = 0; i < numTet; i++) {
                int idx = tetList[4 * i];
                if (idx >= 0 && idx < numPts) {
                    ptsWeight[idx] += tetWeight[i];
                    ptsCount[idx]++;
                }
            }
        }
        for (int i = 0; i < numPts; i++) {
            if (ptsCount[i] > 0) {
                ptsWeight[i] /= static_cast<double>(ptsCount[i]);
            }
        }
    }

    inline void makeTetMatrix(short tetMode, const std::vector<Vector3d>& pts, const std::vector<int>& tetList,
                              const std::vector<int>& /*faceList*/, const std::vector<edge>& edgeList,
                              const std::vector<vertex>& vertexList, std::vector<Matrix4d>& P,
                              std::vector<double>& tetWeight, bool normalise = false) {
        Vector3d u, v, q, c;
        int numTet = static_cast<int>(tetList.size() / 4);
        P.clear();
        P.reserve(numTet);
        tetWeight.clear();
        tetWeight.reserve(numTet);
        if (tetMode == TM_FACE) {
            for (int i = 0; i < numTet; i++) {
                const Vector3d& p0 = pts[tetList[4 * i]];
                const Vector3d& p1 = pts[tetList[4 * i + 1]];
                const Vector3d& p2 = pts[tetList[4 * i + 2]];
                q = (p1 - p0).cross(p2 - p0);
                double qn = q.norm();
                tetWeight.push_back(qn * 0.5);
                if (qn < 1e-15) {
                    c = (p0 + p1 + p2) / 3.0 + Vector3d(0.0, 0.0, 1e-6);
                } else if (normalise) {
                    c = (p0 + p1 + p2) / 3.0 + q / qn;
                } else {
                    c = (p0 + p1 + p2) / 3.0 + q / std::sqrt(qn);
                }
                P.push_back(mat(p0, p1, p2, c));
            }
        } else if (tetMode == TM_EDGE) {
            for (size_t i = 0; i < edgeList.size(); i++) {
                c = Vector3d::Zero();
                for (int j = 0; j < 2; j++) {
                    const Vector3d& p0 = pts[tetList[8 * i + 4 * j]];
                    const Vector3d& p1 = pts[tetList[8 * i + 4 * j + 1]];
                    const Vector3d& p2 = pts[tetList[8 * i + 4 * j + 2]];
                    q = (p1 - p0).cross(p2 - p0);
                    if (q.norm() > 1e-15) {
                        c += q.normalized();
                    }
                }
                u = pts[edgeList[i].vertices[0]];
                v = pts[edgeList[i].vertices[1]];
                Vector3d cn = safeNormalized(c);
                if (normalise) {
                    c = 0.5 * (u + v) + cn;
                } else {
                    c = 0.5 * (u + v) + (u - v).norm() * cn;
                }
                for (int j = 0; j < 2; j++) {
                    const Vector3d& p0 = pts[tetList[8 * i + 4 * j]];
                    const Vector3d& p1 = pts[tetList[8 * i + 4 * j + 1]];
                    const Vector3d& p2 = pts[tetList[8 * i + 4 * j + 2]];
                    P.push_back(mat(p0, p1, p2, c));
                    tetWeight.push_back((p0 - p1).norm());
                }
            }
        } else if (tetMode == TM_VERTEX) {
            for (size_t i = 0; i < vertexList.size(); i++) {
                c = Vector3d::Zero();
                const Vector3d& p0 = pts[vertexList[i].index];
                double area = 0.0;
                const size_t nTri = vertexList[i].connectedTriangles.size() / 2;
                for (size_t j = 0; j < nTri; j++) {
                    const Vector3d& p1 = pts[vertexList[i].connectedTriangles[2 * j]];
                    const Vector3d& p2 = pts[vertexList[i].connectedTriangles[2 * j + 1]];
                    q = (p1 - p0).cross(p2 - p0);
                    double qn = q.norm();
                    tetWeight.push_back(qn * 0.5);
                    area += qn * 0.5;
                    if (qn > 1e-15) {
                        c += q / qn;
                    }
                }
                Vector3d cn = safeNormalized(c);
                if (normalise) {
                    c = p0 + cn;
                } else {
                    c = p0 + std::sqrt(std::max(area, 1e-12)) * cn;
                }
                for (size_t j = 0; j < nTri; j++) {
                    const Vector3d& p1 = pts[vertexList[i].connectedTriangles[2 * j]];
                    const Vector3d& p2 = pts[vertexList[i].connectedTriangles[2 * j + 1]];
                    P.push_back(mat(p0, p1, p2, c));
                }
            }
        } else if (tetMode == TM_VFACE) {
            for (int i = 0; i < numTet; i++) {
                const Vector3d& p0 = pts[tetList[4 * i]];
                const Vector3d& p1 = pts[tetList[4 * i + 1]];
                const Vector3d& p2 = pts[tetList[4 * i + 2]];
                double un = (p1 - p0).norm();
                double vn = (p2 - p0).norm();
                if (un > 1e-15 && vn > 1e-15) {
                    u = (p1 - p0) / un;
                    v = (p2 - p0) / vn;
                    q = u.cross(v);
                } else {
                    q = Vector3d::Zero();
                }
                double qn = q.norm();
                if (qn < 1e-15) {
                    c = p0 + Vector3d(0.0, 0.0, 1e-6);
                } else if (normalise) {
                    c = p0 + q / qn;
                } else {
                    c = p0 + q;
                }
                tetWeight.push_back(qn * 0.5);
                P.push_back(mat(p0, p1, p2, c));
            }
        }
    }

    inline void makeAdjacencyList(short tetMode, const std::vector<int>& tetList,
                                  const std::vector<edge>& edgeList, const std::vector<vertex>& vertexList,
                                  std::vector<std::vector<int>>& adjacencyList) {
        adjacencyList.resize(tetList.size() / 4);
        for (size_t i = 0; i < adjacencyList.size(); i++) {
            adjacencyList[i].clear();
        }
        if (tetMode == TM_FACE) {
            for (size_t i = 0; i < edgeList.size(); i++) {
                adjacencyList[edgeList[i].faces[0]].push_back(edgeList[i].faces[1]);
                adjacencyList[edgeList[i].faces[1]].push_back(edgeList[i].faces[0]);
            }
        } else if (tetMode == TM_EDGE) {
            size_t maxFace = 0;
            for (size_t i = 0; i < edgeList.size(); i++) {
                maxFace = std::max(maxFace, static_cast<size_t>(std::max(edgeList[i].faces[0], edgeList[i].faces[1])));
            }
            std::vector<std::vector<int>> faceShareList(maxFace + 1);
            for (size_t i = 0; i < edgeList.size(); i++) {
                const int e0 = static_cast<int>(2 * i);
                const int e1 = static_cast<int>(2 * i + 1);
                const int f0 = edgeList[i].faces[0];
                const int f1 = edgeList[i].faces[1];
                adjacencyList[e0].push_back(e1);
                adjacencyList[e1].push_back(e0);
                for (size_t j = 0; j < faceShareList[f0].size(); j++) {
                    adjacencyList[e0].push_back(faceShareList[f0][j]);
                    adjacencyList[faceShareList[f0][j]].push_back(e0);
                }
                for (size_t j = 0; j < faceShareList[f1].size(); j++) {
                    adjacencyList[e1].push_back(faceShareList[f1][j]);
                    adjacencyList[faceShareList[f1][j]].push_back(e1);
                }
                faceShareList[f0].push_back(e0);
                faceShareList[f1].push_back(e1);
            }
        } else if (tetMode == TM_VERTEX || tetMode == TM_VFACE) {
            std::map<couple<int>, int> edges;
            int cur = 0;
            for (size_t i = 0; i < vertexList.size(); i++) {
                const size_t nTri = vertexList[i].connectedTriangles.size() / 2;
                std::vector<int> adj(nTri);
                for (size_t j = 0; j < nTri; j++) {
                    adj[j] = cur + static_cast<int>(j);
                }
                for (size_t j = 0; j < nTri; j++) {
                    adjacencyList[cur].insert(adjacencyList[cur].end(), adj.begin(), adj.end());
                    int s = vertexList[i].connectedTriangles[2 * j];
                    int t = vertexList[i].connectedTriangles[2 * j + 1];
                    couple<int> pa1(vertexList[i].index, s), pa2(t, vertexList[i].index);
                    if (edges.find(pa1) == edges.end()) {
                        edges[pa1] = cur;
                    } else {
                        adjacencyList[cur].push_back(edges[pa1]);
                        adjacencyList[edges[pa1]].push_back(cur);
                    }
                    if (edges.find(pa2) == edges.end()) {
                        edges[pa2] = cur;
                    } else {
                        adjacencyList[cur].push_back(edges[pa2]);
                        adjacencyList[edges[pa2]].push_back(cur);
                    }
                    cur++;
                }
            }
        }
    }

    inline int removeDegenerate(short tetMode, int numPts,
                                std::vector<int>& tetList, std::vector<int>& faceList,
                                std::vector<edge>& edgeList, std::vector<vertex>& vertexList,
                                const std::vector<Matrix4d>& P) {
        if (tetMode == TM_FACE) {
            std::vector<int> goodList;
            std::vector<int> oldFaceList = faceList;
            int numTet = static_cast<int>(tetList.size() / 4);
            for (int i = 0; i < numTet; i++) {
                if (std::abs(P[i].determinant()) > 1e-12) {
                    goodList.push_back(i);
                }
            }
            int numFaces = static_cast<int>(goodList.size());
            faceList.resize(3 * numFaces);
            for (int i = 0; i < numFaces; i++) {
                faceList[3 * i]     = oldFaceList[3 * goodList[i]];
                faceList[3 * i + 1] = oldFaceList[3 * goodList[i] + 1];
                faceList[3 * i + 2] = oldFaceList[3 * goodList[i] + 2];
            }
            makeEdgeList(faceList, edgeList);
        } else if (tetMode == TM_EDGE) {
            std::vector<edge> oldEdgeList = edgeList;
            std::vector<int> goodList;
            size_t numEdges = edgeList.size();
            for (size_t i = 0; i < numEdges; i++) {
                if (std::abs(P[2 * i].determinant()) > 1e-12 &&
                    std::abs(P[2 * i + 1].determinant()) > 1e-12) {
                    goodList.push_back(static_cast<int>(i));
                }
            }
            edgeList.resize(goodList.size());
            for (size_t i = 0; i < goodList.size(); i++) {
                edgeList[i] = oldEdgeList[goodList[i]];
            }
        } else if (tetMode == TM_VERTEX || tetMode == TM_VFACE) {
            std::vector<vertex> oldVertexList = vertexList;
            std::vector<int> goodList;
            int cur = 0;
            for (size_t i = 0; i < vertexList.size(); i++) {
                bool isGood = true;
                const size_t nTri = vertexList[i].connectedTriangles.size() / 2;
                for (size_t j = 0; j < nTri; j++) {
                    isGood = isGood && (std::abs(P[cur].determinant()) > 1e-12);
                    cur++;
                }
                if (isGood && nTri > 0) goodList.push_back(static_cast<int>(i));
            }
            vertexList.resize(goodList.size());
            for (size_t i = 0; i < goodList.size(); i++) {
                vertexList[i] = oldVertexList[goodList[i]];
            }
        }
        return makeTetList(tetMode, numPts, faceList, edgeList, vertexList, tetList);
    }

    inline void makeTetCenterList(short tetMode, const std::vector<Vector3d>& pts,
                                  const std::vector<int>& tetList,
                                  std::vector<Vector3d>& tetCenter) {
        int numTet = static_cast<int>(tetList.size() / 4);
        tetCenter.resize(numTet);
        if (tetMode == TM_FACE) {
            for (int i = 0; i < numTet; i++) {
                tetCenter[i] = (pts[tetList[4 * i]] + pts[tetList[4 * i + 1]] + pts[tetList[4 * i + 2]]) / 3.0;
            }
        } else if (tetMode == TM_EDGE) {
            for (int i = 0; i < numTet; i++) {
                tetCenter[i] = 0.5 * (pts[tetList[4 * i]] + pts[tetList[4 * i + 1]]);
            }
        } else if (tetMode == TM_VERTEX || tetMode == TM_VFACE) {
            for (int i = 0; i < numTet; i++) {
                tetCenter[i] = pts[tetList[4 * i]];
            }
        }
    }
}
