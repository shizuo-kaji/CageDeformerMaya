/**
 * @file MeshMaya.h
 * @brief Mesh and attribute manipulation functions for Autodesk Maya
 * @section LICENSE The MIT License
 * @section requirements: Eigen library, Maya SDK
 * @version 0.20
 * @date 2026
 * @author Shizuo KAJI
 */

#pragma once

#include <algorithm>
#include <set>
#include <vector>

#include "tetrise.h"

using namespace Tetrise;

inline Matrix4d mmatrixToEigen(const MMatrix& mat) {
    Matrix4d m;
    m << mat(0, 0), mat(0, 1), mat(0, 2), mat(0, 3),
         mat(1, 0), mat(1, 1), mat(1, 2), mat(1, 3),
         mat(2, 0), mat(2, 1), mat(2, 2), mat(2, 3),
         mat(3, 0), mat(3, 1), mat(3, 2), mat(3, 3);
    return m;
}

inline void getLogicalIndices(MArrayDataHandle& handle, std::vector<unsigned int>& indices) {
    indices.clear();
    const unsigned int count = handle.elementCount();
    indices.reserve(count);
    for (unsigned int i = 0; i < count; i++) {
        if (handle.jumpToArrayElement(i) == MS::kSuccess) {
            indices.push_back(handle.elementIndex());
        }
    }
}

inline double readDoubleElementOrDefault(MArrayDataHandle& handle, unsigned int logicalIdx, double defaultVal = 1.0) {
    if (handle.jumpToElement(logicalIdx) == MS::kSuccess) {
        return handle.inputValue().asDouble();
    }
    return defaultVal;
}

inline Matrix4d readMatrixElementOrIdentity(MArrayDataHandle& handle, unsigned int logicalIdx) {
    if (handle.jumpToElement(logicalIdx) == MS::kSuccess) {
        return mmatrixToEigen(handle.inputValue().asMatrix());
    }
    return Matrix4d::Identity();
}

inline Vector3d readVectorElementOrDefault(MArrayDataHandle& handle, unsigned int logicalIdx, const Vector3d& fallback) {
    if (handle.jumpToElement(logicalIdx) == MS::kSuccess) {
        const MVector v = handle.inputValue().asVector();
        return Vector3d(v.x, v.y, v.z);
    }
    return fallback;
}

// make face list
inline void makeFaceList(const MObject& mesh, std::vector<int>& faceList, std::vector<int>& faceCount,
                         bool isSymmetric = false) {
    faceList.clear();
    faceCount.clear();
    if (mesh.isNull()) return;
    if (isSymmetric) {
        MStatus status;
        MItMeshPolygon iter(const_cast<MObject&>(mesh), &status);
        if (!status) return;
        MIntArray faceVertices;
        for (; !iter.isDone(); iter.next()) {
            iter.getVertices(faceVertices);
            int count = static_cast<int>(faceVertices.length());
            if (count == 3) {
                faceCount.push_back(1);
                faceList.push_back(faceVertices[0]);
                faceList.push_back(faceVertices[1]);
                faceList.push_back(faceVertices[2]);
            } else if (count > 3) {
                for (int j = 0; j < count; j++) {
                    faceCount.push_back(count);
                    faceList.push_back(faceVertices[j]);
                    faceList.push_back(faceVertices[(j + 1) % count]);
                    faceList.push_back(faceVertices[(j + 2) % count]);
                }
            }
        }
    } else {
        MStatus status;
        MFnMesh fnMesh(mesh, &status);
        if (!status) return;
        MIntArray count, triangles;
        fnMesh.getTriangles(count, triangles);
        faceCount.resize(triangles.length() / 3, 1);
        faceList.resize(triangles.length());
        for (unsigned int i = 0; i < triangles.length(); i++) {
            faceList[i] = triangles[i];
        }
    }
}

// vertex list
inline void makeVertexList(const MObject& mesh, std::vector<vertex>& vertexList) {
    vertexList.clear();
    if (mesh.isNull()) return;
    MStatus status;
    MFnMesh fnMesh(mesh, &status);
    if (!status) return;
    int numPts = fnMesh.numVertices();
    MItMeshPolygon iter(const_cast<MObject&>(mesh), &status);
    if (!status) return;
    MIntArray faceVertices;
    vertexList.resize(numPts);
    for (int i = 0; i < numPts; i++) {
        vertexList[i].index = i;
        vertexList[i].connectedTriangles.clear();
    }
    for (; !iter.isDone(); iter.next()) {
        iter.getVertices(faceVertices);
        int count = static_cast<int>(faceVertices.length());
        for (int j = 0; j < count; j++) {
            vertexList[faceVertices[j]].connectedTriangles.push_back(faceVertices[(j + 1) % count]);
            vertexList[faceVertices[j]].connectedTriangles.push_back(faceVertices[(j + count - 1) % count]);
        }
    }
}

// get face list (returns total number of pts including ghost ones, or -1 on error)
inline int makeFaceTet(MDataBlock& data, MObject& input, MObject& inputGeom, unsigned int mIndex,
                       const std::vector<Vector3d>& pts,
                       std::vector<int>& tetList, std::vector<Matrix4d>& tetMatrix, std::vector<double>& tetWeight) {
    int numPts = static_cast<int>(pts.size());
    MStatus status;
    MArrayDataHandle hInput = data.outputArrayValue(input, &status);
    if (!status) return -1;
    status = hInput.jumpToElement(mIndex);
    if (!status) return -1;
    MObject oInputGeom = hInput.outputValue().child(inputGeom).asMesh();
    if (oInputGeom.isNull()) return -1;
    MFnMesh inputMesh(oInputGeom, &status);
    if (!status) return -1;
    if (inputMesh.numVertices() != numPts) {
        MGlobal::displayWarning("Partial deformer membership is not supported; apply deformer to the entire mesh.");
        return -1;
    }
    MIntArray count, triangles;
    inputMesh.getTriangles(count, triangles);
    std::vector<int> faceList(triangles.length());
    for (unsigned int i = 0; i < triangles.length(); i++) {
        faceList[i] = triangles[i];
    }
    std::vector<vertex> vList;
    std::vector<edge> eList;
    makeTetList(TM_FACE, numPts, faceList, eList, vList, tetList);
    makeTetMatrix(TM_FACE, pts, tetList, faceList, eList, vList, tetMatrix, tetWeight);
    return numPts + static_cast<int>(tetList.size() / 4);
}

// get mesh data (returns total number of pts including ghost ones, or -1 on error)
inline int getMeshData(MDataBlock& data, MObject& input, MObject& inputGeom, unsigned int mIndex,
                       short tetMode, const std::vector<Vector3d>& pts, std::vector<int>& tetList,
                       std::vector<int>& faceList, std::vector<edge>& edgeList,
                       std::vector<vertex>& vertexList, std::vector<Matrix4d>& tetMat, std::vector<double>& tetWeight) {
    int numPts = static_cast<int>(pts.size());
    MStatus status;
    MArrayDataHandle hInput = data.outputArrayValue(input, &status);
    if (!status) return -1;
    status = hInput.jumpToElement(mIndex);
    if (!status) return -1;
    MObject oInputGeom = hInput.outputValue().child(inputGeom).asMesh();
    if (oInputGeom.isNull()) return -1;
    MFnMesh inputMesh(oInputGeom, &status);
    if (!status) return -1;
    if (inputMesh.numVertices() != numPts) {
        MGlobal::displayWarning("Partial deformer membership is not supported; apply deformer to the entire mesh.");
        return -1;
    }
    std::vector<int> faceCount;
    makeFaceList(oInputGeom, faceList, faceCount, false);
    makeVertexList(oInputGeom, vertexList);
    makeEdgeList(faceList, edgeList);
    int dim = makeTetList(tetMode, numPts, faceList, edgeList, vertexList, tetList);
    makeTetMatrix(tetMode, pts, tetList, faceList, edgeList, vertexList, tetMat, tetWeight);
    return dim;
}

// visualise vertex assigned values safely (clamped HSV saturation in [0, 1])
inline void visualise(MDataBlock& data, MObject& outputGeom, const std::vector<double>& ptsColour, unsigned int mIndex = 0) {
    MStatus status;
    MArrayDataHandle outputArray = data.outputArrayValue(outputGeom, &status);
    if (!status || outputArray.elementCount() == 0) return;
    if (outputArray.jumpToElement(mIndex) != MS::kSuccess) {
        if (outputArray.jumpToArrayElement(0) != MS::kSuccess) return;
    }
    MDataHandle hOutput = outputArray.inputValue(&status);
    if (!status) return;
    MObject outObj = hOutput.data();
    if (outObj.isNull()) return;
    MFnMesh outMesh(outObj, &status);
    if (!status) return;
    MColorArray Colours;
    MIntArray Index;
    const int n = std::min(static_cast<int>(ptsColour.size()), outMesh.numVertices());
    Colours.setLength(n);
    Index.setLength(n);
    for (int i = 0; i < n; i++) {
        double v = std::isfinite(ptsColour[i]) ? ptsColour[i] : 0.0;
        float s = static_cast<float>(std::max(0.0, std::min(1.0, v)));
        Colours[i] = MColor(MColor::kHSV, 0.0f, s, 1.0f);
        Index[i] = i;
    }
    outMesh.setVertexColors(Colours, Index);
}

// read array of matrix attributes and convert them to Eigen matrices
inline void readMatrixArray(MArrayDataHandle& handle, std::vector<Matrix4d>& m) {
    const unsigned int numPrb = handle.elementCount();
    m.resize(numPrb);
    for (unsigned int i = 0; i < numPrb; i++) {
        handle.jumpToArrayElement(i);
        m[i] = mmatrixToEigen(handle.inputValue().asMatrix());
    }
}

// read array of vector attributes into Eigen vectors
inline void readVectorArray(MArrayDataHandle& handle, std::vector<Vector3d>& V) {
    const unsigned int num = handle.elementCount();
    V.resize(num);
    for (unsigned int i = 0; i < num; i++) {
        handle.jumpToArrayElement(i);
        MVector v = handle.inputValue().asVector();
        V[i] << v.x, v.y, v.z;
    }
}

inline void outputAttr(MDataBlock& data, MObject& attribute, const std::vector<double>& values) {
    MStatus status;
    MArrayDataBuilder builder(attribute, static_cast<unsigned int>(values.size()), &status);
    if (!status) return;
    for (unsigned int i = 0; i < values.size(); i++) {
        MDataHandle outHandle = builder.addElement(i, &status);
        if (status) {
            outHandle.set(values[i]);
        }
    }
    MArrayDataHandle outputArray = data.outputArrayValue(attribute, &status);
    if (status) {
        outputArray.set(builder);
        outputArray.setAllClean();
    }
}

inline void deleteAttr(MDataBlock& data, MObject& attribute, const std::set<unsigned int>& indices) {
    if (indices.empty()) return;
    MStatus status;
    MArrayDataHandle outputArray = data.outputArrayValue(attribute, &status);
    if (!status) return;
    MArrayDataBuilder builder = outputArray.builder(&status);
    if (!status) return;
    for (unsigned int idx : indices) {
        builder.removeElement(idx);
    }
    outputArray.set(builder);
}
