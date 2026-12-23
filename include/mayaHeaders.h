/**
 * @file mayaHeaders.h
 * @brief Clean cross-version Autodesk Maya API header include (Maya 2014 - 2027)
 */
#pragma once

#include <maya/MTypes.h>
#include <maya/MStatus.h>
#include <maya/MTypeId.h>
#include <maya/MString.h>
#include <maya/MGlobal.h>
#include <maya/MDataBlock.h>
#include <maya/MDataHandle.h>
#include <maya/MArrayDataHandle.h>
#include <maya/MArrayDataBuilder.h>
#include <maya/MPlug.h>
#include <maya/MPlugArray.h>
#include <maya/MDagModifier.h>
#include <maya/MDGModifier.h>
#include <maya/MMatrix.h>
#include <maya/MPoint.h>
#include <maya/MPointArray.h>
#include <maya/MVector.h>
#include <maya/MFloatArray.h>
#include <maya/MDoubleArray.h>
#include <maya/MIntArray.h>
#include <maya/MColor.h>
#include <maya/MColorArray.h>
#include <maya/MItGeometry.h>
#include <maya/MItMeshPolygon.h>
#include <maya/MFnPlugin.h>
#include <maya/MFnMesh.h>
#include <maya/MFnMeshData.h>
#include <maya/MFnPointArrayData.h>
#include <maya/MFnAttribute.h>
#include <maya/MFnNumericAttribute.h>
#include <maya/MFnEnumAttribute.h>
#include <maya/MFnTypedAttribute.h>
#include <maya/MFnMatrixAttribute.h>
#include <maya/MRampAttribute.h>
#include <maya/MPxNode.h>
#include <maya/MPxDeformerNode.h>
#include <maya/MThreadUtils.h>

#ifdef _OPENMP
#include <omp.h>
#endif

/**
 * @brief Respect Maya's thread count setting without calling deprecated
 *        MThreadUtils::syncNumOpenMPThreads() (deprecated in Maya 2022+).
 */
inline void syncMayaOpenMPThreads() {
#ifdef _OPENMP
    const int numThreads = MThreadUtils::getNumThreads();
    if (numThreads > 0) {
        omp_set_num_threads(numThreads);
    }
#endif
}
