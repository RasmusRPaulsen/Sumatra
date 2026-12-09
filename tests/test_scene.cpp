// Tests of the scene (C3DScene) without a window: load a mesh, run operations
// on it and check the results. Run with ctest (see tests/CMakeLists.txt).
//
// Each check prints PASS/FAIL; the program returns the number of failures.

#include "3DScene.h"
#include "SumatraSettings.h"

#include <vtkCellArray.h>
#include <vtkNew.h>
#include <vtkPointData.h>
#include <vtkPolyData.h>
#include <vtkSphereSource.h>
#include <vtkXMLPolyDataWriter.h>

#include <cstdio>
#include <iostream>
#include <string>
#include <vector>

namespace
{
int failures = 0;

void check(bool condition, const std::string& what)
{
    std::cout << (condition ? "PASS  " : "FAIL  ") << what << std::endl;
    if (!condition)
        ++failures;
}

vtkIdType polygons(C3DScene& scene, unsigned int id)
{
    vtkPolyData* pd = scene.GetPolyData(id);
    return pd ? pd->GetNumberOfPolys() : -1;
}

std::string writeTestSphere(const std::string& dir)
{
    vtkNew<vtkSphereSource> sphere;
    sphere->SetThetaResolution(32);
    sphere->SetPhiResolution(32);
    sphere->Update();

    const std::string fileName = dir + "/test_sphere.vtp";
    vtkNew<vtkXMLPolyDataWriter> writer;
    writer->SetInputData(sphere->GetOutput());
    writer->SetFileName(fileName.c_str());
    writer->Write();
    return fileName;
}
} // namespace

int main()
{
    const std::string dir = SUMATRA_TEST_OUTPUT_DIR;
    const std::string sphereFile = writeTestSphere(dir);

    CSumatraSettings settings; // defaults; no settings file needed
    C3DScene scene(&settings);
    scene.Init();

    std::vector<std::string> messages;
    scene.SetMessageHandler([&messages](const std::string& m) { messages.push_back(m); });

    // --- Error reporting ---------------------------------------------------
    scene.VisualiseNormals(99, false);
    check(messages.size() == 1 && messages.back() == "Selected object not valid!",
        "invalid object id is reported to the message handler");

    // --- Reading -------------------------------------------------------------
    check(scene.ReadFile(sphereFile), "read sphere .vtp");
    check(scene.GetNumberOfSurfaces() == 1, "scene has one surface");
    const vtkIdType spherePolys = polygons(scene, 0);
    // 32 x 32 sphere: two caps of 32 triangles + 29 bands of 64 triangles
    check(spherePolys == 2 * 32 + 29 * 64, "sphere has the expected number of triangles");

    // --- Normals -------------------------------------------------------------
    scene.RemoveNormals(0);
    check(!scene.SurfaceHasNormals(0), "normals removed");

    messages.clear();
    scene.VisualiseNormals(0, false);
    check(messages.size() == 1 && messages.back() == "No normals computed for object!",
        "visualising missing normals is reported");

    scene.CalculateNormals(0, true, false, false, 30.0);
    check(scene.SurfaceHasNormals(0), "normals computed");

    const int before = scene.GetNumberOfSurfaces();
    messages.clear();
    scene.VisualiseNormals(0, false);
    check(messages.empty() && scene.GetNumberOfSurfaces() == before + 1,
        "normals visualised as a new object (uses the transform filter)");
    scene.RemoveSurface(scene.GetNumberOfSurfaces() - 1);

    // --- Mesh operations (results added as new objects) ----------------------
    scene.DecimateSurface(0, false, 1, 0.5f, true);
    const unsigned int decimated = scene.GetNumberOfSurfaces() - 1;
    check(polygons(scene, decimated) > 0 && polygons(scene, decimated) < spherePolys,
        "quadric decimation reduces the triangle count");

    scene.SubdivideSurface(0, false, 2, 1);
    const unsigned int subdivided = scene.GetNumberOfSurfaces() - 1;
    check(polygons(scene, subdivided) == 4 * spherePolys, "one loop subdivision quadruples the triangles");

    scene.SmoothSurface(0, false, 1, 20, 0.1, false, false, 45.0, false);
    const unsigned int smoothed = scene.GetNumberOfSurfaces() - 1;
    check(polygons(scene, smoothed) == spherePolys, "smoothing keeps the triangle count");

    scene.ComputeFeatureEdges(0, true, true, false, false, 30.0);
    check(scene.GetNumberOfSurfaces() == static_cast<int>(smoothed) + 2, "feature edges added as an object");

    scene.Connectivity(0, false, 1, nullptr, false, nullptr);
    const unsigned int largest = scene.GetNumberOfSurfaces() - 1;
    check(polygons(scene, largest) == spherePolys, "largest connected region is the whole sphere");

    // --- Remeshing with GEL ---------------------------------------------------
    double averageEdge = 0;
    check(scene.ComputeAverageEdgelengths(0, averageEdge) && averageEdge > 0, "average edge length");
    messages.clear();
    scene.DoRemesh(0, false, false, averageEdge);
    const unsigned int remeshed = scene.GetNumberOfSurfaces() - 1;
    check(messages.empty() && polygons(scene, remeshed) > 0, "GEL remeshing produces a mesh");

    // --- Saving with the object transform -----------------------------------
    const std::string savedFile = dir + "/test_saved.vtp";
    std::remove(savedFile.c_str());
    check(scene.SaveFile(0, savedFile, true, true, true, true), "save with transform");

    C3DScene reloaded(&settings);
    reloaded.Init();
    check(reloaded.ReadFile(savedFile) && polygons(reloaded, 0) == polygons(scene, 0),
        "saved file reads back with the same triangles");

    std::cout << (failures == 0 ? "All tests passed" : std::to_string(failures) + " test(s) failed") << std::endl;
    return failures;
}
