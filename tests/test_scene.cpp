// Tests of the scene (C3DScene) without a window: load a mesh, run operations
// on it and check the results. Run with ctest (see tests/CMakeLists.txt).
//
// Each check prints PASS/FAIL; the program returns the number of failures.

#include "3DScene.h"
#include "AnimationFunction.h"
#include "Process3DData.h"
#include "SumatraSettings.h"

#include <vtkCamera.h>
#include <vtkCellArray.h>
#include <vtkDataArray.h>
#include <vtkNew.h>
#include <vtkPointData.h>
#include <vtkPolyData.h>
#include <vtkRenderer.h>
#include <vtkSphereSource.h>
#include <vtkXMLPolyDataWriter.h>

#include <QDir>
#include <QFile>
#include <QFileInfo>

#include <algorithm>
#include <cmath>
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

bool near(double a, double b, double tol = 1e-9)
{
    return std::abs(a - b) <= tol;
}

bool near(const double* a, const double* b, double tol = 1e-6)
{
    return std::abs(a[0] - b[0]) < tol && std::abs(a[1] - b[1]) < tol && std::abs(a[2] - b[2]) < tol;
}

//! Unit sphere; endPhi < 180 gives an open sphere (with a hole)
std::string writeTestSphere(const std::string& dir, const std::string& name = "test_sphere", double endPhi = 180)
{
    vtkNew<vtkSphereSource> sphere;
    sphere->SetThetaResolution(32);
    sphere->SetPhiResolution(32);
    sphere->SetEndPhi(endPhi);
    sphere->Update();

    const std::string fileName = dir + "/" + name + ".vtp";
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

    messages.clear();
    scene.MergeAllSets();
    check(messages.size() == 1 && scene.GetNumberOfSurfaces() == 0, "merging an empty scene is reported, not a crash");
    messages.clear();

    // --- Reading -------------------------------------------------------------
    messages.clear();
    check(!scene.ReadFile(dir + "/no_such_file.vtk") && messages.size() == 1 &&
          messages.back().rfind("File not found", 0) == 0, "a missing file is reported");
    {
        QFile garbage(QString::fromStdString(dir + "/garbage.vtk"));
        if (!garbage.open(QIODevice::WriteOnly | QIODevice::Truncate))
            check(false, "write test file");
        garbage.write("this is not a VTK file\n");
    }
    messages.clear();
    vtkObject::GlobalWarningDisplayOff(); // VTK's own error text is not needed here
    check(!scene.ReadFile(dir + "/garbage.vtk") && messages.size() == 1 &&
          messages.back().rfind("Could not read", 0) == 0 && scene.GetNumberOfSurfaces() == 0,
        "a file that cannot be read is reported");
    vtkObject::GlobalWarningDisplayOn();
    messages.clear();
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

    // --- Camera -------------------------------------------------------------
    vtkCamera* camera = scene.GetRenderer()->GetActiveCamera();
    scene.SetCameraView(0, 1, 0, 0, 0, 1); // top
    double direction[3];
    camera->GetDirectionOfProjection(direction);
    const double down[3] = { 0, -1, 0 };
    check(near(direction, down), "top view looks down the y-axis");

    const std::string cameraFile = dir + "/test_camera.json";
    check(scene.SaveCamera(cameraFile), "save camera");
    double savedPosition[3];
    camera->GetPosition(savedPosition);
    scene.SetCameraView(1, 1, 1, 0, 1, 0); // isometric
    check(scene.LoadCamera(cameraFile), "load camera");
    double loadedPosition[3];
    camera->GetPosition(loadedPosition);
    check(near(savedPosition, loadedPosition), "loaded camera is at the saved position");

    messages.clear();
    check(!scene.LoadCamera(dir + "/does_not_exist.json") && messages.size() == 1,
        "loading a missing camera file is reported");

    {
        QFile notCamera(QString::fromStdString(dir + "/not_a_camera.json"));
        if (!notCamera.open(QIODevice::WriteOnly | QIODevice::Truncate))
            check(false, "write test file");
        notCamera.write("{ \"PointSize\": 7 }");
        notCamera.close();
    }
    messages.clear();
    check(!scene.LoadCamera(dir + "/not_a_camera.json") && messages.size() == 1,
        "a JSON file that is not a camera is rejected");

    // --- Mirror, close holes, merge -----------------------------------------
    const int beforeMirror = scene.GetNumberOfSurfaces();
    scene.FlipObject(0, false);
    const unsigned int mirrored = scene.GetNumberOfSurfaces() - 1;
    double p0[3], m0[3];
    scene.GetPolyData(0)->GetPoint(5, p0);
    scene.GetPolyData(mirrored)->GetPoint(5, m0);
    const double expectedMirror[3] = { -p0[0], p0[1], p0[2] };
    check(scene.GetNumberOfSurfaces() == beforeMirror + 1 && near(m0, expectedMirror),
        "mirror object negates x");

    check(scene.ReadFile(writeTestSphere(dir, "test_hemisphere", 90)), "read open hemisphere");
    const unsigned int hemisphere = scene.GetNumberOfSurfaces() - 1;
    scene.CloseHoles(hemisphere, false);
    const unsigned int closed = scene.GetNumberOfSurfaces() - 1;
    check(polygons(scene, closed) > polygons(scene, hemisphere), "close holes adds triangles to an open surface");

    vtkIdType allPoints = 0;
    for (int i = 0; i < scene.GetNumberOfSurfaces(); i++)
        allPoints += scene.GetPolyData(i)->GetNumberOfPoints();
    scene.MergeAllSets();
    const unsigned int merged = scene.GetNumberOfSurfaces() - 1;
    check(scene.GetPolyData(merged)->GetNumberOfPoints() == allPoints, "merge all sets keeps every point");

    // --- Priority 1 features: trapezoid, compare, ICP, closest points, merge --
    scene.CreateTrapezoid(2, 2, 2, 90, 90, true);
    check(polygons(scene, scene.GetNumberOfSurfaces() - 1) > 0, "create trapezoid");

    // The mirrored sphere has the same shape, so all distances are (close to) zero
    check(scene.DoCompare(0, mirrored, false, false, false), "compare runs");
    vtkDataArray* distances = scene.GetPolyData(scene.GetNumberOfSurfaces() - 1)->GetPointData()->GetScalars();
    double range[2] = { 1, 1 };
    if (distances)
        distances->GetRange(range);
    check(distances && std::abs(range[0]) < 1e-3 && std::abs(range[1]) < 1e-3,
        "compare of identical shapes gives zero distances");

    const int beforeClosest = scene.GetNumberOfSurfaces();
    scene.FindClosestPoints(0, mirrored, false, 0.01);
    check(scene.GetNumberOfSurfaces() == beforeClosest + 1 &&
          scene.GetPolyData(beforeClosest)->GetNumberOfPoints() == scene.GetPolyData(0)->GetNumberOfPoints(),
        "find closest points keeps all points of an identical shape");

    scene.DoMerge(0, mirrored);
    check(scene.GetPolyData(scene.GetNumberOfSurfaces() - 1)->GetNumberOfPoints() ==
          scene.GetPolyData(0)->GetNumberOfPoints() + scene.GetPolyData(mirrored)->GetNumberOfPoints(),
        "merge points combines both point sets");

    // ICP: a sphere shifted by 0.2 in x is moved back onto the original
    double shiftedCenter[3] = { 0.2, 0, 0 };
    scene.CreateSphere(0.5, 0, 360, 0, 180, 32, 32, shiftedCenter);
    const unsigned int shifted = scene.GetNumberOfSurfaces() - 1;
    double origCenter[3] = { 0, 0, 0 };
    scene.CreateSphere(0.5, 0, 360, 0, 180, 32, 32, origCenter);
    const unsigned int fixedSphere = scene.GetNumberOfSurfaces() - 1;
    CICPParameters icp;
    icp.SourceID = shifted;
    icp.TargetID = fixedSphere;
    icp.ApplyTransformTo = CICPParameters::eSourceCopy;
    check(scene.DoICPAlignment(icp), "ICP runs");
    double aligned[6];
    scene.GetPolyData(scene.GetNumberOfSurfaces() - 1)->GetBounds(aligned);
    const double alignedCenter[3] = { (aligned[0] + aligned[1]) / 2, (aligned[2] + aligned[3]) / 2, (aligned[4] + aligned[5]) / 2 };
    check(near(alignedCenter, origCenter, 0.02), "ICP moves the shifted sphere onto the original");

    // --- Priority 2: scalar threshold and filtering, resampling ---------------
    // Distances from the shifted sphere to the original: 0 to about 0.2
    scene.DoCompare(shifted, fixedSphere, false, false, false);
    const unsigned int withDistances = scene.GetNumberOfSurfaces() - 1;
    double distRange[2];
    check(scene.GetSurfaceScalarRange(withDistances, distRange) && distRange[1] > 0.1, "compare gives distances");
    const double middle = (distRange[0] + distRange[1]) / 2;

    scene.ScalarThreshold(withDistances, false, distRange[0], middle);
    const unsigned int thresholded = scene.GetNumberOfSurfaces() - 1;
    double thrRange[2] = { 0, 1e9 };
    scene.GetSurfaceScalarRange(thresholded, thrRange);
    check(scene.GetPolyData(thresholded)->GetNumberOfPoints() < scene.GetPolyData(withDistances)->GetNumberOfPoints() &&
          thrRange[1] <= middle + 1e-6, "scalar threshold keeps only points in the range");

    double avgEdge = 0;
    scene.ComputeAverageEdgelengths(withDistances, avgEdge);
    scene.ScalarFiltering(withDistances, false, 3 * avgEdge);
    const unsigned int filtered = scene.GetNumberOfSurfaces() - 1;
    double filtRange[2] = { 0, 0 };
    scene.GetSurfaceScalarRange(filtered, filtRange);
    check(scene.GetPolyData(filtered)->GetNumberOfPoints() == scene.GetPolyData(withDistances)->GetNumberOfPoints() &&
          filtRange[1] - filtRange[0] < distRange[1] - distRange[0], "scalar filtering smooths (narrower range)");

    scene.RandomResample(fixedSphere, false, 500, true);
    const unsigned int resampled = scene.GetNumberOfSurfaces() - 1;
    check(scene.GetPolyData(resampled)->GetNumberOfPoints() == 500, "random resampling gives the requested points");

    scene.SubSamplePointCloud(resampled, false, 100);
    check(scene.GetPolyData(scene.GetNumberOfSurfaces() - 1)->GetNumberOfPoints() == 100,
        "point cloud subsampling keeps the requested points");

    check(scene.GetSurfaceValues(withDistances).find("Min:") != std::string::npos, "surface values include scalar statistics");

    // --- Priority 3: PCA normals, project surface, animate --------------------
    // Fraction of the normals of a point cloud on a sphere around the origin that point outwards
    auto outwardFraction = [&](unsigned int id) {
        vtkPolyData* pd = scene.GetPolyData(id);
        vtkDataArray* n = pd->GetPointData()->GetNormals();
        if (!n || n->GetNumberOfTuples() != pd->GetNumberOfPoints())
            return -1.0;
        int out = 0;
        for (vtkIdType i = 0; i < pd->GetNumberOfPoints(); i++)
        {
            double p[3], v[3];
            pd->GetPoint(i, p);
            n->GetTuple(i, v);
            out += (p[0] * v[0] + p[1] * v[1] + p[2] * v[2]) > 0;
        }
        return double(out) / pd->GetNumberOfPoints();
    };
    scene.RemoveNormals(resampled);
    check(scene.CalculatePCANormals(resampled, false, 15, C3DScene::NormalOrientation::Consistent, false) &&
          scene.GetPolyData(scene.GetNumberOfSurfaces() - 1)->GetNumberOfPoints() == 500 &&
          outwardFraction(scene.GetNumberOfSurfaces() - 1) > 0.98,
        "PCA normals of a sphere point outwards");
    check(scene.CalculatePCANormals(resampled, false, 15, C3DScene::NormalOrientation::Consistent, true) &&
          outwardFraction(scene.GetNumberOfSurfaces() - 1) < 0.02,
        "PCA normals can be flipped");

    scene.SetCameraView(0, 0, 1, 0, 1, 0);
    check(scene.CalculatePCANormals(resampled, false, 15, C3DScene::NormalOrientation::TowardsCamera, false),
        "PCA normals towards the camera");
    {
        double cam[3];
        scene.GetRenderer()->GetActiveCamera()->GetPosition(cam);
        vtkPolyData* pd = scene.GetPolyData(scene.GetNumberOfSurfaces() - 1);
        int towards = 0;
        for (vtkIdType i = 0; i < pd->GetNumberOfPoints(); i++)
        {
            double p[3], v[3];
            pd->GetPoint(i, p);
            pd->GetPointData()->GetNormals()->GetTuple(i, v);
            towards += ((cam[0] - p[0]) * v[0] + (cam[1] - p[1]) * v[1] + (cam[2] - p[2]) * v[2]) >= 0;
        }
        check(towards == pd->GetNumberOfPoints(), "every normal points towards the camera");
    }

    // Project the shifted sphere onto the original: all points end up on the original
    const unsigned int beforeProjection = scene.GetNumberOfSurfaces();
    scene.DoProjectSurface(shifted, fixedSphere, true, false);
    check(scene.GetNumberOfSurfaces() == beforeProjection + 2, "project surface creates the result and the displacements");
    const unsigned int projected = beforeProjection;
    const unsigned int displacements = beforeProjection + 1;
    {
        vtkPolyData* pd = scene.GetPolyData(projected);
        double maxDev = 0;
        for (vtkIdType i = 0; i < pd->GetNumberOfPoints(); i++)
        {
            double p[3];
            pd->GetPoint(i, p);
            maxDev = std::max(maxDev, std::abs(std::sqrt(p[0] * p[0] + p[1] * p[1] + p[2] * p[2]) - 0.5));
        }
        check(pd->GetNumberOfPoints() == scene.GetPolyData(shifted)->GetNumberOfPoints() && maxDev < 0.01,
            "projected points lie on the target sphere");
    }

    // Animate the shifted sphere along the displacements: weight 1 gives the projected sphere
    unsigned int animated = 100000000;
    scene.Animate(shifted, displacements, animated, 0);
    check(animated == scene.GetNumberOfSurfaces() - 1, "animate creates the animated object");
    scene.Animate(shifted, displacements, animated, 1.0);
    {
        double a[3], b[3];
        scene.GetPolyData(animated)->GetPoint(7, a);
        scene.GetPolyData(projected)->GetPoint(7, b);
        check(std::abs(a[0] - b[0]) + std::abs(a[1] - b[1]) + std::abs(a[2] - b[2]) < 1e-6,
            "animating with weight 1 gives the projected surface");
    }

    {
        CAnimationFunction tri(CAnimationFunction::Type::Triangle, 4, 2.0);
        const double w0 = tri.next(), w1 = tri.next(), w2 = tri.next(), w3 = tri.next();
        check(near(w0, 0) && near(w1, 2) && near(w2, 0) && near(w3, -2) && tri.cycleDone(),
            "triangle animation: 0, A, 0, -A over one cycle");
        CAnimationFunction psin(CAnimationFunction::Type::PositiveSine, 4);
        const double s0 = psin.next(), s1 = psin.next(), s2 = psin.next();
        check(near(s0, 0) && near(s1, 0.5) && near(s2, 1) && !psin.cycleDone(), "positive sine animation: 0 to 1");
    }

    // --- Saving with the object transform -----------------------------------
    const std::string savedFile = dir + "/test_saved.vtp";
    std::remove(savedFile.c_str());
    check(scene.SaveFile(0, savedFile, true, true, true, true), "save with transform");

    C3DScene reloaded(&settings);
    reloaded.Init();
    check(reloaded.ReadFile(savedFile) && polygons(reloaded, 0) == polygons(scene, 0),
        "saved file reads back with the same triangles");

    // --- Settings ------------------------------------------------------------
    {
        const QString base = QString::fromStdString(dir) + QStringLiteral("/settings_test");
        QDir(base).removeRecursively();
        const QString defaultFile = base + QStringLiteral("/install/SumatraSettings.json");
        const QString userFile = base + QStringLiteral("/user/Sumatra/SumatraSettings.json");
        QDir().mkpath(base + QStringLiteral("/install"));
        QFile::copy(QStringLiteral(SUMATRA_DEFAULT_SETTINGS), defaultFile);
        // Installed defaults are read-only, e.g. inside the AppImage
        QFile::setPermissions(defaultFile, QFileDevice::ReadOwner | QFileDevice::ReadUser);

        CSumatraSettings userSettings;
        check(userSettings.ReadSettings(userFile, defaultFile), "settings read on first start");
        check(QFileInfo::exists(userFile) && userSettings.SettingsFileUsed() == userFile,
            "first start copies the default settings to the user's folder");
        check(QFileInfo(userFile).isWritable(), "the user's settings file is writable");

        QFile f(userFile);
        if (!f.open(QIODevice::WriteOnly | QIODevice::Truncate))
            check(false, "write test file");
        f.write("{ \"PointSize\": 7 }");
        f.close();
        CSumatraSettings edited;
        check(edited.ReadSettings(userFile, defaultFile) && edited.mPointSize == 7,
            "edits in the user's file are used (not overwritten by the default)");

        if (!f.open(QIODevice::WriteOnly | QIODevice::Truncate))
            check(false, "write test file");
        f.write("{ broken");
        f.close();
        CSumatraSettings broken;
        check(!broken.ReadSettings(userFile, defaultFile) && !broken.LastError().isEmpty(),
            "an invalid settings file is reported");

        QFile::setPermissions(defaultFile, QFileDevice::ReadOwner | QFileDevice::WriteOwner);
    }

    std::cout << (failures == 0 ? "All tests passed" : std::to_string(failures) + " test(s) failed") << std::endl;
    return failures;
}
