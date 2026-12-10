add_library(sumatra_geometry STATIC
    BloomenthalPolygonizer.cpp
    CustomMultiTextureOBJImporter.cpp
    GELRemeshing.cpp
    GeneralUtils.cpp
    ImplicitFunctionUtils.cpp
    LandMark.cpp
    LandmarkCollection.cpp
    MeshMeasures.cpp
    vtkConstrainedICPTransform.cpp
    vtkCropPolyData.cpp
    vtkExtMisc.cpp
    vtkLandmarkTransformDirectQuart.cpp
    vtkOrientedPointSetDistanceFilter.cpp
    vtkOrientedPointSetDistanceFilter2.cpp
    vtkPolyDataDifference.cpp
    vtkPolyDataMarkCoveredCells.cpp
    vtkPolyDataMarkUsingVolume.cpp
    vtkPolyDataOrientNormalsByVoting.cpp
    vtkPolyDataPCANormals.cpp
    vtkPolyDataProjection.cpp
    vtkPolyDataRandomResamplePoint.cpp
    vtkPolyDataResamplePoints.cpp
    vtkPolyDataSamplingDensity.cpp
    vtkPolyDataTextReader.cpp
    vtkPrincipalAxisTransform.cpp
    vtkRawPolyWriter.cpp
    vtkRemoveNonManifoldCells.cpp
    vtkRemoveUnusedPolyDataPoints.cpp
    vtkSignedDistanceFieldLaplacianFilter.cpp
    vtkSignedDistanceTransformFilter.cpp
    vtkTesselateBoundaryLoops.cpp
    vtkTrapezoidSource.cpp)
add_library(Sumatra::geometry ALIAS sumatra_geometry)

target_include_directories(sumatra_geometry PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}")

target_link_libraries(sumatra_geometry
    PUBLIC
        VTK::CommonCore VTK::CommonDataModel VTK::CommonExecutionModel
        VTK::CommonMath VTK::CommonMisc VTK::CommonSystem VTK::CommonTransforms
        VTK::FiltersCore VTK::FiltersGeneral VTK::FiltersModeling VTK::FiltersPoints VTK::FiltersSources
        VTK::IOCore VTK::IOGeometry VTK::IOImage VTK::IOImport VTK::IOLegacy
        VTK::IOPLY VTK::IOXML VTK::IOXMLParser
        VTK::RenderingCore
        # The VTK auto-initialisation compiled into this library refers to these
        # rendering implementations, so they must come after it on the link line
        # (GCC drops shared libraries nothing before them uses)
        VTK::RenderingContextOpenGL2 VTK::RenderingOpenGL2
        GEL::GEL)

sumatra_target_defaults(sumatra_geometry)
