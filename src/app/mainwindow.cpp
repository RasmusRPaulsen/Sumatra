#include "mainwindow.h"
#include "ui_mainwindow.h"

#include <QFile>
#include <QFileDialog>
#include <qmessagebox.h>
#include <qmimedata.h>
#include <qcolordialog.h>
#include <qinputdialog.h>
#include <qstringlist.h>
#include <QTimer>
#include <QApplication>
#include <QDesktopServices>
#include <QDir>
#include <QFileInfo>
#include <QUrl>
#include <QStyle>

#include <vtkActor.h>
#include <vtkPolyData.h>
#include <vtkRenderer.h>
#include <vtkVersion.h>

#include <sstream>

#include "computenormalsdlg.h"
#include "decimatedlg.h"
#include "subdividedlg.h"
#include "smoothdlg.h"
#include "objectpropertiesdlg.h"
#include "manipulateobjectdlg.h"
#include "savefiledlg.h"
#include "featureedgesdlg.h"
#include "connectivitydlg.h"
#include "SumatraSettings.h"
#include "createprimitivedlg.h"
#include "processdlgs.h"
#include "AnimationFunction.h"
#include "Process3DData.h"
#include "SumatraVersion.h"

MainWindow::MainWindow(QWidget *parent) :
    QMainWindow(parent),
    ui(new Ui::MainWindow)
{
    ui->setupUi(this);

    mSettings = new CSumatraSettings();
    const bool settingsOk = mSettings->ReadSettings();
    ui->sceneWidget->Setup(mSettings);

    // Show the scene's messages (e.g. why an operation could not be done) to the user
    ui->sceneWidget->get3DScene()->SetMessageHandler([this](const std::string& message) {
        QMessageBox::warning(this, tr("Sumatra"), QString::fromStdString(message));
    });

    if (!settingsOk)
    {
        // Shown once the main window is visible
        const QString error = mSettings->LastError();
        QTimer::singleShot(0, this, [this, error]() {
            QMessageBox::warning(this, tr("Sumatra settings"), error);
        });
    }

    createActions();
    createMenus();

    statusBar()->showMessage(statusMessage);

    setWindowTitle(QStringLiteral("Sumatra %1").arg(QString::fromLatin1(sumatra::version::string)));

    setAcceptDrops(true);

    QObject::connect(ui->sceneWidget, &SceneWidget::updateStatusMessage,
        this, &MainWindow::updateStatusBarMessage);

}

MainWindow::~MainWindow()
{
    delete ui;
    if (mObjectPropsDlg)
        delete mObjectPropsDlg;
    if (mSettings)
        delete mSettings;
}


void MainWindow::showSaveFileDialog()
{
    SaveFileDlg dlg;
    dlg.Set3DScene(ui->sceneWidget->get3DScene());
    if (dlg.exec())
    {
        std::string defname = ui->sceneWidget->get3DScene()->GetSurfaceShortName(dlg.GetSelectedSurface());

        std::string extFilt = "VTK XML File (*.vtp);;VTK File (*.vtk);;STL File (*.stl);;PLY File (*.ply);;All Files (*.*)";
        //std::string extFilt = "Surface File (*.vtk *.vtp *.stl *.txt *.ply);;All Files (*.*)";

        QString fileName = QFileDialog::getSaveFileName(this, tr("Save File"),
            tr(defname.c_str()), tr(extFilt.c_str()));

        if (fileName != "")
        {
            bool result = ui->sceneWidget->get3DScene()->SaveFile(dlg.GetSelectedSurface(), fileName.toStdString(),
                dlg.getApplyActorTransform(), !dlg.getWriteAsAscii(), dlg.getWriteNormals(), dlg.getWriteScalars());
            if (!result)
                QMessageBox::warning(this, "Warning", "Could not write file");
        }
    }
}

void MainWindow::showAxes()
{
    ui->sceneWidget->get3DScene()->SetAxesVisible(!ui->sceneWidget->get3DScene()->GetAxesVisible());
    showAxesAct->setChecked(ui->sceneWidget->get3DScene()->GetAxesVisible());
    forceRendering();
}

void MainWindow::showScalarBar()
{
    ui->sceneWidget->get3DScene()->SetScalarBarVisible(!ui->sceneWidget->get3DScene()->GetScalarBarVisible());
    forceRendering();
}

void MainWindow::setMarkerSphereValue()
{
    bool ok = false;
    double defVal = ui->sceneWidget->get3DScene()->GetMarkerValue();

    double v = QInputDialog::getDouble(this, tr("Set marker sphere value"),
        tr("Marker sphere value"), defVal, -2147483647, 2147483647, 2, &ok,
        Qt::WindowFlags(), 1);
    if (ok)
    {
        ui->sceneWidget->get3DScene()->SetMarkerValue(v);
        std::ostringstream ost;
        ost << "Marker value: " << ui->sceneWidget->get3DScene()->GetMarkerValue() << 
            " radius: " << ui->sceneWidget->get3DScene()->GetSphereWidgetRadius();
        ui->sceneWidget->get3DScene()->SetStatusText(ost.str(), true);
        updateStatusBarMessage(QString::fromStdString(ost.str()));
        forceRendering();
    }
}

int MainWindow::selectObjectDialog()
{
    if (ui->sceneWidget->get3DScene()->GetNumberOfSurfaces() <= 0)
        return -1;

    QStringList items;
    for (int i = 0; i < ui->sceneWidget->get3DScene()->GetNumberOfSurfaces(); i++)
    {
        std::ostringstream ost;
        ost << std::setfill('0') << std::setw(3) << i + 1 << " : " << ui->sceneWidget->get3DScene()->GetSurfaceShortName(i);
        items << QString::fromStdString(ost.str());
    }
    bool ok;
    QString item = QInputDialog::getItem(this, tr("Select object"),
        tr("Object:"), items, 0, false, &ok);
    if (ok && !item.isEmpty())
    {
        int idx = items.indexOf(item);
        if (idx >= 0)
        {
            // QMessageBox::information(this, "Index returned", QString::number(idx));
            return idx;
        }
    }
    return -1;
}


void MainWindow::visualizeNormals()
{
    int idx = selectObjectDialog();
    if (idx == -1)
        return;

    ui->sceneWidget->get3DScene()->VisualiseNormals(idx, false);
    forceRendering();
}

void MainWindow::visualizeFeatureEdges()
{
    FeatureEdgesDlg dlg;
    dlg.Set3DScene(ui->sceneWidget->get3DScene());

    if (dlg.exec())
    {
        bool boundary = false;
        bool nonManifold = false;
        bool manifold = false;
        bool sharp = false;
        double sharpAngle = 30;
        dlg.getValues(boundary, nonManifold, manifold, sharp, sharpAngle);
        if (!boundary && !nonManifold && !manifold && !sharp)
        {
            QMessageBox::warning(this, "Warning", "At least one edge type should be selected");
        }
        else
        {
            ui->sceneWidget->get3DScene()->ComputeFeatureEdges(dlg.GetSelectedSurface(), boundary, nonManifold,
                manifold, sharp, sharpAngle);
            //ui->sceneWidget->get3DScene()->CalculateNormals(dlg.GetSelectedSurface(), dlg.GetReplaceSource(), dlg.GetFlipNormals(), dlg.GetSplitNormals(),
            //    dlg.GetSplitEdgeAngle());
            forceRendering();
        }
    }
}


void MainWindow::computeConnectivity()
{
    ConnectivityDlg dlg;
    dlg.Set3DScene(ui->sceneWidget->get3DScene());

    if (dlg.exec())
    {
        // void ConnectivityDlg::getValues(bool& replaceSource, int& regionType, double* scalarRange, bool& fullScalarMode, double* point)
        bool replaceSource = false;
        int regionType = 0;
        double scalarRange[2];
        bool fullScalarMode = false;
        double p[3];
        dlg.getValues(replaceSource, regionType, scalarRange, fullScalarMode, p);
        ui->sceneWidget->get3DScene()->Connectivity(dlg.GetSelectedSurface(), replaceSource, regionType, scalarRange, fullScalarMode, p);
        forceRendering();
    }
}

void MainWindow::createPrimitive()
{
    CreatePrimitiveDlg dlg;
    dlg.setPickedPointPosition(ui->sceneWidget->get3DScene()->getLastPickedPoint());
    //dlg.Set3DScene(ui->sceneWidget->get3DScene();

    if (dlg.exec())
    {
        int primitiveType = dlg.getPrimitiveType();
        if (primitiveType == 0)
        {
            double r = 1;
            double phiStart = 0;
            double phiEnd = 180;
            double thetaStart = 0;
            double thetaEnd = 360;
            int phiRes = 50;
            int thetaRes = 50;
            double center[3];
            dlg.getSphereParameters(r, phiStart, phiEnd, thetaStart, thetaEnd, phiRes, thetaRes, center);
            ui->sceneWidget->get3DScene()->CreateSphere(r, thetaStart, thetaEnd, phiStart, phiEnd, thetaRes, phiRes, center);
        }
        else if (primitiveType == 1)
        {
            double size[3];
            double center[3];
            dlg.getCubeParameters(size, center);

            ui->sceneWidget->get3DScene()->CreateCube(size[0], size[1], size[2], center);
        }
        else if (primitiveType == 3)
        {
            double size[3];
            double alpha = 90;
            double beta = 90;
            bool capped = true;
            dlg.getTrapezoidParameters(size, alpha, beta, capped);
            ui->sceneWidget->get3DScene()->CreateTrapezoid(size[0], size[1], size[2], alpha, beta, capped);
        }
        else if (primitiveType == 2)
        {
            double center[3];
            double r = 1;
            double h = 1;
            int res = 50;
            bool capped = false;
            dlg.getCylinderParameters(r, h, res, capped,center);

            ui->sceneWidget->get3DScene()->CreateCylinder(r, h, res, capped, center);
        }
        forceRendering();
    }

}

void MainWindow::exportScene()
{
    std::string extFilt = "Wavefront OBJ (*.obj);; RenderMan RIB (*.rib);; VRML 2.0 (*.wrl);; Single VTP (*.vtp);; All Files (*.*)";

    QString fileName = QFileDialog::getSaveFileName(this, tr("Save File"),
        tr(""), tr(extFilt.c_str()));

    if (fileName != "")
    {
        bool result = ui->sceneWidget->ExportSceneToFile(fileName.toStdString());

        if (!result)
            QMessageBox::warning(this, "Warning", "Could not export scene to file");
    }
}

void MainWindow::showOpenFileDialog()
{
    //std::string extFilt = "Surface File (*.vtk *.vtp *.stl *.txt *.ply);;All Files (*.*)";
    std::string extFilt = "Surface Files (*.vtk *.vtp *.stl *.ply *.obj *.wrl);;Raw X Y Z (*.txt *.dat *.pts *.txt *.bnd *.csv);;Landmarks (*.pp);;All Files (*.*)";

    QString fileName = QFileDialog::getOpenFileName(this, tr("Open file"), "", tr(extFilt.c_str()));
    //    "VTK Files (*.vtk) | STL Files (*.stl)");

    if (fileName != "")
    {
        QFile file(fileName);
        file.open(QIODevice::ReadOnly);

        if (!file.exists())
            return;

        openFile(fileName);
    }
}

void MainWindow::openFile(const QString& fileName)
{
    ui->sceneWidget->OpenFile(fileName.toStdString());
    if (mObjectPropsDlg)
        mObjectPropsDlg->FullUpdate();
    updateStatusBarMessage(tr("Read: ") + fileName);
    updateEnabledActions();
}

void MainWindow::processComputeNormals()
{
    ComputeNormalsDlg dlg;
    dlg.Set3DScene(ui->sceneWidget->get3DScene());

    if (dlg.exec())
    {
        ui->sceneWidget->get3DScene()->CalculateNormals(dlg.GetSelectedSurface(), dlg.GetReplaceSource(), dlg.GetFlipNormals(), dlg.GetSplitNormals(),
            dlg.GetSplitEdgeAngle());
        forceRendering();
    }
}

void MainWindow::processDecimate()
{
    DecimateDlg dlg;
    dlg.Set3DScene(ui->sceneWidget->get3DScene());

    if (dlg.exec())
    {
        ui->sceneWidget->get3DScene()->DecimateSurface(dlg.GetSelectedSurface(), dlg.GetReplaceSource(), dlg.GetDecimationType(), dlg.GetDecimationFactor(),
            dlg.GetPreserveTopology());
        forceRendering();
    }
}

void MainWindow::processSubdivide()
{
    SubdivideDlg dlg;
    dlg.Set3DScene(ui->sceneWidget->get3DScene());

    if (dlg.exec())
    {
        ui->sceneWidget->get3DScene()->SubdivideSurface(dlg.GetSelectedSurface(), dlg.GetReplaceSource(), dlg.GetSubdivisionType(), dlg.GetNumberOfSubdivisions());
        forceRendering();
    }
}

void MainWindow::processSmooth()
{
    SmoothDlg dlg;
    dlg.Set3DScene(ui->sceneWidget->get3DScene());

    if (dlg.exec())
    {
        ui->sceneWidget->get3DScene()->SmoothSurface(dlg.GetSelectedSurface(), dlg.GetReplaceSource(), dlg.GetSmoothType(), 
            dlg.GetIterations(), dlg.GetRelaxationFactor(), dlg.GetBoundarySmoothing(), dlg.GetFeatureEdgeSmoothing(),
            dlg.GetFeatureAngle(), dlg.GetGenerateErrorScalars());
            
        forceRendering();
    }
}


void MainWindow::showObjectProperties()
{
    if (ui->sceneWidget->get3DScene()->GetNumberOfSurfaces() < 1)
        return;

    if (!mObjectPropsDlg) 
    {
        C3DScene* t3DScene = ui->sceneWidget->get3DScene();
        mObjectPropsDlg = new ObjectPropertiesDlg(this);
        mObjectPropsDlg->Set3DScene(t3DScene);

        QObject::connect(mObjectPropsDlg, &ObjectPropertiesDlg::valueChanged,
            this, &MainWindow::forceRendering);
    }

    mObjectPropsDlg->PopulateObjectCB();
    mObjectPropsDlg->UpdateAllSceneData();
    mObjectPropsDlg->show();
    mObjectPropsDlg->raise();
    mObjectPropsDlg->activateWindow();
}

void MainWindow::forceRendering()
{
    ui->sceneWidget->ForceRender();
    updateEnabledActions();
}

void MainWindow::ChooseBackgroundColor()
{
    double col[3];
    ui->sceneWidget->get3DScene()->GetRenderer()->GetBackground(col);

    QColor color = QColorDialog::getColor(QColor(col[0] * 255, col[1] * 255, col[2] * 255), this);
    if (color.isValid())
    {
        ui->sceneWidget->get3DScene()->GetRenderer()->SetBackground(color.red() / 255.0, color.green() / 255.0, color.blue() / 255.0);
        forceRendering();
    }
}

void MainWindow::CutWithPlane()
{
    if (ui->sceneWidget->GetWidgetManipulateObject() == -1)
    {
        ManipulateObjectDlg dlg;
        dlg.Set3DScene(ui->sceneWidget->get3DScene());

        if (dlg.exec())
        {
            ui->sceneWidget->SetWidgetManipulateObject(dlg.GetSelectedSurface());
            CutWithPlaneAct->setChecked(true);
        }
    }
    else
    {
        ui->sceneWidget->SetWidgetManipulateObject(-1);
        CutWithPlaneAct->setChecked(false);
    }
    forceRendering();
}

void MainWindow::undoManipulate()
{
    ui->sceneWidget->UndoLastOperation();
    forceRendering();
}

void MainWindow::annotateWithSphere()
{
    if (ui->sceneWidget->GetSphereWidgetManipulateObject() == -1)
    {
        ManipulateObjectDlg dlg;
        dlg.Set3DScene(ui->sceneWidget->get3DScene());

        if (dlg.exec())
        {
            ui->sceneWidget->get3DScene()->SetScalarBarVisible(true);
            ui->sceneWidget->SetSphereWidgetManipulateObject(dlg.GetSelectedSurface());
            annotateWithSphereAct->setChecked(true);

            std::ostringstream ost;
            ost << "Marker value (set from menu): " << ui->sceneWidget->get3DScene()->GetMarkerValue()
                << " (size change: keys +/-)";
            ui->sceneWidget->get3DScene()->SetStatusText(ost.str(), true);
            updateStatusBarMessage(QString::fromStdString(ost.str()));
        }
    }
    else
    {
        ui->sceneWidget->SetSphereWidgetManipulateObject(-1);
        annotateWithSphereAct->setChecked(false);
    }
    forceRendering();
}

void MainWindow::updateStatusBarMessage(const QString& str)
{
    statusMessage = str;
    statusBar()->showMessage(statusMessage);
}

void MainWindow::createActions()
{
    openAct = new QAction(tr("&Open"), this);
    //openAct->setShortcuts(QKeySequence::New);
    openAct->setStatusTip(tr("Open file"));
    connect(openAct, &QAction::triggered, this, &MainWindow::showOpenFileDialog);

    saveFileAct = new QAction(tr("&Save"), this);
    //saveFileAct->setShortcuts(QKeySequence::New);
    saveFileAct->setStatusTip(tr("Save file"));
    connect(saveFileAct, &QAction::triggered, this, &MainWindow::showSaveFileDialog);

    exportSceneAct = new QAction(tr("&Export scene"), this);
    exportSceneAct->setStatusTip(tr("Export scene file"));
    connect(exportSceneAct, &QAction::triggered, this, &MainWindow::exportScene);

    ProcessComputeNormalsAct = new QAction(tr("&Compute normals"), this);
    ProcessComputeNormalsAct->setStatusTip(tr("Compute surface normals"));
    connect(ProcessComputeNormalsAct, &QAction::triggered, this, &MainWindow::processComputeNormals);

    ProcessDecimateAct = new QAction(tr("&Decimate"), this);
    ProcessDecimateAct->setStatusTip(tr("Decimate a mesh"));
    connect(ProcessDecimateAct, &QAction::triggered, this, &MainWindow::processDecimate);

    ProcessSubdivideAct = new QAction(tr("&Subdivide"), this);
    ProcessSubdivideAct->setStatusTip(tr("Subdivide a mesh"));
    connect(ProcessSubdivideAct, &QAction::triggered, this, &MainWindow::processSubdivide);

    ProcessSmoothAct = new QAction(tr("&smooth"), this);
    ProcessSmoothAct->setStatusTip(tr("Smooth a mesh"));
    connect(ProcessSmoothAct, &QAction::triggered, this, &MainWindow::processSmooth);

    visualizeNormalsAct = new QAction(tr("&Visualize normals"), this);
    visualizeNormalsAct->setStatusTip(tr("Visualize normals"));
    connect(visualizeNormalsAct, &QAction::triggered, this, &MainWindow::visualizeNormals);

    visualizeFeatureEdgesAct = new QAction(tr("Visualize &Feature edges"), this);
    visualizeFeatureEdgesAct->setStatusTip(tr("Visualize feature edges"));
    connect(visualizeFeatureEdgesAct, &QAction::triggered, this, &MainWindow::visualizeFeatureEdges);

    computeConnectivityAct = new QAction(tr("Compute &connectivity"), this);
    computeConnectivityAct->setStatusTip(tr("Compute mesh connectivity"));
    connect(computeConnectivityAct, &QAction::triggered, this, &MainWindow::computeConnectivity);

    optionsObjectPropAct = new QAction(tr("Object &Properties"), this);
    optionsObjectPropAct->setStatusTip(tr("View and modify object properties"));
    connect(optionsObjectPropAct, &QAction::triggered, this, &MainWindow::showObjectProperties);

    ChooseBackgroundColorAct = new QAction(tr("Choose &Bacground Color"), this);
    ChooseBackgroundColorAct->setStatusTip(tr("Chooose background color"));
    connect(ChooseBackgroundColorAct, &QAction::triggered, this, &MainWindow::ChooseBackgroundColor);

    CutWithPlaneAct = new QAction(tr("Cut With &Plane"), this);
    CutWithPlaneAct->setCheckable(true);
    CutWithPlaneAct->setStatusTip(tr("Cut object with a plane"));
    connect(CutWithPlaneAct, &QAction::triggered, this, &MainWindow::CutWithPlane);

    undoManipulateAct = new QAction(tr("&Undo cut"), this);
    undoManipulateAct->setStatusTip(tr("Undo cut with plane"));
    connect(undoManipulateAct, &QAction::triggered, this, &MainWindow::undoManipulate);

    annotateWithSphereAct = new QAction(tr("Annotate with &Sphere"), this);
    annotateWithSphereAct->setCheckable(true);
    annotateWithSphereAct->setStatusTip(tr("Annotate with sphere"));
    connect(annotateWithSphereAct, &QAction::triggered, this, &MainWindow::annotateWithSphere);

    setMarkerSphereValueAct = new QAction(tr("Set Marker Sphere &Value"), this);
    setMarkerSphereValueAct-> setStatusTip(tr("Set sphere marker value"));
    connect(setMarkerSphereValueAct, &QAction::triggered, this, &MainWindow::setMarkerSphereValue);

    showAxesAct = new QAction(tr("Show &Axes"), this);
    showAxesAct->setCheckable(true);
    showAxesAct->setStatusTip(tr("Show coordinate axes"));
    connect(showAxesAct, &QAction::triggered, this, &MainWindow::showAxes);

    showScalarBarAct = new QAction(tr("Show &Scalar Bar"), this);
    showScalarBarAct->setCheckable(true);
    showScalarBarAct->setStatusTip(tr("Show Scalar Bar"));
    connect(showScalarBarAct, &QAction::triggered, this, &MainWindow::showScalarBar);

    createPrimitiveAct = new QAction(tr("Create &Primitive"), this);
    createPrimitiveAct->setStatusTip(tr("Create geometric primitive"));
    connect(createPrimitiveAct, &QAction::triggered, this, &MainWindow::createPrimitive);

    openAct->setShortcut(QKeySequence::Open);
    saveFileAct->setShortcut(QKeySequence::Save);
    undoManipulateAct->setShortcut(QKeySequence::Undo);

    closeAllAct = new QAction(tr("&Close all"), this);
    closeAllAct->setStatusTip(tr("Remove all objects from the scene"));
    connect(closeAllAct, &QAction::triggered, this, &MainWindow::closeAll);

    saveScreenshotAct = new QAction(tr("Save Screens&hot..."), this);
    saveScreenshotAct->setStatusTip(tr("Save the current view as an image"));
    connect(saveScreenshotAct, &QAction::triggered, this, &MainWindow::saveScreenshot);

    exitAct = new QAction(tr("E&xit"), this);
    exitAct->setShortcut(QKeySequence::Quit);
    connect(exitAct, &QAction::triggered, this, &QWidget::close);

    // Camera directions as in the original Sumatra: {direction, view up}
    struct CameraView { const char* name; double d[3]; double up[3]; };
    static const CameraView views[] = {
        { QT_TR_NOOP("&Front"),     { 0, 0, 1 },  { 0, 1, 0 } },
        { QT_TR_NOOP("&Back"),      { 0, 0, -1 }, { 0, 1, 0 } },
        { QT_TR_NOOP("&Left"),      { -1, 0, 0 }, { 0, 1, 0 } },
        { QT_TR_NOOP("&Right"),     { 1, 0, 0 },  { 0, 1, 0 } },
        { QT_TR_NOOP("&Top"),       { 0, 1, 0 },  { 0, 0, 1 } },
        { QT_TR_NOOP("B&ottom"),    { 0, -1, 0 }, { 0, 0, 1 } },
        { QT_TR_NOOP("&Isometric"), { 1, 1, 1 },  { 0, 1, 0 } } };
    for (const CameraView& v : views)
    {
        QAction* act = new QAction(tr(v.name), this);
        connect(act, &QAction::triggered, this, [this, v]() {
            ui->sceneWidget->get3DScene()->SetCameraView(v.d[0], v.d[1], v.d[2], v.up[0], v.up[1], v.up[2]);
            forceRendering();
        });
        cameraViewActs.append(act);
    }

    saveCameraAct = new QAction(tr("&Save camera..."), this);
    saveCameraAct->setStatusTip(tr("Save the camera position to a file"));
    connect(saveCameraAct, &QAction::triggered, this, &MainWindow::saveCamera);

    loadCameraAct = new QAction(tr("Lo&ad camera..."), this);
    loadCameraAct->setStatusTip(tr("Load a saved camera position"));
    connect(loadCameraAct, &QAction::triggered, this, &MainWindow::loadCamera);

    rotateCameraAct = new QAction(tr("&Rotate camera"), this);
    rotateCameraAct->setCheckable(true);
    rotateCameraAct->setStatusTip(tr("Rotate the camera continuously around the scene"));
    connect(rotateCameraAct, &QAction::toggled, this, &MainWindow::setRotateCamera);

    gradientBackgroundAct = new QAction(tr("&Gradient background"), this);
    gradientBackgroundAct->setCheckable(true);
    gradientBackgroundAct->setChecked(ui->sceneWidget->get3DScene()->GetGradientBackground());
    connect(gradientBackgroundAct, &QAction::toggled, this, [this](bool on) {
        ui->sceneWidget->get3DScene()->SetGradientBackground(on);
        forceRendering();
    });

    actorInteractionAct = new QAction(tr("&Move objects with mouse"), this);
    actorInteractionAct->setCheckable(true);
    actorInteractionAct->setStatusTip(tr("The mouse moves the objects instead of the camera (keys A and C)"));
    connect(actorInteractionAct, &QAction::toggled, ui->sceneWidget, &SceneWidget::SetActorInteraction);
    connect(ui->sceneWidget, &SceneWidget::actorInteractionChanged, actorInteractionAct, &QAction::setChecked);

    // Colour maps in the order of C3DScene::SetScalarLookupTableNum
    static const char* colourMaps[] = { QT_TR_NOOP("Rainbow"), QT_TR_NOOP("Blue-skin"), QT_TR_NOOP("Grey-blue"),
        QT_TR_NOOP("Inverse rainbow"), QT_TR_NOOP("Dark grey-golden"), QT_TR_NOOP("Hot"), QT_TR_NOOP("Bone") };
    colourMapGroup = new QActionGroup(this);
    for (int i = 0; i < 7; i++)
    {
        QAction* act = colourMapGroup->addAction(tr(colourMaps[i]));
        act->setCheckable(true);
        act->setData(i);
    }
    connect(colourMapGroup, &QActionGroup::triggered, this, [this](QAction* act) { setColourMap(act->data().toInt()); });

    flipPlaneAct = new QAction(tr("&Flip plane"), this);
    flipPlaneAct->setStatusTip(tr("Flip the cut plane, so the other side is removed"));
    connect(flipPlaneAct, &QAction::triggered, this, [this]() {
        ui->sceneWidget->get3DScene()->FlipPlane();
        forceRendering();
    });

    savePlaneAct = new QAction(tr("Save p&lane..."), this);
    savePlaneAct->setStatusTip(tr("Save the cut plane to a file"));
    connect(savePlaneAct, &QAction::triggered, this, &MainWindow::savePlane);

    loadPlaneAct = new QAction(tr("Load pl&ane..."), this);
    loadPlaneAct->setStatusTip(tr("Load a saved cut plane"));
    connect(loadPlaneAct, &QAction::triggered, this, &MainWindow::loadPlane);

    mirrorObjectAct = new QAction(tr("&Mirror object"), this);
    mirrorObjectAct->setStatusTip(tr("Create a mirrored copy of an object (in the x-direction)"));
    connect(mirrorObjectAct, &QAction::triggered, this, &MainWindow::mirrorObject);

    closeHolesAct = new QAction(tr("Close &holes"), this);
    closeHolesAct->setStatusTip(tr("Create a copy of an object with its holes closed"));
    connect(closeHolesAct, &QAction::triggered, this, &MainWindow::closeHoles);

    animateAct = new QAction(tr("A&nimate..."), this);
    animateAct->setCheckable(true);
    animateAct->setStatusTip(tr("Animate an object along a displacement object (for example a shape mode)"));
    connect(animateAct, &QAction::triggered, this, &MainWindow::setAnimate);

    projectSurfaceAct = new QAction(tr("&Project surface..."), this);
    projectSurfaceAct->setStatusTip(tr("Move the points of one object onto the surface of another"));
    connect(projectSurfaceAct, &QAction::triggered, this, &MainWindow::projectSurface);

    pcaNormalsAct = new QAction(tr("&PCA normals..."), this);
    pcaNormalsAct->setStatusTip(tr("Estimate normals for a point cloud"));
    connect(pcaNormalsAct, &QAction::triggered, this, &MainWindow::pcaNormals);

    normalsFromCameraAct = new QAction(tr("Normals from c&amera"), this);
    normalsFromCameraAct->setStatusTip(tr("Set the normals of an object to point towards the camera"));
    connect(normalsFromCameraAct, &QAction::triggered, this, &MainWindow::normalsFromCamera);

    surfaceValuesAct = new QAction(tr("Surface &values"), this);
    surfaceValuesAct->setStatusTip(tr("Statistics of an object: points, cells and scalar values"));
    connect(surfaceValuesAct, &QAction::triggered, this, [this]() { showSurfaceValues(); });

    scalarThresholdAct = new QAction(tr("Scalar &threshold..."), this);
    scalarThresholdAct->setStatusTip(tr("Keep the points with scalar values in a range"));
    connect(scalarThresholdAct, &QAction::triggered, this, &MainWindow::scalarThreshold);

    scalarFilteringAct = new QAction(tr("Scalar &filtering..."), this);
    scalarFilteringAct->setStatusTip(tr("Smooth the scalar values"));
    connect(scalarFilteringAct, &QAction::triggered, this, &MainWindow::scalarFiltering);

    randomResampleAct = new QAction(tr("&Random point resampling..."), this);
    randomResampleAct->setStatusTip(tr("Create a point cloud with random points on a surface"));
    connect(randomResampleAct, &QAction::triggered, this, &MainWindow::randomResample);

    subsampleAct = new QAction(tr("Point cloud &subsampling..."), this);
    subsampleAct->setStatusTip(tr("Keep a random subset of the points"));
    connect(subsampleAct, &QAction::triggered, this, &MainWindow::subsamplePointCloud);

    remeshAct = new QAction(tr("Re&mesh..."), this);
    remeshAct->setStatusTip(tr("Remesh a surface to a target edge length"));
    connect(remeshAct, &QAction::triggered, this, &MainWindow::remesh);

    showStatusBarAct = new QAction(tr("Status &bar"), this);
    showStatusBarAct->setCheckable(true);
    showStatusBarAct->setChecked(true);
    connect(showStatusBarAct, &QAction::toggled, statusBar(), &QWidget::setVisible);

    openSettingsFolderAct = new QAction(tr("Open &settings folder"), this);
    openSettingsFolderAct->setStatusTip(tr("Open the folder with your settings file (changes apply after a restart)"));
    connect(openSettingsFolderAct, &QAction::triggered, this, &MainWindow::openSettingsFolder);

    compareAct = new QAction(tr("Co&mpare..."), this);
    compareAct->setStatusTip(tr("Distance from one object to another, shown as scalars"));
    connect(compareAct, &QAction::triggered, this, &MainWindow::compareObjects);

    icpAct = new QAction(tr("&ICP alignment..."), this);
    icpAct->setStatusTip(tr("Align one object to another with the iterative closest point algorithm"));
    connect(icpAct, &QAction::triggered, this, &MainWindow::icpAlignment);

    findClosestPointsAct = new QAction(tr("Find c&losest points..."), this);
    findClosestPointsAct->setStatusTip(tr("Keep the points of an object that are closest to another object"));
    connect(findClosestPointsAct, &QAction::triggered, this, &MainWindow::findClosestPoints);

    mergePointsAct = new QAction(tr("Merge poi&nts..."), this);
    mergePointsAct->setStatusTip(tr("Combine the points of two objects into a new point cloud"));
    connect(mergePointsAct, &QAction::triggered, this, &MainWindow::mergePoints);

    mergeAllSetsAct = new QAction(tr("Merge all into &point cloud"), this);
    mergeAllSetsAct->setStatusTip(tr("Merge the points of all objects into one point cloud"));
    connect(mergeAllSetsAct, &QAction::triggered, this, &MainWindow::mergeAllSets);

    aboutAct = new QAction(tr("&About Sumatra"), this);
    aboutAct->setStatusTip(tr("Show version and license information"));
    connect(aboutAct, &QAction::triggered, this, &MainWindow::showAbout);
}

void MainWindow::createMenus()
{
    QMenu* menu = menuBar()->addMenu(tr("&File"));
    menu->addAction(openAct);
    menu->addAction(saveFileAct);
    menu->addAction(exportSceneAct);
    menu->addAction(saveScreenshotAct);
    menu->addSeparator();
    menu->addAction(closeAllAct);
    menu->addSeparator();
    menu->addAction(exitAct);

    menu = menuBar()->addMenu(tr("&View"));
    menu->addAction(showAxesAct);
    menu->addAction(showScalarBarAct);
    menu->addAction(surfaceValuesAct);
    menu->addSeparator();
    QMenu* cameraMenu = menu->addMenu(tr("&Camera"));
    cameraMenu->addActions(cameraViewActs);
    cameraMenu->addSeparator();
    cameraMenu->addAction(saveCameraAct);
    cameraMenu->addAction(loadCameraAct);
    menu->addAction(rotateCameraAct);
    menu->addAction(animateAct);
    menu->addSeparator();
    // Toolbar: the most used actions
    mToolBar = addToolBar(tr("Toolbar"));
    mToolBar->setObjectName(QStringLiteral("mainToolBar"));
    openAct->setIcon(style()->standardIcon(QStyle::SP_DialogOpenButton));
    saveFileAct->setIcon(style()->standardIcon(QStyle::SP_DialogSaveButton));
    mToolBar->setToolButtonStyle(Qt::ToolButtonTextBesideIcon);
    mToolBar->addAction(openAct);
    mToolBar->addAction(saveFileAct);
    mToolBar->addSeparator();
    mToolBar->addAction(optionsObjectPropAct);
    mToolBar->addAction(surfaceValuesAct);
    mToolBar->addSeparator();
    mToolBar->addAction(actorInteractionAct);
    mToolBar->addAction(CutWithPlaneAct);
    mToolBar->addSeparator();
    mToolBar->addActions(cameraViewActs);
    QAction* toolBarAct = mToolBar->toggleViewAction();
    toolBarAct->setText(tr("&Toolbar"));
    menu->addAction(toolBarAct);
    menu->addAction(showStatusBarAct);

    menu = menuBar()->addMenu(tr("&Create"));
    menu->addAction(createPrimitiveAct);

    menu = menuBar()->addMenu(tr("&Options"));
    menu->addAction(optionsObjectPropAct);
    menu->addAction(actorInteractionAct);
    menu->addSeparator();
    menu->addAction(ChooseBackgroundColorAct);
    menu->addAction(gradientBackgroundAct);
    QMenu* colourMenu = menu->addMenu(tr("Colour &map"));
    colourMenu->addActions(colourMapGroup->actions());
    menu->addSeparator();
    menu->addAction(openSettingsFolderAct);

    menu = menuBar()->addMenu(tr("&Manipulate"));
    menu->addAction(CutWithPlaneAct);
    menu->addAction(flipPlaneAct);
    menu->addAction(savePlaneAct);
    menu->addAction(loadPlaneAct);
    menu->addAction(undoManipulateAct);
    menu->addSeparator();
    menu->addAction(annotateWithSphereAct);
    menu->addAction(setMarkerSphereValueAct);

    menu = menuBar()->addMenu(tr("&Process"));
    menu->addAction(ProcessComputeNormalsAct);
    menu->addAction(visualizeNormalsAct);
    menu->addAction(normalsFromCameraAct);
    menu->addAction(pcaNormalsAct);
    menu->addSeparator();
    menu->addAction(ProcessDecimateAct);
    menu->addAction(ProcessSubdivideAct);
    menu->addAction(ProcessSmoothAct);
    menu->addAction(closeHolesAct);
    menu->addAction(mirrorObjectAct);
    menu->addAction(remeshAct);
    menu->addSeparator();
    QMenu* scalarsMenu = menu->addMenu(tr("Sca&lars"));
    scalarsMenu->addAction(scalarThresholdAct);
    scalarsMenu->addAction(scalarFilteringAct);
    QMenu* pointsMenu = menu->addMenu(tr("Point clou&ds"));
    pointsMenu->addAction(randomResampleAct);
    pointsMenu->addAction(subsampleAct);
    menu->addSeparator();
    menu->addAction(visualizeFeatureEdgesAct);
    menu->addAction(computeConnectivityAct);
    menu->addSeparator();
    menu->addAction(compareAct);
    menu->addAction(icpAct);
    menu->addAction(findClosestPointsAct);
    menu->addAction(projectSurfaceAct);
    menu->addAction(mergePointsAct);
    menu->addAction(mergeAllSetsAct);

    menu = menuBar()->addMenu(tr("&Help"));
    menu->addAction(aboutAct);

    // Colour map from the settings file
    int colourMap = mSettings->mColorbarType;
    if (colourMap < 0 || colourMap >= colourMapGroup->actions().size())
        colourMap = 0;
    setColourMap(colourMap);

    updateEnabledActions();
}

void MainWindow::updateEnabledActions()
{
    bool anyObjects = (ui->sceneWidget->get3DScene()->GetNumberOfSurfaces() > 0);
    saveFileAct->setEnabled(anyObjects);
    ProcessComputeNormalsAct->setEnabled(anyObjects);
    ProcessDecimateAct->setEnabled(anyObjects);
    ProcessSubdivideAct->setEnabled(anyObjects);
    ProcessSmoothAct->setEnabled(anyObjects);
    visualizeNormalsAct->setEnabled(anyObjects);
    visualizeFeatureEdgesAct->setEnabled(anyObjects);
    computeConnectivityAct->setEnabled(anyObjects);
    CutWithPlaneAct->setEnabled(anyObjects);
    undoManipulateAct->setEnabled(anyObjects);
    annotateWithSphereAct->setEnabled(anyObjects);
    setMarkerSphereValueAct->setEnabled(anyObjects);
    optionsObjectPropAct->setEnabled(anyObjects);
    showScalarBarAct->setChecked(ui->sceneWidget->get3DScene()->GetScalarBarVisible());
    closeAllAct->setEnabled(anyObjects);
    mirrorObjectAct->setEnabled(anyObjects);
    closeHolesAct->setEnabled(anyObjects);
    normalsFromCameraAct->setEnabled(anyObjects);
    mergeAllSetsAct->setEnabled(anyObjects);
    surfaceValuesAct->setEnabled(anyObjects);
    scalarThresholdAct->setEnabled(anyObjects);
    scalarFilteringAct->setEnabled(anyObjects);
    randomResampleAct->setEnabled(anyObjects);
    subsampleAct->setEnabled(anyObjects);
    remeshAct->setEnabled(anyObjects);
    if (mSurfaceValuesDlg && mSurfaceValuesDlg->isVisible())
        mSurfaceValuesDlg->showObject();

    // Operations on two objects
    const bool twoObjects = ui->sceneWidget->get3DScene()->GetNumberOfSurfaces() > 1;
    compareAct->setEnabled(twoObjects);
    icpAct->setEnabled(twoObjects);
    findClosestPointsAct->setEnabled(twoObjects);
    mergePointsAct->setEnabled(twoObjects);
    projectSurfaceAct->setEnabled(twoObjects);
    animateAct->setEnabled(twoObjects || animateAct->isChecked());
    pcaNormalsAct->setEnabled(anyObjects);

    // Plane operations need an active cut plane
    const bool planeActive = ui->sceneWidget->GetWidgetManipulateObject() != -1;
    flipPlaneAct->setEnabled(planeActive);
    savePlaneAct->setEnabled(planeActive);
    loadPlaneAct->setEnabled(planeActive);
}

void MainWindow::dragEnterEvent(QDragEnterEvent* event)
{
    event->acceptProposedAction();
}

void MainWindow::dropEvent(QDropEvent* event)
{
    const QMimeData* mimeData = event->mimeData();

    // check for our needed mime type, here a file or a list of files
    if (mimeData->hasUrls())
    {
        QList<QUrl> urlList = mimeData->urls();

        // extract the local paths of the files
        for (int i = 0; i < urlList.size(); i++)
        {
            openFile(urlList.at(i).toLocalFile());
        }
    }    
}

void MainWindow::showAbout()
{
    namespace v = sumatra::version;
    const QString text = tr(
        "<h3>Sumatra %1</h3>"
        "<p>%2</p>"
        "<p>Build: %3 (%4)<br>"
        "Qt %5, VTK %6</p>"
        "<p>Graphics: %8<br>"
        "Settings: %9</p>"
        "<p>Copyright &copy; Rasmus R. Paulsen, DTU Compute.<br>"
        "Released under the MIT License.</p>"
        "<p><a href=\"%7\">%7</a></p>")
        .arg(QString::fromLatin1(v::string),
             QString::fromLatin1(v::description),
             QString::fromLatin1(v::describe),
             QString::fromLatin1(v::buildDate),
             QString::fromLatin1(qVersion()),
             QString::fromLatin1(vtkVersion::GetVTKVersion()),
             QString::fromLatin1(v::homepage))
        .arg(ui->sceneWidget->OpenGLInfo().toHtmlEscaped(),
             QDir::toNativeSeparators(mSettings->SettingsFileUsed()).toHtmlEscaped());
    QMessageBox::about(this, tr("About Sumatra"), text);
}

void MainWindow::closeAll()
{
    // Stop the plane and sphere tools first: they refer to objects
    if (ui->sceneWidget->GetWidgetManipulateObject() != -1)
    {
        ui->sceneWidget->SetWidgetManipulateObject(-1);
        CutWithPlaneAct->setChecked(false);
    }
    if (ui->sceneWidget->GetSphereWidgetManipulateObject() != -1)
    {
        ui->sceneWidget->SetSphereWidgetManipulateObject(-1);
        annotateWithSphereAct->setChecked(false);
    }
    if (mObjectPropsDlg)
        mObjectPropsDlg->hide();

    ui->sceneWidget->get3DScene()->RemoveAllSurfaces();
    forceRendering();
}

void MainWindow::saveScreenshot()
{
    const QString fileName = QFileDialog::getSaveFileName(this, tr("Save screenshot"), QString(),
        tr("PNG image (*.png);;JPEG image (*.jpg);;BMP image (*.bmp);;TIFF image (*.tif)"));
    if (fileName.isEmpty())
        return;

    if (!ui->sceneWidget->SaveScreenshot(fileName.toStdString()))
        QMessageBox::warning(this, tr("Sumatra"), tr("Could not save the screenshot to %1").arg(fileName));
    else
        updateStatusBarMessage(tr("Saved: ") + fileName);
}

void MainWindow::saveCamera()
{
    const QString fileName = QFileDialog::getSaveFileName(this, tr("Save camera"), QString(),
        tr("Sumatra camera (*.json);;All files (*.*)"));
    if (fileName.isEmpty())
        return;

    if (!ui->sceneWidget->get3DScene()->SaveCamera(fileName.toStdString()))
        QMessageBox::warning(this, tr("Sumatra"), tr("Could not save the camera to %1").arg(fileName));
}

void MainWindow::loadCamera()
{
    const QString fileName = QFileDialog::getOpenFileName(this, tr("Load camera"), QString(),
        tr("Sumatra camera (*.json);;All files (*.*)"));
    if (fileName.isEmpty())
        return;

    if (ui->sceneWidget->get3DScene()->LoadCamera(fileName.toStdString()))
        forceRendering();
}

void MainWindow::setRotateCamera(bool on)
{
    if (!mRotateTimer)
    {
        mRotateTimer = new QTimer(this);
        connect(mRotateTimer, &QTimer::timeout, this, [this]() {
            ui->sceneWidget->get3DScene()->RotateCamera();
            ui->sceneWidget->ForceRender();
        });
    }
    if (on)
        mRotateTimer->start(1000 / 30);
    else
        mRotateTimer->stop();
}

void MainWindow::setColourMap(int num)
{
    const QList<QAction*> acts = colourMapGroup->actions();
    if (num >= 0 && num < acts.size())
        acts[num]->setChecked(true);

    ui->sceneWidget->get3DScene()->SetScalarLookupTableNum(num);
    forceRendering();
}

void MainWindow::savePlane()
{
    const QString fileName = QFileDialog::getSaveFileName(this, tr("Save plane"), QString(),
        tr("VTK file (*.vtk);;All files (*.*)"));
    if (fileName.isEmpty())
        return;

    if (!ui->sceneWidget->get3DScene()->SavePlane(fileName.toStdString()))
        QMessageBox::warning(this, tr("Sumatra"), tr("Could not save the plane to %1").arg(fileName));
}

void MainWindow::loadPlane()
{
    const QString fileName = QFileDialog::getOpenFileName(this, tr("Load plane"), QString(),
        tr("VTK file (*.vtk);;All files (*.*)"));
    if (fileName.isEmpty())
        return;

    if (!ui->sceneWidget->get3DScene()->LoadPlane(fileName.toStdString()))
        QMessageBox::warning(this, tr("Sumatra"), tr("%1 is not a plane saved by Sumatra").arg(fileName));
    forceRendering();
}

void MainWindow::mirrorObject()
{
    const int idx = selectObjectDialog();
    if (idx == -1)
        return;

    ui->sceneWidget->get3DScene()->FlipObject(idx, false);
    forceRendering();
}

void MainWindow::closeHoles()
{
    const int idx = selectObjectDialog();
    if (idx == -1)
        return;

    ui->sceneWidget->get3DScene()->CloseHoles(idx, false);
    forceRendering();
}

void MainWindow::normalsFromCamera()
{
    const int idx = selectObjectDialog();
    if (idx == -1)
        return;

    ui->sceneWidget->get3DScene()->NormalsFromCamera(idx);
    updateStatusBarMessage(tr("Normals now point towards the camera"));
    forceRendering();
}

void MainWindow::mergeAllSets()
{
    ui->sceneWidget->get3DScene()->MergeAllSets();
    forceRendering();
}

void MainWindow::compareObjects()
{
    C3DScene* scene = ui->sceneWidget->get3DScene();
    CompareDlg dlg(scene, this);
    if (!dlg.exec())
        return;

    const bool ok = scene->DoCompare(dlg.sourceId(), dlg.targetId(), dlg.signedDistance(), dlg.replaceSource(), dlg.excludeEdgePoints());
    if (ok)
    {
        scene->SetScalarBarVisible(true);
        updateStatusBarMessage(tr("Distances are shown as scalars on the result"));
    }
    if (mObjectPropsDlg)
        mObjectPropsDlg->FullUpdate();
    forceRendering();
    if (ok)
        showSurfaceValues(dlg.replaceSource() ? dlg.sourceId() : scene->GetNumberOfSurfaces() - 1);
}

void MainWindow::icpAlignment()
{
    C3DScene* scene = ui->sceneWidget->get3DScene();
    ICPDlg dlg(scene, this);
    if (!dlg.exec())
        return;

    CICPParameters parms;
    dlg.getParameters(parms);
    QApplication::setOverrideCursor(Qt::WaitCursor);
    const bool ok = scene->DoICPAlignment(parms);
    QApplication::restoreOverrideCursor();
    if (ok && parms.CalculateRegErrors)
        scene->SetScalarBarVisible(true);
    if (mObjectPropsDlg)
        mObjectPropsDlg->FullUpdate();
    forceRendering();
    if (ok)
        showSurfaceValues(parms.ApplyTransformTo == CICPParameters::eSource ? int(parms.SourceID) : scene->GetNumberOfSurfaces() - 1);
}

void MainWindow::findClosestPoints()
{
    C3DScene* scene = ui->sceneWidget->get3DScene();
    FindClosestPointsDlg dlg(scene, this);
    if (!dlg.exec())
        return;

    scene->FindClosestPoints(dlg.sourceId(), dlg.targetId(), dlg.replaceSource(), dlg.maximumDistance());
    if (mObjectPropsDlg)
        mObjectPropsDlg->FullUpdate();
    forceRendering();
}

void MainWindow::mergePoints()
{
    C3DScene* scene = ui->sceneWidget->get3DScene();
    MergePointsDlg dlg(scene, this);
    if (!dlg.exec())
        return;

    scene->DoMerge(dlg.sourceId(), dlg.targetId());
    if (mObjectPropsDlg)
        mObjectPropsDlg->FullUpdate();
    forceRendering();
}

void MainWindow::openSettingsFolder()
{
    QString file = mSettings->SettingsFileUsed();
    if (file.isEmpty())
        file = CSumatraSettings::UserSettingsFile();
    const QString folder = QFileInfo(file).absolutePath();
    QDir().mkpath(folder);
    if (!QDesktopServices::openUrl(QUrl::fromLocalFile(folder)))
        QMessageBox::information(this, tr("Sumatra settings"),
            tr("Your settings file is:\n%1").arg(QDir::toNativeSeparators(file)));
    else
        updateStatusBarMessage(tr("Edit SumatraSettings.json and restart Sumatra to apply the changes"));
}

void MainWindow::showSurfaceValues(int id)
{
    if (!mSurfaceValuesDlg)
        mSurfaceValuesDlg = new SurfaceValuesDlg(ui->sceneWidget->get3DScene(), this);
    mSurfaceValuesDlg->showObject(id);
    mSurfaceValuesDlg->show();
    mSurfaceValuesDlg->raise();
}

namespace
{
//! Run a scene operation with a wait cursor
template <typename F>
void busy(F f)
{
    QApplication::setOverrideCursor(Qt::WaitCursor);
    f();
    QApplication::restoreOverrideCursor();
}
} // namespace

void MainWindow::scalarThreshold()
{
    ScalarThresholdDlg dlg(ui->sceneWidget->get3DScene(), this);
    if (!dlg.exec())
        return;
    ui->sceneWidget->get3DScene()->ScalarThreshold(dlg.objectId(), dlg.replaceSource(), dlg.low(), dlg.high());
    forceRendering();
}

void MainWindow::scalarFiltering()
{
    ScalarFilterDlg dlg(ui->sceneWidget->get3DScene(), this);
    if (!dlg.exec())
        return;
    busy([&]() { ui->sceneWidget->get3DScene()->ScalarFiltering(dlg.objectId(), dlg.replaceSource(), dlg.radius()); });
    forceRendering();
}

void MainWindow::randomResample()
{
    RandomResampleDlg dlg(ui->sceneWidget->get3DScene(), this);
    if (!dlg.exec())
        return;
    busy([&]() { ui->sceneWidget->get3DScene()->RandomResample(dlg.objectId(), dlg.replaceSource(), dlg.numberOfPoints(), dlg.copyNormals()); });
    forceRendering();
}

void MainWindow::subsamplePointCloud()
{
    SubsamplePointCloudDlg dlg(ui->sceneWidget->get3DScene(), this);
    if (!dlg.exec())
        return;
    ui->sceneWidget->get3DScene()->SubSamplePointCloud(dlg.objectId(), dlg.replaceSource(), dlg.numberOfPoints());
    forceRendering();
}

void MainWindow::remesh()
{
    RemeshDlg dlg(ui->sceneWidget->get3DScene(), this);
    if (!dlg.exec())
        return;
    busy([&]() { ui->sceneWidget->get3DScene()->DoRemesh(dlg.objectId(), dlg.replaceSource(), dlg.scalarTargetLengths(), dlg.targetLength()); });
    forceRendering();
}

void MainWindow::projectSurface()
{
    C3DScene* scene = ui->sceneWidget->get3DScene();
    ProjectSurfaceDlg dlg(scene, this);
    if (!dlg.exec())
        return;
    busy([&]() { scene->DoProjectSurface(dlg.sourceId(), dlg.targetId(), dlg.createDisplacement(), dlg.replaceSource()); });
    if (mObjectPropsDlg)
        mObjectPropsDlg->FullUpdate();
    forceRendering();
}

void MainWindow::pcaNormals()
{
    C3DScene* scene = ui->sceneWidget->get3DScene();
    PCANormalsDlg dlg(scene, this);
    if (!dlg.exec())
        return;
    bool ok = false;
    busy([&]() {
        ok = scene->CalculatePCANormals(dlg.objectId(), dlg.replaceSource(), dlg.neighbours(),
            static_cast<C3DScene::NormalOrientation>(dlg.orientation()), dlg.flipNormals());
    });
    if (ok && dlg.showNormals())
        scene->VisualiseNormals(dlg.replaceSource() ? dlg.objectId() : scene->GetNumberOfSurfaces() - 1, false);
    forceRendering();
}

void MainWindow::setAnimate(bool on)
{
    C3DScene* scene = ui->sceneWidget->get3DScene();
    if (!on)
    {
        if (mAnimateTimer)
            mAnimateTimer->stop();
        for (unsigned int id : mAnimation.hidden)
        {
            if (id < static_cast<unsigned int>(scene->GetNumberOfSurfaces()))
                scene->GetActor(id)->VisibilityOn();
        }
        mAnimation.hidden.clear();
        if (!mAnimation.frameFolder.isEmpty() && mAnimation.frame > 0)
        {
            updateStatusBarMessage(tr("Saved %1 frames in %2").arg(mAnimation.frame)
                .arg(QDir::toNativeSeparators(mAnimation.frameFolder)));
        }
        mAnimation.frameFolder.clear();
        animateAct->setChecked(false);
        forceRendering();
        return;
    }

    AnimateDlg dlg(scene, this);
    if (!dlg.exec())
    {
        animateAct->setChecked(false);
        return;
    }
    vtkPolyData* source = scene->GetPolyData(dlg.sourceId());
    vtkPolyData* displacement = scene->GetPolyData(dlg.targetId());
    if (!source || !displacement || dlg.sourceId() == dlg.targetId() ||
        source->GetNumberOfPoints() != displacement->GetNumberOfPoints())
    {
        QMessageBox::warning(this, tr("Animate"),
            tr("The source and the displacement object must be different objects with the same number of points."));
        animateAct->setChecked(false);
        return;
    }
    mAnimation.frameFolder = dlg.frameFolder();
    if (!mAnimation.frameFolder.isEmpty() && !QDir().mkpath(mAnimation.frameFolder))
    {
        QMessageBox::warning(this, tr("Animate"), tr("Could not create the folder %1").arg(mAnimation.frameFolder));
        mAnimation.frameFolder.clear();
        animateAct->setChecked(false);
        return;
    }

    mAnimation.source = dlg.sourceId();
    mAnimation.displacement = dlg.targetId();
    mAnimation.target = 100000000; // Animate creates the animated object
    scene->Animate(mAnimation.source, mAnimation.displacement, mAnimation.target, 0);
    mAnimation.function = std::make_unique<CAnimationFunction>(
        static_cast<CAnimationFunction::Type>(dlg.behaviour()), dlg.stepsPerCycle(), dlg.amplitude());
    mAnimation.frame = 0;
    mAnimation.hidden.clear();
    if (dlg.hideOtherObjects())
    {
        for (int i = 0; i < scene->GetNumberOfSurfaces(); i++)
        {
            if (static_cast<unsigned int>(i) != mAnimation.target && scene->GetActor(i)->GetVisibility())
            {
                scene->GetActor(i)->VisibilityOff();
                mAnimation.hidden.push_back(i);
            }
        }
    }
    if (mObjectPropsDlg)
        mObjectPropsDlg->FullUpdate();

    if (!mAnimateTimer)
    {
        mAnimateTimer = new QTimer(this);
        connect(mAnimateTimer, &QTimer::timeout, this, [this]() {
            C3DScene* scene = ui->sceneWidget->get3DScene();
            // Stop if objects were closed meanwhile
            const unsigned int n = scene->GetNumberOfSurfaces();
            if (mAnimation.target >= n || mAnimation.source >= n || mAnimation.displacement >= n)
            {
                setAnimate(false);
                return;
            }
            scene->Animate(mAnimation.source, mAnimation.displacement, mAnimation.target, mAnimation.function->next());
            ui->sceneWidget->ForceRender();
            if (!mAnimation.frameFolder.isEmpty())
            {
                const QString file = QStringLiteral("%1/frame_%2.png").arg(mAnimation.frameFolder)
                    .arg(mAnimation.frame++, 4, 10, QLatin1Char('0'));
                if (!ui->sceneWidget->SaveScreenshot(file.toStdString()) || mAnimation.function->cycleDone())
                    setAnimate(false); // one cycle saved (or saving failed): stop
            }
        });
    }
    mAnimateTimer->start(1000 / 30);
    updateStatusBarMessage(tr("Animating; choose View > Animate again to stop"));
}
