#ifndef MAINWINDOW_H
#define MAINWINDOW_H

#include <QMainWindow>
#include <QDragEnterEvent>
#include <QString>
#include <QActionGroup>
#include <QTimer>
#include <memory>
#include <vector>
#include <QToolBar>
#include "objectpropertiesdlg.h"
#include "SumatraSettings.h"

namespace Ui {
class MainWindow;
}

class MainWindow : public QMainWindow
{
    Q_OBJECT

public:
    explicit MainWindow(QWidget *parent = nullptr);
    ~MainWindow();

    void openFile(const QString& fileName);
    //! Open several files; if the scene was empty, the view then shows all of them
    void openFiles(const QStringList& fileNames);

private slots:
    int selectObjectDialog();
    void showOpenFileDialog();
    void processComputeNormals();
    void processDecimate();
    void processSubdivide();
    void processSmooth();
    void showObjectProperties();
    void forceRendering();
    void ChooseBackgroundColor();
    void CutWithPlane();
    void undoManipulate();
    void annotateWithSphere();
    void updateStatusBarMessage(const QString& str);
    void showSaveFileDialog();
    void showAxes();
    void showScalarBar();
    void setMarkerSphereValue();
    void visualizeNormals();
    void visualizeFeatureEdges();
    void computeConnectivity();
    void createPrimitive();
    void exportScene();
    void showAbout();
    void showMouseKeyboardHelp();
    void closeAll();
    void saveScreenshot();
    void saveCamera();
    void loadCamera();
    void setRotateCamera(bool on);
    void setAnimate(bool on);
    void projectSurface();
    void pcaNormals();
    void setColourMap(int num);
    void savePlane();
    void loadPlane();
    void mirrorObject();
    void closeHoles();
    void normalsFromCamera();
    void mergeAllSets();
    void compareObjects();
    void icpAlignment();
    void findClosestPoints();
    void mergePoints();
    void openSettingsFolder();
    void showSurfaceValues(int id = -1);
    void scalarThreshold();
    void scalarFiltering();
    void randomResample();
    void subsamplePointCloud();
    void remesh();

protected:
    void dropEvent(QDropEvent* event);
    void dragEnterEvent(QDragEnterEvent* event);

private:
    Ui::MainWindow *ui;

    CSumatraSettings *mSettings = NULL;

private:
    void createActions();
    void createMenus();

    void updateEnabledActions();

    ObjectPropertiesDlg* mObjectPropsDlg = NULL;

    // Status bare message
    QString statusMessage = tr("Welcome to the Surface Manipulation and Transformation Toolkit (Sumatra)");

    QAction* openAct;
    QAction* saveFileAct;
    QAction* exportSceneAct;
    QAction* ProcessComputeNormalsAct;
    QAction* ProcessDecimateAct;
    QAction* ProcessSubdivideAct;
    QAction* ProcessSmoothAct;
    QAction* optionsObjectPropAct;
    QAction* ChooseBackgroundColorAct;
    QAction* CutWithPlaneAct;
    QAction* undoManipulateAct;
    QAction* annotateWithSphereAct;
    QAction* showAxesAct;
    QAction* showScalarBarAct;
    QAction* setMarkerSphereValueAct;
    QAction* visualizeNormalsAct;
    QAction* visualizeFeatureEdgesAct;
    QAction* computeConnectivityAct;
    QAction* createPrimitiveAct;
    QAction* aboutAct;
    QAction* closeAllAct;
    QAction* saveScreenshotAct;
    QAction* exitAct;
    QList<QAction*> cameraViewActs;
    QAction* saveCameraAct;
    QAction* loadCameraAct;
    QAction* rotateCameraAct;
    QAction* gradientBackgroundAct;
    QActionGroup* mouseModeGroup;
    QAction* mouseCameraAct;
    QAction* mouseObjectsAct;
    QAction* resetViewAct;
    QAction* mouseKeyboardHelpAct;
    QAction* clearRecentAct = nullptr;
    QList<QAction*> recentFileActs;
    static constexpr int MaxRecentFiles = 10;
    class QLabel* mMouseModeLabel = nullptr;
    QStringList readRecentFiles() const;
    void writeRecentFiles(const QStringList& files);
    void updateRecentFileActions();
    QActionGroup* colourMapGroup;
    QAction* flipPlaneAct;
    QAction* savePlaneAct;
    QAction* loadPlaneAct;
    QAction* mirrorObjectAct;
    QAction* closeHolesAct;
    QAction* normalsFromCameraAct;
    QAction* mergeAllSetsAct;
    QAction* compareAct;
    QAction* icpAct;
    QAction* findClosestPointsAct;
    QAction* mergePointsAct;
    QAction* openSettingsFolderAct;
    QAction* surfaceValuesAct;
    QAction* scalarThresholdAct;
    QAction* scalarFilteringAct;
    QAction* randomResampleAct;
    QAction* subsampleAct;
    QAction* remeshAct;
    QAction* showStatusBarAct;
    QToolBar* mToolBar = nullptr;
    class SurfaceValuesDlg* mSurfaceValuesDlg = nullptr;

    QTimer* mRotateTimer = nullptr;
    QAction* animateAct;
    QAction* projectSurfaceAct;
    QAction* pcaNormalsAct;
    //! Animate: timer, objects, weight function and frames being saved
    QTimer* mAnimateTimer = nullptr;
    struct Animation
    {
        unsigned int source = 0;
        unsigned int displacement = 0;
        unsigned int target = 0;
        std::unique_ptr<class CAnimationFunction> function;
        std::vector<unsigned int> hidden; //!< objects hidden while animating
        QString frameFolder;              //!< empty: no frames saved
        int frame = 0;
    } mAnimation;
};

#endif // MAINWINDOW_H
