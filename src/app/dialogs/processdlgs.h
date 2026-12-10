#ifndef PROCESSDLGS_H
#define PROCESSDLGS_H

// Dialogs for the Process menu: operations on one object (scalar threshold and
// filtering, resampling, remeshing), on two objects (compare, ICP, closest points,
// merge points), and the Surface values window.

#include <QDialog>

class QCheckBox;
class QDialogButtonBox;
class QLabel;
class QPlainTextEdit;
class QComboBox;
class QDoubleSpinBox;
class QFormLayout;
class QRadioButton;
class QSpinBox;
class C3DScene;
class CICPParameters;

//! Base dialog: choose a source and a target object; subclasses add their options
class TwoObjectDlg : public QDialog
{
    Q_OBJECT

public:
    TwoObjectDlg(C3DScene* scene, const QString& title, const QString& sourceLabel,
        const QString& targetLabel, QWidget* parent = nullptr);

    int sourceId() const;
    int targetId() const;

protected:
    //! Layout the options are added to (below the object selection)
    QFormLayout* form() const { return mForm; }

    //! Combo box listing the objects of the scene
    QComboBox* createObjectCombo() const;

    //! Text explaining the operation, shown at the top
    void setDescription(const QString& text);

    C3DScene* mScene;

private:
    QFormLayout* mForm;
    QComboBox* mSource;
    QComboBox* mTarget;
};

//! Distance from each point of the source to the target surface, stored as scalars
class CompareDlg : public TwoObjectDlg
{
    Q_OBJECT

public:
    explicit CompareDlg(C3DScene* scene, QWidget* parent = nullptr);

    bool signedDistance() const;
    bool replaceSource() const;
    bool excludeEdgePoints() const;

private:
    QCheckBox* mSigned;
    QCheckBox* mReplace;
    QCheckBox* mExcludeEdges;
};

//! Align the source to the target with the iterative closest point (ICP) algorithm
class ICPDlg : public TwoObjectDlg
{
    Q_OBJECT

public:
    explicit ICPDlg(C3DScene* scene, QWidget* parent = nullptr);

    //! Fill in everything but the surfaces and transforms (set by C3DScene::DoICPAlignment)
    void getParameters(CICPParameters& parms) const;

private:
    QRadioButton* mApplySource;
    QRadioButton* mApplyCopy;
    QRadioButton* mApplyOther;
    QComboBox* mOther;
    QCheckBox* mMatchCentroids;
    QSpinBox* mMaxLandmarks;
    QSpinBox* mMaxIterations;
    QDoubleSpinBox* mMaxMeanError;
    QCheckBox* mExcludeEdges;
    QCheckBox* mCalculateErrors;
    QCheckBox* mSigned;
};

//! Keep the source points that are within a distance of the target
class FindClosestPointsDlg : public TwoObjectDlg
{
    Q_OBJECT

public:
    explicit FindClosestPointsDlg(C3DScene* scene, QWidget* parent = nullptr);

    double maximumDistance() const;
    bool replaceSource() const;

private:
    QDoubleSpinBox* mDistance;
    QCheckBox* mReplace;
};

//! Combine the points of two objects into a new point cloud
class MergePointsDlg : public TwoObjectDlg
{
    Q_OBJECT

public:
    explicit MergePointsDlg(C3DScene* scene, QWidget* parent = nullptr);
};

//! Base dialog: choose one object, optionally replace it with the result
class OneObjectDlg : public QDialog
{
    Q_OBJECT

public:
    OneObjectDlg(C3DScene* scene, const QString& title, const QString& description,
        QWidget* parent = nullptr);

    int objectId() const;
    bool replaceSource() const;

protected:
    QFormLayout* form() const { return mForm; }

    //! Called when another object is chosen; set defaults for it here
    virtual void updateForObject(int id) = 0;

    //! Call at the end of the subclass constructor (adds the replace option, sets defaults)
    void finishLayout();

    //! Enable or disable OK, with a note why
    void setValid(bool valid, const QString& reason = QString());

    bool hasScalars(int id) const;
    long long pointCount(int id) const;

    C3DScene* mScene;

private:
    QFormLayout* mForm;
    QComboBox* mObject;
    QCheckBox* mReplace;
    QLabel* mNote;
    QDialogButtonBox* mButtons;
};

//! Keep the points with scalar values in a range
class ScalarThresholdDlg : public OneObjectDlg
{
    Q_OBJECT

public:
    explicit ScalarThresholdDlg(C3DScene* scene, QWidget* parent = nullptr);
    double low() const;
    double high() const;

protected:
    void updateForObject(int id) override;

private:
    QDoubleSpinBox* mLow;
    QDoubleSpinBox* mHigh;
};

//! Smooth the scalars by averaging in a sphere around each point
class ScalarFilterDlg : public OneObjectDlg
{
    Q_OBJECT

public:
    explicit ScalarFilterDlg(C3DScene* scene, QWidget* parent = nullptr);
    double radius() const;

protected:
    void updateForObject(int id) override;

private:
    QDoubleSpinBox* mRadius;
};

//! Resample a surface with random points (a point cloud)
class RandomResampleDlg : public OneObjectDlg
{
    Q_OBJECT

public:
    explicit RandomResampleDlg(C3DScene* scene, QWidget* parent = nullptr);
    int numberOfPoints() const;
    bool copyNormals() const;

protected:
    void updateForObject(int id) override;

private:
    QSpinBox* mPoints;
    QCheckBox* mNormals;
};

//! Keep a random subset of the points of a point cloud
class SubsamplePointCloudDlg : public OneObjectDlg
{
    Q_OBJECT

public:
    explicit SubsamplePointCloudDlg(C3DScene* scene, QWidget* parent = nullptr);
    int numberOfPoints() const;

protected:
    void updateForObject(int id) override;

private:
    QSpinBox* mPoints;
};

//! Remesh a triangle mesh to a target edge length (GEL)
class RemeshDlg : public OneObjectDlg
{
    Q_OBJECT

public:
    explicit RemeshDlg(C3DScene* scene, QWidget* parent = nullptr);
    double targetLength() const;
    bool scalarTargetLengths() const;

protected:
    void updateForObject(int id) override;

private:
    void estimateLength();

    QDoubleSpinBox* mLength;
    QCheckBox* mUseScalars;
};

//! Statistics of an object: number of points and cells, scalar statistics
/** Not modal: it can stay open while working. */
class SurfaceValuesDlg : public QDialog
{
    Q_OBJECT

public:
    explicit SurfaceValuesDlg(C3DScene* scene, QWidget* parent = nullptr);

    //! Refresh the object list and show the given object (-1: keep the current one)
    void showObject(int id = -1);

private:
    void updateText();

    C3DScene* mScene;
    QComboBox* mObject;
    QPlainTextEdit* mText;
};

//! Move the source points onto the closest points of the target surface
class ProjectSurfaceDlg : public TwoObjectDlg
{
    Q_OBJECT

public:
    explicit ProjectSurfaceDlg(C3DScene* scene, QWidget* parent = nullptr);
    bool createDisplacement() const;
    bool replaceSource() const;

private:
    QCheckBox* mDisplacement;
    QCheckBox* mReplace;
};

//! Animate a surface along a displacement object (for example a shape mode)
class AnimateDlg : public TwoObjectDlg
{
    Q_OBJECT

public:
    explicit AnimateDlg(C3DScene* scene, QWidget* parent = nullptr);
    double amplitude() const;
    int stepsPerCycle() const;
    int behaviour() const; //!< CAnimationFunction::Type as int
    bool hideOtherObjects() const;
    QString frameFolder() const; //!< empty: do not save frames

private:
    QDoubleSpinBox* mAmplitude;
    QSpinBox* mSteps;
    QComboBox* mBehaviour;
    QCheckBox* mHideOthers;
    QCheckBox* mSaveFrames;
    class QLineEdit* mFolder;
};

//! Estimate point normals with local PCA, mainly for point clouds
class PCANormalsDlg : public OneObjectDlg
{
    Q_OBJECT

public:
    explicit PCANormalsDlg(C3DScene* scene, QWidget* parent = nullptr);
    int neighbours() const;
    int orientation() const; //!< C3DScene::NormalOrientation as int
    bool flipNormals() const;
    bool showNormals() const;

protected:
    void updateForObject(int id) override;

private:
    QSpinBox* mNeighbours;
    QComboBox* mOrientation;
    QCheckBox* mFlip;
    QCheckBox* mShow;
};

#endif // PROCESSDLGS_H
