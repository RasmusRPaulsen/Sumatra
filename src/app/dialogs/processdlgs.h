#ifndef PROCESSDLGS_H
#define PROCESSDLGS_H

// Dialogs for operations on two objects (a source and a target):
// compare, ICP alignment, find closest points and merge points.

#include <QDialog>

class QCheckBox;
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

#endif // PROCESSDLGS_H
