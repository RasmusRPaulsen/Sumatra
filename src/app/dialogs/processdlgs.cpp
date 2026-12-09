#include "processdlgs.h"

#include <QButtonGroup>
#include <QCheckBox>
#include <QComboBox>
#include <QDialogButtonBox>
#include <QDoubleSpinBox>
#include <QFormLayout>
#include <QLabel>
#include <QRadioButton>
#include <QSpinBox>
#include <QVBoxLayout>

#include "3DScene.h"
#include "Process3DData.h"

// ---------------------------------------------------------------------------
// TwoObjectDlg

TwoObjectDlg::TwoObjectDlg(C3DScene* scene, const QString& title, const QString& sourceLabel,
    const QString& targetLabel, QWidget* parent)
    : QDialog(parent), mScene(scene)
{
    setWindowTitle(title);

    auto* layout = new QVBoxLayout(this);
    mForm = new QFormLayout;
    layout->addLayout(mForm);

    mSource = createObjectCombo();
    mTarget = createObjectCombo();
    // Different objects by default
    if (mTarget->count() > 1)
        mTarget->setCurrentIndex(1);
    mForm->addRow(sourceLabel, mSource);
    mForm->addRow(targetLabel, mTarget);

    auto* buttons = new QDialogButtonBox(QDialogButtonBox::Ok | QDialogButtonBox::Cancel);
    connect(buttons, &QDialogButtonBox::accepted, this, &QDialog::accept);
    connect(buttons, &QDialogButtonBox::rejected, this, &QDialog::reject);
    layout->addWidget(buttons);
}

QComboBox* TwoObjectDlg::createObjectCombo() const
{
    auto* combo = new QComboBox;
    for (int i = 0; i < mScene->GetNumberOfSurfaces(); i++)
    {
        combo->addItem(QStringLiteral("%1 : %2").arg(i + 1, 3, 10, QLatin1Char('0'))
            .arg(QString::fromStdString(mScene->GetSurfaceShortName(i))));
    }
    return combo;
}

void TwoObjectDlg::setDescription(const QString& text)
{
    auto* label = new QLabel(text);
    label->setWordWrap(true);
    static_cast<QVBoxLayout*>(layout())->insertWidget(0, label);
}

int TwoObjectDlg::sourceId() const
{
    return mSource->currentIndex();
}

int TwoObjectDlg::targetId() const
{
    return mTarget->currentIndex();
}

// ---------------------------------------------------------------------------
// CompareDlg

CompareDlg::CompareDlg(C3DScene* scene, QWidget* parent)
    : TwoObjectDlg(scene, tr("Compare"), tr("Source object:"), tr("Target object:"), parent)
{
    setDescription(tr("Computes the distance from each point of the source to the target surface. "
        "The distances are stored as scalars and shown with the colour map."));

    mSigned = new QCheckBox(tr("Signed distance (sign from the target normals)"));
    mExcludeEdges = new QCheckBox(tr("Exclude edge points (target must be a triangulated surface)"));
    mReplace = new QCheckBox(tr("Replace source with the result"));
    form()->addRow(mSigned);
    form()->addRow(mExcludeEdges);
    form()->addRow(mReplace);
}

bool CompareDlg::signedDistance() const { return mSigned->isChecked(); }
bool CompareDlg::replaceSource() const { return mReplace->isChecked(); }
bool CompareDlg::excludeEdgePoints() const { return mExcludeEdges->isChecked(); }

// ---------------------------------------------------------------------------
// ICPDlg

ICPDlg::ICPDlg(C3DScene* scene, QWidget* parent)
    : TwoObjectDlg(scene, tr("ICP alignment"), tr("Source object (moved):"), tr("Target object (fixed):"), parent)
{
    setDescription(tr("Aligns the source to the target with the iterative closest point (ICP) algorithm "
        "(rigid transformation)."));

    // Defaults from the parameter class, as in the original Sumatra
    const CICPParameters defaults;

    mApplySource = new QRadioButton(tr("Source object"));
    mApplyCopy = new QRadioButton(tr("Copy of the source object"));
    mApplyOther = new QRadioButton(tr("Other object:"));
    mApplyCopy->setChecked(true);
    auto* group = new QButtonGroup(this);
    group->addButton(mApplySource);
    group->addButton(mApplyCopy);
    group->addButton(mApplyOther);
    mOther = createObjectCombo();
    mOther->setEnabled(false);
    connect(mApplyOther, &QRadioButton::toggled, mOther, &QWidget::setEnabled);

    auto* applyBox = new QVBoxLayout;
    applyBox->addWidget(mApplySource);
    applyBox->addWidget(mApplyCopy);
    auto* otherRow = new QHBoxLayout;
    otherRow->addWidget(mApplyOther);
    otherRow->addWidget(mOther, 1);
    applyBox->addLayout(otherRow);
    form()->addRow(tr("Apply transform to:"), applyBox);

    mMatchCentroids = new QCheckBox(tr("Start by matching centroids"));
    mMatchCentroids->setChecked(defaults.MatchCentroids);
    form()->addRow(mMatchCentroids);

    mMaxLandmarks = new QSpinBox;
    mMaxLandmarks->setRange(3, 100000000);
    mMaxLandmarks->setValue(defaults.MaxLandmarks);
    form()->addRow(tr("Maximum number of landmarks:"), mMaxLandmarks);

    mMaxIterations = new QSpinBox;
    mMaxIterations->setRange(1, 100000);
    mMaxIterations->setValue(defaults.MaxIterations);
    form()->addRow(tr("Maximum number of iterations:"), mMaxIterations);

    mMaxMeanError = new QDoubleSpinBox;
    mMaxMeanError->setDecimals(6);
    mMaxMeanError->setRange(0, 1e9);
    mMaxMeanError->setValue(defaults.MaxMeanDistance);
    form()->addRow(tr("Maximum mean error:"), mMaxMeanError);

    mExcludeEdges = new QCheckBox(tr("Exclude edge points (target must be a triangulated surface)"));
    mExcludeEdges->setChecked(defaults.ExcludeEdgePoints);
    form()->addRow(mExcludeEdges);

    mCalculateErrors = new QCheckBox(tr("Calculate registration errors (overwrites the scalars of the result)"));
    mCalculateErrors->setChecked(defaults.CalculateRegErrors);
    form()->addRow(mCalculateErrors);

    mSigned = new QCheckBox(tr("Signed registration errors"));
    mSigned->setChecked(defaults.SignedDistance);
    mSigned->setEnabled(mCalculateErrors->isChecked());
    connect(mCalculateErrors, &QCheckBox::toggled, mSigned, &QWidget::setEnabled);
    form()->addRow(mSigned);
}

void ICPDlg::getParameters(CICPParameters& parms) const
{
    parms.SourceID = sourceId();
    parms.TargetID = targetId();
    parms.transSurfaceID = mOther->currentIndex();
    if (mApplySource->isChecked())
        parms.ApplyTransformTo = CICPParameters::eSource;
    else if (mApplyOther->isChecked())
        parms.ApplyTransformTo = CICPParameters::eOtherSurface;
    else
        parms.ApplyTransformTo = CICPParameters::eSourceCopy;
    parms.MatchCentroids = mMatchCentroids->isChecked();
    parms.MaxLandmarks = mMaxLandmarks->value();
    parms.MaxIterations = mMaxIterations->value();
    parms.MaxMeanDistance = mMaxMeanError->value();
    parms.ExcludeEdgePoints = mExcludeEdges->isChecked();
    parms.CalculateRegErrors = mCalculateErrors->isChecked();
    parms.SignedDistance = mSigned->isChecked();
}

// ---------------------------------------------------------------------------
// FindClosestPointsDlg

FindClosestPointsDlg::FindClosestPointsDlg(C3DScene* scene, QWidget* parent)
    : TwoObjectDlg(scene, tr("Find closest points"), tr("Source object:"), tr("Target object:"), parent)
{
    setDescription(tr("For each point of the target, finds the closest source point within the maximum "
        "distance. The result contains these source points (and the triangles between them)."));

    mDistance = new QDoubleSpinBox;
    mDistance->setDecimals(6);
    mDistance->setRange(1e-6, 1e9);
    mDistance->setValue(1.0);
    form()->addRow(tr("Maximum distance:"), mDistance);

    mReplace = new QCheckBox(tr("Replace source with the result"));
    form()->addRow(mReplace);
}

double FindClosestPointsDlg::maximumDistance() const { return mDistance->value(); }
bool FindClosestPointsDlg::replaceSource() const { return mReplace->isChecked(); }

// ---------------------------------------------------------------------------
// MergePointsDlg

MergePointsDlg::MergePointsDlg(C3DScene* scene, QWidget* parent)
    : TwoObjectDlg(scene, tr("Merge points"), tr("Point cloud / surface 1:"), tr("Point cloud / surface 2:"), parent)
{
    setDescription(tr("Combines the points of the two objects into a new point cloud. "
        "Triangles and other topology are discarded; normals are kept if both objects have them."));
}
