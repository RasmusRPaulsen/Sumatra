#include "processdlgs.h"

#include <QApplication>
#include <QButtonGroup>
#include <QClipboard>
#include <QFontDatabase>
#include <QPlainTextEdit>
#include <QPushButton>
#include <QFileDialog>
#include <QLineEdit>
#include <QDir>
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

#include <vtkPointData.h>
#include <vtkPolyData.h>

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

// ---------------------------------------------------------------------------
// OneObjectDlg

namespace
{
QComboBox* objectCombo(C3DScene* scene)
{
    auto* combo = new QComboBox;
    for (int i = 0; i < scene->GetNumberOfSurfaces(); i++)
    {
        combo->addItem(QStringLiteral("%1 : %2").arg(i + 1, 3, 10, QLatin1Char('0'))
            .arg(QString::fromStdString(scene->GetSurfaceShortName(i))));
    }
    return combo;
}

QDoubleSpinBox* valueSpin(double min, double max, int decimals = 6)
{
    auto* spin = new QDoubleSpinBox;
    spin->setDecimals(decimals);
    spin->setRange(min, max);
    return spin;
}
} // namespace

OneObjectDlg::OneObjectDlg(C3DScene* scene, const QString& title, const QString& description, QWidget* parent)
    : QDialog(parent), mScene(scene)
{
    setWindowTitle(title);
    auto* layout = new QVBoxLayout(this);
    auto* text = new QLabel(description);
    text->setWordWrap(true);
    layout->addWidget(text);

    mForm = new QFormLayout;
    layout->addLayout(mForm);
    mObject = objectCombo(scene);
    mForm->addRow(tr("Object:"), mObject);

    mReplace = new QCheckBox(tr("Replace source with the result"));
    mNote = new QLabel;
    mNote->setWordWrap(true);
    mNote->setStyleSheet(QStringLiteral("color: #a04000"));
    mNote->hide();

    mButtons = new QDialogButtonBox(QDialogButtonBox::Ok | QDialogButtonBox::Cancel);
    connect(mButtons, &QDialogButtonBox::accepted, this, &QDialog::accept);
    connect(mButtons, &QDialogButtonBox::rejected, this, &QDialog::reject);
}

void OneObjectDlg::finishLayout()
{
    mForm->addRow(mReplace);
    auto* layout = static_cast<QVBoxLayout*>(this->layout());
    layout->addWidget(mNote);
    layout->addWidget(mButtons);
    connect(mObject, &QComboBox::currentIndexChanged, this, [this](int id) {
        setValid(true);
        updateForObject(id);
    });
    updateForObject(mObject->currentIndex());
}

void OneObjectDlg::setValid(bool valid, const QString& reason)
{
    mButtons->button(QDialogButtonBox::Ok)->setEnabled(valid);
    mNote->setText(reason);
    mNote->setVisible(!valid && !reason.isEmpty());
}

int OneObjectDlg::objectId() const { return mObject->currentIndex(); }
bool OneObjectDlg::replaceSource() const { return mReplace->isChecked(); }

bool OneObjectDlg::hasScalars(int id) const
{
    vtkPolyData* pd = mScene->GetPolyData(id);
    return pd && pd->GetPointData()->GetScalars() && pd->GetPointData()->GetScalars()->GetNumberOfComponents() == 1;
}

long long OneObjectDlg::pointCount(int id) const
{
    vtkPolyData* pd = mScene->GetPolyData(id);
    return pd ? pd->GetNumberOfPoints() : 0;
}

// ---------------------------------------------------------------------------
// ScalarThresholdDlg

ScalarThresholdDlg::ScalarThresholdDlg(C3DScene* scene, QWidget* parent)
    : OneObjectDlg(scene, tr("Scalar threshold"),
        tr("Points with a scalar value within the range are kept, the rest are removed."), parent)
{
    mLow = valueSpin(-1e12, 1e12);
    mHigh = valueSpin(-1e12, 1e12);
    form()->addRow(tr("Low value:"), mLow);
    form()->addRow(tr("High value:"), mHigh);
    finishLayout();
}

void ScalarThresholdDlg::updateForObject(int id)
{
    double range[2] = { 0, 1 };
    if (!hasScalars(id) || !mScene->GetSurfaceScalarRange(id, range))
    {
        setValid(false, tr("The object has no scalar values."));
        return;
    }
    mLow->setValue(range[0]);
    mHigh->setValue(range[1]);
}

double ScalarThresholdDlg::low() const { return mLow->value(); }
double ScalarThresholdDlg::high() const { return mHigh->value(); }

// ---------------------------------------------------------------------------
// ScalarFilterDlg

ScalarFilterDlg::ScalarFilterDlg(C3DScene* scene, QWidget* parent)
    : OneObjectDlg(scene, tr("Scalar filtering"),
        tr("Smooths the scalar values: each value is replaced by the average of the values "
           "of the points within a sphere around it."), parent)
{
    mRadius = valueSpin(1e-9, 1e12);
    form()->addRow(tr("Radius of the sphere:"), mRadius);
    finishLayout();
}

void ScalarFilterDlg::updateForObject(int id)
{
    if (!hasScalars(id))
    {
        setValid(false, tr("The object has no scalar values."));
        return;
    }
    // Default: twice the average edge length, so each sphere includes the neighbours
    double avg = 0;
    if (mScene->ComputeAverageEdgelengths(id, avg) && avg > 0)
        mRadius->setValue(2 * avg);
}

double ScalarFilterDlg::radius() const { return mRadius->value(); }

// ---------------------------------------------------------------------------
// RandomResampleDlg

RandomResampleDlg::RandomResampleDlg(C3DScene* scene, QWidget* parent)
    : OneObjectDlg(scene, tr("Random resampling"),
        tr("Creates a point cloud of points placed randomly on the surface. "
           "The triangles are not kept."), parent)
{
    mPoints = new QSpinBox;
    mPoints->setRange(1, 100000000);
    form()->addRow(tr("Number of points:"), mPoints);
    mNormals = new QCheckBox(tr("Copy normals"));
    mNormals->setChecked(true);
    form()->addRow(mNormals);
    finishLayout();
}

void RandomResampleDlg::updateForObject(int id)
{
    vtkPolyData* pd = mScene->GetPolyData(id);
    if (!pd || pd->GetNumberOfPolys() == 0)
    {
        setValid(false, tr("The object has no triangles to place points on."));
        return;
    }
    mPoints->setValue(static_cast<int>(qMin<long long>(pointCount(id), mPoints->maximum())));
}

int RandomResampleDlg::numberOfPoints() const { return mPoints->value(); }
bool RandomResampleDlg::copyNormals() const { return mNormals->isChecked(); }

// ---------------------------------------------------------------------------
// SubsamplePointCloudDlg

SubsamplePointCloudDlg::SubsamplePointCloudDlg(C3DScene* scene, QWidget* parent)
    : OneObjectDlg(scene, tr("Point cloud subsampling"),
        tr("Keeps a random subset of the points."), parent)
{
    mPoints = new QSpinBox;
    mPoints->setRange(1, 100000000);
    form()->addRow(tr("Number of points to keep:"), mPoints);
    finishLayout();
}

void SubsamplePointCloudDlg::updateForObject(int id)
{
    const long long n = pointCount(id);
    if (n < 2)
    {
        setValid(false, tr("The object has too few points."));
        return;
    }
    mPoints->setMaximum(static_cast<int>(qMin<long long>(n, 100000000)));
    mPoints->setValue(static_cast<int>(qMax<long long>(1, n / 2)));
}

int SubsamplePointCloudDlg::numberOfPoints() const { return mPoints->value(); }

// ---------------------------------------------------------------------------
// RemeshDlg

RemeshDlg::RemeshDlg(C3DScene* scene, QWidget* parent)
    : OneObjectDlg(scene, tr("Remesh"),
        tr("Creates a new triangle mesh of the surface with (nearly) equal edge lengths. "
           "This can take a while for large meshes."), parent)
{
    mLength = valueSpin(1e-9, 1e12);
    auto* estimate = new QPushButton(tr("Use average edge length"));
    connect(estimate, &QPushButton::clicked, this, &RemeshDlg::estimateLength);
    auto* row = new QHBoxLayout;
    row->addWidget(mLength, 1);
    row->addWidget(estimate);
    form()->addRow(tr("Target edge length:"), row);

    mUseScalars = new QCheckBox(tr("Use the scalar values as local target edge lengths"));
    connect(mUseScalars, &QCheckBox::toggled, mLength, [this](bool on) { mLength->setEnabled(!on); });
    form()->addRow(mUseScalars);
    finishLayout();
}

void RemeshDlg::updateForObject(int id)
{
    vtkPolyData* pd = mScene->GetPolyData(id);
    if (!pd || pd->GetNumberOfPolys() == 0)
    {
        setValid(false, tr("Remeshing needs a triangle mesh."));
        return;
    }
    mUseScalars->setEnabled(hasScalars(id));
    if (!hasScalars(id))
        mUseScalars->setChecked(false);
    estimateLength();
}

void RemeshDlg::estimateLength()
{
    double avg = 0;
    if (mScene->ComputeAverageEdgelengths(objectId(), avg) && avg > 0)
        mLength->setValue(avg);
}

double RemeshDlg::targetLength() const { return mLength->value(); }
bool RemeshDlg::scalarTargetLengths() const { return mUseScalars->isChecked(); }

// ---------------------------------------------------------------------------
// SurfaceValuesDlg

SurfaceValuesDlg::SurfaceValuesDlg(C3DScene* scene, QWidget* parent)
    : QDialog(parent), mScene(scene)
{
    setWindowTitle(tr("Surface values"));
    auto* layout = new QVBoxLayout(this);

    mObject = new QComboBox;
    auto* form = new QFormLayout;
    form->addRow(tr("Object:"), mObject);
    layout->addLayout(form);

    mText = new QPlainTextEdit;
    mText->setReadOnly(true);
    mText->setFont(QFontDatabase::systemFont(QFontDatabase::FixedFont));
    mText->setMinimumSize(380, 300);
    layout->addWidget(mText);

    auto* buttons = new QDialogButtonBox(QDialogButtonBox::Close);
    auto* copy = buttons->addButton(tr("&Copy"), QDialogButtonBox::ActionRole);
    auto* refresh = buttons->addButton(tr("&Refresh"), QDialogButtonBox::ActionRole);
    connect(copy, &QPushButton::clicked, this, [this]() {
        QApplication::clipboard()->setText(mObject->currentText() + QStringLiteral("\n") + mText->toPlainText());
    });
    connect(refresh, &QPushButton::clicked, this, [this]() { showObject(); });
    connect(buttons, &QDialogButtonBox::rejected, this, &QDialog::close);
    layout->addWidget(buttons);

    connect(mObject, &QComboBox::currentIndexChanged, this, &SurfaceValuesDlg::updateText);
    showObject();
}

void SurfaceValuesDlg::showObject(int id)
{
    const int current = id >= 0 ? id : mObject->currentIndex();
    {
        QSignalBlocker block(mObject);
        mObject->clear();
        for (int i = 0; i < mScene->GetNumberOfSurfaces(); i++)
        {
            mObject->addItem(QStringLiteral("%1 : %2").arg(i + 1, 3, 10, QLatin1Char('0'))
                .arg(QString::fromStdString(mScene->GetSurfaceShortName(i))));
        }
        mObject->setCurrentIndex(qBound(0, current, mObject->count() - 1));
    }
    updateText();
}

void SurfaceValuesDlg::updateText()
{
    const int id = mObject->currentIndex();
    if (id < 0)
        mText->setPlainText(tr("No objects"));
    else
        mText->setPlainText(QString::fromStdString(mScene->GetSurfaceValues(id)));
}

// ---------------------------------------------------------------------------
// ProjectSurfaceDlg

ProjectSurfaceDlg::ProjectSurfaceDlg(C3DScene* scene, QWidget* parent)
    : TwoObjectDlg(scene, tr("Project surface"), tr("Source object:"), tr("Target surface:"), parent)
{
    setDescription(tr("Moves each point of the source to the closest point on the target surface. "
        "The distances moved are stored as scalars."));
    mDisplacement = new QCheckBox(tr("Create displacement object (for Animate)"));
    mReplace = new QCheckBox(tr("Replace source with the result"));
    form()->addRow(mDisplacement);
    form()->addRow(mReplace);
}

bool ProjectSurfaceDlg::createDisplacement() const { return mDisplacement->isChecked(); }
bool ProjectSurfaceDlg::replaceSource() const { return mReplace->isChecked(); }

// ---------------------------------------------------------------------------
// AnimateDlg

AnimateDlg::AnimateDlg(C3DScene* scene, QWidget* parent)
    : TwoObjectDlg(scene, tr("Animate"), tr("Source object:"), tr("Displacement object:"), parent)
{
    setDescription(tr("Shows the source moved by the displacement object times a weight that changes "
        "over a cycle, for example to show a shape mode or the result of Project surface. "
        "The two objects must have the same number of points. Choose Animate again to stop."));

    mAmplitude = new QDoubleSpinBox;
    mAmplitude->setDecimals(4);
    mAmplitude->setRange(-1e6, 1e6);
    mAmplitude->setValue(1);
    form()->addRow(tr("Amplitude:"), mAmplitude);

    mSteps = new QSpinBox;
    mSteps->setRange(2, 10000);
    mSteps->setValue(60);
    form()->addRow(tr("Steps per cycle:"), mSteps);

    mBehaviour = new QComboBox;
    mBehaviour->addItems({ tr("Linear (-1 to 1)"), tr("Positive linear (0 to 1)"), tr("Triangle (0, 1, 0, -1, 0)"),
        tr("Sine"), tr("Positive triangle (0, 1, 0)"), tr("Positive sine (0, 1, 0)") });
    mBehaviour->setCurrentIndex(3);
    form()->addRow(tr("Behaviour:"), mBehaviour);

    mHideOthers = new QCheckBox(tr("Hide all other objects"));
    mHideOthers->setChecked(true);
    form()->addRow(mHideOthers);

    mSaveFrames = new QCheckBox(tr("Save one cycle as PNG frames in:"));
    mFolder = new QLineEdit(QDir::homePath() + QStringLiteral("/SumatraFrames"));
    mFolder->setEnabled(false);
    auto* browse = new QPushButton(tr("Browse..."));
    browse->setEnabled(false);
    connect(mSaveFrames, &QCheckBox::toggled, mFolder, &QWidget::setEnabled);
    connect(mSaveFrames, &QCheckBox::toggled, browse, &QWidget::setEnabled);
    connect(browse, &QPushButton::clicked, this, [this]() {
        const QString dir = QFileDialog::getExistingDirectory(this, tr("Folder for the frames"), mFolder->text());
        if (!dir.isEmpty())
            mFolder->setText(dir);
    });
    auto* row = new QHBoxLayout;
    row->addWidget(mFolder, 1);
    row->addWidget(browse);
    form()->addRow(mSaveFrames);
    form()->addRow(row);
}

double AnimateDlg::amplitude() const { return mAmplitude->value(); }
int AnimateDlg::stepsPerCycle() const { return mSteps->value(); }
int AnimateDlg::behaviour() const { return mBehaviour->currentIndex(); }
bool AnimateDlg::hideOtherObjects() const { return mHideOthers->isChecked(); }
QString AnimateDlg::frameFolder() const { return mSaveFrames->isChecked() ? mFolder->text() : QString(); }

// ---------------------------------------------------------------------------
// PCANormalsDlg

PCANormalsDlg::PCANormalsDlg(C3DScene* scene, QWidget* parent)
    : OneObjectDlg(scene, tr("PCA normals"),
        tr("Estimates a normal at each point from a plane fitted to its nearest neighbours. "
           "Meant for point clouds; points, triangles and scalars are kept."), parent)
{
    mNeighbours = new QSpinBox;
    mNeighbours->setRange(3, 1000);
    mNeighbours->setValue(20);
    mNeighbours->setToolTip(tr("More neighbours give smoother normals, fewer keep sharp details"));
    form()->addRow(tr("Neighbours per normal:"), mNeighbours);

    mOrientation = new QComboBox;
    mOrientation->addItems({ tr("Consistent, pointing outwards"), tr("Towards the camera"),
        tr("Not oriented (sign arbitrary)") });
    form()->addRow(tr("Orientation:"), mOrientation);

    mFlip = new QCheckBox(tr("Flip the normals"));
    mShow = new QCheckBox(tr("Show the normals as lines"));
    form()->addRow(mFlip);
    form()->addRow(mShow);
    finishLayout();
}

void PCANormalsDlg::updateForObject(int id)
{
    if (pointCount(id) < 3)
        setValid(false, tr("The object has too few points."));
}

int PCANormalsDlg::neighbours() const { return mNeighbours->value(); }
int PCANormalsDlg::orientation() const { return mOrientation->currentIndex(); }
bool PCANormalsDlg::flipNormals() const { return mFlip->isChecked(); }
bool PCANormalsDlg::showNormals() const { return mShow->isChecked(); }
