#include "SumatraSettings.h"

#include <qdir.h>
#include <QFileInfo>
#include <QStandardPaths>
#include <qcoreapplication.h>
#include <qfile.h>
#include <QJsonDocument>
#include <qjsonarray.h>
#include <qtextstream.h>

CSumatraSettings::CSumatraSettings()
{
    mColors.clear();
    mCurrentColor = 0;
    mTest = "Constructed";
}

CSumatraSettings::~CSumatraSettings()
{
}

QString CSumatraSettings::UserSettingsFile()
{
    const QString base = QStandardPaths::writableLocation(QStandardPaths::GenericConfigLocation);
    return base + QStringLiteral("/Sumatra/SumatraSettings.json");
}

QString CSumatraSettings::DefaultSettingsFile()
{
    return QCoreApplication::applicationDirPath() + QStringLiteral("/SumatraSettings.json");
}

bool CSumatraSettings::ReadSettings()
{
    return ReadSettings(UserSettingsFile(), DefaultSettingsFile());
}

bool CSumatraSettings::ReadSettings(const QString& userFile, const QString& defaultFile)
{
    mLastError.clear();

    // First start: give the user an editable copy of the default settings
    if (!QFileInfo::exists(userFile) && QFileInfo::exists(defaultFile))
    {
        QDir().mkpath(QFileInfo(userFile).absolutePath());
        if (QFile::copy(defaultFile, userFile))
        {
            // The default may be read-only (inside the AppImage, or in Program Files)
            QFile::setPermissions(userFile, QFile::permissions(userFile) | QFileDevice::WriteOwner | QFileDevice::ReadOwner);
        }
    }

    if (QFileInfo::exists(userFile))
        return ReadSettingsFile(userFile);

    // The user's folder is not writable: use the installed defaults directly
    return ReadSettingsFile(defaultFile);
}

bool CSumatraSettings::ReadSettingsFile(const QString& setname)
{
    QFile loadFile(setname);
    mSettingsFileUsed = setname;
    mColors.clear();

    if (!loadFile.open(QIODevice::ReadOnly)) {
        mLastError = QStringLiteral("Could not open the settings file %1. Default settings are used.")
            .arg(QDir::toNativeSeparators(setname));
        return false;
    }

    QByteArray saveData = loadFile.readAll();
    QJsonParseError parseError;
    QJsonDocument loadDoc(QJsonDocument::fromJson(saveData, &parseError));
    if (loadDoc.isNull() || !loadDoc.isObject()) {
        mLastError = QStringLiteral("The settings file %1 is not valid JSON (%2 at position %3). Default settings are used.")
            .arg(QDir::toNativeSeparators(setname), parseError.errorString())
            .arg(parseError.offset);
        return false;
    }

    if (!ParseJSON(loadDoc.object()))
    {
        mLastError = QStringLiteral("Error in the settings file %1: %2")
            .arg(QDir::toNativeSeparators(setname), mLastError);
        return false;
    }

    return true;
}

bool CSumatraSettings::ParseJSON(const QJsonObject& json)
{
    if (json.contains("ColorBar") && json["ColorBar"].isDouble())
    {
        mColorbarType = json["ColorBar"].toInt();
    }
    if (json.contains("PointSize") && json["PointSize"].isDouble())
    {
        mPointSize = json["PointSize"].toInt();
    }
    if (json.contains("LineWidth") && json["LineWidth"].isDouble())
    {
        mLineWidth = json["LineWidth"].toInt();
    }
    if (json.contains("BackgroundColor") && json["BackgroundColor"].isArray())
    {
        QJsonArray BackColor = json["BackgroundColor"].toArray();
        if (BackColor.size() != 3)
        {
            mLastError = QStringLiteral("BackgroundColor must have three values (red, green, blue).");
            return false;
        }
        mBackgroundColor[0] = BackColor[0].toDouble() / 255.0;
        mBackgroundColor[1] = BackColor[1].toDouble() / 255.0;
        mBackgroundColor[2] = BackColor[2].toDouble() / 255.0;
    }
    if (json.contains("colors") && json["colors"].isArray())
    {
        QJsonArray colors = json["colors"].toArray();
        // int sz = colors.size();
        for (int i = 0; i < colors.size(); i++)
        {
            QJsonArray onecolor = colors[i].toArray();
            int sz2 = onecolor.size();
            if (sz2 != 3)
            {
                mLastError = QStringLiteral("Colour %1 in \"colors\" must have three values (red, green, blue).").arg(i + 1);
                return false;
            }
                
            int R = onecolor[0].toInt();
            int G = onecolor[1].toInt();
            int B = onecolor[2].toInt();
            vtkColor3ub rgb(R, G, B);
            mColors.push_back(rgb);
        }
    }

    mTest = mTest + QString(" Parsed");

    return true;
}

void CSumatraSettings::GetNextColor(double* col, bool range1)
{
    if (mColors.size() == 0)
    {
        col[0] = 255;
        col[1] = 255;
        col[2] = 255;
    }
    else
    {
        if (mCurrentColor >= mColors.size())
            mCurrentColor = 0;

        col[0] = mColors[mCurrentColor].GetRed();
        col[1] = mColors[mCurrentColor].GetGreen();
        col[2] = mColors[mCurrentColor].GetBlue();

        mCurrentColor++;
    }

    if (range1)
    {
        col[0] /= 255.0;
        col[1] /= 255.0;
        col[2] /= 255.0;
    }
}

