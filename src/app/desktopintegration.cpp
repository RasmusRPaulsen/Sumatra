#include "desktopintegration.h"

#include <QCoreApplication>
#include <QDir>
#include <QFile>
#include <QFileInfo>
#include <QStandardPaths>

namespace
{
QString dataDir()
{
    // ~/.local/share
    return QStandardPaths::writableLocation(QStandardPaths::GenericDataLocation);
}

QString desktopFile()
{
    return dataDir() + QStringLiteral("/applications/sumatra.desktop");
}

QString iconFile()
{
    return dataDir() + QStringLiteral("/icons/hicolor/256x256/apps/sumatra.png");
}

//! Quote a path for the Exec key of a desktop entry (Desktop Entry Specification)
QString quoteExec(const QString& path)
{
    QString quoted = path;
    quoted.replace(QLatin1Char('\\'), QStringLiteral("\\\\\\\\"));
    for (const QChar c : { QLatin1Char('"'), QLatin1Char('`'), QLatin1Char('$') })
        quoted.replace(c, QStringLiteral("\\\\") + c);
    // Field codes start with %
    quoted.replace(QLatin1Char('%'), QStringLiteral("%%"));
    return QLatin1Char('"') + quoted + QLatin1Char('"');
}
} // namespace

namespace sumatra::desktop
{
bool install(QString& message)
{
    // Set by the AppImage runtime: the path of the .AppImage file
    const QString appImage = qEnvironmentVariable("APPIMAGE");
    if (appImage.isEmpty())
    {
        message = QStringLiteral("--install-desktop is for the AppImage. "
            "Installed packages (.deb) already have a menu entry.");
        return false;
    }

    // The desktop file and icon inside the AppImage
    const QString usr = QCoreApplication::applicationDirPath() + QStringLiteral("/..");
    QFile source(usr + QStringLiteral("/share/applications/sumatra.desktop"));
    if (!source.open(QIODevice::ReadOnly | QIODevice::Text))
    {
        message = QStringLiteral("The AppImage has no desktop file.");
        return false;
    }
    QString entry = QString::fromUtf8(source.readAll());
    QStringList lines = entry.split(QLatin1Char('\n'));
    for (QString& line : lines)
    {
        if (line.startsWith(QStringLiteral("Exec=")))
            line = QStringLiteral("Exec=") + quoteExec(appImage) + QStringLiteral(" %F");
        else if (line.startsWith(QStringLiteral("TryExec=")))
            line = QStringLiteral("TryExec=") + appImage;
    }
    entry = lines.join(QLatin1Char('\n'));

    QDir().mkpath(QFileInfo(desktopFile()).absolutePath());
    QFile out(desktopFile());
    if (!out.open(QIODevice::WriteOnly | QIODevice::Truncate | QIODevice::Text) || out.write(entry.toUtf8()) < 0)
    {
        message = QStringLiteral("Could not write ") + desktopFile();
        return false;
    }
    out.close();

    QDir().mkpath(QFileInfo(iconFile()).absolutePath());
    QFile::remove(iconFile());
    QFile::copy(usr + QStringLiteral("/share/icons/hicolor/256x256/apps/sumatra.png"), iconFile());
    QFile::setPermissions(iconFile(), QFileDevice::ReadOwner | QFileDevice::WriteOwner | QFileDevice::ReadOther | QFileDevice::ReadGroup);

    message = QStringLiteral("Sumatra was added to your applications menu (%1).\n"
        "It starts %2, so keep the AppImage there, or run --install-desktop again after moving it.")
        .arg(desktopFile(), appImage);
    return true;
}

bool uninstall(QString& message)
{
    const bool removed = QFile::remove(desktopFile());
    QFile::remove(iconFile());
    message = removed ? QStringLiteral("Sumatra was removed from your applications menu.")
                      : QStringLiteral("Sumatra was not in your applications menu.");
    return true;
}
} // namespace sumatra::desktop
