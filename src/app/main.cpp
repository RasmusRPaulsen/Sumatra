#include <QApplication>
#include <QCommandLineParser>
#include <QIcon>
#include <QSurfaceFormat>
#include <QVTKOpenGLNativeWidget.h>

#include "SumatraVersion.h"
#include "mainwindow.h"
#include "desktopintegration.h"

#include <cstdio>

#include <vtkNew.h>
#include <vtkObjectFactory.h>
#include <vtkOutputWindow.h>

namespace
{
//! VTK messages go to stderr instead of VTK's own popup window; Sumatra reports
//! problems itself with message boxes
class StdErrOutputWindow : public vtkOutputWindow
{
public:
    static StdErrOutputWindow* New();
    vtkTypeMacro(StdErrOutputWindow, vtkOutputWindow);
    void DisplayText(const char* text) override
    {
        std::fputs(text, stderr);
        std::fputs("\n", stderr);
    }
};
vtkStandardNewMacro(StdErrOutputWindow);
} // namespace

int main(int argc, char* argv[])
{
    QSurfaceFormat::setDefaultFormat(QVTKOpenGLNativeWidget::defaultFormat());

    vtkNew<StdErrOutputWindow> vtkOutput;
    vtkOutputWindow::SetInstance(vtkOutput);

    QApplication app(argc, argv);
    QApplication::setApplicationName(QStringLiteral("Sumatra"));
    QApplication::setApplicationVersion(QString::fromLatin1(sumatra::version::describe));
    QApplication::setOrganizationName(QStringLiteral("DTU Compute"));
    QApplication::setOrganizationDomain(QStringLiteral("compute.dtu.dk"));
    QApplication::setWindowIcon(QIcon(QStringLiteral(":/icons/Sumatra.png")));

    QCommandLineParser parser;
    parser.setApplicationDescription(QString::fromLatin1(sumatra::version::description));
    parser.addHelpOption();
    parser.addVersionOption();
    parser.addPositionalArgument(QStringLiteral("files"),
        QApplication::translate("main", "Surface files to open (vtk, vtp, stl, ply, obj, ...)."),
        QStringLiteral("[files...]"));
#ifdef Q_OS_LINUX
    const QCommandLineOption installDesktop(QStringLiteral("install-desktop"),
        QApplication::translate("main", "Add the AppImage to your applications menu (this user only)."));
    const QCommandLineOption uninstallDesktop(QStringLiteral("uninstall-desktop"),
        QApplication::translate("main", "Remove it from your applications menu again."));
    parser.addOption(installDesktop);
    parser.addOption(uninstallDesktop);
#endif
    parser.process(app);

#ifdef Q_OS_LINUX
    if (parser.isSet(installDesktop) || parser.isSet(uninstallDesktop))
    {
        QString message;
        const bool ok = parser.isSet(installDesktop) ? sumatra::desktop::install(message)
                                                     : sumatra::desktop::uninstall(message);
        std::fprintf(ok ? stdout : stderr, "%s\n", message.toLocal8Bit().constData());
        return ok ? 0 : 1;
    }
#endif

    MainWindow mainWindow;
    mainWindow.show();

    mainWindow.openFiles(parser.positionalArguments());

    return app.exec();
}
