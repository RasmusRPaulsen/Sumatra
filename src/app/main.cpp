#include <QApplication>
#include <QCommandLineParser>
#include <QIcon>
#include <QSurfaceFormat>
#include <QVTKOpenGLNativeWidget.h>

#include "SumatraVersion.h"
#include "mainwindow.h"

int main(int argc, char* argv[])
{
    QSurfaceFormat::setDefaultFormat(QVTKOpenGLNativeWidget::defaultFormat());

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
    parser.process(app);

    MainWindow mainWindow;
    mainWindow.show();

    for (const QString& fileName : parser.positionalArguments())
        mainWindow.openFile(fileName);

    return app.exec();
}
