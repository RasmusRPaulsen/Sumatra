#ifndef CREATEPRIMITIVEDLG_H
#define CREATEPRIMITIVEDLG_H

#include <QDialog>

namespace Ui {
class CreatePrimitiveDlg;
}

class CreatePrimitiveDlg : public QDialog
{
    Q_OBJECT

public:
    explicit CreatePrimitiveDlg(QWidget *parent = nullptr);
    ~CreatePrimitiveDlg();

    void setPickedPointPosition(double* p);

    //! 0: sphere, 1: cube, 2: cylinder, 3: trapezoid
    int getPrimitiveType();

	void getSphereParameters(double &r, double &phiStart, double &phiEnd, double &thetaStart, double &thetaEnd,
		int &phiRes, int &thetaRes, double *center);

    void getCubeParameters(double *size, double* center);

    void getCylinderParameters(double& r, double& h, int& res, bool& capped, double* center);

    //! Angles alpha and beta in degrees
    void getTrapezoidParameters(double* size, double& alpha, double& beta, bool& capped);

private:
    Ui::CreatePrimitiveDlg *ui;
};

#endif // CREATEPRIMITIVEDLG_H
