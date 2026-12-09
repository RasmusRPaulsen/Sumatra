#ifndef _SumatraSettings_h_
#define _SumatraSettings_h_

#include <qjsonobject.h>
#include <vtkColor.h>
#include <vector>
#include <qstring.h>

//! Sumatra settings
/** Used for parsing settings file */
class CSumatraSettings
{
	public:
		//! Default constructor
		CSumatraSettings();

		//! Destructor
		virtual ~CSumatraSettings();

		//! Read SumatraSettings.json next to the executable.
		/** Returns false if the file is missing or invalid; the defaults are then
		    used and LastError() says what went wrong. */
		bool ReadSettings();

		//! Description of the last error from ReadSettings()
		QString LastError() const { return mLastError; }

		//! Get next color
		/** \param range1 if this is true, each component will be scaled to 0-1*/
		void GetNextColor(double* col, bool range1 = true);

		double mBackgroundColor[3] = {0.5, 0.5, 0.5};

		int mColorbarType = 0;

		int mPointSize = 1;

		int mLineWidth = 1;

	private:
		bool ParseJSON(const QJsonObject& json);

		int mCurrentColor = 0;

		std::vector<vtkColor3ub> mColors;

		QString mTest;

		QString mLastError;
};

#endif
