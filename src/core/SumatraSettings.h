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

		//! Read the user's settings file (see UserSettingsFile())
		/** On first start, the default SumatraSettings.json installed next to the
		    executable is copied to the user's settings folder, where the user can edit it.
		    Returns false if no valid file could be read; the defaults are then used and
		    LastError() says what went wrong. */
		bool ReadSettings();

		//! As ReadSettings(), with explicit paths (used by the tests)
		/** \param userFile the user's settings file, created from defaultFile if missing
		    \param defaultFile the settings installed with Sumatra */
		bool ReadSettings(const QString& userFile, const QString& defaultFile);

		//! The user's settings file: ~/.config/Sumatra/SumatraSettings.json on Linux,
		//! %LOCALAPPDATA%\Sumatra\SumatraSettings.json on Windows
		static QString UserSettingsFile();

		//! The default settings file installed next to the executable
		static QString DefaultSettingsFile();

		//! The file the settings were read from by the last ReadSettings()
		QString SettingsFileUsed() const { return mSettingsFileUsed; }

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

		QString mSettingsFileUsed;

		//! Read and parse one settings file
		bool ReadSettingsFile(const QString& fileName);
};

#endif
