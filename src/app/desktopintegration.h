#ifndef DESKTOPINTEGRATION_H
#define DESKTOPINTEGRATION_H

// Menu entry for the Linux AppImage, for the current user only:
//   Sumatra-x.y.z-x86_64.AppImage --install-desktop
//   Sumatra-x.y.z-x86_64.AppImage --uninstall-desktop
// The .deb package installs its own menu entry for all users.

#include <QString>

namespace sumatra::desktop
{
//! Write ~/.local/share/applications/sumatra.desktop and the icon, pointing to the
//! running AppImage. Returns false with a message if it fails.
bool install(QString& message);

//! Remove what install() wrote
bool uninstall(QString& message);
} // namespace sumatra::desktop

#endif // DESKTOPINTEGRATION_H
