/* ---------------------------------------------------------------------------
 * Copyright (C) 2017 Liangliang Nan <liangliang.nan@gmail.com>
 * https://3d.bk.tudelft.nl/liangliang/
 *
 * This file is part of PolyFit. If it is useful in your research/work,
 * I would be grateful if you show your appreciation by citing it:
 *
 *     Liangliang Nan and Peter Wonka.
 *     PolyFit: Polygonal Surface Reconstruction from Point Clouds.
 *     ICCV 2017.
 *
 *  For more information:
 *  https://3d.bk.tudelft.nl/liangliang/publications/2017/polyfit/polyfit.html
 * ---------------------------------------------------------------------------
 */

#ifndef POLYFIT_MACOS_DIALOG_HELPER_H
#define POLYFIT_MACOS_DIALOG_HELPER_H

// Makes the application the active one. macOS closes a native dialog at once when the
// application is in the background, so this must be called before such a dialog opens.
// The function does nothing on the other platforms.
void activate_application();

#endif // POLYFIT_MACOS_DIALOG_HELPER_H
