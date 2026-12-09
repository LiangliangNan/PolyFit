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

#ifndef POLYFIT_ICONS_H
#define POLYFIT_ICONS_H

#include <string>

// An icon of the tool bar: an OpenGL texture loaded from a PNG file.
struct Icon {
    unsigned int texture = 0;
    int width = 0;
    int height = 0;

    bool valid() const { return texture != 0; }
};

namespace icons {

    // Loads a PNG file into an OpenGL texture. The result is invalid on failure.
    Icon load(const std::string& file_name);

    // Deletes the texture of the icon.
    void release(Icon& icon);

    // A tool bar button with the icon above the label, as in the original Qt tool bar.
    // 'id' must be unique. Returns true when the button is clicked.
    bool button(const char* id, const Icon& icon, const char* label, bool enabled);

} // namespace icons

#endif // POLYFIT_ICONS_H
