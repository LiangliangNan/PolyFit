/** \cond LICENSE
 * Copyright (C) 2017 Liangliang Nan <liangliang.nan@gmail.com>
 * https://3d.bk.tudelft.nl/liangliang/
 *
 * This file is part of PolyFit. If it is useful in your research/work,
 * I would be grateful if you show your appreciation by citing it:
 * ------------------------------------------------------------------
 *      Liangliang Nan and Peter Wonka.
 *      PolyFit: Polygonal Surface Reconstruction from Point Clouds.
 *      ICCV 2017.
 *      https://3d.bk.tudelft.nl/liangliang/publications/2017/polyfit/polyfit.html
 * ------------------------------------------------------------------
 \endcond */


#ifndef POLYFIT_ICONS_H
#define POLYFIT_ICONS_H

#include <string>

/**
 * @brief An icon of the toolbar: an OpenGL texture loaded from a PNG file.
 */
struct Icon {
    /** @brief The name of the OpenGL texture. It is 0 when the icon is not loaded. */
    unsigned int texture = 0;

    /** @brief Returns true if the icon has been loaded. */
    bool valid() const { return texture != 0; }
};

namespace icons {

    /**
     * @brief Loads a PNG file into an OpenGL texture.
     * @param file_name The name of the file.
     * @return The icon. It is invalid when the loading fails.
     */
    Icon load(const std::string& file_name);

    /**
     * @brief Deletes the texture of an icon.
     * @param icon The icon. It becomes invalid.
     */
    void release(Icon& icon);

    /**
     * @brief Draws a toolbar button, with the icon above the label, as in the original Qt tool
     *      bar.
     * @param id The name of the ImGui widget. It must be unique.
     * @param icon The icon of the button.
     * @param label The text under the icon.
     * @param enabled True if the button can be clicked.
     * @return True when the button is clicked.
     */
    bool button(const char* id, const Icon& icon, const char* label, bool enabled);

} // namespace icons

#endif // POLYFIT_ICONS_H
