/**
 * \cond LICENSE
 * Copyright (C) 2015 Liangliang Nan <liangliang.nan@gmail.com>
 * https://3d.bk.tudelft.nl/liangliang/
 *
 * This file is part of Easy3D. If it is useful in your research/work,
 * I would be grateful if you show your appreciation by citing it:
 * ------------------------------------------------------------------
 *      Liangliang Nan.
 *      Easy3D: a lightweight, easy-to-use, and efficient C++ library
 *      for processing and rendering 3D data.
 *      Journal of Open Source Software, 6(64), 3255, 2021.
 * ------------------------------------------------------------------
 *
 * Easy3D is free software; you can redistribute it and/or modify
 * it under the terms of the GNU General Public License Version 3
 * as published by the Free Software Foundation.
 *
 * Easy3D is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program. If not, see <http://www.gnu.org/licenses/>.
 \endcond
 */

#ifndef EASY3D_UTIL_COLOR_H
#define EASY3D_UTIL_COLOR_H

#include <cmath>
#include <cstddef>

#include <easy3d/core/types.h>

namespace easy3d {

    /**
     * \brief A distinct color for an index (e.g., the color of a vertex group).
     * \details The hue turns by the golden angle, so the colors of the first indices are
     *      well separated.
     */
    inline vec3 color_from_index(std::size_t index) {
        const float hue = std::fmod(0.6180339887f * static_cast<float>(index), 1.0f);
        const float saturation = 0.65f;
        const float value = 0.95f;

        // hue to RGB
        const float h = hue * 6.0f;
        const int sector = static_cast<int>(h) % 6;
        const float f = h - std::floor(h);
        const float p = value * (1.0f - saturation);
        const float q = value * (1.0f - saturation * f);
        const float t = value * (1.0f - saturation * (1.0f - f));

        switch (sector) {
            case 0: return vec3(value, t, p);
            case 1: return vec3(q, value, p);
            case 2: return vec3(p, value, t);
            case 3: return vec3(p, q, value);
            case 4: return vec3(t, p, value);
            default: return vec3(value, p, q);
        }
    }

} // namespace easy3d

#endif // EASY3D_UTIL_COLOR_H
