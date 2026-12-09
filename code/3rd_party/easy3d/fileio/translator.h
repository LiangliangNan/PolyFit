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

#ifndef EASY3D_FILEIO_TRANSLATOR_H
#define EASY3D_FILEIO_TRANSLATOR_H

#include <easy3d/core/types.h>

namespace easy3d {

    /**
     * \brief Keeps the offset of the coordinates of a point cloud with large values.
     * \details The offset is subtracted from the coordinates when a file is loaded, so that
     *      the single precision coordinates stay accurate. The readers of the vertex group
     *      files use it.
     */
    class Translator {
    public:
        enum Status {
            DISABLED,                       // the coordinates are not changed
            TRANSLATE_USE_FIRST_POINT,      // the first point of the file becomes the origin
            TRANSLATE_USE_LAST_KNOWN_OFFSET // the offset of the previous file is used
        };

        static Translator* instance();

        Status status() const { return status_; }
        void set_status(Status status) { status_ = status; }

        const dvec3& translation() const { return translation_; }
        void set_translation(const dvec3& t) { translation_ = t; }

    private:
        Translator() : status_(DISABLED), translation_(0.0, 0.0, 0.0) {}

        Status status_;
        dvec3 translation_;
    };

} // namespace easy3d

#endif // EASY3D_FILEIO_TRANSLATOR_H
