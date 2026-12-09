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

#ifndef EASY3D_UTIL_LOGGING_H
#define EASY3D_UTIL_LOGGING_H

#include <iostream>
#include <sstream>

// A small replacement of the logging of Easy3D: the messages go to the standard error.
// The library glog, which Easy3D uses, is not part of this copy.

namespace easy3d {

    enum LogSeverity {
        LOG_INFO,
        LOG_WARNING,
        LOG_ERROR
    };

    class LogMessage {
    public:
        explicit LogMessage(LogSeverity severity) : severity_(severity) { ++counter(); }

        ~LogMessage() {
            if (severity_ == LOG_ERROR)
                std::cerr << "error: ";
            else if (severity_ == LOG_WARNING)
                std::cerr << "warning: ";
            std::cerr << stream_.str() << std::endl;
        }

        std::ostream& stream() { return stream_; }

        // the number of the messages written so far (the macro COUNTER)
        static int& counter() { static int value = 0; return value; }

    private:
        LogSeverity severity_;
        std::ostringstream stream_;
    };

} // namespace easy3d


#define LOG(severity) easy3d::LogMessage(easy3d::LOG_##severity).stream()

// Writes the message only if the condition is true.
#define LOG_IF(condition, severity) if (condition) LOG(severity)

// A check on a condition, reported through the log. easy3d logs it also in release builds, so a
// failed check does not stop the application.
#define DCHECK(condition) LOG_IF(!(condition), ERROR)

// Writes the message only the first n times this line is reached.
#define LOG_N_TIMES(n, severity) \
    if ([]() { static int times = 0; return ++times <= (n); }()) LOG(severity)

// The number of the messages written so far.
#define COUNTER (easy3d::LogMessage::counter())

#endif // EASY3D_UTIL_LOGGING_H
