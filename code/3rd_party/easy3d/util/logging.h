/** \cond LICENSE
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
 \endcond */


#ifndef EASY3D_UTIL_LOGGING_H
#define EASY3D_UTIL_LOGGING_H

#include <functional>
#include <iostream>
#include <sstream>
#include <streambuf>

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

    /**
     * @brief Adds a message to a log text and to a log file.
     * @details The text keeps only its last 20000 characters, so that it stays short.
     * @param text The log text, for example the text of a log panel.
     * @param log_file The file that gets the same messages.
     * @param msg The message. It goes to the text and to the file as it is.
     */
    inline void append_log(std::string& text, std::ostream& log_file, const std::string& msg) {
        text += msg;
        log_file << msg << std::flush;
        const std::size_t max_length = 20000;
        if (text.size() > max_length)
            text = text.substr(text.size() - max_length);
    }

    /**
     * @brief Collects the messages that are written to an output stream.
     * @details The messages arrive line by line. Each line goes to a text and to a log file.
     *          The text is kept short.
     */
    class LogCapture : public std::streambuf {
    public:
        /**
         * @param text The collected messages.
         * @param scroll A flag that is set when a line is added to the text.
         * @param log_file The stream that also gets the messages.
         */
        LogCapture(std::string& text, bool& scroll, std::ostream& log_file)
            : text_(text), scroll_(scroll), log_file_(log_file) {}

        /**
         * @brief Sets a function that is called after each line, for example to redraw a window
         *      that shows the text.
         */
        void set_message_callback(const std::function<void()>& callback) { on_message_ = callback; }

    protected:
        int_type overflow(int_type c) override {
            if (c == traits_type::eof())
                return traits_type::not_eof(c);
            const char ch = static_cast<char>(c);
            if (ch == '\n')
                flush_line();
            else
                line_ += ch;
            return c;
        }

        int sync() override {
            flush_line();
            return 0;
        }

    private:
        void flush_line() {
            if (line_.empty())
                return;
            append_log(text_, log_file_, line_ + "\n");
            line_.clear();
            scroll_ = true;
            if (on_message_)
                on_message_();
        }

        std::string& text_;
        bool& scroll_;
        std::ostream& log_file_;
        std::string line_;
        std::function<void()> on_message_;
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
