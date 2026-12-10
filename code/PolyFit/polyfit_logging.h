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


#ifndef POLYFIT_LOGGING_H
#define POLYFIT_LOGGING_H

#include <fstream>
#include <functional>
#include <iostream>
#include <streambuf>
#include <string>

#include <easy3d/util/logging.h>
#include <easy3d/util/string.h>

/**
 * @brief The log of a run: the text of the panel, the flag that scrolls it and the file.
 * @details This class is a base class of the viewer, so that the log is ready before the Easy3D
 *      viewer is constructed. The messages that the viewer writes while it creates the window,
 *      for example the OpenGL information, then reach the log too.
 * @related easy3d::LogCapture
 */
class PolyFitLog {
public:
    /**
     * @brief Opens the log file and sends the standard output and the standard error to the log.
     * @details The first line of the log gives the time of the start.
     * @param file_name The name of the log file. A new run starts a new file.
     */
    explicit PolyFitLog(const std::string& file_name)
        : file_(file_name, std::ios::out | std::ios::trunc)
        , capture_(text_, scroll_to_bottom_, file_)
        , old_cout_(std::cout.rdbuf(&capture_))
        , old_cerr_(std::cerr.rdbuf(&capture_))
    {
        easy3d::append_log(text_, file_,
                           "=== " + easy3d::string::from_current_time() + " ===\n");
    }

    /** @brief Puts the standard output and the standard error back. */
    ~PolyFitLog() {
        std::cout.rdbuf(old_cout_);
        std::cerr.rdbuf(old_cerr_);
    }

    // One log belongs to one run: a copy would send the two streams to the same capture twice.
    PolyFitLog(const PolyFitLog&) = delete;
    PolyFitLog& operator=(const PolyFitLog&) = delete;

    /** @brief Returns the text of the log, as the log panel shows it. */
    std::string& text() { return text_; }

    /** @brief Returns the flag that is set when a line is added to the text. */
    bool& scroll_to_bottom() { return scroll_to_bottom_; }

    /**
     * @brief Sets a function that is called after each line.
     * @param callback The function, for example one that redraws the window.
     */
    void set_message_callback(const std::function<void()>& callback) {
        capture_.set_message_callback(callback);
    }

private:
    std::ofstream file_;
    std::string text_;
    bool scroll_to_bottom_ = false;
    easy3d::LogCapture capture_;
    std::streambuf* old_cout_;
    std::streambuf* old_cerr_;
};

#endif // POLYFIT_LOGGING_H
