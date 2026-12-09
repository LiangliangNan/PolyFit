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

// This file is written in Objective-C++ on macOS (see the CMakeLists.txt of PolyFit).

#include "macos_dialog_helper.h"

#ifdef __APPLE__

#import <Cocoa/Cocoa.h>

void activate_application() {
    @autoreleasepool {
        if ([NSApp isActive])
            return;

        // The activation takes a moment, and the run loop must run for AppKit to complete
        // it. A native dialog must not open before that, or it opens behind the other windows.
        [NSApp activateIgnoringOtherApps:YES];
        NSDate* deadline = [NSDate dateWithTimeIntervalSinceNow:1.0];
        while (![NSApp isActive] && [deadline timeIntervalSinceNow] > 0.0) {
            [[NSRunLoop currentRunLoop] runMode:NSDefaultRunLoopMode
                                     beforeDate:[NSDate dateWithTimeIntervalSinceNow:0.01]];
        }
    }
}

#else

void activate_application() {
}

#endif
