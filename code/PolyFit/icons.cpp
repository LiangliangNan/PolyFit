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

#include "icons.h"

#include <imgui.h>

#include <easy3d/fileio/image_io.h>
#include <easy3d/viewer/opengl.h>

#include <algorithm>
#include <iostream>
#include <vector>


namespace icons {

    Icon load(const std::string& file_name) {
        Icon icon;

        // four channels (RGBA), with the first row of the image at the top, as the texture
        // coordinates of ImGui expect it
        std::vector<unsigned char> pixels;
        int width = 0, height = 0, channels = 0;
        if (!easy3d::ImageIO::load(file_name, pixels, width, height, channels, 4, false)) {
            std::cerr << "cannot load the icon " << file_name << std::endl;
            return icon;
        }

        GLuint texture = 0;
        glGenTextures(1, &texture);
        glBindTexture(GL_TEXTURE_2D, texture);
        glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_LINEAR);
        glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_LINEAR);
        glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_S, GL_CLAMP_TO_EDGE);
        glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_T, GL_CLAMP_TO_EDGE);
        glTexImage2D(GL_TEXTURE_2D, 0, GL_RGBA, width, height, 0, GL_RGBA, GL_UNSIGNED_BYTE, pixels.data());
        glBindTexture(GL_TEXTURE_2D, 0);

        icon.texture = texture;
        return icon;
    }


    void release(Icon& icon) {
        if (icon.texture)
            glDeleteTextures(1, &icon.texture);
        icon = Icon();
    }


    bool button(const char* id, const Icon& icon, const char* label, bool enabled) {
        const float icon_size = 24.0f;
        const float text_width = ImGui::CalcTextSize(label).x;
        const float width = std::max(icon_size + 14.0f, text_width + 16.0f);
        const float height = 46.0f;

        const ImVec2 pos = ImGui::GetCursorScreenPos();
        const bool clicked = ImGui::InvisibleButton(id, ImVec2(width, height)) && enabled;
        const bool hovered = enabled && ImGui::IsItemHovered();
        const bool held = enabled && ImGui::IsItemActive();

        ImDrawList* draw_list = ImGui::GetWindowDrawList();
        const ImVec2 end(pos.x + width, pos.y + height);

        ImU32 background = ImGui::GetColorU32(ImGuiCol_Button);
        if (held)
            background = ImGui::GetColorU32(ImGuiCol_ButtonActive);
        else if (hovered)
            background = ImGui::GetColorU32(ImGuiCol_ButtonHovered);
        draw_list->AddRectFilled(pos, end, background, 3.0f);

        if (icon.valid()) {
            const ImU32 tint = enabled ? IM_COL32_WHITE : IM_COL32(255, 255, 255, 110);
            const ImVec2 icon_pos(pos.x + (width - icon_size) * 0.5f, pos.y + 3.0f);
            draw_list->AddImage(static_cast<ImTextureID>(static_cast<intptr_t>(icon.texture)),
                                icon_pos, ImVec2(icon_pos.x + icon_size, icon_pos.y + icon_size),
                                ImVec2(0.0f, 0.0f), ImVec2(1.0f, 1.0f), tint);
        }

        const ImU32 text_color = enabled ? ImGui::GetColorU32(ImGuiCol_Text)
                                         : ImGui::GetColorU32(ImGuiCol_TextDisabled);
        const ImVec2 text_pos(pos.x + (width - text_width) * 0.5f, pos.y + icon_size + 5.0f);
        draw_list->AddText(text_pos, text_color, label);

        return clicked;
    }

} // namespace icons
