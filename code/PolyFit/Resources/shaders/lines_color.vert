#version 150

in vec3 vtx_position;
in vec3 vtx_color;

uniform mat4 MVP;
uniform bool per_vertex_color;
uniform vec3 default_color;

out vec3 v_color;

void main() {
    v_color = per_vertex_color ? vtx_color : default_color;
    gl_Position = MVP * vec4(vtx_position, 1.0);
}
