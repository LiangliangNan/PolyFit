#version 150

in vec3 vtx_position;
in vec3 vtx_color;
in vec3 vtx_normal;

uniform mat4 MVP;
uniform bool per_vertex_color;
uniform vec3 default_color;

out vec3 v_position;
out vec3 v_normal;
out vec3 v_color;

void main() {
    v_position = vtx_position;
    v_normal = vtx_normal;
    v_color = per_vertex_color ? vtx_color : default_color;
    gl_Position = MVP * vec4(vtx_position, 1.0);
}
