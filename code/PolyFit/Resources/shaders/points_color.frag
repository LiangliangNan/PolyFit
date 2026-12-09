#version 150

in vec3 v_position;
in vec3 v_normal;
in vec3 v_color;

uniform vec4 wLightPos;
uniform vec3 wCamPos;
uniform bool lighting;      // shade the points with their normals

out vec4 frag_color;

void main() {
    vec3 color = v_color;
    if (lighting) {
        vec3 N = normalize(v_normal);
        vec3 V = normalize(wCamPos - v_position);
        if (dot(N, V) < 0.0)
            N = -N;
        vec3 L = normalize(wLightPos.xyz);
        float diffuse = max(dot(N, L), 0.0);
        color = v_color * (0.35 + 0.65 * diffuse);
    }
    frag_color = vec4(clamp(color, 0.0, 1.0), 1.0);
}
