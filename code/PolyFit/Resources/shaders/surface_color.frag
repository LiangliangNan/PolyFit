#version 150

in vec3 v_position;
in vec3 v_normal;
in vec3 v_color;

uniform vec4 wLightPos;     // directional light, defined in the world coordinate system
uniform vec3 wCamPos;       // camera position, defined in the world coordinate system
uniform float Alpha;        // opacity of the surface

out vec4 frag_color;

void main() {
    vec3 N = normalize(v_normal);
    vec3 V = normalize(wCamPos - v_position);
    // two-sided lighting: a face seen from its back side is lit as well
    if (dot(N, V) < 0.0)
        N = -N;

    vec3 L = normalize(wLightPos.xyz);
    float diffuse = max(dot(N, L), 0.0);

    vec3 H = normalize(L + V);
    float specular = pow(max(dot(N, H), 0.0), 64.0) * 0.25;

    vec3 color = v_color * (0.35 + 0.65 * diffuse) + vec3(specular);
    frag_color = vec4(clamp(color, 0.0, 1.0), Alpha);
}
