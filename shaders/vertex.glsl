uniform mat4 mvp;
uniform mat4 vp;
uniform mat4 m;
uniform bool is_water;
uniform float k;
uniform float eps;
uniform float omega;
uniform float t;
uniform float wave_direction;

attribute vec3 a_vertex;
attribute vec3 a_normal;
attribute vec4 a_color;

varying vec4 v_color;
varying vec3 v_normal;

void main(void) {
    v_color = a_color;

    if (!is_water) {
        v_normal = vec3(m * vec4(a_normal, 0.0));
        gl_Position = mvp * vec4(a_vertex, 1.0);
    } else {
        vec4 world_pos = m * vec4(a_vertex, 1.0);
        vec3 wave_direction_vector = vec3(-sin(wave_direction), -cos(wave_direction), 0);
        
        float x = dot(wave_direction_vector, vec3(world_pos));

        float theta = k * x - omega * t;

        float c1 = cos(1.0 * theta);
        float c2 = cos(2.0 * theta);
        float c3 = cos(3.0 * theta);
        float c4 = cos(4.0 * theta);
        float c5 = cos(5.0 * theta);

        float s1 = sin(1.0 * theta);
        float s2 = sin(2.0 * theta);
        float s3 = sin(3.0 * theta);
        float s4 = sin(4.0 * theta);
        float s5 = sin(5.0 * theta);

        float e2 = eps * eps;
        float e3 = e2 * eps;
        float e4 = e3 * eps;
        float e5 = e4 * eps;

        float B_22 = 1.0 / 2.0;
        float B_31 = -3.0 / 8.0;
        float B_42 = 1.0 / 3.0;
        float B_44 = 1.0 / 3.0;
        float B_53 = 99.0 / 128.0;
        float B_55 = 125.0 / 384.0;

        float k_eta = eps * c1 + e2 * c2 / 2.0 + e3 * (c3 - c1) * 3.0 / 8.0 +
            e4 * (c2 + c4) / 3.0 +
            e5 * (-422.0 * c1 + 297.0 * c3 + 125.0 * c5) / 384.0;
        
        float d_eta_dx = eps * k *
            (2.0 * B_22 * eps * -s2 + B_31 * e2 * (-s1 - 3.0 * -s3) +
                e4 *
                    (3.0 * B_53 * -s3 + 5.0 * B_55 * -s5 -
                        (B_53 + B_55) * -s1) +
                2.0 * e3 * (B_42 * -s2 + 2.0 * B_44 * -s4) + -s1);

        v_normal = normalize(vec3(0, 0, 1) - wave_direction_vector * d_eta_dx);
        gl_Position = vp * vec4(world_pos.x, world_pos.y, k_eta / k, 1.0);
    }
}