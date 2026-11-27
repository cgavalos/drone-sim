precision mediump float;
varying vec4 v_color;
varying vec3 v_normal;

void main(void) {
    gl_FragColor = vec4(vec3(v_color) * (v_normal.z/2.0 + 0.5), v_color.w);
}