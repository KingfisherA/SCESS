#version 450

layout(location = 0) in vec3 vNormal;

layout(push_constant) uniform PushConstants
{
    mat4 uMVPMatrix;  // projection * view * model
    vec4 uColour;     // rgb colour, a = opacity
    vec4 uLightModel; // xyz = direction to the light in model space
} pc;

layout(location = 0) out vec4 fragColour;

void main()
{
    // The cap vertices have no xy component; light them as if facing the light
    vec3 n = length(vNormal) > 1e-6 ? normalize(vNormal) : normalize(pc.uLightModel.xyz);
    float diffuseAmount = clamp(dot(normalize(pc.uLightModel.xyz), n), 0.15, 1.0);
    fragColour = vec4(pc.uColour.rgb * diffuseAmount, pc.uColour.a);
}
