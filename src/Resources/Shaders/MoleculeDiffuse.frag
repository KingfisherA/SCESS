#version 450

layout(location = 0) in vec3 vNormal;
layout(location = 1) in vec3 vAtomColour;
layout(location = 2) in float vHighlight;

layout(push_constant) uniform PushConstants
{
    mat4 uPVMatrix;
    vec4 uLightPos; // xyz used
    vec4 uParams;   // x = opacity
} pc;

layout(location = 0) out vec4 fragColour;

void main()
{
    vec3 unitLightVector = normalize(pc.uLightPos.xyz);
    float diffuseAmount = clamp(dot(unitLightVector, vNormal), 0.1, 1.0);

    vec3 colour = vAtomColour * diffuseAmount;
    // Highlighted atoms are tinted with the accent colour, and glow at their edges
    if (vHighlight > 0.0)
    {
        const vec3 accent = vec3(0.33, 0.62, 0.90);
        float edge = 1.0 - clamp(dot(unitLightVector, vNormal), 0.0, 1.0);
        float amount = vHighlight > 1.5 ? 0.55 : 0.3;
        colour = mix(colour, accent, amount) + accent * edge * edge * amount;
    }
    fragColour = vec4(colour, pc.uParams.x);
}
