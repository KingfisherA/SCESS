#version 450

// A bond (half) cylinder: the cylinder mesh lies along z, centred on the origin, so its surface
// normal in model space is its position in the xy plane
layout(location = 0) in vec3 aVertex;

layout(push_constant) uniform PushConstants
{
    mat4 uMVPMatrix;  // projection * view * model
    vec4 uColour;     // rgb colour, a = opacity
    vec4 uLightModel; // xyz = direction to the light in model space
} pc;

layout(location = 0) out vec3 vNormal;

void main()
{
    vNormal = vec3(aVertex.xy, 0.0);
    gl_Position = pc.uMVPMatrix * vec4(aVertex, 1.0);
}
